// Zero-float C++17 bit-exact accelerator for `ftqc_codes.orbit_minweight.orbit_min_weight`.
// Supports exact prefix-tree sharding (`--shard-idx`, `--shard-mod`) across Perlmutter cores
// for proving exact distances d_x / d_z on large qLDPC codes (`bb_248`, `mitten300`, etc.).

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

struct JsonVal {
    enum Kind { J_NULL, J_BOOL, J_INT, J_STR, J_ARR, J_OBJ };
    Kind kind = J_NULL;
    bool bval = false;
    int64_t ival = 0;
    std::string sval;
    std::vector<JsonVal> arr;
    std::unordered_map<std::string, JsonVal> obj;
    const JsonVal& at(const std::string& k) const {
        auto it = obj.find(k);
        if (it == obj.end()) throw std::runtime_error("Missing key: " + k);
        return it->second;
    }
};

class JsonParser {
    std::string s_;
    size_t pos_ = 0;
    void skip_ws() {
        while (pos_ < s_.size() && (s_[pos_] == ' ' || s_[pos_] == '\t' || s_[pos_] == '\n' || s_[pos_] == '\r')) ++pos_;
    }
    char peek() { skip_ws(); if (pos_ >= s_.size()) throw std::runtime_error("EOF"); return s_[pos_]; }
    char get() { char c = peek(); ++pos_; return c; }
    std::string parse_str() {
        if (get() != '"') throw std::runtime_error("Expected '\"' at pos " + std::to_string(pos_));
        std::string out;
        while (pos_ < s_.size()) {
            char c = s_[pos_++];
            if (c == '"') return out;
            if (c == '\\') {
                if (pos_ >= s_.size()) throw std::runtime_error("Unterminated escape");
                char e = s_[pos_++];
                out.push_back(e);
            }
            else out.push_back(c);
        }
        throw std::runtime_error("Unterminated string");
    }
public:
    explicit JsonParser(std::string s) : s_(std::move(s)) {}
    JsonVal parse() {
        char c = peek();
        JsonVal v;
        if (c == '"') { v.kind = JsonVal::J_STR; v.sval = parse_str(); return v; }
        if (c == '{') {
            v.kind = JsonVal::J_OBJ; ++pos_;
            if (peek() == '}') { ++pos_; return v; }
            while (true) {
                std::string k = parse_str();
                if (get() != ':') throw std::runtime_error("Expected ':'");
                v.obj.emplace(std::move(k), parse());
                char d = get();
                if (d == '}') break;
                if (d != ',') throw std::runtime_error("Expected ','");
            }
            return v;
        }
        if (c == '[') {
            v.kind = JsonVal::J_ARR; ++pos_;
            if (peek() == ']') { ++pos_; return v; }
            while (true) {
                v.arr.push_back(parse());
                char d = get();
                if (d == ']') break;
                if (d != ',') throw std::runtime_error("Expected ','");
            }
            return v;
        }
        if (s_.compare(pos_, 4, "true") == 0) { pos_ += 4; v.kind = JsonVal::J_BOOL; v.bval = true; return v; }
        if (s_.compare(pos_, 5, "false") == 0) { pos_ += 5; v.kind = JsonVal::J_BOOL; v.bval = false; return v; }
        if (s_.compare(pos_, 4, "null") == 0) { pos_ += 4; v.kind = JsonVal::J_NULL; return v; }
        size_t start = pos_;
        if (s_[pos_] == '-') ++pos_;
        while (pos_ < s_.size() && s_[pos_] >= '0' && s_[pos_] <= '9') ++pos_;
        if (pos_ < s_.size() && (s_[pos_] == '.' || s_[pos_] == 'e' || s_[pos_] == 'E')) {
            throw std::runtime_error("Float forbidden");
        }
        if (pos_ == start || (pos_ == start + 1 && s_[start] == '-')) {
            throw std::runtime_error("Invalid integer token at pos " + std::to_string(start) + ": " + s_.substr(start, 24));
        }
        v.kind = JsonVal::J_INT;
        v.ival = std::stoll(s_.substr(start, pos_ - start));
        return v;
    }
};

template <int W>
struct BitSet {
    uint64_t w[W];
    BitSet() { std::memset(w, 0, sizeof(w)); }
    void zero() { std::memset(w, 0, sizeof(w)); }
    bool is_zero() const {
        uint64_t a = 0;
        for (int i = 0; i < W; ++i) a |= w[i];
        return a == 0;
    }
    void set(int b) { w[b >> 6] |= (uint64_t(1) << (b & 63)); }
    bool test(int b) const { return (w[b >> 6] >> (b & 63)) & 1ULL; }
    void xor_with(const BitSet& o) { for (int i = 0; i < W; ++i) w[i] ^= o.w[i]; }
    void or_with(const BitSet& o) { for (int i = 0; i < W; ++i) w[i] |= o.w[i]; }
    BitSet operator&(const BitSet& o) const { BitSet r; for (int i = 0; i < W; ++i) r.w[i] = w[i] & o.w[i]; return r; }
    BitSet operator|(const BitSet& o) const { BitSet r; for (int i = 0; i < W; ++i) r.w[i] = w[i] | o.w[i]; return r; }
    BitSet and_not(const BitSet& o) const { BitSet r; for (int i = 0; i < W; ++i) r.w[i] = w[i] & ~o.w[i]; return r; }
    int popcount() const { int c = 0; for (int i = 0; i < W; ++i) c += __builtin_popcountll(w[i]); return c; }
    int highest_bit() const {
        for (int i = W - 1; i >= 0; --i) if (w[i]) return (i << 6) + (63 - __builtin_clzll(w[i]));
        return -1;
    }
    int pop_lsb() {
        for (int i = 0; i < W; ++i) if (w[i]) { int b = __builtin_ctzll(w[i]); w[i] &= (w[i] - 1); return (i << 6) + b; }
        return -1;
    }
};

template <int NW, int CW>
struct OrbitMinWeightSolver {
    using BitN = BitSet<NW>;
    using BitC = BitSet<CW>;

    int n = 0;
    int m_chk = 0;
    int max_col_wt = 1;
    std::vector<BitN> uniq_checks;
    std::vector<BitC> col_syndromes;
    std::vector<std::pair<int, BitN>> stab_basis; // (piv_bit, row) sorted descending
    struct Orbit { int root; std::vector<int> members; BitN mask; };
    std::vector<Orbit> orbits;

    void load(const JsonVal& j) {
        n = static_cast<int>(j.at("n").ival);
        const auto& uq = j.at("uniq_checks").arr;
        m_chk = static_cast<int>(uq.size());
        if (n > NW * 64 || m_chk > CW * 64) throw std::runtime_error("Dimensions exceed template");

        uniq_checks.assign(m_chk, BitN{});
        col_syndromes.assign(n, BitC{});
        for (int ci = 0; ci < m_chk; ++ci) {
            for (const auto& qv : uq[ci].arr) {
                int q = static_cast<int>(qv.ival);
                uniq_checks[ci].set(q);
                col_syndromes[q].set(ci);
            }
        }
        max_col_wt = 1;
        for (int q = 0; q < n; ++q) max_col_wt = std::max(max_col_wt, col_syndromes[q].popcount());

        // Build GF(2) Echelon basis for same_stabs
        for (const auto& rv : j.at("same_stabs").arr) {
            BitN row;
            for (const auto& qv : rv.arr) row.set(static_cast<int>(qv.ival));
            for (const auto& pr : stab_basis) {
                if (row.test(pr.first)) row.xor_with(pr.second);
            }
            if (!row.is_zero()) {
                int pb = row.highest_bit();
                stab_basis.emplace_back(pb, row);
            }
        }
        std::sort(stab_basis.begin(), stab_basis.end(), [](const auto& a, const auto& b) { return a.first > b.first; });

        for (const auto& ov : j.at("orbits").arr) {
            Orbit o;
            o.root = static_cast<int>(ov.at("root").ival);
            for (const auto& mv : ov.at("members").arr) {
                int m = static_cast<int>(mv.ival);
                o.members.push_back(m);
                o.mask.set(m);
            }
            orbits.push_back(std::move(o));
        }
    }

    bool in_stab(BitN v) const {
        for (const auto& pr : stab_basis) {
            if (v.test(pr.first)) v.xor_with(pr.second);
        }
        return v.is_zero();
    }

    int run(
        int w_start,
        int w_goal,
        int64_t max_nodes,
        int shard_idx,
        int shard_mod,
        int split_depth,
        const std::string& out_path
    ) {
        int64_t nodes = 0;
        int64_t closed_stabs = 0;
        bool budget_hit = false;
        bool found = false;
        BitN found_wit;
        int proven_lower = w_start;

        std::vector<std::pair<int, BitN>> unsat_avails;
        unsat_avails.reserve(m_chk);

        auto search_at_cap = [&](int w_cap) {
            BitN forb_global;
            int64_t leaf_id = 0;

            auto dfs = [&](auto& self, const BitN& s_mask, int wt_s, const BitN& f_mask, const BitC& syn_mask, int depth_from_root) -> void {
                if (found || budget_hit) return;

                if (shard_mod > 1 && depth_from_root == split_depth) {
                    if ((leaf_id++ % shard_mod) != shard_idx) return;
                }

                if (syn_mask.is_zero()) {
                    if (shard_mod == 1 || depth_from_root >= split_depth || (leaf_id++ % shard_mod) == shard_idx) {
                        ++nodes;
                        if (nodes > max_nodes) { budget_hit = true; return; }
                        if (!in_stab(s_mask)) { found = true; found_wit = s_mask; }
                        else { ++closed_stabs; }
                    }
                    return;
                }
                if (shard_mod == 1 || depth_from_root >= split_depth) {
                    ++nodes;
                    if (nodes > max_nodes) { budget_hit = true; return; }
                }
                int rem = w_cap - wt_s;
                if (rem <= 0) return;

                int syn_wt = syn_mask.popcount();
                if ((syn_wt + max_col_wt - 1) / max_col_wt > rem) return;

                BitN best_c_avail;
                int best_deg = n + 1;
                unsat_avails.clear();
                BitC cur_syn = syn_mask;
                while (true) {
                    int ci = cur_syn.pop_lsb();
                    if (ci < 0) break;
                    BitN av = uniq_checks[ci].and_not(f_mask);
                    int deg = av.popcount();
                    if (deg == 0) return;
                    if (deg < best_deg) { best_deg = deg; best_c_avail = av; }
                    unsat_avails.emplace_back(deg, av);
                }
                std::stable_sort(unsat_avails.begin(), unsat_avails.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                int disjoint_cnt = 0;
                BitN used_vars;
                for (const auto& pr : unsat_avails) {
                    if ((used_vars & pr.second).is_zero()) {
                        used_vars.or_with(pr.second);
                        if (++disjoint_cnt > rem) return;
                    }
                }

                BitN cur_f = f_mask;
                BitN av_iter = best_c_avail;
                while (true) {
                    int v = av_iter.pop_lsb();
                    if (v < 0) break;
                    cur_f.set(v);
                    BitN ns = s_mask; ns.set(v);
                    BitC nsyn = syn_mask; nsyn.xor_with(col_syndromes[v]);
                    self(self, ns, wt_s + 1, cur_f, nsyn, depth_from_root + 1);
                    if (found || budget_hit) return;
                }
            };

            for (const auto& orb : orbits) {
                int r0 = orb.root;
                BitN s0; s0.set(r0);
                BitN f0 = forb_global; f0.set(r0);
                dfs(dfs, s0, 1, f0, col_syndromes[r0], 0);
                if (found || budget_hit) return;
                forb_global.or_with(orb.mask);
            }
        };

        for (int w_try = w_start; w_try <= w_goal; ++w_try) {
            search_at_cap(w_try);
            if (budget_hit || found) break;
            proven_lower = w_try + 1;
        }

        std::ostringstream out;
        out << "{\n";
        out << "  \"schema\": \"ftqc_codes-orbit-minweight-cpp-1\",\n";
        out << "  \"w_start\": " << w_start << ",\n";
        out << "  \"w_goal\": " << w_goal << ",\n";
        out << "  \"shard_idx\": " << shard_idx << ",\n";
        out << "  \"shard_mod\": " << shard_mod << ",\n";
        out << "  \"nodes\": " << nodes << ",\n";
        out << "  \"closed_stabilizer_partials\": " << closed_stabs << ",\n";
        out << "  \"budget_hit\": " << (budget_hit ? "true" : "false") << ",\n";
        out << "  \"exact\": " << (found ? "true" : "false") << ",\n";
        out << "  \"proven_lower\": " << proven_lower << ",\n";
        if (found) {
            std::vector<int> wq;
            BitN tmp = found_wit;
            while (true) { int b = tmp.pop_lsb(); if (b < 0) break; wq.push_back(b); }
            out << "  \"witness_weight\": " << wq.size() << ",\n";
            out << "  \"witness_qubits\": [";
            for (size_t i = 0; i < wq.size(); ++i) { if (i) out << ", "; out << wq[i]; }
            out << "]\n";
        } else {
            out << "  \"witness_weight\": null,\n";
            out << "  \"witness_qubits\": null\n";
        }
        out << "}\n";

        std::string tmp_p = out_path + ".tmp";
        {
            std::ofstream ofs(tmp_p, std::ios::out | std::ios::trunc);
            if (!ofs) throw std::runtime_error("Cannot open " + tmp_p);
            ofs << out.str();
        }
        if (std::rename(tmp_p.c_str(), out_path.c_str()) != 0) throw std::runtime_error("Rename failed");
        return 0;
    }
};

} // namespace

int main(int argc, char** argv) {
    std::string spec_path, out_path;
    int w_start = 1, w_goal = 30, shard_idx = 0, shard_mod = 1, split_depth = 3;
    int64_t max_nodes = 1000000000000LL;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--spec" && i + 1 < argc) spec_path = argv[++i];
        else if (a == "-o" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--w-start" && i + 1 < argc) w_start = std::stoi(argv[++i]);
        else if (a == "--w-goal" && i + 1 < argc) w_goal = std::stoi(argv[++i]);
        else if (a == "--shard-idx" && i + 1 < argc) shard_idx = std::stoi(argv[++i]);
        else if (a == "--shard-mod" && i + 1 < argc) shard_mod = std::stoi(argv[++i]);
        else if (a == "--split-depth" && i + 1 < argc) split_depth = std::stoi(argv[++i]);
        else if (a == "--max-nodes" && i + 1 < argc) max_nodes = std::stoll(argv[++i]);
        else { std::cerr << "Unknown arg: " << a << "\n"; return 2; }
    }
    std::ifstream ifs(spec_path);
    if (!ifs) { std::cerr << "Missing spec\n"; return 2; }
    std::ostringstream buf; buf << ifs.rdbuf();
    JsonParser p(buf.str());
    JsonVal j = p.parse();
    int n = static_cast<int>(j.at("n").ival);
    int m = static_cast<int>(j.at("uniq_checks").arr.size());
    if (n <= 512 && m <= 512) {
        OrbitMinWeightSolver<8, 8> s; s.load(j);
        return s.run(w_start, w_goal, max_nodes, shard_idx, shard_mod, split_depth, out_path);
    } else if (n <= 1024 && m <= 1024) {
        OrbitMinWeightSolver<16, 16> s; s.load(j);
        return s.run(w_start, w_goal, max_nodes, shard_idx, shard_mod, split_depth, out_path);
    } else if (n <= 2048 && m <= 1024) {
        OrbitMinWeightSolver<32, 16> s; s.load(j);
        return s.run(w_start, w_goal, max_nodes, shard_idx, shard_mod, split_depth, out_path);
    }
    std::cerr << "Unsupported dims n=" << n << " m=" << m << "\n";
    return 2;
}
