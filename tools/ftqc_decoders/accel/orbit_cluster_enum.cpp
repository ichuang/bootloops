// Zero-float C++17 bit-exact accelerator for `ftqc_decoders.cluster_cert.eval_cluster_orbit_shard`.
// Implements exact multi-word bitset GF(2) RREF, Gray-code local MWD, OSD-CS(2),
// serial NMS BP + OSD-2 fallback, G-equivariant canonicalization, and 256-bit exact
// integer Burnside multiplicity/weight accumulation.
//
// Zero floating-point types (`float`, `double`, `long double`) or FP literals appear anywhere.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

// --------------------------------------------------------------------------- //
// 1. Minimal strict zero-float JSON parser                                    //
// --------------------------------------------------------------------------- //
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
        if (it == obj.end()) throw std::runtime_error("Missing JSON key: " + k);
        return it->second;
    }
    bool has(const std::string& k) const { return obj.find(k) != obj.end(); }
};

class JsonParser {
    const std::string& s_;
    size_t pos_ = 0;

    void skip_ws() {
        while (pos_ < s_.size() && (s_[pos_] == ' ' || s_[pos_] == '\t' || s_[pos_] == '\n' || s_[pos_] == '\r')) {
            ++pos_;
        }
    }
    char peek() {
        skip_ws();
        if (pos_ >= s_.size()) throw std::runtime_error("Unexpected EOF in JSON");
        return s_[pos_];
    }
    char get() {
        char c = peek();
        ++pos_;
        return c;
    }
    std::string parse_str() {
        if (get() != '"') throw std::runtime_error("Expected '\"'");
        std::string out;
        while (pos_ < s_.size()) {
            char c = s_[pos_++];
            if (c == '"') return out;
            if (c == '\\') {
                if (pos_ >= s_.size()) throw std::runtime_error("Bad escape");
                char e = s_[pos_++];
                if (e == '"' || e == '\\' || e == '/') out.push_back(e);
                else if (e == 'b') out.push_back('\b');
                else if (e == 'f') out.push_back('\f');
                else if (e == 'n') out.push_back('\n');
                else if (e == 'r') out.push_back('\r');
                else if (e == 't') out.push_back('\t');
                else throw std::runtime_error("Unsupported escape in JSON");
            } else {
                out.push_back(c);
            }
        }
        throw std::runtime_error("Unterminated JSON string");
    }

public:
    explicit JsonParser(const std::string& s) : s_(s) {}

    JsonVal parse() {
        char c = peek();
        JsonVal v;
        if (c == '"') {
            v.kind = JsonVal::J_STR;
            v.sval = parse_str();
            return v;
        }
        if (c == '{') {
            v.kind = JsonVal::J_OBJ;
            ++pos_;
            if (peek() == '}') { ++pos_; return v; }
            while (true) {
                std::string k = parse_str();
                if (get() != ':') throw std::runtime_error("Expected ':'");
                v.obj.emplace(std::move(k), parse());
                char d = get();
                if (d == '}') break;
                if (d != ',') throw std::runtime_error("Expected ',' or '}'");
            }
            return v;
        }
        if (c == '[') {
            v.kind = JsonVal::J_ARR;
            ++pos_;
            if (peek() == ']') { ++pos_; return v; }
            while (true) {
                v.arr.push_back(parse());
                char d = get();
                if (d == ']') break;
                if (d != ',') throw std::runtime_error("Expected ',' or ']'");
            }
            return v;
        }
        if (s_.compare(pos_, 4, "true") == 0) { pos_ += 4; v.kind = JsonVal::J_BOOL; v.bval = true; return v; }
        if (s_.compare(pos_, 5, "false") == 0) { pos_ += 5; v.kind = JsonVal::J_BOOL; v.bval = false; return v; }
        if (s_.compare(pos_, 4, "null") == 0) { pos_ += 4; v.kind = JsonVal::J_NULL; return v; }
        // Strict integer parse (reject '.' or 'e'/'E')
        size_t start = pos_;
        if (s_[pos_] == '-') ++pos_;
        while (pos_ < s_.size() && s_[pos_] >= '0' && s_[pos_] <= '9') ++pos_;
        if (pos_ < s_.size() && (s_[pos_] == '.' || s_[pos_] == 'e' || s_[pos_] == 'E')) {
            throw std::runtime_error("IEEE-754 float literal forbidden in strict JSON");
        }
        if (pos_ == start || (pos_ == start + 1 && s_[start] == '-')) {
            throw std::runtime_error("Invalid JSON token");
        }
        v.kind = JsonVal::J_INT;
        v.ival = std::stoll(s_.substr(start, pos_ - start));
        return v;
    }
};

std::string json_escape(const std::string& in) {
    std::string out = "\"";
    for (char c : in) {
        if (c == '"') out += "\\\"";
        else if (c == '\\') out += "\\\\";
        else if (c == '\n') out += "\\n";
        else out.push_back(c);
    }
    out.push_back('"');
    return out;
}

// --------------------------------------------------------------------------- //
// 2. Exact 256-bit unsigned integer for rational weight numerators            //
// --------------------------------------------------------------------------- //
struct U256 {
    uint64_t d[4] = {0, 0, 0, 0};

    bool is_zero() const { return (d[0] | d[1] | d[2] | d[3]) == 0; }
    static U256 from_u64(uint64_t v) {
        U256 r;
        r.d[0] = v;
        return r;
    }
    void add(const U256& o) {
        unsigned __int128 carry = 0;
        for (int i = 0; i < 4; ++i) {
            unsigned __int128 sum = static_cast<unsigned __int128>(d[i]) + o.d[i] + carry;
            d[i] = static_cast<uint64_t>(sum);
            carry = sum >> 64;
        }
        if (carry != 0) throw std::runtime_error("U256 addition overflow");
    }
    void mul_u64(uint64_t m) {
        unsigned __int128 carry = 0;
        for (int i = 0; i < 4; ++i) {
            unsigned __int128 prod = static_cast<unsigned __int128>(d[i]) * m + carry;
            d[i] = static_cast<uint64_t>(prod);
            carry = prod >> 64;
        }
        if (carry != 0) throw std::runtime_error("U256 multiplication overflow");
    }
    uint32_t div_u32(uint32_t div) {
        uint64_t rem = 0;
        for (int i = 3; i >= 0; --i) {
            unsigned __int128 cur = (static_cast<unsigned __int128>(rem) << 64) | d[i];
            d[i] = static_cast<uint64_t>(cur / div);
            rem = static_cast<uint64_t>(cur % div);
        }
        return static_cast<uint32_t>(rem);
    }
    std::string to_dec() const {
        if (is_zero()) return "0";
        U256 tmp = *this;
        std::vector<uint32_t> chunks;
        while (!tmp.is_zero()) {
            chunks.push_back(tmp.div_u32(1000000000U));
        }
        std::ostringstream oss;
        oss << chunks.back();
        for (int i = static_cast<int>(chunks.size()) - 2; i >= 0; --i) {
            std::string part = std::to_string(chunks[i]);
            if (part.size() < 9) oss << std::string(9 - part.size(), '0');
            oss << part;
        }
        return oss.str();
    }
};

// --------------------------------------------------------------------------- //
// 3. Fixed-size multi-word bitset                                             //
// --------------------------------------------------------------------------- //
template <int W>
struct BitSet {
    uint64_t w[W];

    BitSet() { std::memset(w, 0, sizeof(w)); }
    void zero() { std::memset(w, 0, sizeof(w)); }
    bool is_zero() const {
        uint64_t acc = 0;
        for (int i = 0; i < W; ++i) acc |= w[i];
        return acc == 0;
    }
    void set(int b) { w[b >> 6] |= (uint64_t(1) << (b & 63)); }
    void clear(int b) { w[b >> 6] &= ~(uint64_t(1) << (b & 63)); }
    bool test(int b) const { return (w[b >> 6] >> (b & 63)) & 1ULL; }
    void xor_with(const BitSet& o) {
        for (int i = 0; i < W; ++i) w[i] ^= o.w[i];
    }
    void or_with(const BitSet& o) {
        for (int i = 0; i < W; ++i) w[i] |= o.w[i];
    }
    BitSet operator&(const BitSet& o) const {
        BitSet r;
        for (int i = 0; i < W; ++i) r.w[i] = w[i] & o.w[i];
        return r;
    }
    BitSet operator|(const BitSet& o) const {
        BitSet r;
        for (int i = 0; i < W; ++i) r.w[i] = w[i] | o.w[i];
        return r;
    }
    BitSet and_not(const BitSet& o) const {
        BitSet r;
        for (int i = 0; i < W; ++i) r.w[i] = w[i] & ~o.w[i];
        return r;
    }
    int popcount() const {
        int c = 0;
        for (int i = 0; i < W; ++i) c += __builtin_popcountll(w[i]);
        return c;
    }
    int highest_bit() const {
        for (int i = W - 1; i >= 0; --i) {
            if (w[i] != 0) return (i << 6) + (63 - __builtin_clzll(w[i]));
        }
        return -1;
    }
    int pop_lsb() {
        for (int i = 0; i < W; ++i) {
            if (w[i] != 0) {
                int b = __builtin_ctzll(w[i]);
                w[i] &= (w[i] - 1);
                return (i << 6) + b;
            }
        }
        return -1;
    }
    bool operator==(const BitSet& o) const {
        return std::memcmp(w, o.w, sizeof(w)) == 0;
    }
    bool operator!=(const BitSet& o) const { return !(*this == o); }
    bool operator<(const BitSet& o) const {
        for (int i = W - 1; i >= 0; --i) {
            if (w[i] != o.w[i]) return w[i] < o.w[i];
        }
        return false;
    }
};

template <int W>
struct BitSetHash {
    size_t operator()(const BitSet<W>& b) const noexcept {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < W; ++i) {
            uint64_t x = b.w[i] + 0x9e3779b97f4a7c15ULL;
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            h ^= x ^ (x >> 31);
        }
        return static_cast<size_t>(h);
    }
};

// --------------------------------------------------------------------------- //
// 4. Problem model and exact `eval_cluster_orbit_shard` engine                //
// --------------------------------------------------------------------------- //
template <int MW, int NW, int KW>
struct OrbitClusterSolver {
    using BitM = BitSet<MW>;
    using BitN = BitSet<NW>;
    using BitK = BitSet<KW>;

    int num_checks = 0;
    int num_mechs = 0;
    int num_obs = 0;
    int det_range = 2;
    int mech_radius = 3;
    int degree = 0;
    int max_cluster_size = 2;
    int max_exact_dim = 14;
    int osd_order = 2;
    int osd_search_depth = 24;
    int bp_max_iters = 30;
    int bp_alpha_num = 3;
    int bp_alpha_den = 4;
    bool bp_fallback = true;

    std::string problem_sha256;
    std::string noise;
    uint64_t lcm_den = 1;
    uint64_t mult_lcm = 1;

    std::vector<int64_t> soft_w;
    std::vector<uint64_t> p_num;
    std::vector<BitM> mech_det;
    std::vector<BitK> mech_obs;
    std::vector<BitN> check_vars_mask;
    std::vector<std::vector<int>> check_vars;
    std::vector<std::vector<int>> mech_checks;
    std::vector<BitM> det_nbr_mask;
    std::vector<std::vector<int>> det_nbrs;
    std::vector<BitN> adj_mask;

    int group_order = 0;
    int num_orbits = 0;
    std::vector<int> orb_roots;
    std::vector<int> orb_sizes;
    std::vector<int> mech_to_orbit;
    std::vector<std::vector<int>> mech_perms;
    std::vector<std::vector<int>> mech_invs;
    std::vector<std::vector<int>> chk_perms;
    std::vector<std::vector<int>> orb_coset_reps;
    std::vector<BitN> elig_mask;

    std::unordered_map<BitM, std::pair<bool, BitN>, BitSetHash<MW>> star_cache;

    void load(const JsonVal& j) {
        num_checks = static_cast<int>(j.at("num_checks").ival);
        num_mechs = static_cast<int>(j.at("num_mechanisms").ival);
        num_obs = static_cast<int>(j.at("num_observables").ival);
        if (num_checks > MW * 64 || num_mechs > NW * 64 || num_obs > KW * 64) {
            throw std::runtime_error("Problem exceeds template bitset bounds");
        }
        det_range = static_cast<int>(j.at("detector_range").ival);
        mech_radius = static_cast<int>(j.at("mechanism_radius").ival);
        degree = static_cast<int>(j.at("interaction_degree").ival);
        max_cluster_size = static_cast<int>(j.at("max_cluster_size").ival);
        max_exact_dim = static_cast<int>(j.at("max_exact_dim").ival);
        osd_order = static_cast<int>(j.at("osd_order").ival);
        osd_search_depth = static_cast<int>(j.at("osd_search_depth").ival);
        bp_fallback = j.has("bp_fallback") ? j.at("bp_fallback").bval : true;
        problem_sha256 = j.at("problem_sha256").sval;
        noise = j.at("noise").sval;
        lcm_den = static_cast<uint64_t>(j.at("lcm_den").ival);

        // Compute lcm(1..max_cluster_size)
        mult_lcm = 1;
        for (int s = 2; s <= max_cluster_size; ++s) {
            uint64_t a = mult_lcm, b = static_cast<uint64_t>(s);
            while (b) { uint64_t t = a % b; a = b; b = t; }
            mult_lcm = (mult_lcm / a) * static_cast<uint64_t>(s);
        }

        const auto& sw = j.at("weights").arr;
        soft_w.resize(num_mechs);
        for (int i = 0; i < num_mechs; ++i) soft_w[i] = sw[i].ival;

        const auto& pn = j.at("priors_num").arr;
        p_num.resize(num_mechs);
        for (int i = 0; i < num_mechs; ++i) p_num[i] = static_cast<uint64_t>(pn[i].ival);

        mech_det.assign(num_mechs, BitM{});
        mech_checks.resize(num_mechs);
        check_vars_mask.assign(num_checks, BitN{});
        check_vars.resize(num_checks);
        const auto& md_arr = j.at("mech_det_indices").arr;
        for (int m = 0; m < num_mechs; ++m) {
            for (const auto& dv : md_arr[m].arr) {
                int c = static_cast<int>(dv.ival);
                mech_det[m].set(c);
                mech_checks[m].push_back(c);
                check_vars_mask[c].set(m);
                check_vars[c].push_back(m);
            }
            std::sort(mech_checks[m].begin(), mech_checks[m].end());
        }
        for (int c = 0; c < num_checks; ++c) {
            std::sort(check_vars[c].begin(), check_vars[c].end());
        }

        mech_obs.assign(num_mechs, BitK{});
        const auto& mo_arr = j.at("mech_obs_indices").arr;
        for (int m = 0; m < num_mechs; ++m) {
            for (const auto& ov : mo_arr[m].arr) {
                mech_obs[m].set(static_cast<int>(ov.ival));
            }
        }

        det_nbr_mask.assign(num_checks, BitM{});
        det_nbrs.resize(num_checks);
        for (int m = 0; m < num_mechs; ++m) {
            for (int c1 : mech_checks[m]) {
                for (int c2 : mech_checks[m]) {
                    if (c1 != c2) det_nbr_mask[c1].set(c2);
                }
            }
        }
        for (int c = 0; c < num_checks; ++c) {
            BitM tmp = det_nbr_mask[c];
            while (true) {
                int b = tmp.pop_lsb();
                if (b < 0) break;
                det_nbrs[c].push_back(b);
            }
        }

        // Build adjacency of G^mech_radius using bitsets
        std::vector<BitN> base_mask(num_mechs);
        for (int m = 0; m < num_mechs; ++m) {
            BitN bm;
            for (int c : mech_checks[m]) bm.or_with(check_vars_mask[c]);
            bm.clear(m);
            base_mask[m] = bm;
        }
        adj_mask.resize(num_mechs);
        for (int m = 0; m < num_mechs; ++m) {
            BitN seen = base_mask[m];
            seen.set(m);
            BitN frontier = base_mask[m];
            for (int step = 1; step < mech_radius; ++step) {
                if (frontier.is_zero()) break;
                BitN nxt;
                BitN cur = frontier;
                while (true) {
                    int w = cur.pop_lsb();
                    if (w < 0) break;
                    nxt.or_with(base_mask[w]);
                }
                frontier = nxt.and_not(seen);
                seen.or_with(frontier);
            }
            seen.clear(m);
            adj_mask[m] = seen;
        }

        const auto& grp = j.at("group");
        group_order = static_cast<int>(grp.at("order").ival);
        const auto& orbs = grp.at("orbits").arr;
        num_orbits = static_cast<int>(orbs.size());
        orb_roots.resize(num_orbits);
        orb_sizes.resize(num_orbits);
        for (int a = 0; a < num_orbits; ++a) {
            orb_roots[a] = static_cast<int>(orbs[a].at("root").ival);
            orb_sizes[a] = static_cast<int>(orbs[a].at("size").ival);
        }
        const auto& m2o = grp.at("mech_to_orbit").arr;
        mech_to_orbit.resize(num_mechs);
        for (int m = 0; m < num_mechs; ++m) mech_to_orbit[m] = static_cast<int>(m2o[m].ival);

        auto load_perms = [](const JsonVal& arr, int len) {
            std::vector<std::vector<int>> out(arr.arr.size(), std::vector<int>(len));
            for (size_t g = 0; g < arr.arr.size(); ++g) {
                for (int i = 0; i < len; ++i) out[g][i] = static_cast<int>(arr.arr[g].arr[i].ival);
            }
            return out;
        };
        mech_perms = load_perms(grp.at("mech_perms"), num_mechs);
        mech_invs = load_perms(grp.at("mech_invs"), num_mechs);
        chk_perms = load_perms(grp.at("chk_perms"), num_checks);

        const auto& ocr = j.at("orb_coset_reps").arr;
        orb_coset_reps.resize(num_orbits);
        for (int a = 0; a < num_orbits; ++a) {
            for (const auto& gv : ocr[a].arr) orb_coset_reps[a].push_back(static_cast<int>(gv.ival));
        }

        elig_mask.assign(num_orbits, BitN{});
        for (int a = 0; a < num_orbits; ++a) {
            int r_a = orb_roots[a];
            for (int u = r_a + 1; u < num_mechs; ++u) {
                if (mech_to_orbit[u] >= a) elig_mask[a].set(u);
            }
        }
    }

    int64_t soft_weight_of(const BitN& e) const {
        int64_t s = 0;
        BitN cur = e;
        while (true) {
            int b = cur.pop_lsb();
            if (b < 0) break;
            s += soft_w[b];
        }
        return s;
    }

    BitM syndrome_of(const BitN& e) const {
        BitM syn;
        BitN cur = e;
        while (true) {
            int b = cur.pop_lsb();
            if (b < 0) break;
            syn.xor_with(mech_det[b]);
        }
        return syn;
    }

    BitK observable_of(const BitN& e) const {
        BitK obs;
        BitN cur = e;
        while (true) {
            int b = cur.pop_lsb();
            if (b < 0) break;
            obs.xor_with(mech_obs[b]);
        }
        return obs;
    }

    struct ErrKey {
        int64_t sw;
        int hw;
        BitN mask;
        bool operator<(const ErrKey& o) const {
            if (sw != o.sw) return sw < o.sw;
            if (hw != o.hw) return hw < o.hw;
            return mask < o.mask;
        }
    };

    ErrKey make_key(const BitN& e) const {
        return {soft_weight_of(e), e.popcount(), e};
    }

    // Exact match of `local_cluster_decoders._exact_local_mwd_on_cols`
    bool exact_local_mwd_on_cols(
        const BitM& target_syn,
        const std::vector<int>& cols_in,
        BitN& out_e,
        int& out_dim_k
    ) const {
        if (target_syn.is_zero()) {
            out_e.zero();
            out_dim_k = 0;
            return true;
        }
        std::vector<int> ordered = cols_in;
        std::sort(ordered.begin(), ordered.end(), [&](int a, int b) {
            if (soft_w[a] != soft_w[b]) return soft_w[a] < soft_w[b];
            return a < b;
        });

        std::vector<int> piv_order;
        piv_order.reserve(num_checks);
        std::vector<BitM> piv_bv(num_checks);
        std::vector<BitN> piv_bm(num_checks);
        std::vector<BitN> free_kernels;

        for (int col_j : ordered) {
            BitM v = mech_det[col_j];
            BitN comb;
            comb.set(col_j);
            for (int pb : piv_order) {
                if (v.test(pb)) {
                    v.xor_with(piv_bv[pb]);
                    comb.xor_with(piv_bm[pb]);
                }
            }
            if (v.is_zero()) {
                free_kernels.push_back(comb);
            } else {
                int new_piv = v.highest_bit();
                for (int pb : piv_order) {
                    if (piv_bv[pb].test(new_piv)) {
                        piv_bv[pb].xor_with(v);
                        piv_bm[pb].xor_with(comb);
                    }
                }
                piv_bv[new_piv] = v;
                piv_bm[new_piv] = comb;
                auto it = std::lower_bound(piv_order.begin(), piv_order.end(), new_piv, std::greater<int>());
                piv_order.insert(it, new_piv);
            }
        }

        BitM rem = target_syn;
        BitN e0;
        for (int pb : piv_order) {
            if (rem.test(pb)) {
                rem.xor_with(piv_bv[pb]);
                e0.xor_with(piv_bm[pb]);
            }
        }
        out_dim_k = static_cast<int>(free_kernels.size());
        if (!rem.is_zero()) {
            out_e.zero();
            return false;
        }

        BitN best_e = e0;
        ErrKey best_key = make_key(e0);
        if (out_dim_k == 0) {
            out_e = best_e;
            return true;
        }
        if (out_dim_k <= max_exact_dim) {
            BitN cur = e0;
            uint64_t total_cand = uint64_t(1) << out_dim_k;
            uint64_t prev_g = 0;
            for (uint64_t i = 1; i < total_cand; ++i) {
                uint64_t g = i ^ (i >> 1);
                uint64_t diff = g ^ prev_g;
                int bit = __builtin_ctzll(diff);
                cur.xor_with(free_kernels[bit]);
                prev_g = g;
                ErrKey ck = make_key(cur);
                if (ck < best_key) {
                    best_key = ck;
                    best_e = cur;
                }
            }
            out_e = best_e;
            return true;
        }

        // Bounded OSD-CS fallback (`local_osd_2`)
        int w1_lim = std::min(out_dim_k, std::max(osd_search_depth * 2, 60));
        for (int i = 0; i < w1_lim; ++i) {
            BitN cand = e0;
            cand.xor_with(free_kernels[i]);
            ErrKey ck = make_key(cand);
            if (ck < best_key) { best_key = ck; best_e = cand; }
        }
        int depth = std::min(out_dim_k, osd_search_depth);
        for (int w = 2; w <= osd_order; ++w) {
            if (w > depth) break;
            if (w == 2) {
                for (int i = 0; i < depth; ++i) {
                    for (int j = i + 1; j < depth; ++j) {
                        BitN cand = e0;
                        cand.xor_with(free_kernels[i]);
                        cand.xor_with(free_kernels[j]);
                        ErrKey ck = make_key(cand);
                        if (ck < best_key) { best_key = ck; best_e = cand; }
                    }
                }
            } else {
                std::vector<int> idxs(w);
                auto rec = [&](auto& self, int pos, int start) -> void {
                    if (pos == w) {
                        BitN cand = e0;
                        for (int idx : idxs) cand.xor_with(free_kernels[idx]);
                        ErrKey ck = make_key(cand);
                        if (ck < best_key) { best_key = ck; best_e = cand; }
                        return;
                    }
                    for (int x = start; x <= depth - (w - pos); ++x) {
                        idxs[pos] = x;
                        self(self, pos + 1, x + 1);
                    }
                };
                rec(rec, 0, 0);
            }
        }
        out_e = best_e;
        return true;
    }

    // Exact match of `bp_osd.run_bp_nms(..., schedule="serial", max_iters=30, alpha=3/4)` + `_osd_postprocess`
    bool run_bp_osd_fallback(const BitM& syn, BitN& out_e) const {
        if (syn.is_zero()) { out_e.zero(); return true; }
        int64_t max_l0 = 0;
        for (int v = 0; v < num_mechs; ++v) max_l0 = std::max(max_l0, soft_w[v]);
        if (max_l0 == 0) max_l0 = 1024;
        int64_t cap_msg = max_l0 * 32;

        std::vector<std::vector<int>> pos_in_check(num_checks);
        std::vector<std::vector<int64_t>> msg_v2c(num_checks);
        std::vector<std::vector<int64_t>> msg_c2v(num_checks);
        for (int c = 0; c < num_checks; ++c) {
            const auto& vs = check_vars[c];
            msg_v2c[c].resize(vs.size());
            msg_c2v[c].assign(vs.size(), 0);
            pos_in_check[c].assign(num_mechs, -1);
            for (size_t k = 0; k < vs.size(); ++k) {
                pos_in_check[c][vs[k]] = static_cast<int>(k);
                msg_v2c[c][k] = soft_w[vs[k]];
            }
        }
        std::vector<int64_t> posterior = soft_w;
        std::vector<int> syn_bits(num_checks);
        for (int c = 0; c < num_checks; ++c) syn_bits[c] = syn.test(c) ? 1 : 0;

        auto update_check = [&](int c, int64_t a_num, int64_t a_den) {
            size_t deg = check_vars[c].size();
            if (deg == 0) return;
            auto& v2c_row = msg_v2c[c];
            auto& c2v_row = msg_c2v[c];
            int parity = syn_bits[c];
            int64_t min1 = cap_msg + 1, min2 = cap_msg + 1;
            int min1_idx = -1;
            for (size_t k = 0; k < deg; ++k) {
                int64_t val = v2c_row[k];
                int64_t mag = val;
                if (val < 0) { parity ^= 1; mag = -val; }
                if (mag < min1) { min2 = min1; min1 = mag; min1_idx = static_cast<int>(k); }
                else if (mag < min2) { min2 = mag; }
            }
            for (size_t k = 0; k < deg; ++k) {
                int64_t val = v2c_row[k];
                int other_par = parity ^ (val < 0 ? 1 : 0);
                int64_t best_mag = (static_cast<int>(k) == min1_idx) ? min2 : min1;
                int64_t scaled = (a_num * best_mag) / a_den;
                if (scaled > cap_msg) scaled = cap_msg;
                c2v_row[k] = other_par ? -scaled : scaled;
            }
        };

        BitN e_bp;
        bool conv_bp = false;
        for (int it = 1; it <= bp_max_iters; ++it) {
            int it_cap = std::min(it, 10);
            int64_t d_num = (int64_t(1) << it_cap) - 1;
            int64_t d_den = (int64_t(1) << it_cap);
            // min(alpha, dyn) where alpha = bp_alpha_num / bp_alpha_den
            int64_t a_num = bp_alpha_num, a_den = bp_alpha_den;
            if (d_num * a_den < a_num * d_den) { a_num = d_num; a_den = d_den; }

            for (int c = 0; c < num_checks; ++c) update_check(c, a_num, a_den);
            for (int v = 0; v < num_mechs; ++v) {
                int64_t tot = soft_w[v];
                for (int c : mech_checks[v]) tot += msg_c2v[c][pos_in_check[c][v]];
                posterior[v] = tot;
                for (int c : mech_checks[v]) {
                    int idx_cv = pos_in_check[c][v];
                    int64_t raw_out = tot - msg_c2v[c][idx_cv];
                    if (raw_out > cap_msg) raw_out = cap_msg;
                    else if (raw_out < -cap_msg) raw_out = -cap_msg;
                    msg_v2c[c][idx_cv] = raw_out;
                    update_check(c, a_num, a_den);
                }
            }
            e_bp.zero();
            for (int v = 0; v < num_mechs; ++v) {
                int64_t tot = soft_w[v];
                for (int c : mech_checks[v]) tot += msg_c2v[c][pos_in_check[c][v]];
                posterior[v] = tot;
                if (tot < 0) e_bp.set(v);
            }
            if (syndrome_of(e_bp) == syn) {
                conv_bp = true;
                break;
            }
        }
        if (conv_bp && e_bp.popcount() <= 1) {
            out_e = e_bp;
            return true;
        }

        // _osd_postprocess(syn, posterior, osd_order, osd_search_depth)
        std::vector<int> ordered(num_mechs);
        for (int i = 0; i < num_mechs; ++i) ordered[i] = i;
        std::sort(ordered.begin(), ordered.end(), [&](int a, int b) {
            if (posterior[a] != posterior[b]) return posterior[a] < posterior[b];
            return a < b;
        });

        std::vector<int> piv_order;
        piv_order.reserve(num_checks);
        std::vector<BitM> piv_bv(num_checks);
        std::vector<BitN> piv_bm(num_checks);
        std::vector<BitN> free_kernels;

        for (int col_j : ordered) {
            BitM v = mech_det[col_j];
            BitN comb;
            comb.set(col_j);
            for (int pb : piv_order) {
                if (v.test(pb)) {
                    v.xor_with(piv_bv[pb]);
                    comb.xor_with(piv_bm[pb]);
                }
            }
            if (v.is_zero()) {
                free_kernels.push_back(comb);
            } else {
                int new_piv = v.highest_bit();
                for (int pb : piv_order) {
                    if (piv_bv[pb].test(new_piv)) {
                        piv_bv[pb].xor_with(v);
                        piv_bm[pb].xor_with(comb);
                    }
                }
                piv_bv[new_piv] = v;
                piv_bm[new_piv] = comb;
                auto it = std::lower_bound(piv_order.begin(), piv_order.end(), new_piv, std::greater<int>());
                piv_order.insert(it, new_piv);
            }
        }

        BitM rem = syn;
        BitN e_osd0;
        for (int pb : piv_order) {
            if (rem.test(pb)) {
                rem.xor_with(piv_bv[pb]);
                e_osd0.xor_with(piv_bm[pb]);
            }
        }
        bool conv_post = rem.is_zero();
        BitN best_e = e_osd0;
        if (conv_post) {
            ErrKey best_key = make_key(e_osd0);
            int fk_n = static_cast<int>(free_kernels.size());
            if (osd_order >= 1 && fk_n > 0) {
                int w1_lim = std::min(fk_n, std::max(osd_search_depth * 2, 60));
                for (int i = 0; i < w1_lim; ++i) {
                    BitN cand = e_osd0;
                    cand.xor_with(free_kernels[i]);
                    ErrKey ck = make_key(cand);
                    if (ck < best_key) { best_key = ck; best_e = cand; }
                }
                int depth = std::min(fk_n, osd_search_depth);
                for (int w = 2; w <= osd_order; ++w) {
                    if (w > depth) break;
                    if (w == 2) {
                        for (int i = 0; i < depth; ++i) {
                            for (int j = i + 1; j < depth; ++j) {
                                BitN cand = e_osd0;
                                cand.xor_with(free_kernels[i]);
                                cand.xor_with(free_kernels[j]);
                                ErrKey ck = make_key(cand);
                                if (ck < best_key) { best_key = ck; best_e = cand; }
                            }
                        }
                    }
                }
            }
        }

        if (conv_bp && (!conv_post || make_key(e_bp) < make_key(best_e))) {
            best_e = e_bp;
            conv_post = true;
        }
        out_e = best_e;
        return conv_post && (syndrome_of(best_e) == syn);
    }

    std::pair<bool, BitN> decode_local_mwd(const BitM& syn) const {
        if (syn.is_zero()) return {true, BitN{}};

        auto cols_at_hop = [&](int hops) {
            BitM chk_set = syn;
            BitM frontier = syn;
            for (int h = 0; h < hops; ++h) {
                BitM nxt;
                BitM fcur = frontier;
                while (true) {
                    int c = fcur.pop_lsb();
                    if (c < 0) break;
                    nxt.or_with(det_nbr_mask[c]);
                }
                frontier = nxt.and_not(chk_set);
                chk_set.or_with(frontier);
            }
            BitN col_mask;
            BitM ccur = chk_set;
            while (true) {
                int c = ccur.pop_lsb();
                if (c < 0) break;
                col_mask.or_with(check_vars_mask[c]);
            }
            std::vector<int> cols;
            while (true) {
                int j = col_mask.pop_lsb();
                if (j < 0) break;
                cols.push_back(j);
            }
            return cols;
        };

        BitN e_hat;
        int dim_k = 0;
        bool conv = exact_local_mwd_on_cols(syn, cols_at_hop(0), e_hat, dim_k);
        if (!conv) {
            conv = exact_local_mwd_on_cols(syn, cols_at_hop(1), e_hat, dim_k);
        }
        if (bp_fallback && (!conv || dim_k > max_exact_dim)) {
            BitN bp_e;
            if (run_bp_osd_fallback(syn, bp_e)) {
                if (!conv || make_key(bp_e) < make_key(e_hat)) {
                    e_hat = bp_e;
                    conv = true;
                }
            }
        }
        return {conv, e_hat};
    }

    std::vector<BitM> syndrome_groups(const BitM& syn) const {
        std::vector<BitM> groups;
        BitM fired = syn;
        while (!fired.is_zero()) {
            // min(fired) = lowest set bit
            int root = -1;
            for (int w = 0; w < MW; ++w) {
                if (fired.w[w]) { root = (w << 6) + __builtin_ctzll(fired.w[w]); break; }
            }
            fired.clear(root);
            BitM grp;
            grp.set(root);
            std::vector<int> todo = {root};
            while (!todo.empty()) {
                int d = todo.back();
                todo.pop_back();
                BitM ball;
                ball.set(d);
                BitM frontier;
                frontier.set(d);
                for (int r = 0; r < det_range; ++r) {
                    BitM nxt;
                    BitM fcur = frontier;
                    while (true) {
                        int v = fcur.pop_lsb();
                        if (v < 0) break;
                        nxt.or_with(det_nbr_mask[v]);
                    }
                    frontier = nxt.and_not(ball);
                    ball.or_with(frontier);
                }
                BitM hit = ball & fired;
                while (true) {
                    int w = hit.pop_lsb();
                    if (w < 0) break;
                    fired.clear(w);
                    grp.set(w);
                    todo.push_back(w);
                }
            }
            groups.push_back(grp);
        }
        return groups;
    }

    BitM apply_chk_perm(const BitM& g, int h_idx) const {
        BitM out;
        const auto& cp = chk_perms[h_idx];
        BitM cur = g;
        while (true) {
            int b = cur.pop_lsb();
            if (b < 0) break;
            out.set(cp[b]);
        }
        return out;
    }

    BitN apply_mech_perm(const BitN& e, const std::vector<int>& mp) const {
        BitN out;
        BitN cur = e;
        while (true) {
            int b = cur.pop_lsb();
            if (b < 0) break;
            out.set(mp[b]);
        }
        return out;
    }

    void fast_eq_decode(const BitM& syn, bool& out_ok, BitN& out_e, bool& out_ambig) {
        if (syn.is_zero()) {
            out_ok = true;
            out_e.zero();
            out_ambig = false;
            return;
        }
        auto grps = syndrome_groups(syn);
        BitN total_e;
        bool conv_all = true;
        bool ambig = false;
        std::vector<int> stab_hs;
        for (const BitM& g : grps) {
            bool has_best = false;
            BitM best_s;
            int best_h = 0;
            stab_hs.clear();
            for (int h_idx = 0; h_idx < group_order; ++h_idx) {
                BitM cand = apply_chk_perm(g, h_idx);
                if (!has_best || cand < best_s) {
                    has_best = true;
                    best_s = cand;
                    best_h = h_idx;
                    stab_hs.clear();
                    stab_hs.push_back(h_idx);
                } else if (cand == best_s) {
                    stab_hs.push_back(h_idx);
                }
            }
            auto it = star_cache.find(best_s);
            if (it == star_cache.end()) {
                auto dec_res = decode_local_mwd(best_s);
                bool ok_s = dec_res.first && (syndrome_of(dec_res.second) == best_s);
                it = star_cache.emplace(best_s, std::make_pair(ok_s, dec_res.second)).first;
            }
            bool ok_star = it->second.first;
            const BitN& e_star = it->second.second;
            if (!ok_star) {
                conv_all = false;
                continue;
            }
            if (stab_hs.size() > 1) {
                const auto& h0_inv = mech_invs[best_h];
                BitK base_obs = observable_of(e_star);
                BitN pulled = apply_mech_perm(e_star, h0_inv);
                for (size_t si = 1; si < stab_hs.size(); ++si) {
                    BitN conj = apply_mech_perm(pulled, mech_perms[stab_hs[si]]);
                    if (observable_of(conj) != base_obs) {
                        ambig = true;
                        break;
                    }
                }
            }
            total_e.xor_with(apply_mech_perm(e_star, mech_invs[best_h]));
        }
        out_ok = conv_all && (syndrome_of(total_e) == syn);
        out_e = total_e;
        out_ambig = ambig;
    }

    struct FailWitness {
        std::vector<int> mechs;
        uint64_t obs = 0;
        bool conv = false;
        bool ambig = false;
    };

    int run(
        int orbit_start,
        int orbit_end,
        int subshard_idx,
        int subshard_mod,
        int subshard_depth,
        int64_t budget_cap,
        bool decode_failures_only,
        int max_witnesses_per_size,
        const std::string& out_path
    ) {
        if (subshard_mod < 1 || subshard_idx < 0 || subshard_idx >= subshard_mod) {
            throw std::runtime_error("INVALID-SHARD-CONFIG");
        }
        if ((subshard_depth != 2 && subshard_depth != 3 && subshard_depth != 4) ||
            (subshard_depth >= 3 && max_cluster_size < subshard_depth)) {
            throw std::runtime_error("INVALID-SUBSHARD-DEPTH");
        }
        if (max_witnesses_per_size < 0) {
            throw std::runtime_error("INVALID-WITNESS-CAP");
        }
        int o_lo = std::max(0, orbit_start);
        int o_hi = std::min(num_orbits, orbit_end < 0 ? num_orbits : orbit_end);

        std::vector<U256> checked_counts(max_cluster_size + 1);
        std::vector<U256> failing_counts(max_cluster_size + 1);
        std::vector<U256> checked_weights(max_cluster_size + 1);
        std::vector<U256> failing_weights(max_cluster_size + 1);

        bool has_ff = false;
        int ff_size = max_cluster_size + 1;
        std::vector<int> ff_mechs;
        uint64_t ff_obs = 0;
        bool ff_conv = false;
        int64_t total_raw = 0;
        std::vector<std::vector<FailWitness>> witnesses_by_size(max_cluster_size + 1);

        int cluster_buf[32];

        auto obs_to_u64 = [&](const BitK& k) -> uint64_t {
            return k.w[0];
        };

        auto record_witness = [&](int s, const std::vector<int>& sorted_mechs, uint64_t obs, bool conv, bool ambig_flag) {
            if (max_witnesses_per_size <= 0) return;
            auto& vec = witnesses_by_size[s];
            const size_t cap = static_cast<size_t>(max_witnesses_per_size);
            if (vec.size() >= cap && !(sorted_mechs < vec.back().mechs)) return;
            for (const auto& existing : vec) {
                if (existing.mechs == sorted_mechs) return;
            }
            FailWitness fw{sorted_mechs, obs, conv, ambig_flag};
            auto pos = std::lower_bound(
                vec.begin(),
                vec.end(),
                fw,
                [](const FailWitness& a, const FailWitness& b) { return a.mechs < b.mechs; }
            );
            vec.insert(pos, std::move(fw));
            if (vec.size() > cap) vec.pop_back();
        };

        auto process_cluster = [&](int a, int orb_size, int s) {
            ++total_raw;
            if (total_raw > budget_cap) {
                throw std::runtime_error("CLUSTER-BUDGET-EXCEEDED");
            }
            int cnt_in_a = 0;
            uint64_t prod_num_u64 = 1;
            bool use_u256_prod = false;
            U256 w_prod = U256::from_u64(1);
            BitN mask;
            for (int idx = 0; idx < s; ++idx) {
                int j = cluster_buf[idx];
                if (mech_to_orbit[j] == a) ++cnt_in_a;
                mask.set(j);
                uint64_t pn = p_num[j];
                if (!use_u256_prod) {
                    unsigned __int128 p128 = static_cast<unsigned __int128>(prod_num_u64) * pn;
                    if (p128 <= std::numeric_limits<uint64_t>::max()) {
                        prod_num_u64 = static_cast<uint64_t>(p128);
                    } else {
                        w_prod = U256::from_u64(prod_num_u64);
                        w_prod.mul_u64(pn);
                        use_u256_prod = true;
                    }
                } else {
                    w_prod.mul_u64(pn);
                }
            }
            if (!use_u256_prod) w_prod = U256::from_u64(prod_num_u64);

            uint64_t mult_scaled = (static_cast<uint64_t>(orb_size) * mult_lcm) / static_cast<uint64_t>(cnt_in_a);
            checked_counts[s].add(U256::from_u64(mult_scaled));
            U256 cw_term = w_prod;
            cw_term.mul_u64(mult_scaled);
            checked_weights[s].add(cw_term);

            if (decode_failures_only && s == max_cluster_size) return;

            BitM syn = syndrome_of(mask);
            bool syn_ok = false, ambig = false;
            BitN e_hat;
            fast_eq_decode(syn, syn_ok, e_hat, ambig);
            if (!ambig) {
                BitN res_e = mask;
                res_e.xor_with(e_hat);
                BitK res_obs = observable_of(res_e);
                bool failed = (!syn_ok) || (!res_obs.is_zero());
                if (failed) {
                    failing_counts[s].add(U256::from_u64(mult_scaled));
                    failing_weights[s].add(cw_term);
                    uint64_t robs = obs_to_u64(res_obs);
                    if (!has_ff || s < ff_size) {
                        has_ff = true;
                        ff_size = s;
                        ff_mechs.assign(cluster_buf, cluster_buf + s);
                        ff_obs = robs;
                        ff_conv = syn_ok;
                    }
                    if (max_witnesses_per_size > 0) {
                        std::vector<int> sme(cluster_buf, cluster_buf + s);
                        std::sort(sme.begin(), sme.end());
                        record_witness(s, sme, robs, syn_ok, false);
                    }
                }
            } else {
                uint64_t unit_scaled = mult_lcm / static_cast<uint64_t>(cnt_in_a);
                U256 u_w = w_prod;
                u_w.mul_u64(unit_scaled);
                for (int g_idx : orb_coset_reps[a]) {
                    BitN g_mask = apply_mech_perm(mask, mech_perms[g_idx]);
                    BitM g_syn = syndrome_of(g_mask);
                    bool g_ok = false, g_amb = false;
                    BitN g_e;
                    fast_eq_decode(g_syn, g_ok, g_e, g_amb);
                    BitN g_res = g_mask;
                    g_res.xor_with(g_e);
                    BitK g_obs = observable_of(g_res);
                    if (!g_ok || !g_obs.is_zero()) {
                        failing_counts[s].add(U256::from_u64(unit_scaled));
                        failing_weights[s].add(u_w);
                        uint64_t gobs = obs_to_u64(g_obs);
                        if (!has_ff || s < ff_size || max_witnesses_per_size > 0) {
                            std::vector<int> g_cl;
                            g_cl.reserve(s);
                            for (int idx = 0; idx < s; ++idx) {
                                g_cl.push_back(mech_perms[g_idx][cluster_buf[idx]]);
                            }
                            std::sort(g_cl.begin(), g_cl.end());
                            if (!has_ff || s < ff_size) {
                                has_ff = true;
                                ff_size = s;
                                ff_mechs = g_cl;
                                ff_obs = gobs;
                                ff_conv = g_ok;
                            }
                            if (max_witnesses_per_size > 0) {
                                record_witness(s, g_cl, gobs, g_ok, true);
                            }
                        }
                    }
                }
            }
        };

        auto extend = [&](auto& self, int a, int orb_size, int depth, BitN ext, const BitN& closed) -> void {
            process_cluster(a, orb_size, depth);
            if (depth == max_cluster_size) return;
            while (true) {
                int w = ext.pop_lsb();
                if (w < 0) break;
                BitN new_b = (adj_mask[w] & elig_mask[a]).and_not(closed);
                cluster_buf[depth] = w;
                self(self, a, orb_size, depth + 1, ext | new_b, closed | new_b);
            }
        };

        for (int a = o_lo; a < o_hi; ++a) {
            int r_a = orb_roots[a];
            int orb_size = orb_sizes[a];
            if (subshard_idx == 0) {
                cluster_buf[0] = r_a;
                process_cluster(a, orb_size, 1);
            }
            if (max_cluster_size >= 2) {
                BitN first_mask = adj_mask[r_a] & elig_mask[a];
                std::vector<int> first_sorted;
                {
                    BitN tmp = first_mask;
                    while (true) {
                        int u = tmp.pop_lsb();
                        if (u < 0) break;
                        first_sorted.push_back(u);
                    }
                }
                BitN ext_top = first_mask;
                BitN closed_top = first_mask;
                closed_top.set(r_a);
                cluster_buf[0] = r_a;
                if (subshard_depth == 2) {
                    for (size_t bi = 0; bi < first_sorted.size(); ++bi) {
                        int w = first_sorted[bi];
                        ext_top.clear(w);
                        if (static_cast<int>(bi % static_cast<size_t>(subshard_mod)) == subshard_idx) {
                            BitN new_b = (adj_mask[w] & elig_mask[a]).and_not(closed_top);
                            cluster_buf[1] = w;
                            extend(extend, a, orb_size, 2, ext_top | new_b, closed_top | new_b);
                        }
                    }
                } else if (subshard_depth == 3) {
                    uint64_t pair_idx = 0;
                    for (size_t bi = 0; bi < first_sorted.size(); ++bi) {
                        int w = first_sorted[bi];
                        ext_top.clear(w);
                        BitN new_w = (adj_mask[w] & elig_mask[a]).and_not(closed_top);
                        BitN ext2 = ext_top | new_w;
                        BitN closed2 = closed_top | new_w;
                        cluster_buf[1] = w;
                        if (static_cast<int>(bi % static_cast<size_t>(subshard_mod)) == subshard_idx) {
                            process_cluster(a, orb_size, 2);
                        }
                        BitN ext2_cur = ext2;
                        BitN tmp2 = ext2;
                        while (true) {
                            int v = tmp2.pop_lsb();
                            if (v < 0) break;
                            ext2_cur.clear(v);
                            if (static_cast<int>(pair_idx % static_cast<uint64_t>(subshard_mod)) == subshard_idx) {
                                BitN new_v = (adj_mask[v] & elig_mask[a]).and_not(closed2);
                                cluster_buf[2] = v;
                                extend(extend, a, orb_size, 3, ext2_cur | new_v, closed2 | new_v);
                            }
                            ++pair_idx;
                        }
                    }
                } else {
                    uint64_t pair_idx = 0;
                    uint64_t triple_idx = 0;
                    for (size_t bi = 0; bi < first_sorted.size(); ++bi) {
                        int w = first_sorted[bi];
                        ext_top.clear(w);
                        BitN new_w = (adj_mask[w] & elig_mask[a]).and_not(closed_top);
                        BitN ext2 = ext_top | new_w;
                        BitN closed2 = closed_top | new_w;
                        cluster_buf[1] = w;
                        if (static_cast<int>(bi % static_cast<size_t>(subshard_mod)) == subshard_idx) {
                            process_cluster(a, orb_size, 2);
                        }
                        BitN ext2_cur = ext2;
                        BitN tmp2 = ext2;
                        while (true) {
                            int v = tmp2.pop_lsb();
                            if (v < 0) break;
                            ext2_cur.clear(v);
                            BitN new_v = (adj_mask[v] & elig_mask[a]).and_not(closed2);
                            BitN ext3 = ext2_cur | new_v;
                            BitN closed3 = closed2 | new_v;
                            cluster_buf[2] = v;
                            if (static_cast<int>(pair_idx % static_cast<uint64_t>(subshard_mod)) == subshard_idx) {
                                process_cluster(a, orb_size, 3);
                            }
                            ++pair_idx;
                            BitN ext3_cur = ext3;
                            BitN tmp3 = ext3;
                            while (true) {
                                int u = tmp3.pop_lsb();
                                if (u < 0) break;
                                ext3_cur.clear(u);
                                if (static_cast<int>(triple_idx % static_cast<uint64_t>(subshard_mod)) == subshard_idx) {
                                    BitN new_u = (adj_mask[u] & elig_mask[a]).and_not(closed3);
                                    cluster_buf[3] = u;
                                    extend(extend, a, orb_size, 4, ext3_cur | new_u, closed3 | new_u);
                                }
                                ++triple_idx;
                            }
                        }
                    }
                }
            }
        }

        // Write exact rational string output (`num/den` reduced in Python on ingest)
        std::ostringstream out;
        out << "{\n";
        out << "  \"schema\": \"ftqc_decoders-cluster-orbit-shard-1\",\n";
        out << "  \"accel_backend\": \"cpp17_exact_int\",\n";
        out << "  \"problem_sha256\": " << json_escape(problem_sha256) << ",\n";
        out << "  \"orbit_start\": " << o_lo << ",\n";
        out << "  \"orbit_end\": " << o_hi << ",\n";
        out << "  \"num_orbits\": " << num_orbits << ",\n";
        out << "  \"group_order\": " << group_order << ",\n";
        out << "  \"subshard_idx\": " << subshard_idx << ",\n";
        out << "  \"subshard_mod\": " << subshard_mod << ",\n";
        out << "  \"subshard_depth\": " << subshard_depth << ",\n";
        out << "  \"detector_range\": " << det_range << ",\n";
        out << "  \"mechanism_radius\": " << mech_radius << ",\n";
        out << "  \"interaction_degree\": " << degree << ",\n";
        out << "  \"max_cluster_size\": " << max_cluster_size << ",\n";
        out << "  \"decode_failures_only\": " << (decode_failures_only ? "true" : "false") << ",\n";
        out << "  \"noise\": " << json_escape(noise) << ",\n";
        out << "  \"raw_clusters_enumerated\": " << total_raw << ",\n";
        out << "  \"syndrome_cache_size\": " << star_cache.size() << ",\n";

        auto emit_map = [&](const char* key, const std::vector<U256>& nums, bool is_weight) {
            out << "  \"" << key << "\": {";
            U256 den_pow = U256::from_u64(mult_lcm);
            for (int s = 1; s <= max_cluster_size; ++s) {
                if (is_weight) den_pow.mul_u64(lcm_den);
                if (s > 1) out << ", ";
                out << "\"" << s << "\": \"" << nums[s].to_dec() << "/" << den_pow.to_dec() << "\"";
            }
            out << "},\n";
        };
        emit_map("checked_counts", checked_counts, false);
        emit_map("failing_counts", failing_counts, false);
        emit_map("checked_weights", checked_weights, true);
        emit_map("failing_weights", failing_weights, true);

        if (!has_ff) {
            out << "  \"first_failure\": null";
        } else {
            out << "  \"first_failure\": {\"size\": " << ff_size << ", \"mechanisms\": [";
            for (size_t i = 0; i < ff_mechs.size(); ++i) {
                if (i > 0) out << ", ";
                out << ff_mechs[i];
            }
            out << "], \"residual_observable\": " << ff_obs << ", \"converged\": " << (ff_conv ? "true" : "false") << "}";
        }
        if (max_witnesses_per_size > 0) {
            out << ",\n  \"failing_witnesses_by_size\": {";
            for (int s = 1; s <= max_cluster_size; ++s) {
                if (s > 1) out << ", ";
                out << "\"" << s << "\": [";
                const auto& vec = witnesses_by_size[s];
                for (size_t wi = 0; wi < vec.size(); ++wi) {
                    if (wi > 0) out << ", ";
                    out << "{\"mechanisms\": [";
                    for (size_t mi = 0; mi < vec[wi].mechs.size(); ++mi) {
                        if (mi > 0) out << ", ";
                        out << vec[wi].mechs[mi];
                    }
                    out << "], \"residual_observable\": " << vec[wi].obs
                        << ", \"converged\": " << (vec[wi].conv ? "true" : "false")
                        << ", \"ambiguous_coset\": " << (vec[wi].ambig ? "true" : "false") << "}";
                }
                out << "]";
            }
            out << "}\n";
        } else {
            out << "\n";
        }
        out << "}\n";

        std::string tmp_out = out_path + ".tmp";
        {
            std::ofstream ofs(tmp_out, std::ios::out | std::ios::trunc);
            if (!ofs) throw std::runtime_error("Cannot open output file: " + tmp_out);
            ofs << out.str();
        }
        if (std::rename(tmp_out.c_str(), out_path.c_str()) != 0) {
            throw std::runtime_error("Failed atomic rename to " + out_path);
        }
        return 0;
    }
};

} // namespace

int main(int argc, char** argv) {
    std::string spec_path, out_path;
    int orbit_start = 0, orbit_end = -1, sub_idx = 0, sub_mod = 1, sub_depth = 2, max_wits = 0;
    int64_t budget_cap = 500000000LL;
    bool dec_fail_only = false;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--spec" && i + 1 < argc) spec_path = argv[++i];
        else if (a == "-o" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--orbit-start" && i + 1 < argc) orbit_start = std::stoi(argv[++i]);
        else if (a == "--orbit-end" && i + 1 < argc) orbit_end = std::stoi(argv[++i]);
        else if (a == "--subshard-idx" && i + 1 < argc) sub_idx = std::stoi(argv[++i]);
        else if (a == "--subshard-mod" && i + 1 < argc) sub_mod = std::stoi(argv[++i]);
        else if (a == "--subshard-depth" && i + 1 < argc) sub_depth = std::stoi(argv[++i]);
        else if (a == "--budget-cap" && i + 1 < argc) budget_cap = std::stoll(argv[++i]);
        else if (a == "--max-witnesses-per-size" && i + 1 < argc) max_wits = std::stoi(argv[++i]);
        else if (a == "--decode-failures-only") dec_fail_only = true;
        else {
            std::cerr << "Unknown arg: " << a << "\n";
            return 2;
        }
    }
    if (spec_path.empty() || out_path.empty()) {
        std::cerr << "Usage: orbit_cluster_enum --spec SPEC.json -o OUT.json [options]\n";
        return 2;
    }

    std::ifstream ifs(spec_path);
    if (!ifs) {
        std::cerr << "Cannot read spec: " << spec_path << "\n";
        return 2;
    }
    std::ostringstream buf;
    buf << ifs.rdbuf();
    std::string content = buf.str();

    try {
        JsonParser parser(content);
        JsonVal j = parser.parse();
        int m = static_cast<int>(j.at("num_checks").ival);
        int n = static_cast<int>(j.at("num_mechanisms").ival);
        int k = static_cast<int>(j.at("num_observables").ival);
        if (m <= 512 && n <= 2048 && k <= 64) {
            OrbitClusterSolver<8, 32, 1> s;
            s.load(j);
            return s.run(orbit_start, orbit_end, sub_idx, sub_mod, sub_depth, budget_cap, dec_fail_only, max_wits, out_path);
        } else if (m <= 1024 && n <= 5120 && k <= 128) {
            OrbitClusterSolver<16, 80, 2> s;
            s.load(j);
            return s.run(orbit_start, orbit_end, sub_idx, sub_mod, sub_depth, budget_cap, dec_fail_only, max_wits, out_path);
        } else if (m <= 2048 && n <= 10240 && k <= 256) {
            OrbitClusterSolver<32, 160, 4> s;
            s.load(j);
            return s.run(orbit_start, orbit_end, sub_idx, sub_mod, sub_depth, budget_cap, dec_fail_only, max_wits, out_path);
        } else {
            std::cerr << "Dimensions exceed maximum supported (M=" << m << ", N=" << n << ", K=" << k << ")\n";
            return 2;
        }
    } catch (const std::exception& ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
}
