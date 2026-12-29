// Zero-dependency self-contained C++17 Proofreader (Verified-Proposal Decoder Stage)
// for BootLoops ftqc_decoders (PV1 + PV2 close-out, zero IEEE-754 floats).
//
// Soundness Invariants:
//   * C1 (ExactArbiter): Extended-codomain (best_valid, best_cost) incumbent; load-time
//     UB-free check W[j] >= 1 and sum(W) <= INT64_MAX; GF(2) parity verified strictly on
//     the unfiltered, unprojected sector DEM; mod-2 deduplication of sparse index lists;
//     strict integer comparison (cand.cost < best_cost && best_cost - cand.cost > min_margin).
//   * C2 (Dominance): Horizon >= 1 V3 evaluates the guaranteed VW window proposal anchored
//     strictly on the original Stage-1 incumbent (s, c0).
//   * C3 (O-pin / V-pin): Appended observable row o_b is exempt from dense_row_limit and
//     updates max_c_deg; V-pin asserts P1 cap P0 = empty, eliminates variables exactly, and
//     checks degree-0 rows for UNSAT (s_r == 1) before connected-component dispatch.
//   * C4 (Zero-Float Integer Trees): Pure int64_t feature vector + int64_t thresholds +
//     int64_t leaf scores with UB-free Step-0 model validator (WF-1..WF-5).
//   * C5 (Pluggable Host & CLI): run_proofreader_session<HostT> delegates base solving and
//     proposal generation to the host; header implements no base decoder.
//   * C6 (Mechanism-Flip Repair pr_sf): Flip fault mechanisms t in GF(2)^N, decode
//     s_prime = s ^ H*t, repair e_hat = t ^ e_prime, verify H*e_hat == s, score cost(e_hat).

#ifndef BOOTLOOPS_FTQC_PROOFREADER_HPP
#define BOOTLOOPS_FTQC_PROOFREADER_HPP

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <numeric>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace bootloops_proofreader {

constexpr int kNumShotFeatures = 20;

enum class StageId : int64_t {
    Empty = 0,
    W1 = 1,
    S0 = 2,
    S1 = 3,
    S2aEarly = 4,
    S2a = 5,
    S2b = 6,
    S2c = 7,
    Unsolved = 8,
};

enum class ProposalKind : int32_t {
    None = 0,
    OPin = 1,
    VPinTopAbs = 2,
    VPinDisagree = 3,
    WindowBfs = 4,
    WindowIndex = 5,
    VarSerialDmem = 6,
    VarParNoEarly = 7,
    VarBpOsdFull = 8,
    ExplicitVPin = 9,
    SyndromeFlip = 10,
    TelescopeArb = 11,
};

// Pure int64_t feature vector (C4 Part B: zero IEEE-754 inputs).
struct ShotFeatures {
    int64_t f[kNumShotFeatures] = {};
    //  0: stage_id (StageId)
    //  1: s0_valid (0/1)
    //  2: s1_converged (0/1)
    //  3: s3_improved (0/1)
    //  4: n_valid_legs
    //  5: n_legs_run
    //  6: max_cl0
    //  7: min_unsat
    //  8: fired_dets
    //  9: c0_weight (||c0||_0)
    // 10: c0_cost_k (K(c0) / 1000)
    // 11: weight_excess (||c0||_0 - fired_dets / 3)
    // 12: n_distinct_leg_costs
    // 13: leg_cost_gap_k ((second_best_leg - best_leg) / 1000, or -1)
    // 14: c0_vs_best_leg_gap_k ((best_leg - K(c0)) / 1000, or 0)
    // 15: n_disagree_vars
    // 16: fired_early_third
    // 17: fired_mid_third
    // 18: fired_late_third
    // 19: obs0_bit (obs(c0) & 1)
};

// ---------- C4: Zero-Float Integer Decision Tree Ensemble ----------
struct IntTreeNode {
    int32_t feat_idx;
    int64_t threshold;
    int32_t left;
    int32_t right;
    int64_t leaf_val;
};

struct IntTreeModel {
    const char *manifest_sha256 = "";
    int32_t n_features = kNumShotFeatures;
    int32_t n_trees = 0;
    int32_t n_nodes = 0;
    int64_t bias = 0;
    const int32_t *tree_roots = nullptr;
    const IntTreeNode *nodes = nullptr;
};

// Owning storage for JSON-loaded integer tree models (UHR_PROOFREAD_MODEL_FILE).
struct OwnedIntTreeModel {
    std::string name;
    std::string manifest_sha256;
    int32_t n_features = kNumShotFeatures;
    int64_t bias = 0;
    std::vector<int32_t> tree_roots;
    std::vector<IntTreeNode> nodes;

    IntTreeModel view() const {
        IntTreeModel m;
        m.manifest_sha256 = manifest_sha256.c_str();
        m.n_features = n_features;
        m.n_trees = static_cast<int32_t>(tree_roots.size());
        m.n_nodes = static_cast<int32_t>(nodes.size());
        m.bias = bias;
        m.tree_roots = tree_roots.empty() ? nullptr : tree_roots.data();
        m.nodes = nodes.empty() ? nullptr : nodes.data();
        return m;
    }
};

struct LoadedIntTreeSet {
    std::string manifest_sha256;
    bool example_only = false;
    bool is_default = false;
    std::vector<OwnedIntTreeModel> models;

    const OwnedIntTreeModel *find(const std::string &name) const {
        for (const auto &m : models) {
            if (m.name == name) return &m;
        }
        return nullptr;
    }
};

// Step-0 UB-free validator (C4 WF-1..WF-5): verifies acyclicity, valid indices,
// no leaf == INT64_MIN, and cumulative L1 leaf bound + |bias| <= INT64_MAX.
inline bool validate_int_tree_model(const IntTreeModel &m, std::string *err = nullptr) {
    auto fail = [&](const std::string &msg) {
        if (err) *err = msg;
        return false;
    };
    if (m.n_features <= 0 || m.n_features > kNumShotFeatures) {
        return fail("invalid n_features");
    }
    if (m.n_trees < 0 || m.n_nodes < 0) return fail("negative tree/node count");
    if (m.bias == std::numeric_limits<int64_t>::min()) return fail("bias == INT64_MIN");
    if (m.n_trees == 0) return true;
    if (!m.tree_roots || !m.nodes) return fail("null tree pointers");
    int64_t acc_bound = (m.bias < 0) ? -m.bias : m.bias;

    std::vector<uint8_t> color(static_cast<size_t>(m.n_nodes), 0);
    for (int32_t t = 0; t < m.n_trees; ++t) {
        int32_t root = m.tree_roots[t];
        if (root < 0 || root >= m.n_nodes) return fail("tree root out of range");
        int64_t tree_max_abs = 0;
        std::vector<std::pair<int32_t, int>> stk;
        stk.push_back({root, 0});
        while (!stk.empty()) {
            auto &top = stk.back();
            int32_t u = top.first;
            int state = top.second;
            if (state == 0) {
                if (color[static_cast<size_t>(u)] == 1) return fail("cycle detected in decision tree");
                if (color[static_cast<size_t>(u)] == 2) {
                    stk.pop_back();
                    continue;
                }
                color[static_cast<size_t>(u)] = 1;
                const IntTreeNode &nd = m.nodes[u];
                if (nd.feat_idx == -1) {
                    if (nd.leaf_val == std::numeric_limits<int64_t>::min()) {
                        return fail("leaf_val == INT64_MIN");
                    }
                    int64_t av = (nd.leaf_val < 0) ? -nd.leaf_val : nd.leaf_val;
                    if (av > tree_max_abs) tree_max_abs = av;
                    color[static_cast<size_t>(u)] = 2;
                    stk.pop_back();
                } else {
                    if (nd.feat_idx < 0 || nd.feat_idx >= m.n_features) {
                        return fail("feat_idx out of range");
                    }
                    if (nd.left < 0 || nd.left >= m.n_nodes || nd.right < 0 || nd.right >= m.n_nodes) {
                        return fail("child index out of range");
                    }
                    top.second = 1;
                    stk.push_back({nd.left, 0});
                }
            } else if (state == 1) {
                top.second = 2;
                stk.push_back({m.nodes[u].right, 0});
            } else {
                color[static_cast<size_t>(u)] = 2;
                stk.pop_back();
            }
        }
        std::fill(color.begin(), color.end(), 0);
        if (tree_max_abs > std::numeric_limits<int64_t>::max() - acc_bound) {
            return fail("cumulative L1 leaf bound overflows int64_t");
        }
        acc_bound += tree_max_abs;
    }
    return true;
}

inline int64_t eval_int_tree_ensemble(const IntTreeModel &m, const ShotFeatures &sf) {
    int64_t sum = m.bias;
    for (int32_t t = 0; t < m.n_trees; ++t) {
        int32_t u = m.tree_roots[t];
        while (true) {
            const IntTreeNode &nd = m.nodes[u];
            if (nd.feat_idx < 0) {
                sum += nd.leaf_val;
                break;
            }
            u = (sf.f[nd.feat_idx] <= nd.threshold) ? nd.left : nd.right;
        }
    }
    return sum;
}

// Strict zero-float minimal JSON reader for bootloops-proofreader-int-trees-1.
namespace detail_json {
struct Cursor {
    const std::string &s;
    size_t p = 0;
    void ws() {
        while (p < s.size() && (s[p] == 32 || s[p] == 9 || s[p] == 10 || s[p] == 13)) ++p;
    }
    void expect(char c) {
        ws();
        if (p >= s.size() || s[p] != c) {
            throw std::runtime_error(std::string("JSON parse error: expected ") + c);
        }
        ++p;
    }
    bool consume(char c) {
        ws();
        if (p < s.size() && s[p] == c) { ++p; return true; }
        return false;
    }
    std::string parse_str() {
        ws();
        expect(34);
        std::string out;
        while (p < s.size() && s[p] != 34) {
            char ch = s[p++];
            if (ch == 92) {
                if (p >= s.size()) throw std::runtime_error("JSON bad escape");
                char e = s[p++];
                if (e == 34 || e == 92 || e == 47) out.push_back(e);
                else if (e == 110) out.push_back(10);
                else if (e == 114) out.push_back(13);
                else if (e == 116) out.push_back(9);
                else out.push_back(e);
            } else {
                out.push_back(ch);
            }
        }
        expect(34);
        return out;
    }
    int64_t parse_i64() {
        ws();
        size_t beg = p;
        if (p < s.size() && s[p] == 45) ++p;
        if (p >= s.size() || !std::isdigit(static_cast<unsigned char>(s[p]))) {
            throw std::runtime_error("JSON parse error: expected integer");
        }
        while (p < s.size() && std::isdigit(static_cast<unsigned char>(s[p]))) ++p;
        if (p < s.size() && (s[p] == 46 || s[p] == 101 || s[p] == 69)) {
            throw std::runtime_error("JSON parse error: non-integer literal forbidden in model file");
        }
        std::string tok = s.substr(beg, p - beg);
        char *endp = nullptr;
        errno = 0;
        long long v = std::strtoll(tok.c_str(), &endp, 10);
        if (errno != 0 || endp != tok.c_str() + tok.size()) {
            throw std::runtime_error("JSON parse error: int64 overflow: " + tok);
        }
        return static_cast<int64_t>(v);
    }
    bool parse_bool() {
        ws();
        if (s.compare(p, 4, "true") == 0) { p += 4; return true; }
        if (s.compare(p, 5, "false") == 0) { p += 5; return false; }
        throw std::runtime_error("JSON parse error: expected bool");
    }
    void skip_val() {
        ws();
        if (p >= s.size()) throw std::runtime_error("JSON parse error: unexpected EOF");
        char c = s[p];
        if (c == 34) { (void)parse_str(); }
        else if (c == 123) {
            ++p;
            if (consume(125)) return;
            while (true) {
                (void)parse_str();
                expect(58);
                skip_val();
                if (!consume(44)) { expect(125); break; }
            }
        } else if (c == 91) {
            ++p;
            if (consume(93)) return;
            while (true) {
                skip_val();
                if (!consume(44)) { expect(93); break; }
            }
        } else if (c == 116) {
            if (s.compare(p, 4, "true") != 0) throw std::runtime_error("JSON bad literal");
            p += 4;
        } else if (c == 102) {
            if (s.compare(p, 5, "false") != 0) throw std::runtime_error("JSON bad literal");
            p += 5;
        } else if (c == 110) {
            if (s.compare(p, 4, "null") != 0) throw std::runtime_error("JSON bad literal");
            p += 4;
        } else {
            (void)parse_i64();
        }
    }
    OwnedIntTreeModel parse_model() {
        OwnedIntTreeModel m;
        expect(123);
        if (consume(125)) return m;
        while (true) {
            std::string k = parse_str();
            expect(58);
            if (k == "name") m.name = parse_str();
            else if (k == "manifest_sha256") m.manifest_sha256 = parse_str();
            else if (k == "n_features") m.n_features = static_cast<int32_t>(parse_i64());
            else if (k == "bias") m.bias = parse_i64();
            else if (k == "tree_roots") {
                expect(91);
                if (!consume(93)) {
                    while (true) {
                        m.tree_roots.push_back(static_cast<int32_t>(parse_i64()));
                        if (!consume(44)) { expect(93); break; }
                    }
                }
            } else if (k == "nodes") {
                expect(91);
                if (!consume(93)) {
                    while (true) {
                        expect(91);
                        int32_t fi = static_cast<int32_t>(parse_i64()); expect(44);
                        int64_t thr = parse_i64(); expect(44);
                        int32_t lf = static_cast<int32_t>(parse_i64()); expect(44);
                        int32_t rt = static_cast<int32_t>(parse_i64()); expect(44);
                        int64_t lv = parse_i64(); expect(93);
                        m.nodes.push_back(IntTreeNode{fi, thr, lf, rt, lv});
                        if (!consume(44)) { expect(93); break; }
                    }
                }
            } else {
                skip_val();
            }
            if (!consume(44)) { expect(125); break; }
        }
        return m;
    }
};
} // namespace detail_json

inline LoadedIntTreeSet load_int_tree_json_file(const std::string &path) {
    std::ifstream fin(path);
    if (!fin) throw std::runtime_error("Cannot open UHR_PROOFREAD_MODEL_FILE: " + path);
    std::ostringstream oss;
    oss << fin.rdbuf();
    std::string txt = oss.str();
    detail_json::Cursor cur{txt, 0};
    LoadedIntTreeSet out;
    cur.expect(123);
    if (!cur.consume(125)) {
        while (true) {
            std::string k = cur.parse_str();
            cur.expect(58);
            if (k == "manifest_sha256") out.manifest_sha256 = cur.parse_str();
            else if (k == "example_only") out.example_only = cur.parse_bool();
            else if (k == "is_default") out.is_default = cur.parse_bool();
            else if (k == "models") {
                cur.expect(91);
                if (!cur.consume(93)) {
                    while (true) {
                        OwnedIntTreeModel om = cur.parse_model();
                        if (om.manifest_sha256.empty()) om.manifest_sha256 = out.manifest_sha256;
                        std::string err;
                        if (!validate_int_tree_model(om.view(), &err)) {
                            throw std::runtime_error("Invalid IntTreeModel " + om.name + ": " + err);
                        }
                        out.models.push_back(std::move(om));
                        if (!cur.consume(44)) { cur.expect(93); break; }
                    }
                }
            } else {
                cur.skip_val();
            }
            if (!cur.consume(44)) { cur.expect(125); break; }
        }
    }
    return out;
}

// ---------- C1: Exact Integer DEM & Arbiter ----------
struct ArbiterDem {
    int n_c = 0;
    int n_v = 0;
    int n_obs = 0;
    int now = 1;
    std::vector<size_t> v_ptr;
    std::vector<int> v_checks;
    std::vector<int64_t> w_int;
    std::vector<uint64_t> obs_words;

    void validate_weights_or_throw() const {
        if (static_cast<int>(w_int.size()) != n_v) {
            throw std::runtime_error("ArbiterDem: w_int size mismatch");
        }
        int64_t acc = 0;
        for (int v = 0; v < n_v; ++v) {
            int64_t w = w_int[static_cast<size_t>(v)];
            if (w < 1) {
                throw std::runtime_error("ArbiterDem: non-positive integer weight W_j < 1");
            }
            if (w > std::numeric_limits<int64_t>::max() - acc) {
                throw std::runtime_error("ArbiterDem: sum(W_j) exceeds INT64_MAX");
            }
            acc += w;
        }
    }
};

template <typename PtrT>
inline ArbiterDem make_arbiter_dem_from_csr(
    int n_c,
    int n_v,
    int n_obs,
    const std::vector<PtrT> &v_ptr,
    const std::vector<int> &v_checks,
    const std::vector<int64_t> &w_int,
    const std::vector<uint64_t> &obs_words
) {
    ArbiterDem ad;
    ad.n_c = n_c;
    ad.n_v = n_v;
    ad.n_obs = n_obs;
    ad.now = std::max(1, (n_obs + 63) / 64);
    ad.v_ptr.resize(v_ptr.size());
    for (size_t i = 0; i < v_ptr.size(); ++i) ad.v_ptr[i] = static_cast<size_t>(v_ptr[i]);
    ad.v_checks = v_checks;
    ad.w_int = w_int;
    ad.obs_words = obs_words;
    ad.validate_weights_or_throw();
    return ad;
}

struct EvalResult {
    bool valid = false;
    int64_t cost = 0;
    std::vector<uint64_t> obs;
};

inline std::vector<uint8_t> mod2_dedup_indices(const std::vector<int> &idxs, int n_v) {
    std::vector<uint8_t> e(static_cast<size_t>(n_v), 0);
    for (int v : idxs) {
        if (v >= 0 && v < n_v) e[static_cast<size_t>(v)] ^= 1;
    }
    return e;
}

class ExactArbiter {
public:
    explicit ExactArbiter(const ArbiterDem &dem) : dem_(dem) {
        dem_.validate_weights_or_throw();
        chk_buf_.assign(static_cast<size_t>(dem_.n_c), 0);
    }

    EvalResult evaluate(const std::vector<uint8_t> &target_syn, const std::vector<uint8_t> &e) const {
        EvalResult res;
        res.obs.assign(static_cast<size_t>(dem_.now), 0ULL);
        if (static_cast<int>(target_syn.size()) != dem_.n_c ||
            static_cast<int>(e.size()) != dem_.n_v) {
            return res;
        }
        std::fill(chk_buf_.begin(), chk_buf_.end(), 0);
        int64_t cost = 0;
        for (int v = 0; v < dem_.n_v; ++v) {
            if ((e[static_cast<size_t>(v)] & 1u) == 0u) continue;
            cost += dem_.w_int[static_cast<size_t>(v)];
            for (size_t ep = dem_.v_ptr[static_cast<size_t>(v)];
                 ep < dem_.v_ptr[static_cast<size_t>(v) + 1]; ++ep) {
                chk_buf_[static_cast<size_t>(dem_.v_checks[ep])] ^= 1u;
            }
            const uint64_t *ow = &dem_.obs_words[static_cast<size_t>(v) * static_cast<size_t>(dem_.now)];
            for (int w = 0; w < dem_.now; ++w) res.obs[static_cast<size_t>(w)] ^= ow[w];
        }
        bool parity_ok = true;
        for (int c = 0; c < dem_.n_c; ++c) {
            if ((chk_buf_[static_cast<size_t>(c)] & 1u) != (target_syn[static_cast<size_t>(c)] & 1u)) {
                parity_ok = false;
                break;
            }
        }
        if (dem_.n_obs > 0) {
            int rem = dem_.n_obs & 63;
            if (rem != 0) res.obs[static_cast<size_t>(dem_.now - 1)] &= ((1ULL << rem) - 1ULL);
        } else {
            std::fill(res.obs.begin(), res.obs.end(), 0ULL);
        }
        res.valid = parity_ok;
        res.cost = cost;
        return res;
    }

    void reset(const std::vector<uint8_t> &target_syn, const std::vector<uint8_t> &c0, bool c0_claimed_valid) {
        target_syn_ = target_syn;
        best_valid_ = false;
        best_cost_ = 0;
        best_e_ = c0;
        best_obs_.assign(static_cast<size_t>(dem_.now), 0ULL);
        if (c0_claimed_valid) {
            EvalResult r = evaluate(target_syn_, c0);
            if (r.valid) {
                best_valid_ = true;
                best_cost_ = r.cost;
                best_obs_ = std::move(r.obs);
            }
        }
    }

    bool consider(const std::vector<uint8_t> &cand_e, int64_t min_margin = 0, EvalResult *out_eval = nullptr) {
        EvalResult r = evaluate(target_syn_, cand_e);
        if (out_eval) *out_eval = r;
        if (!r.valid) return false;
        if (!best_valid_) {
            best_valid_ = true;
            best_cost_ = r.cost;
            best_e_ = cand_e;
            best_obs_ = std::move(r.obs);
            return true;
        }
        int64_t margin = (min_margin > 0) ? min_margin : 0;
        if (r.cost < best_cost_ && (best_cost_ - r.cost) > margin) {
            best_cost_ = r.cost;
            best_e_ = cand_e;
            best_obs_ = std::move(r.obs);
            return true;
        }
        return false;
    }

    bool force_accept_if_valid(const std::vector<uint8_t> &cand_e, EvalResult *out_eval = nullptr) {
        EvalResult r = evaluate(target_syn_, cand_e);
        if (out_eval) *out_eval = r;
        if (!r.valid) return false;
        best_valid_ = true;
        best_cost_ = r.cost;
        best_e_ = cand_e;
        best_obs_ = std::move(r.obs);
        return true;
    }

    bool best_valid() const { return best_valid_; }
    int64_t best_cost() const { return best_cost_; }
    const std::vector<uint8_t> &best_e() const { return best_e_; }
    const std::vector<uint64_t> &best_obs() const { return best_obs_; }

private:
    const ArbiterDem &dem_;
    mutable std::vector<uint8_t> chk_buf_;
    std::vector<uint8_t> target_syn_;
    bool best_valid_ = false;
    int64_t best_cost_ = 0;
    std::vector<uint8_t> best_e_;
    std::vector<uint64_t> best_obs_;
};

// ---------- Track N2 (C6): Mechanism-Flip Candidate Builder & Exact Repair ----------
struct SfConfig {
    int stage1_pool = 48;
    int n_single = 48;
    int n_pair = 32;
    int n_triple = 32;
    bool stage2_enable = false;
    int stage2_pool = 32;
    int quad_cap = 192;
    int max_evals = 224;
    int rank_mode = 2; // 0=absz, 1=flip, 2=both (interleaved dedup)
};

inline std::vector<std::vector<int>> build_sf_candidates(
    int n_v,
    const std::vector<int> &rank_absz,
    const std::vector<int> &rank_flip,
    const SfConfig &sc,
    bool stage2_quads = false
) {
    std::vector<std::vector<int>> out;
    if (n_v <= 0 || sc.max_evals <= 0) return out;
    auto push_unique = [&](std::vector<int> t, std::unordered_set<std::string> &seen) {
        if (t.empty()) return false;
        std::sort(t.begin(), t.end());
        t.erase(std::unique(t.begin(), t.end()), t.end());
        if (t.empty()) return false;
        std::string key;
        for (size_t i = 0; i < t.size(); ++i) {
            if (i) key.push_back(44);
            key += std::to_string(t[i]);
        }
        if (seen.insert(key).second) {
            out.push_back(std::move(t));
            return true;
        }
        return false;
    };
    std::vector<const std::vector<int> *> lists;
    if (sc.rank_mode == 0) lists.push_back(&rank_absz);
    else if (sc.rank_mode == 1) lists.push_back(&rank_flip);
    else { lists.push_back(&rank_absz); lists.push_back(&rank_flip); }

    std::unordered_set<std::string> seen;
    int cap = stage2_quads ? sc.quad_cap : sc.max_evals;
    for (const auto *lp : lists) {
        if (!lp || lp->empty()) continue;
        int lim = std::min<int>(static_cast<int>(lp->size()), stage2_quads ? sc.stage2_pool : sc.stage1_pool);
        if (!stage2_quads) {
            int added1 = 0;
            for (int i = 0; i < lim && added1 < sc.n_single && static_cast<int>(out.size()) < cap; ++i) {
                if (push_unique({(*lp)[static_cast<size_t>(i)]}, seen)) ++added1;
            }
            int added2 = 0;
            for (int i = 0; i < lim && added2 < sc.n_pair && static_cast<int>(out.size()) < cap; ++i) {
                for (int j = i + 1; j < lim && added2 < sc.n_pair && static_cast<int>(out.size()) < cap; ++j) {
                    if (push_unique({(*lp)[static_cast<size_t>(i)], (*lp)[static_cast<size_t>(j)]}, seen)) ++added2;
                }
            }
            int added3 = 0;
            for (int i = 0; i < lim && added3 < sc.n_triple && static_cast<int>(out.size()) < cap; ++i) {
                for (int j = i + 1; j < lim && added3 < sc.n_triple && static_cast<int>(out.size()) < cap; ++j) {
                    for (int k = j + 1; k < lim && added3 < sc.n_triple && static_cast<int>(out.size()) < cap; ++k) {
                        if (push_unique({(*lp)[static_cast<size_t>(i)], (*lp)[static_cast<size_t>(j)], (*lp)[static_cast<size_t>(k)]}, seen)) ++added3;
                    }
                }
            }
        } else {
            int added4 = 0;
            for (int i = 0; i < lim && added4 < sc.quad_cap && static_cast<int>(out.size()) < cap; ++i) {
                for (int j = i + 1; j < lim && added4 < sc.quad_cap && static_cast<int>(out.size()) < cap; ++j) {
                    for (int k = j + 1; k < lim && added4 < sc.quad_cap && static_cast<int>(out.size()) < cap; ++k) {
                        for (int q = k + 1; q < lim && added4 < sc.quad_cap && static_cast<int>(out.size()) < cap; ++q) {
                            if (push_unique({(*lp)[static_cast<size_t>(i)], (*lp)[static_cast<size_t>(j)], (*lp)[static_cast<size_t>(k)], (*lp)[static_cast<size_t>(q)]}, seen)) ++added4;
                        }
                    }
                }
            }
        }
    }
    return out;
}

template <typename SubProbT>
inline std::vector<uint8_t> apply_syndrome_flip(
    const SubProbT &sp,
    const std::vector<uint8_t> &target_syn,
    const std::vector<int> &flip_mechs
) {
    std::vector<uint8_t> s_prime = target_syn;
    for (int v : flip_mechs) {
        if (v < 0 || v >= sp.n_v) continue;
        for (auto ep = sp.v_ptr[static_cast<size_t>(v)]; ep < sp.v_ptr[static_cast<size_t>(v) + 1]; ++ep) {
            s_prime[static_cast<size_t>(sp.v_checks[ep])] ^= 1u;
        }
    }
    return s_prime;
}

inline std::vector<uint8_t> repair_syndrome_flip(
    const std::vector<uint8_t> &e_prime,
    const std::vector<int> &flip_mechs
) {
    std::vector<uint8_t> e_hat = e_prime;
    const int nv = static_cast<int>(e_hat.size());
    for (int v : flip_mechs) {
        if (v >= 0 && v < nv) e_hat[static_cast<size_t>(v)] ^= 1u;
    }
    return e_hat;
}

// ---------- Proofreader Configuration & Telemetry ----------
struct ProofreadConfig {
    bool enable = false;
    bool force_all = false;
    bool no_arbiter = false;           // RELAY_OSD: fallback on non-conv without cost compare
    std::string arm = "V1";            // V0,V1,V2,VW,BPOSD,RELAY_OSD,VAR,V3,ARB_TEL,ARB_MULTI,SF,WEX,G2,ALL
    int max_proposals = 4;
    int horizon = 1;
    int vpin_m = 4;
    int opin_bit = 0;
    int opin_legs = 10;
    int vpin_legs = 10;
    int window_dets = 2500;
    int window_max_dets = 100000;
    int window_beam = 15;
    size_t window_pqlimit = 200000;
    int window_orders = 8;
    bool window_bfs = true;
    int trig_min_cl = 32;
    bool trig_s2a_only = true;
    int64_t min_margin = 0;
    bool stats = false;
    bool withhold_tel = false;
    std::string plant_corr_path;
    std::string dump_tel_corr_path;
    std::string dump_base_corr_path;
    std::string model_file_path;       // UHR_PROOFREAD_MODEL_FILE
    int trig_wex_mode = 0;             // 0=off, 1=PV1 weight_excess, 2=paper D (||c0||_0 - iter0_wt)
    int64_t trig_wex_tau = 4;          // UHR_PROOFREAD_WEX_TAU (paper D >= 4)
    std::string feature_log_path;      // UHR_PROOFREAD_FEATURE_LOG
    bool sf_enable = false;            // UHR_PROOFREAD_SF_ENABLE
    SfConfig sf;
    bool concurrent = true;
    std::vector<std::string> proposers;
    bool prop_bposd = false;
    bool prop_tel = false;
    bool prop_relay = false;
    bool prop_relay_serial = false;
    bool prop_px1_two_pass = false;
    bool prop_frontier_external = false;
    int arb_relay_n_legs = 1201;
    int arb_relay_s_stop = 40;
    int arb_relay_bp_iters = 60;
    int arb_relay_s1_damp_milli = 850;
    int arb_relay_alpha_milli = 1000;
    int arb_relay_early_s2a = 0;
    int arb_relay_osd_cand = 64;

    static int _env_i(const char *k, int defv) {
        const char *v = std::getenv(k);
        return (v && *v) ? std::atoi(v) : defv;
    }
    static int64_t _env_i64(const char *k, int64_t defv) {
        const char *v = std::getenv(k);
        return (v && *v) ? std::strtoll(v, nullptr, 10) : defv;
    }

    static ProofreadConfig from_env() {
        ProofreadConfig c;
        c.enable = (_env_i("UHR_PROOFREAD_ENABLE", 0) != 0);
        c.force_all = (_env_i("UHR_PROOFREAD_FORCE_ALL", 0) != 0);
        c.no_arbiter = (_env_i("UHR_PROOFREAD_NO_ARBITER", 0) != 0);
        if (const char *a = std::getenv("UHR_PROOFREAD_ARM")) {
            if (*a) c.arm = a;
        }
        if (c.arm == "RELAY_OSD") c.no_arbiter = true;
        c.max_proposals = std::max(1, _env_i("UHR_PROOFREAD_K", c.max_proposals));
        c.horizon = std::max(1, std::min(3, _env_i("UHR_PROOFREAD_HORIZON", c.horizon)));
        c.vpin_m = std::max(1, _env_i("UHR_PROOFREAD_VPIN_M", c.vpin_m));
        c.opin_bit = std::max(0, _env_i("UHR_PROOFREAD_OPIN_BIT", c.opin_bit));
        c.opin_legs = std::max(1, _env_i("UHR_PROOFREAD_OPIN_LEGS", c.opin_legs));
        c.vpin_legs = std::max(1, _env_i("UHR_PROOFREAD_VPIN_LEGS", c.vpin_legs));
        c.window_dets = std::max(16, _env_i("UHR_PROOFREAD_WIN_DETS", c.window_dets));
        c.window_max_dets = std::max(0, _env_i("UHR_PROOFREAD_MAX_DETS", c.window_max_dets));
        c.window_beam = std::max(1, _env_i("UHR_PROOFREAD_WIN_BEAM", c.window_beam));
        c.window_pqlimit = static_cast<size_t>(std::max(1000, _env_i("UHR_PROOFREAD_WIN_PQLIMIT", static_cast<int>(c.window_pqlimit))));
        c.window_orders = std::max(1, _env_i("UHR_PROOFREAD_WIN_ORDERS", c.window_orders));
        c.window_bfs = (_env_i("UHR_PROOFREAD_WIN_BFS", 1) != 0);
        c.trig_min_cl = _env_i("UHR_PROOFREAD_TRIG_MIN_CL", c.trig_min_cl);
        c.trig_s2a_only = (_env_i("UHR_PROOFREAD_TRIG_S2A_ONLY", 1) != 0);
        c.min_margin = std::max<int64_t>(0, _env_i64("UHR_PROOFREAD_MARGIN", 0));
        c.stats = (_env_i("UHR_PROOFREAD_STATS", 0) != 0);
        c.withhold_tel = (_env_i("UHR_PROOFREAD_WITHHOLD_TEL", 0) != 0);
        if (const char *p = std::getenv("UHR_PROOFREAD_PLANT_CORR")) { if (*p) c.plant_corr_path = p; }
        if (const char *p = std::getenv("UHR_PROOFREAD_DUMP_TEL_CORR")) { if (*p) c.dump_tel_corr_path = p; }
        if (const char *p = std::getenv("UHR_PROOFREAD_DUMP_BASE_CORR")) { if (*p) c.dump_base_corr_path = p; }
        if (const char *p = std::getenv("UHR_PROOFREAD_MODEL_FILE")) { if (*p) c.model_file_path = p; }
        c.trig_wex_mode = _env_i("UHR_PROOFREAD_WEX_MODE", 0);
        c.trig_wex_tau = _env_i64("UHR_PROOFREAD_WEX_TAU", 4);
        if (const char *p = std::getenv("UHR_PROOFREAD_FEATURE_LOG")) { if (*p) c.feature_log_path = p; }
        c.sf_enable = (_env_i("UHR_PROOFREAD_SF_ENABLE", 0) != 0) || (c.arm == "SF");
        c.sf.stage1_pool = std::max(1, _env_i("UHR_PROOFREAD_SF_POOL", c.sf.stage1_pool));
        c.sf.n_single = std::max(0, _env_i("UHR_PROOFREAD_SF_SINGLE", c.sf.n_single));
        c.sf.n_pair = std::max(0, _env_i("UHR_PROOFREAD_SF_PAIR", c.sf.n_pair));
        c.sf.n_triple = std::max(0, _env_i("UHR_PROOFREAD_SF_TRIPLE", c.sf.n_triple));
        c.sf.stage2_enable = (_env_i("UHR_PROOFREAD_SF_STAGE2", 0) != 0);
        c.sf.stage2_pool = std::max(1, _env_i("UHR_PROOFREAD_SF_STAGE2_POOL", c.sf.stage2_pool));
        c.sf.quad_cap = std::max(0, _env_i("UHR_PROOFREAD_SF_QUAD_CAP", c.sf.quad_cap));
        c.sf.max_evals = std::max(0, _env_i("UHR_PROOFREAD_SF_MAX_EVALS", c.sf.max_evals));
        if (const char *rm = std::getenv("UHR_PROOFREAD_SF_RANK")) {
            std::string s(rm);
            if (s == "absz") c.sf.rank_mode = 0;
            else if (s == "flip") c.sf.rank_mode = 1;
            else c.sf.rank_mode = 2;
        }
        c.concurrent = (_env_i("UHR_PROOFREAD_CONCURRENT", 1) != 0);
        c.arb_relay_n_legs = std::max(1, _env_i("UHR_ARB_RELAY_N_LEGS", c.arb_relay_n_legs));
        c.arb_relay_s_stop = std::max(1, _env_i("UHR_ARB_RELAY_S_STOP", c.arb_relay_s_stop));
        c.arb_relay_bp_iters = std::max(1, _env_i("UHR_ARB_RELAY_BP_ITERS", c.arb_relay_bp_iters));
        c.arb_relay_s1_damp_milli = std::max(1, std::min(1000, _env_i("UHR_ARB_RELAY_S1_DAMP_MILLI", c.arb_relay_s1_damp_milli)));
        c.arb_relay_alpha_milli = std::max(1, std::min(1000, _env_i("UHR_ARB_RELAY_ALPHA_MILLI", c.arb_relay_alpha_milli)));
        c.arb_relay_early_s2a = (_env_i("UHR_ARB_RELAY_EARLY_S2A", c.arb_relay_early_s2a) != 0) ? 1 : 0;
        c.arb_relay_osd_cand = std::max(0, _env_i("UHR_ARB_RELAY_OSD_CAND", c.arb_relay_osd_cand));
        const char *prop_env = std::getenv("UHR_PROOFREAD_PROPOSERS");
        if (prop_env && *prop_env) {
            std::string raw(prop_env);
            size_t pos = 0;
            while (pos < raw.size()) {
                size_t comma = raw.find(',', pos);
                std::string tok = (comma == std::string::npos) ? raw.substr(pos) : raw.substr(pos, comma - pos);
                while (!tok.empty() && tok.front() == ' ') tok.erase(tok.begin());
                while (!tok.empty() && tok.back() == ' ') tok.pop_back();
                if (!tok.empty()) {
                    c.proposers.push_back(tok);
                    if (tok == "bposd") c.prop_bposd = true;
                    else if (tok == "tel") c.prop_tel = true;
                    else if (tok == "relay") c.prop_relay = true;
                    else if (tok == "relay_serial") c.prop_relay_serial = true;
                    else if (tok == "px1_two_pass") c.prop_px1_two_pass = true;
                    else if (tok == "frontier") {
                        const char *trace = std::getenv("UHR_RANGER_TRACE");
                        if (c.enable || !trace || std::string(trace) != "1")
                            throw std::runtime_error("frontier is an external two-pass Ranger proposer only");
                        c.prop_frontier_external = true;
                    }
                    else throw std::runtime_error("Unknown proposer in UHR_PROOFREAD_PROPOSERS: " + tok);
                }
                if (comma == std::string::npos) break;
                pos = comma + 1;
            }
        } else if (c.arm == "ARB_TEL") {
            c.proposers = {"bposd", "tel"};
            c.prop_bposd = true;
            c.prop_tel = true;
        } else if (c.arm == "ARB_MULTI") {
            c.proposers = {"bposd", "tel", "relay"};
            c.prop_bposd = true;
            c.prop_tel = true;
            c.prop_relay = true;
        }
        return c;
    }
};

struct ProofreadStats {
    uint64_t shots_seen = 0;
    uint64_t triggered = 0;
    uint64_t wex_triggered = 0;
    uint64_t model_triggered = 0;
    uint64_t accepted = 0;
    uint64_t opin_runs = 0;
    uint64_t opin_wins = 0;
    uint64_t vpin_runs = 0;
    uint64_t vpin_wins = 0;
    uint64_t window_runs = 0;
    uint64_t window_wins = 0;
    uint64_t window_skipped_guard = 0;
    uint64_t variant_runs = 0;
    uint64_t variant_wins = 0;
    uint64_t invalid_rejected = 0;
    uint64_t opin_dropped_rows = 0;
    uint64_t tel_arb_runs = 0;
    uint64_t tel_arb_wins = 0;
    uint64_t relay_arb_runs = 0;
    uint64_t relay_arb_wins = 0;
    uint64_t trial_two_pass_offered = 0;
    uint64_t trial_two_pass_wins = 0;
    uint64_t plant_runs = 0;
    uint64_t plant_wins = 0;
    uint64_t plant_rejected_heavy = 0;
    uint64_t sf_runs = 0;
    uint64_t sf_wins = 0;
    uint64_t sf_invalid = 0;
};

// ---------- C3: Exact O-pin and V-pin Subproblem Reductions (ZERO FLOAT) ----------
struct ReducedSystem {
    bool feasible = true;
    int n_c = 0;
    int n_v = 0;
    int max_c_deg = 0;
    bool has_extra_o_row = false;
    std::vector<int> free_to_orig_v;
    std::vector<int> forced_in_orig_v;
    std::vector<uint8_t> reduced_syn;
    std::vector<int64_t> w_int;
    std::vector<size_t> v_ptr;
    std::vector<int> v_checks;
    std::vector<size_t> c_ptr;
    std::vector<int> c_vars;
};

template <typename SubProbT>
inline ReducedSystem build_pinned_system(
    const SubProbT &sp,
    const std::vector<uint64_t> &sp_obs_words,
    int now,
    const std::vector<uint8_t> &orig_syn,
    bool has_o_pin,
    int o_bit,
    int o_target,
    const std::vector<int> &v1_local,
    const std::vector<int> &v0_local
) {
    ReducedSystem rs;
    std::vector<int8_t> pin_state(static_cast<size_t>(sp.n_v), 0);
    for (int v : v1_local) {
        if (v < 0 || v >= sp.n_v) continue;
        pin_state[static_cast<size_t>(v)] = 1;
    }
    for (int v : v0_local) {
        if (v < 0 || v >= sp.n_v) continue;
        if (pin_state[static_cast<size_t>(v)] == 1) {
            rs.feasible = false;
            return rs;
        }
        pin_state[static_cast<size_t>(v)] = -1;
    }

    rs.reduced_syn = orig_syn;
    const int o_word = o_bit >> 6;
    const uint64_t o_mask = (has_o_pin && o_bit >= 0 && o_word < now) ? (1ULL << (o_bit & 63)) : 0ULL;
    int pinned_o_par = 0;

    rs.free_to_orig_v.reserve(static_cast<size_t>(sp.n_v));
    for (int v = 0; v < sp.n_v; ++v) {
        int8_t st = pin_state[static_cast<size_t>(v)];
        if (st == 1) {
            rs.forced_in_orig_v.push_back(v);
            for (auto e = sp.v_ptr[static_cast<size_t>(v)]; e < sp.v_ptr[static_cast<size_t>(v) + 1]; ++e) {
                rs.reduced_syn[static_cast<size_t>(sp.v_checks[e])] ^= 1u;
            }
            if (o_mask && (sp_obs_words[static_cast<size_t>(v) * static_cast<size_t>(now) + static_cast<size_t>(o_word)] & o_mask)) {
                pinned_o_par ^= 1;
            }
        } else if (st == 0) {
            rs.free_to_orig_v.push_back(v);
        }
    }

    int extra_c = 0;
    if (has_o_pin && o_mask) {
        bool any_o = false;
        for (int ov : rs.free_to_orig_v) {
            if (sp_obs_words[static_cast<size_t>(ov) * static_cast<size_t>(now) + static_cast<size_t>(o_word)] & o_mask) {
                any_o = true;
                break;
            }
        }
        int rem_o = (o_target ^ pinned_o_par) & 1;
        if (any_o) {
            extra_c = 1;
            rs.has_extra_o_row = true;
            rs.reduced_syn.push_back(static_cast<uint8_t>(rem_o));
        } else if (rem_o != 0) {
            rs.feasible = false;
            return rs;
        }
    }

    rs.n_c = sp.n_c + extra_c;
    rs.n_v = static_cast<int>(rs.free_to_orig_v.size());
    rs.w_int.reserve(static_cast<size_t>(rs.n_v));
    rs.v_ptr.assign(static_cast<size_t>(rs.n_v + 1), 0);

    size_t nnz = 0;
    for (int i = 0; i < rs.n_v; ++i) {
        int ov = rs.free_to_orig_v[static_cast<size_t>(i)];
        rs.w_int.push_back(sp.w_int[static_cast<size_t>(ov)]);
        rs.v_ptr[static_cast<size_t>(i)] = nnz;
        nnz += static_cast<size_t>(sp.v_ptr[static_cast<size_t>(ov) + 1] - sp.v_ptr[static_cast<size_t>(ov)]);
        if (extra_c && (sp_obs_words[static_cast<size_t>(ov) * static_cast<size_t>(now) + static_cast<size_t>(o_word)] & o_mask)) {
            nnz += 1;
        }
    }
    rs.v_ptr[static_cast<size_t>(rs.n_v)] = nnz;
    rs.v_checks.resize(nnz);
    std::vector<size_t> c_cnt(static_cast<size_t>(rs.n_c), 0);
    size_t vp = 0;
    for (int i = 0; i < rs.n_v; ++i) {
        int ov = rs.free_to_orig_v[static_cast<size_t>(i)];
        for (auto e = sp.v_ptr[static_cast<size_t>(ov)]; e < sp.v_ptr[static_cast<size_t>(ov) + 1]; ++e) {
            int lc = sp.v_checks[e];
            rs.v_checks[vp++] = lc;
            c_cnt[static_cast<size_t>(lc)]++;
        }
        if (extra_c && (sp_obs_words[static_cast<size_t>(ov) * static_cast<size_t>(now) + static_cast<size_t>(o_word)] & o_mask)) {
            int lc = sp.n_c;
            rs.v_checks[vp++] = lc;
            c_cnt[static_cast<size_t>(lc)]++;
        }
    }

    rs.c_ptr.assign(static_cast<size_t>(rs.n_c + 1), 0);
    for (int c = 0; c < rs.n_c; ++c) {
        if (c_cnt[static_cast<size_t>(c)] == 0 && (rs.reduced_syn[static_cast<size_t>(c)] & 1u) != 0u) {
            rs.feasible = false;
            return rs;
        }
        rs.c_ptr[static_cast<size_t>(c + 1)] = rs.c_ptr[static_cast<size_t>(c)] + c_cnt[static_cast<size_t>(c)];
        if (static_cast<int>(c_cnt[static_cast<size_t>(c)]) > rs.max_c_deg) {
            rs.max_c_deg = static_cast<int>(c_cnt[static_cast<size_t>(c)]);
        }
    }
    rs.c_vars.resize(nnz);
    std::vector<size_t> c_fill = rs.c_ptr;
    for (int i = 0; i < rs.n_v; ++i) {
        for (size_t e = rs.v_ptr[static_cast<size_t>(i)]; e < rs.v_ptr[static_cast<size_t>(i) + 1]; ++e) {
            rs.c_vars[c_fill[static_cast<size_t>(rs.v_checks[e])]++] = i;
        }
    }
    return rs;
}

// ---------- C2: Bounded Window Extractor Anchored on (s, c0) ----------
struct WindowSubproblem {
    std::vector<int> win_checks;
    std::vector<int> interior_vars;
    std::vector<int> lit_local_checks;
    std::vector<int> check_to_local;
};

template <typename SubProbT>
inline WindowSubproblem extract_anchored_window(
    const SubProbT &sp,
    const std::vector<uint8_t> &target_syn,
    const std::vector<uint8_t> &c0_anchor,
    const std::vector<int> &seed_vars,
    int max_win_dets
) {
    WindowSubproblem ws;
    ws.check_to_local.assign(static_cast<size_t>(sp.n_c), -1);
    const int cap = std::min(sp.n_c, std::max(1, max_win_dets));

    std::vector<uint8_t> c_vis(static_cast<size_t>(sp.n_c), 0);
    std::queue<int> q;
    auto push_var_checks = [&](int v) {
        if (v < 0 || v >= sp.n_v) return;
        for (auto ep = sp.v_ptr[static_cast<size_t>(v)]; ep < sp.v_ptr[static_cast<size_t>(v) + 1]; ++ep) {
            int c = sp.v_checks[ep];
            if (!c_vis[static_cast<size_t>(c)] && static_cast<int>(ws.win_checks.size()) < cap) {
                c_vis[static_cast<size_t>(c)] = 1;
                ws.win_checks.push_back(c);
                q.push(c);
            }
        }
    };
    for (int v : seed_vars) {
        push_var_checks(v);
        if (static_cast<int>(ws.win_checks.size()) >= cap) break;
    }
    if (ws.win_checks.empty()) {
        for (int c = 0; c < sp.n_c && static_cast<int>(ws.win_checks.size()) < cap; ++c) {
            if (target_syn[static_cast<size_t>(c)]) {
                c_vis[static_cast<size_t>(c)] = 1;
                ws.win_checks.push_back(c);
                q.push(c);
            }
        }
    }
    while (!q.empty() && static_cast<int>(ws.win_checks.size()) < cap) {
        int c = q.front();
        q.pop();
        for (auto vp = sp.c_ptr[static_cast<size_t>(c)]; vp < sp.c_ptr[static_cast<size_t>(c) + 1]; ++vp) {
            int v = sp.c_vars[vp];
            for (auto ep = sp.v_ptr[static_cast<size_t>(v)]; ep < sp.v_ptr[static_cast<size_t>(v) + 1]; ++ep) {
                int nc = sp.v_checks[ep];
                if (!c_vis[static_cast<size_t>(nc)]) {
                    c_vis[static_cast<size_t>(nc)] = 1;
                    ws.win_checks.push_back(nc);
                    if (static_cast<int>(ws.win_checks.size()) >= cap) break;
                    q.push(nc);
                }
            }
            if (static_cast<int>(ws.win_checks.size()) >= cap) break;
        }
    }

    std::sort(ws.win_checks.begin(), ws.win_checks.end());
    for (size_t i = 0; i < ws.win_checks.size(); ++i) {
        ws.check_to_local[static_cast<size_t>(ws.win_checks[i])] = static_cast<int>(i);
    }

    std::vector<uint8_t> res_syn(ws.win_checks.size(), 0);
    for (size_t i = 0; i < ws.win_checks.size(); ++i) {
        res_syn[i] = target_syn[static_cast<size_t>(ws.win_checks[i])] & 1u;
    }

    std::vector<uint8_t> seen_v(static_cast<size_t>(sp.n_v), 0);
    for (int c : ws.win_checks) {
        for (auto vp = sp.c_ptr[static_cast<size_t>(c)]; vp < sp.c_ptr[static_cast<size_t>(c) + 1]; ++vp) {
            int v = sp.c_vars[vp];
            if (seen_v[static_cast<size_t>(v)]) continue;
            seen_v[static_cast<size_t>(v)] = 1;
            bool all_inside = true;
            for (auto ep = sp.v_ptr[static_cast<size_t>(v)]; ep < sp.v_ptr[static_cast<size_t>(v) + 1]; ++ep) {
                if (ws.check_to_local[static_cast<size_t>(sp.v_checks[ep])] < 0) {
                    all_inside = false;
                    break;
                }
            }
            if (all_inside) {
                ws.interior_vars.push_back(v);
            } else if (c0_anchor[static_cast<size_t>(v)] & 1u) {
                for (auto ep = sp.v_ptr[static_cast<size_t>(v)]; ep < sp.v_ptr[static_cast<size_t>(v) + 1]; ++ep) {
                    int lc = ws.check_to_local[static_cast<size_t>(sp.v_checks[ep])];
                    if (lc >= 0) res_syn[static_cast<size_t>(lc)] ^= 1u;
                }
            }
        }
    }
    std::sort(ws.interior_vars.begin(), ws.interior_vars.end());
    for (size_t i = 0; i < res_syn.size(); ++i) {
        if (res_syn[i]) ws.lit_local_checks.push_back(static_cast<int>(i));
    }
    return ws;
}

// ---------- Triggers (unlearned, weight-excess N1, learned tree N3/T4) ----------
inline bool unlearned_trigger(const ShotFeatures &sf, const ProofreadConfig &cfg) {
    if (cfg.force_all) return true;
    int64_t stage = sf.f[0];
    int64_t max_cl0 = sf.f[6];
    int64_t s1_conv = sf.f[2];
    if (stage == static_cast<int64_t>(StageId::Unsolved)) return true;
    if (cfg.trig_s2a_only) {
        if (stage == static_cast<int64_t>(StageId::S2aEarly) ||
            stage == static_cast<int64_t>(StageId::S2a) ||
            stage == static_cast<int64_t>(StageId::S2b) ||
            stage == static_cast<int64_t>(StageId::S2c)) {
            return max_cl0 >= cfg.trig_min_cl;
        }
        return false;
    }
    return (!s1_conv) || (max_cl0 >= cfg.trig_min_cl);
}

inline bool vw_trigger(const ShotFeatures &sf, const ProofreadConfig &cfg) {
    if (cfg.force_all) return true;
    return unlearned_trigger(sf, cfg);
}

inline bool weight_excess_trigger(
    const ShotFeatures &sf,
    int64_t iter0_wt,
    bool has_iter0_wt,
    const ProofreadConfig &cfg
) {
    if (cfg.trig_wex_mode == 1) {
        // PV1 weight_excess: ||c0||_0 - fired_dets / 3
        return sf.f[11] >= cfg.trig_wex_tau;
    }
    if (cfg.trig_wex_mode == 2 && has_iter0_wt) {
        // Neural Triage (arXiv:2610.40490v2 Sec. IV.D): D = ||e_net||_0 - n_+^(0)
        return (sf.f[9] - iter0_wt) >= cfg.trig_wex_tau;
    }
    return false;
}

// ---------- T3b: Pluggable Host Interface (ZERO base decoder code in header) ----------
struct BaseShotState {
    std::vector<uint8_t> c0;
    bool converged = false;
    bool has_iter0_wt = false;
    int64_t iter0_wt = 0;
    ShotFeatures features;
    std::vector<int> rank_absz;
    std::vector<int> rank_sf_absz;
    std::vector<int> rank_flip;
};

struct NamedProposal {
    int kind = 0; // 1=tel, 2=relay, 3=relay_serial
    bool ok = false;
    std::vector<uint8_t> best_e;
};

struct SessionOutcome {
    bool best_valid = false;
    int64_t best_cost = 0;
    std::vector<uint8_t> best_e;
    std::vector<uint64_t> best_obs;
    bool triggered = false;
    bool accepted = false;
};

template <typename CostLogFn>
inline void emit_cost_row_json(
    CostLogFn &write_line,
    uint64_t shot_idx,
    size_t comp_idx,
    const char *stage_name,
    bool use_proj,
    int64_t prev_cost,
    const std::vector<uint8_t> &prev_e,
    int64_t new_cost,
    const std::vector<uint8_t> &new_e,
    const std::vector<int> &global_mechs
) {
    std::ostringstream os;
    os << "{\"shot\":" << shot_idx
       << ",\"comp\":" << comp_idx
       << ",\"stage\":\"" << stage_name << "\""
       << ",\"use_proj\":" << (use_proj ? "true" : "false")
       << ",\"c0_cost\":" << prev_cost
       << ",\"acc_cost\":" << new_cost
       << ",\"c0_gm\":[";
    bool first = true;
    for (size_t v = 0; v < prev_e.size(); ++v) {
        if (prev_e[v]) {
            if (!first) os << ",";
            first = false;
            os << (v < global_mechs.size() ? global_mechs[v] : static_cast<int>(v));
        }
    }
    os << "],\"acc_gm\":[";
    first = true;
    for (size_t v = 0; v < new_e.size(); ++v) {
        if (new_e[v]) {
            if (!first) os << ",";
            first = false;
            os << (v < global_mechs.size() ? global_mechs[v] : static_cast<int>(v));
        }
    }
    os << "]}\n";
    write_line(os.str());
}

template <typename HostT>
inline SessionOutcome run_proofreader_session(
    HostT &host,
    const ArbiterDem &arb_dem,
    const std::vector<uint8_t> &target_syn,
    const BaseShotState &base,
    const ProofreadConfig &pcfg,
    ProofreadStats &pstats,
    const LoadedIntTreeSet *model_set,
    std::ofstream *cost_log,
    std::ofstream *feature_log,
    uint64_t shot_idx,
    size_t comp_idx,
    bool use_proj,
    bool has_plant,
    const std::vector<int> *plant_gm,
    std::vector<int> *out_tel_gm,
    std::vector<int> *out_base_gm,
    const std::vector<NamedProposal> *precomputed_props = nullptr,
    const std::vector<uint8_t> *two_pass_proposal = nullptr
) {
    ++pstats.shots_seen;
    ExactArbiter arbiter(arb_dem);
    arbiter.reset(target_syn, base.c0, base.converged);
    const std::vector<uint8_t> &c0_anchor = base.c0;
    const auto c0_obs = arbiter.best_obs();
    const bool c0_was_valid = arbiter.best_valid();
    const int64_t c0_cost = arbiter.best_cost();

    const OwnedIntTreeModel *trig_model = model_set ? model_set->find("trigger") : nullptr;
    bool trig_unlearned = unlearned_trigger(base.features, pcfg);
    bool trig_wex = weight_excess_trigger(base.features, base.iter0_wt, base.has_iter0_wt, pcfg);
    bool trig_model_hit = trig_model ? (eval_int_tree_ensemble(trig_model->view(), base.features) > 0) : false;
    bool do_trig = pcfg.force_all || trig_unlearned || trig_wex || trig_model_hit;
    if (pcfg.arm == "WEX") do_trig = pcfg.force_all || trig_wex;
    if (pcfg.arm == "G2") do_trig = pcfg.force_all || trig_model_hit;
    if (pcfg.arm == "RELAY_OSD") do_trig = pcfg.force_all || trig_unlearned;

    if (trig_wex && !trig_unlearned) ++pstats.wex_triggered;
    if (trig_model_hit && !trig_unlearned) ++pstats.model_triggered;

    auto write_cost_row = [&](const char *stage_name, int64_t prev_cost, const std::vector<uint8_t> &prev_e, int64_t new_cost, const std::vector<uint8_t> &new_e) {
        if (!cost_log || !cost_log->is_open()) return;
        std::ostringstream os;
        os << "{\"shot\":" << shot_idx
           << ",\"comp\":" << comp_idx
           << ",\"stage\":\"" << stage_name << "\""
           << ",\"use_proj\":" << (use_proj ? "true" : "false")
           << ",\"c0_cost\":" << prev_cost
           << ",\"acc_cost\":" << new_cost
           << ",\"c0_gm\":[";
        bool first = true;
        for (int v = 0; v < arb_dem.n_v; ++v) {
            if (prev_e[static_cast<size_t>(v)]) {
                if (!first) os << ",";
                first = false;
                os << host.global_mech(v);
            }
        }
        os << "],\"acc_gm\":[";
        first = true;
        for (int v = 0; v < arb_dem.n_v; ++v) {
            if (new_e[static_cast<size_t>(v)]) {
                if (!first) os << ",";
                first = false;
                os << host.global_mech(v);
            }
        }
        os << "]}\n";
        (*cost_log) << os.str();
    };

    const bool is_arb_mode = (pcfg.arm == "ARB_TEL" || pcfg.arm == "ARB_MULTI");
    if (!do_trig && !is_arb_mode && !has_plant) {
        if (feature_log && feature_log->is_open()) {
            (*feature_log) << "{\"shot\":" << shot_idx << ",\"comp\":" << comp_idx
                           << ",\"trig\":0,\"base_valid\":" << (c0_was_valid ? 1 : 0)
                           << ",\"base_cost\":" << (c0_was_valid ? c0_cost : -1)
                           << ",\"has_iter0\":" << (base.has_iter0_wt ? 1 : 0)
                           << ",\"iter0_wt\":" << base.iter0_wt
                           << ",\"d_paper\":" << (base.has_iter0_wt ? (base.features.f[9] - base.iter0_wt) : 0)
                           << ",\"wex_pv1\":" << base.features.f[11]
                           << ",\"obs0\":" << base.features.f[19]
                           << ",\"win_stage\":\"none\",\"win_margin\":0,\"f\":[";
            for (int i = 0; i < kNumShotFeatures; ++i) {
                if (i) (*feature_log) << ",";
                (*feature_log) << base.features.f[i];
            }
            (*feature_log) << "]}\n";
        }
        return SessionOutcome{arbiter.best_valid(), arbiter.best_cost(), arbiter.best_e(), arbiter.best_obs(), false, false};
    }
    if (do_trig) ++pstats.triggered;

    std::string win_stage = "none";
    bool any_accepted = false;

    auto eval_cand = [&](const std::vector<uint8_t> &ce, uint64_t &win_cnt, const char *sname, int64_t margin_ov) -> bool {
        EvalResult ev;
        if (pcfg.no_arbiter) {
            if (arbiter.force_accept_if_valid(ce, &ev)) {
                ++win_cnt;
                ++pstats.accepted;
                win_stage = sname;
                any_accepted = true;
                return true;
            }
            if (!ev.valid) ++pstats.invalid_rejected;
            return false;
        }
        if (arbiter.consider(ce, margin_ov, &ev)) {
            ++win_cnt;
            ++pstats.accepted;
            win_stage = sname;
            any_accepted = true;
            return true;
        }
        if (!ev.valid) ++pstats.invalid_rejected;
        return false;
    };

    auto try_bposd_h = [&]() {
        ++pstats.variant_runs;
        std::vector<uint8_t> ce;
        if (host.propose_bposd(ce)) eval_cand(ce, pstats.variant_wins, "bposd", pcfg.min_margin);
    };
    auto try_variants_h = [&]() {
        ++pstats.variant_runs;
        std::vector<uint8_t> ce;
        if (host.propose_variant(ce)) eval_cand(ce, pstats.variant_wins, "variant", pcfg.min_margin);
    };
    auto try_vpins_h = [&]() {
        int m = std::min(pcfg.vpin_m, static_cast<int>(base.rank_absz.size()));
        for (int i = 0; i < m; ++i) {
            ++pstats.vpin_runs;
            int v = base.rank_absz[static_cast<size_t>(i)];
            std::vector<int> v1, v0;
            if (c0_anchor[static_cast<size_t>(v)]) v0.push_back(v); else v1.push_back(v);
            std::vector<uint8_t> ce;
            if (host.propose_vpin(v1, v0, ce)) eval_cand(ce, pstats.vpin_wins, "vpin", pcfg.min_margin);
        }
    };
    auto try_opin_h = [&](int64_t margin_ov) {
        ++pstats.opin_runs;
        int cur_bit = (arbiter.best_valid() && (pcfg.opin_bit >> 6) < arb_dem.now)
            ? static_cast<int>((arbiter.best_obs()[static_cast<size_t>(pcfg.opin_bit >> 6)] >> (pcfg.opin_bit & 63)) & 1ULL)
            : 0;
        std::vector<uint8_t> ce;
        if (host.propose_opin(pcfg.opin_bit, cur_bit ^ 1, ce)) {
            eval_cand(ce, pstats.opin_wins, "opin", margin_ov);
        }
    };
    auto try_window_h = [&](const std::vector<uint8_t> &anchor_e, bool use_bfs) {
        if (arb_dem.n_c > pcfg.window_max_dets) {
            ++pstats.window_skipped_guard;
            return;
        }
        ++pstats.window_runs;
        std::vector<uint8_t> ce;
        if (host.propose_window(anchor_e, base.rank_absz, use_bfs, ce)) {
            eval_cand(ce, pstats.window_wins, "window", pcfg.min_margin);
        }
    };
    auto try_sf_h = [&]() {
        if (!pcfg.sf_enable) return;
        const auto &sf_rabs = base.rank_sf_absz.empty() ? base.rank_absz : base.rank_sf_absz;
        auto cands1 = build_sf_candidates(arb_dem.n_v, sf_rabs, base.rank_flip, pcfg.sf, false);
        bool any_valid_sf = false;
        for (const auto &t : cands1) {
            ++pstats.sf_runs;
            std::vector<uint8_t> ce;
            if (host.propose_sf_flip(t, ce)) {
                EvalResult ev;
                bool acc = arbiter.consider(ce, pcfg.min_margin, &ev);
                if (ev.valid) any_valid_sf = true;
                else ++pstats.sf_invalid;
                if (acc) {
                    ++pstats.sf_wins;
                    ++pstats.accepted;
                    win_stage = "sf";
                    any_accepted = true;
                }
            }
        }
        if (pcfg.sf.stage2_enable && !c0_was_valid && !any_valid_sf) {
            const auto &sf_rabs2 = base.rank_sf_absz.empty() ? base.rank_absz : base.rank_sf_absz;
            auto cands2 = build_sf_candidates(arb_dem.n_v, sf_rabs2, base.rank_flip, pcfg.sf, true);
            for (const auto &t : cands2) {
                ++pstats.sf_runs;
                std::vector<uint8_t> ce;
                if (host.propose_sf_flip(t, ce)) {
                    EvalResult ev;
                    bool acc = arbiter.consider(ce, pcfg.min_margin, &ev);
                    if (!ev.valid) ++pstats.sf_invalid;
                    if (acc) {
                        ++pstats.sf_wins;
                        ++pstats.accepted;
                        win_stage = "sf2";
                        any_accepted = true;
                    }
                }
            }
        }
    };

    const int64_t v3_opin_margin = std::max<int64_t>(
        pcfg.min_margin,
        static_cast<int64_t>(ProofreadConfig::_env_i64("UHR_PROOFREAD_V3_OPIN_MARGIN", 10000000)));
    const std::string &arm = pcfg.arm;

    auto consider_named_prop = [&](int kind, bool prop_ok, const std::vector<uint8_t> &prop_e) {
        const char *sname = (kind == 1) ? "arb_tel" : ((kind == 2) ? "arb_relay" : "arb_relay_serial");
        if (kind == 1) ++pstats.tel_arb_runs;
        else ++pstats.relay_arb_runs;
        if (!prop_ok) return;
        if (kind == 1 && out_tel_gm) {
            for (int v = 0; v < arb_dem.n_v; ++v) if (prop_e[static_cast<size_t>(v)]) out_tel_gm->push_back(host.global_mech(v));
        }
        const bool prev_v = arbiter.best_valid();
        const int64_t prev_c = arbiter.best_cost();
        const std::vector<uint8_t> prev_e = arbiter.best_e();
        EvalResult ev;
        if (arbiter.consider(prop_e, 0, &ev)) {
            if (kind == 1) ++pstats.tel_arb_wins;
            else ++pstats.relay_arb_wins;
            ++pstats.accepted;
            win_stage = sname;
            any_accepted = true;
            if (prev_v && arbiter.best_cost() < prev_c) {
                write_cost_row(sname, prev_c, prev_e, arbiter.best_cost(), arbiter.best_e());
            }
        } else if (!ev.valid) {
            ++pstats.invalid_rejected;
        }
    };

    if (is_arb_mode) {
        if (pcfg.prop_bposd && do_trig) {
            try_bposd_h();
            if (arbiter.best_valid() && c0_was_valid && arbiter.best_cost() < c0_cost) {
                write_cost_row("bposd", c0_cost, c0_anchor, arbiter.best_cost(), arbiter.best_e());
            }
        }
        if (out_base_gm && arbiter.best_valid()) {
            const auto &ae = arbiter.best_e();
            for (int v = 0; v < arb_dem.n_v; ++v) if (ae[static_cast<size_t>(v)]) out_base_gm->push_back(host.global_mech(v));
        }
        if (precomputed_props) {
            for (const auto &np : *precomputed_props) {
                consider_named_prop(np.kind, np.ok, np.best_e);
            }
        } else {
            if (pcfg.prop_tel && !pcfg.withhold_tel) {
                std::vector<uint8_t> te;
                bool ok = host.propose_tel(te);
                consider_named_prop(1, ok, te);
            }
            if (pcfg.prop_relay) {
                std::vector<uint8_t> re;
                bool ok = host.propose_relay(false, re);
                consider_named_prop(2, ok, re);
            }
            if (pcfg.prop_relay_serial) {
                std::vector<uint8_t> re;
                bool ok = host.propose_relay(true, re);
                consider_named_prop(3, ok, re);
            }
        }
        // Consider the verified lift after the existing proposals. A tie keeps the incumbent.
        if (two_pass_proposal) {
            ++pstats.trial_two_pass_offered;
            const int64_t previous_cost = arbiter.best_cost();
            std::vector<uint8_t> previous_e;
            if (cost_log && arbiter.best_valid()) previous_e = arbiter.best_e();
            EvalResult checked;
            if (arbiter.consider(*two_pass_proposal, 0, &checked)) {
                ++pstats.trial_two_pass_wins;
                ++pstats.accepted;
                win_stage = "arb_px1_two_pass";
                any_accepted = true;
                if (!previous_e.empty())
                    write_cost_row("arb_px1_two_pass", previous_cost, previous_e,
                                   arbiter.best_cost(), arbiter.best_e());
            }
            if (!checked.valid)
                throw std::runtime_error("B4_COMPONENT_INVARIANT: verified two-pass lift failed arbiter validation");
        }
    } else if (do_trig) {
        if (arm == "V1") {
            try_opin_h(pcfg.min_margin);
        } else if (arm == "V2") {
            try_vpins_h();
        } else if (arm == "VW") {
            try_window_h(c0_anchor, pcfg.window_bfs);
        } else if (arm == "BPOSD" || arm == "RELAY_OSD") {
            try_bposd_h();
        } else if (arm == "VAR") {
            try_bposd_h();
            try_variants_h();
        } else if (arm == "WEX") {
            try_bposd_h();
            try_variants_h();
        } else if (arm == "SF") {
            try_sf_h();
        } else if (arm == "G2") {
            try_bposd_h();
            try_variants_h();
            try_opin_h(v3_opin_margin);
        } else if (arm == "V3" || arm == "ALL") {
            try_bposd_h();
            try_vpins_h();
            try_variants_h();
            try_opin_h(v3_opin_margin);
            if (pcfg.sf_enable) try_sf_h();
            if (arbiter.best_valid() && c0_was_valid && arbiter.best_obs() != c0_obs) {
                try_window_h(arbiter.best_e(), pcfg.window_bfs);
            }
            if (vw_trigger(base.features, pcfg)) {
                try_window_h(c0_anchor, pcfg.window_bfs);
            }
        }
        if (arbiter.best_valid() && c0_was_valid && arbiter.best_cost() < c0_cost) {
            write_cost_row(arm.c_str(), c0_cost, c0_anchor, arbiter.best_cost(), arbiter.best_e());
        }
    }

    if (has_plant && plant_gm && comp_idx == 0) {
        ++pstats.plant_runs;
        const bool prev_v = arbiter.best_valid();
        const int64_t prev_c = arbiter.best_cost();
        const std::vector<uint8_t> prev_e = arbiter.best_e();
        std::vector<uint8_t> pe(static_cast<size_t>(arb_dem.n_v), 0);
        bool all_mapped = true;
        for (int gm : *plant_gm) {
            int lv = host.local_var_of_global_mech(gm);
            if (lv < 0 || lv >= arb_dem.n_v) { all_mapped = false; break; }
            pe[static_cast<size_t>(lv)] ^= 1u;
        }
        if (!all_mapped) {
            ++pstats.invalid_rejected;
        } else {
            EvalResult ev;
            if (arbiter.consider(pe, pcfg.min_margin, &ev)) {
                ++pstats.plant_wins;
                ++pstats.accepted;
                win_stage = "plant";
                any_accepted = true;
                if (prev_v && arbiter.best_cost() < prev_c) {
                    write_cost_row("plant", prev_c, prev_e, arbiter.best_cost(), arbiter.best_e());
                }
            } else if (!ev.valid) {
                ++pstats.invalid_rejected;
            } else {
                ++pstats.plant_rejected_heavy;
            }
        }
    }

    if (feature_log && feature_log->is_open()) {
        int64_t wm = (c0_was_valid && arbiter.best_valid()) ? (c0_cost - arbiter.best_cost()) : 0;
        (*feature_log) << "{\"shot\":" << shot_idx << ",\"comp\":" << comp_idx
                       << ",\"trig\":" << (do_trig ? 1 : 0)
                       << ",\"base_valid\":" << (c0_was_valid ? 1 : 0)
                       << ",\"base_cost\":" << (c0_was_valid ? c0_cost : -1)
                       << ",\"has_iter0\":" << (base.has_iter0_wt ? 1 : 0)
                       << ",\"iter0_wt\":" << base.iter0_wt
                       << ",\"d_paper\":" << (base.has_iter0_wt ? (base.features.f[9] - base.iter0_wt) : 0)
                       << ",\"wex_pv1\":" << base.features.f[11]
                       << ",\"obs0\":" << base.features.f[19]
                       << ",\"win_stage\":\"" << win_stage << "\""
                       << ",\"win_margin\":" << wm << ",\"f\":[";
        for (int i = 0; i < kNumShotFeatures; ++i) {
            if (i) (*feature_log) << ",";
            (*feature_log) << base.features.f[i];
        }
        (*feature_log) << "]}\n";
    }

    return SessionOutcome{arbiter.best_valid(), arbiter.best_cost(), arbiter.best_e(), arbiter.best_obs(), do_trig, any_accepted};
}

} // namespace bootloops_proofreader

#endif // BOOTLOOPS_FTQC_PROOFREADER_HPP
