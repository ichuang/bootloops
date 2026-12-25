// Zero-dependency self-contained C++17 Proofreader (Verified-Proposal Decoder Stage)
// for BootLoops ftqc_decoders (Campaign PV1: ANALYSIS-season0-proofreader-bb288-ppmx-2026-12-23).
//
// Design & Soundness Invariants (PROVE_PROTOCOL_LEDGER.md, C1-C4 VERIFIED-CLOSED):
//   * C1 (ExactArbiter): Extended-codomain (best_valid, best_cost) incumbent; load-time
//     UB-free check W[j] >= 1 and sum(W) <= INT64_MAX; GF(2) parity verified strictly on
//     the unfiltered, unprojected sector DEM; mod-2 deduplication of sparse index lists;
//     strict integer comparison (cand.cost + min_margin < best_cost).
//   * C2 (Dominance): Horizon >= 1 V3 evaluates the guaranteed VW window proposal anchored
//     strictly on the original Stage-1 incumbent (s, c0) under a dedicated deterministic
//     integer work-unit budget, guaranteeing K_eff(c_V3) <= K_eff(c_VW) <= K_eff(c_0).
//   * C3 (O-pin / V-pin): Appended observable row o_b is exempt from dense_row_limit and
//     updates max_c_deg; V-pin asserts P1 cap P0 = empty, eliminates variables exactly, and
//     checks degree-0 rows for UNSAT (s'_r == 1) before connected-component dispatch.
//   * C4 (Zero-Float Integer Trees): Pure int64_t feature vector + int64_t thresholds +
//     int64_t leaf scores with UB-free Step-0 model validator (WF-1..WF-5: acyclicity,
//     bounds, leaf != INT64_MIN, cumulative L1 leaf bound <= INT64_MAX). Zero IEEE-754
//     floats in the arbiter or tree evaluator.

#ifndef BOOTLOOPS_FTQC_PROOFREADER_HPP
#define BOOTLOOPS_FTQC_PROOFREADER_HPP

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <string>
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
    OPin = 1,          // Re-decode with observable b pinned to opposite value
    VPinTopAbs = 2,    // Re-decode with mechanism pinned (least reliable by |best_post|)
    VPinDisagree = 3,  // Re-decode with mechanism pinned (highest valid-leg disagreement)
    WindowBfs = 4,     // Re-solve bounded window anchored on (s, c0) with TesseractCore BFS
    WindowIndex = 5,   // Re-solve bounded window anchored on (s, c0) with TesseractCore Index
    VarSerialDmem = 6, // Variant: serial DMem-Relay (no early_s2a, s_stop=40)
    VarParNoEarly = 7, // Variant: parallel DMem-Relay (no early_s2a, s_stop=40)
    VarBpOsdFull = 8,  // Variant: bounded full-component BP-OSD on mean_post / best_post
    ExplicitVPin = 9,  // Explicit (v1, v0) pin set (used by P2/VO oracle diagnostics)
};

// Pure int64_t feature vector (C4 Part B: zero floating-point inputs).
struct ShotFeatures {
    int64_t f[kNumShotFeatures] = {};

    // Index guide:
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
    int32_t feat_idx;   // -1 => leaf node; else [0, kNumShotFeatures)
    int64_t threshold;  // branch left if f[feat_idx] <= threshold, else right
    int32_t left;       // child index (ignored if leaf)
    int32_t right;      // child index (ignored if leaf)
    int64_t leaf_val;   // exact int64_t leaf score (ignored if internal)
};

struct IntTreeModel {
    const char *manifest_sha256 = "";
    int32_t n_features = kNumShotFeatures;
    int32_t n_trees = 0;
    int32_t n_nodes = 0;
    int64_t bias = 0;
    const int32_t *tree_roots = nullptr;   // size n_trees
    const IntTreeNode *nodes = nullptr;    // size n_nodes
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
    if (m.n_trees == 0) {
        if (m.bias == std::numeric_limits<int64_t>::min()) return fail("bias == INT64_MIN");
        return true;
    }
    if (!m.tree_roots || !m.nodes) return fail("null tree pointers");
    if (m.bias == std::numeric_limits<int64_t>::min()) return fail("bias == INT64_MIN");
    int64_t acc_bound = (m.bias < 0) ? -m.bias : m.bias;

    std::vector<uint8_t> color(static_cast<size_t>(m.n_nodes), 0); // 0=unvisited, 1=visiting, 2=done
    for (int32_t t = 0; t < m.n_trees; ++t) {
        int32_t root = m.tree_roots[t];
        if (root < 0 || root >= m.n_nodes) return fail("tree root out of range");
        int64_t tree_max_abs = 0;
        // Iterative DFS to detect cycles & validate every reachable node
        std::vector<std::pair<int32_t, int>> stk;
        stk.push_back({root, 0});
        while (!stk.empty()) {
            auto &top = stk.back();
            int32_t u = top.first;
            int state = top.second;
            if (state == 0) {
                if (color[u] == 1) return fail("cycle detected in decision tree");
                if (color[u] == 2) {
                    stk.pop_back();
                    continue;
                }
                color[u] = 1;
                const IntTreeNode &nd = m.nodes[u];
                if (nd.feat_idx == -1) {
                    if (nd.leaf_val == std::numeric_limits<int64_t>::min()) {
                        return fail("leaf_val == INT64_MIN");
                    }
                    int64_t av = (nd.leaf_val < 0) ? -nd.leaf_val : nd.leaf_val;
                    if (av > tree_max_abs) tree_max_abs = av;
                    color[u] = 2;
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
                color[u] = 2;
                stk.pop_back();
            }
        }
        // Reset visited marks for next tree (forest trees are independent)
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

// ---------- C1: Exact Integer DEM & Arbiter ----------
struct ArbiterDem {
    int n_c = 0;
    int n_v = 0;
    int n_obs = 0;
    int now = 1;
    std::vector<size_t> v_ptr;       // size n_v + 1
    std::vector<int> v_checks;       // flat check indices per variable
    std::vector<int64_t> w_int;      // size n_v, strictly >= 1, sum <= INT64_MAX
    std::vector<uint64_t> obs_words; // size n_v * now

    // Load-time UB-free check (C1 Pin 2)
    void validate_weights_or_throw() const {
        if (static_cast<int>(w_int.size()) != n_v) {
            throw std::runtime_error("ArbiterDem: w_int size mismatch");
        }
        int64_t acc = 0;
        for (int v = 0; v < n_v; ++v) {
            int64_t w = w_int[v];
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

struct EvalResult {
    bool valid = false;
    int64_t cost = 0;
    std::vector<uint64_t> obs;
};

// Mod-2 deduplication of sparse mechanism index list (C1 Pin 4)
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

    // Extended-codomain incumbent tracker (C1 Pin 1)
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

    // Returns true iff accepted (strictly cheaper valid correction, with optional positive min_margin >= 0).
    // Note: min_margin == 0 gives strict exact-cost improvement (cand.cost < best_cost).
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

// ---------- Proofreader Configuration & P4b Counters ----------
struct ProofreadConfig {
    bool enable = false;           // Default OFF (Gate U: defaults bit-identical!)
    bool force_all = false;        // Force Proofreader on every non-empty shot (P5/P5b)
    std::string arm = "V1";        // V0, V1, V2, VW, V3, BPOSD, ARB_TEL, ALL
    int max_proposals = 4;         // k <= 4 proposals per triggered shot
    int horizon = 1;               // 1..3 accepted rounds (VW always anchored on c0!)
    int vpin_m = 4;                // number of V-pin candidates for V2
    int opin_bit = 0;              // observable bit to pin for O-pin
    int opin_legs = 10;            // deterministic work-unit cap for O-pin solver
    int vpin_legs = 10;            // deterministic work-unit cap for V-pin solver
    int window_dets = 2500;        // bounded window size (checks) for VW
    int window_max_dets = 100000;  // guard threshold (P4b checks no silent bypass on ~30k dets!)
    int window_beam = 15;          // TesseractCore beam for window
    size_t window_pqlimit = 200000;// TesseractCore pqlimit for window (work units!)
    int window_orders = 8;         // TesseractCore detector orders
    bool window_bfs = true;        // BFS order by default (HGP11 Lesson 1)
    int trig_min_cl = 32;          // hand-written trigger threshold on max_cl0
    bool trig_s2a_only = true;     // trigger only on S2a_early / non-S0-S1 or large cl
    int64_t min_margin = 0;        // optional integer cost margin (0 = strict <)
    bool stats = false;            // emit PROOFREAD_STATS summary to stderr
    bool withhold_tel = false;     // P15a: withhold Telescope proposal in ARB_TEL
    std::string plant_corr_path;   // P15b/c: optional planted proposal mech-list file
    std::string dump_tel_corr_path;// A0: optional Telescope proposal mech-list dump
    std::string dump_base_corr_path;// A0: optional pr_bposd incumbent mech-list dump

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
        if (const char *a = std::getenv("UHR_PROOFREAD_ARM")) {
            if (*a) c.arm = a;
        }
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
        return c;
    }
};

struct ProofreadStats {
    uint64_t shots_seen = 0;
    uint64_t triggered = 0;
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
    uint64_t opin_dropped_rows = 0; // P4b / C3 Guard O-1: MUST stay 0
    uint64_t tel_arb_runs = 0;
    uint64_t tel_arb_wins = 0;
    uint64_t plant_runs = 0;
    uint64_t plant_wins = 0;
    uint64_t plant_rejected_heavy = 0;
};

// ---------- C3: Exact O-pin and V-pin Subproblem Reductions ----------
struct ReducedSystem {
    bool feasible = true; // false if deg-0 check has residual syn == 1 (C3 Guard V-1)
    int n_c = 0;
    int n_v = 0;
    int max_c_deg = 0;
    bool has_extra_o_row = false;
    std::vector<int> free_to_orig_v;   // maps reduced var idx -> orig var idx [0, sp.n_v)
    std::vector<int> forced_in_orig_v; // orig var idxs pinned to 1
    std::vector<uint8_t> reduced_syn;  // size n_c
    std::vector<float> llrs;           // size n_v
    std::vector<int64_t> w_int;        // size n_v
    std::vector<size_t> v_ptr;         // size n_v + 1
    std::vector<int> v_checks;
    std::vector<size_t> c_ptr;         // size n_c + 1
    std::vector<int> c_vars;
};

// Generic builder matching any SubProblem-like struct with (n_c, n_v, llrs, w_int, v_ptr, v_checks).
// Implements C3 Guards O-1 (no dense_row_limit on o_b), V-0 (disjoint P1/P0), V-1 (deg-0 UNSAT check).
template <typename SubProbT>
inline ReducedSystem build_pinned_system(
    const SubProbT &sp,
    const std::vector<uint64_t> &sp_obs_words, // size sp.n_v * now
    int now,
    const std::vector<uint8_t> &orig_syn,
    bool has_o_pin,
    int o_bit,
    int o_target,
    const std::vector<int> &v1_local,
    const std::vector<int> &v0_local
) {
    ReducedSystem rs;
    std::vector<int8_t> pin_state(static_cast<size_t>(sp.n_v), 0); // +1=in, -1=out
    for (int v : v1_local) {
        if (v < 0 || v >= sp.n_v) continue;
        pin_state[static_cast<size_t>(v)] = 1;
    }
    for (int v : v0_local) {
        if (v < 0 || v >= sp.n_v) continue;
        if (pin_state[static_cast<size_t>(v)] == 1) {
            // C3 Guard V-0: conflicting pin P1 cap P0 != empty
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
            for (size_t e = sp.v_ptr[static_cast<size_t>(v)]; e < sp.v_ptr[static_cast<size_t>(v) + 1]; ++e) {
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
            // No free variable touches o_bit, yet target parity is unsatisfied -> UNSAT
            rs.feasible = false;
            return rs;
        }
    }

    rs.n_c = sp.n_c + extra_c;
    rs.n_v = static_cast<int>(rs.free_to_orig_v.size());
    rs.llrs.reserve(static_cast<size_t>(rs.n_v));
    rs.w_int.reserve(static_cast<size_t>(rs.n_v));
    rs.v_ptr.assign(static_cast<size_t>(rs.n_v + 1), 0);

    size_t nnz = 0;
    for (int i = 0; i < rs.n_v; ++i) {
        int ov = rs.free_to_orig_v[static_cast<size_t>(i)];
        rs.llrs.push_back(sp.llrs[static_cast<size_t>(ov)]);
        rs.w_int.push_back(sp.w_int[static_cast<size_t>(ov)]);
        rs.v_ptr[static_cast<size_t>(i)] = nnz;
        nnz += (sp.v_ptr[static_cast<size_t>(ov) + 1] - sp.v_ptr[static_cast<size_t>(ov)]);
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
        for (size_t e = sp.v_ptr[static_cast<size_t>(ov)]; e < sp.v_ptr[static_cast<size_t>(ov) + 1]; ++e) {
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

    // C3 Guard V-1: if any reduced check has degree 0 AND reduced_syn[c] == 1 -> UNSAT!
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
    std::vector<int> win_checks;       // sorted original check indices in window
    std::vector<int> interior_vars;    // orig var indices whose checks ALL lie in win_checks
    std::vector<int> lit_local_checks; // local check indices [0, win_checks.size()) lit in residual syn
    std::vector<int> check_to_local;   // size sp.n_c, -1 if outside window
};

// Selects a deterministic BFS check-neighborhood of size <= max_win_dets around the
// seed variables (e.g., least-reliable or disagreeing variables, falling back to active c0 faults).
// Fixes all non-interior variables to c0_anchor so any valid interior solution spliced into
// c0_anchor satisfies the full global syndrome H c == s (mod 2).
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
        for (size_t ep = sp.v_ptr[static_cast<size_t>(v)]; ep < sp.v_ptr[static_cast<size_t>(v) + 1]; ++ep) {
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
        for (size_t vp = sp.c_ptr[static_cast<size_t>(c)]; vp < sp.c_ptr[static_cast<size_t>(c) + 1]; ++vp) {
            int v = sp.c_vars[vp];
            for (size_t ep = sp.v_ptr[static_cast<size_t>(v)]; ep < sp.v_ptr[static_cast<size_t>(v) + 1]; ++ep) {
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

    // Residual syndrome on window checks = target_syn XOR checks of exterior c0_anchor == 1 vars
    std::vector<uint8_t> res_syn(ws.win_checks.size(), 0);
    for (size_t i = 0; i < ws.win_checks.size(); ++i) {
        res_syn[i] = target_syn[static_cast<size_t>(ws.win_checks[i])] & 1u;
    }

    std::vector<uint8_t> seen_v(static_cast<size_t>(sp.n_v), 0);
    for (int c : ws.win_checks) {
        for (size_t vp = sp.c_ptr[static_cast<size_t>(c)]; vp < sp.c_ptr[static_cast<size_t>(c) + 1]; ++vp) {
            int v = sp.c_vars[vp];
            if (seen_v[static_cast<size_t>(v)]) continue;
            seen_v[static_cast<size_t>(v)] = 1;
            bool all_inside = true;
            for (size_t ep = sp.v_ptr[static_cast<size_t>(v)]; ep < sp.v_ptr[static_cast<size_t>(v) + 1]; ++ep) {
                if (ws.check_to_local[static_cast<size_t>(sp.v_checks[ep])] < 0) {
                    all_inside = false;
                    break;
                }
            }
            if (all_inside) {
                ws.interior_vars.push_back(v);
            } else if (c0_anchor[static_cast<size_t>(v)] & 1u) {
                for (size_t ep = sp.v_ptr[static_cast<size_t>(v)]; ep < sp.v_ptr[static_cast<size_t>(v) + 1]; ++ep) {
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

// Hand-written deterministic trigger for unlearned arms (V1, V2, VW)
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

// Helper: deterministic check of hand-written VW trigger (used for C2 dominance superset)
inline bool vw_trigger(const ShotFeatures &sf, const ProofreadConfig &cfg) {
    if (cfg.force_all) return true;
    return unlearned_trigger(sf, cfg);
}

} // namespace bootloops_proofreader

#endif // BOOTLOOPS_FTQC_PROOFREADER_HPP
