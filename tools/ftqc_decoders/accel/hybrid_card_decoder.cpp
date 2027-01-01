// Zero-dependency self-contained C++17 Hybrid Telescope + Tesseract Card Decoder
// for general CSS, qLDPC, graphlike, and hybrid BB+Surface detector error models.
//
// Attribution:
//   Fast path & Y-correlated rescue: BootLoops Stateless Telescope Decoder.
//   Escalation fallback: bootloops_tesseract::TesseractCore (Apache-2.0, derived from
//   Google LLC's tesseract-decoder c8f5e32, arXiv:2503.10988 / arXiv:2602.02985).
//   3-Stage Cascade: Projected Telescope -> (on !bp_conv) Unprojected Y-Correlated Telescope
//   -> (on !unproj_bp_conv || obs_disagree || s2c) Unprojected TesseractCore with admissible
//   upper-bound pruning f(n) >= C_tel and strict lower-exact-DEM-cost acceptance.

#include "tesseract_core.hpp"
#if defined(BOOTLOOPS_PX1_AVX2) && (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#define BOOTLOOPS_PX1_VECTOR_ACTIVE
#include "px1_avx2.hpp"
#endif
#include "px1_simd.hpp"
#include "proofreader.hpp"
#include <sys/stat.h>
#include <memory>
#include <map>
#include <set>
//
// Features:
//   * Streaming sparse-v1 ("format": "sparse-v1") & legacy hex DEM.json parser.
//   * Exact O(1) open-addressing MAP lookup for all single-mechanism syndromes (F17).
//   * Dense-row guard (drops parity rows with deg > 1024 from Tanner graph only).
//   * Exact sparse Dijkstra + Edmonds' Blossom MWPM for purely graphlike DEMs (max deg <= 2).
//   * Automatic CSS observable-relevant sector projection (flat CSR, exact safety check).
//   * Connected-component layered NMS BP (check-CSR c2v, zero per-edge v2c array)
//     -> stateless disordered-memory Relay-BP (S1)
//     -> single-pass sparse-PLU Union-Find LSD-CS (S2a) + full-component bitset OSD-CS (S2b)
//        + bounded rescue (S2c)
//     -> exact small-cluster Branch-and-Bound local ML polish (S3).
//
// Protocol: ./telescope_decoder DEM.json
//   Reads one syndrome per line on stdin (`s:d1,d2,...` or hex word).
//   Writes one lowercase hex observable-flip word per input line on stdout.
//   Strictly stateless and deterministic per shot (E07).

#include <algorithm>
#include <condition_variable>
#include <mutex>
#include <thread>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

// ---------- Deterministic hashing & PRNG ----------
inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline double u01_from_u64(uint64_t x) {
    return static_cast<double>(x >> 11) * (1.0 / 9007199254740992.0);
}

inline uint64_t hash_ints(const int *data, size_t len) {
    uint64_t h = splitmix64(static_cast<uint64_t>(len) ^ 0x517cc1b727220a95ULL);
    for (size_t i = 0; i < len; ++i) {
        h = splitmix64(h ^ (static_cast<uint64_t>(static_cast<uint32_t>(data[i])) + 0x9e3779b97f4a7c15ULL));
    }
    return h;
}

inline uint64_t hash_slice_obs(const int *dets, size_t dlen, const uint64_t *obs, int now) {
    uint64_t h = hash_ints(dets, dlen);
    for (int w = 0; w < now; ++w) {
        h = splitmix64(h ^ obs[w]);
    }
    return h;
}

inline int env_int(const char *name, int def_val) {
    const char *v = std::getenv(name);
    if (!v || !*v) return def_val;
    return std::atoi(v);
}

inline float env_float(const char *name, float def_val) {
    const char *v = std::getenv(name);
    if (!v || !*v) return def_val;
    return static_cast<float>(std::atof(v));
}

struct SolverOptions {
    uint64_t seed = 0x517cc1b727220a95ULL;
    int s0_iters = 20;
    int bp_iters = 30;
    int n_legs = 8;
    int s_stop = 1;
    float alpha_nms = 0.625f;
    float s0_damp = 1.0f;
    float s1_damp = 0.85f;
    float gamma0 = 0.10f;
    float gamma_min = -0.25f;
    float gamma_max = 0.65f;
    float dmem_cap = 1000.0f;
    int osd_cs_cand = 64;
    int hard_cl_limit = 64;
    int bnb_max_vars = 20;
    int rescue_legs = 16;
    int dense_row_limit = 1024;
    int rank_precompute_limit = 4096;
    bool use_proj = true;
    bool use_bnb = true;
    bool use_rescue = true;
    bool stop_at_leg_cap = false;
    bool early_s2a = true;
    bool s0_early = false;
    bool use_dmem = false;
    bool dmem_parallel = true;
    bool tel_exact_compat = false;
    bool stats = false;
    bool hybrid_enable = true;
    bool hybrid_force_all = false;
    int hybrid_beam = 15;
    size_t hybrid_pqlimit = 200000;
    int hybrid_orders = 16;
    int hybrid_sparsify_k = 3;
    int hybrid_max_comp_dets = 100000;
    double hybrid_quant_scale = 0.0;
    int hybrid_order_mode = 0; // 0=auto (BFS if comp dets > 12000), 1=index, 2=bfs
    bool hybrid_log_stage3 = false;
    // Trigger v2 locked defaults (M6 for 12k<n_c<=40k, Z6 for n_c>40k; strictly >12k gated)
    bool hybrid_unproj_always = true;
    int hybrid_unproj_legs = 0;
    int hybrid_unproj_s0_legs = 2;
    int hybrid_mcl_escalate = 39;
    size_t hybrid_p2_pq_thresh = 1000000;
    int hybrid_p2_beam = 20;
    size_t hybrid_p2_pqlimit = 500000;
    int hybrid_p2_orders = 16;
    bool hybrid_p2_on_low_conf = true;
    int hybrid_mcl_max_dets = 40000;
    int hybrid_unproj_legs_max_dets = 40000;
    size_t hybrid_p2_pq_thresh_hi = 1750000;
    bool hybrid_p2_beam_climbing = true;
    bool hybrid_mcl_only_nonconv = true;
    bool hybrid_mcl_unproj_only = false;
    int hybrid_p2_beam_hi = 22;
    size_t hybrid_p2_pqlimit_hi = 700000;
    int hybrid_p2_orders_hi = 16;
    // Trigger v3 locked default: escalate max_cl >= 55 on n_c > hybrid_mcl_max_dets (40k)
    int hybrid_mcl_escalate_hi = 55;
    // Windowed Tesseract fallback (PX1 X2b; default 0 = disabled, bit-identical to 54438dd)
    int hybrid_window = 0;
    int hybrid_window_mode = 0;       // 0=BFS, 1=contiguous-index, 2=dual(BFS then contiguous)
    int hybrid_window_trigger = 0;    // 0=!bp_conv||s2_used||s2c, 1=all(P5), 2=0||legs>=thresh
    int hybrid_window_legs_thresh = 20;
    float hybrid_window_conf_lock = 0.0f;
    int hybrid_window_beam = 0;
    int hybrid_window_orders = 0;
    size_t hybrid_window_pqlimit = 0;
    // DS1 Track B deterministic bounded-iteration caps (0 = inherit n_legs/s_stop; CPU-clock-independent)
    int helper_n_legs = 0;
    int helper_s_stop = 0;
    int target_n_legs = 0;
    int target_s_stop = 0;
    bool track_b_bounded = false;

    void set_px1_defaults() {
        // PX1 frozen tuned preset (A5 + Windowed Tesseract W=4000 dual-mode safety net)
        // Tuned strictly on seeds 2450000..2479999 (ANALYSIS-season0-bb288-ppmx-closure-2026-12-23)
        s0_iters = 80;
        bp_iters = 60;
        n_legs = 1201;
        s_stop = 40;
        alpha_nms = 1.0f;
        s1_damp = 0.85f;
        gamma0 = 0.10f;
        gamma_min = -0.14f;
        gamma_max = 0.76f;
        use_dmem = true;
        dmem_parallel = false;
        early_s2a = false;
        s0_early = true;
        hybrid_enable = false;
        hybrid_window = 4000;
        hybrid_window_mode = 2;
        hybrid_window_trigger = 0;
    }

    static SolverOptions from_env() {
        SolverOptions o;
        if (const char *preset = std::getenv("UHR_TELE_PRESET")) {
            if (std::strcmp(preset, "dmem_relay_v1") == 0) {
                // Reconciles IBG1 card-local telescope_decoder.cpp (861fb554)
                o.s0_iters = 80;
                o.bp_iters = 60;
                o.n_legs = 1201;
                o.s_stop = 20;
                o.alpha_nms = 1.0f;
                o.s1_damp = 0.85f;
                o.gamma0 = 0.10f;
                o.gamma_min = -0.14f;
                o.gamma_max = 0.76f;
                o.use_dmem = true;
                o.dmem_parallel = true;
                o.early_s2a = true;
                o.hybrid_enable = false;
            } else if (std::strcmp(preset, "dmem_relay_serial") == 0) {
                o.s0_iters = 80;
                o.bp_iters = 60;
                o.n_legs = 1201;
                o.s_stop = 20;
                o.alpha_nms = 1.0f;
                o.s1_damp = 0.85f;
                o.gamma0 = 0.10f;
                o.gamma_min = -0.14f;
                o.gamma_max = 0.76f;
                o.use_dmem = true;
                o.dmem_parallel = false;
                o.early_s2a = false;
                o.hybrid_enable = false;
            } else if (std::strcmp(preset, "dmem_relay_px1") == 0 ||
                       std::strcmp(preset, "dmem_relay_px1_two_pass") == 0 ||
                       std::strcmp(preset, "pbp3") == 0 ||
                       std::strcmp(preset, "pbp3_research") == 0) {
                o.set_px1_defaults();
            } else if (std::strcmp(preset, "pbp3_bounded") == 0) {
                o.set_px1_defaults();
                o.helper_n_legs = 120;
                o.helper_s_stop = 10;
                o.target_n_legs = 200;
                o.target_s_stop = 20;
                o.track_b_bounded = true;
            }
        }
        o.s0_iters = std::max(1, env_int("UHR_TELE_S0_ITERS", o.s0_iters));
        o.bp_iters = std::max(1, env_int("UHR_TELE_BP_ITERS", o.bp_iters));
        o.n_legs = std::max(1, env_int("UHR_TELE_N_LEGS", o.n_legs));
        o.s_stop = std::max(1, env_int("UHR_TELE_S_STOP", o.s_stop));
        o.helper_n_legs = std::max(0, env_int("UHR_PBP3_HELPER_N_LEGS", o.helper_n_legs));
        o.helper_s_stop = std::max(0, env_int("UHR_PBP3_HELPER_S_STOP", o.helper_s_stop));
        o.target_n_legs = std::max(0, env_int("UHR_PBP3_TARGET_N_LEGS", o.target_n_legs));
        o.target_s_stop = std::max(0, env_int("UHR_PBP3_TARGET_S_STOP", o.target_s_stop));
        if (o.helper_n_legs > 0 || o.helper_s_stop > 0 || o.target_n_legs > 0 || o.target_s_stop > 0 ||
            o.n_legs != 1201 || o.s_stop != 40) {
            o.track_b_bounded = true;
        }
        o.alpha_nms = env_float("UHR_TELE_ALPHA", o.alpha_nms);
        o.s0_damp = env_float("UHR_TELE_S0_DAMP", o.s0_damp);
        o.s1_damp = env_float("UHR_TELE_S1_DAMP", o.s1_damp);
        o.gamma0 = env_float("UHR_TELE_G0", o.gamma0);
        o.gamma_min = env_float("UHR_TELE_GMIN", o.gamma_min);
        o.gamma_max = env_float("UHR_TELE_GMAX", o.gamma_max);
        o.dmem_cap = env_float("UHR_TELE_CAP", o.dmem_cap);
        o.osd_cs_cand = std::max(0, env_int("UHR_TELE_OSD_CAND", o.osd_cs_cand));
        o.hard_cl_limit = std::max(0, env_int("UHR_TELE_HARD_CL", o.hard_cl_limit));
        o.bnb_max_vars = std::max(0, env_int("UHR_TELE_BNB_MAX", o.bnb_max_vars));
        o.rescue_legs = std::max(0, env_int("UHR_TELE_RESCUE_LEGS", o.rescue_legs));
        o.use_proj = (env_int("UHR_TELE_NO_PROJ", o.use_proj ? 0 : 1) == 0);
        o.use_bnb = (env_int("UHR_TELE_NO_BNB", o.use_bnb ? 0 : 1) == 0);
        o.use_rescue = (env_int("UHR_TELE_NO_RESCUE", o.use_rescue ? 0 : 1) == 0);
        o.early_s2a = (env_int("UHR_TELE_NO_EARLY_S2A", o.early_s2a ? 0 : 1) == 0);
        o.s0_early = (env_int("UHR_TELE_S0_EARLY", o.s0_early ? 1 : 0) != 0);
        o.use_dmem = (env_int("UHR_TELE_DMEM", o.use_dmem ? 1 : 0) != 0);
        o.dmem_parallel = (env_int("UHR_TELE_PAR", o.dmem_parallel ? 1 : 0) != 0);
        o.tel_exact_compat = (env_int("UHR_TEL_EXACT_COMPAT", 0) != 0);
        if (const char *sv = std::getenv("UHR_TELE_SEED")) { if (*sv) o.seed = std::strtoull(sv, nullptr, 10); }
        o.stats = (env_int("UHR_TELE_STATS", 0) != 0);
        o.hybrid_enable = (env_int("UHR_HYBRID_DISABLE", o.hybrid_enable ? 0 : 1) == 0);
        o.hybrid_force_all = (env_int("UHR_HYBRID_FORCE_ALL", 0) != 0);
        o.hybrid_beam = std::max(1, env_int("UHR_HYBRID_BEAM", o.hybrid_beam));
        o.hybrid_pqlimit = static_cast<size_t>(std::max(1000, env_int("UHR_HYBRID_PQLIMIT", static_cast<int>(o.hybrid_pqlimit))));
        o.hybrid_orders = std::max(1, env_int("UHR_HYBRID_ORDERS", o.hybrid_orders));
        o.hybrid_sparsify_k = std::max(0, env_int("UHR_HYBRID_SPARSIFY_K", o.hybrid_sparsify_k));
        o.hybrid_max_comp_dets = std::max(0, env_int("UHR_HYBRID_MAX_DETS", o.hybrid_max_comp_dets));
        o.hybrid_quant_scale = static_cast<double>(env_float("UHR_HYBRID_QUANT_SCALE", 0.0f));
        if (const char *om = std::getenv("UHR_HYBRID_ORDER_METHOD")) {
            std::string s(om);
            if (s == "index" || s == "INDEX") o.hybrid_order_mode = 1;
            else if (s == "bfs" || s == "BFS") o.hybrid_order_mode = 2;
            else o.hybrid_order_mode = 0;
        }
        o.hybrid_log_stage3 = (env_int("UHR_HYBRID_LOG_STAGE3", 0) != 0);
        o.hybrid_unproj_always = (env_int("UHR_HYBRID_UNPROJ_ALWAYS", o.hybrid_unproj_always ? 1 : 0) != 0);
        o.hybrid_unproj_legs = std::max(0, env_int("UHR_HYBRID_UNPROJ_LEGS", o.hybrid_unproj_legs));
        o.hybrid_unproj_s0_legs = std::max(0, env_int("UHR_HYBRID_UNPROJ_S0_LEGS", o.hybrid_unproj_s0_legs));
        o.hybrid_mcl_escalate = std::max(0, env_int("UHR_HYBRID_MCL_ESCALATE", o.hybrid_mcl_escalate));
        o.hybrid_p2_pq_thresh = static_cast<size_t>(std::max(0, env_int("UHR_HYBRID_P2_PQ_THRESH", static_cast<int>(o.hybrid_p2_pq_thresh))));
        o.hybrid_p2_beam = std::max(1, env_int("UHR_HYBRID_P2_BEAM", o.hybrid_p2_beam));
        o.hybrid_p2_pqlimit = static_cast<size_t>(std::max(1000, env_int("UHR_HYBRID_P2_PQLIMIT", static_cast<int>(o.hybrid_p2_pqlimit))));
        o.hybrid_p2_orders = std::max(1, env_int("UHR_HYBRID_P2_ORDERS", o.hybrid_p2_orders));
        o.hybrid_p2_on_low_conf = (env_int("UHR_HYBRID_P2_ON_LOW_CONF", o.hybrid_p2_on_low_conf ? 1 : 0) != 0);
        o.hybrid_mcl_max_dets = std::max(0, env_int("UHR_HYBRID_MCL_MAX_DETS", o.hybrid_mcl_max_dets));
        o.hybrid_unproj_legs_max_dets = std::max(0, env_int("UHR_HYBRID_UNPROJ_LEGS_MAX_DETS", o.hybrid_unproj_legs_max_dets));
        o.hybrid_p2_pq_thresh_hi = static_cast<size_t>(std::max(0, env_int("UHR_HYBRID_P2_PQ_THRESH_HI", static_cast<int>(o.hybrid_p2_pq_thresh_hi))));
        o.hybrid_p2_beam_climbing = (env_int("UHR_HYBRID_P2_BEAM_CLIMBING", o.hybrid_p2_beam_climbing ? 1 : 0) != 0);
        o.hybrid_mcl_only_nonconv = (env_int("UHR_HYBRID_MCL_ONLY_NONCONV", o.hybrid_mcl_only_nonconv ? 1 : 0) != 0);
        o.hybrid_mcl_unproj_only = (env_int("UHR_HYBRID_MCL_UNPROJ_ONLY", o.hybrid_mcl_unproj_only ? 1 : 0) != 0);
        o.hybrid_p2_beam_hi = std::max(0, env_int("UHR_HYBRID_P2_BEAM_HI", o.hybrid_p2_beam_hi));
        o.hybrid_p2_pqlimit_hi = static_cast<size_t>(std::max(0, env_int("UHR_HYBRID_P2_PQLIMIT_HI", static_cast<int>(o.hybrid_p2_pqlimit_hi))));
        o.hybrid_p2_orders_hi = std::max(0, env_int("UHR_HYBRID_P2_ORDERS_HI", o.hybrid_p2_orders_hi));
        o.hybrid_mcl_escalate_hi = std::max(0, env_int("UHR_HYBRID_MCL_ESCALATE_HI", o.hybrid_mcl_escalate_hi));
        o.hybrid_window = std::max(0, env_int("UHR_HYBRID_WINDOW", o.hybrid_window));
        o.hybrid_window_mode = env_int("UHR_HYBRID_WINDOW_MODE", o.hybrid_window_mode);
        o.hybrid_window_trigger = env_int("UHR_HYBRID_WINDOW_TRIGGER", o.hybrid_window_trigger);
        o.hybrid_window_legs_thresh = std::max(1, env_int("UHR_HYBRID_WINDOW_LEGS", o.hybrid_window_legs_thresh));
        o.hybrid_window_conf_lock = env_float("UHR_HYBRID_WINDOW_CONF_LOCK", o.hybrid_window_conf_lock);
        o.hybrid_window_beam = std::max(0, env_int("UHR_HYBRID_WINDOW_BEAM", o.hybrid_window_beam));
        o.hybrid_window_orders = std::max(0, env_int("UHR_HYBRID_WINDOW_ORDERS", o.hybrid_window_orders));
        int wpq = env_int("UHR_HYBRID_WINDOW_PQLIMIT", 0);
        o.hybrid_window_pqlimit = wpq > 0 ? static_cast<size_t>(wpq) : 0;
        return o;
    }
};

// ---------- Observable word helpers ----------
inline bool obs_less(const uint64_t *a, const uint64_t *b, int now) {
    for (int w = now - 1; w >= 0; --w) {
        if (a[w] != b[w]) return a[w] < b[w];
    }
    return false;
}

inline void mask_obs_words(uint64_t *w, int n_obs, int now) {
    if (n_obs <= 0) {
        for (int i = 0; i < now; ++i) w[i] = 0ULL;
        return;
    }
    int rem = n_obs & 63;
    if (rem != 0) {
        w[now - 1] &= ((1ULL << rem) - 1ULL);
    }
}

inline void obs_mul10_add(std::vector<uint64_t> &words, uint32_t digit) {
    uint64_t carry = digit;
    for (size_t i = 0; i < words.size(); ++i) {
        __uint128_t val = static_cast<__uint128_t>(words[i]) * 10u + carry;
        words[i] = static_cast<uint64_t>(val);
        carry = static_cast<uint64_t>(val >> 64);
    }
}

inline std::string format_hex_obs(const uint64_t *obs, int now) {
    static const char *HEX = "0123456789abcdef";
    int top = now - 1;
    while (top > 0 && obs[top] == 0ULL) --top;
    uint64_t hi = obs[top];
    if (hi == 0ULL && top == 0) return "0";
    std::string out;
    out.reserve(static_cast<size_t>(top + 1) * 16);
    int started = 0;
    for (int shift = 60; shift >= 0; shift -= 4) {
        uint8_t nib = static_cast<uint8_t>((hi >> shift) & 0xFULL);
        if (nib || started) {
            out.push_back(HEX[nib]);
            started = 1;
        }
    }
    for (int w = top - 1; w >= 0; --w) {
        uint64_t v = obs[w];
        for (int shift = 60; shift >= 0; shift -= 4) {
            out.push_back(HEX[(v >> shift) & 0xFULL]);
        }
    }
    return out;
}

inline void canonicalize_dets_toggle(std::vector<int> &dets, int n_det) {
    size_t write = 0;
    for (size_t i = 0; i < dets.size(); ++i) {
        int d = dets[i];
        if (d >= 0 && d < n_det) dets[write++] = d;
    }
    dets.resize(write);
    if (dets.size() <= 1) return;
    if (!std::is_sorted(dets.begin(), dets.end())) {
        std::sort(dets.begin(), dets.end());
    }
    size_t out = 0;
    size_t i = 0;
    const size_t n = dets.size();
    while (i < n) {
        size_t j = i + 1;
        while (j < n && dets[j] == dets[i]) ++j;
        if ((j - i) & 1U) dets[out++] = dets[i];
        i = j;
    }
    dets.resize(out);
}

// ---------- Compact flat CSR DEM + Open-Addressing MAP table ----------
struct MechStore {
    int n_det = 0;
    int n_obs = 0;
    int n_obs_words = 1;
    int n_mechs = 0;

    std::vector<size_t> v_ptr;          // size n_mechs + 1
    std::vector<int> v_checks;          // flat sorted det indices
    std::vector<double> probs;          // size n_mechs (best single p)
    std::vector<uint64_t> obs_words;    // size n_mechs * n_obs_words

    // Open-addressing hash table mapping sorted det_tuple -> mech index (for O(1) F17 lookup)
    struct Slot {
        uint32_t idx_plus1 = 0;
        uint32_t hash32 = 0;
    };
    std::vector<Slot> table;
    size_t n_entries = 0;

    void init_table(size_t pow2_cap) {
        size_t cap = 1024;
        while (cap < pow2_cap) cap <<= 1;
        table.assign(cap, Slot{});
        n_entries = 0;
    }

    inline bool slice_eq(int mech_idx, const int *dets, size_t dlen) const {
        const size_t beg = v_ptr[mech_idx];
        const size_t end = v_ptr[mech_idx + 1];
        if (end - beg != dlen) return false;
        return (std::memcmp(&v_checks[beg], dets, dlen * sizeof(int)) == 0);
    }

    void rehash(size_t new_cap) {
        std::vector<Slot> nt(new_cap, Slot{});
        const size_t mask = new_cap - 1;
        for (const auto &s : table) {
            if (s.idx_plus1 == 0) continue;
            int idx = static_cast<int>(s.idx_plus1 - 1);
            size_t pos = static_cast<size_t>(s.hash32) & mask;
            while (nt[pos].idx_plus1 != 0) pos = (pos + 1) & mask;
            nt[pos] = s;
            (void)idx;
        }
        table.swap(nt);
    }

    int find_mech(const int *dets, size_t dlen, uint64_t h64) const {
        if (table.empty() || dlen == 0) return -1;
        const size_t mask = table.size() - 1;
        const uint32_t h32 = static_cast<uint32_t>(h64 ^ (h64 >> 32));
        size_t pos = static_cast<size_t>(h32) & mask;
        while (true) {
            const Slot &s = table[pos];
            if (s.idx_plus1 == 0) return -1;
            if (s.hash32 == h32) {
                int idx = static_cast<int>(s.idx_plus1 - 1);
                if (slice_eq(idx, dets, dlen)) return idx;
            }
            pos = (pos + 1) & mask;
        }
    }

    // Exact MAP upsert: higher p wins; tie-break lower obs_mask.
    int upsert_map_slice(const int *dets, size_t dlen, double p, const uint64_t *ow) {
        if (dlen == 0) return -1;
        if (table.empty()) init_table(65536);
        if ((n_entries + 1) * 10 >= table.size() * 6) {
            rehash(table.size() << 1);
        }
        const uint64_t h64 = hash_ints(dets, dlen);
        const uint32_t h32 = static_cast<uint32_t>(h64 ^ (h64 >> 32));
        const size_t mask = table.size() - 1;
        size_t pos = static_cast<size_t>(h32) & mask;
        while (true) {
            Slot &s = table[pos];
            if (s.idx_plus1 == 0) {
                int idx = n_mechs++;
                if (v_ptr.empty()) v_ptr.push_back(0);
                v_checks.insert(v_checks.end(), dets, dets + dlen);
                v_ptr.push_back(v_checks.size());
                probs.push_back(p);
                obs_words.insert(obs_words.end(), ow, ow + n_obs_words);
                s.idx_plus1 = static_cast<uint32_t>(idx + 1);
                s.hash32 = h32;
                ++n_entries;
                return idx;
            }
            if (s.hash32 == h32) {
                int idx = static_cast<int>(s.idx_plus1 - 1);
                if (slice_eq(idx, dets, dlen)) {
                    double cur_p = probs[idx];
                    uint64_t *dst_obs = &obs_words[static_cast<size_t>(idx) * n_obs_words];
                    if (p > cur_p || (p == cur_p && obs_less(ow, dst_obs, n_obs_words))) {
                        probs[idx] = p;
                        std::copy_n(ow, n_obs_words, dst_obs);
                    }
                    return idx;
                }
            }
            pos = (pos + 1) & mask;
        }
    }

    int upsert_map(const std::vector<int> &dets, double p, const uint64_t *ow) {
        return upsert_map_slice(dets.data(), dets.size(), p, ow);
    }
};

// ---------- Buffered Streaming File Reader ----------
class BufferedReader {
    FILE *fp_ = nullptr;
    std::vector<char> buf_;
    size_t pos_ = 0;
    size_t end_ = 0;
    bool eof_ = false;

    bool refill() {
        if (eof_) return false;
        size_t got = std::fread(buf_.data(), 1, buf_.size(), fp_);
        pos_ = 0;
        end_ = got;
        if (got == 0) {
            eof_ = true;
            return false;
        }
        return true;
    }

public:
    explicit BufferedReader(const std::string &path, size_t buf_sz = (1u << 20))
        : buf_(buf_sz) {
        fp_ = std::fopen(path.c_str(), "rb");
        if (!fp_) throw std::runtime_error("Cannot open DEM file: " + path);
    }
    ~BufferedReader() {
        if (fp_) std::fclose(fp_);
    }

    inline int peek() {
        if (pos_ >= end_ && !refill()) return -1;
        return static_cast<unsigned char>(buf_[pos_]);
    }
    inline int get() {
        if (pos_ >= end_ && !refill()) return -1;
        return static_cast<unsigned char>(buf_[pos_++]);
    }
    inline void skip_ws() {
        while (true) {
            int c = peek();
            if (c < 0) return;
            if (c == ' ' || c == '\t' || c == '\n' || c == '\r') get();
            else return;
        }
    }
    inline void skip_ws_comma() {
        while (true) {
            int c = peek();
            if (c < 0) return;
            if (c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == ',') get();
            else return;
        }
    }
    std::string read_json_string() {
        std::string out;
        int c = get(); // opening '"'
        (void)c;
        while ((c = get()) >= 0) {
            if (c == '\\') {
                int e = get();
                if (e < 0) break;
                out.push_back(static_cast<char>(e));
            } else if (c == '"') {
                break;
            } else {
                out.push_back(static_cast<char>(c));
            }
        }
        return out;
    }
    uint64_t read_u64() {
        skip_ws();
        uint64_t val = 0;
        while (true) {
            int c = peek();
            if (c >= '0' && c <= '9') {
                val = val * 10ULL + static_cast<uint64_t>(c - '0');
                get();
            } else {
                break;
            }
        }
        return val;
    }
    void read_json_value_skip() {
        skip_ws();
        int c = peek();
        if (c < 0) return;
        if (c == '"') {
            (void)read_json_string();
        } else if (c == '[' || c == '{') {
            int close_ch = (c == '[') ? ']' : '}';
            int depth = 0;
            while ((c = get()) >= 0) {
                if (c == '"') {
                    while ((c = get()) >= 0) {
                        if (c == '\\') get();
                        else if (c == '"') break;
                    }
                } else if (c == '[' || c == '{') {
                    ++depth;
                } else if (c == ']' || c == '}') {
                    --depth;
                    if (depth == 0) break;
                }
            }
            (void)close_ch;
        } else {
            while ((c = peek()) >= 0 && c != ',' && c != '}' && c != ']' && !std::isspace(c)) {
                get();
            }
        }
    }
    double read_prob_token(bool strict = false) {
        skip_ws();
        char tok[128];
        size_t len = 0;
        bool quoted = (peek() == '"');
        if (quoted) get();
        while (true) {
            int c = peek();
            if (c < 0) break;
            if (quoted) {
                if (c == '"') { get(); break; }
            } else {
                if (c == ',' || c == ']' || std::isspace(c)) break;
            }
            if (len + 1 < sizeof(tok)) tok[len++] = static_cast<char>(c);
            else if (strict) throw std::runtime_error("oversize two-pass probability token");
            get();
        }
        tok[len] = '\0';
        auto parse = [&](const char *start) {
            char *end;
            double value = std::strtod(start, &end);
            if (strict && (end == start || *end || !std::isfinite(value)))
                throw std::runtime_error("invalid two-pass probability token");
            return value;
        };
        char *slash = std::strchr(tok, '/');
        if (slash) {
            *slash = '\0';
            double num = parse(tok);
            double den = parse(slash + 1);
            if (strict && den <= 0) throw std::runtime_error("invalid two-pass probability denominator");
            return (den > 0.0) ? (num / den) : 0.0;
        }
        return parse(tok);
    }
};

inline void parse_legacy_hex_mech(
    const std::string &hex,
    int n_det,
    int n_obs,
    int now,
    std::vector<int> &out_dets,
    std::vector<uint64_t> &out_obs
) {
    out_dets.clear();
    std::fill(out_obs.begin(), out_obs.end(), 0ULL);
    int n = static_cast<int>(hex.size());
    int start_off = 0;
    if (n >= 2 && hex[0] == '0' && (hex[1] == 'x' || hex[1] == 'X')) start_off = 2;
    int bit_base = 0;
    for (int pos = n; pos > start_off; pos -= 16) {
        int s = std::max(start_off, pos - 16);
        uint64_t v = 0;
        for (int k = s; k < pos; ++k) {
            char ch = hex[k];
            uint64_t d = 0;
            if (ch >= '0' && ch <= '9') d = static_cast<uint64_t>(ch - '0');
            else if (ch >= 'a' && ch <= 'f') d = static_cast<uint64_t>(10 + ch - 'a');
            else if (ch >= 'A' && ch <= 'F') d = static_cast<uint64_t>(10 + ch - 'A');
            v = (v << 4) | d;
        }
        while (v) {
            int b = __builtin_ctzll(v);
            int idx = bit_base + b;
            if (idx < n_det) {
                out_dets.push_back(idx);
            } else {
                int j = idx - n_det;
                if (j >= 0 && j < n_obs) {
                    int wi = j >> 6;
                    if (wi < now) out_obs[wi] |= (1ULL << (j & 63));
                }
            }
            v &= (v - 1);
        }
        bit_base += 64;
    }
}

// ---------- Streaming JSON DEM Loader (sparse-v1 & legacy hex) ----------
struct RawMechRec {
    double p = 0.0;
    bool is_hex = false;
    std::vector<int> dets;
    std::string hex_str;
    std::vector<uint64_t> obs_dec;
};

struct RawMechStore {
    int n_det = 0;
    int n_obs = 0;
    int n_obs_words = 1;
    size_t n_mechs = 0;
    std::vector<double> probs;
    std::vector<size_t> det_ptr;
    std::vector<int> dets;
    std::vector<uint64_t> obs_words;

    void clear_and_release() {
        std::vector<double>().swap(probs);
        std::vector<size_t>().swap(det_ptr);
        std::vector<int>().swap(dets);
        std::vector<uint64_t>().swap(obs_words);
        n_mechs = 0;
    }
};

static inline bool is_regular_file_path(const char *path) {
    struct stat st{};
    return path && stat(path, &st) == 0 && S_ISREG(st.st_mode);
}

inline MechStore load_dem_streaming(const std::string &path, std::vector<RawMechRec> *original = nullptr,
                                    bool preserve_stock_deferred_width = false,
                                    RawMechStore *raw_csr = nullptr,
                                    bool skip_stock_ms = false,
                                    bool full_deferred_obs = false) {
    const bool need_orig = (original != nullptr || raw_csr != nullptr);
    const bool grow_obs = need_orig || full_deferred_obs;
    BufferedReader br(path);
    int n_det = -1;
    int n_obs = -1;
    bool is_sparse_hint = false;
    bool saw_format = false;
    int now = 1;
    MechStore ms;
    if (!skip_stock_ms) {
        ms.v_ptr.push_back(0);
        ms.init_table(65536);
    }
    if (raw_csr) {
        raw_csr->clear_and_release();
        raw_csr->det_ptr.push_back(0);
    }

    std::vector<int> dets_tmp;
    dets_tmp.reserve(16);
    std::vector<uint64_t> obs_tmp(1, 0ULL);
    std::vector<RawMechRec> deferred;
    bool deferred_mode = false;
    std::vector<uint64_t> label_tmp;

    auto finalize_record = [&](double p, std::vector<int> &dt, std::vector<uint64_t> &ow) {
        if (need_orig) {
            if (!(p >= 0 && p <= 1)) throw std::runtime_error("invalid two-pass mechanism probability");
            for (int d : dt) if (d < 0 || d >= ms.n_det)
                throw std::runtime_error("two-pass detector outside declared dimensions");
            std::sort(dt.begin(), dt.end());
            if (std::adjacent_find(dt.begin(), dt.end()) != dt.end())
                throw std::runtime_error("duplicate detector in two-pass mechanism");
            label_tmp.assign(static_cast<size_t>(ms.n_obs_words), 0ULL);
            for (size_t w = 0; w < ow.size(); ++w) {
                if (w < label_tmp.size()) label_tmp[w] = ow[w];
                else if (ow[w]) throw std::runtime_error("oversize two-pass observable");
            }
            const size_t nwords = label_tmp.size();
            uint64_t top_before = label_tmp.back();
            mask_obs_words(label_tmp.data(), ms.n_obs, ms.n_obs_words);
            if (label_tmp.back() != top_before) throw std::runtime_error("oversize two-pass observable");
            if (original) {
                original->push_back({p, false, dt, {}, label_tmp});
            }
            if (raw_csr) {
                raw_csr->probs.push_back(p);
                raw_csr->dets.insert(raw_csr->dets.end(), dt.begin(), dt.end());
                raw_csr->det_ptr.push_back(raw_csr->dets.size());
                raw_csr->obs_words.insert(raw_csr->obs_words.end(), label_tmp.begin(), label_tmp.begin() + nwords);
                ++raw_csr->n_mechs;
            }
        }
        if (skip_stock_ms) return;
        if (p <= 0.0 || p >= 0.5) return;
        canonicalize_dets_toggle(dt, ms.n_det);
        if (dt.empty()) return;
        mask_obs_words(ow.data(), ms.n_obs, ms.n_obs_words);
        if (preserve_stock_deferred_width && deferred_mode && ow.size() > 4)
            std::fill(ow.begin()+4, ow.end(), 0);
        ms.upsert_map(dt, p, ow.data());
    };

    auto parse_mechanisms_array = [&]() {
        int c = br.get(); // '['
        if (need_orig && c != '[') throw std::runtime_error("invalid two-pass mechanism list");
        while (true) {
            br.skip_ws_comma();
            int nc = br.peek();
            if (nc < 0 || nc == ']') {
                if (nc == ']') br.get();
                break;
            }
            if (nc != '[') {
                if (need_orig) throw std::runtime_error("invalid two-pass mechanism record");
                br.read_json_value_skip();
                continue;
            }
            br.get(); // '['
            double p = br.read_prob_token(need_orig);
            br.skip_ws_comma();
            int kind = br.peek();
            bool mech_sparse = (kind == '[');
            if (!saw_format) {
                is_sparse_hint = mech_sparse;
                saw_format = true;
            }
            if (mech_sparse) {
                br.get(); // '['
                dets_tmp.clear();
                while (true) {
                    br.skip_ws_comma();
                    int dc = br.peek();
                    if (dc < 0 || dc == ']') {
                        if (dc == ']') br.get();
                        break;
                    }
                    int val = 0;
                    bool neg = false;
                    if (dc == '-') { neg = true; br.get(); dc = br.peek(); }
                    if (need_orig && (neg || !std::isdigit(dc)))
                        throw std::runtime_error("invalid two-pass detector index");
                    while (dc >= '0' && dc <= '9') {
                        if (need_orig && val > (std::numeric_limits<int>::max()-(dc-'0'))/10)
                            throw std::runtime_error("two-pass detector index overflow");
                        val = val * 10 + (dc - '0');
                        br.get();
                        dc = br.peek();
                    }
                    if (need_orig && dc != ',' && dc != ']' && !std::isspace(dc))
                        throw std::runtime_error("invalid two-pass detector index");
                    if (!neg) dets_tmp.push_back(val);
                }
                br.skip_ws_comma();
                std::fill(obs_tmp.begin(), obs_tmp.end(), 0ULL);
                if (grow_obs) obs_tmp.assign(1, 0ULL);
                else if (deferred_mode) obs_tmp.assign(4, 0ULL);
                bool obs_quoted = (br.peek() == '"');
                if (obs_quoted) br.get();
                if (need_orig && !std::isdigit(br.peek())) throw std::runtime_error("missing two-pass observable mask");
                while (true) {
                    int oc = br.peek();
                    if (oc >= '0' && oc <= '9') {
                        if (grow_obs) {
                            if (obs_tmp.back() > (UINT64_MAX - 9) / 10) obs_tmp.push_back(0);
                            obs_mul10_add(obs_tmp, static_cast<uint32_t>(oc - '0'));
                        } else if (now == 1 && !deferred_mode) {
                            obs_tmp[0] = obs_tmp[0] * 10ULL + static_cast<uint64_t>(oc - '0');
                        } else {
                            obs_mul10_add(obs_tmp, static_cast<uint32_t>(oc - '0'));
                        }
                        br.get();
                    } else {
                        break;
                    }
                }
                if (need_orig && !((obs_quoted && br.peek() == '"') || (!obs_quoted && (br.peek() == ']' || std::isspace(br.peek())))))
                    throw std::runtime_error("invalid two-pass observable mask");
                if (grow_obs && !deferred_mode && obs_tmp.size() < static_cast<size_t>(now)) obs_tmp.resize(now);
                if (obs_quoted && br.peek() == '"') br.get();
                if (need_orig) {
                    br.skip_ws();
                    if (br.get() != ']') throw std::runtime_error("invalid two-pass mechanism record");
                } else while ((nc = br.get()) >= 0 && nc != ']') {}
                if (deferred_mode) {
                    if (need_orig || (p > 0.0 && p < 0.5)) {
                        deferred.push_back(RawMechRec{p, false, dets_tmp, "", obs_tmp});
                    }
                } else {
                    finalize_record(p, dets_tmp, obs_tmp);
                }
            } else {
                if (need_orig) throw std::runtime_error("two-pass requires sparse-v1 mechanisms");
                // Legacy hex string mechanism
                std::string hex;
                if (kind == '"') {
                    hex = br.read_json_string();
                } else {
                    br.read_json_value_skip();
                }
                while ((nc = br.get()) >= 0 && nc != ']') {}
                if (deferred_mode) {
                    if (need_orig || (p > 0.0 && p < 0.5)) {
                        deferred.push_back(RawMechRec{p, true, {}, std::move(hex), {}});
                    }
                } else {
                    parse_legacy_hex_mech(hex, ms.n_det, ms.n_obs, now, dets_tmp, obs_tmp);
                    finalize_record(p, dets_tmp, obs_tmp);
                }
            }
        }
    };

    br.skip_ws();
    if (br.get() != '{') throw std::runtime_error("DEM JSON must start with '{'");
    while (true) {
        br.skip_ws_comma();
        int c = br.peek();
        if (c < 0 || c == '}') break;
        if (c != '"') { br.get(); continue; }
        std::string key = br.read_json_string();
        br.skip_ws();
        if (br.peek() == ':') br.get();
        br.skip_ws();
        if (key == "num_detectors") {
            n_det = static_cast<int>(br.read_u64());
            ms.n_det = n_det;
        } else if (key == "num_observables") {
            n_obs = static_cast<int>(br.read_u64());
            ms.n_obs = n_obs;
            now = std::max(1, (n_obs + 63) / 64);
            ms.n_obs_words = now;
            obs_tmp.assign(now, 0ULL);
        } else if (key == "format") {
            if (br.peek() == '"') {
                std::string fmt = br.read_json_string();
                is_sparse_hint = (fmt == "sparse-v1");
                saw_format = true;
            } else {
                br.read_json_value_skip();
            }
        } else if (key == "mechanisms") {
            if (n_det < 0 || n_obs < 0) {
                deferred_mode = true;
            } else {
                ms.n_det = n_det;
                ms.n_obs = n_obs;
                now = std::max(1, (n_obs + 63) / 64);
                ms.n_obs_words = now;
                obs_tmp.assign(now, 0ULL);
            }
            parse_mechanisms_array();
        } else {
            br.read_json_value_skip();
        }
    }
    (void)is_sparse_hint;

    if (n_det < 0) n_det = 0;
    if (n_obs < 0) n_obs = 0;
    ms.n_det = n_det;
    ms.n_obs = n_obs;
    now = std::max(1, (n_obs + 63) / 64);
    ms.n_obs_words = now;
    if (raw_csr) {
        raw_csr->n_det = n_det;
        raw_csr->n_obs = n_obs;
        raw_csr->n_obs_words = now;
    }

    if (!deferred.empty()) {
        obs_tmp.assign(now, 0ULL);
        for (auto &rec : deferred) {
            if (rec.is_hex) {
                parse_legacy_hex_mech(rec.hex_str, n_det, n_obs, now, dets_tmp, obs_tmp);
                finalize_record(rec.p, dets_tmp, obs_tmp);
            } else {
                if (grow_obs && rec.obs_dec.size() > obs_tmp.size()) obs_tmp.resize(rec.obs_dec.size());
                std::fill(obs_tmp.begin(), obs_tmp.end(), 0ULL);
                for (int w = 0; w < static_cast<int>(obs_tmp.size()) && w < static_cast<int>(rec.obs_dec.size()); ++w) {
                    obs_tmp[w] = rec.obs_dec[w];
                }
                finalize_record(rec.p, rec.dets, obs_tmp);
            }
        }
    }
    return ms;
}

// ---------- Tanner Graph CSR (filtered for dense rows, optional projection) ----------
struct SparseDem {
    int n_dets = 0;
    int n_obs = 0;
    int n_obs_words = 1;
    int n_mechs = 0;
    int max_mech_deg = 0;

    std::vector<double> probs;
    std::vector<float> llrs;
    std::vector<int64_t> w_int;
    std::vector<size_t> checks_ptr;
    std::vector<int> checks_vars;
    std::vector<size_t> v_ptr;
    std::vector<int> v_checks;
    std::vector<uint64_t> obs_words;
};

inline SparseDem build_filtered_dem(
    const MechStore &ms,
    int dense_row_limit,
    std::vector<uint8_t> &dense_row_out,
    int &dropped_rows_out
) {
    const int nd = ms.n_det;
    const int nm = ms.n_mechs;
    const int now = ms.n_obs_words;

    std::vector<int> deg(nd, 0);
    for (int m = 0; m < nm; ++m) {
        for (size_t p = ms.v_ptr[m]; p < ms.v_ptr[m + 1]; ++p) {
            deg[ms.v_checks[p]]++;
        }
    }
    dense_row_out.assign(nd, 0);
    dropped_rows_out = 0;
    for (int d = 0; d < nd; ++d) {
        if (deg[d] > dense_row_limit) {
            dense_row_out[d] = 1;
            ++dropped_rows_out;
        }
    }

    SparseDem out;
    out.n_dets = nd;
    out.n_obs = ms.n_obs;
    out.n_obs_words = now;
    out.v_ptr.push_back(0);
    out.probs.reserve(nm);
    out.llrs.reserve(nm);
    out.v_checks.reserve(ms.v_checks.size());
    out.obs_words.reserve(static_cast<size_t>(nm) * now);

    std::vector<int> tmp;
    if (dropped_rows_out == 0) {
        // Fast path: all columns already unique and dense-free
        out.n_mechs = nm;
        out.probs = ms.probs;
        out.v_ptr = ms.v_ptr;
        out.v_checks = ms.v_checks;
        out.obs_words = ms.obs_words;
        out.llrs.resize(nm);
        for (int m = 0; m < nm; ++m) {
            double pc = std::min(0.4999999, std::max(1e-15, out.probs[m]));
            const double lval = std::log((1.0 - pc) / pc);
        out.llrs[m] = static_cast<float>(lval);
        out.w_int.push_back(std::max<int64_t>(1, std::llround(1000000.0 * lval)));
            int kd = static_cast<int>(out.v_ptr[m + 1] - out.v_ptr[m]);
            if (kd > out.max_mech_deg) out.max_mech_deg = kd;
        }
    } else {
        // Re-dedup after dropping dense rows (exact MAP merge by max p, tie-break lower obs)
        MechStore tmp_ms;
        tmp_ms.n_det = nd;
        tmp_ms.n_obs = ms.n_obs;
        tmp_ms.n_obs_words = now;
        tmp_ms.v_ptr.push_back(0);
        tmp_ms.init_table(std::max<size_t>(1024, static_cast<size_t>(nm) * 2));
        for (int m = 0; m < nm; ++m) {
            tmp.clear();
            for (size_t p = ms.v_ptr[m]; p < ms.v_ptr[m + 1]; ++p) {
                int d = ms.v_checks[p];
                if (!dense_row_out[d]) tmp.push_back(d);
            }
            if (tmp.empty()) continue;
            tmp_ms.upsert_map(tmp, ms.probs[m], &ms.obs_words[static_cast<size_t>(m) * now]);
        }
        out.n_mechs = tmp_ms.n_mechs;
        out.probs = std::move(tmp_ms.probs);
        out.v_ptr = std::move(tmp_ms.v_ptr);
        out.v_checks = std::move(tmp_ms.v_checks);
        out.obs_words = std::move(tmp_ms.obs_words);
        out.llrs.resize(out.n_mechs);
        out.w_int.resize(out.n_mechs);
        for (int m = 0; m < out.n_mechs; ++m) {
            double pc = std::min(0.4999999, std::max(1e-15, out.probs[m]));
            const double lval = std::log((1.0 - pc) / pc);
            out.llrs[m] = static_cast<float>(lval);
            out.w_int[m] = std::max<int64_t>(1, std::llround(1000000.0 * lval));
            int kd = static_cast<int>(out.v_ptr[m + 1] - out.v_ptr[m]);
            if (kd > out.max_mech_deg) out.max_mech_deg = kd;
        }
    }

    // Build check CSR
    std::vector<size_t> c_cnt(nd, 0);
    for (int m = 0; m < out.n_mechs; ++m) {
        for (size_t p = out.v_ptr[m]; p < out.v_ptr[m + 1]; ++p) {
            c_cnt[out.v_checks[p]]++;
        }
    }
    out.checks_ptr.assign(nd + 1, 0);
    for (int d = 0; d < nd; ++d) out.checks_ptr[d + 1] = out.checks_ptr[d] + c_cnt[d];
    out.checks_vars.resize(out.checks_ptr[nd]);
    std::vector<size_t> fill = out.checks_ptr;
    for (int m = 0; m < out.n_mechs; ++m) {
        for (size_t p = out.v_ptr[m]; p < out.v_ptr[m + 1]; ++p) {
            out.checks_vars[fill[out.v_checks[p]]++] = m;
        }
    }
    return out;
}

// ---------- Flat-CSR Automatic CSS Observable-Relevant Sector Projection ----------
inline bool build_projected_dem(
    const SparseDem &dem,
    SparseDem &proj_out,
    std::vector<int> &rel_to_orig_det
) {
    if (dem.n_dets <= 0 || dem.n_obs <= 0 || dem.n_mechs <= 0) return false;
    const int nd = dem.n_dets;
    const int nm = dem.n_mechs;
    const int now = dem.n_obs_words;

    // Flat open-addressing signature set referencing dem.v_checks directly (zero heap allocs/mech!)
    struct SigSlot {
        uint32_t idx_plus1 = 0;
        uint32_t hash32 = 0;
    };
    size_t cap = 1024;
    while (cap * 6 < static_cast<size_t>(nm) * 10) cap <<= 1;
    std::vector<SigSlot> sig_tab(cap);
    const size_t mask = cap - 1;
    std::vector<size_t> by_d0_cnt(nd, 0);

    auto sig_insert = [&](int m) {
        const size_t beg = dem.v_ptr[m];
        const size_t end = dem.v_ptr[m + 1];
        if (beg == end) return;
        const size_t len = end - beg;
        uint64_t h64 = hash_ints(&dem.v_checks[beg], len);
        uint32_t h32 = static_cast<uint32_t>(h64 ^ (h64 >> 32));
        size_t pos = static_cast<size_t>(h32) & mask;
        while (sig_tab[pos].idx_plus1 != 0) pos = (pos + 1) & mask;
        sig_tab[pos] = {static_cast<uint32_t>(m + 1), h32};
        by_d0_cnt[dem.v_checks[beg]]++;
    };
    auto sig_contains = [&](const int *data, size_t len) -> bool {
        uint64_t h64 = hash_ints(data, len);
        uint32_t h32 = static_cast<uint32_t>(h64 ^ (h64 >> 32));
        size_t pos = static_cast<size_t>(h32) & mask;
        while (true) {
            const SigSlot &s = sig_tab[pos];
            if (s.idx_plus1 == 0) return false;
            if (s.hash32 == h32) {
                int om = static_cast<int>(s.idx_plus1 - 1);
                size_t ob = dem.v_ptr[om], oe = dem.v_ptr[om + 1];
                if (oe - ob == len && std::memcmp(&dem.v_checks[ob], data, len * sizeof(int)) == 0) {
                    return true;
                }
            }
            pos = (pos + 1) & mask;
        }
    };

    for (int m = 0; m < nm; ++m) sig_insert(m);

    std::vector<size_t> by_d0_ptr(nd + 1, 0);
    for (int d = 0; d < nd; ++d) by_d0_ptr[d + 1] = by_d0_ptr[d] + by_d0_cnt[d];
    std::vector<int> by_d0(by_d0_ptr[nd]);
    std::vector<size_t> by_d0_fill = by_d0_ptr;
    for (int m = 0; m < nm; ++m) {
        size_t beg = dem.v_ptr[m];
        if (beg < dem.v_ptr[m + 1]) {
            by_d0[by_d0_fill[dem.v_checks[beg]]++] = m;
        }
    }

    std::vector<uint8_t> pure(nm, 1);
    std::vector<int> rem;
    rem.reserve(32);
    for (int m = 0; m < nm; ++m) {
        const size_t mb = dem.v_ptr[m], me = dem.v_ptr[m + 1];
        const size_t sz_m = me - mb;
        if (sz_m < 2) continue;
        const int *dm = &dem.v_checks[mb];
        const int d0 = dm[0];
        const size_t cbeg = by_d0_ptr[d0], cend = by_d0_ptr[d0 + 1];
        // Guard against pathological ultra-wide bucket (never happens for deg <= 1024)
        for (size_t bi = cbeg; bi < cend; ++bi) {
            int cand_m = by_d0[bi];
            const size_t cb = dem.v_ptr[cand_m], ce = dem.v_ptr[cand_m + 1];
            const size_t sz_c = ce - cb;
            if (sz_c >= sz_m) continue;
            const int *dc = &dem.v_checks[cb];
            size_t i = 0, j = 0;
            rem.clear();
            while (i < sz_m && j < sz_c) {
                if (dm[i] == dc[j]) { ++i; ++j; }
                else if (dm[i] < dc[j]) { rem.push_back(dm[i++]); }
                else { break; }
            }
            if (j == sz_c) {
                while (i < sz_m) rem.push_back(dm[i++]);
                if (!rem.empty() && sig_contains(rem.data(), rem.size())) {
                    pure[m] = 0;
                    break;
                }
            }
        }
    }
    // Free signature tables before allocating BFS / projected map
    std::vector<SigSlot>().swap(sig_tab);
    std::vector<int>().swap(by_d0);
    std::vector<size_t>().swap(by_d0_ptr);
    std::vector<size_t>().swap(by_d0_fill);
    std::vector<size_t>().swap(by_d0_cnt);

    auto has_obs_nz = [&](int m) -> bool {
        const size_t base = static_cast<size_t>(m) * now;
        for (int w = 0; w < now; ++w) {
            if (dem.obs_words[base + w] != 0ULL) return true;
        }
        return false;
    };

    // Union-Find over detectors across pure mechanisms (zero adjacency list allocation!)
    std::vector<int> uf(nd);
    std::iota(uf.begin(), uf.end(), 0);
    auto uf_find = [&](int x) {
        int r = x;
        while (uf[r] != r) r = uf[r];
        while (uf[x] != r) { int p = uf[x]; uf[x] = r; x = p; }
        return r;
    };
    auto uf_union = [&](int a, int b) {
        a = uf_find(a);
        b = uf_find(b);
        if (a != b) uf[b] = a;
    };
    for (int m = 0; m < nm; ++m) {
        if (!pure[m]) continue;
        size_t mb = dem.v_ptr[m], me = dem.v_ptr[m + 1];
        if (me - mb < 2) continue;
        int u0 = dem.v_checks[mb];
        for (size_t p = mb + 1; p < me; ++p) uf_union(u0, dem.v_checks[p]);
    }
    std::vector<uint8_t> root_rel(nd, 0);
    for (int m = 0; m < nm; ++m) {
        if (!pure[m] || dem.v_ptr[m] == dem.v_ptr[m + 1]) continue;
        if (has_obs_nz(m)) {
            root_rel[uf_find(dem.v_checks[dem.v_ptr[m]])] = 1;
        }
    }
    std::vector<uint8_t> in_rel(nd, 0);
    std::vector<int> orig_to_rel(nd, -1);
    rel_to_orig_det.clear();
    for (int d = 0; d < nd; ++d) {
        if (root_rel[uf_find(d)]) {
            in_rel[d] = 1;
            orig_to_rel[d] = static_cast<int>(rel_to_orig_det.size());
            rel_to_orig_det.push_back(d);
        }
    }
    const int rel_nd = static_cast<int>(rel_to_orig_det.size());
    if (rel_nd == 0 || rel_nd == nd) {
        rel_to_orig_det.clear();
        return false;
    }

    // Exact safety check: zero mechanisms may lose observable support completely
    for (int m = 0; m < nm; ++m) {
        if (!has_obs_nz(m)) continue;
        bool hits_rel = false;
        for (size_t p = dem.v_ptr[m]; p < dem.v_ptr[m + 1]; ++p) {
            if (in_rel[dem.v_checks[p]]) { hits_rel = true; break; }
        }
        if (!hits_rel) {
            rel_to_orig_det.clear();
            return false;
        }
    }

    // Merge projected mechanisms by (proj_dets, obs) using independent XOR probability combine
    std::vector<size_t> g_ptr;
    g_ptr.reserve(nm / 2 + 16);
    g_ptr.push_back(0);
    std::vector<int> g_dets;
    g_dets.reserve(dem.v_checks.size() / 2 + 16);
    std::vector<uint64_t> g_obs;
    g_obs.reserve(static_cast<size_t>(nm / 2 + 16) * now);
    std::vector<double> g_prob;
    g_prob.reserve(nm / 2 + 16);

    size_t gcap = 1024;
    while (gcap * 6 < static_cast<size_t>(nm) * 5) gcap <<= 1;
    std::vector<SigSlot> gtab(gcap);
    size_t gn = 0;
    auto g_rehash = [&](size_t nc) {
        std::vector<SigSlot> nt(nc);
        size_t msk = nc - 1;
        for (const auto &s : gtab) {
            if (!s.idx_plus1) continue;
            size_t pos = static_cast<size_t>(s.hash32) & msk;
            while (nt[pos].idx_plus1) pos = (pos + 1) & msk;
            nt[pos] = s;
        }
        gtab.swap(nt);
    };

    std::vector<int> proj_d;
    proj_d.reserve(32);
    for (int m = 0; m < nm; ++m) {
        proj_d.clear();
        for (size_t p = dem.v_ptr[m]; p < dem.v_ptr[m + 1]; ++p) {
            int rd = orig_to_rel[dem.v_checks[p]];
            if (rd >= 0) proj_d.push_back(rd);
        }
        const uint64_t *ow = &dem.obs_words[static_cast<size_t>(m) * now];
        bool obs_nz = false;
        for (int w = 0; w < now; ++w) if (ow[w]) { obs_nz = true; break; }
        if (proj_d.empty() && !obs_nz) continue;

        if ((gn + 1) * 10 >= gtab.size() * 6) g_rehash(gtab.size() << 1);
        uint64_t h64 = hash_slice_obs(proj_d.data(), proj_d.size(), ow, now);
        uint32_t h32 = static_cast<uint32_t>(h64 ^ (h64 >> 32));
        size_t msk = gtab.size() - 1;
        size_t pos = static_cast<size_t>(h32) & msk;
        double pm = dem.probs[m];
        while (true) {
            SigSlot &s = gtab[pos];
            if (!s.idx_plus1) {
                size_t idx = g_prob.size();
                g_dets.insert(g_dets.end(), proj_d.begin(), proj_d.end());
                g_ptr.push_back(g_dets.size());
                g_obs.insert(g_obs.end(), ow, ow + now);
                g_prob.push_back(pm);
                s = {static_cast<uint32_t>(idx + 1), h32};
                ++gn;
                break;
            }
            if (s.hash32 == h32) {
                size_t idx = static_cast<size_t>(s.idx_plus1 - 1);
                size_t ob = g_ptr[idx], oe = g_ptr[idx + 1];
                if (oe - ob == proj_d.size() &&
                    (proj_d.empty() || std::memcmp(&g_dets[ob], proj_d.data(), proj_d.size() * sizeof(int)) == 0) &&
                    std::memcmp(&g_obs[idx * now], ow, static_cast<size_t>(now) * sizeof(uint64_t)) == 0) {
                    double &acc = g_prob[idx];
                    acc = acc + pm - 2.0 * acc * pm;
                    break;
                }
            }
            pos = (pos + 1) & msk;
        }
    }

    const int rel_nm = static_cast<int>(g_prob.size());
    proj_out = SparseDem{};
    proj_out.n_dets = rel_nd;
    proj_out.n_obs = dem.n_obs;
    proj_out.n_obs_words = now;
    proj_out.n_mechs = rel_nm;
    proj_out.probs = std::move(g_prob);
    proj_out.obs_words = std::move(g_obs);
    proj_out.v_ptr = std::move(g_ptr);
    proj_out.v_checks = std::move(g_dets);
    proj_out.llrs.resize(rel_nm);
    std::vector<size_t> c_cnt(rel_nd, 0);
    for (int m = 0; m < rel_nm; ++m) {
        double pc = std::min(0.4999999, std::max(1e-15, proj_out.probs[m]));
        const double lval = std::log((1.0 - pc) / pc);
        proj_out.llrs[m] = static_cast<float>(lval);
        proj_out.w_int.push_back(std::max<int64_t>(1, std::llround(1000000.0 * lval)));
        int kd = static_cast<int>(proj_out.v_ptr[m + 1] - proj_out.v_ptr[m]);
        if (kd > proj_out.max_mech_deg) proj_out.max_mech_deg = kd;
        for (size_t p = proj_out.v_ptr[m]; p < proj_out.v_ptr[m + 1]; ++p) {
            c_cnt[proj_out.v_checks[p]]++;
        }
    }
    proj_out.checks_ptr.assign(rel_nd + 1, 0);
    for (int d = 0; d < rel_nd; ++d) proj_out.checks_ptr[d + 1] = proj_out.checks_ptr[d] + c_cnt[d];
    proj_out.checks_vars.resize(proj_out.checks_ptr[rel_nd]);
    std::vector<size_t> fill = proj_out.checks_ptr;
    for (int m = 0; m < rel_nm; ++m) {
        for (size_t p = proj_out.v_ptr[m]; p < proj_out.v_ptr[m + 1]; ++p) {
            proj_out.checks_vars[fill[proj_out.v_checks[p]]++] = m;
        }
    }
    return true;
}

// ---------- Connected-Component SubProblem (check-CSR c2v indexing) ----------
struct SubProblem {
    int n_c = 0;
    int n_v = 0;
    mutable int gf2_rank = -1;
    mutable bool rank_computed = false;
    int max_c_deg = 0;
    bool c_rows_unique = false;
    std::vector<int> global_dets;
    std::vector<int> global_mechs;
    std::vector<float> llrs;
    std::vector<int64_t> w_int;
    std::vector<double> exact_probs;
    std::vector<size_t> c_ptr;
    std::vector<int> c_vars;
    std::vector<size_t> v_ptr;
    std::vector<int> v_checks;

    int get_or_compute_rank(int limit) const {
        if (rank_computed) return gf2_rank;
        rank_computed = true;
        if (n_c > limit || n_c <= 0 || n_v <= 0) {
            gf2_rank = -1;
            return gf2_rank;
        }
        const int rw = std::max(1, (n_c + 63) >> 6);
        std::vector<int> piv_row(n_c, -1);
        std::vector<uint64_t> basis_mat(static_cast<size_t>(n_c) * rw, 0ULL);
        std::vector<uint64_t> col_buf(rw, 0ULL);
        int rk = 0;
        for (int v = 0; v < n_v && rk < n_c; ++v) {
            std::fill(col_buf.begin(), col_buf.end(), 0ULL);
            for (size_t cp = v_ptr[v]; cp < v_ptr[v + 1]; ++cp) {
                int r = v_checks[cp];
                col_buf[r >> 6] |= (1ULL << (r & 63));
            }
            int lsb = -1;
            for (int w = 0; w < rw; ++w) {
                while (col_buf[w]) {
                    int b = (w << 6) + __builtin_ctzll(col_buf[w]);
                    if (piv_row[b] >= 0) {
                        const uint64_t *brow = &basis_mat[static_cast<size_t>(b) * rw];
                        for (int ww = w; ww < rw; ++ww) col_buf[ww] ^= brow[ww];
                    } else {
                        lsb = b;
                        break;
                    }
                }
                if (lsb >= 0) break;
            }
            if (lsb >= 0) {
                piv_row[lsb] = rk++;
                uint64_t *dst = &basis_mat[static_cast<size_t>(lsb) * rw];
                for (int ww = 0; ww < rw; ++ww) dst[ww] = col_buf[ww];
            }
        }
        gf2_rank = rk;
        return gf2_rank;
    }
};

inline std::vector<SubProblem> build_connected_components(
    const SparseDem &dem
) {
    const int nd = dem.n_dets;
    const int nm = dem.n_mechs;
    std::vector<uint8_t> det_vis(nd, 0), mech_vis(nm, 0);
    std::vector<int> q_d, comp_d, comp_m;
    std::vector<int> gd2loc(nd, -1);
    std::vector<SubProblem> out;

    for (int sd = 0; sd < nd; ++sd) {
        if (det_vis[sd]) continue;
        if (dem.checks_ptr[sd] == dem.checks_ptr[sd + 1]) {
            det_vis[sd] = 1;
            continue;
        }
        q_d.clear();
        comp_d.clear();
        comp_m.clear();
        det_vis[sd] = 1;
        q_d.push_back(sd);
        for (size_t head = 0; head < q_d.size(); ++head) {
            int gd = q_d[head];
            comp_d.push_back(gd);
            for (size_t mp = dem.checks_ptr[gd]; mp < dem.checks_ptr[gd + 1]; ++mp) {
                int gm = dem.checks_vars[mp];
                if (mech_vis[gm]) continue;
                mech_vis[gm] = 1;
                comp_m.push_back(gm);
                for (size_t dp = dem.v_ptr[gm]; dp < dem.v_ptr[gm + 1]; ++dp) {
                    int ngd = dem.v_checks[dp];
                    if (!det_vis[ngd]) {
                        det_vis[ngd] = 1;
                        q_d.push_back(ngd);
                    }
                }
            }
        }
        if (comp_m.empty()) continue;
        std::sort(comp_d.begin(), comp_d.end());
        std::sort(comp_m.begin(), comp_m.end());

        SubProblem sp;
        sp.n_c = static_cast<int>(comp_d.size());
        sp.n_v = static_cast<int>(comp_m.size());
        sp.global_dets = comp_d;
        sp.global_mechs = comp_m;
        sp.llrs.reserve(sp.n_v);
        sp.exact_probs.reserve(sp.n_v);
        for (int i = 0; i < sp.n_c; ++i) gd2loc[comp_d[i]] = i;

        std::vector<size_t> c_cnt(sp.n_c, 0);
        sp.v_ptr.assign(sp.n_v + 1, 0);
        size_t total_nnz = 0;
        for (int v = 0; v < sp.n_v; ++v) {
            int gm = comp_m[v];
            sp.llrs.push_back(dem.llrs[gm]);
            sp.w_int.push_back(dem.w_int[gm]);
            sp.exact_probs.push_back(dem.probs[gm]);
            sp.v_ptr[v] = total_nnz;
            total_nnz += (dem.v_ptr[gm + 1] - dem.v_ptr[gm]);
        }
        sp.v_ptr[sp.n_v] = total_nnz;
        sp.v_checks.resize(total_nnz);
        size_t vp = 0;
        for (int v = 0; v < sp.n_v; ++v) {
            int gm = comp_m[v];
            for (size_t dp = dem.v_ptr[gm]; dp < dem.v_ptr[gm + 1]; ++dp) {
                int lc = gd2loc[dem.v_checks[dp]];
                sp.v_checks[vp++] = lc;
                c_cnt[lc]++;
            }
        }
        sp.c_ptr.assign(sp.n_c + 1, 0);
        for (int c = 0; c < sp.n_c; ++c) {
            sp.c_ptr[c + 1] = sp.c_ptr[c] + c_cnt[c];
            if (static_cast<int>(c_cnt[c]) > sp.max_c_deg) sp.max_c_deg = static_cast<int>(c_cnt[c]);
        }
        sp.c_vars.resize(total_nnz);
        std::vector<size_t> c_fill = sp.c_ptr;
        for (int v = 0; v < sp.n_v; ++v) {
            for (size_t e = sp.v_ptr[v]; e < sp.v_ptr[v + 1]; ++e) {
                sp.c_vars[c_fill[sp.v_checks[e]]++] = v;
            }
        }
        {
            bool uniq = true;
            std::vector<int> seen(static_cast<size_t>(sp.n_v), -1);
            for (int c = 0; c < sp.n_c && uniq; ++c) {
                for (size_t p = sp.c_ptr[c]; p < sp.c_ptr[c + 1]; ++p) {
                    const int v = sp.c_vars[p];
                    if (v < 0 || v >= sp.n_v || seen[v] == c) { uniq = false; break; }
                    seen[v] = c;
                }
            }
            sp.c_rows_unique = uniq;
        }
        for (int gd : comp_d) gd2loc[gd] = -1;
        out.push_back(std::move(sp));
    }
    return out;
}

// ---------- Exact Integer Edmonds' Blossom MWPM (O(V^3) sparse) ----------
struct SparseCostEdge {
    int u = 0;
    int v = 0;
    int64_t cost = 0;
};

inline std::vector<int> edmonds_blossom_mwpm_sparse(
    int n_v,
    const std::vector<SparseCostEdge> &edges
) {
    if (n_v == 0) return {};
    if (n_v % 2 != 0) throw std::runtime_error("edmonds_blossom_mwpm requires even vertex count");
    const int N = n_v;
    const int64_t INF_EDGE = (1LL << 45);
    const int64_t INF_DUAL = (1LL << 60);

    int64_t max_c = 0;
    for (const auto &ce : edges) {
        if (ce.u < 0 || ce.u >= N || ce.v < 0 || ce.v >= N || ce.u == ce.v) continue;
        if (ce.cost < INF_EDGE) {
            if (ce.cost < 0) throw std::runtime_error("edmonds_blossom_mwpm negative cost");
            max_c = std::max(max_c, ce.cost);
        }
    }
    const int64_t W_TOP = (static_cast<int64_t>(N) + 2LL) * (max_c + 1LL);

    struct Edge { int u = 0, v = 0; int64_t w = 0; };
    auto flip_edge = [](const Edge &e) -> Edge { return {e.v, e.u, e.w}; };

    std::vector<std::vector<Edge>> adj(N + 1);
    int64_t max_w = 0;
    for (const auto &ce : edges) {
        if (ce.u < 0 || ce.u >= N || ce.v < 0 || ce.v >= N || ce.u == ce.v) continue;
        if (ce.cost >= INF_EDGE) continue;
        int i = ce.u + 1;
        int j = ce.v + 1;
        int64_t w = 2LL * (W_TOP - ce.cost);
        adj[i].push_back({i, j, w});
        adj[j].push_back({j, i, w});
        max_w = std::max(max_w, w);
    }

    const int MAXN = 2 * N + 2;
    int n_x = N;
    std::vector<int64_t> lab(MAXN, 0);
    std::vector<int> st(MAXN, 0), blos_parent(MAXN, 0), S(MAXN, 0), vis(MAXN, 0);
    std::vector<Edge> match_edge(MAXN), pa_edge(MAXN), slack_edge(MAXN);
    std::vector<std::vector<int>> flower(MAXN);
    std::vector<std::vector<Edge>> flower_edge(MAXN);
    std::queue<int> q;

    for (int u = 1; u <= N; ++u) {
        lab[u] = max_w;
        st[u] = u;
    }

    auto e_delta = [&](const Edge &e) -> int64_t {
        return lab[e.u] + lab[e.v] - e.w;
    };
    auto update_slack = [&](const Edge &e, int x) {
        if (e.w > 0 && (slack_edge[x].w == 0 || e_delta(e) < e_delta(slack_edge[x]))) {
            slack_edge[x] = e;
        }
    };
    auto set_slack_leaves = [&](auto &self, int cur, int x) -> void {
        if (cur <= N) {
            for (const Edge &e : adj[cur]) {
                if (st[e.v] != x && S[st[e.v]] == 0) {
                    update_slack(flip_edge(e), x);
                }
            }
        } else {
            for (int ch : flower[cur]) self(self, ch, x);
        }
    };
    auto set_slack = [&](int x) {
        slack_edge[x] = {0, 0, 0};
        set_slack_leaves(set_slack_leaves, x, x);
    };
    auto find_child = [&](int b, int leaf_v) -> int {
        int cur = leaf_v;
        while (cur > 0 && blos_parent[cur] != b) cur = blos_parent[cur];
        return cur;
    };
    auto q_push = [&](auto &self, int x) -> void {
        if (x <= N) q.push(x);
        else for (int ch : flower[x]) self(self, ch);
    };
    auto set_st = [&](auto &self, int x, int b) -> void {
        st[x] = b;
        if (x > N) for (int ch : flower[x]) self(self, ch, b);
    };
    auto get_pr = [&](int b, int xr) -> int {
        int pr = static_cast<int>(std::find(flower[b].begin(), flower[b].end(), xr) - flower[b].begin());
        if (pr % 2 == 1) {
            std::reverse(flower[b].begin() + 1, flower[b].end());
            std::reverse(flower_edge[b].begin(), flower_edge[b].end());
            for (Edge &e : flower_edge[b]) e = flip_edge(e);
            return static_cast<int>(flower[b].size()) - pr;
        }
        return pr;
    };
    auto set_match = [&](auto &self, int u, const Edge &e) -> void {
        match_edge[u] = e;
        if (u <= N) return;
        int xr = find_child(u, e.u);
        int pr = get_pr(u, xr);
        for (int i = 0; i < pr; i += 2) {
            const Edge fe = flower_edge[u][i];
            self(self, flower[u][i], fe);
            self(self, flower[u][i + 1], flip_edge(fe));
        }
        self(self, xr, e);
        std::rotate(flower[u].begin(), flower[u].begin() + pr, flower[u].end());
        std::rotate(flower_edge[u].begin(), flower_edge[u].begin() + pr, flower_edge[u].end());
    };
    auto augment = [&](auto &self, int u, const Edge &e) -> void {
        const Edge old_m = match_edge[u];
        int xnv = (old_m.w > 0) ? st[old_m.v] : 0;
        set_match(set_match, u, e);
        if (!xnv) return;
        const Edge pe = pa_edge[xnv];
        set_match(set_match, xnv, flip_edge(pe));
        self(self, st[pe.u], pe);
    };
    int vis_t = 0;
    auto get_lca = [&](int u, int v) -> int {
        for (++vis_t; u || v; std::swap(u, v)) {
            if (!u) continue;
            if (vis[u] == vis_t) return u;
            vis[u] = vis_t;
            u = (match_edge[u].w > 0) ? st[match_edge[u].v] : 0;
            if (u) u = st[pa_edge[u].u];
        }
        return 0;
    };
    auto add_blossom = [&](int u, int lca_b, int v, const Edge &closing_e) {
        int b = N + 1;
        while (b <= n_x && st[b]) ++b;
        if (b > n_x) ++n_x;
        lab[b] = 0;
        S[b] = 0;
        blos_parent[b] = 0;
        match_edge[b] = match_edge[lca_b];
        flower[b].clear();
        flower_edge[b].clear();

        std::vector<int> nodes_u;
        std::vector<Edge> edges_u;
        int x = u;
        while (x != lca_b) {
            const Edge me = match_edge[x];
            int y = st[me.v];
            const Edge pe = pa_edge[y];
            nodes_u.push_back(x);
            nodes_u.push_back(y);
            edges_u.push_back(me);
            edges_u.push_back(flip_edge(pe));
            q_push(q_push, y);
            x = st[pe.u];
        }
        std::reverse(nodes_u.begin(), nodes_u.end());
        std::reverse(edges_u.begin(), edges_u.end());
        for (Edge &e : edges_u) e = flip_edge(e);

        flower[b].push_back(lca_b);
        flower[b].insert(flower[b].end(), nodes_u.begin(), nodes_u.end());
        flower_edge[b].insert(flower_edge[b].end(), edges_u.begin(), edges_u.end());
        flower_edge[b].push_back(closing_e);

        x = v;
        while (x != lca_b) {
            const Edge me = match_edge[x];
            int y = st[me.v];
            const Edge pe = pa_edge[y];
            flower[b].push_back(x);
            flower[b].push_back(y);
            flower_edge[b].push_back(me);
            flower_edge[b].push_back(flip_edge(pe));
            q_push(q_push, y);
            x = st[pe.u];
        }
        for (int ch : flower[b]) blos_parent[ch] = b;
        set_st(set_st, b, b);
        set_slack(b);
    };
    auto expand_blossom = [&](int b) {
        const Edge p_in = pa_edge[b];
        int xr = find_child(b, p_in.v);
        int pr = get_pr(b, xr);
        for (int ch : flower[b]) {
            blos_parent[ch] = 0;
            set_st(set_st, ch, ch);
        }
        for (int i = 0; i < pr; i += 2) {
            int xs = flower[b][i];
            int xns = flower[b][i + 1];
            pa_edge[xs] = flip_edge(flower_edge[b][i]);
            S[xs] = 1;
            S[xns] = 0;
            slack_edge[xs] = {0, 0, 0};
        }
        S[xr] = 1;
        pa_edge[xr] = p_in;
        slack_edge[xr] = {0, 0, 0};
        for (size_t i = pr + 1; i < flower[b].size(); ++i) {
            S[flower[b][i]] = -1;
        }
        st[b] = 0;
        for (int i = 0; i < pr; i += 2) {
            int xns = flower[b][i + 1];
            set_slack(xns);
            q_push(q_push, xns);
        }
        for (size_t i = pr + 1; i < flower[b].size(); ++i) {
            set_slack(flower[b][i]);
        }
    };
    auto on_found_edge = [&](const Edge &ed) -> bool {
        int u = st[ed.u], v = st[ed.v];
        if (S[v] == -1) {
            pa_edge[v] = ed;
            S[v] = 1;
            int nu = st[match_edge[v].v];
            slack_edge[v] = {0, 0, 0};
            slack_edge[nu] = {0, 0, 0};
            S[nu] = 0;
            q_push(q_push, nu);
        } else if (S[v] == 0) {
            int b = get_lca(u, v);
            if (b) {
                add_blossom(u, b, v, ed);
            } else {
                augment(augment, u, ed);
                augment(augment, v, flip_edge(ed));
                return true;
            }
        }
        return false;
    };
    auto matching = [&]() -> bool {
        std::fill(S.begin(), S.begin() + n_x + 1, -1);
        std::fill(slack_edge.begin(), slack_edge.begin() + n_x + 1, Edge{0, 0, 0});
        while (!q.empty()) q.pop();
        for (int x = 1; x <= n_x; ++x) {
            if (st[x] == x && match_edge[x].w == 0) {
                pa_edge[x] = {0, 0, 0};
                S[x] = 0;
                q_push(q_push, x);
            }
        }
        if (q.empty()) return false;
        while (true) {
            while (!q.empty()) {
                int u = q.front(); q.pop();
                if (S[st[u]] == 1) continue;
                for (const Edge &e : adj[u]) {
                    int su = st[e.u];
                    int sv = st[e.v];
                    if (su != sv) {
                        if (e_delta(e) == 0) {
                            if (on_found_edge(e)) return true;
                        } else if (S[sv] != 1) {
                            update_slack(e, sv);
                        }
                    }
                }
            }
            int64_t d = INF_DUAL;
            for (int b = N + 1; b <= n_x; ++b) {
                if (st[b] == b && S[b] == 1) d = std::min(d, lab[b] >> 1);
            }
            for (int x = 1; x <= n_x; ++x) {
                if (st[x] == x && slack_edge[x].w > 0) {
                    if (S[x] == -1) d = std::min(d, e_delta(slack_edge[x]));
                    else if (S[x] == 0) d = std::min(d, e_delta(slack_edge[x]) >> 1);
                }
            }
            for (int u = 1; u <= N; ++u) {
                if (S[st[u]] == 0) {
                    if (lab[u] <= 0) return false;
                    d = std::min(d, lab[u]);
                }
            }
            if (d == INF_DUAL) return false;
            for (int u = 1; u <= N; ++u) {
                if (S[st[u]] == 0) lab[u] -= d;
                else if (S[st[u]] == 1) lab[u] += d;
            }
            for (int b = N + 1; b <= n_x; ++b) {
                if (st[b] == b) {
                    if (S[b] == 0) lab[b] += 2 * d;
                    else if (S[b] == 1) lab[b] -= 2 * d;
                }
            }
            q = std::queue<int>();
            for (int x = 1; x <= n_x; ++x) {
                if (st[x] == x && slack_edge[x].w > 0 && st[slack_edge[x].u] != x && e_delta(slack_edge[x]) == 0) {
                    if (on_found_edge(slack_edge[x])) return true;
                }
            }
            for (int b = N + 1; b <= n_x; ++b) {
                if (st[b] == b && S[b] == 1 && lab[b] == 0) expand_blossom(b);
            }
        }
    };
    while (matching()) {}
    std::vector<int> res(N, -1);
    for (int i = 1; i <= N; ++i) {
        if (match_edge[i].w > 0) res[i - 1] = match_edge[i].v - 1;
    }
    return res;
}

// ---------- Graphlike Exact Sparse MWPM ----------
struct MwpmGraph {
    struct AdjEdge {
        int to = 0;
        int64_t weight = 0;
        std::vector<uint64_t> obs_words;
        int mech = -1;
    };
    int n_dets = 0;
    int n_obs_words = 1;
    std::vector<std::vector<AdjEdge>> adj;
    std::vector<int64_t> bnd_w;
    std::vector<int> bnd_parent, bnd_mech;
    std::vector<std::vector<uint64_t>> bnd_obs;
};

inline MwpmGraph build_pure_mwpm_graph(const SparseDem &dem, bool witness = false) {
    constexpr int64_t INF_EDGE = (1LL << 45);
    constexpr double SCALE = 10000.0;
    MwpmGraph g;
    g.n_dets = dem.n_dets;
    g.n_obs_words = dem.n_obs_words;
    const int nd = dem.n_dets;
    const int now = dem.n_obs_words;
    const int BND = nd;

    struct EdgeAgg {
        double p = 0.0;
        double best_single_p = -1.0;
        int mech = -1;
        std::vector<uint64_t> obs;
    };
    auto make_key = [](int a, int b) -> uint64_t {
        if (a > b) std::swap(a, b);
        return (static_cast<uint64_t>(static_cast<uint32_t>(a)) << 32) | static_cast<uint32_t>(b);
    };
    std::unordered_map<uint64_t, EdgeAgg> edge_map;
    edge_map.reserve(static_cast<size_t>(dem.n_mechs) * 2 + 16);

    for (int m = 0; m < dem.n_mechs; ++m) {
        size_t beg = dem.v_ptr[m], end = dem.v_ptr[m + 1];
        size_t kd = end - beg;
        if (kd == 0 || kd > 2) continue;
        int a = dem.v_checks[beg];
        int b = (kd == 2) ? dem.v_checks[beg + 1] : BND;
        double p = dem.probs[m];
        const uint64_t *ow = &dem.obs_words[static_cast<size_t>(m) * now];
        auto &ea = edge_map[make_key(a, b)];
        if (ea.obs.empty()) {
            ea.p = p;
            ea.best_single_p = p;
            ea.mech = m;
            ea.obs.assign(ow, ow + now);
        } else {
            ea.p = ea.p + p - 2.0 * ea.p * p;
            if (p > ea.best_single_p || (p == ea.best_single_p && obs_less(ow, ea.obs.data(), now))) {
                ea.best_single_p = p;
                ea.mech = m;
                ea.obs.assign(ow, ow + now);
            }
        }
    }

    g.adj.resize(nd);
    g.bnd_w.assign(nd, INF_EDGE);
    g.bnd_obs.assign(nd, std::vector<uint64_t>(now, 0ULL));

    if (witness) { g.bnd_parent.assign(nd,-1); g.bnd_mech.assign(nd,-1); }
    for (const auto &kv : edge_map) {
        int u = static_cast<int>(kv.first >> 32);
        int v = static_cast<int>(kv.first & 0xFFFFFFFFULL);
        double pc = std::min(0.4999999, std::max(1e-15, kv.second.p));
        int64_t w = std::max<int64_t>(1, llround(std::log((1.0 - pc) / pc) * SCALE));
        if (v == BND) {
            if (w < g.bnd_w[u]) {
                g.bnd_w[u] = w;
                g.bnd_obs[u] = kv.second.obs;
                if (witness) g.bnd_mech[u] = kv.second.mech;
            }
        } else {
            g.adj[u].push_back({v, w, kv.second.obs, kv.second.mech});
            g.adj[v].push_back({u, w, kv.second.obs, kv.second.mech});
        }
    }

    // Multi-source Dijkstra from virtual boundary
    using PNode = std::pair<int64_t, int>;
    std::priority_queue<PNode, std::vector<PNode>, std::greater<PNode>> pq;
    for (int d = 0; d < nd; ++d) {
        if (g.bnd_w[d] < INF_EDGE) pq.push({g.bnd_w[d], d});
    }
    while (!pq.empty()) {
        auto [dist, u] = pq.top();
        pq.pop();
        if (dist != g.bnd_w[u]) continue;
        for (const auto &ed : g.adj[u]) {
            int64_t ndist = dist + ed.weight;
            if (ndist < g.bnd_w[ed.to]) {
                g.bnd_w[ed.to] = ndist;
                if (witness) { g.bnd_parent[ed.to] = u; g.bnd_mech[ed.to] = ed.mech; }
                for (int w = 0; w < now; ++w) g.bnd_obs[ed.to][w] = g.bnd_obs[u][w] ^ ed.obs_words[w];
                pq.push({ndist, ed.to});
            }
        }
    }
    return g;
}

// ---------- Workspace ----------
struct SolverWorkspace {
    std::vector<float> c2v, post, prev_post, best_post, eff_llr, sum_post, mean_post, row_v2c, row_in;
    std::vector<uint8_t> best_e, trial_syn, local_syn, proj_syn, syn_mask;
    std::vector<int> active_vars, perm;

    // OSD-CS bitset scratch
    std::vector<int> piv_row_of_bit, piv_orig_col, free_orig_cols;
    std::vector<uint64_t> basis_cols, basis_deps, free_deps, cur_col, cur_dep, rhs_vec, x_piv_dep;

    // UF-LSD scratch
    std::vector<int> uf_parent, uf_roots, uf_col, uf_tmp, uf_int_vars;
    std::vector<uint8_t> uf_cl_active, uf_cl_has_def, uf_in_cl, uf_seen_v, uf_comp_syn, uf_e_comp;
    std::vector<std::vector<int>> uf_cl_checks, uf_cl_rem_syn, uf_piv_row;

    // MWPM scratch
    std::vector<int64_t> dist_arr;
    std::vector<int> parent_det, parent_edge_idx, touched, det_to_def;

    // Stats
    uint64_t stat_shots = 0, stat_empty = 0, stat_w1_hits = 0;
    uint64_t stat_s0_hits = 0, stat_s1_hits = 0, stat_s2_hits = 0, stat_s3_improved = 0;
    uint64_t stat_s2a_ok = 0, stat_s2a_fast_exit = 0, stat_s2b_calls = 0, stat_s2c_calls = 0;
    uint64_t stat_mwpm_calls = 0, stat_unsolved = 0;
    int stat_max_cl = 0;
    double stat_t_bp = 0.0, stat_t_s2a = 0.0, stat_t_hard = 0.0;

    // Hybrid 3-stage cascade + Windowed Tesseract telemetry
    bool last_bp_conv = false;
    bool last_s2_used = false;
    bool last_s2c_fired = false;
    bool last_b_trig = false;
    int last_legs_used = 0;
    int last_max_cl = 0;
    std::vector<int> last_unsat_checks;
    int last_max_cl0 = 0;
    int64_t last_stage_id = 0;
    bool track_features = false;
    bool ranger_trace = false;
    const uint64_t *rg_obs = nullptr;
    const uint64_t *pbp3_obs = nullptr;
    int pbp3_obs_words = 0, pbp3_min_unsat = 0;
    std::set<std::vector<uint64_t>> pbp3_classes;
    bool is_s0_leg = false;
    bool feat_s0_valid = false;
    bool feat_s1_conv = false;
    bool feat_s3_improved = false;
    int feat_n_valid_legs = 0;
    int feat_n_legs_run = 0;
    int feat_max_cl0 = 0;
    int feat_min_unsat = 0;
    int64_t feat_stage_id = 8;
    std::vector<int64_t> feat_leg_costs;
    std::vector<int> feat_leg_votes;
    bool has_iter0_wt = false;
    int64_t iter0_wt = 0;
    std::vector<float> post_iter0;
    std::vector<int> flip_counts;
    std::vector<uint8_t> prev_hard_e;
    uint64_t stat_hy_unproj = 0;
    uint64_t stat_hy_disagree = 0;
    uint64_t stat_hy_ts = 0;
    uint64_t stat_hy_win = 0;
    uint64_t stat_hy_ts_p2 = 0;
    uint64_t stat_hy_win_p2 = 0;
    uint64_t stat_hy_pruned = 0;
    uint64_t stat_hy_rej = 0;
    uint64_t stat_hy_oom = 0;
    uint64_t stat_hy_w_calls = 0;
    uint64_t stat_hy_w_imp = 0;
    uint64_t stat_hy_w_rej = 0;
    uint64_t stat_hy_w_pruned = 0;
    double stat_t_unproj = 0.0;
    double stat_t_hybrid = 0.0;
    double stat_t_hy_win = 0.0;
};

inline void decode_shot_mwpm(
    const MwpmGraph &g,
    const std::vector<int> &defects,
    SolverWorkspace &wb,
    std::vector<uint64_t> &obs_out,
    std::vector<int> *witness = nullptr
) {
    const int now = g.n_obs_words;
    obs_out.assign(now, 0ULL);
    const int c = static_cast<int>(defects.size());
    auto boundary_path = [&](int d) {
        if (!witness) return;
        while (d >= 0 && g.bnd_mech[d] >= 0) {
            witness->push_back(g.bnd_mech[d]);
            d = g.bnd_parent[d];
        }
    };
    if (c == 0) return;
    constexpr int64_t INF_EDGE = (1LL << 45);
    if (c == 1) {
        int d = defects[0];
        if (g.bnd_w[d] < INF_EDGE) {
            boundary_path(d);
            for (int w = 0; w < now; ++w) obs_out[w] ^= g.bnd_obs[d][w];
        }
        return;
    }

    if (static_cast<int>(wb.dist_arr.size()) < g.n_dets) {
        wb.dist_arr.assign(g.n_dets, INF_EDGE);
        wb.parent_det.assign(g.n_dets, -1);
        wb.parent_edge_idx.assign(g.n_dets, -1);
        wb.det_to_def.assign(g.n_dets, -1);
    }
    for (int i = 0; i < c; ++i) wb.det_to_def[defects[i]] = i;

    int64_t max_active_bnd = 0;
    for (int d : defects) {
        if (g.bnd_w[d] >= INF_EDGE) { max_active_bnd = INF_EDGE; break; }
        max_active_bnd = std::max(max_active_bnd, g.bnd_w[d]);
    }

    struct PairEdge {
        int i = 0, j = 0;
        int64_t w = 0;
        std::vector<uint64_t> obs;
        std::vector<int> path;
    };
    std::vector<PairEdge> pair_edges;
    std::vector<std::vector<int>> def_adj(c);
    using PNode = std::pair<int64_t, int>;
    std::priority_queue<PNode, std::vector<PNode>, std::greater<PNode>> pq;

    for (int i = 0; i < c; ++i) {
        int src = defects[i];
        int64_t cut = (g.bnd_w[src] >= INF_EDGE || max_active_bnd >= INF_EDGE)
                          ? (INF_EDGE - 1)
                          : (g.bnd_w[src] + max_active_bnd);
        wb.touched.clear();
        while (!pq.empty()) pq.pop();
        wb.dist_arr[src] = 0;
        wb.parent_det[src] = -1;
        wb.parent_edge_idx[src] = -1;
        wb.touched.push_back(src);
        pq.push({0, src});

        while (!pq.empty()) {
            auto [d, u] = pq.top();
            pq.pop();
            if (d != wb.dist_arr[u]) continue;
            if (d >= cut) break;
            int j = wb.det_to_def[u];
            if (j > i) {
                int64_t bsum = (g.bnd_w[src] >= INF_EDGE || g.bnd_w[u] >= INF_EDGE)
                                   ? INF_EDGE
                                   : (g.bnd_w[src] + g.bnd_w[u]);
                if (d < bsum) {
                    std::vector<uint64_t> pobs(now, 0ULL);
                    int cur = u;
                    std::vector<int> path;
                    while (wb.parent_det[cur] >= 0) {
                        int p = wb.parent_det[cur];
                        int ei = wb.parent_edge_idx[cur];
                        const auto &ew = g.adj[p][ei].obs_words;
                        if (witness) path.push_back(g.adj[p][ei].mech);
                        for (int w = 0; w < now; ++w) pobs[w] ^= ew[w];
                        cur = p;
                    }
                    int eid = static_cast<int>(pair_edges.size());
                    pair_edges.push_back({i, j, d, std::move(pobs), std::move(path)});
                    def_adj[i].push_back(eid);
                    def_adj[j].push_back(eid);
                }
            }
            const int deg = static_cast<int>(g.adj[u].size());
            for (int ei = 0; ei < deg; ++ei) {
                const auto &ed = g.adj[u][ei];
                int64_t nd = d + ed.weight;
                if (nd >= cut) continue;
                if (nd < wb.dist_arr[ed.to]) {
                    if (wb.dist_arr[ed.to] >= INF_EDGE) wb.touched.push_back(ed.to);
                    wb.dist_arr[ed.to] = nd;
                    wb.parent_det[ed.to] = u;
                    wb.parent_edge_idx[ed.to] = ei;
                    pq.push({nd, ed.to});
                }
            }
        }
        for (int td : wb.touched) {
            wb.dist_arr[td] = INF_EDGE;
            wb.parent_det[td] = -1;
            wb.parent_edge_idx[td] = -1;
        }
    }
    for (int d : defects) wb.det_to_def[d] = -1;

    std::vector<uint8_t> cl_vis(c, 0);
    std::vector<int> cl_nodes, q_cl, g2l(c, -1);
    for (int i = 0; i < c; ++i) {
        if (cl_vis[i]) continue;
        cl_nodes.clear();
        q_cl.clear();
        cl_vis[i] = 1;
        q_cl.push_back(i);
        for (size_t h = 0; h < q_cl.size(); ++h) {
            int u = q_cl[h];
            cl_nodes.push_back(u);
            for (int eid : def_adj[u]) {
                int v = (pair_edges[eid].i == u) ? pair_edges[eid].j : pair_edges[eid].i;
                if (!cl_vis[v]) { cl_vis[v] = 1; q_cl.push_back(v); }
            }
        }
        const int s = static_cast<int>(cl_nodes.size());
        if (s == 1) {
            int d_idx = defects[cl_nodes[0]];
            if (g.bnd_w[d_idx] < INF_EDGE) {
                boundary_path(d_idx);
                for (int w = 0; w < now; ++w) obs_out[w] ^= g.bnd_obs[d_idx][w];
            }
            continue;
        }
        if (s == 2) {
            int u = cl_nodes[0], v = cl_nodes[1];
            for (int eid : def_adj[u]) {
                const auto &pe = pair_edges[eid];
                if ((pe.i == u && pe.j == v) || (pe.i == v && pe.j == u)) {
                    if (witness) witness->insert(witness->end(), pe.path.begin(), pe.path.end());
                    for (int w = 0; w < now; ++w) obs_out[w] ^= pe.obs[w];
                    break;
                }
            }
            continue;
        }
        for (int a = 0; a < s; ++a) g2l[cl_nodes[a]] = a;
        std::vector<SparseCostEdge> edges;
        edges.reserve(static_cast<size_t>(s) * 8 + 16);
        std::vector<std::unordered_map<int, const PairEdge *>> best_ptr(s);
        for (int a = 0; a < s; ++a) {
            int u = cl_nodes[a];
            for (int eid : def_adj[u]) {
                const auto &pe = pair_edges[eid];
                int v = (pe.i == u) ? pe.j : pe.i;
                int b = g2l[v];
                if (b > a) {
                    auto it = best_ptr[a].find(b);
                    if (it == best_ptr[a].end() || pe.w < it->second->w) {
                        best_ptr[a][b] = &pe;
                    }
                }
            }
            int d_idx = defects[u];
            if (g.bnd_w[d_idx] < INF_EDGE) edges.push_back({a, s + a, g.bnd_w[d_idx]});
            for (int b = a + 1; b < s; ++b) edges.push_back({s + a, s + b, 0});
        }
        for (int a = 0; a < s; ++a) {
            for (const auto &kv : best_ptr[a]) {
                edges.push_back({a, kv.first, kv.second->w});
            }
        }
        std::vector<int> m = edmonds_blossom_mwpm_sparse(2 * s, edges);
        for (int a = 0; a < s; ++a) {
            int ma = m[a];
            if (ma >= s || ma < 0) {
                int d_idx = defects[cl_nodes[a]];
                if (g.bnd_w[d_idx] < INF_EDGE) {
                    boundary_path(d_idx);
                    for (int w = 0; w < now; ++w) obs_out[w] ^= g.bnd_obs[d_idx][w];
                }
            } else if (ma > a) {
                auto it = best_ptr[a].find(ma);
                if (it != best_ptr[a].end()) {
                    if (witness) witness->insert(witness->end(), it->second->path.begin(), it->second->path.end());
                    for (int w = 0; w < now; ++w) obs_out[w] ^= it->second->obs[w];
                }
            }
        }
        for (int a = 0; a < s; ++a) g2l[cl_nodes[a]] = -1;
    }
}

// ---------- Bitset Incremental OSD-CS ----------
inline bool run_packed_osd_cs(
    const SubProblem &sp,
    const std::vector<int> &sub_checks_list,
    const std::vector<int> &sub_vars_order,
    const std::vector<uint8_t> &target_sub,
    int osd_cs_cand,
    int target_rank,
    std::vector<uint8_t> &out_x,
    double &out_cost,
    SolverWorkspace &wb
) {
    const int nc_sub = static_cast<int>(sub_checks_list.size());
    const int nv_sub = static_cast<int>(sub_vars_order.size());
    if (nc_sub == 0 || nv_sub == 0) {
        out_x.assign(sp.n_v, 0);
        out_cost = 0.0;
        return std::all_of(target_sub.begin(), target_sub.end(), [](uint8_t b) { return b == 0; });
    }

    const int rw = std::max(1, (nc_sub + 63) >> 6);
    const int cap_cand = std::max(0, osd_cs_cand);
    const bool full_component = (nc_sub == sp.n_c && target_rank >= 0);
    std::vector<int> gc2r;
    if (!full_component) {
        gc2r.assign(sp.n_c, -1);
        for (int r = 0; r < nc_sub; ++r) gc2r[sub_checks_list[r]] = r;
    }

    wb.piv_row_of_bit.assign(nc_sub, -1);
    wb.piv_orig_col.clear();
    wb.piv_orig_col.reserve(nc_sub);
    wb.free_orig_cols.clear();
    wb.free_orig_cols.reserve(cap_cand);

    wb.basis_cols.assign(static_cast<size_t>(nc_sub) * rw, 0ULL);
    wb.basis_deps.assign(static_cast<size_t>(nc_sub) * rw, 0ULL);
    wb.free_deps.assign(static_cast<size_t>(cap_cand) * rw, 0ULL);
    wb.cur_col.resize(rw);
    wb.cur_dep.resize(rw);
    auto release_large_basis = [&]() {
        if (nc_sub > 8192) {
            std::vector<uint64_t>().swap(wb.basis_cols);
            std::vector<uint64_t>().swap(wb.basis_deps);
        }
    };

    int rank = 0;
    for (int c = 0; c < nv_sub; ++c) {
        if (target_rank >= 0 && rank >= target_rank && static_cast<int>(wb.free_orig_cols.size()) >= cap_cand) {
            break;
        }
        std::fill(wb.cur_col.begin(), wb.cur_col.end(), 0ULL);
        std::fill(wb.cur_dep.begin(), wb.cur_dep.end(), 0ULL);
        const int v = sub_vars_order[c];
        for (size_t cp = sp.v_ptr[v]; cp < sp.v_ptr[v + 1]; ++cp) {
            int r = full_component ? sp.v_checks[cp] : gc2r[sp.v_checks[cp]];
            if (r >= 0) wb.cur_col[r >> 6] |= (1ULL << (r & 63));
        }
        int lsb = -1;
        for (int w = 0; w < rw; ++w) {
            while (wb.cur_col[w]) {
                int b = (w << 6) + __builtin_ctzll(wb.cur_col[w]);
                if (wb.piv_row_of_bit[b] >= 0) {
                    const uint64_t *bcol = &wb.basis_cols[static_cast<size_t>(b) * rw];
                    const uint64_t *bdep = &wb.basis_deps[static_cast<size_t>(b) * rw];
                    for (int ww = w; ww < rw; ++ww) wb.cur_col[ww] ^= bcol[ww];
                    for (int ww = 0; ww < rw; ++ww) wb.cur_dep[ww] ^= bdep[ww];
                } else {
                    lsb = b;
                    break;
                }
            }
            if (lsb >= 0) break;
        }
        if (lsb >= 0) {
            const int p = rank++;
            wb.piv_row_of_bit[lsb] = p;
            wb.piv_orig_col.push_back(c);
            uint64_t *dcol = &wb.basis_cols[static_cast<size_t>(lsb) * rw];
            uint64_t *ddep = &wb.basis_deps[static_cast<size_t>(lsb) * rw];
            for (int ww = 0; ww < rw; ++ww) {
                dcol[ww] = wb.cur_col[ww];
                ddep[ww] = wb.cur_dep[ww];
            }
            ddep[p >> 6] |= (1ULL << (p & 63));
        } else if (static_cast<int>(wb.free_orig_cols.size()) < cap_cand) {
            const int fi = static_cast<int>(wb.free_orig_cols.size());
            wb.free_orig_cols.push_back(c);
            uint64_t *fdep = &wb.free_deps[static_cast<size_t>(fi) * rw];
            for (int ww = 0; ww < rw; ++ww) fdep[ww] = wb.cur_dep[ww];
        }
    }

    wb.rhs_vec.assign(rw, 0ULL);
    wb.x_piv_dep.assign(rw, 0ULL);
    for (int r = 0; r < nc_sub; ++r) {
        if (target_sub[r]) wb.rhs_vec[r >> 6] |= (1ULL << (r & 63));
    }
    for (int w = 0; w < rw; ++w) {
        while (wb.rhs_vec[w]) {
            int b = (w << 6) + __builtin_ctzll(wb.rhs_vec[w]);
            if (wb.piv_row_of_bit[b] < 0) {
                release_large_basis();
                return false;
            }
            const uint64_t *bcol = &wb.basis_cols[static_cast<size_t>(b) * rw];
            const uint64_t *bdep = &wb.basis_deps[static_cast<size_t>(b) * rw];
            for (int ww = w; ww < rw; ++ww) wb.rhs_vec[ww] ^= bcol[ww];
            for (int ww = 0; ww < rw; ++ww) wb.x_piv_dep[ww] ^= bdep[ww];
        }
    }

    double cost_base = 0.0;
    for (int w = 0; w < rw; ++w) {
        uint64_t m = wb.x_piv_dep[w];
        while (m) {
            int p = (w << 6) + __builtin_ctzll(m);
            m &= (m - 1);
            cost_base += sp.llrs[sub_vars_order[wb.piv_orig_col[p]]];
        }
    }

    double best_c = cost_base;
    int best_f1 = -1;
    int best_f2 = -1;
    const int n_cand = static_cast<int>(wb.free_orig_cols.size());

    for (int fi = 0; fi < n_cand; ++fi) {
        const uint64_t *fdep = &wb.free_deps[static_cast<size_t>(fi) * rw];
        double dc = sp.llrs[sub_vars_order[wb.free_orig_cols[fi]]];
        for (int w = 0; w < rw; ++w) {
            uint64_t m = fdep[w];
            while (m) {
                int p = (w << 6) + __builtin_ctzll(m);
                m &= (m - 1);
                double lval = sp.llrs[sub_vars_order[wb.piv_orig_col[p]]];
                dc += ((wb.x_piv_dep[w] >> (p & 63)) & 1ULL) ? -lval : lval;
            }
        }
        if (cost_base + dc < best_c) {
            best_c = cost_base + dc;
            best_f1 = fi;
            best_f2 = -1;
        }
    }

    const int n_pair = std::min(16, n_cand);
    for (int f1 = 0; f1 < n_pair; ++f1) {
        const uint64_t *d1 = &wb.free_deps[static_cast<size_t>(f1) * rw];
        const double l1 = sp.llrs[sub_vars_order[wb.free_orig_cols[f1]]];
        for (int f2 = f1 + 1; f2 < n_pair; ++f2) {
            const uint64_t *d2 = &wb.free_deps[static_cast<size_t>(f2) * rw];
            double dc = l1 + sp.llrs[sub_vars_order[wb.free_orig_cols[f2]]];
            for (int w = 0; w < rw; ++w) {
                uint64_t m = d1[w] ^ d2[w];
                while (m) {
                    int p = (w << 6) + __builtin_ctzll(m);
                    m &= (m - 1);
                    double lval = sp.llrs[sub_vars_order[wb.piv_orig_col[p]]];
                    dc += ((wb.x_piv_dep[w] >> (p & 63)) & 1ULL) ? -lval : lval;
                }
            }
            if (cost_base + dc < best_c) {
                best_c = cost_base + dc;
                best_f1 = f1;
                best_f2 = f2;
            }
        }
    }

    out_x.assign(sp.n_v, 0);
    for (int w = 0; w < rw; ++w) {
        uint64_t m = wb.x_piv_dep[w];
        if (best_f1 >= 0) m ^= wb.free_deps[static_cast<size_t>(best_f1) * rw + w];
        if (best_f2 >= 0) m ^= wb.free_deps[static_cast<size_t>(best_f2) * rw + w];
        while (m) {
            int p = (w << 6) + __builtin_ctzll(m);
            m &= (m - 1);
            out_x[sub_vars_order[wb.piv_orig_col[p]]] = 1;
        }
    }
    if (best_f1 >= 0) out_x[sub_vars_order[wb.free_orig_cols[best_f1]]] = 1;
    if (best_f2 >= 0) out_x[sub_vars_order[wb.free_orig_cols[best_f2]]] = 1;
    out_cost = best_c;
    release_large_basis();
    return true;
}

// ---------- S3 Exact Small-Cluster Branch-and-Bound Local ML Polish ----------
inline bool run_s3_cluster_bnb(
    const SubProblem &sp,
    const std::vector<uint8_t> &target_syn,
    const std::vector<float> &soft_post,
    int max_vars,
    std::vector<uint8_t> &best_e,
    double &best_cost
) {
    if (max_vars <= 1) return false;
    std::vector<int> v_sub;
    v_sub.reserve(max_vars);
    for (int v = 0; v < sp.n_v; ++v) {
        if (best_e[v]) {
            v_sub.push_back(v);
            if (static_cast<int>(v_sub.size()) >= max_vars) return false;
        }
    }
    if (v_sub.empty()) return false;

    std::vector<uint8_t> in_sub(sp.n_v, 0);
    for (int u : v_sub) in_sub[u] = 1;
    std::vector<uint8_t> seen_cand = in_sub;
    std::vector<int> cands;
    for (int u : v_sub) {
        for (size_t cp = sp.v_ptr[u]; cp < sp.v_ptr[u + 1]; ++cp) {
            int c = sp.v_checks[cp];
            for (size_t vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1]; ++vp) {
                int w = sp.c_vars[vp];
                if (!seen_cand[w]) {
                    seen_cand[w] = 1;
                    cands.push_back(w);
                }
            }
        }
    }
    std::sort(cands.begin(), cands.end(), [&](int a, int b) { return soft_post[a] < soft_post[b]; });
    for (int w : cands) {
        if (static_cast<int>(v_sub.size()) >= max_vars) break;
        in_sub[w] = 1;
        v_sub.push_back(w);
    }
    const int k = static_cast<int>(v_sub.size());
    if (k <= 1 || k > 24) return false;

    std::vector<int> c_sub;
    std::vector<uint8_t> seen_c(sp.n_c, 0);
    for (int u : v_sub) {
        for (size_t cp = sp.v_ptr[u]; cp < sp.v_ptr[u + 1]; ++cp) {
            int c = sp.v_checks[cp];
            if (!seen_c[c]) {
                seen_c[c] = 1;
                c_sub.push_back(c);
            }
        }
    }
    const int nc_s = static_cast<int>(c_sub.size());
    if (nc_s > 64) return false;

    std::unordered_map<int, int> c2bit;
    c2bit.reserve(nc_s * 2 + 4);
    for (int bi = 0; bi < nc_s; ++bi) c2bit[c_sub[bi]] = bi;

    uint64_t res_target = 0ULL;
    for (int bi = 0; bi < nc_s; ++bi) {
        int c = c_sub[bi];
        uint8_t syn = target_syn[c];
        for (size_t vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1]; ++vp) {
            int w = sp.c_vars[vp];
            if (!in_sub[w] && best_e[w]) syn ^= 1;
        }
        if (syn) res_target |= (1ULL << bi);
    }

    std::vector<uint64_t> var_mask(k, 0ULL);
    std::vector<double> var_llr(k, 0.0);
    double cur_sub_cost = 0.0;
    double out_cost = best_cost;
    for (int i = 0; i < k; ++i) {
        int u = v_sub[i];
        var_llr[i] = sp.llrs[u];
        if (best_e[u]) {
            cur_sub_cost += var_llr[i];
            out_cost -= var_llr[i];
        }
        for (size_t cp = sp.v_ptr[u]; cp < sp.v_ptr[u + 1]; ++cp) {
            var_mask[i] |= (1ULL << c2bit[sp.v_checks[cp]]);
        }
    }

    std::vector<uint64_t> suffix_or(k + 1, 0ULL);
    for (int i = k - 1; i >= 0; --i) {
        suffix_or[i] = suffix_or[i + 1] | var_mask[i];
    }

    double best_sub = cur_sub_cost - 1e-9;
    std::vector<uint8_t> best_assign(k, 0), cur_assign(k, 0);
    for (int i = 0; i < k; ++i) best_assign[i] = best_e[v_sub[i]];
    bool improved = false;
    int nodes_left = 4096;

    auto dfs = [&](auto &self, int idx, uint64_t cur_m, double cur_w) -> void {
        if (nodes_left <= 0 || cur_w >= best_sub) return;
        --nodes_left;
        if ((cur_m ^ res_target) & ~suffix_or[idx]) return;
        if (idx == k) {
            if (cur_m == res_target && cur_w < best_sub) {
                best_sub = cur_w;
                best_assign = cur_assign;
                improved = true;
            }
            return;
        }
        cur_assign[idx] = 0;
        self(self, idx + 1, cur_m, cur_w);
        cur_assign[idx] = 1;
        self(self, idx + 1, cur_m ^ var_mask[idx], cur_w + var_llr[idx]);
    };

    dfs(dfs, 0, 0ULL, 0.0);
    if (improved) {
        for (int i = 0; i < k; ++i) best_e[v_sub[i]] = best_assign[i];
        best_cost = out_cost + best_sub;
    }
    return improved;
}

inline void xor_sorted_ints(std::vector<int> &a, const std::vector<int> &b, std::vector<int> &tmp) {
    tmp.clear();
    tmp.reserve(a.size() + b.size());
    size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i] < b[j]) tmp.push_back(a[i++]);
        else if (b[j] < a[i]) tmp.push_back(b[j++]);
        else { ++i; ++j; }
    }
    while (i < a.size()) tmp.push_back(a[i++]);
    while (j < b.size()) tmp.push_back(b[j++]);
    a.swap(tmp);
}

// ---------- Core Stateless S0 -> S1 -> S2a/S2b/S2c -> S3 Telescope Solver ----------
inline bool solve_component_telescope(
    const SubProblem &sp,
    const std::vector<uint8_t> &target_syn,
    const SolverOptions &opts,
    SolverWorkspace &wb
) {
    wb.last_bp_conv = false;
    wb.last_s2_used = false;
    wb.last_s2c_fired = false;
    wb.last_b_trig = (opts.s0_iters != 80 || opts.bp_iters != 60 || opts.rescue_legs != 16 ||
                      !opts.s0_early || opts.stop_at_leg_cap);
    wb.last_legs_used = 0;
    wb.last_max_cl = 0;
    wb.last_unsat_checks.clear();
    wb.last_max_cl0 = 0;
    wb.last_stage_id = 8;
    if (wb.pbp3_obs) wb.pbp3_classes.clear();
    const int nc = sp.n_c;
    const int nv = sp.n_v;
    wb.best_e.assign(nv, 0);
    if (nv == 0 || nc == 0) return true;

    int init_unsat = 0;
    for (int c = 0; c < nc; ++c) {
        if (target_syn[c]) ++init_unsat;
    }
    if (wb.pbp3_obs) wb.pbp3_min_unsat = init_unsat;
    if (wb.track_features) {
        wb.feat_stage_id = 8;
        wb.feat_s0_valid = false;
        wb.feat_s1_conv = false;
        wb.feat_s3_improved = false;
        wb.feat_n_valid_legs = 0;
        wb.feat_n_legs_run = 0;
        wb.feat_max_cl0 = 0;
        wb.feat_min_unsat = init_unsat;
        wb.feat_leg_costs.clear();
        wb.feat_leg_votes.assign(nv, 0);
        wb.has_iter0_wt = false;
        wb.iter0_wt = 0;
        wb.post_iter0.clear();
        wb.flip_counts.assign(nv, 0);
        wb.prev_hard_e.assign(nv, 0);
        wb.is_s0_leg = false;
    }
    if (init_unsat == 0) {
        if (wb.track_features) wb.feat_stage_id = 0;
        return true;
    }

    const size_t nnz = sp.v_checks.size();
    wb.c2v.assign(nnz, 0.0f);
    if (static_cast<int>(wb.row_v2c.size()) < sp.max_c_deg) {
        wb.row_v2c.resize(std::max(1, sp.max_c_deg));
    }
    if (static_cast<int>(wb.row_in.size()) < sp.max_c_deg) {
        wb.row_in.resize(std::max(1, sp.max_c_deg));
    }
    wb.post.assign(nv, 0.0f);
    wb.prev_post = sp.llrs;
    wb.best_post = sp.llrs;
    wb.eff_llr = sp.llrs;
    wb.sum_post.assign(nv, 0.0f);
    wb.mean_post.resize(nv);
    int post_samples = 0;
    wb.trial_syn = target_syn;

    bool best_valid = false;
    double best_cost = std::numeric_limits<double>::infinity();
    int min_unsat = nc + 1;

    auto record_pbp3_class = [&] {
        if (!wb.pbp3_obs) return;
        std::vector<uint64_t> label(wb.pbp3_obs_words);
        for (int v : wb.active_vars) {
            const auto *obs = wb.pbp3_obs + static_cast<size_t>(sp.global_mechs[v])*wb.pbp3_obs_words;
            for (int w = 0; w < wb.pbp3_obs_words; ++w) label[w] ^= obs[w];
        }
        wb.pbp3_classes.insert(std::move(label));
    };
    auto eval_syndrome_sparse = [&](const std::vector<float> &post_vec, double &out_c, int &out_unsat, int &out_wt) -> bool {
        out_c = 0.0;
        int cur_unsat = init_unsat;
        wb.active_vars.clear();
        for (int v = 0; v < nv; ++v) {
            if (post_vec[v] < 0.0f) {
                wb.active_vars.push_back(v);
                out_c += sp.llrs[v];
                for (size_t e = sp.v_ptr[v]; e < sp.v_ptr[v + 1]; ++e) {
                    int c = sp.v_checks[e];
                    wb.trial_syn[c] ^= 1;
                    cur_unsat += wb.trial_syn[c] ? 1 : -1;
                }
            }
        }
        for (int v : wb.active_vars) {
            for (size_t e = sp.v_ptr[v]; e < sp.v_ptr[v + 1]; ++e) {
                wb.trial_syn[sp.v_checks[e]] ^= 1;
            }
        }
        out_unsat = cur_unsat;
        out_wt = static_cast<int>(wb.active_vars.size());
        return cur_unsat == 0;
    };

    auto commit_active_to_best_e = [&]() {
        std::fill(wb.best_e.begin(), wb.best_e.end(), 0);
        for (int v : wb.active_vars) wb.best_e[v] = 1;
    };

    auto run_serial_nms_leg = [&](int iters, float damp_new) -> std::pair<bool, int> {
        std::fill(wb.c2v.begin(), wb.c2v.end(), 0.0f);
        wb.post = wb.eff_llr;
        bool leg_valid = false;
        int best_leg_wt = nv + 1;
        float *rv = wb.row_v2c.data();
        const float alpha = opts.alpha_nms;
        const float one_m_d = 1.0f - damp_new;
        for (int it = 0; it < iters; ++it) {
            for (int c = 0; c < nc; ++c) {
                const size_t beg = sp.c_ptr[c];
                const size_t end = sp.c_ptr[c + 1];
                if (beg == end) continue;
                const int deg = static_cast<int>(end - beg);
                int sign_tot = target_syn[c] ? -1 : 1;
                float min1 = 1e30f, min2 = 1e30f;
                int arg_min1 = -1;
                for (int i = 0; i < deg; ++i) {
                    const size_t cp = beg + static_cast<size_t>(i);
                    const int v = sp.c_vars[cp];
                    const float msg = wb.post[v] - wb.c2v[cp];
                    rv[i] = msg;
                    if (msg < 0.0f) sign_tot = -sign_tot;
                    const float am = std::fabs(msg);
                    if (am < min1) {
                        min2 = min1;
                        min1 = am;
                        arg_min1 = i;
                    } else if (am < min2) {
                        min2 = am;
                    }
                }
                for (int i = 0; i < deg; ++i) {
                    const size_t cp = beg + static_cast<size_t>(i);
                    const int v = sp.c_vars[cp];
                    const int s = (rv[i] < 0.0f) ? -sign_tot : sign_tot;
                    const float mag = (i == arg_min1) ? min2 : min1;
                    float raw_c2v = alpha * static_cast<float>(s) * mag;
                    if (raw_c2v > 32.0f) raw_c2v = 32.0f;
                    else if (raw_c2v < -32.0f) raw_c2v = -32.0f;
                    const float old_c = wb.c2v[cp];
                    const float next_c2v = damp_new * raw_c2v + one_m_d * old_c;
                    wb.post[v] += (next_c2v - old_c);
                    wb.c2v[cp] = next_c2v;
                }
            }
            if (it >= iters / 2) {
                for (int v = 0; v < nv; ++v) {
                    float pv = wb.post[v];
                    if (pv > 24.0f) pv = 24.0f;
                    else if (pv < -24.0f) pv = -24.0f;
                    wb.sum_post[v] += pv;
                }
                ++post_samples;
            }
            if (wb.track_features) {
                if (wb.is_s0_leg && it == 0) {
                    int64_t iw = 0;
                    wb.post_iter0 = wb.post;
                    for (int v = 0; v < nv; ++v) {
                        uint8_t b = (wb.post[v] < 0.0f) ? 1u : 0u;
                        wb.prev_hard_e[v] = b;
                        iw += b;
                    }
                    wb.iter0_wt = iw;
                    wb.has_iter0_wt = true;
                } else {
                    for (int v = 0; v < nv; ++v) {
                        uint8_t b = (wb.post[v] < 0.0f) ? 1u : 0u;
                        if (b != wb.prev_hard_e[v]) { wb.flip_counts[v] += 1; wb.prev_hard_e[v] = b; }
                    }
                }
            }
            double c_cost = 0.0;
            int unsat = 0, wt = 0;
            if (eval_syndrome_sparse(wb.post, c_cost, unsat, wt)) {
                leg_valid = true;
                record_pbp3_class();
                if (wb.track_features) {
                    int64_t lc = 0;
                    for (int v : wb.active_vars) { wb.feat_leg_votes[v] += 1; lc += sp.w_int[v]; }
                    wb.feat_leg_costs.push_back(lc);
                    if (wb.ranger_trace) {
                        uint64_t cls = 0;
                        for (int v : wb.active_vars) cls ^= wb.rg_obs[sp.global_mechs[v]];
                        std::cerr << "RG valid " << wb.is_s0_leg << " " << lc << " " << cls << '\n';
                    }
                    wb.feat_stage_id = wb.is_s0_leg ? 2 : 3;
                }
                if (!best_valid || c_cost < best_cost) {
                    best_valid = true;
                    best_cost = c_cost;
                    commit_active_to_best_e();
                    wb.best_post = wb.post;
                }
                best_leg_wt = std::min(best_leg_wt, wt);
                break;
            } else if (!best_valid && unsat < min_unsat) {
                min_unsat = unsat;
                if (wb.track_features) wb.feat_min_unsat = min_unsat;
                if (wb.pbp3_obs) wb.pbp3_min_unsat = min_unsat;
                wb.best_post = wb.post;
                commit_active_to_best_e();
            }
        }
        return {leg_valid, best_leg_wt};
    };

    std::vector<float> leg_gammas;
    std::vector<float> prev_lam;
    std::vector<float> par_v2c;
    const float dmem_cap = opts.dmem_cap;
    if (opts.use_dmem) {
        leg_gammas.assign(nv, opts.gamma0);
        prev_lam.assign(nv, 0.0f);
    }
#ifdef BOOTLOOPS_PX1_VECTOR_ACTIVE
    px1_avx2::Count count_groups;
    const bool vector_ok = (px1_simd::active_isa() >= 2) && sp.c_rows_unique;
    if (px1_simd::active_isa() >= 2 && !vector_ok) ++px1_avx2::aliases;
#endif
    auto run_serial_dmem_leg = [&](int iters, bool track_sum) -> std::pair<bool, int> {
        std::fill(wb.c2v.begin(), wb.c2v.end(), 0.0f);
        std::fill(prev_lam.begin(), prev_lam.end(), 0.0f);
        std::fill(wb.post.begin(), wb.post.end(), 0.0f);
        bool leg_valid = false;
        int best_leg_wt = nv + 1;
        float *rv = wb.row_v2c.data();
        const float alpha = opts.alpha_nms;
        for (int it = 0; it < iters; ++it) {
            px1_simd::dispatch_bp_var_top(nv, leg_gammas.data(), sp.llrs.data(),
                                          wb.prev_post.data(), prev_lam.data(),
                                          wb.post.data(), dmem_cap);
            px1_simd::dispatch_check_sweep_single(nc, sp.c_ptr.data(), sp.c_vars.data(),
                                                  target_syn.data(), wb.post.data(), wb.c2v.data(),
                                                  rv, wb.row_in.data(), alpha, dmem_cap, sp.c_rows_unique);
            if (!wb.track_features) {
                const bool do_sum = track_sum && (it >= iters / 2);
                if (do_sum) ++post_samples;
                double c_cost = 0.0;
                int unsat = 0, wt = 0;
                if (px1_simd::dispatch_bp_bottom_and_eval(
                        nv, wb.post.data(), wb.prev_post.data(), wb.sum_post.data(),
                        sp.llrs.data(), sp.v_ptr.data(), sp.v_checks.data(),
                        wb.trial_syn.data(), init_unsat, dmem_cap, do_sum,
                        wb.active_vars, c_cost, unsat, wt)) {
                    leg_valid = true;
                    record_pbp3_class();
                    if (!best_valid || c_cost < best_cost) {
                        best_valid = true;
                        best_cost = c_cost;
                        commit_active_to_best_e();
                        wb.best_post = wb.post;
                    }
                    best_leg_wt = std::min(best_leg_wt, wt);
                    break;
                } else if (!best_valid && unsat < min_unsat) {
                    min_unsat = unsat;
                    if (wb.pbp3_obs) wb.pbp3_min_unsat = min_unsat;
                    wb.best_post = wb.post;
                    commit_active_to_best_e();
                }
                continue;
            }
            for (int v = 0; v < nv; ++v) {
                float pv = wb.post[v];
                if (pv > dmem_cap) pv = dmem_cap;
                else if (pv < -dmem_cap) pv = -dmem_cap;
                wb.prev_post[v] = pv;
            }
            if (track_sum && it >= iters / 2) {
                for (int v = 0; v < nv; ++v) {
                    float pv = wb.post[v];
                    if (pv > 24.0f) pv = 24.0f;
                    else if (pv < -24.0f) pv = -24.0f;
                    wb.sum_post[v] += pv;
                }
                ++post_samples;
            }
            if (wb.track_features) {
                if (wb.is_s0_leg && it == 0) {
                    int64_t iw = 0;
                    wb.post_iter0 = wb.post;
                    for (int v = 0; v < nv; ++v) {
                        uint8_t b = (wb.post[v] < 0.0f) ? 1u : 0u;
                        wb.prev_hard_e[v] = b;
                        iw += b;
                    }
                    wb.iter0_wt = iw;
                    wb.has_iter0_wt = true;
                } else {
                    for (int v = 0; v < nv; ++v) {
                        uint8_t b = (wb.post[v] < 0.0f) ? 1u : 0u;
                        if (b != wb.prev_hard_e[v]) { wb.flip_counts[v] += 1; wb.prev_hard_e[v] = b; }
                    }
                }
            }
            double c_cost = 0.0;
            int unsat = 0, wt = 0;
            if (eval_syndrome_sparse(wb.post, c_cost, unsat, wt)) {
                leg_valid = true;
                record_pbp3_class();
                if (wb.track_features) {
                    int64_t lc = 0;
                    for (int v : wb.active_vars) { wb.feat_leg_votes[v] += 1; lc += sp.w_int[v]; }
                    wb.feat_leg_costs.push_back(lc);
                    if (wb.ranger_trace) {
                        uint64_t cls = 0;
                        for (int v : wb.active_vars) cls ^= wb.rg_obs[sp.global_mechs[v]];
                        std::cerr << "RG valid " << wb.is_s0_leg << " " << lc << " " << cls << '\n';
                    }
                    wb.feat_stage_id = wb.is_s0_leg ? 2 : 3;
                }
                if (!best_valid || c_cost < best_cost) {
                    best_valid = true;
                    best_cost = c_cost;
                    commit_active_to_best_e();
                    wb.best_post = wb.post;
                }
                best_leg_wt = std::min(best_leg_wt, wt);
                break;
            } else if (!best_valid && unsat < min_unsat) {
                min_unsat = unsat;
                if (wb.track_features) wb.feat_min_unsat = min_unsat;
                if (wb.pbp3_obs) wb.pbp3_min_unsat = min_unsat;
                wb.best_post = wb.post;
                commit_active_to_best_e();
            }
        }
#ifdef BOOTLOOPS_PX1_VECTOR_ACTIVE
        px1_avx2::groups += px1_simd::simd_groups;
        px1_simd::simd_groups = 0;
#endif
        return {leg_valid, best_leg_wt};
    };

    auto run_parallel_dmem_leg = [&](int iters, bool track_sum) -> std::pair<bool, int> {
        if (par_v2c.size() < nnz) par_v2c.resize(nnz);
        std::fill(wb.c2v.begin(), wb.c2v.end(), 0.0f);
        for (int v = 0; v < nv; ++v) {
            const float g = leg_gammas[v];
            float pv = wb.prev_post[v];
            if (pv > dmem_cap) pv = dmem_cap;
            else if (pv < -dmem_cap) pv = -dmem_cap;
            float lam = (1.0f - g) * sp.llrs[v] + g * pv;
            if (lam > dmem_cap) lam = dmem_cap;
            else if (lam < -dmem_cap) lam = -dmem_cap;
            prev_lam[v] = lam;
        }
        for (int c = 0; c < nc; ++c) {
            for (size_t cp = sp.c_ptr[c]; cp < sp.c_ptr[c + 1]; ++cp) {
                par_v2c[cp] = prev_lam[sp.c_vars[cp]];
            }
        }
        bool leg_valid = false;
        int best_leg_wt = nv + 1;
        const float alpha = opts.alpha_nms;
        for (int it = 0; it < iters; ++it) {
            for (int c = 0; c < nc; ++c) {
                const size_t beg = sp.c_ptr[c];
                const size_t end = sp.c_ptr[c + 1];
                if (beg == end) continue;
                int sign_tot = target_syn[c] ? -1 : 1;
                float min1 = 1e30f, min2 = 1e30f;
                size_t arg_min1 = beg;
                for (size_t cp = beg; cp < end; ++cp) {
                    const float msg = par_v2c[cp];
                    if (msg < 0.0f) sign_tot = -sign_tot;
                    const float am = std::fabs(msg);
                    if (am < min1) { min2 = min1; min1 = am; arg_min1 = cp; }
                    else if (am < min2) { min2 = am; }
                }
                for (size_t cp = beg; cp < end; ++cp) {
                    const int s = (par_v2c[cp] < 0.0f) ? -sign_tot : sign_tot;
                    const float mag = (cp == arg_min1) ? min2 : min1;
                    float raw_c2v = alpha * static_cast<float>(s) * mag;
                    if (raw_c2v > dmem_cap) raw_c2v = dmem_cap;
                    else if (raw_c2v < -dmem_cap) raw_c2v = -dmem_cap;
                    wb.c2v[cp] = raw_c2v;
                }
            }
            for (int v = 0; v < nv; ++v) wb.post[v] = prev_lam[v];
            for (int c = 0; c < nc; ++c) {
                for (size_t cp = sp.c_ptr[c]; cp < sp.c_ptr[c + 1]; ++cp) {
                    wb.post[sp.c_vars[cp]] += wb.c2v[cp];
                }
            }
            for (int v = 0; v < nv; ++v) {
                float pv = wb.post[v];
                if (pv > dmem_cap) pv = dmem_cap;
                else if (pv < -dmem_cap) pv = -dmem_cap;
                wb.prev_post[v] = pv;
            }
            if (track_sum && it >= iters / 2) {
                for (int v = 0; v < nv; ++v) {
                    float pv = wb.post[v];
                    if (pv > 24.0f) pv = 24.0f;
                    else if (pv < -24.0f) pv = -24.0f;
                    wb.sum_post[v] += pv;
                }
                ++post_samples;
            }
            if (wb.track_features) {
                if (wb.is_s0_leg && it == 0) {
                    int64_t iw = 0;
                    wb.post_iter0 = wb.post;
                    for (int v = 0; v < nv; ++v) {
                        uint8_t b = (wb.post[v] < 0.0f) ? 1u : 0u;
                        wb.prev_hard_e[v] = b;
                        iw += b;
                    }
                    wb.iter0_wt = iw;
                    wb.has_iter0_wt = true;
                } else {
                    for (int v = 0; v < nv; ++v) {
                        uint8_t b = (wb.post[v] < 0.0f) ? 1u : 0u;
                        if (b != wb.prev_hard_e[v]) { wb.flip_counts[v] += 1; wb.prev_hard_e[v] = b; }
                    }
                }
            }
            double c_cost = 0.0;
            int unsat = 0, wt = 0;
            if (eval_syndrome_sparse(wb.post, c_cost, unsat, wt)) {
                leg_valid = true;
                record_pbp3_class();
                if (wb.track_features) {
                    int64_t lc = 0;
                    for (int v : wb.active_vars) { wb.feat_leg_votes[v] += 1; lc += sp.w_int[v]; }
                    wb.feat_leg_costs.push_back(lc);
                    if (wb.ranger_trace) {
                        uint64_t cls = 0;
                        for (int v : wb.active_vars) cls ^= wb.rg_obs[sp.global_mechs[v]];
                        std::cerr << "RG valid " << wb.is_s0_leg << " " << lc << " " << cls << '\n';
                    }
                    wb.feat_stage_id = wb.is_s0_leg ? 2 : 3;
                }
                if (!best_valid || c_cost < best_cost) {
                    best_valid = true;
                    best_cost = c_cost;
                    commit_active_to_best_e();
                    wb.best_post = wb.post;
                }
                best_leg_wt = std::min(best_leg_wt, wt);
                break;
            } else if (!best_valid && unsat < min_unsat) {
                min_unsat = unsat;
                if (wb.track_features) wb.feat_min_unsat = min_unsat;
                if (wb.pbp3_obs) wb.pbp3_min_unsat = min_unsat;
                wb.best_post = wb.post;
                commit_active_to_best_e();
            }
            for (int v = 0; v < nv; ++v) {
                const float g = leg_gammas[v];
                float lam = (1.0f - g) * sp.llrs[v] + g * wb.prev_post[v];
                if (lam > dmem_cap) lam = dmem_cap;
                else if (lam < -dmem_cap) lam = -dmem_cap;
                wb.post[v] += (lam - prev_lam[v]);
                prev_lam[v] = lam;
            }
            for (int c = 0; c < nc; ++c) {
                for (size_t cp = sp.c_ptr[c]; cp < sp.c_ptr[c + 1]; ++cp) {
                    const int v = sp.c_vars[cp];
                    float msg = wb.post[v] - wb.c2v[cp];
                    if (msg > dmem_cap) msg = dmem_cap;
                    else if (msg < -dmem_cap) msg = -dmem_cap;
                    par_v2c[cp] = msg;
                }
            }
        }
        return {leg_valid, best_leg_wt};
    };

    int n_valid_legs = 0;
    using Clock = std::chrono::steady_clock;

    // Stage S0: Fast Serial NMS (default) or DMem-Relay Leg 0 (when use_dmem=true)
    wb.eff_llr = sp.llrs;
    wb.prev_post = sp.llrs;
    wb.is_s0_leg = true;
    {
        auto t0 = opts.stats ? Clock::now() : Clock::time_point{};
        bool s0_valid = false;
        int s0_wt = nv + 1;
        if (opts.use_dmem) {
            std::fill(leg_gammas.begin(), leg_gammas.end(), opts.gamma0);
            auto res0 = opts.dmem_parallel
                ? run_parallel_dmem_leg(opts.s0_iters, true)
                : run_serial_dmem_leg(opts.s0_iters, true);
            s0_valid = res0.first;
            s0_wt = res0.second;
        } else {
            auto res0 = run_serial_nms_leg(std::min(opts.s0_iters, opts.bp_iters), opts.s0_damp);
            s0_valid = res0.first;
            s0_wt = res0.second;
            wb.prev_post = wb.post;
        }
        if (opts.stats) wb.stat_t_bp += std::chrono::duration<double>(Clock::now() - t0).count();
        wb.is_s0_leg = false;
        if (wb.track_features) {
            wb.feat_s0_valid = s0_valid;
            wb.feat_n_legs_run = 1;
            wb.feat_min_unsat = min_unsat;
        }
        if (s0_valid) {
            ++n_valid_legs;
            ++wb.stat_s0_hits;
            wb.last_bp_conv = true;
            if (wb.track_features) { wb.feat_n_valid_legs = n_valid_legs; wb.feat_stage_id = 2; }
        }
        if (best_valid && (opts.s0_early || n_valid_legs >= opts.s_stop || s0_wt <= 1)) {
            if (opts.use_bnb && run_s3_cluster_bnb(sp, target_syn, wb.best_post, opts.bnb_max_vars, wb.best_e, best_cost)) {
                ++wb.stat_s3_improved;
                if (wb.track_features) wb.feat_s3_improved = true;
            }
            return true;
        }
    }

    auto ensure_uf_scratch = [&]() {
        wb.perm.resize(nv);
        if (static_cast<int>(wb.uf_parent.size()) < nc) {
            wb.uf_parent.resize(nc);
            wb.uf_cl_active.resize(nc);
            wb.uf_cl_has_def.resize(nc);
            wb.uf_in_cl.assign(nc, 0);
            wb.uf_cl_checks.resize(nc);
            wb.uf_cl_rem_syn.resize(nc);
            wb.uf_piv_row.resize(nc);
        }
        if (static_cast<int>(wb.uf_seen_v.size()) < nv) {
            wb.uf_seen_v.assign(nv, 0);
        }
    };

    auto find_r = [&](int x) {
        int r = x;
        while (wb.uf_parent[r] != r) r = wb.uf_parent[r];
        while (wb.uf_parent[x] != r) {
            int p = wb.uf_parent[x];
            wb.uf_parent[x] = r;
            x = p;
        }
        return r;
    };

    auto run_s2a_uf_lsd = [&](const std::vector<float> &score_vec, int osd_cand,
                              std::vector<uint8_t> &out_e, double &out_c, int &out_max_cl) -> bool {
        auto ts = opts.stats ? Clock::now() : Clock::time_point{};
        ensure_uf_scratch();
        std::iota(wb.perm.begin(), wb.perm.end(), 0);
        std::sort(wb.perm.begin(), wb.perm.end(), [&](int a, int b) {
            return score_vec[a] < score_vec[b];
        });
        std::iota(wb.uf_parent.begin(), wb.uf_parent.begin() + nc, 0);
        std::fill(wb.uf_cl_active.begin(), wb.uf_cl_active.begin() + nc, 0);
        std::fill(wb.uf_cl_has_def.begin(), wb.uf_cl_has_def.begin() + nc, 0);
        int n_active = 0;
        for (int c = 0; c < nc; ++c) {
            wb.uf_cl_checks[c].assign(1, c);
            wb.uf_cl_rem_syn[c].clear();
            wb.uf_piv_row[c].clear();
            if (target_syn[c]) {
                wb.uf_cl_active[c] = 1;
                wb.uf_cl_has_def[c] = 1;
                wb.uf_cl_rem_syn[c].push_back(c);
                ++n_active;
            }
        }
        auto reduce_rem_syn = [&](std::vector<int> &rem_syn) {
            size_t scan = 0;
            while (scan < rem_syn.size()) {
                const int b = rem_syn[scan];
                if (!wb.uf_piv_row[b].empty()) {
                    xor_sorted_ints(rem_syn, wb.uf_piv_row[b], wb.uf_tmp);
                    scan = static_cast<size_t>(
                        std::lower_bound(rem_syn.begin(), rem_syn.end(), b) - rem_syn.begin());
                } else {
                    ++scan;
                }
            }
        };
        wb.uf_roots.clear();
        wb.uf_col.clear();
        wb.uf_tmp.clear();
        for (int idx = 0; idx < nv && n_active > 0; ++idx) {
            const int v = wb.perm[idx];
            const size_t beg = sp.v_ptr[v], end = sp.v_ptr[v + 1];
            if (beg == end) continue;
            wb.uf_roots.clear();
            bool any_act = false;
            for (size_t ep = beg; ep < end; ++ep) {
                const int r = find_r(sp.v_checks[ep]);
                bool dup = false;
                for (int rr : wb.uf_roots) {
                    if (rr == r) { dup = true; break; }
                }
                if (!dup) {
                    wb.uf_roots.push_back(r);
                    if (wb.uf_cl_active[r]) any_act = true;
                }
            }
            if (!any_act) continue;

            int big = wb.uf_roots[0];
            for (int r : wb.uf_roots) {
                if (wb.uf_cl_checks[r].size() > wb.uf_cl_checks[big].size()) big = r;
            }
            int act_removed = 0;
            for (int r : wb.uf_roots) {
                if (r == big) continue;
                if (wb.uf_cl_active[r]) {
                    wb.uf_cl_active[r] = 0;
                    ++act_removed;
                }
                if (wb.uf_cl_has_def[r]) wb.uf_cl_has_def[big] = 1;
                wb.uf_parent[r] = big;
                wb.uf_cl_checks[big].insert(
                    wb.uf_cl_checks[big].end(),
                    wb.uf_cl_checks[r].begin(),
                    wb.uf_cl_checks[r].end());
                if (!wb.uf_cl_rem_syn[r].empty()) {
                    xor_sorted_ints(wb.uf_cl_rem_syn[big], wb.uf_cl_rem_syn[r], wb.uf_tmp);
                }
                wb.uf_cl_checks[r].clear();
                wb.uf_cl_rem_syn[r].clear();
            }
            if (!wb.uf_cl_active[big]) {
                wb.uf_cl_active[big] = 1;
                --act_removed;
            }
            n_active -= act_removed;
            if (wb.uf_roots.size() > 1 && !wb.uf_cl_rem_syn[big].empty()) {
                reduce_rem_syn(wb.uf_cl_rem_syn[big]);
            }

            wb.uf_col.assign(sp.v_checks.begin() + beg, sp.v_checks.begin() + end);
            if (!std::is_sorted(wb.uf_col.begin(), wb.uf_col.end())) {
                std::sort(wb.uf_col.begin(), wb.uf_col.end());
            }
            while (!wb.uf_col.empty() && !wb.uf_piv_row[wb.uf_col[0]].empty()) {
                xor_sorted_ints(wb.uf_col, wb.uf_piv_row[wb.uf_col[0]], wb.uf_tmp);
            }
            if (!wb.uf_col.empty()) {
                const int lsb = wb.uf_col[0];
                wb.uf_piv_row[lsb] = wb.uf_col;
                if (std::binary_search(wb.uf_cl_rem_syn[big].begin(), wb.uf_cl_rem_syn[big].end(), lsb)) {
                    reduce_rem_syn(wb.uf_cl_rem_syn[big]);
                }
            }
            if (wb.uf_cl_rem_syn[big].empty() && wb.uf_cl_active[big]) {
                wb.uf_cl_active[big] = 0;
                --n_active;
            }
        }

        out_max_cl = 0;
        if (n_active != 0) {
            if (opts.stats) wb.stat_t_s2a += std::chrono::duration<double>(Clock::now() - ts).count();
            return false;
        }
        out_e.assign(nv, 0);
        bool all_ok = true;
        for (int r = 0; r < nc; ++r) {
            if (wb.uf_parent[r] != r || !wb.uf_cl_has_def[r]) continue;
            const auto &cks = wb.uf_cl_checks[r];
            out_max_cl = std::max(out_max_cl, static_cast<int>(cks.size()));
            if (static_cast<int>(cks.size()) == nc) {
                std::vector<int> all_checks(nc);
                std::iota(all_checks.begin(), all_checks.end(), 0);
                double c_comp = 0.0;
                int rk = sp.get_or_compute_rank(opts.rank_precompute_limit);
                if (run_packed_osd_cs(sp, all_checks, wb.perm, target_syn, osd_cand, rk, wb.uf_e_comp, c_comp, wb)) {
                    for (int v = 0; v < nv; ++v) if (wb.uf_e_comp[v]) out_e[v] ^= 1;
                } else {
                    all_ok = false;
                    break;
                }
                continue;
            }
            for (int c : cks) wb.uf_in_cl[c] = 1;
            wb.uf_int_vars.clear();
            for (int c : cks) {
                for (size_t vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1]; ++vp) {
                    const int v = sp.c_vars[vp];
                    if (wb.uf_seen_v[v]) continue;
                    wb.uf_seen_v[v] = 1;
                    bool inside = true;
                    for (size_t ep = sp.v_ptr[v]; ep < sp.v_ptr[v + 1]; ++ep) {
                        if (!wb.uf_in_cl[sp.v_checks[ep]]) { inside = false; break; }
                    }
                    if (inside) wb.uf_int_vars.push_back(v);
                }
            }
            for (int c : cks) {
                for (size_t vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1]; ++vp) wb.uf_seen_v[sp.c_vars[vp]] = 0;
                wb.uf_in_cl[c] = 0;
            }
            std::sort(wb.uf_int_vars.begin(), wb.uf_int_vars.end(), [&](int a, int b) {
                return score_vec[a] < score_vec[b];
            });
            wb.uf_comp_syn.resize(cks.size());
            for (size_t i = 0; i < cks.size(); ++i) wb.uf_comp_syn[i] = target_syn[cks[i]];
            double c_comp = 0.0;
            if (run_packed_osd_cs(sp, cks, wb.uf_int_vars, wb.uf_comp_syn, osd_cand, -1, wb.uf_e_comp, c_comp, wb)) {
                for (int v : wb.uf_int_vars) if (wb.uf_e_comp[v]) out_e[v] ^= 1;
            } else {
                all_ok = false;
                break;
            }
        }
        if (opts.stats) wb.stat_t_s2a += std::chrono::duration<double>(Clock::now() - ts).count();
        if (!all_ok) return false;
        double c_tot = 0.0;
        for (int v = 0; v < nv; ++v) if (out_e[v]) c_tot += sp.llrs[v];
        out_c = c_tot;
        wb.stat_max_cl = std::max(wb.stat_max_cl, out_max_cl);
        wb.last_max_cl = std::max(wb.last_max_cl, out_max_cl);
        wb.last_max_cl0 = std::max(wb.last_max_cl0, out_max_cl);
        if (wb.track_features) wb.feat_max_cl0 = std::max(wb.feat_max_cl0, out_max_cl);
        return true;
    };

    auto run_s2b_full = [&](const std::vector<float> &score_vec, int osd_cand,
                            std::vector<uint8_t> &out_e, double &out_c) -> bool {
        ++wb.stat_s2b_calls;
        ensure_uf_scratch();
        std::iota(wb.perm.begin(), wb.perm.end(), 0);
        std::sort(wb.perm.begin(), wb.perm.end(), [&](int a, int b) {
            return score_vec[a] < score_vec[b];
        });
        std::vector<int> all_checks(nc);
        std::iota(all_checks.begin(), all_checks.end(), 0);
        int rk = sp.get_or_compute_rank(opts.rank_precompute_limit);
        return run_packed_osd_cs(sp, all_checks, wb.perm, target_syn, osd_cand, rk, out_e, out_c, wb);
    };

    std::vector<uint8_t> cand_e;
    double cand_c = std::numeric_limits<double>::infinity();
    int max_cl0 = 0;
    bool try0_ok = false;
    bool s2a_already_tried = false;

    // Fast early S2a check: resolves 98-100% of p=1e-3 non-converged shots immediately
    // without wasting 7 Relay-BP legs when all UF clusters stay small (<= hard_cl_limit).
    if (opts.early_s2a && !best_valid) {
        s2a_already_tried = true;
        try0_ok = run_s2a_uf_lsd(wb.best_post, opts.osd_cs_cand, cand_e, cand_c, max_cl0);
        if (try0_ok) {
            ++wb.stat_s2a_ok;
            best_valid = true;
            best_cost = cand_c;
            wb.best_e = std::move(cand_e);
            if (max_cl0 <= opts.hard_cl_limit) {
                ++wb.stat_s2a_fast_exit;
                ++wb.stat_s2_hits;
                wb.last_s2_used = true;
                if (wb.track_features) { wb.feat_max_cl0 = max_cl0; wb.feat_stage_id = 4; }
                if (opts.hybrid_window > 0) {
                    wb.last_unsat_checks.clear();
                    std::vector<uint8_t> rsyn = target_syn;
                    for (int v = 0; v < nv; ++v) {
                        if (wb.best_post[v] < 0.0f) {
                            for (size_t e = sp.v_ptr[v]; e < sp.v_ptr[v + 1]; ++e) rsyn[sp.v_checks[e]] ^= 1;
                        }
                    }
                    for (int c = 0; c < nc; ++c) if (rsyn[c]) wb.last_unsat_checks.push_back(c);
                }
                if (opts.use_bnb && run_s3_cluster_bnb(sp, target_syn, wb.best_post, opts.bnb_max_vars, wb.best_e, best_cost)) {
                    ++wb.stat_s3_improved;
                }
                return true;
            }
        }
    }

    // Hard/percolating shot path (or early_s2a disabled): run Stage S1 Relay-BP
    auto th = opts.stats ? Clock::now() : Clock::time_point{};
    const int legs = std::max(1, opts.n_legs);
    bool s1_counted = false;
    bool s1_converged = false;
    for (int r = 1; r < legs; ++r) {
        if (s1_converged && n_valid_legs >= opts.s_stop) break;
        wb.last_legs_used = r;
        if (wb.track_features) wb.feat_n_legs_run = r + 1;
        const uint64_t leg_mix = opts.seed ^ (static_cast<uint64_t>(r) * 0x9e3779b97f4a7c15ULL);
        bool leg_valid = false;
        int leg_wt = nv + 1;
        if (opts.use_dmem) {
            for (int v = 0; v < nv; ++v) {
                double u = u01_from_u64(splitmix64(leg_mix ^ static_cast<uint64_t>(v + 1)));
                leg_gammas[v] = opts.tel_exact_compat ? static_cast<float>(-0.25 + 0.90 * u) : (opts.gamma_min + (opts.gamma_max - opts.gamma_min) * static_cast<float>(u));
            }
            auto res1 = opts.dmem_parallel
                ? run_parallel_dmem_leg(opts.bp_iters, !s1_converged)
                : run_serial_dmem_leg(opts.bp_iters, !s1_converged);
            leg_valid = res1.first;
            leg_wt = res1.second;
        } else {
            for (int v = 0; v < nv; ++v) {
                double u = u01_from_u64(splitmix64(leg_mix ^ static_cast<uint64_t>(v + 1)));
                float g = opts.tel_exact_compat ? static_cast<float>(-0.25 + 0.90 * u) : (opts.gamma_min + (opts.gamma_max - opts.gamma_min) * static_cast<float>(u));
                float pv = wb.prev_post[v];
                if (pv > 24.0f) pv = 24.0f;
                else if (pv < -24.0f) pv = -24.0f;
                float blended = (1.0f - g) * sp.llrs[v] + g * pv;
                if (blended > 24.0f) blended = 24.0f;
                else if (blended < -24.0f) blended = -24.0f;
                wb.eff_llr[v] = blended;
            }
            auto res1 = run_serial_nms_leg(opts.bp_iters, opts.s1_damp);
            leg_valid = res1.first;
            leg_wt = res1.second;
            wb.prev_post = wb.post;
        }
        if (leg_valid) {
            s1_converged = true;
            ++n_valid_legs;
            if (!s1_counted) {
                ++wb.stat_s1_hits;
                s1_counted = true;
            }
        }
        if (s1_converged && (n_valid_legs >= opts.s_stop || leg_wt <= 1)) break;
    }

    // EQ-4 Trigger Predicate (X0 Witness 4A): fire whenever this pass hit a modified s_stop
    // or reached a modified n_legs cap (regardless of s1_converged / last_bp_conv).
    if (opts.s_stop != 40 && s1_converged && n_valid_legs >= std::min(opts.s_stop, 40)) {
        wb.last_b_trig = true;
    }
    if (opts.n_legs != 1201 && wb.last_legs_used + 1 >= std::min(opts.n_legs, 1201)) {
        wb.last_b_trig = true;
    }

    if (opts.stop_at_leg_cap && !wb.last_bp_conv && !s1_converged) return false;

    // Run S2a/S2b/S2c on hard shots (when S1 did not converge, or if early_s2a had large cluster)
    if (s1_converged) {
        wb.last_bp_conv = true;
        if (wb.track_features) { wb.feat_s1_conv = true; wb.feat_n_valid_legs = n_valid_legs; }
    }
    if (!s1_converged) {
        wb.last_s2_used = true;
        if (opts.hybrid_window > 0) {
            wb.last_unsat_checks.clear();
            std::vector<uint8_t> rsyn = target_syn;
            for (int v = 0; v < nv; ++v) {
                if (wb.best_post[v] < 0.0f) {
                    for (size_t e = sp.v_ptr[v]; e < sp.v_ptr[v + 1]; ++e) rsyn[sp.v_checks[e]] ^= 1;
                }
            }
            for (int c = 0; c < nc; ++c) if (rsyn[c]) wb.last_unsat_checks.push_back(c);
        }
        if (!s2a_already_tried) {
            try0_ok = run_s2a_uf_lsd(wb.best_post, opts.osd_cs_cand, cand_e, cand_c, max_cl0);
            if (try0_ok) {
                ++wb.stat_s2a_ok;
                if (!best_valid || cand_c < best_cost) {
                    best_valid = true;
                    best_cost = cand_c;
                    wb.best_e = std::move(cand_e);
                    if (wb.track_features) wb.feat_stage_id = 5;
                }
            }
        }
        if (!try0_ok) {
            if (run_s2b_full(wb.best_post, opts.osd_cs_cand, cand_e, cand_c)) {
                if (!best_valid || cand_c < best_cost) {
                    best_valid = true;
                    best_cost = cand_c;
                    wb.best_e = std::move(cand_e);
                    if (wb.track_features) wb.feat_stage_id = 6;
                }
            }
        }

        if (post_samples > 0) {
            const float inv_s = 1.0f / static_cast<float>(post_samples);
            for (int v = 0; v < nv; ++v) wb.mean_post[v] = wb.sum_post[v] * inv_s;
        } else {
            wb.mean_post = sp.llrs;
        }

        if (!try0_ok && post_samples > 0) {
            if (run_s2b_full(wb.mean_post, std::max(opts.osd_cs_cand, 96), cand_e, cand_c)) {
                if (!best_valid || cand_c < best_cost) {
                    best_valid = true;
                    best_cost = cand_c;
                    wb.best_e = std::move(cand_e);
                    if (wb.track_features) wb.feat_stage_id = 6;
                }
            }
        }

        if (opts.use_rescue && (!best_valid || !try0_ok || max_cl0 > opts.hard_cl_limit)) {
            ++wb.stat_s2c_calls;
            wb.last_s2c_fired = true;
            int mcl1 = 999999, mcl2 = 999999, tmp_mcl = 0;
            if (run_s2a_uf_lsd(wb.mean_post, std::max(opts.osd_cs_cand, 96), cand_e, cand_c, tmp_mcl)) {
                mcl1 = tmp_mcl;
                if (!best_valid || cand_c < best_cost) {
                    best_valid = true;
                    best_cost = cand_c;
                    wb.best_e = std::move(cand_e);
                    if (wb.track_features) wb.feat_stage_id = 7;
                }
            }
            if (best_valid && run_s2a_uf_lsd(sp.llrs, std::max(opts.osd_cs_cand, 96), cand_e, cand_c, tmp_mcl)) {
                mcl2 = tmp_mcl;
                if (cand_c < best_cost) {
                    best_cost = cand_c;
                    wb.best_e = std::move(cand_e);
                }
            }
            int min_mcl = std::min({try0_ok ? max_cl0 : 999999, mcl1, mcl2});
            if (opts.rescue_legs > 0 && (!best_valid || min_mcl > 128)) {
                const int extra_iters = std::max(opts.bp_iters, 50);
                for (int r = legs; r < legs + opts.rescue_legs; ++r) {
                    const uint64_t leg_mix = opts.seed ^ (static_cast<uint64_t>(r) * 0x9e3779b97f4a7c15ULL);
                    for (int v = 0; v < nv; ++v) {
                        double u = u01_from_u64(splitmix64(leg_mix ^ static_cast<uint64_t>(v + 1)));
                        float g = static_cast<float>(-0.25 + 0.90 * u);
                        float pv = wb.prev_post[v];
                        if (pv > 24.0f) pv = 24.0f;
                        else if (pv < -24.0f) pv = -24.0f;
                        float blended = (1.0f - g) * sp.llrs[v] + g * pv;
                        if (blended > 24.0f) blended = 24.0f;
                        else if (blended < -24.0f) blended = -24.0f;
                        wb.eff_llr[v] = blended;
                    }
                    run_serial_nms_leg(extra_iters, 0.85f);
                    wb.prev_post = wb.post;
                }
                if (post_samples > 0) {
                    const float inv_s = 1.0f / static_cast<float>(post_samples);
                    for (int v = 0; v < nv; ++v) wb.mean_post[v] = wb.sum_post[v] * inv_s;
                }
                int mcl3 = 0;
                if (run_s2a_uf_lsd(wb.mean_post, std::max(opts.osd_cs_cand, 128), cand_e, cand_c, mcl3)) {
                    if (!best_valid || cand_c < best_cost) {
                        best_valid = true;
                        best_cost = cand_c;
                        wb.best_e = std::move(cand_e);
                    }
                } else if (run_s2b_full(wb.mean_post, std::max(opts.osd_cs_cand, 128), cand_e, cand_c)) {
                    if (!best_valid || cand_c < best_cost) {
                        best_valid = true;
                        best_cost = cand_c;
                        wb.best_e = std::move(cand_e);
                    }
                }
            }
        }

        if (!best_valid) {
            if (run_s2b_full(wb.best_post, std::max(opts.osd_cs_cand, 96), cand_e, cand_c)) {
                best_valid = true;
                best_cost = cand_c;
                wb.best_e = std::move(cand_e);
            }
        }
        if (best_valid) ++wb.stat_s2_hits;
        else ++wb.stat_unsolved;
    }
    if (opts.stats) wb.stat_t_hard += std::chrono::duration<double>(Clock::now() - th).count();

    if (best_valid && opts.use_bnb) {
        if (run_s3_cluster_bnb(sp, target_syn, wb.best_post, opts.bnb_max_vars, wb.best_e, best_cost)) {
            ++wb.stat_s3_improved;
        }
    }
    return best_valid;
}


// ---------- Windowed Tesseract Local Exact-Cost Fallback (PX1 X2b) ----------
inline bool run_windowed_tesseract_pass(
    const SubProblem &sp,
    const SparseDem &dem,
    int n_obs,
    int now,
    const std::vector<uint8_t> &target_syn,
    const std::vector<int> &win_checks_in,
    const std::vector<float> &soft_post,
    const SolverOptions &opts,
    std::vector<uint8_t> &best_e,
    SolverWorkspace &wb
) {
    const int nc = sp.n_c;
    const int nv = sp.n_v;
    if (win_checks_in.empty() || nc <= 0 || nv <= 0) return false;
    std::vector<int> win_checks = win_checks_in;
    std::sort(win_checks.begin(), win_checks.end());
    win_checks.erase(std::unique(win_checks.begin(), win_checks.end()), win_checks.end());
    const int nw = static_cast<int>(win_checks.size());
    if (nw == 0 || nw > opts.hybrid_max_comp_dets) return false;

    std::vector<int> c_to_local(nc, -1);
    for (int i = 0; i < nw; ++i) c_to_local[win_checks[i]] = i;

    auto var_exact_cost = [&](int v) -> double {
        double p = std::min(std::max(sp.exact_probs[v], 1e-15), 1.0 - 1e-15);
        double c = std::log((1.0 - p) / p);
        if (c < 0.0) c = 0.0;
        if (opts.hybrid_quant_scale > 0.0) {
            c = std::round(c * opts.hybrid_quant_scale) / opts.hybrid_quant_scale;
        }
        return c;
    };

    // Partition variables: free iff all incident checks lie in W (and below conf_lock if set)
    std::vector<uint8_t> is_free(nv, 0);
    std::vector<int> free_vars;
    free_vars.reserve(static_cast<size_t>(nw) * 10);
    double cost_free_old = 0.0;
    for (int v = 0; v < nv; ++v) {
        size_t beg = sp.v_ptr[v], end = sp.v_ptr[v + 1];
        if (beg == end) continue;
        bool inside = true;
        for (size_t e = beg; e < end; ++e) {
            if (c_to_local[sp.v_checks[e]] < 0) { inside = false; break; }
        }
        if (!inside) continue;
        if (opts.hybrid_window_conf_lock > 0.0f &&
            static_cast<int>(soft_post.size()) == nv &&
            std::fabs(soft_post[v]) >= opts.hybrid_window_conf_lock) {
            continue;
        }
        is_free[v] = 1;
        free_vars.push_back(v);
        if (best_e[v]) cost_free_old += var_exact_cost(v);
    }
    if (free_vars.empty() || cost_free_old <= 1e-9) return false;

    // Residual target syndrome on W after applying fixed variables best_e[v] (v not in V_free)
    std::vector<uint8_t> res_syn(nw, 0);
    for (int i = 0; i < nw; ++i) res_syn[i] = target_syn[win_checks[i]];
    for (int v = 0; v < nv; ++v) {
        if (!is_free[v] && best_e[v]) {
            for (size_t e = sp.v_ptr[v]; e < sp.v_ptr[v + 1]; ++e) {
                int lc = c_to_local[sp.v_checks[e]];
                if (lc >= 0) res_syn[lc] ^= 1;
            }
        }
    }
    std::vector<int> lit_dets_w;
    lit_dets_w.reserve(64);
    for (int i = 0; i < nw; ++i) {
        if (res_syn[i]) lit_dets_w.push_back(i);
    }

    // Trivial zero-syndrome case: empty free assignment beats nonzero cost_free_old (removes stabilizer loop)
    if (lit_dets_w.empty()) {
        std::vector<uint8_t> cand_e = best_e;
        for (int v : free_vars) cand_e[v] = 0;
        // Independent full-component parity verify
        for (int c = 0; c < nc; ++c) {
            uint8_t p = target_syn[c];
            for (size_t vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1]; ++vp) {
                if (cand_e[sp.c_vars[vp]]) p ^= 1;
            }
            if (p != 0) return false;
        }
        best_e.swap(cand_e);
        ++wb.stat_hy_w_imp;
        return true;
    }

    // Build local TesseractCore on (W, V_free)
    std::vector<bootloops_tesseract::Mechanism> mechs;
    mechs.reserve(free_vars.size());
    for (int v : free_vars) {
        bootloops_tesseract::Mechanism m;
        m.probability = sp.exact_probs[v];
        m.orig_index = static_cast<size_t>(v);
        for (size_t e = sp.v_ptr[v]; e < sp.v_ptr[v + 1]; ++e) {
            m.detectors.push_back(c_to_local[sp.v_checks[e]]);
        }
        int gm = sp.global_mechs[v];
        const uint64_t *ow = &dem.obs_words[static_cast<size_t>(gm) * now];
        for (int k = 0; k < n_obs; ++k) {
            if ((ow[k >> 6] >> (k & 63)) & 1ULL) m.observables.push_back(k);
        }
        mechs.push_back(std::move(m));
    }

    bootloops_tesseract::TesseractCoreConfig tcfg;
    tcfg.det_beam = (opts.hybrid_window_beam > 0) ? opts.hybrid_window_beam : opts.hybrid_beam;
    tcfg.beam_climbing = true;
    tcfg.no_revisit_dets = true;
    tcfg.merge_errors = true;
    tcfg.pqlimit = (opts.hybrid_window_pqlimit > 0) ? opts.hybrid_window_pqlimit : opts.hybrid_pqlimit;
    tcfg.num_det_orders = static_cast<size_t>((opts.hybrid_window_orders > 0) ? opts.hybrid_window_orders : opts.hybrid_orders);
    tcfg.order_method = bootloops_tesseract::DetOrderMethod::IndexAlternating;
    tcfg.sparsify_errors = (opts.hybrid_sparsify_k > 0);
    tcfg.sparsify_base_degree = std::max(1, opts.hybrid_sparsify_k);
    tcfg.sparsify_reactivate_limit = -1;
    tcfg.cost_quant_scale = opts.hybrid_quant_scale;

    ++wb.stat_hy_w_calls;
    try {
        bootloops_tesseract::TesseractCore tc;
        tc.init(static_cast<size_t>(nw), static_cast<size_t>(n_obs), mechs, tcfg);
        auto res = tc.decode(lit_dets_w, cost_free_old);
        if (res.pruned_by_bound) ++wb.stat_hy_w_pruned;
        if (res.low_confidence || res.total_cost + 1e-9 >= cost_free_old) {
            ++wb.stat_hy_w_rej;
            return false;
        }
        std::vector<uint8_t> cand_e = best_e;
        for (int v : free_vars) cand_e[v] = 0;
        for (size_t ei : res.predicted_errors) {
            size_t ov = tc.error_to_orig[ei];
            if (ov < static_cast<size_t>(nv)) cand_e[ov] ^= 1;
        }
        // Independent full-component exact GF(2) parity & strict exact cost check
        for (int c = 0; c < nc; ++c) {
            uint8_t p = target_syn[c];
            for (size_t vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1]; ++vp) {
                if (cand_e[sp.c_vars[vp]]) p ^= 1;
            }
            if (p != 0) {
                ++wb.stat_hy_w_rej;
                return false;
            }
        }
        double old_tot = 0.0, new_tot = 0.0;
        for (int v = 0; v < nv; ++v) {
            if (best_e[v]) old_tot += var_exact_cost(v);
            if (cand_e[v]) new_tot += var_exact_cost(v);
        }
        if (new_tot + 1e-9 < old_tot) {
            best_e.swap(cand_e);
            ++wb.stat_hy_w_imp;
            return true;
        }
        ++wb.stat_hy_w_rej;
        return false;
    } catch (const std::bad_alloc &) {
        ++wb.stat_hy_oom;
        ++wb.stat_hy_w_rej;
        return false;
    }
}

inline bool run_windowed_tesseract_stage(
    const SubProblem &sp,
    const SparseDem &dem,
    int n_obs,
    int now,
    const std::vector<uint8_t> &target_syn,
    const SolverOptions &opts,
    SolverWorkspace &wb
) {
    const int nc = sp.n_c;
    const int nv = sp.n_v;
    const int cap_w = std::min({opts.hybrid_window, opts.hybrid_max_comp_dets, nc});
    if (cap_w <= 0) return false;

    auto t0 = opts.stats ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};

    // Build deterministic seed checks: unsatisfied BP checks first, else checks touched by
    // lowest-confidence active variables in best_e, else lit syndrome checks.
    std::vector<int> seeds = wb.last_unsat_checks;
    if (seeds.empty()) {
        std::vector<int> act_v;
        for (int v = 0; v < nv; ++v) if (wb.best_e[v]) act_v.push_back(v);
        if (!act_v.empty() && static_cast<int>(wb.best_post.size()) == nv) {
            std::sort(act_v.begin(), act_v.end(), [&](int a, int b) {
                float ma = std::fabs(wb.best_post[a]);
                float mb = std::fabs(wb.best_post[b]);
                if (ma != mb) return ma < mb;
                return a < b;
            });
            int take = std::min<int>(static_cast<int>(act_v.size()), 16);
            for (int i = 0; i < take; ++i) {
                int v = act_v[i];
                for (size_t e = sp.v_ptr[v]; e < sp.v_ptr[v + 1]; ++e) seeds.push_back(sp.v_checks[e]);
            }
        }
    }
    if (seeds.empty()) {
        for (int c = 0; c < nc; ++c) if (target_syn[c]) seeds.push_back(c);
    }
    if (seeds.empty()) return false;
    std::sort(seeds.begin(), seeds.end());
    seeds.erase(std::unique(seeds.begin(), seeds.end()), seeds.end());

    auto build_bfs_window = [&]() -> std::vector<int> {
        std::vector<uint8_t> vis(nc, 0);
        std::vector<int> q;
        q.reserve(cap_w);
        for (int c : seeds) {
            if (!vis[c] && static_cast<int>(q.size()) < cap_w) {
                vis[c] = 1;
                q.push_back(c);
            }
        }
        for (size_t head = 0; head < q.size() && static_cast<int>(q.size()) < cap_w; ++head) {
            int c = q[head];
            for (size_t vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1] && static_cast<int>(q.size()) < cap_w; ++vp) {
                int v = sp.c_vars[vp];
                for (size_t ep = sp.v_ptr[v]; ep < sp.v_ptr[v + 1] && static_cast<int>(q.size()) < cap_w; ++ep) {
                    int nb = sp.v_checks[ep];
                    if (!vis[nb]) {
                        vis[nb] = 1;
                        q.push_back(nb);
                    }
                }
            }
        }
        return q;
    };

    auto build_contig_window = [&]() -> std::vector<int> {
        int med = seeds[seeds.size() / 2];
        int lo = std::max(0, med - cap_w / 2);
        int hi = std::min(nc, lo + cap_w);
        lo = std::max(0, hi - cap_w);
        std::vector<int> w;
        w.reserve(hi - lo);
        for (int c = lo; c < hi; ++c) w.push_back(c);
        return w;
    };

    bool improved = false;
    if (opts.hybrid_window_mode == 0) {
        improved = run_windowed_tesseract_pass(
            sp, dem, n_obs, now, target_syn, build_bfs_window(), wb.best_post, opts, wb.best_e, wb);
    } else if (opts.hybrid_window_mode == 1) {
        improved = run_windowed_tesseract_pass(
            sp, dem, n_obs, now, target_syn, build_contig_window(), wb.best_post, opts, wb.best_e, wb);
    } else {
        improved = run_windowed_tesseract_pass(
            sp, dem, n_obs, now, target_syn, build_bfs_window(), wb.best_post, opts, wb.best_e, wb);
        if (!improved) {
            improved = run_windowed_tesseract_pass(
                sp, dem, n_obs, now, target_syn, build_contig_window(), wb.best_post, opts, wb.best_e, wb);
        }
    }
    if (opts.stats) wb.stat_t_hy_win += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return improved;
}

// ---------- Stdin Syndrome Parser ----------
inline void parse_syndrome_line(const std::string &line, int n_det, std::vector<int> &out_dets) {
    out_dets.clear();
    if (line.empty()) return;
    if (line.size() >= 2 && (line[0] == 's' || line[0] == 'S') && line[1] == ':') {
        size_t i = 2;
        const size_t n = line.size();
        while (i < n) {
            while (i < n && !std::isdigit(static_cast<unsigned char>(line[i]))) ++i;
            if (i >= n) break;
            int val = 0;
            while (i < n && std::isdigit(static_cast<unsigned char>(line[i]))) {
                val = val * 10 + (line[i] - '0');
                ++i;
            }
            if (val >= 0 && val < n_det) out_dets.push_back(val);
        }
        canonicalize_dets_toggle(out_dets, n_det);
        return;
    }
    if (line == "0") return;
    int n = static_cast<int>(line.size());
    int start_off = 0;
    if (n >= 2 && line[0] == '0' && (line[1] == 'x' || line[1] == 'X')) start_off = 2;
    int bit_base = 0;
    for (int pos = n; pos > start_off; pos -= 16) {
        int s = std::max(start_off, pos - 16);
        uint64_t v = 0;
        for (int k = s; k < pos; ++k) {
            char ch = line[k];
            uint64_t d = 0;
            if (ch >= '0' && ch <= '9') d = static_cast<uint64_t>(ch - '0');
            else if (ch >= 'a' && ch <= 'f') d = static_cast<uint64_t>(10 + ch - 'a');
            else if (ch >= 'A' && ch <= 'F') d = static_cast<uint64_t>(10 + ch - 'A');
            else continue;
            v = (v << 4) | d;
        }
        while (v) {
            int b = __builtin_ctzll(v);
            int idx = bit_base + b;
            if (idx >= 0 && idx < n_det) out_dets.push_back(idx);
            v &= (v - 1);
        }
        bit_base += 64;
    }
}


// ---------- Proofreader Verified-Proposal Stage (PV1, default OFF) ----------
inline bootloops_proofreader::ArbiterDem make_arbiter_dem_for_sp(
    const SubProblem &sp,
    const SparseDem &active_dem
) {
    bootloops_proofreader::ArbiterDem ad;
    ad.n_c = sp.n_c;
    ad.n_v = sp.n_v;
    ad.n_obs = active_dem.n_obs;
    ad.now = active_dem.n_obs_words;
    ad.v_ptr = sp.v_ptr;
    ad.v_checks = sp.v_checks;
    ad.w_int = sp.w_int;
    ad.obs_words.resize(static_cast<size_t>(sp.n_v) * static_cast<size_t>(ad.now), 0ULL);
    for (int v = 0; v < sp.n_v; ++v) {
        int gm = sp.global_mechs[v];
        const uint64_t *ow = &active_dem.obs_words[static_cast<size_t>(gm) * static_cast<size_t>(ad.now)];
        for (int w = 0; w < ad.now; ++w) {
            ad.obs_words[static_cast<size_t>(v) * static_cast<size_t>(ad.now) + static_cast<size_t>(w)] = ow[w];
        }
    }
    ad.validate_weights_or_throw();
    return ad;
}

inline SubProblem subproblem_from_reduced(const bootloops_proofreader::ReducedSystem &rs, const SubProblem &orig_sp) {
    SubProblem psp;
    psp.n_c = rs.n_c;
    psp.n_v = rs.n_v;
    psp.max_c_deg = rs.max_c_deg;
    psp.llrs.resize(static_cast<size_t>(rs.n_v));
    psp.w_int = rs.w_int;
    psp.exact_probs.resize(static_cast<size_t>(rs.n_v));
    for (int i = 0; i < rs.n_v; ++i) {
        int ov = rs.free_to_orig_v[static_cast<size_t>(i)];
        psp.llrs[static_cast<size_t>(i)] = orig_sp.llrs[static_cast<size_t>(ov)];
        double lv = static_cast<double>(psp.llrs[static_cast<size_t>(i)]);
        psp.exact_probs[static_cast<size_t>(i)] = 1.0 / (1.0 + std::exp(lv));
    }
    psp.v_ptr = rs.v_ptr;
    psp.v_checks = rs.v_checks;
    psp.c_ptr = rs.c_ptr;
    psp.c_vars = rs.c_vars;
    {
        bool uniq = true;
        std::vector<int> seen(static_cast<size_t>(psp.n_v), -1);
        for (int c = 0; c < psp.n_c && uniq; ++c) {
            for (size_t p = psp.c_ptr[c]; p < psp.c_ptr[c + 1]; ++p) {
                const int v = psp.c_vars[p];
                if (v < 0 || v >= psp.n_v || seen[v] == c) { uniq = false; break; }
                seen[v] = c;
            }
        }
        psp.c_rows_unique = uniq;
    }
    psp.global_dets.resize(static_cast<size_t>(rs.n_c));
    std::iota(psp.global_dets.begin(), psp.global_dets.end(), 0);
    psp.global_mechs = rs.free_to_orig_v;
    return psp;
}

inline bool run_window_tesseract_proposal(
    const SubProblem &sp,
    const SparseDem &active_dem,
    const std::vector<uint8_t> &target_syn,
    const std::vector<uint8_t> &c0_anchor,
    const std::vector<int> &seed_vars,
    const bootloops_proofreader::ProofreadConfig &pcfg,
    bool use_bfs,
    std::vector<uint8_t> &out_cand_e
) {
    auto ws = bootloops_proofreader::extract_anchored_window(
        sp, target_syn, c0_anchor, seed_vars, pcfg.window_dets);
    if (ws.interior_vars.empty() || ws.lit_local_checks.empty()) return false;

    const int nw_c = static_cast<int>(ws.win_checks.size());
    const int now = active_dem.n_obs_words;
    std::vector<bootloops_tesseract::Mechanism> mechs;
    mechs.reserve(ws.interior_vars.size());
    double cur_interior_cost = 0.0;
    for (size_t i = 0; i < ws.interior_vars.size(); ++i) {
        int ov = ws.interior_vars[i];
        int gm = sp.global_mechs[ov];
        bootloops_tesseract::Mechanism m;
        m.probability = active_dem.probs[gm];
        m.likelihood_cost = static_cast<double>(sp.llrs[ov]);
        m.orig_index = i;
        for (size_t ep = sp.v_ptr[ov]; ep < sp.v_ptr[ov + 1]; ++ep) {
            int lc = ws.check_to_local[sp.v_checks[ep]];
            if (lc >= 0) m.detectors.push_back(lc);
        }
        std::sort(m.detectors.begin(), m.detectors.end());
        const uint64_t *ow = &active_dem.obs_words[static_cast<size_t>(gm) * static_cast<size_t>(now)];
        for (int b = 0; b < active_dem.n_obs; ++b) {
            if ((ow[b >> 6] >> (b & 63)) & 1ULL) m.observables.push_back(b);
        }
        if (c0_anchor[ov]) cur_interior_cost += m.likelihood_cost;
        mechs.push_back(std::move(m));
    }

    bootloops_tesseract::TesseractCoreConfig tcfg;
    tcfg.det_beam = pcfg.window_beam;
    tcfg.pqlimit = pcfg.window_pqlimit;
    tcfg.num_det_orders = static_cast<size_t>(pcfg.window_orders);
    tcfg.order_method = use_bfs
        ? bootloops_tesseract::DetOrderMethod::BFS
        : bootloops_tesseract::DetOrderMethod::IndexAlternating;
    tcfg.beam_climbing = true;
    tcfg.no_revisit_dets = true;
    tcfg.merge_errors = true;
    tcfg.sparsify_errors = true;
    tcfg.sparsify_base_degree = 3;
    tcfg.sparsify_reactivate_limit = -1;

    try {
        bootloops_tesseract::TesseractCore tc;
        tc.init(static_cast<size_t>(nw_c), static_cast<size_t>(active_dem.n_obs), mechs, tcfg);
        auto res = tc.decode(ws.lit_local_checks, cur_interior_cost + 1e-6);
        if (res.low_confidence) return false;
        out_cand_e = c0_anchor;
        for (int ov : ws.interior_vars) out_cand_e[ov] = 0;
        for (size_t ei : res.predicted_errors) {
            size_t idx = tc.error_to_orig[ei];
            if (idx < ws.interior_vars.size()) {
                out_cand_e[ws.interior_vars[idx]] ^= 1;
            }
        }
        return true;
    } catch (const std::bad_alloc &) {
        return false;
    }
}

inline SolverOptions make_bposd_proposer_opts(const SolverOptions &opts) {
    SolverOptions bopts = opts;
    bopts.use_dmem = false;
    bopts.early_s2a = true;
    bopts.n_legs = 4;
    bopts.osd_cs_cand = std::max(opts.osd_cs_cand, 64);
    return bopts;
}

struct HybridCardHost {
    const SubProblem &sp;
    const SparseDem &active_dem;
    const bootloops_proofreader::ArbiterDem &arb_dem;
    const std::vector<uint8_t> &target_syn;
    const SolverOptions &opts;
    const bootloops_proofreader::ProofreadConfig &pcfg;
    SolverWorkspace tmp_wb;
    int *bposd_calls = nullptr;

    int global_mech(int lv) const { return sp.global_mechs[static_cast<size_t>(lv)]; }
    int local_var_of_global_mech(int gm) const {
        for (int v = 0; v < sp.n_v; ++v) if (sp.global_mechs[v] == gm) return v;
        return -1;
    }
    bool propose_bposd(std::vector<uint8_t> &out_e) {
        if (bposd_calls) ++*bposd_calls;
        const SolverOptions bopts = make_bposd_proposer_opts(opts);
        tmp_wb.track_features = false;
        if (!solve_component_telescope(sp, target_syn, bopts, tmp_wb)) return false;
        out_e = tmp_wb.best_e;
        return true;
    }
    bool propose_variant(std::vector<uint8_t> &out_e) {
        SolverOptions vopts = opts;
        vopts.early_s2a = false;
        vopts.dmem_parallel = false;
        vopts.n_legs = std::max(opts.n_legs, 24);
        vopts.s_stop = std::max(opts.s_stop, 4);
        tmp_wb.track_features = false;
        if (!solve_component_telescope(sp, target_syn, vopts, tmp_wb)) return false;
        out_e = tmp_wb.best_e;
        return true;
    }
    bool propose_vpin(const std::vector<int> &v1, const std::vector<int> &v0, std::vector<uint8_t> &out_e) {
        auto rs = bootloops_proofreader::build_pinned_system(
            sp, arb_dem.obs_words, arb_dem.now, target_syn, false, 0, 0, v1, v0);
        if (!rs.feasible) return false;
        SubProblem psp = subproblem_from_reduced(rs, sp);
        SolverOptions popts = opts;
        popts.n_legs = std::min(opts.n_legs, pcfg.vpin_legs);
        popts.early_s2a = true;
        tmp_wb.track_features = false;
        if (!solve_component_telescope(psp, rs.reduced_syn, popts, tmp_wb)) return false;
        out_e.assign(static_cast<size_t>(sp.n_v), 0);
        for (int ov : rs.forced_in_orig_v) out_e[ov] = 1;
        for (int j = 0; j < psp.n_v; ++j) if (tmp_wb.best_e[j]) out_e[rs.free_to_orig_v[j]] = 1;
        return true;
    }
    bool propose_opin(int o_bit, int o_target, std::vector<uint8_t> &out_e) {
        auto rs = bootloops_proofreader::build_pinned_system(
            sp, arb_dem.obs_words, arb_dem.now, target_syn, true, o_bit, o_target, {}, {});
        if (!rs.feasible) return false;
        SubProblem psp = subproblem_from_reduced(rs, sp);
        SolverOptions popts = opts;
        popts.n_legs = std::min(opts.n_legs, pcfg.opin_legs);
        popts.early_s2a = true;
        tmp_wb.track_features = false;
        if (!solve_component_telescope(psp, rs.reduced_syn, popts, tmp_wb)) return false;
        out_e.assign(static_cast<size_t>(sp.n_v), 0);
        for (int ov : rs.forced_in_orig_v) out_e[ov] = 1;
        for (int i = 0; i < psp.n_v; ++i) if (tmp_wb.best_e[i]) out_e[rs.free_to_orig_v[i]] = 1;
        return true;
    }
    bool propose_window(const std::vector<uint8_t> &anchor_e, const std::vector<int> &seed_vars, bool use_bfs, std::vector<uint8_t> &out_e) {
        return run_window_tesseract_proposal(sp, active_dem, target_syn, anchor_e, seed_vars, pcfg, use_bfs, out_e);
    }
    bool propose_tel(std::vector<uint8_t> &out_e) {
        SolverOptions tel_opts;
        tel_opts.seed = opts.seed;
        tel_opts.hybrid_enable = false;
        tel_opts.hybrid_window = 0;
        tel_opts.stats = false;
        tel_opts.tel_exact_compat = true;
        tmp_wb.track_features = false;
        if (!solve_component_telescope(sp, target_syn, tel_opts, tmp_wb)) return false;
        out_e = tmp_wb.best_e;
        return true;
    }
    bool propose_relay(bool force_serial, std::vector<uint8_t> &out_e) {
        (void)force_serial;
        SolverOptions ro;
        ro.seed = opts.seed;
        ro.s0_iters = 80;
        ro.bp_iters = std::max(1, pcfg.arb_relay_bp_iters);
        ro.n_legs = std::max(1, pcfg.arb_relay_n_legs);
        ro.s_stop = std::max(1, pcfg.arb_relay_s_stop);
        ro.alpha_nms = static_cast<float>(pcfg.arb_relay_alpha_milli) * 0.001f;
        ro.s1_damp = static_cast<float>(pcfg.arb_relay_s1_damp_milli) * 0.001f;
        ro.gamma0 = 0.10f;
        ro.gamma_min = -0.14f;
        ro.gamma_max = 0.76f;
        ro.use_dmem = true;
        ro.dmem_parallel = false;
        ro.early_s2a = (pcfg.arb_relay_early_s2a != 0);
        ro.s0_early = true;
        ro.osd_cs_cand = std::max(0, pcfg.arb_relay_osd_cand);
        ro.hybrid_enable = false;
        ro.hybrid_window = 0;
        ro.stats = false;
        tmp_wb.track_features = false;
        if (!solve_component_telescope(sp, target_syn, ro, tmp_wb)) return false;
        out_e = tmp_wb.best_e;
        return true;
    }
    bool propose_sf_flip(const std::vector<int> &flip_mechs, std::vector<uint8_t> &out_e) {
        auto s_prime = bootloops_proofreader::apply_syndrome_flip(sp, target_syn, flip_mechs);
        SolverOptions fopts = opts;
        fopts.s_stop = std::min(opts.s_stop, 4);
        fopts.n_legs = std::min(opts.n_legs, 16);
        tmp_wb.track_features = false;
        if (!solve_component_telescope(sp, s_prime, fopts, tmp_wb)) return false;
        out_e = bootloops_proofreader::repair_syndrome_flip(tmp_wb.best_e, flip_mechs);
        return true;
    }
};

// ---------- PP4 T5: Persistent Concurrent Multi-Proposer Worker Pool ----------
struct ProposerJob {
    int kind = 0; // 1=tel, 2=relay, 3=relay_serial
    const SubProblem *sp = nullptr;
    const std::vector<uint8_t> *target_syn = nullptr;
    SolverOptions opts;
    bootloops_proofreader::NamedProposal res;
};

inline SolverOptions make_tel_proposer_opts(uint64_t seed) {
    SolverOptions t;
    t.seed = seed;
    t.hybrid_enable = false;
    t.hybrid_window = 0;
    t.stats = false;
    t.tel_exact_compat = true;
    return t;
}

inline SolverOptions make_relay_proposer_opts(uint64_t seed, const bootloops_proofreader::ProofreadConfig &pcfg) {
    SolverOptions r;
    r.seed = seed;
    r.s0_iters = 80;
    r.bp_iters = std::max(1, pcfg.arb_relay_bp_iters);
    r.n_legs = std::max(1, pcfg.arb_relay_n_legs);
    r.s_stop = std::max(1, pcfg.arb_relay_s_stop);
    r.alpha_nms = static_cast<float>(pcfg.arb_relay_alpha_milli) * 0.001f;
    r.s1_damp = static_cast<float>(pcfg.arb_relay_s1_damp_milli) * 0.001f;
    r.gamma0 = 0.10f;
    r.gamma_min = -0.14f;
    r.gamma_max = 0.76f;
    r.use_dmem = true;
    r.dmem_parallel = false;
    r.early_s2a = (pcfg.arb_relay_early_s2a != 0);
    r.s0_early = true;
    r.osd_cs_cand = std::max(0, pcfg.arb_relay_osd_cand);
    r.hybrid_enable = false;
    r.hybrid_window = 0;
    r.stats = false;
    return r;
}

class ProposerWorkerPool {
public:
    explicit ProposerWorkerPool(size_t n_workers) {
        workers_.reserve(n_workers);
        jobs_.resize(n_workers);
        for (size_t i = 0; i < n_workers; ++i) {
            workers_.emplace_back([this, i]() { worker_loop(i); });
        }
    }
    ~ProposerWorkerPool() {
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
            ++gen_;
        }
        cv_start_.notify_all();
        for (auto &th : workers_) if (th.joinable()) th.join();
    }
    void dispatch(const std::vector<ProposerJob> &reqs) {
        std::lock_guard<std::mutex> lk(mu_);
        active_count_ = reqs.size();
        for (size_t i = 0; i < active_count_; ++i) {
            jobs_[i] = reqs[i];
            jobs_[i].res.kind = reqs[i].kind;
            jobs_[i].res.ok = false;
            jobs_[i].res.best_e.clear();
        }
        pending_ = active_count_;
        ++gen_;
        cv_start_.notify_all();
    }
    void wait(std::vector<bootloops_proofreader::NamedProposal> &out) {
        std::unique_lock<std::mutex> lk(mu_);
        cv_done_.wait(lk, [this]() { return pending_ == 0; });
        out.resize(active_count_);
        for (size_t i = 0; i < active_count_; ++i) out[i] = std::move(jobs_[i].res);
    }

private:
    void worker_loop(size_t idx) {
        SolverWorkspace local_wb;
        local_wb.track_features = false;
        uint64_t seen_gen = 0;
        for (;;) {
            ProposerJob jb;
            {
                std::unique_lock<std::mutex> lk(mu_);
                cv_start_.wait(lk, [this, seen_gen]() { return gen_ != seen_gen; });
                seen_gen = gen_;
                if (stop_) return;
                if (idx >= active_count_) continue;
                jb = jobs_[idx];
            }
            bool ok = false;
            try {
                ok = solve_component_telescope(*jb.sp, *jb.target_syn, jb.opts, local_wb);
            } catch (...) {
                ok = false;
            }
            {
                std::lock_guard<std::mutex> lk(mu_);
                jobs_[idx].res.kind = jb.kind;
                jobs_[idx].res.ok = ok;
                if (ok) jobs_[idx].res.best_e = local_wb.best_e;
                else jobs_[idx].res.best_e.clear();
                if (--pending_ == 0) cv_done_.notify_one();
            }
        }
    }
    std::vector<std::thread> workers_;
    std::vector<ProposerJob> jobs_;
    std::mutex mu_;
    std::condition_variable cv_start_;
    std::condition_variable cv_done_;
    uint64_t gen_ = 0;
    size_t active_count_ = 0;
    size_t pending_ = 0;
    bool stop_ = false;
};

inline bootloops_proofreader::ShotFeatures extract_full_shot_features(
    const SubProblem &sp,
    const std::vector<uint8_t> &target_syn,
    const std::vector<uint8_t> &c0,
    const bootloops_proofreader::ExactArbiter &arb0,
    const SolverWorkspace &wb,
    bool base_solved
) {
    bootloops_proofreader::ShotFeatures sf;
    int fired = 0, f_e = 0, f_m = 0, f_l = 0;
    const int t1 = sp.n_c / 3;
    const int t2 = (2 * sp.n_c) / 3;
    for (int c = 0; c < sp.n_c; ++c) {
        if (target_syn[c]) {
            ++fired;
            if (c < t1) ++f_e;
            else if (c < t2) ++f_m;
            else ++f_l;
        }
    }
    int c0_wt = 0;
    for (int v = 0; v < sp.n_v; ++v) if (c0[v]) ++c0_wt;

    std::vector<int64_t> lc = wb.feat_leg_costs;
    std::sort(lc.begin(), lc.end());
    lc.erase(std::unique(lc.begin(), lc.end()), lc.end());

    int n_dis = 0;
    if (wb.feat_n_valid_legs > 1 && static_cast<int>(wb.feat_leg_votes.size()) == sp.n_v) {
        for (int v = 0; v < sp.n_v; ++v) {
            int k = wb.feat_leg_votes[v];
            if (k > 0 && k < wb.feat_n_valid_legs) ++n_dis;
        }
    }
    int64_t c0_cost = arb0.best_valid() ? arb0.best_cost() : -1;
    sf.f[0] = (base_solved && wb.feat_stage_id == 8) ? (wb.last_bp_conv ? 3 : 5) : wb.feat_stage_id;
    sf.f[1] = wb.feat_s0_valid ? 1 : 0;
    sf.f[2] = wb.last_bp_conv ? 1 : 0;
    sf.f[3] = wb.feat_s3_improved ? 1 : 0;
    sf.f[4] = wb.feat_n_valid_legs;
    sf.f[5] = wb.feat_n_legs_run;
    sf.f[6] = wb.feat_max_cl0;
    sf.f[7] = wb.feat_min_unsat;
    sf.f[8] = fired;
    sf.f[9] = c0_wt;
    sf.f[10] = (c0_cost >= 0) ? (c0_cost / 1000) : -1;
    sf.f[11] = c0_wt - (fired / 3);
    sf.f[12] = static_cast<int64_t>(lc.size());
    sf.f[13] = (lc.size() >= 2) ? ((lc[1] - lc[0]) / 1000) : -1;
    sf.f[14] = (!lc.empty() && c0_cost >= 0) ? ((lc[0] - c0_cost) / 1000) : 0;
    sf.f[15] = n_dis;
    sf.f[16] = f_e;
    sf.f[17] = f_m;
    sf.f[18] = f_l;
    sf.f[19] = (arb0.best_valid() && !arb0.best_obs().empty()) ? static_cast<int64_t>(arb0.best_obs()[0] & 1ULL) : 0;
    return sf;
}

inline void run_proofreader_stage(
    const SubProblem &sp,
    const SparseDem &active_dem,
    const bootloops_proofreader::ArbiterDem &arb_dem,
    const std::vector<uint8_t> &target_syn,
    const SolverOptions &opts,
    const bootloops_proofreader::ProofreadConfig &pcfg,
    SolverWorkspace &wb,
    bool &solved,
    bootloops_proofreader::ProofreadStats &pstats,
    const bootloops_proofreader::LoadedIntTreeSet *model_set = nullptr,
    std::ofstream *cost_log = nullptr,
    std::ofstream *feature_log = nullptr,
    uint64_t shot_idx = 0,
    size_t comp_idx = 0,
    bool use_proj = false,
    bool has_plant = false,
    const std::vector<int> *plant_gm = nullptr,
    std::vector<int> *out_tel_gm = nullptr,
    std::vector<int> *out_base_gm = nullptr,
    const std::vector<bootloops_proofreader::NamedProposal> *precomputed_props = nullptr,
    int *bposd_calls = nullptr,
    const std::vector<uint8_t> *two_pass_proposal = nullptr
) {
    bootloops_proofreader::BaseShotState base;
    base.c0 = wb.best_e;
    base.converged = solved;
    base.has_iter0_wt = wb.has_iter0_wt;
    base.iter0_wt = wb.iter0_wt;

    bootloops_proofreader::ExactArbiter arb0(arb_dem);
    arb0.reset(target_syn, base.c0, base.converged);
    base.features = extract_full_shot_features(sp, target_syn, base.c0, arb0, wb, base.converged);

    int k_top = std::min(std::max({pcfg.vpin_m, pcfg.sf.stage1_pool, pcfg.sf.stage2_pool, 16}), sp.n_v);
    base.rank_absz.resize(static_cast<size_t>(sp.n_v));
    std::iota(base.rank_absz.begin(), base.rank_absz.end(), 0);
    std::partial_sort(base.rank_absz.begin(), base.rank_absz.begin() + k_top, base.rank_absz.end(), [&](int a, int b) {
        float aa = std::fabs(wb.best_post[a]), bb = std::fabs(wb.best_post[b]);
        return (aa != bb) ? (aa < bb) : (a < b);
    });
    base.rank_absz.resize(static_cast<size_t>(k_top));
    const std::vector<float> &sf_src = (wb.post_iter0.size() == static_cast<size_t>(sp.n_v)) ? wb.post_iter0 : wb.best_post;
    base.rank_sf_absz.resize(static_cast<size_t>(sp.n_v));
    std::iota(base.rank_sf_absz.begin(), base.rank_sf_absz.end(), 0);
    std::partial_sort(base.rank_sf_absz.begin(), base.rank_sf_absz.begin() + k_top, base.rank_sf_absz.end(), [&](int a, int b) {
        float aa = std::fabs(sf_src[a]), bb = std::fabs(sf_src[b]);
        return (aa != bb) ? (aa < bb) : (a < b);
    });
    base.rank_sf_absz.resize(static_cast<size_t>(k_top));

    if (static_cast<int>(wb.flip_counts.size()) == sp.n_v) {
        base.rank_flip.resize(static_cast<size_t>(sp.n_v));
        std::iota(base.rank_flip.begin(), base.rank_flip.end(), 0);
        std::partial_sort(base.rank_flip.begin(), base.rank_flip.begin() + k_top, base.rank_flip.end(), [&](int a, int b) {
            int fa = wb.flip_counts[a], fb = wb.flip_counts[b];
            return (fa != fb) ? (fa > fb) : (a < b);
        });
        base.rank_flip.resize(static_cast<size_t>(k_top));
    }

    HybridCardHost host{sp, active_dem, arb_dem, target_syn, opts, pcfg, {}, bposd_calls};
    auto out = bootloops_proofreader::run_proofreader_session(
        host, arb_dem, target_syn, base, pcfg, pstats, model_set,
        cost_log, feature_log, shot_idx, comp_idx, use_proj,
        has_plant, plant_gm, out_tel_gm, out_base_gm, precomputed_props, two_pass_proposal);
    solved = out.best_valid; // C5 ERR-5: never leave solved=true on invalid c0
    if (out.best_valid) {
        wb.best_e = std::move(out.best_e);
    }
}

#include "px1_batch_soa.hpp"
#include "px1_two_pass.hpp"
#include "pbp3.hpp"

} // namespace

static int hybrid_main(int argc, const char *const *argv, Pbp3FrontierCallback frontier) {
    try {
        px1_simd::assert_no_fp_contraction();
#ifdef BOOTLOOPS_PX1_VECTOR_ACTIVE
        px1_avx2::backend_label.store(px1_simd::active_isa_name(), std::memory_order_relaxed);
        px1_avx2::Report vector_report;
#endif
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        if (argc < 2 || std::strcmp(argv[1], "-h") == 0 || std::strcmp(argv[1], "--help") == 0) {
            std::cerr
                << "Usage: hybrid_card_decoder DEM.json < syndromes.txt\n"
                << "Presets (UHR_TELE_PRESET): dmem_relay_px1 (default), dmem_relay_px1_two_pass, pbp3, pbp3_research, pbp3_bounded (opt-in)\n"
                << "  pbp3_bounded (OFF by default; explicit opt-in only):\n"
                << "    - Distinct decoder object from frozen pbp3 and output-identical Track A; NEVER mix shards.\n"
                << "    - Validated on BB288 (0 regressions in 6.0M pairs; 95% upper bound on added regressions 4.99e-7).\n"
                << "    - NOT valid for PP576 certification (harm indicated: 9 failures vs 3 in 1.0M PPM_X pairs; p1=0.0352, p2=0.0703).\n"
                << "    - Refused for models above validated BB288 envelope (nd<=32768, no<=64, nm<=1500000) unless\n"
                << "      UHR_PBP3_BOUNDED_ALLOW_UNVALIDATED=1 is set explicitly for exploration.\n";
            return (argc >= 2) ? 0 : 2;
        }

        const auto t_start = std::chrono::steady_clock::now();
        SolverOptions opts = SolverOptions::from_env();
        const bool rg_timing = env_int("UHR_RG_TIMING",0) == 1;
        const char *preset = std::getenv("UHR_TELE_PRESET");
        const bool use_bounded_two_pass = preset && std::strcmp(preset, "pbp3_bounded") == 0;
        const bool use_cached_two_pass = use_bounded_two_pass ||
            (preset && std::strcmp(preset, "pbp3") == 0);
        const bool use_two_pass = use_cached_two_pass ||
            (preset && std::strcmp(preset, "dmem_relay_px1_two_pass") == 0);
        const bool use_pbp3 = preset && std::strcmp(preset, "pbp3_research") == 0;
        const auto pbp3_options = use_pbp3 ? Pbp3Options::from_env() : Pbp3Options{};
        const bool use_pbp3_two_pass = use_pbp3 && pbp3_options.tier1;
        const auto pr_cfg = bootloops_proofreader::ProofreadConfig::from_env();
        const bool use_arb_two_pass = pr_cfg.prop_px1_two_pass;
        if (use_arb_two_pass && (!pr_cfg.enable || pr_cfg.arm != "ARB_MULTI" || pr_cfg.no_arbiter ||
                                 use_two_pass || use_pbp3 || opts.hybrid_enable || opts.hybrid_window))
            throw std::runtime_error("B4_CONFIG_UNSUPPORTED: px1_two_pass requires ARB_MULTI with its arbiter enabled and the outer hybrid and window stages disabled");
        const char *ranger_env_early = std::getenv("UHR_RANGER_TRACE");
        const bool ranger_trace_early = ranger_env_early && std::string(ranger_env_early) == "1";
        // EQ-1 Licensed Alternative Form (X0 Witnesses 1A & 1B): defer stock graph only when
        // pure two-pass mode reads a regular rewindable DEM file with stats/proofreader/ranger off.
        const bool lazy_stock = use_two_pass && !use_pbp3 && !use_arb_two_pass &&
                                !opts.stats && !pr_cfg.enable && !ranger_trace_early &&
                                is_regular_file_path(argv[1]);
        std::vector<RawMechRec> original;
        RawMechStore raw_csr;
        MechStore raw_ms = load_dem_streaming(argv[1],
            (use_pbp3_two_pass || use_arb_two_pass || (use_two_pass && !lazy_stock)) ? &original : nullptr,
            use_pbp3_two_pass || use_arb_two_pass,
            lazy_stock ? &raw_csr : nullptr,
            lazy_stock,
            lazy_stock);
        if (use_bounded_two_pass && env_int("UHR_PBP3_BOUNDED_ALLOW_UNVALIDATED", 0) != 1) {
            const size_t raw_nm = lazy_stock ? raw_csr.n_mechs
                : (!original.empty() ? original.size() : raw_ms.probs.size());
            constexpr int kMaxValidatedDets = 32768;
            constexpr int kMaxValidatedObs = 64;
            constexpr size_t kMaxValidatedMechs = 1500000;
            if (raw_ms.n_det > kMaxValidatedDets || raw_ms.n_obs > kMaxValidatedObs ||
                raw_nm > kMaxValidatedMechs) {
                std::cerr
                    << "ERROR: PBP3_BOUNDED_SIZE_REFUSED: model (nd=" << raw_ms.n_det
                    << ", no=" << raw_ms.n_obs << ", nm=" << raw_nm
                    << ") exceeds validated BB288 envelope (nd<=" << kMaxValidatedDets
                    << ", no<=" << kMaxValidatedObs << ", nm<=" << kMaxValidatedMechs
                    << "). pbp3_bounded is a distinct decoder object (never mix with frozen or Track A shards), "
                    << "validated on BB288 (0 regressions in 6.0M pairs; upper bound 4.99e-7), and NOT valid for "
                    << "PP576 certification (harm indicated: 9 failures vs 3 in 1.0M PPM_X pairs). "
                    << "Set UHR_PBP3_BOUNDED_ALLOW_UNVALIDATED=1 explicitly for exploration.\n";
                return 2;
            }
        }
        std::unique_ptr<TwoPassPx1> two_pass;
        std::unique_ptr<Pbp3> pbp3;
        if (use_pbp3) {
            try {
                pbp3 = std::make_unique<Pbp3>(pbp3_options, std::move(original), raw_ms.n_det,
                                              raw_ms.n_obs, opts, frontier);
            } catch (const TwoPassSectorError &error) {
                std::cerr << "ERROR: PBP3_SECTOR_UNSUPPORTED: " << error.what() << '\n';
                return frontier ? 3 : 1;
            }
        }
        const bool pbp3_collect = pbp3 && pbp3->track_corrections();
        const bool pbp3_classes = pbp3 && pbp3->track_classes();
        if (use_two_pass) {
            if (lazy_stock) {
                two_pass = std::make_unique<TwoPassPx1>(raw_csr, raw_ms.n_det, raw_ms.n_obs, opts);
                raw_csr.clear_and_release();
            } else {
                two_pass = std::make_unique<TwoPassPx1>(original, raw_ms.n_det, raw_ms.n_obs, opts);
                std::vector<RawMechRec>().swap(original);
            }
        }
        const int n_det = raw_ms.n_det;
        const int n_obs = raw_ms.n_obs;
        const int now = raw_ms.n_obs_words;

        std::vector<uint8_t> dense_row;
        int dropped_rows = 0;
        SparseDem filtered;
        bool use_mwpm = false;
        MwpmGraph mwpm_graph;
        SparseDem proj_dem;
        std::vector<int> proj_det_map;
        std::vector<int> orig_to_proj;
        bool use_proj = false;
        std::vector<SubProblem> components;
        std::vector<SubProblem> unproj_components;
        bool has_unproj_backup = false;
        const SparseDem *active_dem = &filtered;
        bool stock_ready = false;

        auto build_stock_structures = [&]() {
            if (stock_ready) return;
            if (lazy_stock) {
                // Witness 1A repair: preserve full obs width even in deferred_mode.
                raw_ms = load_dem_streaming(argv[1], nullptr, false, nullptr, false, true);
            }
            filtered = build_filtered_dem(raw_ms, opts.dense_row_limit, dense_row, dropped_rows);
            std::vector<double>().swap(raw_ms.probs);
            use_mwpm = (filtered.max_mech_deg <= 2 && filtered.n_mechs > 0);
            orig_to_proj.assign(n_det, -1);
            active_dem = &filtered;
            if (use_mwpm) {
                mwpm_graph = build_pure_mwpm_graph(filtered, rg_timing || pbp3_collect);
                if (!rg_timing && !pbp3_collect) filtered = SparseDem{};
            } else {
                if (opts.use_proj && build_projected_dem(filtered, proj_dem, proj_det_map)) {
                    use_proj = true;
                    active_dem = &proj_dem;
                    for (size_t i = 0; i < proj_det_map.size(); ++i) {
                        orig_to_proj[proj_det_map[i]] = static_cast<int>(i);
                    }
                    if (opts.hybrid_enable && filtered.n_dets <= opts.hybrid_max_comp_dets) {
                        unproj_components = build_connected_components(filtered);
                        has_unproj_backup = !unproj_components.empty();
                    } else {
                        filtered = SparseDem{};
                    }
                }
                components = build_connected_components(*active_dem);
            }
            stock_ready = true;
        };

        if (!lazy_stock) {
            build_stock_structures();
        }

        std::vector<int> retained_det_map;
        if (pbp3_collect && !use_proj && dropped_rows > 0) {
            retained_det_map.resize(n_det);
            for (int d = 0; d < n_det; ++d) retained_det_map[d] = dense_row[d] ? -1 : d;
        }

        SolverOptions arb_two_pass_opts;
        std::unique_ptr<TwoPassPx1> arb_two_pass;
        std::unique_ptr<TwoPassArbiterLift> arb_two_pass_lift;
        if (use_arb_two_pass) {
            if (dropped_rows || use_mwpm)
                throw std::runtime_error("B4_MODEL_UNSUPPORTED: px1_two_pass requires a component arbiter without dense-row filtering");
            arb_two_pass_opts.set_px1_defaults();
            try {
                arb_two_pass = std::make_unique<TwoPassPx1>(original, n_det, n_obs, arb_two_pass_opts);
            } catch (const TwoPassSectorError &error) {
                throw std::runtime_error(std::string("B4_SECTOR_UNSUPPORTED: ") + error.what());
            }
            arb_two_pass_lift = std::make_unique<TwoPassArbiterLift>(
                *arb_two_pass, original, *active_dem, orig_to_proj, use_proj);
            std::vector<RawMechRec>().swap(original);
        }

        const auto t_loaded = std::chrono::steady_clock::now();
        if (opts.stats) {
            double load_s = std::chrono::duration<double>(t_loaded - t_start).count();
            std::cerr << "TELE_LOAD s=" << load_s
                      << " n_det=" << n_det << " n_obs=" << n_obs
                      << " w1_entries=" << raw_ms.n_entries
                      << " dropped_dense=" << dropped_rows
                      << " mode=" << (use_mwpm ? "mwpm" : "telescope")
                      << " proj=" << (use_proj ? 1 : 0);
            if (!use_mwpm) {
                std::cerr << " active_nd=" << active_dem->n_dets
                          << " active_nm=" << active_dem->n_mechs
                          << " n_comp=" << components.size();
                if (!components.empty()) {
                    int max_c = 0, max_v = 0;
                    for (const auto &sp : components) {
                        max_c = std::max(max_c, sp.n_c);
                        max_v = std::max(max_v, sp.n_v);
                    }
                    std::cerr << " max_comp=" << max_c << "x" << max_v;
                }
            }
            std::cerr << "\n";
        }

        std::vector<std::unique_ptr<bootloops_tesseract::TesseractCore>> ts_cores((has_unproj_backup ? unproj_components : components).size());
        auto get_or_init_ts = [&](size_t ci) -> bootloops_tesseract::TesseractCore & {
            const std::vector<SubProblem> &ts_comps = has_unproj_backup ? unproj_components : components;
            const SparseDem *ts_dem = has_unproj_backup ? &filtered : active_dem;
            if (!ts_cores[ci]) {
                const SubProblem &sp = ts_comps[ci];
                auto tc = std::make_unique<bootloops_tesseract::TesseractCore>();
                std::vector<bootloops_tesseract::Mechanism> mechs;
                mechs.reserve(sp.n_v);
                for (int v = 0; v < sp.n_v; ++v) {
                    bootloops_tesseract::Mechanism m;
                    m.probability = sp.exact_probs[v];
                    m.orig_index = static_cast<size_t>(v);
                    for (size_t cp = sp.v_ptr[v]; cp < sp.v_ptr[v + 1]; ++cp) {
                        m.detectors.push_back(sp.v_checks[cp]);
                    }
                    int gm = sp.global_mechs[v];
                    const uint64_t *ow = &ts_dem->obs_words[static_cast<size_t>(gm) * now];
                    for (int k = 0; k < n_obs; ++k) {
                        if ((ow[k >> 6] >> (k & 63)) & 1ULL) m.observables.push_back(k);
                    }
                    mechs.push_back(std::move(m));
                }
                bootloops_tesseract::TesseractCoreConfig tcfg;
                tcfg.det_beam = opts.hybrid_beam;
                tcfg.beam_climbing = true;
                tcfg.no_revisit_dets = true;
                tcfg.merge_errors = true;
                tcfg.pqlimit = opts.hybrid_pqlimit;
                tcfg.num_det_orders = static_cast<size_t>(opts.hybrid_orders);
                bool use_bfs = (opts.hybrid_order_mode == 2) || (opts.hybrid_order_mode == 0 && sp.n_c > 12000);
                tcfg.order_method = use_bfs ? bootloops_tesseract::DetOrderMethod::BFS : bootloops_tesseract::DetOrderMethod::IndexAlternating;
                tcfg.sparsify_errors = (opts.hybrid_sparsify_k > 0);
                tcfg.sparsify_base_degree = std::max(1, opts.hybrid_sparsify_k);
                tcfg.sparsify_reactivate_limit = -1;
                tcfg.cost_quant_scale = opts.hybrid_quant_scale;
                tc->init(static_cast<size_t>(sp.n_c), static_cast<size_t>(n_obs), mechs, tcfg);
                ts_cores[ci] = std::move(tc);
            }
            return *ts_cores[ci];
        };

        auto exact_cost_of = [&](const SubProblem &sp, const std::vector<uint8_t> &e) -> double {
            double tot = 0.0;
            for (int v = 0; v < sp.n_v; ++v) {
                if (e[v]) {
                    double p = std::min(std::max(sp.exact_probs[v], 1e-15), 1.0 - 1e-15);
                    double c = std::log((1.0 - p) / p);
                    if (c < 0.0) c = 0.0;
                    if (opts.hybrid_quant_scale > 0.0) {
                        c = std::round(c * opts.hybrid_quant_scale) / opts.hybrid_quant_scale;
                    }
                    tot += c;
                }
            }
            return tot;
        };

        if (pbp3 && pr_cfg.enable) throw std::runtime_error("PBP3 requires Proofreader off");
        if (two_pass && pr_cfg.enable) throw std::runtime_error("two-pass requires Proofreader off");
        bootloops_proofreader::ProofreadStats pr_stats;
        bootloops_proofreader::LoadedIntTreeSet pr_model_set;
        const bootloops_proofreader::LoadedIntTreeSet *pr_model_ptr = nullptr;
        std::ofstream pr_cost_log;
        std::ofstream pr_feat_log;
        std::ofstream dump_corr_log;
        std::ofstream dump_tel_log;
        std::ofstream dump_base_log;
        std::ifstream plant_in;
        if (const char *dcp = std::getenv("UHR_DUMP_CORR_PATH")) {
            if (*dcp && pbp3) throw std::runtime_error("PBP3 correction witnesses require UHR_PBP3_TRACE_PATH");
            if (*dcp && two_pass) throw std::runtime_error("two-pass output is a sector prediction; no full-DEM correction dump");
            if (*dcp) dump_corr_log.open(dcp, std::ios::out | std::ios::trunc);
        }
        if (pr_cfg.enable) {
            if (!pr_cfg.model_file_path.empty()) {
                pr_model_set = bootloops_proofreader::load_int_tree_json_file(pr_cfg.model_file_path);
                pr_model_ptr = &pr_model_set;
            }
            if (const char *clp = std::getenv("UHR_PROOFREAD_COST_LOG")) {
                if (*clp) pr_cost_log.open(clp, std::ios::out | std::ios::trunc);
            }
            if (!pr_cfg.feature_log_path.empty()) pr_feat_log.open(pr_cfg.feature_log_path, std::ios::out | std::ios::trunc);
            if (!pr_cfg.dump_tel_corr_path.empty()) dump_tel_log.open(pr_cfg.dump_tel_corr_path, std::ios::out | std::ios::trunc);
            if (!pr_cfg.dump_base_corr_path.empty()) dump_base_log.open(pr_cfg.dump_base_corr_path, std::ios::out | std::ios::trunc);
            if (!pr_cfg.plant_corr_path.empty()) {
                plant_in.open(pr_cfg.plant_corr_path);
                if (!plant_in.is_open()) throw std::runtime_error("Cannot open UHR_PROOFREAD_PLANT_CORR");
            }
        }
        auto write_gm_line = [](std::ofstream &os, std::vector<int> &gms) {
            if (!os.is_open()) return;
            if (gms.empty()) { os << "-\n"; return; }
            std::sort(gms.begin(), gms.end());
            for (size_t i = 0; i < gms.size(); ++i) { if (i) os << ","; os << gms[i]; }
            os << "\n";
        };
        std::vector<bootloops_proofreader::ArbiterDem> pr_arb_dems;
        if (pr_cfg.enable && !use_mwpm) {
            pr_arb_dems.reserve(components.size());
            for (const auto &sp : components) {
                pr_arb_dems.push_back(make_arbiter_dem_for_sp(sp, *active_dem));
            }
        }
        const bool pr_is_arb = pr_cfg.enable && (pr_cfg.arm == "ARB_TEL" || pr_cfg.arm == "ARB_MULTI");
        std::vector<int> extra_prop_kinds;
        if (pr_is_arb) {
            if (pr_cfg.prop_tel && !pr_cfg.withhold_tel) extra_prop_kinds.push_back(1);
            if (pr_cfg.prop_relay) extra_prop_kinds.push_back(2);
            if (pr_cfg.prop_relay_serial) extra_prop_kinds.push_back(3);
        }
        std::unique_ptr<ProposerWorkerPool> prop_pool;
        if (pr_is_arb && pr_cfg.concurrent && !extra_prop_kinds.empty()) {
            prop_pool = std::make_unique<ProposerWorkerPool>(extra_prop_kinds.size());
        }
        SolverWorkspace wb;
        const char *ranger_env = std::getenv("UHR_RANGER_TRACE");
        const bool ranger_trace = ranger_env && std::string(ranger_env) == "1";
        if (ranger_env && *ranger_env && std::string(ranger_env) != "0" && !ranger_trace)
            throw std::runtime_error("UHR_RANGER_TRACE must be 0 or 1");
        if (ranger_trace && (pr_cfg.enable || now != 1 || !std::getenv("UHR_TELE_PRESET") ||
                std::string(std::getenv("UHR_TELE_PRESET")) != "dmem_relay_px1"))
            throw std::runtime_error("Ranger trace requires PX1, Proofreader off, and one observable word");
        wb.ranger_trace = ranger_trace;
        wb.track_features = pr_cfg.enable || ranger_trace;
        wb.syn_mask.assign((!stock_ready || use_mwpm) ? 0 : active_dem->n_dets, 0);
        std::vector<uint8_t> unproj_syn_mask((stock_ready && has_unproj_backup) ? filtered.n_dets : 0, 0);
        std::vector<uint64_t> unproj_obs(now, 0ULL);
        std::vector<int> syn_dets;
        syn_dets.reserve(256);
        std::vector<int> active_defs;
        active_defs.reserve(256);
        std::vector<uint64_t> obs_out(now, 0ULL);

        if (rg_timing) std::cerr << "RG_INIT ns=" << std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - t_start).count() << '\n';

        // DS1 A2: Cross-shot batched SoA loop is opt-in on all architectures (default OFF).
        // On x86_64, intra-row AVX2/AVX-512 A3 keeps L3 working set 8x smaller with 0% lane
        // synchronization waste. On ARM64, UHR_PBP3_BATCH=1 accelerates typical PPM_X batches
        // (~1.3-1.7x) but re-solves non-converged extreme tail shots from scratch, regressing
        // worst-case tail latency; keeping default OFF guarantees no tail regression on any host.
        const int default_batch_pbp3 = 0;
        const bool enable_batch_pbp3 = two_pass && use_cached_two_pass && !opts.track_b_bounded && !opts.stats &&
            !pr_cfg.enable && !ranger_trace && !pbp3 && !plant_in.is_open() &&
            !dump_corr_log.is_open() && !dump_tel_log.is_open() && !dump_base_log.is_open() &&
            opts.use_dmem && !opts.dmem_parallel && !opts.early_s2a && opts.s0_early &&
            opts.n_legs > 1 && env_int("UHR_PBP3_BATCH", default_batch_pbp3) != 0 && px1_simd::max_soa_width() >= 4;
        const size_t batch_chunk_max = static_cast<size_t>(std::max(1, env_int("UHR_PBP3_BATCH_MAX", 64)));
        if (enable_batch_pbp3) {
            std::vector<std::vector<int>> batch_syns;
            batch_syns.reserve(batch_chunk_max);
            std::string bline;
            auto run_stock_fallback_one = [&](const std::vector<int> &sd, RGShot &rg_fb) {
                if (!stock_ready) {
                    build_stock_structures();
                    wb.syn_mask.assign(use_mwpm ? 0 : active_dem->n_dets, 0);
                    unproj_syn_mask.assign(has_unproj_backup ? filtered.n_dets : 0, 0);
                    ts_cores.resize((has_unproj_backup ? unproj_components : components).size());
                }
                if (sd.empty()) { std::cout << "0\n"; return; }
                uint64_t h64 = hash_ints(sd.data(), sd.size());
                int hit = raw_ms.find_mech(sd.data(), sd.size(), h64);
                if (hit >= 0) {
                    const uint64_t *ow = &raw_ms.obs_words[static_cast<size_t>(hit) * now];
                    std::cout << format_hex_obs(ow, now) << '\n';
                    return;
                }
                if (use_mwpm) {
                    active_defs.clear();
                    for (int d : sd) if (!dense_row[d]) active_defs.push_back(d);
                    if (active_defs.empty()) { std::cout << "0\n"; return; }
                    std::vector<int> gm_tmp;
                    decode_shot_mwpm(mwpm_graph, active_defs, wb, obs_out, rg_timing ? &gm_tmp : nullptr);
                    if (rg_timing) {
                        std::vector<uint8_t> syn(n_det);
                        for (int d : active_defs) syn[d] = 1;
                        rg_fb.target_invalid = !valid_correction(filtered, gm_tmp, std::move(syn), obs_out);
                    }
                    mask_obs_words(obs_out.data(), n_obs, now);
                    std::cout << format_hex_obs(obs_out.data(), now) << '\n';
                    return;
                }
                std::fill(obs_out.begin(), obs_out.end(), 0ULL);
                bool any_lit = false;
                if (use_proj) {
                    for (int d : sd) {
                        if (dense_row[d]) continue;
                        int pd = orig_to_proj[d];
                        if (pd >= 0) { wb.syn_mask[pd] = 1; any_lit = true; }
                    }
                } else {
                    for (int d : sd) {
                        if (dense_row[d]) continue;
                        wb.syn_mask[d] = 1;
                        any_lit = true;
                    }
                }
                if (any_lit) {
                    std::vector<int> shot_final_gm;
                    for (size_t ci = 0; ci < components.size(); ++ci) {
                        const auto &sp = components[ci];
                        wb.local_syn.resize(sp.n_c);
                        bool sp_any = false;
                        for (int c = 0; c < sp.n_c; ++c) {
                            uint8_t b = wb.syn_mask[sp.global_dets[c]];
                            wb.local_syn[c] = b;
                            if (b) sp_any = true;
                        }
                        if (!sp_any) continue;
                        bool solved = solve_component_telescope(sp, wb.local_syn, opts, wb);
                        if (solved && opts.hybrid_window > 0 && px1_window_trigger(opts, wb)) {
                            ++rg_fb.window_stage;
                            run_windowed_tesseract_stage(sp, *active_dem, n_obs, now, wb.local_syn, opts, wb);
                        }
                        if (solved) {
                            for (int v = 0; v < sp.n_v; ++v) {
                                if (wb.best_e[v]) {
                                    int gm = sp.global_mechs[v];
                                    if (rg_timing) shot_final_gm.push_back(gm);
                                    const uint64_t *ow = &active_dem->obs_words[static_cast<size_t>(gm) * now];
                                    for (int w = 0; w < now; ++w) obs_out[w] ^= ow[w];
                                }
                            }
                        }
                    }
                    if (rg_timing && !use_arb_two_pass) {
                        rg_fb.target_invalid = !valid_correction(*active_dem, shot_final_gm, wb.syn_mask, obs_out);
                    }
                    if (use_proj) {
                        for (int d : sd) {
                            if (dense_row[d]) continue;
                            int pd = orig_to_proj[d];
                            if (pd >= 0) wb.syn_mask[pd] = 0;
                        }
                    } else {
                        for (int d : sd) {
                            if (!dense_row[d]) wb.syn_mask[d] = 0;
                        }
                    }
                }
                mask_obs_words(obs_out.data(), n_obs, now);
                std::cout << format_hex_obs(obs_out.data(), now) << '\n';
            };
            while (true) {
                batch_syns.clear();
                while (batch_syns.size() < batch_chunk_max && std::getline(std::cin, bline)) {
                    while (!bline.empty() && (bline.back() == '\r' || bline.back() == ' ' || bline.back() == '\t'))
                        bline.pop_back();
                    if (bline.empty()) continue;
                    std::vector<int> sd;
                    parse_syndrome_line(bline, n_det, sd);
                    batch_syns.push_back(std::move(sd));
                }
                if (batch_syns.empty()) break;
                const size_t B = batch_syns.size();
                const auto bt0 = rg_timing ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
                std::vector<RGShot> rgs(B);
                std::vector<LabelWords> outs(B, LabelWords(now, 0ULL));
                std::vector<uint8_t> target_ran(B, 0);
                if (B == 1) {
                    bool capped = false;
                    target_ran[0] = two_pass->run_incremental(batch_syns[0], opts, rgs[0], outs[0], nullptr, 0, capped) ? 1 : 0;
                } else {
                    two_pass->run_batch_incremental(batch_syns, opts, rgs, outs, target_ran);
                }
                const int64_t batch_ns = rg_timing
                    ? std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - bt0).count()
                    : 0;
                const int64_t per_shot_ns = std::max<int64_t>(1, batch_ns / static_cast<int64_t>(B));
                for (size_t b = 0; b < B; ++b) {
                    ++wb.stat_shots;
                    const uint64_t prev_win = wb.stat_hy_w_calls;
                    if (target_ran[b]) {
                        std::cout << format_hex_obs(outs[b].data(), now) << '\n';
                    } else {
                        run_stock_fallback_one(batch_syns[b], rgs[b]);
                    }
                    if (rg_timing) {
                        const auto &r = rgs[b];
                        std::cerr << "RG_SHOT shot=" << wb.stat_shots << " ns=" << per_shot_ns
                            << " window=" << (r.window + wb.stat_hy_w_calls - prev_win)
                            << " proposer=" << r.proposer
                            << " fallback=" << r.fallback << " helper_invalid=" << r.helper_invalid
                            << " target_invalid=" << r.target_invalid << " half=" << r.half
                            << " complemented=" << r.complemented << " helper_selected=" << r.helper_selected
                            << " window_stage=" << r.window_stage << " helper_half=" << r.helper_half
                            << " helper_complemented=" << r.helper_complemented
                            << " two_pass_attempted=1"
                            << " target_graph_reused=" << r.graph_reused
                            << " target_graph_rebuilt=" << (target_ran[b] && !r.graph_reused) << '\n';
                    }
                }
            }
            return 0;
        }
        std::string line;
        while (std::getline(std::cin, line)) {
            while (!line.empty() && (line.back() == '\r' || line.back() == ' ' || line.back() == '\t')) {
                line.pop_back();
            }
            if (line.empty()) continue;
            ++wb.stat_shots;
            RGShot rg;
            if (use_arb_two_pass) rg.trial_status = "arb3_fast_path";
            Pbp3Features pbp3_features;
            struct Timing {
                bool enabled;
                const SolverWorkspace &wb;
                RGShot &r;
                uint64_t prev_win;
                std::chrono::steady_clock::time_point start;
                bool two_pass_attempted = false;
                bool target_pass_ran = false;
                bool emit_b_trig = false;
                ~Timing() {
                    if (!enabled) return;
                    auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(
                        std::chrono::steady_clock::now()-start).count();
                    std::cerr << "RG_SHOT shot=" << wb.stat_shots << " ns=" << ns
                        << " window=" << (r.window + wb.stat_hy_w_calls - prev_win)
                        << " proposer=" << r.proposer
                        << " fallback=" << r.fallback << " helper_invalid=" << r.helper_invalid
                        << " target_invalid=" << r.target_invalid << " half=" << r.half
                        << " complemented=" << r.complemented << " helper_selected=" << r.helper_selected
                        << " window_stage=" << r.window_stage << " helper_half=" << r.helper_half
                        << " helper_complemented=" << r.helper_complemented;
                    if (two_pass_attempted) {
                        std::cerr << " two_pass_attempted=1"
                                  << " target_graph_reused=" << r.graph_reused
                                  << " target_graph_rebuilt=" << (target_pass_ran && !r.graph_reused);
                    }
                    if (emit_b_trig || r.b_trig) {
                        std::cerr << " b_trig=" << r.b_trig << " h_trig=" << r.h_trig << " t_trig=" << r.t_trig;
                    }
                    if (r.trial_status) {
                        std::cerr << " trial_status=" << r.trial_status
                                  << " trial_offered=" << r.trial_offered
                                  << " trial_selected=" << r.trial_selected;
                        if (!r.trial_prediction.empty())
                            std::cerr << " trial_prediction="
                                      << format_hex_obs(r.trial_prediction.data(),
                                                        static_cast<int>(r.trial_prediction.size()));
                    }
                    std::cerr << '\n';
                }
            } timing{rg_timing,wb,rg,wb.stat_hy_w_calls,
                rg_timing ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{},
                false, false, opts.track_b_bounded};
            struct RangerShotTimer {
                bool enabled;
                uint64_t shot;
                std::chrono::steady_clock::time_point start;
                ~RangerShotTimer() {
                    if (enabled) std::cerr << "RG elapsed_ns " << shot << " "
                        << std::chrono::duration_cast<std::chrono::nanoseconds>(
                               std::chrono::steady_clock::now() - start).count() << '\n';
                }
            } ranger_timer{ranger_trace, wb.stat_shots, ranger_trace
                ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{}};
            if (ranger_trace) std::cerr << "RG shot " << wb.stat_shots << '\n';
            bool shot_has_plant = false;
            std::vector<int> shot_plant_gm;
            if (plant_in.is_open()) {
                std::string pline;
                if (std::getline(plant_in, pline)) {
                    while (!pline.empty() && (pline.back() == '\r' || pline.back() == ' ')) pline.pop_back();
                    if (!pline.empty() && pline != "skip") {
                        shot_has_plant = true;
                        if (pline != "-" && !pline.empty()) {
                            size_t pos = 0;
                            while (pos < pline.size()) {
                                size_t comma = pline.find(',', pos);
                                std::string tok = (comma == std::string::npos) ? pline.substr(pos) : pline.substr(pos, comma - pos);
                                if (!tok.empty()) shot_plant_gm.push_back(std::atoi(tok.c_str()));
                                if (comma == std::string::npos) break;
                                pos = comma + 1;
                            }
                        }
                    }
                }
            }
            std::vector<int> shot_final_gm, shot_tel_gm, shot_base_gm;
            parse_syndrome_line(line, n_det, syn_dets);
            auto emit_pbp3 = [&](LabelWords label, const Pbp3CorrectionView &view) {
                mask_obs_words(label.data(), n_obs, now);
                const auto *from_original = use_proj ? &orig_to_proj :
                    (retained_det_map.empty() ? nullptr : &retained_det_map);
                const Pbp3ProposerView proposer{*active_dem, components,
                                                use_proj ? &proj_det_map : nullptr, from_original};
                auto prediction = pbp3->run(syn_dets, label, shot_final_gm, view, proposer, opts,
                                            pbp3_features, rg);
                mask_obs_words(prediction.data(), n_obs, now);
                std::cout << format_hex_obs(prediction.data(), now) << '\n';
            };
            if (two_pass) {
                bool target_pass_ran;
                if (use_cached_two_pass) {
                    bool capped = false;
                    timing.two_pass_attempted = true;
                    target_pass_ran = two_pass->run_incremental(syn_dets, opts, rg, obs_out, nullptr, 0, capped);
                    timing.target_pass_ran = target_pass_ran;
                } else {
                    target_pass_ran = two_pass->run(syn_dets, opts, rg, obs_out);
                }
                if (target_pass_ran) {
                    std::cout << format_hex_obs(obs_out.data(),now) << '\n';
                    continue;
                }
                if (!stock_ready) {
                    build_stock_structures();
                    wb.syn_mask.assign(use_mwpm ? 0 : active_dem->n_dets, 0);
                    unproj_syn_mask.assign(has_unproj_backup ? filtered.n_dets : 0, 0);
                    ts_cores.resize((has_unproj_backup ? unproj_components : components).size());
                }
            }
            if (syn_dets.empty()) {
                ++wb.stat_empty; if (ranger_trace) std::cerr << "RG empty\n";
                if (dump_corr_log.is_open()) dump_corr_log << "-\n";
                if (dump_tel_log.is_open()) dump_tel_log << "-\n";
                if (dump_base_log.is_open()) dump_base_log << "-\n";
                if (pbp3) emit_pbp3(LabelWords(now, 0), {raw_ms.v_ptr, raw_ms.v_checks, raw_ms.obs_words});
                else std::cout << "0\n";
                continue;
            }
            // Exact O(1) MAP single-mechanism lookup (F17 guarantee!)
            uint64_t h64 = hash_ints(syn_dets.data(), syn_dets.size());
            int hit = raw_ms.find_mech(syn_dets.data(), syn_dets.size(), h64);
            if (hit >= 0) {
                ++wb.stat_w1_hits; if (ranger_trace) std::cerr << "RG w1_hits\n";
                if (dump_corr_log.is_open()) dump_corr_log << hit << '\n';
                if (dump_tel_log.is_open()) dump_tel_log << hit << '\n';
                if (dump_base_log.is_open()) dump_base_log << hit << '\n';
                const uint64_t *ow = &raw_ms.obs_words[static_cast<size_t>(hit) * now];
                if (pbp3) {
                    if (pbp3_collect) shot_final_gm.push_back(hit);
                    emit_pbp3(LabelWords(ow, ow + now), {raw_ms.v_ptr, raw_ms.v_checks, raw_ms.obs_words});
                } else std::cout << format_hex_obs(ow, now) << '\n';
                continue;
            }

            if (use_mwpm) {
                active_defs.clear();
                for (int d : syn_dets) {
                    if (!dense_row[d]) active_defs.push_back(d);
                }
                const Pbp3CorrectionView view{filtered.v_ptr, filtered.v_checks, filtered.obs_words,
                                               nullptr, retained_det_map.empty() ? nullptr : &retained_det_map};
                if (active_defs.empty()) {
                    if (pbp3) emit_pbp3(LabelWords(now, 0), view);
                    else std::cout << "0\n";
                } else {
                    ++wb.stat_mwpm_calls;
                    decode_shot_mwpm(mwpm_graph, active_defs, wb, obs_out,(rg_timing || pbp3_collect) ? &shot_final_gm : nullptr);
                    if (rg_timing) {
                        std::vector<uint8_t> syn(n_det);
                        for (int d : active_defs) syn[d] = 1;
                        rg.target_invalid = !valid_correction(filtered,shot_final_gm,std::move(syn),obs_out);
                    }
                    mask_obs_words(obs_out.data(), n_obs, now);
                    if (pbp3) emit_pbp3(obs_out, view);
                    else std::cout << format_hex_obs(obs_out.data(), now) << '\n';
                }
                continue;
            }

            // General hypergraph / qLDPC / hybrid telescope solve
            std::fill(obs_out.begin(), obs_out.end(), 0ULL);
            bool any_lit = false;
            if (use_proj) {
                for (int d : syn_dets) {
                    if (dense_row[d]) continue;
                    int pd = orig_to_proj[d];
                    if (pd >= 0) { wb.syn_mask[pd] = 1; any_lit = true; }
                }
            } else {
                for (int d : syn_dets) {
                    if (dense_row[d]) continue;
                    wb.syn_mask[d] = 1;
                    any_lit = true;
                }
            }

            if (any_lit) {
                std::vector<uint8_t> arb_two_pass_active;
                if (arb_two_pass_lift)
                    rg.trial_status = arb_two_pass_lift->run(*arb_two_pass, arb_two_pass_opts,
                        *active_dem, syn_dets, wb.syn_mask, rg, arb_two_pass_active);
                const bool large_dem = (filtered.n_dets > 12000);
                bool proj_any_nonconv = false;
                bool proj_any_s2c = false;
                bool proj_any_unsolved = false;
                int proj_max_cl = 0;
                for (size_t ci = 0; ci < components.size(); ++ci) {
                    const auto &sp = components[ci];
                    wb.local_syn.resize(sp.n_c);
                    bool sp_any = false;
                    for (int c = 0; c < sp.n_c; ++c) {
                        uint8_t b = wb.syn_mask[sp.global_dets[c]];
                        wb.local_syn[c] = b;
                        if (b) sp_any = true;
                    }
                    if (!sp_any) continue;
                    std::vector<bootloops_proofreader::NamedProposal> conc_props;
                    const bool use_pool_here = (prop_pool && pr_is_arb && ci < pr_arb_dems.size());
                    if (use_pool_here) {
                        std::vector<ProposerJob> reqs;
                        reqs.reserve(extra_prop_kinds.size());
                        for (int pk : extra_prop_kinds) {
                            ProposerJob jb;
                            jb.kind = pk;
                            jb.sp = &sp;
                            jb.target_syn = &wb.local_syn;
                            jb.opts = (pk == 1) ? make_tel_proposer_opts(opts.seed) : make_relay_proposer_opts(opts.seed, pr_cfg);
                            reqs.push_back(std::move(jb));
                        }
                        prop_pool->dispatch(reqs);
                    }
                    if (ranger_trace) {
                        wb.rg_obs = active_dem->obs_words.data();
                        std::cerr << "RG component primary " << ci << '\n';
                    }
                    if (pbp3_classes) {
                        wb.pbp3_obs = active_dem->obs_words.data();
                        wb.pbp3_obs_words = now;
                    }
                    bool solved = solve_component_telescope(sp, wb.local_syn, opts, wb);
                    if (pbp3) pbp3_features.update(wb);
                    if (ranger_trace) std::cerr << "RG result " << solved << " " << wb.last_bp_conv << " "
                        << wb.last_legs_used << " " << wb.feat_stage_id << " " << wb.last_s2_used << " "
                        << wb.last_s2c_fired << " " << wb.feat_leg_costs.size() << " "
                        << wb.feat_min_unsat << " " << wb.last_max_cl << '\n';
                    if (use_pool_here) prop_pool->wait(conc_props);
                    if (pr_cfg.enable && ci < pr_arb_dems.size()) {
                        std::vector<uint8_t> arb_two_pass_local;
                        if (!arb_two_pass_active.empty()) {
                            arb_two_pass_local.reserve(sp.n_v);
                            for (int gm : sp.global_mechs) arb_two_pass_local.push_back(arb_two_pass_active[gm]);
                        }
                        const auto offers_before = pr_stats.trial_two_pass_offered;
                        const auto wins_before = pr_stats.trial_two_pass_wins;
                        run_proofreader_stage(
                            sp, *active_dem, pr_arb_dems[ci], wb.local_syn, opts, pr_cfg, wb, solved, pr_stats,
                            pr_model_ptr,
                            pr_cost_log.is_open() ? &pr_cost_log : nullptr,
                            pr_feat_log.is_open() ? &pr_feat_log : nullptr,
                            wb.stat_shots > 0 ? wb.stat_shots - 1 : 0, ci, use_proj,
                            shot_has_plant, shot_has_plant ? &shot_plant_gm : nullptr,
                            dump_tel_log.is_open() ? &shot_tel_gm : nullptr,
                            dump_base_log.is_open() ? &shot_base_gm : nullptr,
                            use_pool_here ? &conc_props : nullptr, rg_timing ? &rg.proposer : nullptr,
                            arb_two_pass_local.empty() ? nullptr : &arb_two_pass_local);
                        rg.trial_offered += pr_stats.trial_two_pass_offered - offers_before;
                        rg.trial_selected += pr_stats.trial_two_pass_wins - wins_before;
                    }
                    if (!wb.last_bp_conv) proj_any_nonconv = true;
                    if (wb.last_s2c_fired) proj_any_s2c = true;
                    if (!solved) proj_any_unsolved = true;
                    proj_max_cl = std::max(proj_max_cl, wb.last_max_cl);

                    // Windowed Tesseract local exact-cost polish (PX1 X2b; disabled unless UHR_HYBRID_WINDOW > 0)
                    if (solved && opts.hybrid_window > 0) {
                        if (px1_window_trigger(opts, wb)) { if (ranger_trace) std::cerr << "RG window\n";
                            ++rg.window_stage;
                            run_windowed_tesseract_stage(sp, *active_dem, n_obs, now, wb.local_syn, opts, wb);
                        }
                    }

                    // Direct Stage 3 if no unprojected backup (either !use_proj or DEM > max_comp_dets)
                    if (!has_unproj_backup && opts.hybrid_enable && sp.n_c <= opts.hybrid_max_comp_dets &&
                        (opts.hybrid_force_all || (!wb.last_bp_conv && (wb.last_s2c_fired || !solved)))) {
                        auto t_hy0 = opts.stats ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
                        ++wb.stat_hy_ts; if (ranger_trace) std::cerr << "RG direct\n";
                        double tel_cost = solved ? exact_cost_of(sp, wb.best_e) : bootloops_tesseract::INF_COST;
                        std::vector<int> lit_dets;
                        lit_dets.reserve(64);
                        for (int c = 0; c < sp.n_c; ++c) if (wb.local_syn[c]) lit_dets.push_back(c);
                        try {
                            auto &tc = get_or_init_ts(ci);
                            auto res = tc.decode(lit_dets, tel_cost);
                            if (res.pruned_by_bound) ++wb.stat_hy_pruned;
                            if (!res.low_confidence && res.total_cost + 1e-9 < tel_cost) {
                                ++wb.stat_hy_win;
                                solved = true;
                                std::fill(wb.best_e.begin(), wb.best_e.end(), 0);
                                for (size_t ei : res.predicted_errors) {
                                    size_t ov = tc.error_to_orig[ei];
                                    if (ov < static_cast<size_t>(sp.n_v)) wb.best_e[ov] ^= 1;
                                }
                            } else {
                                ++wb.stat_hy_rej;
                            }
                        } catch (const std::bad_alloc &) {
                            ++wb.stat_hy_oom;
                            ++wb.stat_hy_rej;
                        }
                        if (opts.stats) wb.stat_t_hybrid += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_hy0).count();
                    }

                    if (solved) {
                        for (int v = 0; v < sp.n_v; ++v) {
                            if (wb.best_e[v]) {
                                int gm = sp.global_mechs[v];
                                if (dump_corr_log.is_open() || rg_timing || pbp3_collect) shot_final_gm.push_back(gm);
                                const uint64_t *ow = &active_dem->obs_words[static_cast<size_t>(gm) * now];
                                for (int w = 0; w < now; ++w) obs_out[w] ^= ow[w];
                            }
                        }
                    }
                }

                if (rg_timing && !use_arb_two_pass)
                    rg.target_invalid = !valid_correction(*active_dem,shot_final_gm,wb.syn_mask,obs_out);

                // Stage 2 + Stage 3: On non-converged projected shot, run full Y-correlated Unprojected Telescope,
                // and escalate to Unprojected TesseractCore ONLY if unprojected still fails BP, fires S2c, or disagrees!
                if (has_unproj_backup && opts.hybrid_enable &&
                    (opts.hybrid_force_all || proj_any_nonconv || proj_any_unsolved || (!opts.use_dmem && large_dem && opts.hybrid_unproj_always))) {
                    auto t_up0 = opts.stats ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
                    ++wb.stat_hy_unproj;
                    for (int d : syn_dets) {
                        if (!dense_row[d]) unproj_syn_mask[d] = 1;
                    }
                    std::fill(unproj_obs.begin(), unproj_obs.end(), 0ULL);
                    std::vector<uint8_t> comp_nonconv(unproj_components.size(), 0);
                    std::vector<uint8_t> comp_solved(unproj_components.size(), 0);
                    std::vector<double> comp_cost(unproj_components.size(), bootloops_tesseract::INF_COST);
                    std::vector<std::vector<uint8_t>> comp_best_e(unproj_components.size());
                    bool unproj_any_hard = false;

                    SolverOptions up_opts = opts;
                    if (!opts.use_dmem && large_dem && filtered.n_dets <= opts.hybrid_unproj_legs_max_dets) {
                        if (!proj_any_nonconv && !proj_any_unsolved && opts.hybrid_unproj_s0_legs > 0) {
                            up_opts.n_legs = opts.hybrid_unproj_s0_legs;
                        } else if (opts.hybrid_unproj_legs > 0) {
                            up_opts.n_legs = opts.hybrid_unproj_legs;
                        }
                    }

                    for (size_t ci = 0; ci < unproj_components.size(); ++ci) {
                        const auto &usp = unproj_components[ci];
                        wb.local_syn.resize(usp.n_c);
                        bool sp_any = false;
                        for (int c = 0; c < usp.n_c; ++c) {
                            uint8_t b = unproj_syn_mask[usp.global_dets[c]];
                            wb.local_syn[c] = b;
                            if (b) sp_any = true;
                        }
                        if (!sp_any) continue;
                        if (ranger_trace) {
                        wb.rg_obs = filtered.obs_words.data();
                        std::cerr << "RG component backup " << ci << '\n';
                    }
                    bool usolved = solve_component_telescope(usp, wb.local_syn, up_opts, wb);
                    if (ranger_trace) std::cerr << "RG result " << usolved << " " << wb.last_bp_conv << " "
                        << wb.last_legs_used << " " << wb.feat_stage_id << " " << wb.last_s2_used << " "
                        << wb.last_s2c_fired << " " << wb.feat_leg_costs.size() << " "
                        << wb.feat_min_unsat << " " << wb.last_max_cl << '\n';
                        comp_solved[ci] = usolved ? 1 : 0;
                        int comp_mcl = opts.hybrid_mcl_unproj_only ? wb.last_max_cl : std::max(proj_max_cl, wb.last_max_cl);
                        bool mcl_gate = (!opts.hybrid_mcl_only_nonconv || proj_any_nonconv);
                        int eff_mcl_thresh = (usp.n_c <= opts.hybrid_mcl_max_dets)
                                                 ? opts.hybrid_mcl_escalate
                                                 : opts.hybrid_mcl_escalate_hi;
                        if (wb.last_s2c_fired || !usolved ||
                            (large_dem && mcl_gate && eff_mcl_thresh > 0 && comp_mcl >= eff_mcl_thresh)) {
                            comp_nonconv[ci] = 1;
                            unproj_any_hard = true;
                        }
                        if (usolved) {
                            comp_cost[ci] = exact_cost_of(usp, wb.best_e);
                            comp_best_e[ci] = wb.best_e;
                            for (int v = 0; v < usp.n_v; ++v) {
                                if (wb.best_e[v]) {
                                    int gm = usp.global_mechs[v];
                                    const uint64_t *ow = &filtered.obs_words[static_cast<size_t>(gm) * now];
                                    for (int w = 0; w < now; ++w) unproj_obs[w] ^= ow[w];
                                }
                            }
                        }
                    }
                    if (opts.stats) wb.stat_t_unproj += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_up0).count();

                    mask_obs_words(obs_out.data(), n_obs, now);
                    mask_obs_words(unproj_obs.data(), n_obs, now);
                    bool disagreed = (unproj_obs != obs_out);
                    if (disagreed) ++wb.stat_hy_disagree;

                    // Stage 3: Escalate to Unprojected TesseractCore ONLY on genuinely hard/disagreed shots
                    if (opts.hybrid_force_all || unproj_any_hard || disagreed || proj_any_s2c) {
                        auto t_hy0 = opts.stats ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
                        std::fill(unproj_obs.begin(), unproj_obs.end(), 0ULL);
                        for (size_t ci = 0; ci < unproj_components.size(); ++ci) {
                            const auto &usp = unproj_components[ci];
                            std::vector<int> lit_dets;
                            lit_dets.reserve(64);
                            for (int c = 0; c < usp.n_c; ++c) {
                                if (unproj_syn_mask[usp.global_dets[c]]) lit_dets.push_back(c);
                            }
                            if (lit_dets.empty()) continue;
                            bool run_ts_here = (usp.n_c <= opts.hybrid_max_comp_dets) &&
                                               (opts.hybrid_force_all || comp_nonconv[ci] || disagreed || proj_any_s2c);
                            if (run_ts_here) {
                                ++wb.stat_hy_ts; if (ranger_trace) std::cerr << "RG direct\n";
                                try {
                                    auto &tc = get_or_init_ts(ci);
                                    auto res = tc.decode(lit_dets, comp_cost[ci]);
                                    if (opts.hybrid_log_stage3) {
                                        std::cerr << "HY_S3 shot=" << wb.stat_shots
                                                  << " ci=" << ci
                                                  << " n_lit=" << lit_dets.size()
                                                  << " tel_cost=" << comp_cost[ci]
                                                  << " ts_cost=" << res.total_cost
                                                  << " low_conf=" << (res.low_confidence ? 1 : 0)
                                                  << " pruned=" << (res.pruned_by_bound ? 1 : 0)
                                                  << " pq_pushed=" << res.pq_pushed_total
                                                  << " n_ts_err=" << res.predicted_errors.size()
                                                  << "\n";
                                    }
                                    if (res.pruned_by_bound) ++wb.stat_hy_pruned;
                                    if (!res.low_confidence && res.total_cost + 1e-9 < comp_cost[ci]) {
                                        ++wb.stat_hy_win;
                                        comp_solved[ci] = 1;
                                        comp_cost[ci] = res.total_cost;
                                        comp_best_e[ci].assign(usp.n_v, 0);
                                        for (size_t ei : res.predicted_errors) {
                                            size_t ov = tc.error_to_orig[ei];
                                            if (ov < static_cast<size_t>(usp.n_v)) comp_best_e[ci][ov] ^= 1;
                                        }
                                    } else {
                                        ++wb.stat_hy_rej;
                                    }
                                    // Trigger v2 Pass 2 widening (strictly >12k DEMs only)
                                    size_t p2_thresh = (usp.n_c > 40000 && opts.hybrid_p2_pq_thresh_hi > 0)
                                                           ? opts.hybrid_p2_pq_thresh_hi
                                                           : opts.hybrid_p2_pq_thresh;
                                    bool do_p2 = large_dem && usp.n_c > 12000 &&
                                                 ((p2_thresh > 0 && res.pq_pushed_total >= p2_thresh) ||
                                                  (opts.hybrid_p2_on_low_conf && res.low_confidence));
                                    if (do_p2) {
                                        struct CfgGuard {
                                            bootloops_tesseract::TesseractCoreConfig &cfg;
                                            int beam;
                                            size_t pq;
                                            size_t n_ord;
                                            bool climb;
                                            ~CfgGuard() {
                                                cfg.det_beam = beam;
                                                cfg.pqlimit = pq;
                                                cfg.num_det_orders = n_ord;
                                                cfg.beam_climbing = climb;
                                            }
                                        } guard{tc.config, tc.config.det_beam, tc.config.pqlimit, tc.config.num_det_orders, tc.config.beam_climbing};
                                        int p2_beam = (usp.n_c > 40000 && opts.hybrid_p2_beam_hi > 0)
                                                          ? opts.hybrid_p2_beam_hi
                                                          : opts.hybrid_p2_beam;
                                        size_t p2_pqlim = (usp.n_c > 40000 && opts.hybrid_p2_pqlimit_hi > 0)
                                                              ? opts.hybrid_p2_pqlimit_hi
                                                              : opts.hybrid_p2_pqlimit;
                                        int p2_ord = (usp.n_c > 40000 && opts.hybrid_p2_orders_hi > 0)
                                                         ? opts.hybrid_p2_orders_hi
                                                         : opts.hybrid_p2_orders;
                                        tc.config.det_beam = p2_beam;
                                        tc.config.pqlimit = p2_pqlim;
                                        tc.config.num_det_orders = std::min(tc.detector_orders.size(),
                                                                            static_cast<size_t>(std::max(1, p2_ord)));
                                        tc.config.beam_climbing = opts.hybrid_p2_beam_climbing;
                                        ++wb.stat_hy_ts_p2; if (ranger_trace) std::cerr << "RG widening\n";
                                        auto res2 = tc.decode(lit_dets, comp_cost[ci]);
                                        if (opts.hybrid_log_stage3) {
                                            std::cerr << "HY_S3_P2 shot=" << wb.stat_shots
                                                      << " ci=" << ci
                                                      << " n_lit=" << lit_dets.size()
                                                      << " bound=" << comp_cost[ci]
                                                      << " ts_cost=" << res2.total_cost
                                                      << " low_conf=" << (res2.low_confidence ? 1 : 0)
                                                      << " pruned=" << (res2.pruned_by_bound ? 1 : 0)
                                                      << " pq_pushed=" << res2.pq_pushed_total
                                                      << " n_ts_err=" << res2.predicted_errors.size()
                                                      << "\n";
                                        }
                                        if (!res2.low_confidence && res2.total_cost + 1e-9 < comp_cost[ci]) {
                                            ++wb.stat_hy_win_p2;
                                            comp_solved[ci] = 1;
                                            comp_cost[ci] = res2.total_cost;
                                            comp_best_e[ci].assign(usp.n_v, 0);
                                            for (size_t ei : res2.predicted_errors) {
                                                size_t ov = tc.error_to_orig[ei];
                                                if (ov < static_cast<size_t>(usp.n_v)) comp_best_e[ci][ov] ^= 1;
                                            }
                                        }
                                    }
                                } catch (const std::bad_alloc &) {
                                    ++wb.stat_hy_oom;
                                    ++wb.stat_hy_rej;
                                }
                            }
                            if (comp_solved[ci]) {
                                for (int v = 0; v < usp.n_v; ++v) {
                                    if (comp_best_e[ci][v]) {
                                        int gm = usp.global_mechs[v];
                                        const uint64_t *ow = &filtered.obs_words[static_cast<size_t>(gm) * now];
                                        for (int w = 0; w < now; ++w) unproj_obs[w] ^= ow[w];
                                    }
                                }
                            }
                        }
                        if (opts.stats) wb.stat_t_hybrid += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_hy0).count();
                    }

                    // Unprojected (Y-correlated + optional TesseractCore) solution supersedes projected solution
                    obs_out = unproj_obs;
                    for (int d : syn_dets) {
                        if (!dense_row[d]) unproj_syn_mask[d] = 0;
                    }
                }
                if (use_proj) {
                    for (int d : syn_dets) {
                        if (dense_row[d]) continue;
                        int pd = orig_to_proj[d];
                        if (pd >= 0) wb.syn_mask[pd] = 0;
                    }
                } else {
                    for (int d : syn_dets) {
                        if (!dense_row[d]) wb.syn_mask[d] = 0;
                    }
                }
            }
            if (dump_corr_log.is_open()) write_gm_line(dump_corr_log, shot_final_gm);
            if (dump_tel_log.is_open()) write_gm_line(dump_tel_log, shot_tel_gm);
            if (dump_base_log.is_open()) write_gm_line(dump_base_log, shot_base_gm);
            mask_obs_words(obs_out.data(), n_obs, now);
            if (pbp3) {
                const auto *from_original = use_proj ? &orig_to_proj :
                    (retained_det_map.empty() ? nullptr : &retained_det_map);
                emit_pbp3(obs_out, {active_dem->v_ptr, active_dem->v_checks, active_dem->obs_words,
                                     use_proj ? &proj_det_map : nullptr, from_original});
            } else std::cout << format_hex_obs(obs_out.data(), now) << '\n';
        }
        std::cout.flush();
        if (pbp3) pbp3->print_stats(std::cerr);

        if (opts.stats) {
            double total_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            double dec_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_loaded).count();
            std::cerr << "TELE_STATS shots=" << wb.stat_shots
                      << " empty=" << wb.stat_empty
                      << " w1=" << wb.stat_w1_hits
                      << " s0=" << wb.stat_s0_hits
                      << " s1=" << wb.stat_s1_hits
                      << " s2=" << wb.stat_s2_hits
                      << " s2a_ok=" << wb.stat_s2a_ok
                      << " s2a_fast=" << wb.stat_s2a_fast_exit
                      << " s2b=" << wb.stat_s2b_calls
                      << " s2c=" << wb.stat_s2c_calls
                      << " s3_imp=" << wb.stat_s3_improved
                      << " max_cl=" << wb.stat_max_cl
                      << " mwpm=" << wb.stat_mwpm_calls
                      << " unsolved=" << wb.stat_unsolved
                      << " t_bp=" << wb.stat_t_bp
                      << " t_s2a=" << wb.stat_t_s2a
                      << " t_hard=" << wb.stat_t_hard
                      << " hy_up=" << wb.stat_hy_unproj
                      << " hy_dis=" << wb.stat_hy_disagree
                      << " hy_ts=" << wb.stat_hy_ts
                      << " hy_win=" << wb.stat_hy_win
                      << " hy_rej=" << wb.stat_hy_rej << " hy_oom=" << wb.stat_hy_oom << " hy_pruned=" << wb.stat_hy_pruned
                      << " t_up=" << wb.stat_t_unproj
                      << " t_hy=" << wb.stat_t_hybrid
                      << (opts.hybrid_window > 0
                          ? (" hy_wc=" + std::to_string(wb.stat_hy_w_calls) +
                             " hy_wi=" + std::to_string(wb.stat_hy_w_imp) +
                             " hy_wr=" + std::to_string(wb.stat_hy_w_rej) +
                             " hy_wp=" + std::to_string(wb.stat_hy_w_pruned) +
                             " t_hw=" + std::to_string(wb.stat_t_hy_win))
                          : std::string(""))
                      << " dec_s=" << dec_s
                      << " total_s=" << total_s;
            if (wb.stat_hy_ts_p2 > 0) {
                std::cerr << " hy_ts_p2=" << wb.stat_hy_ts_p2 << " hy_win_p2=" << wb.stat_hy_win_p2;
            }
            std::cerr << "\n";
        }
        if (pr_cfg.stats) {
            std::cerr << "PROOFREAD_STATS shots=" << pr_stats.shots_seen
                      << " trig=" << pr_stats.triggered
                      << " acc=" << pr_stats.accepted
                      << " opin_runs=" << pr_stats.opin_runs
                      << " opin_wins=" << pr_stats.opin_wins
                      << " vpin_runs=" << pr_stats.vpin_runs
                      << " vpin_wins=" << pr_stats.vpin_wins
                      << " win_runs=" << pr_stats.window_runs
                      << " win_wins=" << pr_stats.window_wins
                      << " win_skip=" << pr_stats.window_skipped_guard
                      << " var_runs=" << pr_stats.variant_runs
                      << " var_wins=" << pr_stats.variant_wins
                      << " inv_rej=" << pr_stats.invalid_rejected
                      << " opin_drop=" << pr_stats.opin_dropped_rows
                      << " wex_trig=" << pr_stats.wex_triggered
                      << " model_trig=" << pr_stats.model_triggered
                      << " tel_arb_runs=" << pr_stats.tel_arb_runs
                      << " tel_arb_wins=" << pr_stats.tel_arb_wins
                      << " relay_arb_runs=" << pr_stats.relay_arb_runs
                      << " relay_arb_wins=" << pr_stats.relay_arb_wins
                      << " plant_runs=" << pr_stats.plant_runs
                      << " plant_wins=" << pr_stats.plant_wins
                      << " plant_rej_heavy=" << pr_stats.plant_rejected_heavy
                      << " sf_runs=" << pr_stats.sf_runs
                      << " sf_wins=" << pr_stats.sf_wins
                      << " sf_inv=" << pr_stats.sf_invalid;
            if (use_arb_two_pass)
                std::cerr << " trial_two_pass_offered=" << pr_stats.trial_two_pass_offered
                          << " trial_two_pass_wins=" << pr_stats.trial_two_pass_wins;
            std::cerr << '\n';
        }
        return 0;
    } catch (const std::exception &ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
}

#ifdef PBP3_LIBRARY
extern "C" int pbp3_decode_model(const char *model, Pbp3FrontierCallback frontier) {
    const char *argv[] = {"pbp3", model};
    return hybrid_main(2, argv, frontier);
}
#else
int main(int argc, char **argv) {
    return hybrid_main(argc, argv, nullptr);
}
#endif
