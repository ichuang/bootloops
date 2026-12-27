// Clean-room zero-float C++17 Disordered-Memory Relay-BP + GF(2) OSD-0/CS/E engine (v2).
// Bit-exact parity with tools/ftqc_decoders/relay_bp.py (memory_mode="dmem") and
// tools/ftqc_decoders/two_stage.py. Zero floating-point arithmetic anywhere.
//
// v2 bit-exact speedups & Phase B.2 instrumentation:
//   - Sparse count_unsat_syn & consider_solution over active_v
//   - Guarded int32_t Stage-1 message/accumulator fast path (int64_t intermediates)
//   - Syndrome-span early termination + lazy basis_deps + bcol_hi/bdep_hi + reusable OsdWorkspace
//   - Fused run_osd_exact_all sharing ONE GF(2) elimination across osd_0, osd_cs_10, osd_e_10
//   - Separate obs0/surv/any counters, zero_syn fail tracking, true_sw/e_true --dump-obs-fails,
//     and --dump-leg-hist

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include "proofreader.hpp"

namespace {

static constexpr int64_t I62_LIMIT = (int64_t{1} << 62);

static inline int64_t floor_div_pos(int64_t a, int64_t b) {
    // Euclidean floor division for b > 0 matching Python `//`.
    int64_t q = a / b;
    int64_t r = a % b;
    if (r < 0) q -= 1;
    return q;
}

static inline int pow2_shift(int64_t b) {
    if (b > 0 && (b & (b - 1)) == 0) return __builtin_ctzll(static_cast<uint64_t>(b));
    return -1;
}

static inline int64_t floor_div_pow2(int64_t a, int shift, int64_t mask) {
    // Exact Euclidean floor division for b = 2^shift > 0 and |a| < 2^62.
    return (a >= 0) ? (a >> shift) : -(((-a) + mask) >> shift);
}

static inline int64_t clamp_i64(int64_t v, int64_t lo, int64_t hi) {
    if (v > hi) return hi;
    if (v < lo) return lo;
    return v;
}

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline uint64_t abs_u64_diff_g(int64_t g_den, int64_t g) {
    __int128 a = static_cast<__int128>(g_den) - static_cast<__int128>(g);
    __int128 b = static_cast<__int128>(g);
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    return static_cast<uint64_t>(a + b);
}

static inline std::pair<int64_t, int64_t> parse_frac(const std::string &tok) {
    auto pos = tok.find('/');
    if (pos == std::string::npos) {
        return {std::stoll(tok), 1};
    }
    int64_t num = std::stoll(tok.substr(0, pos));
    int64_t den = std::stoll(tok.substr(pos + 1));
    if (den <= 0) throw std::runtime_error("Fraction denominator must be > 0: " + tok);
    uint64_t mag = (num < 0) ? (uint64_t{0} - static_cast<uint64_t>(num)) : static_cast<uint64_t>(num);
    uint64_t g = std::gcd(mag, static_cast<uint64_t>(den));
    return {static_cast<int64_t>(num / static_cast<int64_t>(g)), static_cast<int64_t>(static_cast<uint64_t>(den) / g)};
}

static inline int64_t lcm_i64(int64_t a, int64_t b) {
    if (a <= 0 || b <= 0) throw std::runtime_error("FIXED-POINT-OVERFLOW-RISK: non-positive denominator");
    int64_t g = std::gcd(a, b);
    int64_t q = a / g;
    if (q > (I62_LIMIT / b)) throw std::runtime_error("FIXED-POINT-OVERFLOW-RISK: lcm overflow");
    return q * b;
}

struct Problem {
    int m = 0;
    int n = 0;
    int k_obs = 0;
    std::vector<int64_t> weights;
    std::vector<uint64_t> p_num;
    std::vector<uint64_t> p_den;
    std::vector<uint64_t> p_thresh;
    std::vector<uint8_t> p_use_thresh;
    std::vector<int> v_ptr;
    std::vector<int> v_checks;
    std::vector<int> c_ptr;
    std::vector<int> c_vars;
    std::vector<int> v2c_edge;
    std::vector<int> obs_ptr;
    std::vector<int> obs_ids;
    int max_check_deg = 0;
    int max_col_deg = 0;
    int64_t max_abs_l0 = 0;
};

static Problem load_problem(const std::string &path) {
    std::ifstream fin(path);
    if (!fin) throw std::runtime_error("Cannot open problem file: " + path);
    std::string header;
    Problem P;
    if (!(fin >> header >> P.m >> P.n >> P.k_obs) || header != "RELAY_EXACT_V1") {
        throw std::runtime_error("Invalid RELAY_EXACT_V1 header in " + path);
    }
    P.weights.resize(P.n);
    P.p_num.resize(P.n);
    P.p_den.resize(P.n);
    P.p_thresh.assign(P.n, 0ULL);
    P.p_use_thresh.assign(P.n, 0);
    P.v_ptr.assign(P.n + 1, 0);
    P.obs_ptr.assign(P.n + 1, 0);
    std::vector<std::vector<int>> tmp_c(P.m);

    for (int j = 0; j < P.n; ++j) {
        std::string ptok, dtag, ltag;
        int kd = 0, kl = 0;
        if (!(fin >> P.weights[j] >> ptok >> dtag >> kd) || dtag != "D") {
            throw std::runtime_error("Malformed mechanism D-section at " + std::to_string(j));
        }
        if (ptok.size() > 2 && ptok[0] == 'T' && ptok[1] == ':') {
            P.p_use_thresh[j] = 1;
            P.p_thresh[j] = std::stoull(ptok.substr(2));
            P.p_num[j] = 0ULL;
            P.p_den[j] = 1ULL;
        } else {
            auto sl = ptok.find('/');
            if (sl == std::string::npos) {
                P.p_num[j] = std::stoull(ptok);
                P.p_den[j] = 1ULL;
            } else {
                P.p_num[j] = std::stoull(ptok.substr(0, sl));
                P.p_den[j] = std::stoull(ptok.substr(sl + 1));
            }
        }
        uint64_t aw_u = (P.weights[j] < 0) ? (uint64_t{0} - static_cast<uint64_t>(P.weights[j])) : static_cast<uint64_t>(P.weights[j]);
        if (aw_u >= static_cast<uint64_t>(I62_LIMIT)) {
            throw std::runtime_error("FIXED-POINT-OVERFLOW-RISK: weight magnitude exceeds 2^62");
        }
        int64_t aw = static_cast<int64_t>(aw_u);
        if (aw > P.max_abs_l0) P.max_abs_l0 = aw;
        if (kd > P.max_col_deg) P.max_col_deg = kd;

        P.v_ptr[j] = static_cast<int>(P.v_checks.size());
        for (int i = 0; i < kd; ++i) {
            int c = 0;
            fin >> c;
            if (c < 0 || c >= P.m) throw std::runtime_error("Check index out of range");
            P.v_checks.push_back(c);
            tmp_c[c].push_back(j);
        }
        if (!(fin >> ltag >> kl) || ltag != "L") {
            throw std::runtime_error("Malformed mechanism L-section at " + std::to_string(j));
        }
        P.obs_ptr[j] = static_cast<int>(P.obs_ids.size());
        for (int i = 0; i < kl; ++i) {
            int o = 0;
            fin >> o;
            if (o < 0 || o >= P.k_obs) throw std::runtime_error("Observable index out of range");
            P.obs_ids.push_back(o);
        }
    }
    P.v_ptr[P.n] = static_cast<int>(P.v_checks.size());
    P.obs_ptr[P.n] = static_cast<int>(P.obs_ids.size());
    if (P.max_abs_l0 == 0) P.max_abs_l0 = 1024;

    P.c_ptr.assign(P.m + 1, 0);
    for (int c = 0; c < P.m; ++c) {
        std::sort(tmp_c[c].begin(), tmp_c[c].end());
        P.c_ptr[c] = static_cast<int>(P.c_vars.size());
        if (static_cast<int>(tmp_c[c].size()) > P.max_check_deg) {
            P.max_check_deg = static_cast<int>(tmp_c[c].size());
        }
        P.c_vars.insert(P.c_vars.end(), tmp_c[c].begin(), tmp_c[c].end());
    }
    P.c_ptr[P.m] = static_cast<int>(P.c_vars.size());

    const int nnz = static_cast<int>(P.c_vars.size());
    P.v2c_edge.assign(nnz, -1);
    std::vector<int> v_fill = P.v_ptr;
    for (int j = 0; j < P.n; ++j) {
        std::sort(P.v_checks.begin() + P.v_ptr[j], P.v_checks.begin() + P.v_ptr[j + 1]);
    }
    for (int c = 0; c < P.m; ++c) {
        for (int e = P.c_ptr[c]; e < P.c_ptr[c + 1]; ++e) {
            int v = P.c_vars[e];
            int vp = v_fill[v]++;
            P.v2c_edge[vp] = e;
        }
    }
    return P;
}

struct Params {
    int pre_iters = 200;
    int num_relays = 10;
    int iters_per_relay = 200;
    std::pair<int64_t, int64_t> gamma0 = {7, 20};
    std::pair<int64_t, int64_t> gamma_min = {1, 5};
    std::pair<int64_t, int64_t> gamma_max = {3, 5};
    std::pair<int64_t, int64_t> alpha = {3, 4};
    int stop_n_solutions = 1;
    std::string schedule = "serial"; // "serial" or "parallel"
    int64_t cap_msg = -1;
    std::string stage2 = "none"; // "none", "osd_0", "osd_cs_10", "osd_e_10", "all"
    int osd_depth = 10;
    bool fast_s1 = false;
};

struct DerivedFixed {
    int64_t cap = 0;
    int64_t g_den = 0;
    int64_t g0_num = 0;
    int64_t g_min_num = 0;
    int64_t g_max_num = 0;
    int64_t a_num = 0;
    int64_t a_den = 0;
    bool a_is_one = false;
    int a_shift = -1;
    int g_shift = -1;
    int64_t g_mask = 0;
    bool use_i32 = false;
    std::vector<int64_t> l0_clamped;
    std::vector<int32_t> l0_clamped_i32;
};

static DerivedFixed derive_and_guard(const Problem &P, const Params &pr) {
    if (pr.schedule != "serial" && pr.schedule != "parallel") {
        throw std::runtime_error("INVALID-BP-SCHEDULE: " + pr.schedule);
    }
    if (pr.alpha.first <= 0 || pr.alpha.first > pr.alpha.second) {
        throw std::runtime_error("INVALID-NMS-ALPHA");
    }
    DerivedFixed df;
    if (pr.cap_msg <= 0 && P.max_abs_l0 > (I62_LIMIT / 32)) {
        throw std::runtime_error("FIXED-POINT-OVERFLOW-RISK: max |L0| * 32 exceeds 2^62 bound");
    }
    df.cap = (pr.cap_msg > 0) ? pr.cap_msg : (P.max_abs_l0 * 32);
    if (df.cap < P.max_abs_l0) throw std::runtime_error("FIXED-POINT-OVERFLOW-RISK: cap < max |L0|");
    int64_t lcm_d = lcm_i64(lcm_i64(pr.gamma0.second, pr.gamma_min.second), pr.gamma_max.second);
    if (lcm_d > (I62_LIMIT / 256)) throw std::runtime_error("FIXED-POINT-OVERFLOW-RISK: g_den overflow");
    df.g_den = 256 * lcm_d;
    auto mul_scale_i64 = [](int64_t num, int64_t scale) -> int64_t {
        __int128 prod = static_cast<__int128>(num) * static_cast<__int128>(scale);
        if (prod >= static_cast<__int128>(I62_LIMIT) || prod < -static_cast<__int128>(I62_LIMIT)) {
            throw std::runtime_error("FIXED-POINT-OVERFLOW-RISK: gamma numerator exceeds 2^62");
        }
        return static_cast<int64_t>(prod);
    };
    df.g0_num = mul_scale_i64(pr.gamma0.first, df.g_den / pr.gamma0.second);
    df.g_min_num = mul_scale_i64(pr.gamma_min.first, df.g_den / pr.gamma_min.second);
    df.g_max_num = mul_scale_i64(pr.gamma_max.first, df.g_den / pr.gamma_max.second);
    if (df.g_min_num > df.g_max_num) throw std::runtime_error("INVALID-GAMMA-WINDOW");
    df.a_num = pr.alpha.first;
    df.a_den = pr.alpha.second;
    df.a_is_one = (df.a_num == df.a_den);
    df.a_shift = pow2_shift(df.a_den);
    df.g_shift = pow2_shift(df.g_den);
    df.g_mask = (df.g_shift >= 0) ? ((int64_t{1} << df.g_shift) - 1) : 0;

    uint64_t max_g = std::max({
        abs_u64_diff_g(df.g_den, df.g0_num),
        abs_u64_diff_g(df.g_den, df.g_min_num),
        abs_u64_diff_g(df.g_den, df.g_max_num),
    });
    auto mul_ge_limit = [&](uint64_t a, uint64_t b) -> bool {
        return static_cast<unsigned __int128>(a) * static_cast<unsigned __int128>(b) >=
               static_cast<unsigned __int128>(I62_LIMIT);
    };
    __int128 sum_abs_l0 = 0;
    for (int v = 0; v < P.n; ++v) sum_abs_l0 += (P.weights[v] < 0 ? -static_cast<__int128>(P.weights[v]) : static_cast<__int128>(P.weights[v]));
    if (df.g_den >= I62_LIMIT ||
        df.a_den >= I62_LIMIT ||
        sum_abs_l0 >= static_cast<__int128>(I62_LIMIT) ||
        mul_ge_limit(static_cast<uint64_t>(P.n), static_cast<uint64_t>(df.cap)) ||
        mul_ge_limit(max_g, static_cast<uint64_t>(df.cap)) ||
        mul_ge_limit(static_cast<uint64_t>(df.a_den), static_cast<uint64_t>(df.cap) + 1ULL) ||
        mul_ge_limit(2ULL * static_cast<uint64_t>(df.a_num), static_cast<uint64_t>(df.cap) + 1ULL) ||
        mul_ge_limit(static_cast<uint64_t>(P.max_col_deg + 1), static_cast<uint64_t>(df.cap)) ||
        mul_ge_limit(static_cast<uint64_t>(P.max_check_deg + 1), static_cast<uint64_t>(df.cap)) ||
        df.cap + 1 >= I62_LIMIT) {
        throw std::runtime_error("FIXED-POINT-OVERFLOW-RISK: exceeds 2^62 bound");
    }

    // Guarded int32_t storage fast path (all multiplications & updates computed in int64_t).
    df.use_i32 = (df.cap <= (int64_t{1} << 28)) &&
                 (static_cast<__int128>(P.max_col_deg + 4) * static_cast<__int128>(df.cap) < (static_cast<__int128>(1) << 30));

    df.l0_clamped.resize(P.n);
    if (df.use_i32) df.l0_clamped_i32.resize(P.n);
    for (int v = 0; v < P.n; ++v) {
        int64_t c = clamp_i64(P.weights[v], -df.cap, df.cap);
        df.l0_clamped[v] = c;
        if (df.use_i32) df.l0_clamped_i32[v] = static_cast<int32_t>(c);
    }
    return df;
}

static inline int compare_bitmask_lex(const std::vector<uint8_t> &a, const std::vector<uint8_t> &b) {
    for (int j = static_cast<int>(a.size()) - 1; j >= 0; --j) {
        if (a[j] != b[j]) return (a[j] < b[j]) ? -1 : 1;
    }
    return 0;
}

static inline std::vector<uint8_t> compute_obs_bits(const Problem &P, const std::vector<uint8_t> &e) {
    std::vector<uint8_t> obs(P.k_obs, 0);
    for (int v = 0; v < P.n; ++v) {
        if (e[v]) {
            for (int op = P.obs_ptr[v]; op < P.obs_ptr[v + 1]; ++op) {
                obs[P.obs_ids[op]] ^= 1;
            }
        }
    }
    return obs;
}

static inline int count_unsat_syn(const Problem &P, const std::vector<uint8_t> &e, const std::vector<uint8_t> &syn) {
    int unsat = 0;
    for (int c = 0; c < P.m; ++c) {
        uint8_t par = syn[c];
        for (int cp = P.c_ptr[c]; cp < P.c_ptr[c + 1]; ++cp) {
            if (e[P.c_vars[cp]]) par ^= 1;
        }
        unsat += par;
    }
    return unsat;
}

static inline int count_unsat_syn_sparse(
    const Problem &P,
    const std::vector<int> &active_v,
    const std::vector<uint8_t> &syn,
    std::vector<uint8_t> &syn_buf
) {
    syn_buf.assign(syn.begin(), syn.end());
    for (int v : active_v) {
        for (int vp = P.v_ptr[v]; vp < P.v_ptr[v + 1]; ++vp) {
            syn_buf[P.v_checks[vp]] ^= 1;
        }
    }
    int unsat = 0;
    for (int c = 0; c < P.m; ++c) unsat += syn_buf[c];
    return unsat;
}

template <typename MsgT>
struct BpWorkspace {
    std::vector<MsgT> m_prev;
    std::vector<int64_t> gammas;
    std::vector<MsgT> msg_c2v;
    std::vector<MsgT> msg_v2c;
    std::vector<MsgT> lam_vec;
    std::vector<MsgT> prev_lam;
    std::vector<MsgT> l_post;
    std::vector<MsgT> best_post;
    std::vector<MsgT> v2c_buf;
    std::vector<uint8_t> syn_buf;
    std::vector<int> active_v;
    std::vector<uint8_t> best_e;
    std::vector<uint8_t> cur_e;
};

struct Workspace {
    BpWorkspace<int64_t> bp64;
    BpWorkspace<int32_t> bp32;
};

struct RelayResult {
    bool converged = false;
    int leg_converged = -1;
    int iter_converged = -1;
    int total_iters = 0;
    int solutions_found = 0;
    int min_unsat = 0;
    int64_t soft_weight = 0;
    int hamming_weight = 0;
    std::vector<uint8_t> error_mask;
    std::vector<int64_t> best_post;
    bool has_iter0_hw = false;
    int64_t iter0_hw = 0;
    std::vector<int64_t> post_iter0;
    std::vector<int> flip_counts;
    int legs_run = 0;
    int valid_legs = 0;
};

template <typename MsgT>
static RelayResult run_relay_dmem_impl(
    const Problem &P,
    const DerivedFixed &df,
    const Params &pr,
    const std::vector<uint8_t> &syn,
    uint64_t seed,
    BpWorkspace<MsgT> &wb,
    bool need_post_on_conv,
    const std::vector<MsgT> &l0_typed,
    bool track_sf = false
) {
    const int m = P.m;
    const int n = P.n;
    const int nnz = static_cast<int>(P.c_vars.size());
    RelayResult out;

    bool syn_zero = true;
    for (int c = 0; c < m; ++c) {
        if (syn[c]) { syn_zero = false; break; }
    }
    if (syn_zero) {
        out.error_mask.assign(n, 0);
        out.converged = true;
        out.leg_converged = 0;
        out.iter_converged = 0;
        out.solutions_found = 1;
        if (need_post_on_conv) out.best_post = df.l0_clamped;
        return out;
    }

    wb.m_prev = l0_typed;
    wb.gammas.resize(n);
    wb.msg_c2v.resize(nnz);
    if (pr.schedule != "serial") wb.msg_v2c.resize(nnz);
    wb.lam_vec.resize(n);
    wb.prev_lam.resize(n);
    wb.l_post.resize(n);
    if (!(pr.fast_s1 && !need_post_on_conv)) wb.best_post = l0_typed;
    wb.v2c_buf.resize(P.max_check_deg);
    wb.syn_buf.resize(m);
    wb.active_v.clear();

    bool has_sol = false;
    int64_t best_sw = 0;
    int best_hw = 0;
    std::vector<int> best_active;
    int best_leg = -1;
    int best_it = -1;
    int sol_count = 0;
    int best_unsat = m + 1;
    int total_iters = 0;
    std::vector<uint8_t> prev_hard_sf;
    if (track_sf) {
        out.flip_counts.assign(n, 0);
        prev_hard_sf.assign(n, 0);
    }

    auto compare_active_lex = [&](const std::vector<int> &a, const std::vector<int> &b) -> int {
        // Both vectors are strictly ascending; compare unsigned integers sum 2^v (MSB to LSB).
        int ia = static_cast<int>(a.size()) - 1;
        int ib = static_cast<int>(b.size()) - 1;
        while (ia >= 0 && ib >= 0) {
            if (a[ia] != b[ib]) return (a[ia] < b[ib]) ? -1 : 1;
            --ia;
            --ib;
        }
        if (ia != ib) return (ia < ib) ? -1 : 1;
        return 0;
    };

    auto consider_solution = [&](int leg_id, int it) {
        int64_t sw = 0;
        int hw = static_cast<int>(wb.active_v.size());
        for (int v : wb.active_v) sw += P.weights[v];
        sol_count += 1;
        if (!has_sol ||
            sw < best_sw ||
            (sw == best_sw && hw < best_hw) ||
            (sw == best_sw && hw == best_hw && compare_active_lex(wb.active_v, best_active) < 0)) {
            has_sol = true;
            best_sw = sw;
            best_hw = hw;
            best_active = wb.active_v;
            best_leg = leg_id;
            best_it = it;
        }
    };

    const uint64_t span = static_cast<uint64_t>(df.g_max_num) - static_cast<uint64_t>(df.g_min_num) + 1ULL;
    const bool serial = (pr.schedule == "serial");
    const bool a_is_one = df.a_is_one;
    const int a_shift = df.a_shift;
    const int g_shift = df.g_shift;
    const int64_t g_mask = df.g_mask;
    const int64_t g_den = df.g_den;
    const int64_t a_num = df.a_num;
    const int64_t a_den = df.a_den;
    const int64_t cap = df.cap;
    const bool skip_best_post = pr.fast_s1 && !need_post_on_conv;
    auto scale_mag = [&](int64_t best_mag) -> int64_t {
        if (a_is_one) return (best_mag > cap) ? cap : best_mag;
        int64_t sc = (a_shift >= 0) ? ((a_num * best_mag) >> a_shift) : ((a_num * best_mag) / a_den);
        return (sc > cap) ? cap : sc;
    };
    auto div_g = [&](int64_t num) -> int64_t {
        return (g_shift >= 0) ? floor_div_pow2(num, g_shift, g_mask) : floor_div_pos(num, g_den);
    };

    for (int leg_id = 0; leg_id <= pr.num_relays; ++leg_id) {
        const bool leg0_g0 = (leg_id == 0 && df.g0_num == 0);
        int n_iters = (leg_id == 0) ? pr.pre_iters : pr.iters_per_relay;
        if (n_iters <= 0) continue;
        if (track_sf) out.legs_run = leg_id + 1;

        if (leg_id == 0) {
            std::fill(wb.gammas.begin(), wb.gammas.end(), df.g0_num);
        } else if (span == 1ULL) {
            std::fill(wb.gammas.begin(), wb.gammas.end(), df.g_min_num);
        } else {
            uint64_t leg_mix = seed ^ (static_cast<uint64_t>(leg_id) * 0x9e3779b97f4a7c15ULL);
            for (int v = 0; v < n; ++v) {
                uint64_t word = splitmix64(leg_mix ^ static_cast<uint64_t>(v + 1));
                wb.gammas[v] = df.g_min_num + static_cast<int64_t>(word % span);
            }
        }

        std::fill(wb.msg_c2v.begin(), wb.msg_c2v.end(), MsgT{0});

        if (!serial) {
            if (leg0_g0) {
                for (int v = 0; v < n; ++v) wb.lam_vec[v] = l0_typed[v];
            } else {
                for (int v = 0; v < n; ++v) {
                    int64_t g = wb.gammas[v];
                    wb.lam_vec[v] = static_cast<MsgT>(clamp_i64(
                        div_g((g_den - g) * df.l0_clamped[v] + g * static_cast<int64_t>(wb.m_prev[v])),
                        -cap, cap
                    ));
                }
            }
            for (int c = 0; c < m; ++c) {
                for (int e = P.c_ptr[c]; e < P.c_ptr[c + 1]; ++e) {
                    wb.msg_v2c[e] = wb.lam_vec[P.c_vars[e]];
                }
            }
            for (int it = 1; it <= n_iters; ++it) {
                total_iters += 1;
                if (!leg0_g0) {
                    for (int v = 0; v < n; ++v) {
                        int64_t g = wb.gammas[v];
                        wb.lam_vec[v] = static_cast<MsgT>(clamp_i64(
                            div_g((g_den - g) * df.l0_clamped[v] + g * static_cast<int64_t>(wb.m_prev[v])),
                            -cap, cap
                        ));
                    }
                }
                for (int c = 0; c < m; ++c) {
                    int beg = P.c_ptr[c], end = P.c_ptr[c + 1];
                    if (beg == end) continue;
                    int total_neg = syn[c];
                    int64_t min1 = df.cap + 1, min2 = df.cap + 1;
                    int min1_idx = -1;
                    for (int e = beg; e < end; ++e) {
                        int64_t val = static_cast<int64_t>(wb.msg_v2c[e]);
                        int64_t mag = val;
                        if (val < 0) { total_neg ^= 1; mag = -val; }
                        if (mag < min1) { min2 = min1; min1 = mag; min1_idx = e; }
                        else if (mag < min2) { min2 = mag; }
                    }
                    for (int e = beg; e < end; ++e) {
                        int64_t val = static_cast<int64_t>(wb.msg_v2c[e]);
                        int other_neg = total_neg ^ (val < 0 ? 1 : 0);
                        int64_t best_mag = (e == min1_idx) ? min2 : min1;
                        int64_t sc = scale_mag(best_mag);
                        wb.msg_c2v[e] = static_cast<MsgT>(other_neg ? -sc : sc);
                    }
                }
                wb.active_v.clear();
                for (int v = 0; v < n; ++v) {
                    int64_t tot = static_cast<int64_t>(wb.lam_vec[v]);
                    for (int vp = P.v_ptr[v]; vp < P.v_ptr[v + 1]; ++vp) {
                        tot += static_cast<int64_t>(wb.msg_c2v[P.v2c_edge[vp]]);
                    }
                    wb.l_post[v] = static_cast<MsgT>(tot);
                    wb.m_prev[v] = static_cast<MsgT>(clamp_i64(tot, -df.cap, df.cap));
                    if (tot < 0) wb.active_v.push_back(v);
                }
                if (track_sf) {
                    if (leg_id == 0 && it == 1) {
                        int64_t ih = 0;
                        out.post_iter0.resize(n);
                        for (int v = 0; v < n; ++v) {
                            int64_t pv = static_cast<int64_t>(wb.l_post[v]);
                            out.post_iter0[v] = pv;
                            uint8_t b = (pv < 0) ? 1u : 0u;
                            prev_hard_sf[v] = b;
                            ih += b;
                        }
                        out.iter0_hw = ih;
                        out.has_iter0_hw = true;
                    } else {
                        for (int v = 0; v < n; ++v) {
                            uint8_t b = (wb.l_post[v] < 0) ? 1u : 0u;
                            if (b != prev_hard_sf[v]) { out.flip_counts[v] += 1; prev_hard_sf[v] = b; }
                        }
                    }
                }
                int unsat = count_unsat_syn_sparse(P, wb.active_v, syn, wb.syn_buf);
                if (unsat < best_unsat) {
                    best_unsat = unsat;
                    if (!skip_best_post) wb.best_post = wb.l_post;
                }
                if (unsat == 0) {
                    if (track_sf) out.valid_legs += 1;
                    consider_solution(leg_id, it);
                    break;
                }
                for (int v = 0; v < n; ++v) {
                    int64_t tot = static_cast<int64_t>(wb.l_post[v]);
                    for (int vp = P.v_ptr[v]; vp < P.v_ptr[v + 1]; ++vp) {
                        int e = P.v2c_edge[vp];
                        wb.msg_v2c[e] = static_cast<MsgT>(clamp_i64(tot - static_cast<int64_t>(wb.msg_c2v[e]), -df.cap, df.cap));
                    }
                }
            }
        } else {
            std::fill(wb.prev_lam.begin(), wb.prev_lam.end(), MsgT{0});
            std::fill(wb.l_post.begin(), wb.l_post.end(), MsgT{0});
            for (int it = 1; it <= n_iters; ++it) {
                total_iters += 1;
                if (leg0_g0) {
                    if (it == 1) {
                        for (int v = 0; v < n; ++v) {
                            wb.l_post[v] = l0_typed[v];
                            wb.prev_lam[v] = l0_typed[v];
                        }
                    }
                } else {
                    for (int v = 0; v < n; ++v) {
                        int64_t g = wb.gammas[v];
                        int64_t lam = clamp_i64(
                            div_g((g_den - g) * df.l0_clamped[v] + g * static_cast<int64_t>(wb.m_prev[v])),
                            -cap, cap
                        );
                        int64_t next_lp = static_cast<int64_t>(wb.l_post[v]) + (lam - static_cast<int64_t>(wb.prev_lam[v]));
                        wb.l_post[v] = static_cast<MsgT>(next_lp);
                        wb.prev_lam[v] = static_cast<MsgT>(lam);
                    }
                }
                for (int c = 0; c < m; ++c) {
                    int beg = P.c_ptr[c], end = P.c_ptr[c + 1];
                    if (beg == end) continue;
                    int total_neg = syn[c];
                    int64_t min1 = df.cap + 1, min2 = df.cap + 1;
                    int min1_idx = -1;
                    for (int e = beg; e < end; ++e) {
                        int v = P.c_vars[e];
                        int64_t val = clamp_i64(static_cast<int64_t>(wb.l_post[v]) - static_cast<int64_t>(wb.msg_c2v[e]), -df.cap, df.cap);
                        wb.v2c_buf[e - beg] = static_cast<MsgT>(val);
                        int64_t mag = val;
                        if (val < 0) { total_neg ^= 1; mag = -val; }
                        if (mag < min1) { min2 = min1; min1 = mag; min1_idx = e; }
                        else if (mag < min2) { min2 = mag; }
                    }
                    for (int e = beg; e < end; ++e) {
                        int v = P.c_vars[e];
                        int64_t val = static_cast<int64_t>(wb.v2c_buf[e - beg]);
                        int other_neg = total_neg ^ (val < 0 ? 1 : 0);
                        int64_t best_mag = (e == min1_idx) ? min2 : min1;
                        int64_t sc = scale_mag(best_mag);
                        int64_t new_c2v = other_neg ? -sc : sc;
                        int64_t next_lp = static_cast<int64_t>(wb.l_post[v]) + (new_c2v - static_cast<int64_t>(wb.msg_c2v[e]));
                        wb.l_post[v] = static_cast<MsgT>(next_lp);
                        wb.msg_c2v[e] = static_cast<MsgT>(new_c2v);
                    }
                }
                wb.active_v.clear();
                for (int v = 0; v < n; ++v) {
                    int64_t tot = static_cast<int64_t>(wb.l_post[v]);
                    wb.m_prev[v] = static_cast<MsgT>(clamp_i64(tot, -df.cap, df.cap));
                    if (tot < 0) wb.active_v.push_back(v);
                }
                if (track_sf) {
                    if (leg_id == 0 && it == 1) {
                        int64_t ih = 0;
                        out.post_iter0.resize(n);
                        for (int v = 0; v < n; ++v) {
                            int64_t pv = static_cast<int64_t>(wb.l_post[v]);
                            out.post_iter0[v] = pv;
                            uint8_t b = (pv < 0) ? 1u : 0u;
                            prev_hard_sf[v] = b;
                            ih += b;
                        }
                        out.iter0_hw = ih;
                        out.has_iter0_hw = true;
                    } else {
                        for (int v = 0; v < n; ++v) {
                            uint8_t b = (wb.l_post[v] < 0) ? 1u : 0u;
                            if (b != prev_hard_sf[v]) { out.flip_counts[v] += 1; prev_hard_sf[v] = b; }
                        }
                    }
                }
                int unsat = count_unsat_syn_sparse(P, wb.active_v, syn, wb.syn_buf);
                if (unsat < best_unsat) {
                    best_unsat = unsat;
                    if (!skip_best_post) wb.best_post = wb.l_post;
                }
                if (unsat == 0) {
                    if (track_sf) out.valid_legs += 1;
                    consider_solution(leg_id, it);
                    break;
                }
            }
        }
        if (sol_count >= pr.stop_n_solutions) break;
    }

    out.total_iters = total_iters;
    out.solutions_found = sol_count;
    if (has_sol) {
        out.converged = true;
        out.leg_converged = best_leg;
        out.iter_converged = best_it;
        out.min_unsat = 0;
        out.soft_weight = best_sw;
        out.hamming_weight = best_hw;
        out.error_mask.assign(n, 0);
        for (int v : best_active) out.error_mask[v] = 1;
        if (need_post_on_conv) {
            out.best_post.resize(n);
            for (int v = 0; v < n; ++v) out.best_post[v] = static_cast<int64_t>(wb.best_post[v]);
        }
    } else {
        out.converged = false;
        out.min_unsat = best_unsat;
        if (skip_best_post) {
            out.error_mask.assign(n, 0);
            out.best_post.clear();
            out.soft_weight = 0;
            out.hamming_weight = 0;
        } else {
            int64_t sw = 0;
            int hw = 0;
            out.error_mask.assign(n, 0);
            out.best_post.resize(n);
            for (int v = 0; v < n; ++v) {
                int64_t bp = static_cast<int64_t>(wb.best_post[v]);
                out.best_post[v] = bp;
                if (bp < 0) {
                    out.error_mask[v] = 1;
                    sw += P.weights[v];
                    hw += 1;
                }
            }
            out.soft_weight = sw;
            out.hamming_weight = hw;
        }
    }
    return out;
}

static RelayResult run_relay_dmem(
    const Problem &P,
    const DerivedFixed &df,
    const Params &pr,
    const std::vector<uint8_t> &syn,
    uint64_t seed,
    Workspace &wb,
    bool need_post_on_conv = false,
    bool track_sf = false
) {
    if (df.use_i32) {
        return run_relay_dmem_impl<int32_t>(P, df, pr, syn, seed, wb.bp32, need_post_on_conv, df.l0_clamped_i32, track_sf);
    }
    return run_relay_dmem_impl<int64_t>(P, df, pr, syn, seed, wb.bp64, need_post_on_conv, df.l0_clamped, track_sf);
}

// Reusable OSD workspace with syndrome-span early termination, lazy basis_deps, and bcol_hi/bdep_hi bounds.
struct OsdWorkspace {
    int m = 0;
    int rw = 0;
    std::vector<int> piv_row_of_bit;
    std::vector<int> bcol_hi;
    std::vector<int> bdep_hi;
    std::vector<int> piv_orig_col;
    std::vector<int> touched_piv_bits;
    std::vector<uint64_t> basis_cols;
    std::vector<uint64_t> basis_deps;
    std::vector<int> order;
    std::vector<int> free_orig_cols;
    std::vector<uint64_t> free_deps;
    std::vector<uint64_t> cur_col;
    std::vector<uint64_t> cur_dep;
    std::vector<int> touched_pivs;
    std::vector<uint64_t> rhs;
    std::vector<uint64_t> x_piv;
    std::vector<uint64_t> cur_piv;

    void ensure_init(int m_in, int n_in) {
        int rw_in = std::max(1, (m_in + 63) >> 6);
        if (m == m_in && rw == rw_in && static_cast<int>(order.size()) == n_in) return;
        m = m_in;
        rw = rw_in;
        piv_row_of_bit.assign(m, -1);
        bcol_hi.assign(m, -1);
        bdep_hi.assign(m, -1);
        basis_cols.assign(static_cast<size_t>(m) * rw, 0ULL);
        basis_deps.assign(static_cast<size_t>(m) * rw, 0ULL);
        piv_orig_col.clear();
        piv_orig_col.reserve(m);
        touched_piv_bits.clear();
        touched_piv_bits.reserve(m);
        order.resize(n_in);
        cur_col.assign(rw, 0ULL);
        cur_dep.assign(rw, 0ULL);
        touched_pivs.reserve(m);
        rhs.assign(rw, 0ULL);
        x_piv.assign(rw, 0ULL);
        cur_piv.assign(rw, 0ULL);
    }

    void reset_basis() {
        for (int b : touched_piv_bits) {
            int chi = bcol_hi[b];
            if (chi >= 0) {
                uint64_t *bcol = &basis_cols[static_cast<size_t>(b) * rw];
                for (int w = (b >> 6); w <= chi; ++w) bcol[w] = 0ULL;
                bcol_hi[b] = -1;
            }
            int dhi = bdep_hi[b];
            if (dhi >= 0) {
                uint64_t *bdep = &basis_deps[static_cast<size_t>(b) * rw];
                for (int w = 0; w <= dhi; ++w) bdep[w] = 0ULL;
                bdep_hi[b] = -1;
            }
            piv_row_of_bit[b] = -1;
        }
        touched_piv_bits.clear();
        piv_orig_col.clear();
        free_orig_cols.clear();
    }
};

static inline int find_lsb_from(const std::vector<uint64_t> &vec, int start_w, int rw) {
    for (int w = start_w; w < rw; ++w) {
        if (vec[w]) return (w << 6) + __builtin_ctzll(vec[w]);
    }
    return -1;
}

struct OsdCandidateOut {
    bool ok = false;
    int64_t sw = 0;
    int hw = 0;
    int cands = 0;
    std::vector<uint8_t> e;
};

static OsdCandidateOut eval_osd_mode_from_basis(
    const Problem &P,
    const OsdWorkspace &ow,
    const std::string &mode,
    int depth_arg
) {
    OsdCandidateOut res;
    res.ok = true;
    const int rw = ow.rw;
    const int n = P.n;
    const int nf_avail = static_cast<int>(ow.free_orig_cols.size());
    const int nf = (mode == "osd_0") ? 0 :
                   (mode == "osd_e_10" ? std::min(nf_avail, depth_arg) :
                    std::min(nf_avail, std::max(depth_arg * 2, 60)));

    auto eval_cand = [&](const std::vector<uint64_t> &piv_bits, const std::vector<int> &f_chosen,
                         int64_t &sw_out, int &hw_out) {
        sw_out = 0;
        hw_out = 0;
        for (int w = 0; w < rw; ++w) {
            uint64_t mw = piv_bits[w];
            while (mw) {
                int p = (w << 6) + __builtin_ctzll(mw);
                mw &= (mw - 1);
                sw_out += P.weights[ow.piv_orig_col[p]];
                hw_out += 1;
            }
        }
        for (int fi : f_chosen) {
            sw_out += P.weights[ow.free_orig_cols[fi]];
            hw_out += 1;
        }
    };

    auto materialize = [&](const std::vector<uint64_t> &piv_bits, const std::vector<int> &f_chosen,
                           std::vector<uint8_t> &dst) {
        dst.assign(n, 0);
        for (int w = 0; w < rw; ++w) {
            uint64_t mw = piv_bits[w];
            while (mw) {
                int p = (w << 6) + __builtin_ctzll(mw);
                mw &= (mw - 1);
                dst[ow.piv_orig_col[p]] = 1;
            }
        }
        for (int fi : f_chosen) dst[ow.free_orig_cols[fi]] = 1;
    };

    std::vector<uint64_t> best_piv = ow.x_piv;
    std::vector<int> best_free;
    int64_t best_sw = 0;
    int best_hw = 0;
    eval_cand(best_piv, best_free, best_sw, best_hw);
    int cands = 1;
    std::vector<uint8_t> tmp_best_e, tmp_cand_e;
    bool best_mat = false;

    auto try_candidate = [&](const std::vector<uint64_t> &cand_piv, const std::vector<int> &cand_f) {
        cands += 1;
        int64_t csw = 0;
        int chw = 0;
        eval_cand(cand_piv, cand_f, csw, chw);
        if (csw < best_sw || (csw == best_sw && chw < best_hw)) {
            best_sw = csw;
            best_hw = chw;
            best_piv = cand_piv;
            best_free = cand_f;
            best_mat = false;
        } else if (csw == best_sw && chw == best_hw) {
            if (!best_mat) { materialize(best_piv, best_free, tmp_best_e); best_mat = true; }
            materialize(cand_piv, cand_f, tmp_cand_e);
            if (compare_bitmask_lex(tmp_cand_e, tmp_best_e) < 0) {
                best_piv = cand_piv;
                best_free = cand_f;
                tmp_best_e.swap(tmp_cand_e);
            }
        }
    };

    std::vector<uint64_t> cur_piv(rw);
    if (mode == "osd_cs_10" && nf > 0) {
        for (int f1 = 0; f1 < nf; ++f1) {
            const uint64_t *fd1 = &ow.free_deps[static_cast<size_t>(f1) * rw];
            for (int w = 0; w < rw; ++w) cur_piv[w] = ow.x_piv[w] ^ fd1[w];
            try_candidate(cur_piv, {f1});
        }
        int dp = std::min(nf, depth_arg);
        for (int f1 = 0; f1 < dp; ++f1) {
            const uint64_t *fd1 = &ow.free_deps[static_cast<size_t>(f1) * rw];
            for (int f2 = f1 + 1; f2 < dp; ++f2) {
                const uint64_t *fd2 = &ow.free_deps[static_cast<size_t>(f2) * rw];
                for (int w = 0; w < rw; ++w) cur_piv[w] = ow.x_piv[w] ^ fd1[w] ^ fd2[w];
                try_candidate(cur_piv, {f1, f2});
            }
        }
    } else if (mode == "osd_e_10" && nf > 0) {
        if (nf > 20) throw std::runtime_error("OSD-E depth capped at 20");
        uint32_t total_masks = 1u << nf;
        std::vector<int> chosen;
        chosen.reserve(nf);
        for (uint32_t mask = 1u; mask < total_masks; ++mask) {
            cur_piv = ow.x_piv;
            chosen.clear();
            uint32_t mm = mask;
            while (mm) {
                int fi = __builtin_ctz(mm);
                mm &= (mm - 1u);
                chosen.push_back(fi);
                const uint64_t *fd = &ow.free_deps[static_cast<size_t>(fi) * rw];
                for (int w = 0; w < rw; ++w) cur_piv[w] ^= fd[w];
            }
            try_candidate(cur_piv, chosen);
        }
    }

    if (best_mat) res.e.swap(tmp_best_e);
    else materialize(best_piv, best_free, res.e);
    res.sw = best_sw;
    res.hw = best_hw;
    res.cands = cands;
    return res;
}

static bool build_osd_basis_early_stop(
    const Problem &P,
    const std::vector<uint8_t> &syn,
    const std::vector<int64_t> &post,
    int n_keep_free,
    OsdWorkspace &ow,
    int &out_rank
) {
    const int m = P.m;
    const int n = P.n;
    ow.ensure_init(m, n);
    ow.reset_basis();
    const int rw = ow.rw;

    std::iota(ow.order.begin(), ow.order.end(), 0);
    std::sort(ow.order.begin(), ow.order.end(), [&](int a, int b) {
        if (post[a] != post[b]) return post[a] < post[b];
        return a < b;
    });

    ow.free_orig_cols.reserve(n_keep_free);
    ow.free_deps.assign(static_cast<size_t>(n_keep_free) * rw, 0ULL);

    std::fill(ow.rhs.begin(), ow.rhs.end(), 0ULL);
    std::fill(ow.x_piv.begin(), ow.x_piv.end(), 0ULL);
    for (int c = 0; c < m; ++c) {
        if (syn[c]) ow.rhs[c >> 6] |= (1ULL << (c & 63));
    }
    int rhs_lsb = find_lsb_from(ow.rhs, 0, rw);

    int rank = 0;
    for (int idx = 0; idx < n; ++idx) {
        if (rhs_lsb == -1 && static_cast<int>(ow.free_orig_cols.size()) >= n_keep_free) {
            break;
        }
        int col_j = ow.order[idx];
        int vp_beg = P.v_ptr[col_j], vp_end = P.v_ptr[col_j + 1];
        int col_hi = -1;
        int col_w0 = rw;
        for (int vp = vp_beg; vp < vp_end; ++vp) {
            int r = P.v_checks[vp];
            int rw_i = r >> 6;
            ow.cur_col[rw_i] |= (1ULL << (r & 63));
            if (rw_i < col_w0) col_w0 = rw_i;
            if (rw_i > col_hi) col_hi = rw_i;
        }

        ow.touched_pivs.clear();
        int lsb = -1;
        for (int w = col_w0; w <= col_hi; ++w) {
            while (ow.cur_col[w]) {
                int b = (w << 6) + __builtin_ctzll(ow.cur_col[w]);
                if (ow.piv_row_of_bit[b] >= 0) {
                    ow.touched_pivs.push_back(b);
                    const uint64_t *bcol = &ow.basis_cols[static_cast<size_t>(b) * rw];
                    int hi = ow.bcol_hi[b];
                    if (hi > col_hi) col_hi = hi;
                    for (int ww = w; ww <= hi; ++ww) ow.cur_col[ww] ^= bcol[ww];
                } else {
                    lsb = b;
                    break;
                }
            }
            if (lsb >= 0) break;
        }

        const bool need_free = (static_cast<int>(ow.free_orig_cols.size()) < n_keep_free);
        if (lsb >= 0 || need_free) {
            // Lazy dependency reconstruction ONLY when column becomes a pivot or kept free column.
            int dhi = -1;
            for (int b : ow.touched_pivs) {
                const uint64_t *bdep = &ow.basis_deps[static_cast<size_t>(b) * rw];
                int bd_hi = ow.bdep_hi[b];
                if (bd_hi > dhi) dhi = bd_hi;
                for (int ww = 0; ww <= bd_hi; ++ww) ow.cur_dep[ww] ^= bdep[ww];
            }
            if (lsb >= 0) {
                int p = rank++;
                ow.piv_row_of_bit[lsb] = p;
                ow.touched_piv_bits.push_back(lsb);
                ow.piv_orig_col.push_back(col_j);

                uint64_t *dcol = &ow.basis_cols[static_cast<size_t>(lsb) * rw];
                int new_chi = lsb >> 6;
                for (int ww = (lsb >> 6); ww <= col_hi; ++ww) {
                    uint64_t v = ow.cur_col[ww];
                    dcol[ww] = v;
                    ow.cur_col[ww] = 0ULL;
                    if (v) new_chi = ww;
                }
                ow.bcol_hi[lsb] = new_chi;

                int p_w = p >> 6;
                ow.cur_dep[p_w] |= (1ULL << (p & 63));
                if (p_w > dhi) dhi = p_w;
                uint64_t *ddep = &ow.basis_deps[static_cast<size_t>(lsb) * rw];
                int new_dhi = -1;
                for (int ww = 0; ww <= dhi; ++ww) {
                    uint64_t v = ow.cur_dep[ww];
                    ddep[ww] = v;
                    ow.cur_dep[ww] = 0ULL;
                    if (v) new_dhi = ww;
                }
                ow.bdep_hi[lsb] = new_dhi;

                // Incrementally reduce rhs if new pivot hits rhs_lsb.
                if (lsb == rhs_lsb) {
                    while (rhs_lsb >= 0 && ow.piv_row_of_bit[rhs_lsb] >= 0) {
                        int b = rhs_lsb;
                        int w0 = b >> 6;
                        const uint64_t *bc = &ow.basis_cols[static_cast<size_t>(b) * rw];
                        const uint64_t *bd = &ow.basis_deps[static_cast<size_t>(b) * rw];
                        int bchi = ow.bcol_hi[b];
                        int bdhi = ow.bdep_hi[b];
                        for (int ww = w0; ww <= bchi; ++ww) ow.rhs[ww] ^= bc[ww];
                        for (int ww = 0; ww <= bdhi; ++ww) ow.x_piv[ww] ^= bd[ww];
                        rhs_lsb = find_lsb_from(ow.rhs, w0, rw);
                    }
                }
            } else {
                int fi = static_cast<int>(ow.free_orig_cols.size());
                ow.free_orig_cols.push_back(col_j);
                uint64_t *fdep = &ow.free_deps[static_cast<size_t>(fi) * rw];
                for (int ww = 0; ww <= dhi; ++ww) {
                    fdep[ww] = ow.cur_dep[ww];
                    ow.cur_dep[ww] = 0ULL;
                }
                // cur_col is already all zeros since lsb < 0.
            }
        }
        // If lsb < 0 and !need_free, cur_col is already all zeros and cur_dep was never modified!
    }

    out_rank = rank;
    return (rhs_lsb == -1);
}

static bool run_osd_exact(
    const Problem &P,
    const std::vector<uint8_t> &syn,
    const std::vector<int64_t> &post,
    const std::string &mode,
    int depth_arg,
    OsdWorkspace &ow,
    std::vector<uint8_t> &out_e,
    int64_t &out_sw,
    int &out_hw,
    int &out_rank,
    int &out_cands
) {
    if (mode != "osd_0" && mode != "osd_cs_10" && mode != "osd_e_10") {
        throw std::runtime_error("INVALID-STAGE2: " + mode);
    }
    const int n_keep_free = (mode == "osd_0") ? 0 :
                            (mode == "osd_e_10" ? depth_arg : std::max(depth_arg * 2, 60));
    if (!build_osd_basis_early_stop(P, syn, post, n_keep_free, ow, out_rank)) {
        out_cands = 0;
        return false;
    }
    OsdCandidateOut c = eval_osd_mode_from_basis(P, ow, mode, depth_arg);
    out_e.swap(c.e);
    out_sw = c.sw;
    out_hw = c.hw;
    out_cands = c.cands;
    return true;
}

static bool run_osd_exact_all(
    const Problem &P,
    const std::vector<uint8_t> &syn,
    const std::vector<int64_t> &post,
    int depth_arg,
    OsdWorkspace &ow,
    OsdCandidateOut outs[3],
    uint64_t &elim_ns_out,
    uint64_t mode_ns_out[3],
    int &out_rank
) {
    const int n_keep_free = std::max(depth_arg * 2, 60);
    auto t0 = std::chrono::steady_clock::now();
    bool ok = build_osd_basis_early_stop(P, syn, post, n_keep_free, ow, out_rank);
    auto t1 = std::chrono::steady_clock::now();
    uint64_t elim_ns = static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count());
    elim_ns_out = elim_ns;
    if (!ok) {
        for (int k = 0; k < 3; ++k) {
            outs[k].ok = false;
            outs[k].cands = 0;
            mode_ns_out[k] = elim_ns;
        }
        return false;
    }
    static const char *MODES[3] = {"osd_0", "osd_cs_10", "osd_e_10"};
    for (int k = 0; k < 3; ++k) {
        auto tk0 = std::chrono::steady_clock::now();
        outs[k] = eval_osd_mode_from_basis(P, ow, MODES[k], depth_arg);
        auto tk1 = std::chrono::steady_clock::now();
        uint64_t k_ns = static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(tk1 - tk0).count());
        mode_ns_out[k] = elim_ns + k_ns;
    }
    return true;
}

static std::string bits_to_hex(const std::vector<uint8_t> &bits) {
    static const char *HEX = "0123456789abcdef";
    const int nb = static_cast<int>(bits.size());
    if (nb == 0) return "0";
    const int nc = (nb + 3) >> 2;
    std::string out(nc, '0');
    for (int ci = 0; ci < nc; ++ci) {
        int v = 0;
        for (int b = 0; b < 4; ++b) {
            int idx = (ci << 2) + b;
            if (idx < nb && bits[idx]) v |= (1 << b);
        }
        out[nc - 1 - ci] = HEX[v];
    }
    size_t nz = out.find_first_not_of('0');
    return (nz == std::string::npos) ? "0" : out.substr(nz);
}

static void hex_to_bits(const std::string &hex, int nbits, std::vector<uint8_t> &out) {
    out.assign(nbits, 0);
    std::string clean;
    for (char ch : hex) {
        if (ch != ' ' && ch != '\t' && ch != '\r' && ch != '\n') clean.push_back(ch);
    }
    const int nc = static_cast<int>(clean.size());
    for (int ci = 0; ci < nc; ++ci) {
        char ch = clean[nc - 1 - ci];
        int v = 0;
        if (ch >= '0' && ch <= '9') v = ch - '0';
        else if (ch >= 'a' && ch <= 'f') v = 10 + (ch - 'a');
        else if (ch >= 'A' && ch <= 'F') v = 10 + (ch - 'A');
        else throw std::runtime_error("Invalid hex digit");
        for (int b = 0; b < 4; ++b) {
            int idx = (ci << 2) + b;
            if (idx < nbits && ((v >> b) & 1)) out[idx] = 1;
        }
    }
}

static std::string join_int64(const std::vector<int64_t> &v) {
    std::ostringstream oss;
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) oss << ',';
        oss << v[i];
    }
    return oss.str();
}

static std::string join_int_csv(const std::vector<int> &v) {
    if (v.empty()) return "-";
    std::ostringstream oss;
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) oss << ',';
        oss << v[i];
    }
    return oss.str();
}

static inline void obs_diff_flags(const std::vector<uint8_t> &pred, const std::vector<uint8_t> &truth,
                                  bool &obs0_bad, bool &surv_bad, bool &any_bad) {
    obs0_bad = false;
    surv_bad = false;
    for (size_t o = 0; o < truth.size(); ++o) {
        if (pred[o] != truth[o]) {
            if (o == 0) obs0_bad = true;
            else surv_bad = true;
        }
    }
    any_bad = obs0_bad || surv_bad;
}


// ---------- T3b Host #2: Zero-Float RelayExactHost ----------
static Problem problem_from_reduced(const bootloops_proofreader::ReducedSystem &rs, const Problem &orig) {
    Problem sub;
    sub.m = rs.n_c;
    sub.n = rs.n_v;
    sub.k_obs = orig.k_obs;
    sub.weights = rs.w_int;
    sub.max_check_deg = rs.max_c_deg;
    sub.v_ptr.resize(rs.v_ptr.size());
    for (size_t i = 0; i < rs.v_ptr.size(); ++i) sub.v_ptr[i] = static_cast<int>(rs.v_ptr[i]);
    sub.v_checks = rs.v_checks;
    sub.c_ptr.resize(rs.c_ptr.size());
    for (size_t i = 0; i < rs.c_ptr.size(); ++i) sub.c_ptr[i] = static_cast<int>(rs.c_ptr[i]);
    sub.c_vars = rs.c_vars;
    sub.obs_ptr.assign(static_cast<size_t>(sub.n + 1), 0);
    sub.p_num.assign(static_cast<size_t>(sub.n), 0ULL);
    sub.p_den.assign(static_cast<size_t>(sub.n), 1ULL);
    sub.p_thresh.assign(static_cast<size_t>(sub.n), 0ULL);
    sub.p_use_thresh.assign(static_cast<size_t>(sub.n), 0);
    for (int i = 0; i < sub.n; ++i) {
        int ov = rs.free_to_orig_v[static_cast<size_t>(i)];
        int64_t aw = sub.weights[i] < 0 ? -sub.weights[i] : sub.weights[i];
        if (aw > sub.max_abs_l0) sub.max_abs_l0 = aw;
        int deg = sub.v_ptr[i + 1] - sub.v_ptr[i];
        if (deg > sub.max_col_deg) sub.max_col_deg = deg;
        sub.obs_ptr[i] = static_cast<int>(sub.obs_ids.size());
        for (int op = orig.obs_ptr[ov]; op < orig.obs_ptr[ov + 1]; ++op) sub.obs_ids.push_back(orig.obs_ids[op]);
    }
    sub.obs_ptr[sub.n] = static_cast<int>(sub.obs_ids.size());
    if (sub.max_abs_l0 == 0) sub.max_abs_l0 = 1024;
    sub.v2c_edge.assign(sub.c_vars.size(), -1);
    std::vector<int> v_fill = sub.v_ptr;
    for (int c = 0; c < sub.m; ++c) {
        for (int e = sub.c_ptr[c]; e < sub.c_ptr[c + 1]; ++e) {
            int v = sub.c_vars[e];
            sub.v2c_edge[v_fill[v]++] = e;
        }
    }
    return sub;
}

static std::vector<uint64_t> build_obs_words_for_problem(const Problem &P, int &now_out) {
    now_out = std::max(1, (P.k_obs + 63) / 64);
    std::vector<uint64_t> ow(static_cast<size_t>(P.n) * static_cast<size_t>(now_out), 0ULL);
    for (int v = 0; v < P.n; ++v) {
        for (int op = P.obs_ptr[v]; op < P.obs_ptr[v + 1]; ++op) {
            int oi = P.obs_ids[op];
            ow[static_cast<size_t>(v) * static_cast<size_t>(now_out) + static_cast<size_t>(oi >> 6)] |= (1ULL << (oi & 63));
        }
    }
    return ow;
}

struct RelayExactSubAdapter {
    int n_c = 0;
    int n_v = 0;
    const std::vector<int> &v_ptr;
    const std::vector<int> &v_checks;
    const std::vector<int> &c_ptr;
    const std::vector<int> &c_vars;
    const std::vector<int64_t> &w_int;
};

struct RelayExactHost {
    const Problem &P;
    const DerivedFixed &df;
    const Params &pr;
    const bootloops_proofreader::ArbiterDem &arb_dem;
    const std::vector<uint8_t> &syn;
    const std::vector<int64_t> &best_post;
    uint64_t seed;
    const bootloops_proofreader::ProofreadConfig &pcfg;
    Workspace tmp_wb;
    OsdWorkspace tmp_ow;

    int global_mech(int lv) const { return lv; }
    int local_var_of_global_mech(int gm) const { return (gm >= 0 && gm < P.n) ? gm : -1; }
    bool propose_bposd(std::vector<uint8_t> &out_e) {
        if (best_post.size() != static_cast<size_t>(P.n)) return false;
        int64_t sw = 0; int hw = 0, rk = 0, nc = 0;
        std::string mode = (pr.stage2 == "none" || pr.stage2 == "all") ? "osd_cs_10" : pr.stage2;
        return run_osd_exact(P, syn, best_post, mode, std::max(10, pr.osd_depth), tmp_ow, out_e, sw, hw, rk, nc);
    }
    bool propose_variant(std::vector<uint8_t> &out_e) {
        Params vpr = pr;
        vpr.num_relays = std::max(pr.num_relays, 24);
        vpr.stop_n_solutions = std::max(pr.stop_n_solutions, 4);
        RelayResult rv = run_relay_dmem(P, df, vpr, syn, seed ^ 0x9e3779b97f4a7c15ULL, tmp_wb, false, false);
        if (!rv.converged) return false;
        out_e = std::move(rv.error_mask);
        return true;
    }
    bool propose_vpin(const std::vector<int> &v1, const std::vector<int> &v0, std::vector<uint8_t> &out_e) {
        RelayExactSubAdapter adp{P.m, P.n, P.v_ptr, P.v_checks, P.c_ptr, P.c_vars, P.weights};
        auto rs = bootloops_proofreader::build_pinned_system(adp, arb_dem.obs_words, arb_dem.now, syn, false, 0, 0, v1, v0);
        if (!rs.feasible || rs.n_v == 0) return false;
        Problem sub = problem_from_reduced(rs, P);
        DerivedFixed sdf = derive_and_guard(sub, pr);
        Params ppr = pr;
        ppr.num_relays = std::min(pr.num_relays, pcfg.vpin_legs);
        RelayResult rv = run_relay_dmem(sub, sdf, ppr, rs.reduced_syn, seed, tmp_wb, false, false);
        if (!rv.converged) return false;
        out_e.assign(static_cast<size_t>(P.n), 0);
        for (int ov : rs.forced_in_orig_v) out_e[ov] = 1;
        for (int i = 0; i < sub.n; ++i) if (rv.error_mask[i]) out_e[rs.free_to_orig_v[i]] = 1;
        return true;
    }
    bool propose_opin(int o_bit, int o_target, std::vector<uint8_t> &out_e) {
        RelayExactSubAdapter adp{P.m, P.n, P.v_ptr, P.v_checks, P.c_ptr, P.c_vars, P.weights};
        auto rs = bootloops_proofreader::build_pinned_system(adp, arb_dem.obs_words, arb_dem.now, syn, true, o_bit, o_target, {}, {});
        if (!rs.feasible || rs.n_v == 0) return false;
        Problem sub = problem_from_reduced(rs, P);
        DerivedFixed sdf = derive_and_guard(sub, pr);
        Params ppr = pr;
        ppr.num_relays = std::min(pr.num_relays, pcfg.opin_legs);
        RelayResult rv = run_relay_dmem(sub, sdf, ppr, rs.reduced_syn, seed, tmp_wb, false, false);
        if (!rv.converged) return false;
        out_e.assign(static_cast<size_t>(P.n), 0);
        for (int ov : rs.forced_in_orig_v) out_e[ov] = 1;
        for (int i = 0; i < sub.n; ++i) if (rv.error_mask[i]) out_e[rs.free_to_orig_v[i]] = 1;
        return true;
    }
    bool propose_window(const std::vector<uint8_t> &, const std::vector<int> &, bool, std::vector<uint8_t> &) {
        return false; // TesseractCore is not part of zero-float relay_bp_exact
    }
    bool propose_relay(bool, std::vector<uint8_t> &) { return false; }
    bool propose_tel(std::vector<uint8_t> &) {
        return false;
    }
    bool propose_sf_flip(const std::vector<int> &flip_mechs, std::vector<uint8_t> &out_e) {
        RelayExactSubAdapter adp{P.m, P.n, P.v_ptr, P.v_checks, P.c_ptr, P.c_vars, P.weights};
        auto s_prime = bootloops_proofreader::apply_syndrome_flip(adp, syn, flip_mechs);
        Params fpr = pr;
        fpr.num_relays = std::min(pr.num_relays, 16);
        fpr.stop_n_solutions = std::min(pr.stop_n_solutions, 4);
        RelayResult rv = run_relay_dmem(P, df, fpr, s_prime, seed, tmp_wb, false, false);
        if (!rv.converged) return false;
        out_e = bootloops_proofreader::repair_syndrome_flip(rv.error_mask, flip_mechs);
        return true;
    }
};

} // namespace

int main(int argc, char **argv) {
    try {
        std::string prob_path;
        std::string mode = "stream"; // "stream" or "batch"
        uint64_t seed = 20260601ULL;
        uint64_t shot_start = 0ULL;
        uint64_t shot_count = 0ULL;
        bool dump_posts = false;
        bool dump_fail_syns = false;
        std::string fail_out_path;
        bool dump_obs_fails = false;
        std::string obs_fail_out_path;
        bool dump_leg_hist = false;
        bool dump_nc_submip = false;
        std::string nc_submip_out_path;
        int nc_submip_k = 0;
        std::string pr_arm = "none";
        std::string pr_cost_log_path;
        std::string pr_feat_log_path;
        bool pr_stats_flag = false;
        int pr_wex_mode = 0;
        int64_t pr_wex_tau = 4;
        bool pr_sf_enable = false;
        int pr_sf_max_evals = 224;
        int pr_trig_min_cl = 0;
        bool pr_force_all = false;
        Params pr;

        for (int i = 1; i < argc; ++i) {
            std::string a = argv[i];
            auto need = [&](const std::string &f) -> std::string {
                if (i + 1 >= argc) throw std::runtime_error("Missing value for " + f);
                return argv[++i];
            };
            if (a == "--problem") prob_path = need(a);
            else if (a == "--mode") mode = need(a);
            else if (a == "--seed") seed = std::stoull(need(a));
            else if (a == "--pre-iters") pr.pre_iters = std::stoi(need(a));
            else if (a == "--num-relays") pr.num_relays = std::stoi(need(a));
            else if (a == "--iters-per-relay") pr.iters_per_relay = std::stoi(need(a));
            else if (a == "--gamma0") pr.gamma0 = parse_frac(need(a));
            else if (a == "--gamma-min") pr.gamma_min = parse_frac(need(a));
            else if (a == "--gamma-max") pr.gamma_max = parse_frac(need(a));
            else if (a == "--alpha") pr.alpha = parse_frac(need(a));
            else if (a == "--stop-n") pr.stop_n_solutions = std::stoi(need(a));
            else if (a == "--schedule") pr.schedule = need(a);
            else if (a == "--cap-msg") pr.cap_msg = std::stoll(need(a));
            else if (a == "--stage2") pr.stage2 = need(a);
            else if (a == "--osd-depth") pr.osd_depth = std::stoi(need(a));
            else if (a == "--dump-posts") dump_posts = true;
            else if (a == "--fast-s1") pr.fast_s1 = true;
            else if (a == "--shot-start") shot_start = std::stoull(need(a));
            else if (a == "--shot-count") shot_count = std::stoull(need(a));
            else if (a == "--dump-fails") { dump_fail_syns = true; fail_out_path = need(a); }
            else if (a == "--dump-obs-fails") { dump_obs_fails = true; obs_fail_out_path = need(a); }
            else if (a == "--dump-leg-hist") dump_leg_hist = true;
            else if (a == "--dump-nc-submip") {
                dump_nc_submip = true;
                nc_submip_out_path = need(a);
                nc_submip_k = std::stoi(need(a));
                if (nc_submip_k <= 0) throw std::runtime_error("nc_submip_k must be > 0");
            }
            else if (a == "--proofread-arm") pr_arm = need(a);
            else if (a == "--proofread-cost-log") pr_cost_log_path = need(a);
            else if (a == "--proofread-feature-log") pr_feat_log_path = need(a);
            else if (a == "--proofread-stats") pr_stats_flag = true;
            else if (a == "--proofread-wex-mode") pr_wex_mode = std::stoi(need(a));
            else if (a == "--proofread-wex-tau") pr_wex_tau = std::stoll(need(a));
            else if (a == "--proofread-sf-enable") pr_sf_enable = true;
            else if (a == "--proofread-sf-max-evals") pr_sf_max_evals = std::stoi(need(a));
            else if (a == "--proofread-trig-min-cl") pr_trig_min_cl = std::stoi(need(a));
            else if (a == "--proofread-force-all") pr_force_all = true;
            else throw std::runtime_error("Unknown arg: " + a);
        }
        if (prob_path.empty()) throw std::runtime_error("--problem required");
        if (pr.fast_s1 && (mode != "stream" || pr.stage2 != "none" || dump_posts)) throw std::runtime_error("--fast-s1 requires --mode stream --stage2 none and no --dump-posts");

        Problem P = load_problem(prob_path);
        DerivedFixed df = derive_and_guard(P, pr);
        Workspace wb;
        OsdWorkspace ow;

        if (mode == "stream") {
            const bool pr_on = (pr_arm != "none" && !pr_arm.empty());
            bootloops_proofreader::ProofreadConfig pcfg;
            bootloops_proofreader::ProofreadStats pstats;
            bootloops_proofreader::ArbiterDem arb_dem;
            std::ofstream pr_cost_log, pr_feat_log;
            if (pr_on) {
                pcfg.enable = true;
                pcfg.arm = pr_arm;
                pcfg.no_arbiter = (pr_arm == "RELAY_OSD");
                pcfg.force_all = pr_force_all;
                pcfg.trig_s2a_only = false;
                pcfg.trig_min_cl = pr_trig_min_cl;
                pcfg.stats = pr_stats_flag;
                pcfg.trig_wex_mode = pr_wex_mode;
                pcfg.trig_wex_tau = pr_wex_tau;
                pcfg.sf_enable = pr_sf_enable || (pr_arm == "SF");
                pcfg.sf.max_evals = pr_sf_max_evals;
                int now_a = 1;
                auto obs_w = build_obs_words_for_problem(P, now_a);
                arb_dem = bootloops_proofreader::make_arbiter_dem_from_csr(
                    P.m, P.n, P.k_obs, P.v_ptr, P.v_checks, P.weights, obs_w);
                if (!pr_cost_log_path.empty()) pr_cost_log.open(pr_cost_log_path, std::ios::out | std::ios::trunc);
                if (!pr_feat_log_path.empty()) pr_feat_log.open(pr_feat_log_path, std::ios::out | std::ios::trunc);
            }
            std::string line;
            std::vector<uint8_t> syn;
            uint64_t stream_shot_idx = 0;
            while (std::getline(std::cin, line)) {
                if (line.empty()) continue;
                if (line == "QUIT" || line == "EOF") break;
                uint64_t cur_shot = stream_shot_idx++;
                hex_to_bits(line, P.m, syn);
                auto t0 = std::chrono::steady_clock::now();
                RelayResult r1 = run_relay_dmem(P, df, pr, syn, seed, wb, dump_posts || pr_on, pr_on);
                auto t1 = std::chrono::steady_clock::now();
                int64_t s1_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count();
                int64_t s2_ns = 0;
                bool s2_invoked = false;
                bool final_conv = r1.converged;
                int64_t final_sw = r1.soft_weight;
                int final_hw = r1.hamming_weight;
                std::vector<uint8_t> final_e = r1.error_mask;
                int osd_rank = 0, osd_cands = 0;

                if (pr_on) {
                    bootloops_proofreader::BaseShotState bstate;
                    bstate.c0 = final_e;
                    bstate.converged = r1.converged;
                    bstate.has_iter0_wt = r1.has_iter0_hw;
                    bstate.iter0_wt = r1.iter0_hw;
                    int fired = 0;
                    for (int c = 0; c < P.m; ++c) if (syn[c]) ++fired;
                    int c0_wt = final_hw;
                    bstate.features.f[0] = r1.converged ? 3 : 8;
                    bstate.features.f[1] = (r1.converged && r1.leg_converged == 0) ? 1 : 0;
                    bstate.features.f[2] = r1.converged ? 1 : 0;
                    bstate.features.f[4] = r1.valid_legs;
                    bstate.features.f[5] = r1.legs_run;
                    bstate.features.f[7] = r1.min_unsat;
                    bstate.features.f[8] = fired;
                    bstate.features.f[9] = c0_wt;
                    bstate.features.f[10] = r1.converged ? (final_sw / 1000) : -1;
                    bstate.features.f[11] = c0_wt - (fired / 3);
                    int k_top = std::min(std::max({pcfg.vpin_m, pcfg.sf.stage1_pool, 16}), P.n);
                    if (r1.best_post.size() == static_cast<size_t>(P.n)) {
                        bstate.rank_absz.resize(P.n);
                        std::iota(bstate.rank_absz.begin(), bstate.rank_absz.end(), 0);
                        std::partial_sort(bstate.rank_absz.begin(), bstate.rank_absz.begin() + k_top, bstate.rank_absz.end(), [&](int a, int b) {
                            int64_t aa = r1.best_post[a] < 0 ? -r1.best_post[a] : r1.best_post[a];
                            int64_t bb = r1.best_post[b] < 0 ? -r1.best_post[b] : r1.best_post[b];
                            return (aa != bb) ? (aa < bb) : (a < b);
                        });
                        bstate.rank_absz.resize(k_top);
                    }
                    const auto &rsrc = (r1.post_iter0.size() == static_cast<size_t>(P.n)) ? r1.post_iter0 : r1.best_post;
                    if (rsrc.size() == static_cast<size_t>(P.n)) {
                        bstate.rank_sf_absz.resize(P.n);
                        std::iota(bstate.rank_sf_absz.begin(), bstate.rank_sf_absz.end(), 0);
                        std::partial_sort(bstate.rank_sf_absz.begin(), bstate.rank_sf_absz.begin() + k_top, bstate.rank_sf_absz.end(), [&](int a, int b) {
                            int64_t aa = rsrc[a] < 0 ? -rsrc[a] : rsrc[a];
                            int64_t bb = rsrc[b] < 0 ? -rsrc[b] : rsrc[b];
                            return (aa != bb) ? (aa < bb) : (a < b);
                        });
                        bstate.rank_sf_absz.resize(k_top);
                    }
                    if (r1.flip_counts.size() == static_cast<size_t>(P.n)) {
                        bstate.rank_flip.resize(P.n);
                        std::iota(bstate.rank_flip.begin(), bstate.rank_flip.end(), 0);
                        std::partial_sort(bstate.rank_flip.begin(), bstate.rank_flip.begin() + k_top, bstate.rank_flip.end(), [&](int a, int b) {
                            return (r1.flip_counts[a] != r1.flip_counts[b]) ? (r1.flip_counts[a] > r1.flip_counts[b]) : (a < b);
                        });
                        bstate.rank_flip.resize(k_top);
                    }
                    RelayExactHost host{P, df, pr, arb_dem, syn, r1.best_post, seed, pcfg, {}, {}};
                    auto t2 = std::chrono::steady_clock::now();
                    auto sout = bootloops_proofreader::run_proofreader_session(
                        host, arb_dem, syn, bstate, pcfg, pstats, nullptr,
                        pr_cost_log.is_open() ? &pr_cost_log : nullptr,
                        pr_feat_log.is_open() ? &pr_feat_log : nullptr,
                        cur_shot, 0, false, false, nullptr, nullptr, nullptr);
                    auto t3 = std::chrono::steady_clock::now();
                    s2_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(t3 - t2).count();
                    s2_invoked = sout.triggered;
                    final_conv = sout.best_valid;
                    if (sout.best_valid) {
                        final_e = std::move(sout.best_e);
                        final_sw = sout.best_cost;
                        int hw = 0; for (uint8_t b : final_e) if (b) ++hw;
                        final_hw = hw;
                    }
                } else if (!r1.converged && pr.stage2 != "none") {
                    if (pr.stage2 == "all") {
                        throw std::runtime_error("INVALID-STAGE2 for stream mode: all");
                    }
                    s2_invoked = true;
                    auto t2 = std::chrono::steady_clock::now();
                    bool ok2 = run_osd_exact(P, syn, r1.best_post, pr.stage2, pr.osd_depth, ow,
                                             final_e, final_sw, final_hw, osd_rank, osd_cands);
                    auto t3 = std::chrono::steady_clock::now();
                    s2_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(t3 - t2).count();
                    final_conv = ok2 && (count_unsat_syn(P, final_e, syn) == 0);
                }

                auto obs = compute_obs_bits(P, final_e);
                std::cout << (final_conv ? 1 : 0) << " "
                          << (r1.converged ? 1 : 0) << " "
                          << r1.leg_converged << " "
                          << r1.iter_converged << " "
                          << r1.total_iters << " "
                          << r1.min_unsat << " "
                          << final_sw << " "
                          << final_hw << " "
                          << bits_to_hex(obs) << " "
                          << bits_to_hex(final_e) << " "
                          << s1_ns << " "
                          << s2_ns << " "
                          << (s2_invoked ? 1 : 0) << " "
                          << osd_rank << " "
                          << osd_cands;
                if (dump_posts) std::cout << " " << join_int64(r1.best_post);
                std::cout << "\n";
            }
            std::cout.flush();
            if (pr_on && pr_stats_flag) {
                std::cerr << "PROOFREAD_STATS shots=" << pstats.shots_seen
                          << " trig=" << pstats.triggered
                          << " acc=" << pstats.accepted
                          << " var_runs=" << pstats.variant_runs
                          << " var_wins=" << pstats.variant_wins
                          << " vpin_runs=" << pstats.vpin_runs
                          << " vpin_wins=" << pstats.vpin_wins
                          << " sf_runs=" << pstats.sf_runs
                          << " sf_wins=" << pstats.sf_wins
                          << " sf_inv=" << pstats.sf_invalid
                          << " inv_rej=" << pstats.invalid_rejected << "\n";
            }
            return 0;
        }

        if (mode == "batch") {
            std::ofstream fout_fail;
            if (dump_fail_syns) {
                fout_fail.open(fail_out_path);
                if (!fout_fail) throw std::runtime_error("Cannot open fail dump: " + fail_out_path);
            }
            std::ofstream fout_obs_fail;
            if (dump_obs_fails) {
                fout_obs_fail.open(obs_fail_out_path);
                if (!fout_obs_fail) throw std::runtime_error("Cannot open obs-fail dump: " + obs_fail_out_path);
            }
            std::ofstream fout_nc_submip;
            if (dump_nc_submip) {
                fout_nc_submip.open(nc_submip_out_path);
                if (!fout_nc_submip) throw std::runtime_error("Cannot open nc-submip dump: " + nc_submip_out_path);
            }
            std::vector<int> e_osd_cs_idx;
            e_osd_cs_idx.reserve(512);

            uint64_t s1_conv_cnt = 0;
            uint64_t s1_conv_wrong_obs_cnt = 0, s1_conv_wrong_obs0_cnt = 0, s1_conv_wrong_surv_cnt = 0;
            uint64_t s1_raw_fail_cnt = 0, s1_raw_fail_obs0_cnt = 0, s1_raw_fail_surv_cnt = 0;
            uint64_t s1_strict_fail_cnt = 0, s1_strict_fail_obs0_cnt = 0, s1_strict_fail_surv_cnt = 0;
            uint64_t final_conv_cnt = 0;
            uint64_t final_fail_cnt = 0, final_fail_obs0_cnt = 0, final_fail_surv_cnt = 0;
            uint64_t total_s1_ns = 0;
            uint64_t total_s2_ns = 0;
            uint64_t total_elim_ns = 0;
            uint64_t total_iters_sum = 0;
            uint64_t zero_syn_cnt = 0;
            uint64_t s2_called_cnt = 0;

            uint64_t all_conv[3] = {0, 0, 0};
            uint64_t all_fail[3] = {0, 0, 0};
            uint64_t all_obs0_fail[3] = {0, 0, 0};
            uint64_t all_surv_fail[3] = {0, 0, 0};
            uint64_t all_rb_obs0[3] = {0, 0, 0};
            uint64_t all_sub_obs0[3] = {0, 0, 0};
            uint64_t all_s2_ns[3] = {0, 0, 0};
            std::vector<uint64_t> leg_hist(static_cast<size_t>(pr.num_relays) + 2, 0);

            std::vector<uint8_t> syn(P.m, 0), obs_true(P.k_obs, 0), obs_zero(P.k_obs, 0);
            std::vector<int> e_true_idx;
            e_true_idx.reserve(512);

            auto write_obs_fail_line = [&](
                uint64_t sid,
                const char *stage_tag,
                int64_t true_sw,
                int true_hw,
                int r1_conv_i,
                int r1_leg,
                int r1_iter,
                const std::string &obs_r1_h,
                int64_t r1_sw,
                int r1_hw,
                const std::string &o0_obs, int64_t o0_sw, int o0_hw,
                const std::string &ocs_obs, int64_t ocs_sw, int ocs_hw,
                const std::string &oe_obs, int64_t oe_sw, int oe_hw
            ) {
                if (!dump_obs_fails) return;
                fout_obs_fail << sid << " " << stage_tag << " "
                              << bits_to_hex(syn) << " " << bits_to_hex(obs_true) << " "
                              << true_sw << " " << true_hw << " " << join_int_csv(e_true_idx) << " "
                              << r1_conv_i << " " << r1_leg << " " << r1_iter << " "
                              << obs_r1_h << " " << r1_sw << " " << r1_hw << " "
                              << o0_obs << " " << o0_sw << " " << o0_hw << " "
                              << ocs_obs << " " << ocs_sw << " " << ocs_hw << " "
                              << oe_obs << " " << oe_sw << " " << oe_hw << "\n";
            };

            for (uint64_t si = 0; si < shot_count; ++si) {
                uint64_t sid = shot_start + si;
                uint64_t shot_mix = splitmix64(seed ^ (sid * 0x9e3779b97f4a7c15ULL + 0x517cc1b727220a95ULL));
                std::fill(syn.begin(), syn.end(), 0);
                std::fill(obs_true.begin(), obs_true.end(), 0);
                e_true_idx.clear();
                int64_t true_sw = 0;
                for (int v = 0; v < P.n; ++v) {
                    uint64_t rv = splitmix64(shot_mix ^ static_cast<uint64_t>(v + 1));
                    bool hit = false;
                    if (P.p_use_thresh[v]) {
                        hit = (rv < P.p_thresh[v]);
                    } else {
                        unsigned __int128 lhs = static_cast<unsigned __int128>(rv) * static_cast<unsigned __int128>(P.p_den[v]);
                        unsigned __int128 rhs = static_cast<unsigned __int128>(P.p_num[v]) << 64;
                        hit = (lhs < rhs);
                    }
                    if (hit) {
                        e_true_idx.push_back(v);
                        true_sw += P.weights[v];
                        for (int vp = P.v_ptr[v]; vp < P.v_ptr[v + 1]; ++vp) syn[P.v_checks[vp]] ^= 1;
                        for (int op = P.obs_ptr[v]; op < P.obs_ptr[v + 1]; ++op) obs_true[P.obs_ids[op]] ^= 1;
                    }
                }
                int true_hw = static_cast<int>(e_true_idx.size());

                bool syn_zero = true;
                for (int c = 0; c < P.m; ++c) { if (syn[c]) { syn_zero = false; break; } }
                if (syn_zero) {
                    zero_syn_cnt += 1;
                    s1_conv_cnt += 1;
                    final_conv_cnt += 1;
                    leg_hist[0] += 1;
                    for (int k = 0; k < 3; ++k) all_conv[k] += 1;
                    bool o0_bad = false, sv_bad = false, any_bad = false;
                    obs_diff_flags(obs_zero, obs_true, o0_bad, sv_bad, any_bad);
                    if (any_bad) {
                        s1_conv_wrong_obs_cnt += 1;
                        s1_raw_fail_cnt += 1;
                        s1_strict_fail_cnt += 1;
                        final_fail_cnt += 1;
                        if (o0_bad) {
                            s1_conv_wrong_obs0_cnt += 1;
                            s1_raw_fail_obs0_cnt += 1;
                            s1_strict_fail_obs0_cnt += 1;
                            final_fail_obs0_cnt += 1;
                        }
                        if (sv_bad) {
                            s1_conv_wrong_surv_cnt += 1;
                            s1_raw_fail_surv_cnt += 1;
                            s1_strict_fail_surv_cnt += 1;
                            final_fail_surv_cnt += 1;
                        }
                        for (int k = 0; k < 3; ++k) {
                            all_fail[k] += 1;
                            if (o0_bad) {
                                all_obs0_fail[k] += 1;
                                // Predicted e=0 has sw=0 <= true_sw (realization-beating).
                                all_rb_obs0[k] += 1;
                            }
                            if (sv_bad) all_surv_fail[k] += 1;
                        }
                        write_obs_fail_line(sid, "zero_syn", true_sw, true_hw, 1, 0, 0, "0", 0, 0,
                                            "0", 0, 0, "0", 0, 0, "0", 0, 0);
                    }
                    continue;
                }

                auto t0 = std::chrono::steady_clock::now();
                RelayResult r1 = run_relay_dmem(P, df, pr, syn, seed, wb, false);
                auto t1 = std::chrono::steady_clock::now();
                total_s1_ns += static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count());
                total_iters_sum += static_cast<uint64_t>(r1.total_iters);

                if (r1.converged && r1.leg_converged >= 0 && r1.leg_converged <= pr.num_relays) {
                    leg_hist[static_cast<size_t>(r1.leg_converged)] += 1;
                } else {
                    leg_hist[static_cast<size_t>(pr.num_relays) + 1] += 1;
                }

                auto obs_r1 = compute_obs_bits(P, r1.error_mask);
                bool r1_o0 = false, r1_sv = false, r1_any = false;
                obs_diff_flags(obs_r1, obs_true, r1_o0, r1_sv, r1_any);
                if (r1.converged) s1_conv_cnt += 1;
                if (r1_any) s1_raw_fail_cnt += 1;
                if (r1_o0) s1_raw_fail_obs0_cnt += 1;
                if (r1_sv) s1_raw_fail_surv_cnt += 1;
                if (!r1.converged || r1_any) s1_strict_fail_cnt += 1;
                if (!r1.converged || r1_o0) s1_strict_fail_obs0_cnt += 1;
                if (!r1.converged || r1_sv) s1_strict_fail_surv_cnt += 1;

                if (r1.converged) {
                    final_conv_cnt += 1;
                    for (int k = 0; k < 3; ++k) all_conv[k] += 1;
                    if (r1_any) {
                        s1_conv_wrong_obs_cnt += 1;
                        final_fail_cnt += 1;
                        if (r1_o0) { s1_conv_wrong_obs0_cnt += 1; final_fail_obs0_cnt += 1; }
                        if (r1_sv) { s1_conv_wrong_surv_cnt += 1; final_fail_surv_cnt += 1; }
                        for (int k = 0; k < 3; ++k) {
                            all_fail[k] += 1;
                            if (r1_o0) {
                                all_obs0_fail[k] += 1;
                                if (r1.soft_weight <= true_sw) all_rb_obs0[k] += 1;
                                else all_sub_obs0[k] += 1;
                            }
                            if (r1_sv) all_surv_fail[k] += 1;
                        }
                        std::string rh = bits_to_hex(obs_r1);
                        write_obs_fail_line(sid, "s1_conv", true_sw, true_hw, 1, r1.leg_converged, r1.iter_converged,
                                            rh, r1.soft_weight, r1.hamming_weight,
                                            rh, r1.soft_weight, r1.hamming_weight,
                                            rh, r1.soft_weight, r1.hamming_weight,
                                            rh, r1.soft_weight, r1.hamming_weight);
                    }
                } else {
                    if (dump_fail_syns) {
                        fout_fail << sid << " " << bits_to_hex(syn) << " " << bits_to_hex(obs_true)
                                  << " " << (r1_any ? 1 : 0) << " " << bits_to_hex(obs_r1) << "\n";
                    }
                    if (pr.stage2 == "all") {
                        s2_called_cnt += 1;
                        OsdCandidateOut outs[3];
                        uint64_t elim_ns = 0;
                        uint64_t m_ns[3] = {0, 0, 0};
                        int rk = 0;
                        bool basis_ok = run_osd_exact_all(P, syn, r1.best_post, pr.osd_depth, ow, outs, elim_ns, m_ns, rk);
                        total_elim_ns += elim_ns;
                        bool any_mode_bad = false;
                        std::string mode_obs_h[3] = {"0", "0", "0"};
                        int64_t mode_sw[3] = {-1, -1, -1};
                        int mode_hw[3] = {-1, -1, -1};

                        for (int k = 0; k < 3; ++k) {
                            all_s2_ns[k] += m_ns[k];
                            if (basis_ok && outs[k].ok && count_unsat_syn(P, outs[k].e, syn) == 0) {
                                all_conv[k] += 1;
                                auto ok_obs = compute_obs_bits(P, outs[k].e);
                                mode_obs_h[k] = bits_to_hex(ok_obs);
                                mode_sw[k] = outs[k].sw;
                                mode_hw[k] = outs[k].hw;
                                bool mo0 = false, msv = false, many = false;
                                obs_diff_flags(ok_obs, obs_true, mo0, msv, many);
                                if (many) {
                                    any_mode_bad = true;
                                    all_fail[k] += 1;
                                    if (mo0) {
                                        all_obs0_fail[k] += 1;
                                        if (outs[k].sw <= true_sw) all_rb_obs0[k] += 1;
                                        else all_sub_obs0[k] += 1;
                                    }
                                    if (msv) all_surv_fail[k] += 1;
                                }
                            } else {
                                any_mode_bad = true;
                                all_fail[k] += 1;
                                all_obs0_fail[k] += 1;
                                all_surv_fail[k] += 1;
                            }
                        }
                        final_conv_cnt = all_conv[2];
                        final_fail_cnt = all_fail[2];
                        final_fail_obs0_cnt = all_obs0_fail[2];
                        final_fail_surv_cnt = all_surv_fail[2];
                        total_s2_ns = total_elim_ns + (all_s2_ns[0] - total_elim_ns) + (all_s2_ns[1] - total_elim_ns) + (all_s2_ns[2] - total_elim_ns);
                        if (any_mode_bad) {
                            write_obs_fail_line(sid, "s2_all", true_sw, true_hw, 0, -1, -1,
                                                bits_to_hex(obs_r1), r1.soft_weight, r1.hamming_weight,
                                                mode_obs_h[0], mode_sw[0], mode_hw[0],
                                                mode_obs_h[1], mode_sw[1], mode_hw[1],
                                                mode_obs_h[2], mode_sw[2], mode_hw[2]);
                        }
                        if (dump_nc_submip && basis_ok && outs[1].ok) {
                            e_osd_cs_idx.clear();
                            for (int v = 0; v < P.n; ++v) {
                                if (outs[1].e[v]) e_osd_cs_idx.push_back(v);
                            }
                            fout_nc_submip << sid << " " << bits_to_hex(syn) << " " << bits_to_hex(obs_true) << " "
                                           << true_sw << " " << true_hw << " " << join_int_csv(e_osd_cs_idx) << " ";
                            const int lim = std::min(nc_submip_k, P.n);
                            for (int i = 0; i < lim; ++i) {
                                if (i) fout_nc_submip << ',';
                                fout_nc_submip << ow.order[i];
                            }
                            fout_nc_submip << "\n";
                        }
                    } else if (pr.stage2 != "none") {
                        s2_called_cnt += 1;
                        std::vector<uint8_t> e2;
                        int64_t sw2 = 0;
                        int hw2 = 0, rk = 0, nc = 0;
                        auto t2 = std::chrono::steady_clock::now();
                        bool ok2 = run_osd_exact(P, syn, r1.best_post, pr.stage2, pr.osd_depth, ow, e2, sw2, hw2, rk, nc);
                        auto t3 = std::chrono::steady_clock::now();
                        total_s2_ns += static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(t3 - t2).count());
                        if (ok2 && count_unsat_syn(P, e2, syn) == 0) {
                            final_conv_cnt += 1;
                            auto ok_obs = compute_obs_bits(P, e2);
                            bool mo0 = false, msv = false, many = false;
                            obs_diff_flags(ok_obs, obs_true, mo0, msv, many);
                            if (many) {
                                final_fail_cnt += 1;
                                if (mo0) final_fail_obs0_cnt += 1;
                                if (msv) final_fail_surv_cnt += 1;
                                std::string oh = bits_to_hex(ok_obs);
                                write_obs_fail_line(sid, "s2_single", true_sw, true_hw, 0, -1, -1,
                                                    bits_to_hex(obs_r1), r1.soft_weight, r1.hamming_weight,
                                                    oh, sw2, hw2, "0", -1, -1, "0", -1, -1);
                            }
                        } else {
                            final_fail_cnt += 1;
                            final_fail_obs0_cnt += 1;
                            final_fail_surv_cnt += 1;
                        }
                    } else {
                        if (r1_any) final_fail_cnt += 1;
                        if (r1_o0) final_fail_obs0_cnt += 1;
                        if (r1_sv) final_fail_surv_cnt += 1;
                    }
                }
            }
            if (dump_fail_syns) fout_fail.flush();
            if (dump_obs_fails) fout_obs_fail.flush();
            if (dump_nc_submip) fout_nc_submip.flush();

            std::cout << "{"
                      << "\"shots\":" << shot_count
                      << ",\"shot_start\":" << shot_start
                      << ",\"seed\":" << seed
                      << ",\"zero_syn\":" << zero_syn_cnt
                      << ",\"stage1_converged\":" << s1_conv_cnt
                      << ",\"stage1_conv_wrong_obs\":" << s1_conv_wrong_obs_cnt
                      << ",\"stage1_conv_wrong_obs0\":" << s1_conv_wrong_obs0_cnt
                      << ",\"stage1_conv_wrong_surv\":" << s1_conv_wrong_surv_cnt
                      << ",\"stage1_nonconv\":" << (shot_count - s1_conv_cnt)
                      << ",\"stage1_raw_fail\":" << s1_raw_fail_cnt
                      << ",\"stage1_raw_fail_obs0\":" << s1_raw_fail_obs0_cnt
                      << ",\"stage1_raw_fail_surv\":" << s1_raw_fail_surv_cnt
                      << ",\"stage1_strict_fail\":" << s1_strict_fail_cnt
                      << ",\"stage1_strict_fail_obs0\":" << s1_strict_fail_obs0_cnt
                      << ",\"stage1_strict_fail_surv\":" << s1_strict_fail_surv_cnt
                      << ",\"stage2_called\":" << s2_called_cnt
                      << ",\"final_converged\":" << final_conv_cnt
                      << ",\"final_fail\":" << final_fail_cnt
                      << ",\"final_fail_obs0\":" << final_fail_obs0_cnt
                      << ",\"final_fail_surv\":" << final_fail_surv_cnt
                      << ",\"total_s1_ns\":" << total_s1_ns
                      << ",\"total_s2_ns\":" << total_s2_ns
                      << ",\"total_elim_ns\":" << total_elim_ns
                      << ",\"total_iters_sum\":" << total_iters_sum
                      << ",\"stage2\":\"" << pr.stage2 << "\""
                      << ",\"schedule\":\"" << pr.schedule << "\""
                      << ",\"bp_msg_bits\":" << (df.use_i32 ? 32 : 64);
            if (pr.stage2 == "all") {
                std::cout << ",\"osd_0\":{\"converged\":" << all_conv[0] << ",\"fail\":" << all_fail[0]
                          << ",\"obs0_fail\":" << all_obs0_fail[0] << ",\"surv_fail\":" << all_surv_fail[0]
                          << ",\"realization_beating_obs0\":" << all_rb_obs0[0] << ",\"suboptimal_obs0\":" << all_sub_obs0[0]
                          << ",\"s2_ns\":" << all_s2_ns[0] << "}"
                          << ",\"osd_cs_10\":{\"converged\":" << all_conv[1] << ",\"fail\":" << all_fail[1]
                          << ",\"obs0_fail\":" << all_obs0_fail[1] << ",\"surv_fail\":" << all_surv_fail[1]
                          << ",\"realization_beating_obs0\":" << all_rb_obs0[1] << ",\"suboptimal_obs0\":" << all_sub_obs0[1]
                          << ",\"s2_ns\":" << all_s2_ns[1] << "}"
                          << ",\"osd_e_10\":{\"converged\":" << all_conv[2] << ",\"fail\":" << all_fail[2]
                          << ",\"obs0_fail\":" << all_obs0_fail[2] << ",\"surv_fail\":" << all_surv_fail[2]
                          << ",\"realization_beating_obs0\":" << all_rb_obs0[2] << ",\"suboptimal_obs0\":" << all_sub_obs0[2]
                          << ",\"s2_ns\":" << all_s2_ns[2] << "}";
            }
            if (dump_leg_hist) {
                std::cout << ",\"leg_conv_hist\":[";
                for (size_t i = 0; i < leg_hist.size(); ++i) {
                    if (i) std::cout << ",";
                    std::cout << leg_hist[i];
                }
                std::cout << "]";
            }
            std::cout << "}\n";
            return 0;
        }

        throw std::runtime_error("Unknown mode: " + mode);
    } catch (const std::exception &ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 2;
    }
}
