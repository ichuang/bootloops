// Clean-room zero-float C++17 Disordered-Memory Relay-BP + GF(2) OSD-0/CS/E engine.
// Bit-exact parity with tools/ftqc_decoders/relay_bp.py (memory_mode="dmem") and
// tools/ftqc_decoders/two_stage.py. Zero floating-point arithmetic anywhere.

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

namespace {

static constexpr int64_t I62_LIMIT = (int64_t{1} << 62);

static inline int64_t floor_div_pos(int64_t a, int64_t b) {
    // Euclidean floor division for b > 0 matching Python `//`.
    int64_t q = a / b;
    int64_t r = a % b;
    if (r < 0) q -= 1;
    return q;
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
    // Computes |g_den - g| + |g| safely using unsigned 128-bit or signed checks.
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
    std::vector<int> c2v_edge; // Maps c-csr position -> edge index matching v-csr
    std::vector<int> v2c_edge; // Maps v-csr position -> edge index matching c-csr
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

    // Build edge index map: edge e is position in c-CSR (sorted by check, then sorted var).
    const int nnz = static_cast<int>(P.c_vars.size());
    P.v2c_edge.assign(nnz, -1);
    std::vector<int> v_fill = P.v_ptr;
    // Note: ensure v_checks per var are also sorted ascending for clean determinism.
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
    std::string stage2 = "none"; // "none", "osd_0", "osd_cs_10", "osd_e_10"
    int osd_depth = 10;
};

struct DerivedFixed {
    int64_t cap = 0;
    int64_t g_den = 0;
    int64_t g0_num = 0;
    int64_t g_min_num = 0;
    int64_t g_max_num = 0;
    int64_t a_num = 0;
    int64_t a_den = 0;
    std::vector<int64_t> l0_clamped;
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
    // Guard against g_den multiplication overflow.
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

    df.l0_clamped.resize(P.n);
    for (int v = 0; v < P.n; ++v) df.l0_clamped[v] = clamp_i64(P.weights[v], -df.cap, df.cap);
    return df;
}

static inline int compare_bitmask_lex(const std::vector<uint8_t> &a, const std::vector<uint8_t> &b) {
    // Compare as unsigned integer sum_j a[j] * 2^j (MSB to LSB) matching Python int comparison.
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

struct Workspace {
    std::vector<int64_t> m_prev;
    std::vector<int64_t> gammas;
    std::vector<int64_t> msg_c2v;
    std::vector<int64_t> msg_v2c;
    std::vector<int64_t> lam_vec;
    std::vector<int64_t> prev_lam;
    std::vector<int64_t> l_post;
    std::vector<int64_t> best_post;
    std::vector<int64_t> v2c_buf;
    std::vector<uint8_t> e_hat;
    std::vector<uint8_t> syn_buf;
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
};

static RelayResult run_relay_dmem(
    const Problem &P,
    const DerivedFixed &df,
    const Params &pr,
    const std::vector<uint8_t> &syn,
    uint64_t seed,
    Workspace &wb
) {
    const int m = P.m;
    const int n = P.n;
    const int nnz = static_cast<int>(P.c_vars.size());
    RelayResult out;
    out.error_mask.assign(n, 0);

    bool syn_zero = true;
    for (int c = 0; c < m; ++c) {
        if (syn[c]) { syn_zero = false; break; }
    }
    if (syn_zero) {
        out.converged = true;
        out.leg_converged = 0;
        out.iter_converged = 0;
        out.solutions_found = 1;
        out.best_post = df.l0_clamped;
        return out;
    }

    wb.m_prev = df.l0_clamped;
    wb.gammas.resize(n);
    wb.msg_c2v.resize(nnz);
    wb.msg_v2c.resize(nnz);
    wb.lam_vec.resize(n);
    wb.prev_lam.resize(n);
    wb.l_post.resize(n);
    wb.best_post = df.l0_clamped;
    wb.v2c_buf.resize(P.max_check_deg);
    wb.e_hat.resize(n);

    bool has_sol = false;
    int64_t best_sw = 0;
    int best_hw = 0;
    std::vector<uint8_t> best_e(n, 0);
    int best_leg = -1;
    int best_it = -1;
    int sol_count = 0;
    int best_unsat = m + 1;
    int total_iters = 0;

    auto consider_solution = [&](int leg_id, int it) {
        int64_t sw = 0;
        int hw = 0;
        for (int v = 0; v < n; ++v) {
            if (wb.e_hat[v]) {
                sw += P.weights[v];
                hw += 1;
            }
        }
        sol_count += 1;
        if (!has_sol ||
            sw < best_sw ||
            (sw == best_sw && hw < best_hw) ||
            (sw == best_sw && hw == best_hw && compare_bitmask_lex(wb.e_hat, best_e) < 0)) {
            has_sol = true;
            best_sw = sw;
            best_hw = hw;
            best_e = wb.e_hat;
            best_leg = leg_id;
            best_it = it;
        }
    };

    const uint64_t span = static_cast<uint64_t>(df.g_max_num) - static_cast<uint64_t>(df.g_min_num) + 1ULL;
    const bool serial = (pr.schedule == "serial");

    for (int leg_id = 0; leg_id <= pr.num_relays; ++leg_id) {
        int n_iters = (leg_id == 0) ? pr.pre_iters : pr.iters_per_relay;
        if (n_iters <= 0) continue;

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

        std::fill(wb.msg_c2v.begin(), wb.msg_c2v.end(), int64_t{0});

        if (!serial) {
            for (int v = 0; v < n; ++v) {
                int64_t g = wb.gammas[v];
                wb.lam_vec[v] = clamp_i64(
                    floor_div_pos((df.g_den - g) * df.l0_clamped[v] + g * wb.m_prev[v], df.g_den),
                    -df.cap, df.cap
                );
            }
            for (int c = 0; c < m; ++c) {
                for (int e = P.c_ptr[c]; e < P.c_ptr[c + 1]; ++e) {
                    wb.msg_v2c[e] = wb.lam_vec[P.c_vars[e]];
                }
            }
            for (int it = 1; it <= n_iters; ++it) {
                total_iters += 1;
                for (int v = 0; v < n; ++v) {
                    int64_t g = wb.gammas[v];
                    wb.lam_vec[v] = clamp_i64(
                        floor_div_pos((df.g_den - g) * df.l0_clamped[v] + g * wb.m_prev[v], df.g_den),
                        -df.cap, df.cap
                    );
                }
                for (int c = 0; c < m; ++c) {
                    int beg = P.c_ptr[c], end = P.c_ptr[c + 1];
                    if (beg == end) continue;
                    int total_neg = syn[c];
                    int64_t min1 = df.cap + 1, min2 = df.cap + 1;
                    int min1_idx = -1;
                    for (int e = beg; e < end; ++e) {
                        int64_t val = wb.msg_v2c[e];
                        int64_t mag = val;
                        if (val < 0) { total_neg ^= 1; mag = -val; }
                        if (mag < min1) { min2 = min1; min1 = mag; min1_idx = e; }
                        else if (mag < min2) { min2 = mag; }
                    }
                    for (int e = beg; e < end; ++e) {
                        int64_t val = wb.msg_v2c[e];
                        int other_neg = total_neg ^ (val < 0 ? 1 : 0);
                        int64_t best_mag = (e == min1_idx) ? min2 : min1;
                        int64_t sc = (df.a_num * best_mag) / df.a_den;
                        if (sc > df.cap) sc = df.cap;
                        wb.msg_c2v[e] = other_neg ? -sc : sc;
                    }
                }
                for (int v = 0; v < n; ++v) {
                    int64_t tot = wb.lam_vec[v];
                    for (int vp = P.v_ptr[v]; vp < P.v_ptr[v + 1]; ++vp) {
                        tot += wb.msg_c2v[P.v2c_edge[vp]];
                    }
                    wb.l_post[v] = tot;
                    wb.m_prev[v] = clamp_i64(tot, -df.cap, df.cap);
                    wb.e_hat[v] = (tot < 0) ? 1 : 0;
                }
                int unsat = count_unsat_syn(P, wb.e_hat, syn);
                if (unsat < best_unsat) {
                    best_unsat = unsat;
                    wb.best_post = wb.l_post;
                }
                if (unsat == 0) {
                    consider_solution(leg_id, it);
                    break;
                }
                for (int v = 0; v < n; ++v) {
                    int64_t tot = wb.l_post[v];
                    for (int vp = P.v_ptr[v]; vp < P.v_ptr[v + 1]; ++vp) {
                        int e = P.v2c_edge[vp];
                        wb.msg_v2c[e] = clamp_i64(tot - wb.msg_c2v[e], -df.cap, df.cap);
                    }
                }
            }
        } else {
            std::fill(wb.prev_lam.begin(), wb.prev_lam.end(), int64_t{0});
            std::fill(wb.l_post.begin(), wb.l_post.end(), int64_t{0});
            for (int it = 1; it <= n_iters; ++it) {
                total_iters += 1;
                for (int v = 0; v < n; ++v) {
                    int64_t g = wb.gammas[v];
                    int64_t lam = clamp_i64(
                        floor_div_pos((df.g_den - g) * df.l0_clamped[v] + g * wb.m_prev[v], df.g_den),
                        -df.cap, df.cap
                    );
                    wb.l_post[v] += lam - wb.prev_lam[v];
                    wb.prev_lam[v] = lam;
                }
                for (int c = 0; c < m; ++c) {
                    int beg = P.c_ptr[c], end = P.c_ptr[c + 1];
                    if (beg == end) continue;
                    int total_neg = syn[c];
                    int64_t min1 = df.cap + 1, min2 = df.cap + 1;
                    int min1_idx = -1;
                    for (int e = beg; e < end; ++e) {
                        int v = P.c_vars[e];
                        int64_t val = clamp_i64(wb.l_post[v] - wb.msg_c2v[e], -df.cap, df.cap);
                        wb.v2c_buf[e - beg] = val;
                        int64_t mag = val;
                        if (val < 0) { total_neg ^= 1; mag = -val; }
                        if (mag < min1) { min2 = min1; min1 = mag; min1_idx = e; }
                        else if (mag < min2) { min2 = mag; }
                    }
                    for (int e = beg; e < end; ++e) {
                        int v = P.c_vars[e];
                        int64_t val = wb.v2c_buf[e - beg];
                        int other_neg = total_neg ^ (val < 0 ? 1 : 0);
                        int64_t best_mag = (e == min1_idx) ? min2 : min1;
                        int64_t sc = (df.a_num * best_mag) / df.a_den;
                        if (sc > df.cap) sc = df.cap;
                        int64_t new_c2v = other_neg ? -sc : sc;
                        wb.l_post[v] += new_c2v - wb.msg_c2v[e];
                        wb.msg_c2v[e] = new_c2v;
                    }
                }
                for (int v = 0; v < n; ++v) {
                    int64_t tot = wb.l_post[v];
                    wb.m_prev[v] = clamp_i64(tot, -df.cap, df.cap);
                    wb.e_hat[v] = (tot < 0) ? 1 : 0;
                }
                int unsat = count_unsat_syn(P, wb.e_hat, syn);
                if (unsat < best_unsat) {
                    best_unsat = unsat;
                    wb.best_post = wb.l_post;
                }
                if (unsat == 0) {
                    consider_solution(leg_id, it);
                    break;
                }
            }
        }
        if (sol_count >= pr.stop_n_solutions) break;
    }

    out.total_iters = total_iters;
    out.solutions_found = sol_count;
    out.best_post = wb.best_post;
    if (has_sol) {
        out.converged = true;
        out.leg_converged = best_leg;
        out.iter_converged = best_it;
        out.min_unsat = 0;
        out.soft_weight = best_sw;
        out.hamming_weight = best_hw;
        out.error_mask = best_e;
    } else {
        out.converged = false;
        out.min_unsat = best_unsat;
        int64_t sw = 0;
        int hw = 0;
        for (int v = 0; v < n; ++v) {
            if (wb.best_post[v] < 0) {
                out.error_mask[v] = 1;
                sw += P.weights[v];
                hw += 1;
            }
        }
        out.soft_weight = sw;
        out.hamming_weight = hw;
    }
    return out;
}

// Exact GF(2) column-RREF OSD-0 / OSD-CS(depth) / OSD-E(depth) matching Python bit-for-bit.
static bool run_osd_exact(
    const Problem &P,
    const std::vector<uint8_t> &syn,
    const std::vector<int64_t> &post,
    const std::string &mode,
    int depth_arg,
    std::vector<uint8_t> &out_e,
    int64_t &out_sw,
    int &out_hw,
    int &out_rank,
    int &out_cands
) {
    const int m = P.m;
    const int n = P.n;
    const int rw = std::max(1, (m + 63) >> 6);
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (post[a] != post[b]) return post[a] < post[b];
        return a < b;
    });

    if (mode != "osd_0" && mode != "osd_cs_10" && mode != "osd_e_10") {
        throw std::runtime_error("INVALID-STAGE2: " + mode);
    }
    const int n_keep_free = (mode == "osd_0") ? 0 :
                            (mode == "osd_e_10" ? depth_arg : std::max(depth_arg * 2, 60));

    std::vector<int> piv_row_of_bit(m, -1);
    std::vector<int> piv_orig_col;
    piv_orig_col.reserve(m);
    std::vector<uint64_t> basis_cols(static_cast<size_t>(m) * rw, 0ULL);
    std::vector<uint64_t> basis_deps(static_cast<size_t>(m) * rw, 0ULL);
    std::vector<int> free_orig_cols;
    free_orig_cols.reserve(n_keep_free);
    std::vector<uint64_t> free_deps(static_cast<size_t>(n_keep_free) * rw, 0ULL);
    std::vector<uint64_t> cur_col(rw), cur_dep(rw);

    int rank = 0;
    for (int idx = 0; idx < n; ++idx) {
        int col_j = order[idx];
        std::fill(cur_col.begin(), cur_col.end(), 0ULL);
        std::fill(cur_dep.begin(), cur_dep.end(), 0ULL);
        for (int vp = P.v_ptr[col_j]; vp < P.v_ptr[col_j + 1]; ++vp) {
            int r = P.v_checks[vp];
            cur_col[r >> 6] |= (1ULL << (r & 63));
        }
        int lsb = -1;
        for (int w = 0; w < rw; ++w) {
            while (cur_col[w]) {
                int b = (w << 6) + __builtin_ctzll(cur_col[w]);
                if (piv_row_of_bit[b] >= 0) {
                    const uint64_t *bcol = &basis_cols[static_cast<size_t>(b) * rw];
                    const uint64_t *bdep = &basis_deps[static_cast<size_t>(b) * rw];
                    for (int ww = w; ww < rw; ++ww) cur_col[ww] ^= bcol[ww];
                    for (int ww = 0; ww < rw; ++ww) cur_dep[ww] ^= bdep[ww];
                } else {
                    lsb = b;
                    break;
                }
            }
            if (lsb >= 0) break;
        }
        if (lsb >= 0) {
            int p = rank++;
            piv_row_of_bit[lsb] = p;
            piv_orig_col.push_back(col_j);
            uint64_t *dcol = &basis_cols[static_cast<size_t>(lsb) * rw];
            uint64_t *ddep = &basis_deps[static_cast<size_t>(lsb) * rw];
            for (int ww = 0; ww < rw; ++ww) {
                dcol[ww] = cur_col[ww];
                ddep[ww] = cur_dep[ww];
            }
            ddep[p >> 6] |= (1ULL << (p & 63));
        } else if (static_cast<int>(free_orig_cols.size()) < n_keep_free) {
            int fi = static_cast<int>(free_orig_cols.size());
            free_orig_cols.push_back(col_j);
            uint64_t *fdep = &free_deps[static_cast<size_t>(fi) * rw];
            for (int ww = 0; ww < rw; ++ww) fdep[ww] = cur_dep[ww];
        }
    }

    out_rank = rank;
    std::vector<uint64_t> rhs(rw, 0ULL), x_piv(rw, 0ULL);
    for (int c = 0; c < m; ++c) {
        if (syn[c]) rhs[c >> 6] |= (1ULL << (c & 63));
    }
    for (int w = 0; w < rw; ++w) {
        while (rhs[w]) {
            int b = (w << 6) + __builtin_ctzll(rhs[w]);
            if (piv_row_of_bit[b] < 0) {
                out_cands = 0;
                return false;
            }
            const uint64_t *bcol = &basis_cols[static_cast<size_t>(b) * rw];
            const uint64_t *bdep = &basis_deps[static_cast<size_t>(b) * rw];
            for (int ww = w; ww < rw; ++ww) rhs[ww] ^= bcol[ww];
            for (int ww = 0; ww < rw; ++ww) x_piv[ww] ^= bdep[ww];
        }
    }

    // Helper: reconstruct sparse vector e from (x_piv ^ free_xor) & free_bits.
    auto eval_cand = [&](const std::vector<uint64_t> &piv_bits, const std::vector<int> &f_chosen,
                         int64_t &sw_out, int &hw_out) {
        sw_out = 0;
        hw_out = 0;
        for (int w = 0; w < rw; ++w) {
            uint64_t mw = piv_bits[w];
            while (mw) {
                int p = (w << 6) + __builtin_ctzll(mw);
                mw &= (mw - 1);
                sw_out += P.weights[piv_orig_col[p]];
                hw_out += 1;
            }
        }
        for (int fi : f_chosen) {
            sw_out += P.weights[free_orig_cols[fi]];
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
                dst[piv_orig_col[p]] = 1;
            }
        }
        for (int fi : f_chosen) dst[free_orig_cols[fi]] = 1;
    };

    std::vector<uint64_t> best_piv = x_piv;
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

    const int nf = static_cast<int>(free_orig_cols.size());
    std::vector<uint64_t> cur_piv(rw);
    if (mode == "osd_cs_10" && nf > 0) {
        for (int f1 = 0; f1 < nf; ++f1) {
            for (int w = 0; w < rw; ++w) cur_piv[w] = x_piv[w] ^ free_deps[static_cast<size_t>(f1) * rw + w];
            try_candidate(cur_piv, {f1});
        }
        int dp = std::min(nf, depth_arg);
        for (int f1 = 0; f1 < dp; ++f1) {
            for (int f2 = f1 + 1; f2 < dp; ++f2) {
                for (int w = 0; w < rw; ++w) {
                    cur_piv[w] = x_piv[w] ^ free_deps[static_cast<size_t>(f1) * rw + w]
                                          ^ free_deps[static_cast<size_t>(f2) * rw + w];
                }
                try_candidate(cur_piv, {f1, f2});
            }
        }
    } else if (mode == "osd_e_10" && nf > 0) {
        int dp = std::min(nf, depth_arg);
        if (dp > 20) throw std::runtime_error("OSD-E depth capped at 20");
        uint32_t total_masks = 1u << dp;
        std::vector<int> chosen;
        chosen.reserve(dp);
        for (uint32_t mask = 1u; mask < total_masks; ++mask) {
            cur_piv = x_piv;
            chosen.clear();
            uint32_t mm = mask;
            while (mm) {
                int fi = __builtin_ctz(mm);
                mm &= (mm - 1u);
                chosen.push_back(fi);
                const uint64_t *fd = &free_deps[static_cast<size_t>(fi) * rw];
                for (int w = 0; w < rw; ++w) cur_piv[w] ^= fd[w];
            }
            try_candidate(cur_piv, chosen);
        }
    }

    if (best_mat) out_e.swap(tmp_best_e);
    else materialize(best_piv, best_free, out_e);
    out_sw = best_sw;
    out_hw = best_hw;
    out_cands = cands;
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
            else if (a == "--shot-start") shot_start = std::stoull(need(a));
            else if (a == "--shot-count") shot_count = std::stoull(need(a));
            else if (a == "--dump-fails") { dump_fail_syns = true; fail_out_path = need(a); }
            else throw std::runtime_error("Unknown arg: " + a);
        }
        if (prob_path.empty()) throw std::runtime_error("--problem required");

        Problem P = load_problem(prob_path);
        DerivedFixed df = derive_and_guard(P, pr);
        Workspace wb;

        if (mode == "stream") {
            std::string line;
            std::vector<uint8_t> syn;
            while (std::getline(std::cin, line)) {
                if (line.empty()) continue;
                if (line == "QUIT" || line == "EOF") break;
                hex_to_bits(line, P.m, syn);
                auto t0 = std::chrono::steady_clock::now();
                RelayResult r1 = run_relay_dmem(P, df, pr, syn, seed, wb);
                auto t1 = std::chrono::steady_clock::now();
                int64_t s1_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count();
                int64_t s2_ns = 0;
                bool s2_invoked = false;
                bool final_conv = r1.converged;
                int64_t final_sw = r1.soft_weight;
                int final_hw = r1.hamming_weight;
                std::vector<uint8_t> final_e = r1.error_mask;
                int osd_rank = 0, osd_cands = 0;

                if (!r1.converged && pr.stage2 != "none") {
                    s2_invoked = true;
                    auto t2 = std::chrono::steady_clock::now();
                    bool ok2 = run_osd_exact(P, syn, r1.best_post, pr.stage2, pr.osd_depth,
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
            return 0;
        }

        if (mode == "batch") {
            std::ofstream fout_fail;
            if (dump_fail_syns) {
                fout_fail.open(fail_out_path);
                if (!fout_fail) throw std::runtime_error("Cannot open fail dump: " + fail_out_path);
            }
            uint64_t s1_conv_cnt = 0;
            uint64_t s1_conv_wrong_obs_cnt = 0;
            uint64_t s1_raw_fail_cnt = 0;
            uint64_t s1_strict_fail_cnt = 0;
            uint64_t final_conv_cnt = 0;
            uint64_t final_fail_cnt = 0;
            uint64_t total_s1_ns = 0;
            uint64_t total_s2_ns = 0;
            uint64_t total_iters_sum = 0;
            uint64_t zero_syn_cnt = 0;
            uint64_t s2_called_cnt = 0;
            // Multi-stage2 ("all") counters: osd_0, osd_cs_10, osd_e_10
            uint64_t all_conv[3] = {0, 0, 0};
            uint64_t all_fail[3] = {0, 0, 0};
            uint64_t all_s2_ns[3] = {0, 0, 0};
            static const char *ALL_MODES[3] = {"osd_0", "osd_cs_10", "osd_e_10"};

            std::vector<uint8_t> e_true(P.n, 0), syn(P.m, 0), obs_true(P.k_obs, 0);
            for (uint64_t si = 0; si < shot_count; ++si) {
                uint64_t sid = shot_start + si;
                uint64_t shot_mix = splitmix64(seed ^ (sid * 0x9e3779b97f4a7c15ULL + 0x517cc1b727220a95ULL));
                std::fill(syn.begin(), syn.end(), 0);
                std::fill(obs_true.begin(), obs_true.end(), 0);
                bool any_e = false;
                for (int v = 0; v < P.n; ++v) {
                    uint64_t rv = splitmix64(shot_mix ^ static_cast<uint64_t>(v + 1));
                    bool hit = false;
                    if (P.p_use_thresh[v]) {
                        hit = (rv < P.p_thresh[v]);
                    } else {
                        // Exact rational Bernoulli test: rv * den < num * 2^64
                        unsigned __int128 lhs = static_cast<unsigned __int128>(rv) * static_cast<unsigned __int128>(P.p_den[v]);
                        unsigned __int128 rhs = static_cast<unsigned __int128>(P.p_num[v]) << 64;
                        hit = (lhs < rhs);
                    }
                    if (hit) {
                        e_true[v] = 1;
                        any_e = true;
                        for (int vp = P.v_ptr[v]; vp < P.v_ptr[v + 1]; ++vp) syn[P.v_checks[vp]] ^= 1;
                        for (int op = P.obs_ptr[v]; op < P.obs_ptr[v + 1]; ++op) obs_true[P.obs_ids[op]] ^= 1;
                    } else {
                        e_true[v] = 0;
                    }
                }
                bool syn_zero = true;
                for (int c = 0; c < P.m; ++c) { if (syn[c]) { syn_zero = false; break; } }
                if (syn_zero) {
                    zero_syn_cnt += 1;
                    s1_conv_cnt += 1;
                    final_conv_cnt += 1;
                    for (int k = 0; k < 3; ++k) all_conv[k] += 1;
                    bool obs_bad = false;
                    if (any_e) {
                        for (int o = 0; o < P.k_obs; ++o) if (obs_true[o]) { obs_bad = true; break; }
                    }
                    if (obs_bad) {
                        s1_conv_wrong_obs_cnt += 1;
                        s1_raw_fail_cnt += 1;
                        s1_strict_fail_cnt += 1;
                        final_fail_cnt += 1;
                        for (int k = 0; k < 3; ++k) all_fail[k] += 1;
                    }
                    continue;
                }

                auto t0 = std::chrono::steady_clock::now();
                RelayResult r1 = run_relay_dmem(P, df, pr, syn, seed, wb);
                auto t1 = std::chrono::steady_clock::now();
                total_s1_ns += static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count());
                total_iters_sum += static_cast<uint64_t>(r1.total_iters);

                auto obs_r1 = compute_obs_bits(P, r1.error_mask);
                bool r1_obs_fail = (obs_r1 != obs_true);
                if (r1.converged) s1_conv_cnt += 1;
                if (r1_obs_fail) s1_raw_fail_cnt += 1;
                if (!r1.converged || r1_obs_fail) s1_strict_fail_cnt += 1;

                if (r1.converged) {
                    final_conv_cnt += 1;
                    for (int k = 0; k < 3; ++k) all_conv[k] += 1;
                    if (r1_obs_fail) {
                        s1_conv_wrong_obs_cnt += 1;
                        final_fail_cnt += 1;
                        for (int k = 0; k < 3; ++k) all_fail[k] += 1;
                    }
                } else {
                    if (dump_fail_syns) {
                        fout_fail << sid << " " << bits_to_hex(syn) << " " << bits_to_hex(obs_true)
                                  << " " << (r1_obs_fail ? 1 : 0) << " " << bits_to_hex(obs_r1) << "\n";
                    }
                    if (pr.stage2 == "all") {
                        s2_called_cnt += 1;
                        for (int k = 0; k < 3; ++k) {
                            std::vector<uint8_t> e2;
                            int64_t sw2 = 0;
                            int hw2 = 0, rk = 0, nc = 0;
                            auto t2 = std::chrono::steady_clock::now();
                            bool ok2 = run_osd_exact(P, syn, r1.best_post, ALL_MODES[k], pr.osd_depth, e2, sw2, hw2, rk, nc);
                            auto t3 = std::chrono::steady_clock::now();
                            all_s2_ns[k] += static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(t3 - t2).count());
                            if (ok2 && count_unsat_syn(P, e2, syn) == 0) {
                                all_conv[k] += 1;
                                if (compute_obs_bits(P, e2) != obs_true) all_fail[k] += 1;
                            } else {
                                all_fail[k] += 1;
                            }
                        }
                        final_conv_cnt = all_conv[2];
                        final_fail_cnt = all_fail[2];
                        total_s2_ns = all_s2_ns[0] + all_s2_ns[1] + all_s2_ns[2];
                    } else if (pr.stage2 != "none") {
                        s2_called_cnt += 1;
                        std::vector<uint8_t> e2;
                        int64_t sw2 = 0;
                        int hw2 = 0, rk = 0, nc = 0;
                        auto t2 = std::chrono::steady_clock::now();
                        bool ok2 = run_osd_exact(P, syn, r1.best_post, pr.stage2, pr.osd_depth, e2, sw2, hw2, rk, nc);
                        auto t3 = std::chrono::steady_clock::now();
                        total_s2_ns += static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(t3 - t2).count());
                        if (ok2 && count_unsat_syn(P, e2, syn) == 0) {
                            final_conv_cnt += 1;
                            if (compute_obs_bits(P, e2) != obs_true) final_fail_cnt += 1;
                        } else {
                            final_fail_cnt += 1;
                        }
                    } else {
                        if (r1_obs_fail) final_fail_cnt += 1;
                    }
                }
            }
            if (dump_fail_syns) fout_fail.flush();
            std::cout << "{"
                      << "\"shots\":" << shot_count
                      << ",\"shot_start\":" << shot_start
                      << ",\"seed\":" << seed
                      << ",\"zero_syn\":" << zero_syn_cnt
                      << ",\"stage1_converged\":" << s1_conv_cnt
                      << ",\"stage1_conv_wrong_obs\":" << s1_conv_wrong_obs_cnt
                      << ",\"stage1_nonconv\":" << (shot_count - s1_conv_cnt)
                      << ",\"stage1_raw_fail\":" << s1_raw_fail_cnt
                      << ",\"stage1_strict_fail\":" << s1_strict_fail_cnt
                      << ",\"stage2_called\":" << s2_called_cnt
                      << ",\"final_converged\":" << final_conv_cnt
                      << ",\"final_fail\":" << final_fail_cnt
                      << ",\"total_s1_ns\":" << total_s1_ns
                      << ",\"total_s2_ns\":" << total_s2_ns
                      << ",\"total_iters_sum\":" << total_iters_sum
                      << ",\"stage2\":\"" << pr.stage2 << "\""
                      << ",\"schedule\":\"" << pr.schedule << "\"";
            if (pr.stage2 == "all") {
                std::cout << ",\"osd_0\":{\"converged\":" << all_conv[0] << ",\"fail\":" << all_fail[0] << ",\"s2_ns\":" << all_s2_ns[0] << "}"
                          << ",\"osd_cs_10\":{\"converged\":" << all_conv[1] << ",\"fail\":" << all_fail[1] << ",\"s2_ns\":" << all_s2_ns[1] << "}"
                          << ",\"osd_e_10\":{\"converged\":" << all_conv[2] << ",\"fail\":" << all_fail[2] << ",\"s2_ns\":" << all_s2_ns[2] << "}";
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
