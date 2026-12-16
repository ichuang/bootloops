#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace uhr_accel {

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline float splitmix_unit_f(uint64_t x) {
    return static_cast<float>(splitmix64(x) >> 40) * (1.0f / 16777216.0f);
}

struct DemData {
    int n_dets = 0;
    int n_obs = 0;
    int n_mechs = 0;
    int n_obs_words = 1;

    std::vector<double> probs;
    std::vector<float> llrs;
    std::vector<int> v_ptr;
    std::vector<int> v_checks;
    std::vector<int> c_ptr;
    std::vector<int> c_vars;
    std::vector<uint64_t> obs_words; // size n_mechs * n_obs_words

    bool has_rounds = false;
    std::vector<int> det_rounds;
    std::vector<int> mech_rounds;
    int max_round = 0;
    int delta_t_max = 0;
};

struct WindowSpec {
    int t_start = 0;
    int t_commit_end = 0;
    int t_end = 0;
    std::vector<int> c_global;
    std::vector<int> v_global;
    std::vector<uint8_t> v_in_commit;

    std::vector<int> c_ptr;
    std::vector<int> e_to_v;
    std::vector<int> e_to_c;
    std::vector<int> v_ptr;
    std::vector<int> v_to_e;
    int n_edges = 0;
};

struct SolverOptions {
    bool windowed = false;
    int w_active = 3;
    int w_buf = 4;
    int bp_iters = 30;
    int n_legs = 4;
    float alpha_nms = 0.72f;
    int osd_cs_cand = 16;
    bool all_legs = false;
    bool serial_bp = true;
    uint64_t seed = 0;
};

struct NonPivCand {
    int vi;
    std::vector<uint64_t> comb;
};

struct SolverWorkspace {
    std::vector<uint8_t> syn_cur;
    std::vector<uint8_t> syn_loc;
    std::vector<float> c2v;
    std::vector<float> v2c;
    std::vector<float> v2c_prev;
    std::vector<float> gamma_eff;
    std::vector<float> post;
    std::vector<float> post_avg;
    std::vector<float> fallback_post;
    std::vector<uint8_t> hard;
    std::vector<uint8_t> best_bp_sol;
    std::vector<uint8_t> sol_loc;

    std::vector<int> piv_pos;
    std::vector<uint64_t> piv_vecs;
    std::vector<uint64_t> piv_combs;
    std::vector<int> S_vars;
    std::vector<float> S_llrs;
    std::vector<uint64_t> work_vec;
    std::vector<uint64_t> work_comb;
    std::vector<uint64_t> s_rem;
    std::vector<uint64_t> s_comb;
    std::vector<uint64_t> tmp_c;
    std::vector<uint64_t> fin_c;
    std::vector<uint8_t> used_col;
    std::vector<uint8_t> seen_chk;
    std::vector<int> q_chk;
    std::vector<int> local_nbrs;
    std::vector<int> order;
    std::vector<NonPivCand> np_cands;
};

inline int hex_char_val(char ch) {
    if (ch >= '0' && ch <= '9') return ch - '0';
    if (ch >= 'a' && ch <= 'f') return ch - 'a' + 10;
    if (ch >= 'A' && ch <= 'F') return ch - 'A' + 10;
    return -1;
}

inline void parse_hex_syndrome(const std::string &hex_str, int n_dets, std::vector<uint8_t> &syn_out) {
    syn_out.assign(n_dets, 0);
    size_t start = 0;
    while (start < hex_str.size() && (hex_str[start] == ' ' || hex_str[start] == '\t' || hex_str[start] == '\r')) ++start;
    size_t end = hex_str.size();
    while (end > start && (hex_str[end - 1] == ' ' || hex_str[end - 1] == '\t' || hex_str[end - 1] == '\r')) --end;
    for (int d = 0; d < n_dets; ++d) {
        size_t nib_from_right = static_cast<size_t>(d >> 2);
        if (nib_from_right >= (end - start)) break;
        size_t pos = end - 1 - nib_from_right;
        int v = hex_char_val(hex_str[pos]);
        if (v < 0) throw std::runtime_error("Invalid hex char in syndrome");
        syn_out[d] = static_cast<uint8_t>((v >> (d & 3)) & 1);
    }
}

inline std::string format_hex_obs(const std::vector<uint64_t> &obs, int n_obs) {
    int n_hex = std::max(1, (n_obs + 3) >> 2);
    static const char *HEX = "0123456789abcdef";
    std::string out(n_hex, '0');
    for (int h = 0; h < n_hex; ++h) {
        int val = 0;
        for (int b = 0; b < 4; ++b) {
            int bit = (h << 2) + b;
            if (bit < n_obs) {
                if ((obs[bit >> 6] >> (bit & 63)) & 1ULL) val |= (1 << b);
            }
        }
        out[n_hex - 1 - h] = HEX[val];
    }
    return out;
}

inline DemData load_dem_file(const std::string &dem_path, const std::string &rounds_path = "") {
    std::ifstream in(dem_path);
    if (!in) throw std::runtime_error("Cannot open DEM file: " + dem_path);
    std::string magic;
    int nd = 0, no = 0, nm = 0;
    if (!(in >> magic >> nd >> no >> nm) || magic != "DEM_UHR_V1") {
        throw std::runtime_error("Invalid DEM header (expected DEM_UHR_V1): " + dem_path);
    }
    DemData dem;
    dem.n_dets = nd;
    dem.n_obs = no;
    dem.n_mechs = nm;
    dem.n_obs_words = std::max(1, (no + 63) >> 6);
    dem.probs.resize(nm);
    dem.llrs.resize(nm);
    dem.v_ptr.resize(nm + 1, 0);
    dem.obs_words.assign(static_cast<size_t>(nm) * dem.n_obs_words, 0ULL);

    std::vector<int> c_deg(nd, 0);
    dem.v_checks.reserve(static_cast<size_t>(nm) * 4);

    std::string p_str, tag_d, tag_l;
    for (int i = 0; i < nm; ++i) {
        int kd = 0, kl = 0;
        if (!(in >> p_str >> tag_d >> kd) || tag_d != "D") {
            throw std::runtime_error("Malformed DEM line D-block at mech " + std::to_string(i));
        }
        double p = std::stod(p_str);
        if (p <= 1e-18) p = 1e-18;
        if (p >= 0.499999) p = 0.499999;
        dem.probs[i] = p;
        double lval = std::log((1.0 - p) / p);
        if (lval < 0.01) lval = 0.01;
        if (lval > 30.0) lval = 30.0;
        dem.llrs[i] = static_cast<float>(lval);

        dem.v_ptr[i] = static_cast<int>(dem.v_checks.size());
        for (int a = 0; a < kd; ++a) {
            int d = 0;
            in >> d;
            if (d < 0 || d >= nd) throw std::runtime_error("Det index out of range");
            dem.v_checks.push_back(d);
            c_deg[d]++;
        }
        if (!(in >> tag_l >> kl) || tag_l != "L") {
            throw std::runtime_error("Malformed DEM line L-block at mech " + std::to_string(i));
        }
        for (int b = 0; b < kl; ++b) {
            int l = 0;
            in >> l;
            if (l < 0 || l >= no) throw std::runtime_error("Obs index out of range");
            dem.obs_words[static_cast<size_t>(i) * dem.n_obs_words + (l >> 6)] ^= (1ULL << (l & 63));
        }
    }
    dem.v_ptr[nm] = static_cast<int>(dem.v_checks.size());

    dem.c_ptr.assign(nd + 1, 0);
    for (int d = 0; d < nd; ++d) dem.c_ptr[d + 1] = dem.c_ptr[d] + c_deg[d];
    dem.c_vars.assign(dem.v_checks.size(), 0);
    std::vector<int> cur(dem.c_ptr.begin(), dem.c_ptr.end());
    for (int m = 0; m < nm; ++m) {
        for (int ep = dem.v_ptr[m]; ep < dem.v_ptr[m + 1]; ++ep) {
            int d = dem.v_checks[ep];
            dem.c_vars[cur[d]++] = m;
        }
    }

    if (!rounds_path.empty()) {
        std::ifstream rin(rounds_path);
        if (!rin) throw std::runtime_error("Cannot open rounds file: " + rounds_path);
        dem.det_rounds.resize(nd);
        int max_r = 0;
        for (int d = 0; d < nd; ++d) {
            if (!(rin >> dem.det_rounds[d])) {
                throw std::runtime_error("Truncated rounds file at detector " + std::to_string(d));
            }
            if (dem.det_rounds[d] > max_r) max_r = dem.det_rounds[d];
        }
        dem.has_rounds = true;
        dem.max_round = max_r;
        dem.mech_rounds.assign(nm, max_r + 1);
        int dmax = 0;
        for (int m = 0; m < nm; ++m) {
            int r_min = std::numeric_limits<int>::max();
            int r_max = std::numeric_limits<int>::min();
            for (int ep = dem.v_ptr[m]; ep < dem.v_ptr[m + 1]; ++ep) {
                int r = dem.det_rounds[dem.v_checks[ep]];
                if (r < r_min) r_min = r;
                if (r > r_max) r_max = r;
            }
            if (dem.v_ptr[m] < dem.v_ptr[m + 1]) {
                dem.mech_rounds[m] = r_min; // STRICT Claim-C3 first_round ownership
                if (r_max - r_min > dmax) dmax = r_max - r_min;
            }
        }
        dem.delta_t_max = dmax;
    }
    return dem;
}

inline WindowSpec build_window_spec(
    const DemData &dem,
    const std::vector<int> &c_global,
    const std::vector<int> &v_global,
    int t_start,
    int t_commit_end,
    int t_end
) {
    WindowSpec ws;
    ws.t_start = t_start;
    ws.t_commit_end = t_commit_end;
    ws.t_end = t_end;
    ws.c_global = c_global;
    ws.v_global = v_global;

    int nc = static_cast<int>(c_global.size());
    int nv = static_cast<int>(v_global.size());
    ws.v_in_commit.assign(nv, 0);
    std::vector<int> c_map(dem.n_dets, -1);
    for (int i = 0; i < nc; ++i) c_map[c_global[i]] = i;

    std::vector<int> c_deg(nc, 0);
    std::vector<int> v_deg(nv, 0);
    for (int vi = 0; vi < nv; ++vi) {
        int vg = v_global[vi];
        if (dem.has_rounds && dem.mech_rounds[vg] < t_commit_end) ws.v_in_commit[vi] = 1;
        for (int ep = dem.v_ptr[vg]; ep < dem.v_ptr[vg + 1]; ++ep) {
            int ci = c_map[dem.v_checks[ep]];
            if (ci >= 0) {
                c_deg[ci]++;
                v_deg[vi]++;
            }
        }
    }

    ws.c_ptr.assign(nc + 1, 0);
    for (int i = 0; i < nc; ++i) ws.c_ptr[i + 1] = ws.c_ptr[i] + c_deg[i];
    ws.n_edges = ws.c_ptr[nc];
    ws.e_to_v.assign(ws.n_edges, 0);
    ws.e_to_c.assign(ws.n_edges, 0);

    ws.v_ptr.assign(nv + 1, 0);
    for (int i = 0; i < nv; ++i) ws.v_ptr[i + 1] = ws.v_ptr[i] + v_deg[i];
    ws.v_to_e.assign(ws.n_edges, 0);

    std::vector<int> c_cur = ws.c_ptr;
    std::vector<int> v_cur = ws.v_ptr;
    for (int vi = 0; vi < nv; ++vi) {
        int vg = v_global[vi];
        for (int ep = dem.v_ptr[vg]; ep < dem.v_ptr[vg + 1]; ++ep) {
            int ci = c_map[dem.v_checks[ep]];
            if (ci >= 0) {
                int eid = c_cur[ci]++;
                ws.e_to_v[eid] = vi;
                ws.e_to_c[eid] = ci;
                ws.v_to_e[v_cur[vi]++] = eid;
            }
        }
    }
    return ws;
}

inline std::vector<WindowSpec> build_window_schedule(const DemData &dem, const SolverOptions &opts) {
    std::vector<WindowSpec> wins;
    if (!opts.windowed || !dem.has_rounds || dem.max_round + 1 <= opts.w_active + opts.w_buf) {
        std::vector<int> cg(dem.n_dets);
        std::iota(cg.begin(), cg.end(), 0);
        std::vector<int> vg(dem.n_mechs);
        std::iota(vg.begin(), vg.end(), 0);
        wins.push_back(build_window_spec(dem, cg, vg, 0, dem.max_round + 1, dem.max_round));
        if (wins[0].v_in_commit.size() == static_cast<size_t>(dem.n_mechs)) {
            std::fill(wins[0].v_in_commit.begin(), wins[0].v_in_commit.end(), 1);
        }
        return wins;
    }

    if (opts.w_buf < dem.delta_t_max) {
        throw std::runtime_error(
            "REFUSE [C3-BUFFER-VIOLATION]: w_buf=" + std::to_string(opts.w_buf) +
            " < Delta_t_max=" + std::to_string(dem.delta_t_max)
        );
    }

    int R = dem.max_round;
    int t_start = 0;
    while (t_start <= R) {
        int t_end = std::min(R, t_start + opts.w_active + opts.w_buf - 1);
        int t_commit_end = (t_end == R) ? (R + 1) : (t_start + opts.w_active);
        std::vector<int> cg;
        for (int d = 0; d < dem.n_dets; ++d) {
            if (dem.det_rounds[d] >= t_start && dem.det_rounds[d] <= t_end) cg.push_back(d);
        }
        std::vector<int> vg;
        for (int m = 0; m < dem.n_mechs; ++m) {
            if (dem.mech_rounds[m] >= t_start && dem.mech_rounds[m] <= t_end) vg.push_back(m);
        }
        wins.push_back(build_window_spec(dem, cg, vg, t_start, t_commit_end, t_end));
        if (t_end == R) break;
        t_start = t_commit_end;
    }
    return wins;
}

inline void solve_window_subset(
    const DemData &dem,
    const WindowSpec &ws,
    const std::vector<uint8_t> &global_syn,
    const SolverOptions &opts,
    SolverWorkspace &wb
) {
    int nc = static_cast<int>(ws.c_global.size());
    int nv = static_cast<int>(ws.v_global.size());
    wb.sol_loc.assign(nv, 0);
    if (nc == 0 || nv == 0) return;

    wb.syn_loc.resize(nc);
    bool any_syn = false;
    for (int ci = 0; ci < nc; ++ci) {
        uint8_t v = global_syn[ws.c_global[ci]] & 1;
        wb.syn_loc[ci] = v;
        if (v) any_syn = true;
    }
    if (!any_syn) return;

    // 1. Float Multi-leg Deterministic Normalized Min-Sum + Relay-BP (reused thread workspace)
    int ne = ws.n_edges;
    wb.c2v.resize(ne);
    wb.v2c.resize(ne);
    wb.gamma_eff.resize(nv);
    wb.post.resize(nv);
    wb.post_avg.resize(nv);
    wb.hard.resize(nv);
    wb.best_bp_sol.resize(nv);
    wb.fallback_post.resize(nv);

    bool found_bp = false;
    float best_bp_wt = std::numeric_limits<float>::infinity();
    int best_unsat = nc + 1;

    int n_legs = std::max(1, opts.n_legs);
    if (n_legs > 1) wb.v2c_prev.resize(ne);

    for (int leg = 0; leg < n_legs; ++leg) {
        float mem_weight = (leg == 0) ? 0.0f : (0.22f + 0.10f * static_cast<float>((leg - 1) & 3));
        for (int vi = 0; vi < nv; ++vi) {
            int vg = ws.v_global[vi];
            float g = dem.llrs[vg];
            if (leg > 0) {
                uint64_t h = (opts.seed ^ (static_cast<uint64_t>(leg) * 0x9e3779b97f4a7c15ULL)) + static_cast<uint64_t>(vg);
                float u = splitmix_unit_f(h);
                g *= (1.0f + (u - 0.5f) * 0.70f);
                if (g < 0.01f) g = 0.01f;
            }
            wb.gamma_eff[vi] = g;
            wb.post[vi] = g;
            wb.post_avg[vi] = 0.0f;
        }
        for (int e = 0; e < ne; ++e) {
            wb.c2v[e] = 0.0f;
            wb.v2c[e] = wb.gamma_eff[ws.e_to_v[e]];
        }
        if (leg > 0) {
            std::copy(wb.v2c.begin(), wb.v2c.end(), wb.v2c_prev.begin());
        }

        if (opts.serial_bp) {
            float one_m_mem = 1.0f - mem_weight;
            for (int it = 0; it < opts.bp_iters; ++it) {
                for (int ci = 0; ci < nc; ++ci) {
                    int beg = ws.c_ptr[ci], end = ws.c_ptr[ci + 1];
                    if (beg == end) continue;
                    int tot_neg = wb.syn_loc[ci];
                    float m1 = 1e9f, m2 = 1e9f;
                    int arg_m1 = -1;
                    for (int e = beg; e < end; ++e) {
                        int vi = ws.e_to_v[e];
                        float raw_v2c = wb.post[vi] - wb.c2v[e];
                        float msg = (leg == 0) ? raw_v2c : (one_m_mem * raw_v2c + mem_weight * wb.v2c_prev[e]);
                        if (msg > 30.0f) msg = 30.0f;
                        if (msg < -30.0f) msg = -30.0f;
                        if (leg > 0) wb.v2c_prev[e] = msg;
                        wb.v2c[e] = msg;
                        if (msg < 0.0f) tot_neg ^= 1;
                        float av = std::abs(msg);
                        if (av < m1) {
                            m2 = m1;
                            m1 = av;
                            arg_m1 = e;
                        } else if (av < m2) {
                            m2 = av;
                        }
                    }
                    for (int e = beg; e < end; ++e) {
                        int s_out = tot_neg ^ (wb.v2c[e] < 0.0f ? 1 : 0);
                        float mag = (e == arg_m1 ? m2 : m1) * opts.alpha_nms;
                        if (mag > 25.0f) mag = 25.0f;
                        float c_new = (s_out ? -mag : mag);
                        wb.post[ws.e_to_v[e]] += (c_new - wb.c2v[e]);
                        wb.c2v[e] = c_new;
                    }
                }

                float inv_it = 1.0f / static_cast<float>(it + 1);
                for (int vi = 0; vi < nv; ++vi) {
                    float sum = wb.gamma_eff[vi];
                    int beg = ws.v_ptr[vi], end = ws.v_ptr[vi + 1];
                    for (int k = beg; k < end; ++k) sum += wb.c2v[ws.v_to_e[k]];
                    wb.post[vi] = sum;
                    wb.hard[vi] = (sum < 0.0f) ? 1 : 0;
                    wb.post_avg[vi] += sum;
                }

                int unsat = 0;
                for (int ci = 0; ci < nc; ++ci) {
                    int p = 0;
                    for (int e = ws.c_ptr[ci]; e < ws.c_ptr[ci + 1]; ++e) p ^= wb.hard[ws.e_to_v[e]];
                    if (p != wb.syn_loc[ci]) ++unsat;
                }

                if (unsat < best_unsat) {
                    best_unsat = unsat;
                    for (int vi = 0; vi < nv; ++vi) {
                        wb.fallback_post[vi] = wb.post_avg[vi] * inv_it;
                    }
                }

                if (unsat == 0) {
                    float wt = 0.0f;
                    for (int vi = 0; vi < nv; ++vi) {
                        if (wb.hard[vi]) wt += dem.llrs[ws.v_global[vi]];
                    }
                    if (!found_bp || wt < best_bp_wt) {
                        found_bp = true;
                        best_bp_wt = wt;
                        std::copy(wb.hard.begin(), wb.hard.end(), wb.best_bp_sol.begin());
                    }
                    break;
                }
            }
        } else {
            for (int it = 0; it < opts.bp_iters; ++it) {
            // Check node update (float Normalized Min-Sum)
            for (int ci = 0; ci < nc; ++ci) {
                int s_par = wb.syn_loc[ci];
                int beg = ws.c_ptr[ci], end = ws.c_ptr[ci + 1];
                if (beg == end) continue;
                int tot_neg = s_par;
                float m1 = 1e9f, m2 = 1e9f;
                int arg_m1 = -1;
                for (int e = beg; e < end; ++e) {
                    float v = wb.v2c[e];
                    if (v < 0.0f) tot_neg ^= 1;
                    float av = std::abs(v);
                    if (av < m1) {
                        m2 = m1;
                        m1 = av;
                        arg_m1 = e;
                    } else if (av < m2) {
                        m2 = av;
                    }
                }
                for (int e = beg; e < end; ++e) {
                    int s_out = tot_neg ^ (wb.v2c[e] < 0.0f ? 1 : 0);
                    float mag = (e == arg_m1 ? m2 : m1) * opts.alpha_nms;
                    if (mag > 25.0f) mag = 25.0f;
                    wb.c2v[e] = (s_out ? -mag : mag);
                }
            }

            // Variable update + damping (0.20f on Leg 0 to break flooding 2-cycles; relay memory on Legs > 0)
            for (int vi = 0; vi < nv; ++vi) {
                float sum = wb.gamma_eff[vi];
                int beg = ws.v_ptr[vi], end = ws.v_ptr[vi + 1];
                for (int k = beg; k < end; ++k) sum += wb.c2v[ws.v_to_e[k]];
                wb.post[vi] = sum;
                wb.hard[vi] = (sum < 0.0f) ? 1 : 0;
                if (leg == 0) {
                    if (it == 0) {
                        for (int k = beg; k < end; ++k) {
                            int e = ws.v_to_e[k];
                            float msg = sum - wb.c2v[e];
                            if (msg > 30.0f) msg = 30.0f;
                            if (msg < -30.0f) msg = -30.0f;
                            wb.v2c[e] = msg;
                        }
                    } else {
                        for (int k = beg; k < end; ++k) {
                            int e = ws.v_to_e[k];
                            float msg = 0.80f * (sum - wb.c2v[e]) + 0.20f * wb.v2c[e];
                            if (msg > 30.0f) msg = 30.0f;
                            if (msg < -30.0f) msg = -30.0f;
                            wb.v2c[e] = msg;
                        }
                    }
                } else {
                    float one_m_mem = 1.0f - mem_weight;
                    for (int k = beg; k < end; ++k) {
                        int e = ws.v_to_e[k];
                        float msg = one_m_mem * (sum - wb.c2v[e]) + mem_weight * wb.v2c_prev[e];
                        if (msg > 30.0f) msg = 30.0f;
                        if (msg < -30.0f) msg = -30.0f;
                        wb.v2c_prev[e] = msg;
                        wb.v2c[e] = msg;
                    }
                }
            }

            int unsat = 0;
            for (int ci = 0; ci < nc; ++ci) {
                int p = 0;
                for (int e = ws.c_ptr[ci]; e < ws.c_ptr[ci + 1]; ++e) p ^= wb.hard[ws.e_to_v[e]];
                if (p != wb.syn_loc[ci]) ++unsat;
            }

            if (unsat < best_unsat) {
                best_unsat = unsat;
                std::copy(wb.post.begin(), wb.post.end(), wb.fallback_post.begin());
            }

            if (unsat == 0) {
                float wt = 0.0f;
                for (int vi = 0; vi < nv; ++vi) {
                    if (wb.hard[vi]) wt += dem.llrs[ws.v_global[vi]];
                }
                if (!found_bp || wt < best_bp_wt) {
                    found_bp = true;
                    best_bp_wt = wt;
                    std::copy(wb.hard.begin(), wb.hard.end(), wb.best_bp_sol.begin());
                }
                    break;
                }
            }
        }
        if (leg == 0 && found_bp && !opts.all_legs) break;
    }

    if (found_bp) {
        std::copy(wb.best_bp_sol.begin(), wb.best_bp_sol.end(), wb.sol_loc.begin());
        return;
    }

    // 2. Flat-Bitset Two-Phase Syndrome-BFS OSD-0 + OSD-CS (reusing thread workspace!)
    int nw = std::max(1, (nc + 63) >> 6);
    wb.piv_pos.assign(nc, -1);
    wb.piv_vecs.assign(static_cast<size_t>(nc) * nw, 0ULL);
    wb.piv_combs.assign(static_cast<size_t>(nc) * nw, 0ULL);
    wb.S_vars.clear();
    if (static_cast<int>(wb.S_vars.capacity()) < nc) wb.S_vars.reserve(nc);
    wb.np_cands.clear();

    auto highest_bit_from = [](const uint64_t *vec, int &w_hi) -> int {
        while (w_hi >= 0) {
            if (vec[w_hi] != 0ULL) {
                return (w_hi << 6) + (63 - __builtin_clzll(vec[w_hi]));
            }
            --w_hi;
        }
        return -1;
    };

    wb.work_vec.resize(nw);
    wb.work_comb.resize(nw);
    wb.s_rem.assign(nw, 0ULL);
    wb.s_comb.assign(nw, 0ULL);
    for (int ci = 0; ci < nc; ++ci) {
        if (wb.syn_loc[ci]) wb.s_rem[ci >> 6] |= (1ULL << (ci & 63));
    }

    auto reduce_vec = [&](uint64_t *v, uint64_t *c, int &w_hi) -> int {
        while (true) {
            int hb = highest_bit_from(v, w_hi);
            if (hb < 0) return -1;
            int idx = wb.piv_pos[hb];
            if (idx < 0) return hb;
            const uint64_t *pv = &wb.piv_vecs[static_cast<size_t>(idx) * nw];
            const uint64_t *pc = &wb.piv_combs[static_cast<size_t>(idx) * nw];
            int vlim = (hb >> 6) + 1;
            for (int w = 0; w < vlim; ++w) v[w] ^= pv[w];
            int clim = (static_cast<int>(wb.S_vars.size()) >> 6) + 1;
            if (clim > nw) clim = nw;
            for (int w = 0; w < clim; ++w) c[w] ^= pc[w];
        }
    };

    wb.used_col.assign(nv, 0);
    auto add_candidate_col = [&](int vi, int cs_limit) -> bool {
        if (wb.used_col[vi]) return false;
        wb.used_col[vi] = 1;
        std::fill(wb.work_vec.begin(), wb.work_vec.end(), 0ULL);
        std::fill(wb.work_comb.begin(), wb.work_comb.end(), 0ULL);
        int v_whi = 0;
        for (int kp = ws.v_ptr[vi]; kp < ws.v_ptr[vi + 1]; ++kp) {
            int ci = ws.e_to_c[ws.v_to_e[kp]];
            int wd = ci >> 6;
            if (wd > v_whi) v_whi = wd;
            wb.work_vec[wd] ^= (1ULL << (ci & 63));
        }
        int hb = reduce_vec(wb.work_vec.data(), wb.work_comb.data(), v_whi);
        if (hb >= 0) {
            int r_id = static_cast<int>(wb.S_vars.size());
            if (r_id < nc) {
                wb.work_comb[r_id >> 6] |= (1ULL << (r_id & 63));
                wb.piv_pos[hb] = r_id;
                wb.S_vars.push_back(vi);
                std::copy(wb.work_vec.begin(), wb.work_vec.end(), &wb.piv_vecs[static_cast<size_t>(r_id) * nw]);
                std::copy(wb.work_comb.begin(), wb.work_comb.end(), &wb.piv_combs[static_cast<size_t>(r_id) * nw]);
                if ((wb.s_rem[hb >> 6] >> (hb & 63)) & 1ULL) {
                    int s_w = nw - 1;
                    reduce_vec(wb.s_rem.data(), wb.s_comb.data(), s_w);
                }
            }
            return true;
        } else if (static_cast<int>(wb.np_cands.size()) < cs_limit) {
            wb.np_cands.push_back({vi, wb.work_comb});
        }
        return false;
    };

    auto cmp_post = [&](int a, int b) {
        if (wb.fallback_post[a] != wb.fallback_post[b]) return wb.fallback_post[a] < wb.fallback_post[b];
        return ws.v_global[a] < ws.v_global[b];
    };

    int k_seed = std::min(nv, std::max(128, std::min(nc, 256)));
    int k_cs_seed = std::max(4, opts.osd_cs_cand / 2);
    wb.order.resize(nv);
    std::iota(wb.order.begin(), wb.order.end(), 0);
    if (k_seed < nv) {
        std::partial_sort(wb.order.begin(), wb.order.begin() + k_seed, wb.order.end(), cmp_post);
    } else {
        std::sort(wb.order.begin(), wb.order.end(), cmp_post);
    }

    int s_whi = nw - 1;
    for (int pos = 0; pos < k_seed; ++pos) {
        if (highest_bit_from(wb.s_rem.data(), s_whi) < 0 &&
            static_cast<int>(wb.np_cands.size()) >= k_cs_seed &&
            pos >= std::min(k_seed, 128)) {
            break;
        }
        add_candidate_col(wb.order[pos], k_cs_seed);
    }

    {
        int sw = nw - 1;
        if (highest_bit_from(wb.s_rem.data(), sw) >= 0) {
            wb.seen_chk.assign(nc, 0);
            wb.q_chk.clear();
            for (int pass = 0; pass < 2; ++pass) {
                int sw_p = nw - 1;
                if (highest_bit_from(wb.s_rem.data(), sw_p) < 0) break;
                for (int ci = 0; ci < nc; ++ci) {
                    if (!wb.seen_chk[ci] && ((wb.s_rem[ci >> 6] >> (ci & 63)) & 1ULL)) {
                        wb.seen_chk[ci] = 1;
                        wb.q_chk.push_back(ci);
                    }
                }
                size_t qh = 0;
                while (qh < wb.q_chk.size()) {
                    int sw_loop = nw - 1;
                    if (highest_bit_from(wb.s_rem.data(), sw_loop) < 0) break;
                    int ci = wb.q_chk[qh++];
                    wb.local_nbrs.clear();
                    for (int ep = ws.c_ptr[ci]; ep < ws.c_ptr[ci + 1]; ++ep) {
                        int vi = ws.e_to_v[ep];
                        if (!wb.used_col[vi]) wb.local_nbrs.push_back(vi);
                    }
                    std::sort(wb.local_nbrs.begin(), wb.local_nbrs.end(), cmp_post);
                    for (int vi : wb.local_nbrs) {
                        if (add_candidate_col(vi, opts.osd_cs_cand)) {
                            for (int kp = ws.v_ptr[vi]; kp < ws.v_ptr[vi + 1]; ++kp) {
                                int nci = ws.e_to_c[ws.v_to_e[kp]];
                                if (!wb.seen_chk[nci]) {
                                    wb.seen_chk[nci] = 1;
                                    wb.q_chk.push_back(nci);
                                }
                            }
                            int sw_chk = nw - 1;
                            if (highest_bit_from(wb.s_rem.data(), sw_chk) < 0) break;
                        }
                    }
                }
            }
        }
    }

    {
        int s_whi_fin = nw - 1;
        reduce_vec(wb.s_rem.data(), wb.s_comb.data(), s_whi_fin);
    }

    int nS = static_cast<int>(wb.S_vars.size());
    wb.S_llrs.resize(nS);
    for (int r = 0; r < nS; ++r) wb.S_llrs[r] = dem.llrs[ws.v_global[wb.S_vars[r]]];

    auto eval_comb_cost = [&](const std::vector<uint64_t> &c, float extra_llr) -> float {
        float tot = extra_llr;
        for (int w = 0; w < nw; ++w) {
            uint64_t m = c[w];
            while (m) {
                int b = __builtin_ctzll(m);
                int r = (w << 6) + b;
                if (r < nS) tot += wb.S_llrs[r];
                m &= (m - 1);
            }
        }
        return tot;
    };

    float best_wt = eval_comb_cost(wb.s_comb, 0.0f);
    int best_mode = 0;
    int best_a = -1, best_b = -1;

    int kcs = static_cast<int>(wb.np_cands.size());
    wb.tmp_c.resize(nw);
    for (int a = 0; a < kcs; ++a) {
        float la = dem.llrs[ws.v_global[wb.np_cands[a].vi]];
        for (int w = 0; w < nw; ++w) wb.tmp_c[w] = wb.s_comb[w] ^ wb.np_cands[a].comb[w];
        float w1 = eval_comb_cost(wb.tmp_c, la);
        if (w1 < best_wt) {
            best_wt = w1;
            best_mode = 1;
            best_a = a;
        }
        for (int b = a + 1; b < kcs; ++b) {
            float lb = dem.llrs[ws.v_global[wb.np_cands[b].vi]];
            for (int w = 0; w < nw; ++w) {
                wb.tmp_c[w] = wb.s_comb[w] ^ wb.np_cands[a].comb[w] ^ wb.np_cands[b].comb[w];
            }
            float w2 = eval_comb_cost(wb.tmp_c, la + lb);
            if (w2 < best_wt) {
                best_wt = w2;
                best_mode = 2;
                best_a = a;
                best_b = b;
            }
        }
    }

    wb.fin_c = wb.s_comb;
    if (best_mode >= 1) {
        wb.sol_loc[wb.np_cands[best_a].vi] = 1;
        for (int w = 0; w < nw; ++w) wb.fin_c[w] ^= wb.np_cands[best_a].comb[w];
    }
    if (best_mode == 2) {
        wb.sol_loc[wb.np_cands[best_b].vi] = 1;
        for (int w = 0; w < nw; ++w) wb.fin_c[w] ^= wb.np_cands[best_b].comb[w];
    }
    for (int w = 0; w < nw; ++w) {
        uint64_t m = wb.fin_c[w];
        while (m) {
            int b = __builtin_ctzll(m);
            int r = (w << 6) + b;
            if (r < nS) wb.sol_loc[wb.S_vars[r]] = 1;
            m &= (m - 1);
        }
    }
}

inline std::vector<uint64_t> decode_shot_windows(
    const DemData &dem,
    const std::vector<WindowSpec> &wins,
    const std::vector<uint8_t> &syn_in,
    const SolverOptions &opts,
    SolverWorkspace &wb
) {
    std::vector<uint64_t> pred_obs(dem.n_obs_words, 0ULL);
    wb.syn_cur = syn_in;

    for (const auto &ws : wins) {
        solve_window_subset(dem, ws, wb.syn_cur, opts, wb);
        for (size_t vi = 0; vi < ws.v_global.size(); ++vi) {
            if (!wb.sol_loc[vi] || !ws.v_in_commit[vi]) continue;
            int vg = ws.v_global[vi];
            for (int w = 0; w < dem.n_obs_words; ++w) {
                pred_obs[w] ^= dem.obs_words[static_cast<size_t>(vg) * dem.n_obs_words + w];
            }
            for (int ep = dem.v_ptr[vg]; ep < dem.v_ptr[vg + 1]; ++ep) {
                wb.syn_cur[dem.v_checks[ep]] ^= 1;
            }
        }
    }
    return pred_obs;
}

inline std::vector<uint64_t> decode_shot_windows(
    const DemData &dem,
    const std::vector<WindowSpec> &wins,
    const std::vector<uint8_t> &syn_in,
    const SolverOptions &opts
) {
    SolverWorkspace wb;
    return decode_shot_windows(dem, wins, syn_in, opts, wb);
}

} // namespace uhr_accel
