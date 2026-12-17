#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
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

namespace uhr_accel {

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline double u01_from_u64(uint64_t x) {
    return static_cast<double>(x >> 11) * (1.0 / 9007199254740992.0);
}

struct SolverOptions {
    std::string mode = "telescope"; // "telescope", "relay", "mwpm"
    uint64_t seed = 0;
    bool windowed = false;
    bool sector_project = true;
    int w_active = 2;
    int w_buf = 3;
    int bp_iters = 30;
    int n_legs = 8;
    int s_stop = 1; // Stop Relay once n_valid_legs >= s_stop (unless all_legs)
    float alpha_nms = 0.625f;
    float s0_damp = 0.65f;
    int osd_cs_cand = 64;
    int bnb_max_vars = 20;
    int mwpm_k_near = 32;
    bool all_legs = false;
    bool serial_bp = true;
};

struct SparseDem {
    int n_dets = 0;
    int n_obs = 0;
    int n_obs_words = 1;
    int n_mechs = 0;
    int delta_t_max = 0;

    std::vector<int> det_rounds;
    std::vector<double> probs;
    std::vector<float> llrs;
    std::vector<int> checks_ptr;
    std::vector<int> checks_vars;
    std::vector<int> v_ptr;
    std::vector<int> v_checks;
    std::vector<uint64_t> obs_words;
};

inline double parse_rational_prob(const std::string &tok) {
    auto slash = tok.find('/');
    if (slash == std::string::npos) {
        return std::stod(tok);
    }
    double num = std::stod(tok.substr(0, slash));
    double den = std::stod(tok.substr(slash + 1));
    return (den > 0.0) ? (num / den) : 0.0;
}

inline SparseDem load_dem_file(const std::string &dem_path, const std::string &rounds_path = "") {
    std::ifstream fin(dem_path);
    if (!fin) {
        throw std::runtime_error("Cannot open DEM file: " + dem_path);
    }
    std::string header;
    int nd = 0, no = 0, nm = 0;
    if (!(fin >> header >> nd >> no >> nm) || header != "DEM_UHR_V1") {
        throw std::runtime_error("Invalid DEM header in " + dem_path);
    }

    SparseDem dem;
    dem.n_dets = nd;
    dem.n_obs = no;
    dem.n_obs_words = std::max(1, (no + 63) / 64);
    dem.n_mechs = nm;
    dem.det_rounds.assign(nd, 0);
    dem.probs.reserve(nm);
    dem.llrs.reserve(nm);
    dem.obs_words.assign(static_cast<size_t>(nm) * dem.n_obs_words, 0ULL);

    if (!rounds_path.empty()) {
        std::ifstream fr(rounds_path);
        if (!fr) {
            throw std::runtime_error("Cannot open rounds file: " + rounds_path);
        }
        for (int i = 0; i < nd; ++i) {
            if (!(fr >> dem.det_rounds[i])) {
                throw std::runtime_error("Short rounds file " + rounds_path);
            }
        }
    }

    std::vector<std::vector<int>> tmp_c2v(nd);
    dem.v_ptr.assign(nm + 1, 0);
    for (int m = 0; m < nm; ++m) {
        std::string ptok, d_tag, l_tag;
        int kd = 0, kl = 0;
        if (!(fin >> ptok >> d_tag >> kd) || d_tag != "D") {
            throw std::runtime_error("Malformed mechanism D-section at idx " + std::to_string(m));
        }
        double p = parse_rational_prob(ptok);
        double pc = std::min(0.4999999, std::max(1e-15, p));
        dem.probs.push_back(p);
        dem.llrs.push_back(static_cast<float>(std::log((1.0 - pc) / pc)));

        dem.v_ptr[m] = static_cast<int>(dem.v_checks.size());
        int r_min = std::numeric_limits<int>::max();
        int r_max = std::numeric_limits<int>::min();
        for (int i = 0; i < kd; ++i) {
            int d = 0;
            if (!(fin >> d) || d < 0 || d >= nd) {
                throw std::runtime_error("Detector out of bounds at mech " + std::to_string(m));
            }
            dem.v_checks.push_back(d);
            tmp_c2v[d].push_back(m);
            r_min = std::min(r_min, dem.det_rounds[d]);
            r_max = std::max(r_max, dem.det_rounds[d]);
        }
        if (kd > 0 && !rounds_path.empty()) {
            dem.delta_t_max = std::max(dem.delta_t_max, r_max - r_min);
        }

        if (!(fin >> l_tag >> kl) || l_tag != "L") {
            throw std::runtime_error("Malformed mechanism L-section at idx " + std::to_string(m));
        }
        for (int j = 0; j < kl; ++j) {
            int l = 0;
            if (!(fin >> l) || l < 0 || l >= no) {
                throw std::runtime_error("Observable out of bounds at mech " + std::to_string(m));
            }
            dem.obs_words[static_cast<size_t>(m) * dem.n_obs_words + (l >> 6)] |= (1ULL << (l & 63));
        }
    }
    dem.v_ptr[nm] = static_cast<int>(dem.v_checks.size());

    dem.checks_ptr.assign(nd + 1, 0);
    for (int d = 0; d < nd; ++d) {
        dem.checks_ptr[d] = static_cast<int>(dem.checks_vars.size());
        dem.checks_vars.insert(dem.checks_vars.end(), tmp_c2v[d].begin(), tmp_c2v[d].end());
    }
    dem.checks_ptr[nd] = static_cast<int>(dem.checks_vars.size());
    return dem;
}

inline void parse_hex_syndrome(const std::string &hex, int n_dets, std::vector<uint8_t> &syn_out) {
    syn_out.assign(n_dets, 0);
    std::string clean;
    clean.reserve(hex.size());
    for (char c : hex) {
        if (c != ' ' && c != '\t' && c != '\r' && c != '\n') {
            clean.push_back(c);
        }
    }
    const int n_chars = static_cast<int>(clean.size());
    for (int ci = 0; ci < n_chars; ++ci) {
        char ch = clean[n_chars - 1 - ci];
        int val = 0;
        if (ch >= '0' && ch <= '9') val = ch - '0';
        else if (ch >= 'a' && ch <= 'f') val = 10 + (ch - 'a');
        else if (ch >= 'A' && ch <= 'F') val = 10 + (ch - 'A');
        else throw std::runtime_error(std::string("Invalid hex char: ") + ch);

        for (int b = 0; b < 4; ++b) {
            int bit = (ci << 2) + b;
            if (bit < n_dets && ((val >> b) & 1)) {
                syn_out[bit] = 1;
            }
        }
    }
}

inline std::string format_hex_obs(const std::vector<uint64_t> &obs, int n_obs) {
    static const char *HEX = "0123456789abcdef";
    const int n_chars = std::max(1, (n_obs + 3) >> 2);
    std::string out(n_chars, '0');
    for (int ci = 0; ci < n_chars; ++ci) {
        int val = 0;
        for (int b = 0; b < 4; ++b) {
            int bit = (ci << 2) + b;
            if (bit < n_obs) {
                int w = bit >> 6;
                if (w < static_cast<int>(obs.size()) && ((obs[w] >> (bit & 63)) & 1ULL)) {
                    val |= (1 << b);
                }
            }
        }
        out[n_chars - 1 - ci] = HEX[val];
    }
    return out;
}

struct WindowSpec {
    int r_start = 0;
    int r_commit_end = 0;
    int r_buf_end = 0;
    std::vector<int> local_dets;
    std::vector<int> local_mechs;
    std::vector<int> global_to_local_det;
    std::vector<uint8_t> commit_mech_flag;
};

struct SubProblem {
    int n_c = 0;
    int n_v = 0;
    int gf2_rank = 0;
    std::vector<int> global_dets;
    std::vector<int> global_mechs;
    std::vector<float> llrs;
    std::vector<int> c_ptr;
    std::vector<int> c_vars;
    std::vector<int> v_ptr;
    std::vector<int> v_checks;
    std::vector<int> c2v_edge;
};

struct MwpmGraph {
    struct AdjEdge {
        int to = -1; // [0..n_dets-1]
        int64_t weight = 0;
        std::vector<uint64_t> obs_words;
    };
    int n_dets = 0;
    int n_obs_words = 1;
    int deg1_count = 0;
    int deg2_count = 0;
    int hyper_count = 0;
    int split_count = 0;
    int unsplit_count = 0;
    std::vector<std::vector<AdjEdge>> adj;
    std::vector<int64_t> bnd_w;
    std::vector<std::vector<uint64_t>> bnd_obs;
    bool graph_ready = false;
};

struct DecodedState {
    bool use_projected_dem = false;
    SparseDem proj_dem;
    std::vector<int> proj_det_map;
    std::vector<SubProblem> full_components;
    std::vector<WindowSpec> windows;
    std::vector<std::vector<SubProblem>> window_components;
    MwpmGraph mwpm_graph;
};

struct SolverWorkspace {
    std::vector<uint8_t> proj_syn;
    std::vector<uint8_t> cur_syn;
    std::vector<uint8_t> local_syn;
    std::vector<int> active_vars;
    std::vector<float> c2v;
    std::vector<float> v2c;
    std::vector<float> post;
    std::vector<float> prev_post;
    std::vector<float> best_post;
    std::vector<float> eff_llr;
    std::vector<float> sum_post;
    std::vector<float> mean_post;
    std::vector<uint8_t> hard_e;
    std::vector<uint8_t> best_e;
    std::vector<uint8_t> trial_syn;
    std::vector<int> perm;
    std::vector<int> inv_perm;
    // Reusable scratch for column-wise incremental GF(2) OSD-CS
    std::vector<uint64_t> basis_cols;
    std::vector<uint64_t> basis_deps;
    std::vector<int> piv_row_of_bit;
    std::vector<int> piv_orig_col;
    std::vector<uint64_t> cur_col;
    std::vector<uint64_t> cur_dep;
    std::vector<uint64_t> free_deps;
    std::vector<int> free_orig_cols;
    std::vector<uint64_t> rhs_vec;
    std::vector<uint64_t> x_piv_dep;
    // Reusable scratch for MWPM Dijkstra & dual-violation oracle
    std::vector<int64_t> dist_arr;
    std::vector<int> parent_det;
    std::vector<int> parent_edge_idx;
    std::vector<int> touched;
    std::vector<int64_t> mwpm_r2;
    std::vector<int> mwpm_owner;
    std::vector<uint64_t> mwpm_obs_acc;
    std::vector<int> mwpm_touched;
    std::vector<int> mwpm_det_to_def;
    // Per-worker telemetry counters
    uint64_t stat_s0_hits = 0;
    uint64_t stat_s1_hits = 0;
    uint64_t stat_s2_hits = 0;
    uint64_t stat_s3_improved = 0;
};

struct VecIntHash {
    size_t operator()(const std::vector<int> &v) const noexcept {
        size_t h = 0x9e3779b97f4a7c15ULL ^ v.size();
        for (int x : v) {
            uint64_t u = splitmix64(static_cast<uint64_t>(static_cast<uint32_t>(x)));
            h ^= static_cast<size_t>(u) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        }
        return h;
    }
};

struct ProjKey {
    std::vector<int> dets;
    std::vector<uint64_t> obs;
    bool operator==(const ProjKey &other) const noexcept {
        return dets == other.dets && obs == other.obs;
    }
};

struct ProjKeyHash {
    size_t operator()(const ProjKey &k) const noexcept {
        size_t h = VecIntHash{}(k.dets);
        for (uint64_t w : k.obs) {
            uint64_t u = splitmix64(w);
            h ^= static_cast<size_t>(u) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        }
        return h;
    }
};

// Automatic CSS observable-relevant sector projection:
// Strips decomposable Y/XZ coupled mechanisms when finding pure-sector connected components
// touching any observable, verifies dropped_obs == 0 across ALL mechanisms, and merges
// projected mechanisms cleanly with independent XOR combination.
inline bool build_projected_dem(
    const SparseDem &dem,
    SparseDem &proj_out,
    std::vector<int> &rel_to_orig_det
) {
    if (dem.n_dets <= 0 || dem.n_obs <= 0 || dem.n_mechs <= 0) return false;
    const int nd = dem.n_dets;
    const int nm = dem.n_mechs;
    const int now = dem.n_obs_words;

    std::vector<std::vector<int>> det_lists(nm);
    std::unordered_set<std::vector<int>, VecIntHash> sig_set;
    sig_set.reserve(static_cast<size_t>(nm) * 2);
    std::vector<std::vector<int>> by_d0(nd);

    for (int m = 0; m < nm; ++m) {
        auto &dl = det_lists[m];
        dl.assign(dem.v_checks.begin() + dem.v_ptr[m], dem.v_checks.begin() + dem.v_ptr[m + 1]);
        std::sort(dl.begin(), dl.end());
        dl.erase(std::unique(dl.begin(), dl.end()), dl.end());
        if (!dl.empty()) {
            sig_set.insert(dl);
            by_d0[dl[0]].push_back(m);
        }
    }

    std::vector<uint8_t> pure(nm, 1);
    std::vector<int> rem;
    for (int m = 0; m < nm; ++m) {
        const auto &dl = det_lists[m];
        const size_t sz_m = dl.size();
        if (sz_m < 2) continue;
        for (int cand_m : by_d0[dl[0]]) {
            const auto &cl = det_lists[cand_m];
            const size_t sz_c = cl.size();
            if (sz_c >= sz_m) continue;
            // Sorted two-pointer subset check: cl \subset dl?
            size_t i = 0, j = 0;
            rem.clear();
            while (i < sz_m && j < sz_c) {
                if (dl[i] == cl[j]) {
                    ++i;
                    ++j;
                } else if (dl[i] < cl[j]) {
                    rem.push_back(dl[i++]);
                } else {
                    break;
                }
            }
            if (j == sz_c) {
                while (i < sz_m) rem.push_back(dl[i++]);
                if (!rem.empty() && sig_set.find(rem) != sig_set.end()) {
                    pure[m] = 0;
                    break;
                }
            }
        }
    }

    auto has_obs_nz = [&](int m) -> bool {
        const size_t base = static_cast<size_t>(m) * now;
        for (int w = 0; w < now; ++w) {
            if (dem.obs_words[base + w] != 0ULL) return true;
        }
        return false;
    };

    std::vector<std::vector<int>> adj(nd);
    std::vector<uint8_t> in_rel(nd, 0);
    std::vector<int> q_bfs;
    for (int m = 0; m < nm; ++m) {
        if (!pure[m] || det_lists[m].empty()) continue;
        const auto &dl = det_lists[m];
        if (has_obs_nz(m)) {
            for (int d : dl) {
                if (!in_rel[d]) {
                    in_rel[d] = 1;
                    q_bfs.push_back(d);
                }
            }
        }
        const int u0 = dl[0];
        for (size_t k = 1; k < dl.size(); ++k) {
            int uk = dl[k];
            adj[u0].push_back(uk);
            adj[uk].push_back(u0);
        }
    }
    for (size_t head = 0; head < q_bfs.size(); ++head) {
        int u = q_bfs[head];
        for (int v : adj[u]) {
            if (!in_rel[v]) {
                in_rel[v] = 1;
                q_bfs.push_back(v);
            }
        }
    }

    rel_to_orig_det.clear();
    std::vector<int> orig_to_rel(nd, -1);
    for (int d = 0; d < nd; ++d) {
        if (in_rel[d]) {
            orig_to_rel[d] = static_cast<int>(rel_to_orig_det.size());
            rel_to_orig_det.push_back(d);
        }
    }
    const int rel_nd = static_cast<int>(rel_to_orig_det.size());
    if (rel_nd == 0 || rel_nd == nd) {
        rel_to_orig_det.clear();
        return false;
    }

    // Exact safety check: ensure zero mechanisms lose observable support completely
    for (int m = 0; m < nm; ++m) {
        if (!has_obs_nz(m)) continue;
        bool hits_rel = false;
        for (int d : det_lists[m]) {
            if (in_rel[d]) {
                hits_rel = true;
                break;
            }
        }
        if (!hits_rel) {
            rel_to_orig_det.clear();
            return false;
        }
    }

    struct ProjEntry {
        ProjKey key;
        double prob = 0.0;
    };
    std::vector<ProjEntry> grouped;
    grouped.reserve(nm / 4 + 16);
    std::unordered_map<ProjKey, size_t, ProjKeyHash> key_to_idx;
    key_to_idx.reserve(nm / 2 + 16);

    ProjKey tmp_key;
    tmp_key.obs.resize(now);
    for (int m = 0; m < nm; ++m) {
        tmp_key.dets.clear();
        for (int d : det_lists[m]) {
            int rd = orig_to_rel[d];
            if (rd >= 0) tmp_key.dets.push_back(rd);
        }
        const size_t base = static_cast<size_t>(m) * now;
        bool obs_nz = false;
        for (int w = 0; w < now; ++w) {
            uint64_t ow = dem.obs_words[base + w];
            tmp_key.obs[w] = ow;
            if (ow != 0ULL) obs_nz = true;
        }
        if (tmp_key.dets.empty() && !obs_nz) continue;
        double pm = dem.probs[m];
        auto it = key_to_idx.find(tmp_key);
        if (it == key_to_idx.end()) {
            size_t idx = grouped.size();
            key_to_idx.emplace(tmp_key, idx);
            grouped.push_back({tmp_key, pm});
        } else {
            double &acc = grouped[it->second].prob;
            acc = acc + pm - 2.0 * acc * pm;
        }
    }

    const int rel_nm = static_cast<int>(grouped.size());
    proj_out = SparseDem{};
    proj_out.n_dets = rel_nd;
    proj_out.n_obs = dem.n_obs;
    proj_out.n_obs_words = now;
    proj_out.n_mechs = rel_nm;
    proj_out.det_rounds.resize(rel_nd);
    for (int d = 0; d < rel_nd; ++d) {
        proj_out.det_rounds[d] = dem.det_rounds[rel_to_orig_det[d]];
    }
    proj_out.probs.resize(rel_nm);
    proj_out.llrs.resize(rel_nm);
    proj_out.obs_words.assign(static_cast<size_t>(rel_nm) * now, 0ULL);
    proj_out.v_ptr.assign(rel_nm + 1, 0);

    std::vector<std::vector<int>> tmp_c2v(rel_nd);
    for (int m = 0; m < rel_nm; ++m) {
        const auto &ge = grouped[m];
        double p = ge.prob;
        double pc = std::min(0.4999999, std::max(1e-15, p));
        proj_out.probs[m] = p;
        proj_out.llrs[m] = static_cast<float>(std::log((1.0 - pc) / pc));
        proj_out.v_ptr[m] = static_cast<int>(proj_out.v_checks.size());
        int r_min = std::numeric_limits<int>::max();
        int r_max = std::numeric_limits<int>::min();
        for (int rd : ge.key.dets) {
            proj_out.v_checks.push_back(rd);
            tmp_c2v[rd].push_back(m);
            r_min = std::min(r_min, proj_out.det_rounds[rd]);
            r_max = std::max(r_max, proj_out.det_rounds[rd]);
        }
        if (!ge.key.dets.empty()) {
            proj_out.delta_t_max = std::max(proj_out.delta_t_max, r_max - r_min);
        }
        const size_t base = static_cast<size_t>(m) * now;
        for (int w = 0; w < now; ++w) {
            proj_out.obs_words[base + w] = ge.key.obs[w];
        }
    }
    proj_out.v_ptr[rel_nm] = static_cast<int>(proj_out.v_checks.size());
    proj_out.checks_ptr.assign(rel_nd + 1, 0);
    for (int d = 0; d < rel_nd; ++d) {
        proj_out.checks_ptr[d] = static_cast<int>(proj_out.checks_vars.size());
        proj_out.checks_vars.insert(proj_out.checks_vars.end(), tmp_c2v[d].begin(), tmp_c2v[d].end());
    }
    proj_out.checks_ptr[rel_nd] = static_cast<int>(proj_out.checks_vars.size());
    return true;
}

inline std::vector<SubProblem> build_connected_components(
    const SparseDem &dem,
    const std::vector<int> &sub_dets,
    const std::vector<int> &sub_mechs
) {
    const int nd = dem.n_dets;
    std::vector<int> d_in_sub(nd, -1);
    for (size_t i = 0; i < sub_dets.size(); ++i) d_in_sub[sub_dets[i]] = static_cast<int>(i);

    std::vector<int> m_in_sub(dem.n_mechs, -1);
    for (size_t j = 0; j < sub_mechs.size(); ++j) m_in_sub[sub_mechs[j]] = static_cast<int>(j);

    std::vector<uint8_t> det_vis(sub_dets.size(), 0);
    std::vector<uint8_t> mech_vis(sub_mechs.size(), 0);
    std::vector<SubProblem> out;

    std::vector<int> comp_d, comp_m, q_d;
    for (int sd = 0; sd < static_cast<int>(sub_dets.size()); ++sd) {
        if (det_vis[sd]) continue;
        comp_d.clear();
        comp_m.clear();
        q_d.clear();
        det_vis[sd] = 1;
        q_d.push_back(sd);
        for (size_t head = 0; head < q_d.size(); ++head) {
            int ld = q_d[head];
            int gd = sub_dets[ld];
            comp_d.push_back(gd);
            for (int mp = dem.checks_ptr[gd]; mp < dem.checks_ptr[gd + 1]; ++mp) {
                int gm = dem.checks_vars[mp];
                int lm = m_in_sub[gm];
                if (lm < 0 || mech_vis[lm]) continue;
                mech_vis[lm] = 1;
                comp_m.push_back(gm);
                for (int dp = dem.v_ptr[gm]; dp < dem.v_ptr[gm + 1]; ++dp) {
                    int ngd = dem.v_checks[dp];
                    int nld = d_in_sub[ngd];
                    if (nld >= 0 && !det_vis[nld]) {
                        det_vis[nld] = 1;
                        q_d.push_back(nld);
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

        std::unordered_map<int, int> gd2loc;
        gd2loc.reserve(sp.n_c * 2);
        for (int i = 0; i < sp.n_c; ++i) gd2loc[comp_d[i]] = i;

        std::vector<std::vector<int>> lc(sp.n_c);
        sp.v_ptr.assign(sp.n_v + 1, 0);
        for (int v = 0; v < sp.n_v; ++v) {
            int gm = comp_m[v];
            sp.llrs.push_back(dem.llrs[gm]);
            sp.v_ptr[v] = static_cast<int>(sp.v_checks.size());
            for (int dp = dem.v_ptr[gm]; dp < dem.v_ptr[gm + 1]; ++dp) {
                auto it = gd2loc.find(dem.v_checks[dp]);
                if (it != gd2loc.end()) {
                    sp.v_checks.push_back(it->second);
                    lc[it->second].push_back(v);
                }
            }
        }
        sp.v_ptr[sp.n_v] = static_cast<int>(sp.v_checks.size());
        sp.c_ptr.assign(sp.n_c + 1, 0);
        for (int c = 0; c < sp.n_c; ++c) {
            sp.c_ptr[c] = static_cast<int>(sp.c_vars.size());
            sp.c_vars.insert(sp.c_vars.end(), lc[c].begin(), lc[c].end());
        }
        sp.c_ptr[sp.n_c] = static_cast<int>(sp.c_vars.size());

        // Precompute CSR edge index mapping once per SubProblem
        const int nnz = static_cast<int>(sp.v_checks.size());
        sp.c2v_edge.assign(nnz, -1);
        std::vector<int> c_fill = sp.c_ptr;
        for (int v = 0; v < sp.n_v; ++v) {
            for (int e_v = sp.v_ptr[v]; e_v < sp.v_ptr[v + 1]; ++e_v) {
                sp.c2v_edge[c_fill[sp.v_checks[e_v]]++] = e_v;
            }
        }

        // Precompute exact GF(2) column rank once for early termination in OSD-CS
        const int rw = std::max(1, (sp.n_c + 63) >> 6);
        std::vector<int> piv_row(sp.n_c, -1);
        std::vector<uint64_t> basis_mat(static_cast<size_t>(sp.n_c) * rw, 0ULL);
        std::vector<uint64_t> col_buf(rw, 0ULL);
        int rk = 0;
        for (int v = 0; v < sp.n_v && rk < sp.n_c; ++v) {
            std::fill(col_buf.begin(), col_buf.end(), 0ULL);
            for (int cp = sp.v_ptr[v]; cp < sp.v_ptr[v + 1]; ++cp) {
                int r = sp.v_checks[cp];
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
        sp.gf2_rank = rk;
        out.push_back(std::move(sp));
    }
    return out;
}

inline std::vector<WindowSpec> build_window_schedule(const SparseDem &dem, const SolverOptions &opts) {
    if (!opts.windowed || dem.n_dets == 0) {
        WindowSpec ws;
        ws.local_dets.resize(dem.n_dets);
        std::iota(ws.local_dets.begin(), ws.local_dets.end(), 0);
        ws.local_mechs.resize(dem.n_mechs);
        std::iota(ws.local_mechs.begin(), ws.local_mechs.end(), 0);
        ws.global_to_local_det.resize(dem.n_dets);
        std::iota(ws.global_to_local_det.begin(), ws.global_to_local_det.end(), 0);
        ws.commit_mech_flag.assign(dem.n_mechs, 1);
        return {ws};
    }

    int max_r = 0;
    for (int r : dem.det_rounds) max_r = std::max(max_r, r);
    const int wa = std::max(1, opts.w_active);
    const int wb = std::max(0, opts.w_buf);

    std::vector<int> mech_min_r(dem.n_mechs, max_r + 1);
    std::vector<int> mech_max_r(dem.n_mechs, 0);
    for (int m = 0; m < dem.n_mechs; ++m) {
        for (int dp = dem.v_ptr[m]; dp < dem.v_ptr[m + 1]; ++dp) {
            int r = dem.det_rounds[dem.v_checks[dp]];
            mech_min_r[m] = std::min(mech_min_r[m], r);
            mech_max_r[m] = std::max(mech_max_r[m], r);
        }
    }

    std::vector<WindowSpec> wins;
    std::vector<uint8_t> committed_mech(dem.n_mechs, 0);
    for (int rs = 0; rs <= max_r; rs += wa) {
        WindowSpec ws;
        ws.r_start = rs;
        ws.r_commit_end = std::min(max_r, rs + wa - 1);
        ws.r_buf_end = std::min(max_r, ws.r_commit_end + wb);
        ws.global_to_local_det.assign(dem.n_dets, -1);
        for (int d = 0; d < dem.n_dets; ++d) {
            if (dem.det_rounds[d] >= rs && dem.det_rounds[d] <= ws.r_buf_end) {
                ws.global_to_local_det[d] = static_cast<int>(ws.local_dets.size());
                ws.local_dets.push_back(d);
            }
        }
        ws.commit_mech_flag.assign(dem.n_mechs, 0);
        for (int m = 0; m < dem.n_mechs; ++m) {
            if (committed_mech[m]) continue;
            if (mech_min_r[m] >= rs && mech_min_r[m] <= ws.r_buf_end) {
                ws.local_mechs.push_back(m);
                if (mech_min_r[m] <= ws.r_commit_end || ws.r_buf_end >= max_r) {
                    committed_mech[m] = 1;
                    ws.commit_mech_flag[m] = 1;
                }
            }
        }
        if (!ws.local_mechs.empty()) {
            wins.push_back(std::move(ws));
        }
        if (ws.r_buf_end >= max_r) break;
    }
    return wins;
}

// ---------- Exact Column-Wise Incremental GF(2) Pivot Basis + OSD-CS Helper ----------
inline bool run_packed_osd_cs(
    const SubProblem &sp,
    const std::vector<int> &sub_checks_list,
    const std::vector<int> &sub_vars_order, // ordered ascending by LLR (highest error prob first!)
    const std::vector<uint8_t> &target_sub,
    int osd_cs_cand,
    int target_rank, // pass sp.gf2_rank when sub_checks_list == all checks; else -1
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
        for (int cp = sp.v_ptr[v]; cp < sp.v_ptr[v + 1]; ++cp) {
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

    // Reduce target_sub against incremental basis to obtain exact OSD-0 pivot assignment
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
                return false; // Syndrome outside column span (inconsistent!)
            }
            const uint64_t *bcol = &wb.basis_cols[static_cast<size_t>(b) * rw];
            const uint64_t *bdep = &wb.basis_deps[static_cast<size_t>(b) * rw];
            for (int ww = w; ww < rw; ++ww) wb.rhs_vec[ww] ^= bcol[ww];
            for (int ww = 0; ww < rw; ++ww) wb.x_piv_dep[ww] ^= bdep[ww];
        }
    }

    // Base OSD-0 cost using sparse set bits of x_piv_dep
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

    // Order-1 free flips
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

    // Order-2 free pairs among top min(16, n_cand)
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

// ---------- S3 Exact Small-Cluster Branch-and-Bound Polish (<= 24 vars) ----------
inline void run_s3_cluster_bnb(
    const SubProblem &sp,
    const std::vector<uint8_t> &target_syn,
    const std::vector<float> &soft_post,
    int max_vars,
    std::vector<uint8_t> &best_e,
    double &best_cost
) {
    // Collect active support of best_e + lowest-LLR adjacent variables up to max_vars:
    std::vector<uint8_t> in_sub(sp.n_v, 0);
    std::vector<int> v_sub;
    for (int v = 0; v < sp.n_v; ++v) {
        if (best_e[v] && static_cast<int>(v_sub.size()) < max_vars) {
            in_sub[v] = 1;
            v_sub.push_back(v);
        }
    }
    if (v_sub.empty() || static_cast<int>(v_sub.size()) >= max_vars) return;

    // Expand 1 hop across checks touched by v_sub, ranked by soft_post ascending:
    std::vector<int> cands;
    std::vector<uint8_t> seen_cand = in_sub;
    for (int u : v_sub) {
        for (int cp = sp.v_ptr[u]; cp < sp.v_ptr[u + 1]; ++cp) {
            int c = sp.v_checks[cp];
            for (int vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1]; ++vp) {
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
    if (k <= 1 || k > 24) return;

    // Collect check closure N(v_sub), compute fixed residual syndrome from best_e \ v_sub:
    std::vector<int> c_sub;
    std::vector<uint8_t> seen_c(sp.n_c, 0);
    for (int u : v_sub) {
        for (int cp = sp.v_ptr[u]; cp < sp.v_ptr[u + 1]; ++cp) {
            int c = sp.v_checks[cp];
            if (!seen_c[c]) {
                seen_c[c] = 1;
                c_sub.push_back(c);
            }
        }
    }
    const int nc_s = static_cast<int>(c_sub.size());
    if (nc_s > 64) return; // fast uint64_t syndrome bitmask!

    std::unordered_map<int, int> c2bit;
    for (int bi = 0; bi < nc_s; ++bi) c2bit[c_sub[bi]] = bi;

    uint64_t res_target = 0ULL;
    for (int bi = 0; bi < nc_s; ++bi) {
        int c = c_sub[bi];
        uint8_t syn = target_syn[c];
        for (int vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1]; ++vp) {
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
        for (int cp = sp.v_ptr[u]; cp < sp.v_ptr[u + 1]; ++cp) {
            var_mask[i] |= (1ULL << c2bit[sp.v_checks[cp]]);
        }
    }

    // Order variables by decreasing LLR? No, check suffix OR mask pruning!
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
        if ((cur_m ^ res_target) & ~suffix_or[idx]) return; // unreachable checks!
        if (idx == k) {
            if (cur_m == res_target && cur_w < best_sub) {
                best_sub = cur_w;
                best_assign = cur_assign;
                improved = true;
            }
            return;
        }
        // Try 0 first (if already low cost), then 1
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
}

// Sparse B&B wrapper reporting whether S3 improved the solution
inline bool run_s3_cluster_bnb_tracked(
    const SubProblem &sp,
    const std::vector<uint8_t> &target_syn,
    const std::vector<float> &soft_post,
    int max_vars,
    std::vector<uint8_t> &best_e,
    double &best_cost
) {
    const double before = best_cost;
    run_s3_cluster_bnb(sp, target_syn, soft_post, max_vars, best_e, best_cost);
    return best_cost < before - 1e-12;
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

// ---------- Core Stateless S0->S1->S2->S3 Telescope Solver ----------
inline std::vector<uint8_t> solve_component_bp_osd_bnb(
    const SubProblem &sp,
    const std::vector<uint8_t> &target_syn,
    const SolverOptions &opts,
    SolverWorkspace &wb
) {
    const int nc = sp.n_c;
    const int nv = sp.n_v;
    std::vector<uint8_t> zero_out(nv, 0);
    if (nv == 0 || nc == 0) return zero_out;

    int init_unsat = 0;
    for (int c = 0; c < nc; ++c) {
        if (target_syn[c]) init_unsat++;
    }
    if (init_unsat == 0) return zero_out;

    const int nnz = static_cast<int>(sp.v_checks.size());
    wb.v2c.assign(nnz, 0.0f);
    wb.c2v.assign(nnz, 0.0f);
    wb.post.assign(nv, 0.0f);
    wb.prev_post = sp.llrs;
    wb.best_post = sp.llrs;
    wb.eff_llr = sp.llrs;
    wb.sum_post.assign(nv, 0.0f);
    wb.mean_post.resize(nv);
    int post_samples = 0;
    wb.best_e.assign(nv, 0);
    wb.trial_syn = target_syn;

    bool best_valid = false;
    double best_cost = std::numeric_limits<double>::infinity();
    int min_unsat = nc + 1;

    // Sparse incremental syndrome evaluation: only touches post_vec[v] < 0 variables
    auto eval_syndrome_sparse = [&](const std::vector<float> &post_vec, double &out_c, int &out_unsat, int &out_wt) -> bool {
        out_c = 0.0;
        int cur_unsat = init_unsat;
        wb.active_vars.clear();
        for (int v = 0; v < nv; ++v) {
            if (post_vec[v] < 0.0f) {
                wb.active_vars.push_back(v);
                out_c += sp.llrs[v];
                for (int e = sp.v_ptr[v]; e < sp.v_ptr[v + 1]; ++e) {
                    int c = sp.v_checks[e];
                    wb.trial_syn[c] ^= 1;
                    cur_unsat += wb.trial_syn[c] ? 1 : -1;
                }
            }
        }
        // Revert trial_syn cleanly back to target_syn
        for (int v : wb.active_vars) {
            for (int e = sp.v_ptr[v]; e < sp.v_ptr[v + 1]; ++e) {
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
        for (int it = 0; it < iters; ++it) {
            for (int c = 0; c < nc; ++c) {
                const int beg = sp.c_ptr[c];
                const int end = sp.c_ptr[c + 1];
                if (beg == end) continue;
                int sign_tot = target_syn[c] ? -1 : 1;
                float min1 = 1e30f, min2 = 1e30f;
                int arg_min1 = -1;
                for (int cp = beg; cp < end; ++cp) {
                    int e = sp.c2v_edge[cp];
                    int v = sp.c_vars[cp];
                    float msg = wb.post[v] - wb.c2v[e];
                    wb.v2c[e] = msg;
                    if (msg < 0.0f) sign_tot = -sign_tot;
                    float am = std::fabs(msg);
                    if (am < min1) {
                        min2 = min1;
                        min1 = am;
                        arg_min1 = cp;
                    } else if (am < min2) {
                        min2 = am;
                    }
                }
                for (int cp = beg; cp < end; ++cp) {
                    int e = sp.c2v_edge[cp];
                    int v = sp.c_vars[cp];
                    int s = (wb.v2c[e] < 0.0f) ? -sign_tot : sign_tot;
                    float mag = (cp == arg_min1) ? min2 : min1;
                    float raw_c2v = opts.alpha_nms * static_cast<float>(s) * mag;
                    raw_c2v = std::clamp(raw_c2v, -32.0f, 32.0f);
                    float next_c2v = damp_new * raw_c2v + (1.0f - damp_new) * wb.c2v[e];
                    wb.post[v] += (next_c2v - wb.c2v[e]);
                    wb.c2v[e] = next_c2v;
                }
            }
            if (it >= iters / 2) {
                for (int v = 0; v < nv; ++v) {
                    wb.sum_post[v] += std::clamp(wb.post[v], -24.0f, 24.0f);
                }
                post_samples++;
            }
            double c_cost = 0.0;
            int unsat = 0, wt = 0;
            if (eval_syndrome_sparse(wb.post, c_cost, unsat, wt)) {
                leg_valid = true;
                if (!best_valid || c_cost < best_cost) {
                    best_valid = true;
                    best_cost = c_cost;
                    commit_active_to_best_e();
                    wb.best_post = wb.post;
                }
                best_leg_wt = std::min(best_leg_wt, wt);
                break; // Exit remaining BP iterations immediately on first valid convergence
            } else if (!best_valid && unsat < min_unsat) {
                min_unsat = unsat;
                wb.best_post = wb.post;
                commit_active_to_best_e();
            }
        }
        return {leg_valid, best_leg_wt};
    };

    int n_valid_legs = 0;

    // Stage S0: Fast Serial NMS
    wb.eff_llr = sp.llrs;
    {
        auto [s0_valid, s0_wt] = run_serial_nms_leg(std::min(20, opts.bp_iters), opts.s0_damp);
        if (s0_valid) {
            n_valid_legs++;
            wb.stat_s0_hits++;
        }
        if (best_valid && !opts.all_legs && (n_valid_legs >= opts.s_stop || s0_wt <= 1)) {
            if (opts.mode == "telescope") {
                if (run_s3_cluster_bnb_tracked(sp, target_syn, wb.best_post, opts.bnb_max_vars, wb.best_e, best_cost)) {
                    wb.stat_s3_improved++;
                }
            }
            return wb.best_e;
        }
    }

    // Stage S1: Stateless Disordered-Memory Relay-BP (legs 1..n_legs)
    const int legs = (opts.mode == "relay" || opts.mode == "telescope") ? std::max(1, opts.n_legs) : 1;
    wb.prev_post = wb.post;
    bool s1_counted = false;
    for (int r = 1; r < legs; ++r) {
        if (!opts.all_legs && n_valid_legs >= opts.s_stop) break;
        const uint64_t leg_mix = opts.seed ^ (static_cast<uint64_t>(r) * 0x9e3779b97f4a7c15ULL);
        for (int v = 0; v < nv; ++v) {
            double u = u01_from_u64(splitmix64(leg_mix ^ static_cast<uint64_t>(v + 1)));
            float g = static_cast<float>(-0.25 + 0.90 * u);
            float blended = (1.0f - g) * sp.llrs[v] + g * std::clamp(wb.prev_post[v], -24.0f, 24.0f);
            wb.eff_llr[v] = std::clamp(blended, -24.0f, 24.0f);
        }
        auto [leg_valid, leg_wt] = run_serial_nms_leg(opts.bp_iters, 0.85f);
        if (leg_valid) {
            n_valid_legs++;
            if (!s1_counted) {
                wb.stat_s1_hits++;
                s1_counted = true;
            }
        }
        wb.prev_post = wb.post;
        if (!opts.all_legs && (n_valid_legs >= opts.s_stop || (leg_valid && leg_wt <= 1))) break;
    }

    // Stage S2: Single-Pass Sparse-PLU Union-Find LSD-CS (S2a) + Stage S2c Rescue + Full-Component OSD-CS fallback (S2b)
    if (!best_valid) {
        wb.perm.resize(nv);
        std::vector<int> parent(nc), roots, col, tmp, int_vars;
        std::vector<uint8_t> cl_active(nc, 0), cl_has_def(nc, 0), in_cl(nc, 0), seen_v(nv, 0);
        std::vector<std::vector<int>> cl_checks(nc), cl_rem_syn(nc), piv_row(nc);
        std::vector<uint8_t> comp_syn, e_comp;

        auto find_r = [&](int x) {
            int r = x;
            while (parent[r] != r) r = parent[r];
            while (parent[x] != r) {
                int p = parent[x];
                parent[x] = r;
                x = p;
            }
            return r;
        };

        auto run_s2a_uf_lsd = [&](const std::vector<float> &score_vec, int osd_cand,
                                  std::vector<uint8_t> &out_e, double &out_c, int &out_max_cl) -> bool {
            std::iota(wb.perm.begin(), wb.perm.end(), 0);
            std::sort(wb.perm.begin(), wb.perm.end(), [&](int a, int b) {
                return score_vec[a] < score_vec[b];
            });
            std::iota(parent.begin(), parent.end(), 0);
            std::fill(cl_active.begin(), cl_active.end(), 0);
            std::fill(cl_has_def.begin(), cl_has_def.end(), 0);
            int n_active = 0;
            for (int c = 0; c < nc; ++c) {
                cl_checks[c].assign(1, c);
                cl_rem_syn[c].clear();
                piv_row[c].clear();
                if (target_syn[c]) {
                    cl_active[c] = 1;
                    cl_has_def[c] = 1;
                    cl_rem_syn[c].push_back(c);
                    n_active++;
                }
            }
            auto reduce_rem_syn = [&](std::vector<int> &rem_syn) {
                size_t scan = 0;
                while (scan < rem_syn.size()) {
                    const int b = rem_syn[scan];
                    if (!piv_row[b].empty()) {
                        xor_sorted_ints(rem_syn, piv_row[b], tmp);
                        scan = static_cast<size_t>(
                            std::lower_bound(rem_syn.begin(), rem_syn.end(), b) - rem_syn.begin());
                    } else {
                        ++scan;
                    }
                }
            };
            roots.clear();
            col.clear();
            tmp.clear();
            for (int idx = 0; idx < nv && n_active > 0; ++idx) {
                const int v = wb.perm[idx];
                const int beg = sp.v_ptr[v], end = sp.v_ptr[v + 1];
                if (beg == end) continue;
                roots.clear();
                bool any_act = false;
                for (int ep = beg; ep < end; ++ep) {
                    const int r = find_r(sp.v_checks[ep]);
                    bool dup = false;
                    for (int rr : roots) {
                        if (rr == r) { dup = true; break; }
                    }
                    if (!dup) {
                        roots.push_back(r);
                        if (cl_active[r]) any_act = true;
                    }
                }
                if (!any_act) continue;

                int big = roots[0];
                for (int r : roots) {
                    if (cl_checks[r].size() > cl_checks[big].size()) big = r;
                }
                int act_removed = 0;
                for (int r : roots) {
                    if (r == big) continue;
                    if (cl_active[r]) {
                        cl_active[r] = 0;
                        act_removed++;
                    }
                    if (cl_has_def[r]) cl_has_def[big] = 1;
                    parent[r] = big;
                    cl_checks[big].insert(cl_checks[big].end(), cl_checks[r].begin(), cl_checks[r].end());
                    if (!cl_rem_syn[r].empty()) xor_sorted_ints(cl_rem_syn[big], cl_rem_syn[r], tmp);
                    cl_checks[r].clear();
                    cl_rem_syn[r].clear();
                }
                if (!cl_active[big]) {
                    cl_active[big] = 1;
                    act_removed--;
                }
                n_active -= act_removed;
                if (roots.size() > 1 && !cl_rem_syn[big].empty()) {
                    reduce_rem_syn(cl_rem_syn[big]);
                }

                col.assign(sp.v_checks.begin() + beg, sp.v_checks.begin() + end);
                std::sort(col.begin(), col.end());
                while (!col.empty() && !piv_row[col[0]].empty()) {
                    xor_sorted_ints(col, piv_row[col[0]], tmp);
                }
                if (!col.empty()) {
                    const int lsb = col[0];
                    piv_row[lsb] = col;
                    if (std::binary_search(cl_rem_syn[big].begin(), cl_rem_syn[big].end(), lsb)) {
                        reduce_rem_syn(cl_rem_syn[big]);
                    }
                }
                if (cl_rem_syn[big].empty() && cl_active[big]) {
                    cl_active[big] = 0;
                    n_active--;
                }
            }

            out_max_cl = 0;
            if (n_active != 0) return false;
            out_e.assign(nv, 0);
            bool all_ok = true;
            for (int r = 0; r < nc; ++r) {
                if (parent[r] != r || !cl_has_def[r]) continue;
                const auto &cks = cl_checks[r];
                out_max_cl = std::max(out_max_cl, static_cast<int>(cks.size()));
                if (static_cast<int>(cks.size()) == nc) {
                    std::vector<int> all_checks(nc);
                    std::iota(all_checks.begin(), all_checks.end(), 0);
                    double c_comp = 0.0;
                    if (run_packed_osd_cs(sp, all_checks, wb.perm, target_syn, osd_cand, sp.gf2_rank, e_comp, c_comp, wb)) {
                        for (int v = 0; v < nv; ++v) {
                            if (e_comp[v]) out_e[v] ^= 1;
                        }
                    } else {
                        all_ok = false;
                        break;
                    }
                    continue;
                }
                for (int c : cks) in_cl[c] = 1;
                int_vars.clear();
                for (int c : cks) {
                    for (int vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1]; ++vp) {
                        const int v = sp.c_vars[vp];
                        if (seen_v[v]) continue;
                        seen_v[v] = 1;
                        bool inside = true;
                        for (int ep = sp.v_ptr[v]; ep < sp.v_ptr[v + 1]; ++ep) {
                            if (!in_cl[sp.v_checks[ep]]) { inside = false; break; }
                        }
                        if (inside) int_vars.push_back(v);
                    }
                }
                for (int c : cks) {
                    for (int vp = sp.c_ptr[c]; vp < sp.c_ptr[c + 1]; ++vp) seen_v[sp.c_vars[vp]] = 0;
                    in_cl[c] = 0;
                }
                std::sort(int_vars.begin(), int_vars.end(), [&](int a, int b) {
                    return score_vec[a] < score_vec[b];
                });
                comp_syn.resize(cks.size());
                for (size_t i = 0; i < cks.size(); ++i) comp_syn[i] = target_syn[cks[i]];
                double c_comp = 0.0;
                if (run_packed_osd_cs(sp, cks, int_vars, comp_syn, osd_cand, -1, e_comp, c_comp, wb)) {
                    for (int v : int_vars) {
                        if (e_comp[v]) out_e[v] ^= 1;
                    }
                } else {
                    all_ok = false;
                    break;
                }
            }
            if (!all_ok) return false;
            double c_tot = 0.0;
            for (int v = 0; v < nv; ++v) {
                if (out_e[v]) c_tot += sp.llrs[v];
            }
            out_c = c_tot;
            return true;
        };

        auto run_s2b_full = [&](const std::vector<float> &score_vec, int osd_cand,
                                std::vector<uint8_t> &out_e, double &out_c) -> bool {
            std::iota(wb.perm.begin(), wb.perm.end(), 0);
            std::sort(wb.perm.begin(), wb.perm.end(), [&](int a, int b) {
                return score_vec[a] < score_vec[b];
            });
            std::vector<int> all_checks(nc);
            std::iota(all_checks.begin(), all_checks.end(), 0);
            return run_packed_osd_cs(sp, all_checks, wb.perm, target_syn, osd_cand, sp.gf2_rank, out_e, out_c, wb);
        };

        std::vector<uint8_t> cand_e;
        double cand_c = std::numeric_limits<double>::infinity();
        int max_cl0 = 0;

        // Try 0 (Fast Path): S2a on best_post
        bool try0_ok = run_s2a_uf_lsd(wb.best_post, opts.osd_cs_cand, cand_e, cand_c, max_cl0);
        if (try0_ok) {
            best_valid = true;
            best_cost = cand_c;
            wb.best_e = std::move(cand_e);
        }

        // Immediate S2b baseline on best_post whenever Try 0 fails (guarantees cost <= Fix A v2)
        if (!try0_ok) {
            if (run_s2b_full(wb.best_post, opts.osd_cs_cand, cand_e, cand_c)) {
                best_valid = true;
                best_cost = cand_c;
                wb.best_e = std::move(cand_e);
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
                }
            }
        }

        // Stage S2c Rescue (only on failure, UF-LSD miss, or large-cluster percolation max_cl0 > 64)
        if (!best_valid || !try0_ok || max_cl0 > 64) {
            int mcl1 = 999999, mcl2 = 999999, tmp_mcl = 0;
            // Rescue 1: mean_post
            if (run_s2a_uf_lsd(wb.mean_post, std::max(opts.osd_cs_cand, 96), cand_e, cand_c, tmp_mcl)) {
                mcl1 = tmp_mcl;
                if (!best_valid || cand_c < best_cost) {
                    best_valid = true;
                    best_cost = cand_c;
                    wb.best_e = std::move(cand_e);
                }
            }
            // Rescue 2: prior LLRs (only if a BP-informed baseline is already valid so blind prior never preempts S2b)
            if (best_valid && run_s2a_uf_lsd(sp.llrs, std::max(opts.osd_cs_cand, 96), cand_e, cand_c, tmp_mcl)) {
                mcl2 = tmp_mcl;
                if (cand_c < best_cost) {
                    best_cost = cand_c;
                    wb.best_e = std::move(cand_e);
                }
            }
            // Rescue 3: 16 extra disordered Relay-BP legs + mean_post S2a / S2b
            int min_mcl = std::min({try0_ok ? max_cl0 : 999999, mcl1, mcl2});
            if (!best_valid || min_mcl > 128) {
                const int extra_iters = std::max(opts.bp_iters, 50);
                for (int r = legs; r < legs + 16; ++r) {
                    const uint64_t leg_mix = opts.seed ^ (static_cast<uint64_t>(r) * 0x9e3779b97f4a7c15ULL);
                    for (int v = 0; v < nv; ++v) {
                        double u = u01_from_u64(splitmix64(leg_mix ^ static_cast<uint64_t>(v + 1)));
                        float g = static_cast<float>(-0.25 + 0.90 * u);
                        float blended = (1.0f - g) * sp.llrs[v] + g * std::clamp(wb.prev_post[v], -24.0f, 24.0f);
                        wb.eff_llr[v] = std::clamp(blended, -24.0f, 24.0f);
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

        // S2b: Full-Component Column-Wise Incremental OSD-CS Fallback directly on target_syn
        if (!best_valid) {
            if (run_s2b_full(wb.best_post, std::max(opts.osd_cs_cand, 96), cand_e, cand_c)) {
                best_valid = true;
                best_cost = cand_c;
                wb.best_e = std::move(cand_e);
            }
        }
        if (best_valid) wb.stat_s2_hits++;
    }

    // Stage S3: Exact Small-Cluster Branch-and-Bound Local ML Polish
    if (best_valid && opts.mode == "telescope") {
        if (run_s3_cluster_bnb_tracked(sp, target_syn, wb.best_post, opts.bnb_max_vars, wb.best_e, best_cost)) {
            wb.stat_s3_improved++;
        }
    }
    return wb.best_e;
}

// ---------- Exact Integer Kuo/Gabow Edmonds' Blossom MWPM (O(V^3)) with Dual Export ----------
struct SparseCostEdge {
    int u = 0;
    int v = 0;
    int64_t cost = 0;
};

inline std::vector<int> edmonds_blossom_mwpm_sparse(
    int n_v,
    const std::vector<SparseCostEdge> &edges,
    int64_t *out_W_TOP = nullptr,
    std::vector<int64_t> *out_lab = nullptr,
    std::vector<int> *out_blossom_id = nullptr
) {
    if (n_v == 0) {
        if (out_W_TOP) *out_W_TOP = 0;
        if (out_lab) out_lab->clear();
        if (out_blossom_id) out_blossom_id->clear();
        return {};
    }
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
    if (out_W_TOP) *out_W_TOP = W_TOP;
    if (out_lab) {
        out_lab->resize(N);
        for (int i = 1; i <= N; ++i) (*out_lab)[i - 1] = lab[i];
    }
    if (out_blossom_id) {
        out_blossom_id->assign(N, 0);
        for (int i = 1; i <= N; ++i) {
            if (st[i] > N && lab[st[i]] > 0) (*out_blossom_id)[i - 1] = st[i];
        }
    }
    std::vector<int> res(N, -1);
    for (int i = 1; i <= N; ++i) {
        if (match_edge[i].w > 0) res[i - 1] = match_edge[i].v - 1;
    }
    return res;
}

inline std::vector<int> edmonds_blossom_mwpm_duals(
    int n_v,
    const std::vector<std::vector<int64_t>> &cost_mat,
    int64_t *out_W_TOP = nullptr,
    std::vector<int64_t> *out_lab = nullptr,
    std::vector<int> *out_blossom_id = nullptr
) {
    const int64_t INF_EDGE = (1LL << 45);
    std::vector<SparseCostEdge> edges;
    edges.reserve(static_cast<size_t>(n_v) * 8 + 16);
    for (int i = 0; i < n_v; ++i) {
        for (int j = i + 1; j < n_v; ++j) {
            if (cost_mat[i][j] < 0) throw std::runtime_error("edmonds_blossom_mwpm negative cost");
            if (cost_mat[i][j] < INF_EDGE) {
                edges.push_back({i, j, cost_mat[i][j]});
            }
        }
    }
    return edmonds_blossom_mwpm_sparse(n_v, edges, out_W_TOP, out_lab, out_blossom_id);
}

inline std::vector<int> edmonds_blossom_mwpm(int n_v, const std::vector<std::vector<int64_t>> &cost_mat) {
    return edmonds_blossom_mwpm_duals(n_v, cost_mat, nullptr, nullptr, nullptr);
}

// ---------- MWPM Graph Builder (Hyperedge Splitting + Boundary Dijkstra) ----------
inline MwpmGraph build_mwpm_graph(const SparseDem &dem) {
    MwpmGraph g;
    g.n_dets = dem.n_dets;
    g.n_obs_words = dem.n_obs_words;
    const int nd = dem.n_dets;
    const int BND = nd;
    const int64_t INF_EDGE = (1LL << 45);
    const double SCALE = 10000.0;

    struct EdgeAgg {
        double p = 0.0;
        double best_single_p = -1.0;
        std::vector<uint64_t> obs;
    };
    auto make_key = [](int a, int b) -> uint64_t {
        if (a > b) std::swap(a, b);
        return (static_cast<uint64_t>(static_cast<uint32_t>(a)) << 32) | static_cast<uint32_t>(b);
    };

    std::unordered_map<uint64_t, EdgeAgg> edge_map;
    edge_map.reserve(dem.n_mechs * 2 + 16);

    auto upsert_edge = [&](int a, int b, double p, const uint64_t *obs_ptr) {
        uint64_t key = make_key(a, b);
        auto &ea = edge_map[key];
        if (ea.obs.empty()) {
            ea.p = p;
            ea.best_single_p = p;
            ea.obs.assign(obs_ptr, obs_ptr + dem.n_obs_words);
        } else {
            ea.p = ea.p + p - 2.0 * ea.p * p;
            if (p > ea.best_single_p) {
                ea.best_single_p = p;
                ea.obs.assign(obs_ptr, obs_ptr + dem.n_obs_words);
            }
        }
    };

    std::vector<int> hyper_mechs;
    for (int m = 0; m < dem.n_mechs; ++m) {
        const int beg = dem.v_ptr[m];
        const int end = dem.v_ptr[m + 1];
        const int kd = end - beg;
        if (kd == 0) continue;
        if (kd == 1) {
            g.deg1_count++;
            upsert_edge(dem.v_checks[beg], BND, dem.probs[m], &dem.obs_words[static_cast<size_t>(m) * dem.n_obs_words]);
        } else if (kd == 2) {
            g.deg2_count++;
            upsert_edge(dem.v_checks[beg], dem.v_checks[beg + 1], dem.probs[m], &dem.obs_words[static_cast<size_t>(m) * dem.n_obs_words]);
        } else {
            g.hyper_count++;
            hyper_mechs.push_back(m);
        }
    }

    for (int m : hyper_mechs) {
        const int beg = dem.v_ptr[m];
        const int end = dem.v_ptr[m + 1];
        const int kd = end - beg;
        const double pm = dem.probs[m];
        const uint64_t *m_obs = &dem.obs_words[static_cast<size_t>(m) * dem.n_obs_words];

        std::vector<int> dets(dem.v_checks.begin() + beg, dem.v_checks.begin() + end);
        bool split_done = false;
        uint64_t best_k1 = 0, best_k2 = 0;
        double best_score = -1.0;

        auto eval_pair = [&](uint64_t k1, uint64_t k2) {
            auto it1 = edge_map.find(k1);
            if (it1 == edge_map.end()) return;
            auto it2 = edge_map.find(k2);
            if (it2 == edge_map.end()) return;
            bool obs_eq = true;
            for (int w = 0; w < dem.n_obs_words; ++w) {
                if ((it1->second.obs[w] ^ it2->second.obs[w]) != m_obs[w]) {
                    obs_eq = false;
                    break;
                }
            }
            double score = (obs_eq ? 1e6 : 0.0) + it1->second.best_single_p * it2->second.best_single_p;
            if (!split_done || score > best_score) {
                split_done = true;
                best_score = score;
                best_k1 = k1;
                best_k2 = k2;
            }
        };

        if (kd == 4) {
            const int pairs[3][4] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}};
            for (int t = 0; t < 3; ++t) {
                eval_pair(make_key(dets[pairs[t][0]], dets[pairs[t][1]]),
                          make_key(dets[pairs[t][2]], dets[pairs[t][3]]));
            }
        } else if (kd == 3) {
            const int triples[3][3] = {{0, 1, 2}, {0, 2, 1}, {1, 2, 0}};
            for (int t = 0; t < 3; ++t) {
                eval_pair(make_key(dets[triples[t][0]], dets[triples[t][1]]),
                          make_key(dets[triples[t][2]], BND));
            }
        }

        if (split_done) {
            g.split_count++;
            auto &e1 = edge_map[best_k1];
            auto &e2 = edge_map[best_k2];
            e1.p = e1.p + pm - 2.0 * e1.p * pm;
            e2.p = e2.p + pm - 2.0 * e2.p * pm;
        } else {
            g.unsplit_count++;
        }
    }

    g.adj.assign(nd, {});
    g.bnd_w.assign(nd, INF_EDGE);
    g.bnd_obs.assign(nd, std::vector<uint64_t>(dem.n_obs_words, 0ULL));

    using PNode = std::pair<int64_t, int>;
    std::priority_queue<PNode, std::vector<PNode>, std::greater<PNode>> pq;

    for (const auto &kv : edge_map) {
        int a = static_cast<int>(kv.first >> 32);
        int b = static_cast<int>(kv.first & 0xFFFFFFFFULL);
        double pc = std::min(0.4999999, std::max(1e-12, kv.second.p));
        int64_t w = std::max<int64_t>(1, static_cast<int64_t>(std::llround(SCALE * std::log((1.0 - pc) / pc))));
        if (b == BND) {
            if (w < g.bnd_w[a]) {
                g.bnd_w[a] = w;
                g.bnd_obs[a] = kv.second.obs;
                pq.push({w, a});
            }
        } else {
            g.adj[a].push_back({b, w, kv.second.obs});
            g.adj[b].push_back({a, w, kv.second.obs});
        }
    }

    while (!pq.empty()) {
        auto [d, u] = pq.top();
        pq.pop();
        if (d != g.bnd_w[u]) continue;
        for (const auto &ed : g.adj[u]) {
            int64_t ndist = d + ed.weight;
            if (ndist < g.bnd_w[ed.to]) {
                g.bnd_w[ed.to] = ndist;
                for (int w = 0; w < g.n_obs_words; ++w) {
                    g.bnd_obs[ed.to][w] = g.bnd_obs[u][w] ^ ed.obs_words[w];
                }
                pq.push({ndist, ed.to});
            }
        }
    }
    g.graph_ready = true;
    return g;
}

inline std::vector<uint64_t> decode_shot_mwpm_exact_fallback(
    const MwpmGraph &g,
    const std::vector<int> &defects,
    SolverWorkspace &wb
) {
    const int c = static_cast<int>(defects.size());
    const int now = g.n_obs_words;
    const int64_t INF_EDGE = (1LL << 45);
    std::vector<uint64_t> obs_out(now, 0ULL);

    int64_t max_active_bnd = 0;
    for (int d : defects) {
        if (g.bnd_w[d] >= INF_EDGE) {
            max_active_bnd = INF_EDGE;
            break;
        }
        max_active_bnd = std::max(max_active_bnd, g.bnd_w[d]);
    }

    if (static_cast<int>(wb.dist_arr.size()) < g.n_dets) {
        wb.dist_arr.assign(g.n_dets, INF_EDGE);
        wb.parent_det.assign(g.n_dets, -1);
        wb.parent_edge_idx.assign(g.n_dets, -1);
    }

    struct PairEdgeF {
        int i = 0, j = 0;
        int64_t w = 0;
        std::vector<uint64_t> obs;
    };
    std::vector<PairEdgeF> pair_edges;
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

            int j = wb.mwpm_det_to_def[u];
            if (j > i) {
                int64_t bsum = (g.bnd_w[src] >= INF_EDGE || g.bnd_w[u] >= INF_EDGE)
                                   ? INF_EDGE
                                   : (g.bnd_w[src] + g.bnd_w[u]);
                if (d < bsum) {
                    std::vector<uint64_t> pobs(now, 0ULL);
                    int cur = u;
                    while (wb.parent_det[cur] >= 0) {
                        int p = wb.parent_det[cur];
                        int ei = wb.parent_edge_idx[cur];
                        const auto &ew = g.adj[p][ei].obs_words;
                        for (int w = 0; w < now; ++w) pobs[w] ^= ew[w];
                        cur = p;
                    }
                    int eid = static_cast<int>(pair_edges.size());
                    pair_edges.push_back({i, j, d, std::move(pobs)});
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

    std::vector<uint8_t> cl_vis(c, 0);
    std::vector<int> cl_nodes, q_cl, global_to_local(c, -1);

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
                if (!cl_vis[v]) {
                    cl_vis[v] = 1;
                    q_cl.push_back(v);
                }
            }
        }

        const int s = static_cast<int>(cl_nodes.size());
        if (s == 1) {
            int d_idx = defects[cl_nodes[0]];
            if (g.bnd_w[d_idx] < INF_EDGE) {
                for (int w = 0; w < now; ++w) obs_out[w] ^= g.bnd_obs[d_idx][w];
            }
            continue;
        }
        if (s == 2) {
            int u = cl_nodes[0], v = cl_nodes[1];
            for (int eid : def_adj[u]) {
                const auto &pe = pair_edges[eid];
                if ((pe.i == u && pe.j == v) || (pe.i == v && pe.j == u)) {
                    for (int w = 0; w < now; ++w) obs_out[w] ^= pe.obs[w];
                    break;
                }
            }
            continue;
        }

        for (int a = 0; a < s; ++a) global_to_local[cl_nodes[a]] = a;
        std::vector<std::vector<int64_t>> cost_mat(2 * s, std::vector<int64_t>(2 * s, INF_EDGE));
        std::vector<std::vector<const PairEdgeF *>> ptr_mat(s, std::vector<const PairEdgeF *>(s, nullptr));

        for (int a = 0; a < s; ++a) {
            int u = cl_nodes[a];
            for (int eid : def_adj[u]) {
                const auto &pe = pair_edges[eid];
                int v = (pe.i == u) ? pe.j : pe.i;
                int b = global_to_local[v];
                if (b > a && pe.w < cost_mat[a][b]) {
                    cost_mat[a][b] = cost_mat[b][a] = pe.w;
                    ptr_mat[a][b] = ptr_mat[b][a] = &pe;
                }
            }
            int d_idx = defects[u];
            if (g.bnd_w[d_idx] < INF_EDGE) {
                cost_mat[a][s + a] = cost_mat[s + a][a] = g.bnd_w[d_idx];
            }
            for (int b = a + 1; b < s; ++b) {
                cost_mat[s + a][s + b] = cost_mat[s + b][s + a] = 0;
            }
        }
        std::vector<int> m = edmonds_blossom_mwpm(2 * s, cost_mat);
        for (int a = 0; a < s; ++a) {
            int ma = m[a];
            if (ma >= s) {
                int d_idx = defects[cl_nodes[a]];
                if (g.bnd_w[d_idx] < INF_EDGE) {
                    for (int w = 0; w < now; ++w) obs_out[w] ^= g.bnd_obs[d_idx][w];
                }
            } else if (ma > a && ptr_mat[a][ma] != nullptr) {
                for (int w = 0; w < now; ++w) obs_out[w] ^= ptr_mat[a][ma]->obs[w];
            }
        }
        for (int a = 0; a < s; ++a) global_to_local[cl_nodes[a]] = -1;
    }
    return obs_out;
}

inline std::vector<uint64_t> decode_shot_mwpm(
    const MwpmGraph &g,
    const std::vector<uint8_t> &syn,
    SolverWorkspace &wb,
    int /*k_near*/ = 16
) {
    const int now = g.n_obs_words;
    std::vector<uint64_t> obs_out(now, 0ULL);
    if (!g.graph_ready || g.n_dets == 0) return obs_out;

    const int64_t INF_EDGE = (1LL << 45);
    std::vector<int> defects;
    defects.reserve(256);

    if (static_cast<int>(wb.mwpm_det_to_def.size()) < g.n_dets) {
        wb.mwpm_det_to_def.assign(g.n_dets, -1);
    }
    for (int d = 0; d < g.n_dets; ++d) {
        if (syn[d]) {
            wb.mwpm_det_to_def[d] = static_cast<int>(defects.size());
            defects.push_back(d);
        }
    }
    const int c = static_cast<int>(defects.size());
    if (c == 0) return obs_out;
    if (c == 1) {
        if (g.bnd_w[defects[0]] < INF_EDGE) {
            for (int w = 0; w < now; ++w) obs_out[w] ^= g.bnd_obs[defects[0]][w];
        }
        wb.mwpm_det_to_def[defects[0]] = -1;
        return obs_out;
    }

    auto cleanup_det_map = [&]() {
        for (int d : defects) wb.mwpm_det_to_def[d] = -1;
    };

    bool any_inf_bnd = false;
    for (int d : defects) {
        if (g.bnd_w[d] >= INF_EDGE) {
            any_inf_bnd = true;
            break;
        }
    }
    if (any_inf_bnd) {
        obs_out = decode_shot_mwpm_exact_fallback(g, defects, wb);
        cleanup_det_map();
        return obs_out;
    }

    if (static_cast<int>(wb.dist_arr.size()) < g.n_dets) {
        wb.dist_arr.assign(g.n_dets, INF_EDGE);
        wb.parent_det.assign(g.n_dets, -1);
        wb.parent_edge_idx.assign(g.n_dets, -1);
    }
    if (static_cast<int>(wb.mwpm_r2.size()) < g.n_dets) {
        wb.mwpm_r2.assign(g.n_dets, 0);
        wb.mwpm_owner.assign(g.n_dets, -1);
    }
    const size_t obs_acc_req = static_cast<size_t>(g.n_dets) * now;
    if (wb.mwpm_obs_acc.size() < obs_acc_req) {
        wb.mwpm_obs_acc.assign(obs_acc_req, 0ULL);
    }

    struct PairEdge {
        int i = 0, j = 0;
        int64_t w = 0;
        std::vector<uint64_t> obs;
    };
    std::vector<PairEdge> pair_edges;
    std::vector<std::vector<int>> def_adj(c);
    std::unordered_map<uint64_t, int> edge_idx_map;
    edge_idx_map.reserve(static_cast<size_t>(c) * 16 + 16);

    auto upsert_pair_edge = [&](int p, int q, int64_t w_cand, std::vector<uint64_t> &&pobs, bool &changed) {
        int a = std::min(p, q);
        int b = std::max(p, q);
        if (w_cand >= g.bnd_w[defects[a]] + g.bnd_w[defects[b]]) return;
        uint64_t ekey = (static_cast<uint64_t>(a) << 32) | static_cast<uint32_t>(b);
        auto it = edge_idx_map.find(ekey);
        if (it == edge_idx_map.end()) {
            int eid = static_cast<int>(pair_edges.size());
            pair_edges.push_back({a, b, w_cand, std::move(pobs)});
            def_adj[a].push_back(eid);
            def_adj[b].push_back(eid);
            edge_idx_map.emplace(ekey, eid);
            changed = true;
        } else if (w_cand < pair_edges[it->second].w) {
            pair_edges[it->second].w = w_cand;
            pair_edges[it->second].obs = std::move(pobs);
            changed = true;
        }
    };

    // Step A: Single-Pass Multi-Source Voronoi Greedy Init
    {
        struct VorColl {
            int a = 0, b = 0;
            int64_t w = 0;
            std::vector<uint64_t> obs;
        };
        std::vector<VorColl> vor_colls;
        using PNode = std::pair<int64_t, int>;
        std::priority_queue<PNode, std::vector<PNode>, std::greater<PNode>> min_pq;
        wb.mwpm_touched.clear();

        for (int i = 0; i < c; ++i) {
            int d = defects[i];
            if (g.bnd_w[d] > 0) {
                wb.dist_arr[d] = 0;
                wb.mwpm_owner[d] = i;
                std::fill_n(&wb.mwpm_obs_acc[static_cast<size_t>(d) * now], now, 0ULL);
                wb.mwpm_touched.push_back(d);
                min_pq.push({0, d});
            }
        }

        while (!min_pq.empty()) {
            auto [d, u] = min_pq.top();
            min_pq.pop();
            if (d != wb.dist_arr[u]) continue;
            const int p = wb.mwpm_owner[u];
            const int64_t bp = g.bnd_w[defects[p]];
            if (d >= bp) continue;
            const uint64_t *obs_u = &wb.mwpm_obs_acc[static_cast<size_t>(u) * now];

            for (const auto &ed : g.adj[u]) {
                int64_t nd = d + ed.weight;
                int v = ed.to;
                int q = wb.mwpm_owner[v];
                if (q >= 0 && q != p) {
                    int64_t w_cand = nd + wb.dist_arr[v];
                    int64_t bsum = bp + g.bnd_w[defects[q]];
                    if (w_cand < bsum) {
                        std::vector<uint64_t> cobs(now, 0ULL);
                        const uint64_t *obs_v = &wb.mwpm_obs_acc[static_cast<size_t>(v) * now];
                        for (int w = 0; w < now; ++w) {
                            cobs[w] = obs_u[w] ^ ed.obs_words[w] ^ obs_v[w];
                        }
                        vor_colls.push_back({std::min(p, q), std::max(p, q), w_cand, std::move(cobs)});
                    }
                }
                if (nd < bp && nd < wb.dist_arr[v]) {
                    if (wb.mwpm_owner[v] < 0) wb.mwpm_touched.push_back(v);
                    wb.dist_arr[v] = nd;
                    wb.mwpm_owner[v] = p;
                    uint64_t *obs_v = &wb.mwpm_obs_acc[static_cast<size_t>(v) * now];
                    for (int w = 0; w < now; ++w) obs_v[w] = obs_u[w] ^ ed.obs_words[w];
                    min_pq.push({nd, v});
                }
            }
        }

        for (int td : wb.mwpm_touched) {
            wb.dist_arr[td] = INF_EDGE;
            wb.mwpm_owner[td] = -1;
            std::fill_n(&wb.mwpm_obs_acc[static_cast<size_t>(td) * now], now, 0ULL);
        }
        wb.mwpm_touched.clear();

        if (!vor_colls.empty()) {
            std::sort(vor_colls.begin(), vor_colls.end(), [](const VorColl &x, const VorColl &y) {
                if (x.w != y.w) return x.w < y.w;
                if (x.a != y.a) return x.a < y.a;
                return x.b < y.b;
            });
            std::vector<uint8_t> paired(c, 0);
            std::unordered_set<uint64_t> seen_vor;
            seen_vor.reserve(vor_colls.size() * 2 + 16);
            std::vector<size_t> dedup_idxs;
            dedup_idxs.reserve(vor_colls.size());
            for (size_t idx = 0; idx < vor_colls.size(); ++idx) {
                uint64_t key = (static_cast<uint64_t>(vor_colls[idx].a) << 32) | static_cast<uint32_t>(vor_colls[idx].b);
                if (seen_vor.insert(key).second) {
                    dedup_idxs.push_back(idx);
                }
            }
            for (size_t idx : dedup_idxs) {
                auto &vc = vor_colls[idx];
                if (!paired[vc.a] && !paired[vc.b]) {
                    paired[vc.a] = 1;
                    paired[vc.b] = 1;
                    bool dum = false;
                    upsert_pair_edge(vc.a, vc.b, vc.w, std::move(vc.obs), dum);
                }
            }
        }
    }

    // Step B: Exact Dual-Certified Iterative Cluster Solver + Single-Pass Violation Oracle
    std::vector<uint8_t> cl_vis(c, 0);
    std::vector<int> cl_nodes, q_cl, global_to_local(c, -1);
    std::vector<int64_t> y2(c, 0);
    std::vector<uint8_t> dirty(c, 1);
    std::vector<uint8_t> is_comp_rep(c, 0);
    std::vector<std::vector<uint64_t>> comp_obs_cache(c, std::vector<uint64_t>(now, 0ULL));
    std::vector<std::vector<int>> comp_blos_chords;
    std::unordered_set<std::vector<int>, VecIntHash> explored_blos_groups;

    auto explore_blossom_group = [&](const std::vector<int> &group_defs, bool &added_edge) {
        int64_t max_y2_B = 0;
        int64_t max_bnd_B = 0;
        std::vector<uint8_t> in_B(c, 0);
        for (int u : group_defs) {
            in_B[u] = 1;
            max_y2_B = std::max(max_y2_B, y2[u]);
            max_bnd_B = std::max(max_bnd_B, g.bnd_w[defects[u]]);
        }
        using PNode = std::pair<int64_t, int>;
        std::priority_queue<PNode, std::vector<PNode>, std::greater<PNode>> pq;
        for (int p : group_defs) {
            const int src = defects[p];
            int64_t y_cut = (y2[p] + max_y2_B > 0) ? ((y2[p] + max_y2_B + 1) / 2 + 1) : 1;
            int64_t cut = std::min(g.bnd_w[src] + max_bnd_B, y_cut);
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

                int q = wb.mwpm_det_to_def[u];
                if (q >= 0 && q != p && in_B[q]) {
                    int64_t bsum = g.bnd_w[src] + g.bnd_w[u];
                    if (d < bsum) {
                        std::vector<uint64_t> pobs(now, 0ULL);
                        int cur = u;
                        while (wb.parent_det[cur] >= 0) {
                            int par = wb.parent_det[cur];
                            int ei = wb.parent_edge_idx[cur];
                            const auto &ew = g.adj[par][ei].obs_words;
                            for (int w = 0; w < now; ++w) pobs[w] ^= ew[w];
                            cur = par;
                        }
                        bool ch = false;
                        upsert_pair_edge(p, q, d, std::move(pobs), ch);
                        if (ch) {
                            dirty[p] = 1;
                            dirty[q] = 1;
                            added_edge = true;
                        }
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
    };

    bool converged = false;
    for (int iter = 0; iter < 64; ++iter) {
        std::fill(cl_vis.begin(), cl_vis.end(), 0);
        comp_blos_chords.clear();

        for (int i = 0; i < c; ++i) {
            if (cl_vis[i]) continue;
            cl_nodes.clear();
            q_cl.clear();
            cl_vis[i] = 1;
            q_cl.push_back(i);
            bool any_dirty = dirty[i] != 0;
            for (size_t h = 0; h < q_cl.size(); ++h) {
                int u = q_cl[h];
                cl_nodes.push_back(u);
                if (dirty[u]) any_dirty = true;
                for (int eid : def_adj[u]) {
                    int v = (pair_edges[eid].i == u) ? pair_edges[eid].j : pair_edges[eid].i;
                    if (!cl_vis[v]) {
                        cl_vis[v] = 1;
                        q_cl.push_back(v);
                    }
                }
            }

            if (!any_dirty) continue;

            for (int u : cl_nodes) {
                dirty[u] = 0;
                is_comp_rep[u] = 0;
            }
            const int rep = cl_nodes[0];
            is_comp_rep[rep] = 1;
            std::vector<uint64_t> &c_obs = comp_obs_cache[rep];
            std::fill(c_obs.begin(), c_obs.end(), 0ULL);

            const int s = static_cast<int>(cl_nodes.size());
            if (s == 1) {
                int u = cl_nodes[0];
                int d_idx = defects[u];
                y2[u] = 2 * g.bnd_w[d_idx];
                for (int w = 0; w < now; ++w) c_obs[w] ^= g.bnd_obs[d_idx][w];
                continue;
            }
            if (s == 2) {
                int u = cl_nodes[0], v = cl_nodes[1];
                int64_t bu = g.bnd_w[defects[u]];
                int64_t bv = g.bnd_w[defects[v]];
                int64_t best_w = INF_EDGE;
                const PairEdge *best_pe = nullptr;
                for (int eid : def_adj[u]) {
                    const auto &pe = pair_edges[eid];
                    if ((pe.i == u && pe.j == v) || (pe.i == v && pe.j == u)) {
                        if (pe.w < best_w) {
                            best_w = pe.w;
                            best_pe = &pe;
                        }
                    }
                }
                if (best_pe != nullptr && best_w < bu + bv) {
                    for (int w = 0; w < now; ++w) c_obs[w] ^= best_pe->obs[w];
                    int64_t y2u = std::min(2 * bu, best_w);
                    if (2 * best_w - y2u > 2 * bv) y2u = 2 * best_w - 2 * bv;
                    y2[u] = y2u;
                    y2[v] = 2 * best_w - y2u;
                } else {
                    y2[u] = 2 * bu;
                    y2[v] = 2 * bv;
                    for (int w = 0; w < now; ++w) {
                        c_obs[w] ^= g.bnd_obs[defects[u]][w] ^ g.bnd_obs[defects[v]][w];
                    }
                }
                continue;
            }

            // s >= 3: Exact sparse twin-graph max-profit formulation
            for (int a = 0; a < s; ++a) global_to_local[cl_nodes[a]] = a;
            int64_t max_P = 1;
            for (int a = 0; a < s; ++a) {
                int u = cl_nodes[a];
                int64_t bu = g.bnd_w[defects[u]];
                for (int eid : def_adj[u]) {
                    const auto &pe = pair_edges[eid];
                    if (pe.i != u) continue;
                    int b = global_to_local[pe.j];
                    int64_t bv = g.bnd_w[defects[pe.j]];
                    if (pe.w < bu + bv) {
                        max_P = std::max(max_P, bu + bv - pe.w);
                    }
                    (void)b;
                }
            }

            std::vector<SparseCostEdge> sedges;
            sedges.reserve(static_cast<size_t>(s) * 4);
            for (int a = 0; a < s; ++a) {
                int u = cl_nodes[a];
                int64_t bu = g.bnd_w[defects[u]];
                for (int eid : def_adj[u]) {
                    const auto &pe = pair_edges[eid];
                    if (pe.i != u) continue;
                    int b = global_to_local[pe.j];
                    int64_t bv = g.bnd_w[defects[pe.j]];
                    int64_t p_ab = bu + bv - pe.w;
                    if (p_ab > 0) {
                        int64_t tc = max_P - p_ab;
                        sedges.push_back({a, b, tc});
                        sedges.push_back({s + a, s + b, tc});
                    }
                }
                sedges.push_back({a, s + a, max_P});
            }
            int64_t w_top = 0;
            std::vector<int64_t> lab;
            std::vector<int> blos_id;
            std::vector<int> m = edmonds_blossom_mwpm_sparse(2 * s, sedges, &w_top, &lab, &blos_id);
            const int64_t C0 = w_top - max_P;
            std::unordered_map<int, std::vector<int>> local_blos;
            for (int a = 0; a < s; ++a) {
                int u = cl_nodes[a];
                int64_t u2 = ((lab[a] + lab[s + a]) >> 1) - C0;
                int d_idx = defects[u];
                int64_t b2 = 2 * g.bnd_w[d_idx];
                y2[u] = std::min(b2, b2 - u2);
                int ma = m[a];
                if (ma >= s) {
                    for (int w = 0; w < now; ++w) c_obs[w] ^= g.bnd_obs[d_idx][w];
                } else if (ma > a) {
                    int target_u = cl_nodes[ma];
                    for (int eid : def_adj[u]) {
                        const auto &pe = pair_edges[eid];
                        int v = (pe.i == u) ? pe.j : pe.i;
                        if (v == target_u) {
                            for (int w = 0; w < now; ++w) c_obs[w] ^= pe.obs[w];
                            break;
                        }
                    }
                }
                if (blos_id[a] != 0) local_blos[blos_id[a]].push_back(u);
                if (blos_id[s + a] != 0 && blos_id[s + a] != blos_id[a]) {
                    local_blos[blos_id[s + a]].push_back(u);
                }
            }
            for (auto &kv : local_blos) {
                if (kv.second.size() >= 2) {
                    std::sort(kv.second.begin(), kv.second.end());
                    kv.second.erase(std::unique(kv.second.begin(), kv.second.end()), kv.second.end());
                    if (kv.second.size() >= 2) {
                        comp_blos_chords.push_back(std::move(kv.second));
                    }
                }
            }
            for (int a = 0; a < s; ++a) global_to_local[cl_nodes[a]] = -1;
        }

        bool added_edge = false;
        for (const auto &bg : comp_blos_chords) {
            if (explored_blos_groups.insert(bg).second) {
                explore_blossom_group(bg, added_edge);
            }
        }

        // Single-Pass Exact Dual-Violation Oracle (doubled weights 2*w, max-heap R2)
        struct ViolCand {
            int p = 0, q = 0;
            int64_t w_cand = 0;
            int64_t viol = 0;
            std::vector<uint64_t> obs;
        };
        std::vector<ViolCand> cands;
        using PNode = std::pair<int64_t, int>;
        std::priority_queue<PNode> max_pq;
        wb.mwpm_touched.clear();

        for (int i = 0; i < c; ++i) {
            if (y2[i] > 0) {
                int d = defects[i];
                wb.mwpm_r2[d] = y2[i];
                wb.mwpm_owner[d] = i;
                std::fill_n(&wb.mwpm_obs_acc[static_cast<size_t>(d) * now], now, 0ULL);
                wb.mwpm_touched.push_back(d);
                max_pq.push({y2[i], d});
            }
        }

        while (!max_pq.empty()) {
            auto [rem, u] = max_pq.top();
            max_pq.pop();
            if (rem != wb.mwpm_r2[u]) continue;
            const int p = wb.mwpm_owner[u];
            const uint64_t *obs_u = &wb.mwpm_obs_acc[static_cast<size_t>(u) * now];

            int k = wb.mwpm_det_to_def[u];
            if (k >= 0 && k != p && rem + y2[k] > 0) {
                int64_t dist2 = y2[p] - rem;
                int64_t w_cand = dist2 >> 1;
                int64_t viol = (y2[p] + y2[k]) - dist2;
                int a = std::min(p, k), b = std::max(p, k);
                if (viol > 0 && w_cand < g.bnd_w[defects[a]] + g.bnd_w[defects[b]]) {
                    std::vector<uint64_t> cobs(obs_u, obs_u + now);
                    cands.push_back({a, b, w_cand, viol, std::move(cobs)});
                }
            }

            for (const auto &ed : g.adj[u]) {
                const int v = ed.to;
                const int q = wb.mwpm_owner[v];
                if (q >= 0 && q != p && rem + wb.mwpm_r2[v] > 2 * ed.weight) {
                    int64_t dist2 = (y2[p] - rem) + (y2[q] - wb.mwpm_r2[v]) + 2 * ed.weight;
                    int64_t w_cand = dist2 >> 1;
                    int64_t viol = (y2[p] + y2[q]) - dist2;
                    int a = std::min(p, q), b = std::max(p, q);
                    if (viol > 0 && w_cand < g.bnd_w[defects[a]] + g.bnd_w[defects[b]]) {
                        std::vector<uint64_t> cobs(now, 0ULL);
                        const uint64_t *obs_v = &wb.mwpm_obs_acc[static_cast<size_t>(v) * now];
                        for (int w = 0; w < now; ++w) {
                            cobs[w] = obs_u[w] ^ ed.obs_words[w] ^ obs_v[w];
                        }
                        cands.push_back({a, b, w_cand, viol, std::move(cobs)});
                    }
                }
                int64_t nrem = rem - 2 * ed.weight;
                if (nrem > wb.mwpm_r2[v]) {
                    if (wb.mwpm_owner[v] < 0) wb.mwpm_touched.push_back(v);
                    wb.mwpm_r2[v] = nrem;
                    wb.mwpm_owner[v] = p;
                    uint64_t *obs_v = &wb.mwpm_obs_acc[static_cast<size_t>(v) * now];
                    for (int w = 0; w < now; ++w) obs_v[w] = obs_u[w] ^ ed.obs_words[w];
                    max_pq.push({nrem, v});
                }
            }
        }

        for (int td : wb.mwpm_touched) {
            wb.mwpm_r2[td] = 0;
            wb.mwpm_owner[td] = -1;
            std::fill_n(&wb.mwpm_obs_acc[static_cast<size_t>(td) * now], now, 0ULL);
        }
        wb.mwpm_touched.clear();

        if (!cands.empty()) {
            std::vector<ViolCand> filtered;
            filtered.reserve(cands.size());
            for (auto &cd : cands) {
                uint64_t ekey = (static_cast<uint64_t>(cd.p) << 32) | static_cast<uint32_t>(cd.q);
                auto it = edge_idx_map.find(ekey);
                if (it == edge_idx_map.end() || cd.w_cand < pair_edges[it->second].w) {
                    filtered.push_back(std::move(cd));
                }
            }
            if (!filtered.empty()) {
                std::sort(filtered.begin(), filtered.end(), [](const ViolCand &x, const ViolCand &y) {
                    if (x.viol != y.viol) return x.viol > y.viol;
                    if (x.w_cand != y.w_cand) return x.w_cand < y.w_cand;
                    if (x.p != y.p) return x.p < y.p;
                    return x.q < y.q;
                });
                std::unordered_set<uint64_t> seen_pairs;
                seen_pairs.reserve(filtered.size() * 2 + 16);
                std::vector<int> deg_added(c, 0);
                int added_cnt = 0;
                for (auto &cd : filtered) {
                    uint64_t ekey = (static_cast<uint64_t>(cd.p) << 32) | static_cast<uint32_t>(cd.q);
                    if (!seen_pairs.insert(ekey).second) continue;
                    if (added_cnt == 0 || (deg_added[cd.p] < 2 && deg_added[cd.q] < 2)) {
                        bool ch = false;
                        upsert_pair_edge(cd.p, cd.q, cd.w_cand, std::move(cd.obs), ch);
                        if (ch) {
                            deg_added[cd.p]++;
                            deg_added[cd.q]++;
                            dirty[cd.p] = 1;
                            dirty[cd.q] = 1;
                            added_edge = true;
                            added_cnt++;
                        }
                    }
                }
            }
        }

        if (!added_edge) {
            for (int i = 0; i < c; ++i) {
                if (is_comp_rep[i]) {
                    for (int w = 0; w < now; ++w) obs_out[w] ^= comp_obs_cache[i][w];
                }
            }
            converged = true;
            break;
        }
    }

    if (!converged) {
        obs_out = decode_shot_mwpm_exact_fallback(g, defects, wb);
    }
    cleanup_det_map();
    return obs_out;
}

// ---------- End-to-End Decoder State & Stateless Entrypoints ----------
inline DecodedState prepare_decoder_state(const SparseDem &dem, const SolverOptions &opts) {
    DecodedState st;
    if (opts.mode == "mwpm") {
        st.mwpm_graph = build_mwpm_graph(dem);
        return st;
    }
    const SparseDem *active_dem = &dem;
    if (opts.sector_project && build_projected_dem(dem, st.proj_dem, st.proj_det_map)) {
        st.use_projected_dem = true;
        active_dem = &st.proj_dem;
    }
    if (opts.windowed) {
        st.windows = build_window_schedule(*active_dem, opts);
        st.window_components.reserve(st.windows.size());
        for (const auto &ws : st.windows) {
            st.window_components.push_back(build_connected_components(*active_dem, ws.local_dets, ws.local_mechs));
        }
    } else {
        std::vector<int> all_d(active_dem->n_dets), all_m(active_dem->n_mechs);
        std::iota(all_d.begin(), all_d.end(), 0);
        std::iota(all_m.begin(), all_m.end(), 0);
        st.full_components = build_connected_components(*active_dem, all_d, all_m);
    }
    return st;
}

inline std::vector<uint64_t> decode_shot_full(
    const SparseDem &dem,
    const DecodedState &state,
    const std::vector<uint8_t> &syn,
    const SolverOptions &opts,
    SolverWorkspace &wb
) {
    std::vector<uint64_t> obs_out(dem.n_obs_words, 0ULL);
    for (const auto &sp : state.full_components) {
        wb.local_syn.resize(sp.n_c);
        bool any = false;
        for (int c = 0; c < sp.n_c; ++c) {
            uint8_t b = syn[sp.global_dets[c]];
            wb.local_syn[c] = b;
            if (b) any = true;
        }
        if (!any) continue;
        std::vector<uint8_t> e = solve_component_bp_osd_bnb(sp, wb.local_syn, opts, wb);
        for (int v = 0; v < sp.n_v; ++v) {
            if (e[v]) {
                int gm = sp.global_mechs[v];
                const uint64_t *ow = &dem.obs_words[static_cast<size_t>(gm) * dem.n_obs_words];
                for (int w = 0; w < dem.n_obs_words; ++w) obs_out[w] ^= ow[w];
            }
        }
    }
    return obs_out;
}

inline std::vector<uint64_t> decode_shot_windows(
    const SparseDem &dem,
    const DecodedState &state,
    const std::vector<uint8_t> &syn,
    const SolverOptions &opts,
    SolverWorkspace &wb
) {
    std::vector<uint64_t> obs_out(dem.n_obs_words, 0ULL);
    wb.cur_syn = syn;
    for (size_t wi = 0; wi < state.windows.size(); ++wi) {
        const auto &ws = state.windows[wi];
        for (const auto &sp : state.window_components[wi]) {
            wb.local_syn.resize(sp.n_c);
            bool any = false;
            for (int c = 0; c < sp.n_c; ++c) {
                uint8_t b = wb.cur_syn[sp.global_dets[c]];
                wb.local_syn[c] = b;
                if (b) any = true;
            }
            if (!any) continue;
            std::vector<uint8_t> e = solve_component_bp_osd_bnb(sp, wb.local_syn, opts, wb);
            for (int v = 0; v < sp.n_v; ++v) {
                if (e[v]) {
                    int gm = sp.global_mechs[v];
                    if (ws.commit_mech_flag[gm]) {
                        const uint64_t *ow = &dem.obs_words[static_cast<size_t>(gm) * dem.n_obs_words];
                        for (int w = 0; w < dem.n_obs_words; ++w) obs_out[w] ^= ow[w];
                        for (int dp = dem.v_ptr[gm]; dp < dem.v_ptr[gm + 1]; ++dp) {
                            wb.cur_syn[dem.v_checks[dp]] ^= 1;
                        }
                    }
                }
            }
        }
    }
    return obs_out;
}

inline std::vector<uint64_t> decode_shot(
    const SparseDem &dem,
    const DecodedState &state,
    const std::vector<uint8_t> &syn,
    const SolverOptions &opts,
    SolverWorkspace &wb
) {
    if (opts.mode == "mwpm") return decode_shot_mwpm(state.mwpm_graph, syn, wb, opts.mwpm_k_near);
    const SparseDem *active_dem = &dem;
    const std::vector<uint8_t> *active_syn = &syn;
    if (state.use_projected_dem) {
        const int p_nd = state.proj_dem.n_dets;
        wb.proj_syn.resize(p_nd);
        for (int i = 0; i < p_nd; ++i) {
            wb.proj_syn[i] = syn[state.proj_det_map[i]];
        }
        active_dem = &state.proj_dem;
        active_syn = &wb.proj_syn;
    }
    if (opts.windowed) return decode_shot_windows(*active_dem, state, *active_syn, opts, wb);
    return decode_shot_full(*active_dem, state, *active_syn, opts, wb);
}

} // namespace uhr_accel
