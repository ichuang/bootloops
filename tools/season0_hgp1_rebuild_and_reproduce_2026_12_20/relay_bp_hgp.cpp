// Fast dirty-check C++17 Relay-BP decoder (Muller et al., arXiv:2506.01779 Eq. 5).
// Matches Table 7 of arXiv:2606.03507v2:
//   gamma0 = 0.35, pre_iter = 200, num_sets = 10, set_max_iter = 200,
//   stop_nconv = 1, gamma_dist_interval = (0.2, 0.6).
// Optimization: active/dirty-check frontier skips unchanged checks completely!
// Deterministic platform-independent PRNG (splitmix64).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

static inline uint64_t splitmix64(uint64_t &x) {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline double u01(uint64_t &state) {
    return static_cast<double>(splitmix64(state) >> 11) * (1.0 / 9007199254740992.0);
}

struct SparseDem {
    int n_dets = 0;
    int n_obs = 0;
    int n_vars = 0;
    std::vector<float> llr0;
    std::vector<int> c_ptr;
    std::vector<int> c_vars;
    std::vector<int> v_ptr;
    std::vector<int> v_checks;
    std::vector<int> v_edge_idx;
    std::vector<uint64_t> v_obs;
    int n_obs_words = 1;
};

static SparseDem load_dem(const std::string &path, int prior_corrupt_stride) {
    std::ifstream fin(path);
    if (!fin) throw std::runtime_error("Cannot open DEM file: " + path);
    std::string hdr;
    SparseDem d;
    if (!(fin >> hdr >> d.n_dets >> d.n_obs >> d.n_vars) || hdr != "HGP1_DEM_V1") {
        throw std::runtime_error("Invalid DEM header");
    }
    d.n_obs_words = std::max(1, (d.n_obs + 63) / 64);
    d.llr0.resize(d.n_vars);
    d.v_obs.assign(static_cast<size_t>(d.n_vars) * d.n_obs_words, 0ULL);
    std::vector<std::vector<int>> c2v(d.n_dets);
    std::vector<std::vector<int>> v2c(d.n_vars);
    std::vector<std::vector<int>> v2pos(d.n_vars);
    for (int v = 0; v < d.n_vars; ++v) {
        double p = 0.0;
        int kd = 0, ko = 0;
        if (!(fin >> p >> kd)) throw std::runtime_error("Malformed DEM var");
        if (p <= 1e-15) p = 1e-15;
        if (p >= 0.499999) p = 0.499999;
        float llr = static_cast<float>(std::log((1.0 - p) / p));
        if (prior_corrupt_stride > 0 && (v % prior_corrupt_stride == 0)) llr = -llr;
        d.llr0[v] = llr;
        v2c[v].reserve(kd);
        v2pos[v].reserve(kd);
        for (int i = 0; i < kd; ++i) {
            int c = 0;
            fin >> c;
            v2c[v].push_back(c);
            v2pos[v].push_back(static_cast<int>(c2v[c].size()));
            c2v[c].push_back(v);
        }
        fin >> ko;
        for (int i = 0; i < ko; ++i) {
            int o = 0;
            fin >> o;
            d.v_obs[static_cast<size_t>(v) * d.n_obs_words + (o / 64)] |= (1ULL << (o % 64));
        }
    }
    d.c_ptr.assign(d.n_dets + 1, 0);
    for (int c = 0; c < d.n_dets; ++c) d.c_ptr[c + 1] = d.c_ptr[c] + static_cast<int>(c2v[c].size());
    d.c_vars.reserve(d.c_ptr[d.n_dets]);
    for (int c = 0; c < d.n_dets; ++c) for (int v : c2v[c]) d.c_vars.push_back(v);
    d.v_ptr.assign(d.n_vars + 1, 0);
    for (int v = 0; v < d.n_vars; ++v) d.v_ptr[v + 1] = d.v_ptr[v] + static_cast<int>(v2c[v].size());
    d.v_checks.reserve(d.v_ptr[d.n_vars]);
    d.v_edge_idx.reserve(d.v_ptr[d.n_vars]);
    for (int v = 0; v < d.n_vars; ++v) {
        for (size_t i = 0; i < v2c[v].size(); ++i) {
            int c = v2c[v][i];
            d.v_checks.push_back(c);
            d.v_edge_idx.push_back(d.c_ptr[c] + v2pos[v][i]);
        }
    }
    return d;
}

struct Workspace {
    std::vector<uint8_t> syn;
    std::vector<uint8_t> res_syn;
    std::vector<uint8_t> e_hat;
    std::vector<uint8_t> best_e;
    std::vector<float> llr_mem;
    std::vector<float> llr_post;
    std::vector<float> llr_prev;
    std::vector<float> v2c;
    std::vector<float> c2v;
    std::vector<uint8_t> c_dirty;
    std::vector<int> dirty_checks;
    std::vector<int> next_dirty_checks;
    std::vector<uint8_t> v_touched;
    std::vector<int> touched_vars;
    std::vector<uint64_t> pred_obs;
    int unsat = 0;
};

static inline void flip_var_syndrome(const SparseDem &d, Workspace &ws, int v) {
    ws.e_hat[v] ^= 1;
    int vp0 = d.v_ptr[v], vp1 = d.v_ptr[v + 1];
    for (int k = vp0; k < vp1; ++k) {
        int c = d.v_checks[k];
        if (ws.res_syn[c]) { ws.res_syn[c] = 0; ws.unsat--; }
        else { ws.res_syn[c] = 1; ws.unsat++; }
    }
}

static bool run_leg_dirty_parallel_nms(
    const SparseDem &d,
    Workspace &ws,
    int max_iters,
    float alpha,
    int &iters_used
) {
    const int M = d.n_dets;
    const int N = d.n_vars;
    const int E = static_cast<int>(d.c_vars.size());

    ws.unsat = 0;
    ws.dirty_checks.clear();
    std::fill(ws.c_dirty.begin(), ws.c_dirty.end(), 0);
    for (int c = 0; c < M; ++c) {
        ws.res_syn[c] = ws.syn[c];
        ws.unsat += ws.syn[c];
    }
    std::fill(ws.e_hat.begin(), ws.e_hat.end(), 0);
    std::fill(ws.c2v.begin(), ws.c2v.end(), 0.0f);
    for (int v = 0; v < N; ++v) {
        float m = ws.llr_mem[v];
        ws.llr_post[v] = m;
        if (m < 0.0f) flip_var_syndrome(d, ws, v);
    }
    for (int idx = 0; idx < E; ++idx) ws.v2c[idx] = ws.llr_mem[d.c_vars[idx]];
    if (ws.unsat == 0) return true;

    // Initial frontier: only checks with res_syn == 1 (or all if any flipped)
    for (int c = 0; c < M; ++c) {
        if (ws.res_syn[c] && d.c_ptr[c] < d.c_ptr[c + 1]) {
            ws.c_dirty[c] = 1;
            ws.dirty_checks.push_back(c);
        }
    }

    // Track touched vars to reset cleanly
    for (int it = 1; it <= max_iters; ++it) {
        iters_used++;
        if (ws.dirty_checks.empty()) break;
        ws.touched_vars.clear();

        // Check-node pass over dirty checks only
        for (int c : ws.dirty_checks) {
            ws.c_dirty[c] = 0;
            int p0 = d.c_ptr[c], p1 = d.c_ptr[c + 1];
            if (p0 == p1) continue;
            int neg = ws.syn[c];
            float min1 = 1e30f, min2 = 1e30f;
            int min1_idx = -1;
            for (int idx = p0; idx < p1; ++idx) {
                float val = ws.v2c[idx];
                if (val < 0.0f) { neg ^= 1; val = -val; }
                if (val < min1) { min2 = min1; min1 = val; min1_idx = idx; }
                else if (val < min2) { min2 = val; }
            }
            float s1 = std::min(60.0f, alpha * min1);
            float s2 = std::min(60.0f, alpha * min2);
            for (int idx = p0; idx < p1; ++idx) {
                float val = ws.v2c[idx];
                int o_neg = neg ^ (val < 0.0f ? 1 : 0);
                float new_c2v = o_neg ? -((idx == min1_idx) ? s2 : s1) : ((idx == min1_idx) ? s2 : s1);
                float dc = new_c2v - ws.c2v[idx];
                if (std::fabs(dc) > 1e-4f) {
                    ws.c2v[idx] = new_c2v;
                    int v = d.c_vars[idx];
                    ws.llr_post[v] += dc;
                    if (!ws.v_touched[v]) {
                        ws.v_touched[v] = 1;
                        ws.touched_vars.push_back(v);
                    }
                }
            }
        }

        // Variable-node pass over touched variables only
        ws.next_dirty_checks.clear();
        for (int v : ws.touched_vars) {
            ws.v_touched[v] = 0;
            float tot = ws.llr_post[v];
            if (tot > 80.0f) tot = 80.0f;
            else if (tot < -80.0f) tot = -80.0f;
            ws.llr_post[v] = tot;
            uint8_t new_bit = (tot < 0.0f) ? 1 : 0;
            if (new_bit != ws.e_hat[v]) flip_var_syndrome(d, ws, v);
            int vp0 = d.v_ptr[v], vp1 = d.v_ptr[v + 1];
            for (int k = vp0; k < vp1; ++k) {
                int idx2 = d.v_edge_idx[k];
                float out = tot - ws.c2v[idx2];
                if (out > 60.0f) out = 60.0f;
                else if (out < -60.0f) out = -60.0f;
                if (std::fabs(out - ws.v2c[idx2]) > 1e-4f) {
                    ws.v2c[idx2] = out;
                    int c2 = d.v_checks[k];
                    if (!ws.c_dirty[c2]) {
                        ws.c_dirty[c2] = 1;
                        ws.next_dirty_checks.push_back(c2);
                    }
                }
            }
        }
        ws.dirty_checks.swap(ws.next_dirty_checks);
        if (ws.unsat == 0) return true;
    }
    return false;
}

int main(int argc, char **argv) {
    try {
        std::string dem_path, det_path, obs_path, out_json, nonconv_path;
        uint64_t n_shots = 0, seed = 20261220ULL;
        float gamma0 = 0.35f, gmin = 0.2f, gmax = 0.6f, alpha_nms = 0.75f;
        int pre_iter = 200, num_sets = 10, set_max_iter = 200, stop_nconv = 1;
        int prior_corrupt_stride = 0;
        for (int i = 1; i < argc; ++i) {
            std::string a = argv[i];
            auto need = [&]() -> std::string {
                if (i + 1 >= argc) throw std::runtime_error("Missing arg after " + a);
                return argv[++i];
            };
            if (a == "--dem") dem_path = need();
            else if (a == "--det-file") det_path = need();
            else if (a == "--obs-file") obs_path = need();
            else if (a == "--nonconv-file") nonconv_path = need();
            else if (a == "--out-json") out_json = need();
            else if (a == "--n-shots") n_shots = std::stoull(need());
            else if (a == "--seed") seed = std::stoull(need());
            else if (a == "--gamma0") gamma0 = std::stof(need());
            else if (a == "--gmin") gmin = std::stof(need());
            else if (a == "--gmax") gmax = std::stof(need());
            else if (a == "--alpha-nms") alpha_nms = std::stof(need());
            else if (a == "--pre-iter") pre_iter = std::stoi(need());
            else if (a == "--num-sets") num_sets = std::stoi(need());
            else if (a == "--set-max-iter") set_max_iter = std::stoi(need());
            else if (a == "--stop-nconv") stop_nconv = std::stoi(need());
            else if (a == "--prior-corrupt-stride") prior_corrupt_stride = std::stoi(need());
            else throw std::runtime_error("Unknown arg: " + a);
        }

        SparseDem d = load_dem(dem_path, prior_corrupt_stride);
        const size_t det_bytes = (d.n_dets + 7) / 8;
        const size_t obs_bytes = (d.n_obs + 7) / 8;
        std::ifstream fdet(det_path, std::ios::binary);
        std::ifstream fobs(obs_path, std::ios::binary);
        if (!fdet || !fobs) throw std::runtime_error("Cannot open det/obs files");
        std::ofstream fnc;
        if (!nonconv_path.empty()) fnc.open(nonconv_path, std::ios::binary);

        Workspace ws;
        ws.syn.assign(d.n_dets, 0);
        ws.res_syn.assign(d.n_dets, 0);
        ws.e_hat.assign(d.n_vars, 0);
        ws.best_e.assign(d.n_vars, 0);
        ws.llr_mem.assign(d.n_vars, 0.0f);
        ws.llr_post.assign(d.n_vars, 0.0f);
        ws.llr_prev.assign(d.n_vars, 0.0f);
        ws.v2c.assign(d.c_vars.size(), 0.0f);
        ws.c2v.assign(d.c_vars.size(), 0.0f);
        ws.c_dirty.assign(d.n_dets, 0);
        ws.dirty_checks.reserve(d.n_dets);
        ws.next_dirty_checks.reserve(d.n_dets);
        ws.v_touched.assign(d.n_vars, 0);
        ws.touched_vars.reserve(d.n_vars);
        ws.pred_obs.assign(d.n_obs_words, 0ULL);

        std::vector<uint8_t> det_buf(det_bytes), obs_buf(obs_bytes);
        uint64_t rng = seed;
        uint64_t n_zero_syn = 0, n_conv = 0, n_nonconv = 0;
        uint64_t n_stage1_obs0_err = 0, n_stage1_block_err = 0;
        uint64_t n_conv_obs0_err = 0, n_conv_block_err = 0;
        uint64_t total_iters = 0;

        auto t0 = std::chrono::steady_clock::now();
        for (uint64_t sh = 0; sh < n_shots; ++sh) {
            if (!fdet.read(reinterpret_cast<char*>(det_buf.data()), det_bytes)) throw std::runtime_error("Short det");
            if (!fobs.read(reinterpret_cast<char*>(obs_buf.data()), obs_bytes)) throw std::runtime_error("Short obs");
            bool any_det = false;
            for (int c = 0; c < d.n_dets; ++c) {
                uint8_t b = (det_buf[c / 8] >> (c % 8)) & 1;
                ws.syn[c] = b;
                if (b) any_det = true;
            }
            bool converged = false;
            int iters_used = 0;
            if (!any_det) {
                n_zero_syn++;
                converged = true;
                std::fill(ws.best_e.begin(), ws.best_e.end(), 0);
            } else {
                std::copy(d.llr0.begin(), d.llr0.end(), ws.llr_mem.begin());
                converged = run_leg_dirty_parallel_nms(d, ws, pre_iter, alpha_nms, iters_used);
                if (converged) {
                    ws.best_e = ws.e_hat;
                } else {
                    std::copy(ws.llr_post.begin(), ws.llr_post.end(), ws.llr_prev.begin());
                    int n_found = 0;
                    float best_w = 1e30f;
                    for (int leg = 0; leg < num_sets && n_found < stop_nconv; ++leg) {
                        for (int v = 0; v < d.n_vars; ++v) {
                            float g = (leg == 0 && gamma0 > 0.0f)
                                ? gamma0
                                : (gmin + static_cast<float>(u01(rng)) * (gmax - gmin));
                            ws.llr_mem[v] = (1.0f - g) * d.llr0[v] + g * ws.llr_prev[v];
                        }
                        if (run_leg_dirty_parallel_nms(d, ws, set_max_iter, alpha_nms, iters_used)) {
                            float w = 0.0f;
                            for (int v = 0; v < d.n_vars; ++v) if (ws.e_hat[v]) w += std::fabs(d.llr0[v]);
                            if (w < best_w) { best_w = w; ws.best_e = ws.e_hat; }
                            n_found++;
                        }
                        std::copy(ws.llr_post.begin(), ws.llr_post.end(), ws.llr_prev.begin());
                    }
                    converged = (n_found > 0);
                    if (!converged) ws.best_e = ws.e_hat;
                }
            }
            total_iters += iters_used;
            std::fill(ws.pred_obs.begin(), ws.pred_obs.end(), 0ULL);
            for (int v = 0; v < d.n_vars; ++v) {
                if (!ws.best_e[v]) continue;
                const size_t base = static_cast<size_t>(v) * d.n_obs_words;
                for (int w = 0; w < d.n_obs_words; ++w) ws.pred_obs[w] ^= d.v_obs[base + w];
            }
            bool obs0_err = false, block_err = false;
            for (int o = 0; o < d.n_obs; ++o) {
                uint8_t truth = (obs_buf[o / 8] >> (o % 8)) & 1;
                uint8_t pred = static_cast<uint8_t>((ws.pred_obs[o / 64] >> (o % 64)) & 1);
                if (truth != pred) {
                    if (o == 0) obs0_err = true;
                    else block_err = true;
                }
            }
            if (obs0_err) n_stage1_obs0_err++;
            if (block_err) n_stage1_block_err++;
            if (converged) {
                n_conv++;
                if (obs0_err) n_conv_obs0_err++;
                if (block_err) n_conv_block_err++;
            } else {
                n_nonconv++;
                if (fnc.is_open()) {
                    fnc.write(reinterpret_cast<const char*>(&sh), sizeof(uint64_t));
                    fnc.write(reinterpret_cast<const char*>(det_buf.data()), det_bytes);
                    fnc.write(reinterpret_cast<const char*>(obs_buf.data()), obs_bytes);
                }
            }
        }
        auto t1 = std::chrono::steady_clock::now();
        uint64_t wall_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
        std::ostringstream js;
        js << "{\n"
           << "  \"n_shots\": " << n_shots << ",\n"
           << "  \"seed\": " << seed << ",\n"
           << "  \"n_zero_syn\": " << n_zero_syn << ",\n"
           << "  \"n_conv\": " << n_conv << ",\n"
           << "  \"n_nonconv\": " << n_nonconv << ",\n"
           << "  \"n_stage1_obs0_err\": " << n_stage1_obs0_err << ",\n"
           << "  \"n_stage1_block_err\": " << n_stage1_block_err << ",\n"
           << "  \"n_conv_obs0_err\": " << n_conv_obs0_err << ",\n"
           << "  \"n_conv_block_err\": " << n_conv_block_err << ",\n"
           << "  \"total_iters\": " << total_iters << ",\n"
           << "  \"wall_ms\": " << wall_ms << ",\n"
           << "  \"prior_corrupt_stride\": " << prior_corrupt_stride << "\n"
           << "}\n";
        if (!out_json.empty()) { std::ofstream fout(out_json); fout << js.str(); }
        std::cout << js.str();
        return 0;
    } catch (const std::exception &ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
}
