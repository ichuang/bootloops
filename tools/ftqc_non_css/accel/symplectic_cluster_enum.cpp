// Exact G^R_loc connected-cluster enumerator & localized symplectic MWD evaluator.
// Zero IEEE-754 floats; matches Python localized_symplectic_mwd & eval_symplectic_cluster_shard bit-for-bit.
// Build: g++ -O3 -std=c++17 -pthread symplectic_cluster_enum.cpp -o symplectic_cluster_enum

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

struct BitSyn {
    std::vector<uint64_t> w;
    BitSyn() = default;
    explicit BitSyn(size_t nw) : w(nw, 0ULL) {}
    inline bool is_zero() const {
        for (uint64_t x : w) if (x) return false;
        return true;
    }
    inline void xor_with(const BitSyn &o) {
        for (size_t i = 0; i < w.size(); ++i) w[i] ^= o.w[i];
    }
    inline void set_bit(int b) { w[b >> 6] |= (1ULL << (b & 63)); }
    bool operator==(const BitSyn &o) const { return w == o.w; }
};

struct BitSynHash {
    size_t operator()(const BitSyn &b) const {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (uint64_t x : b.w) {
            x ^= x >> 30;
            x *= 0xbf58476d1ce4e5b9ULL;
            x ^= x >> 27;
            x *= 0x94d049bb133111ebULL;
            x ^= x >> 31;
            h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        }
        return (size_t)h;
    }
};

struct MonomialKey {
    uint16_t e_ch[5]; // p_prep, p_meas, p_1q, p_idle, p_2q
    uint16_t e_m[3];  // m_bits == 1, 2, 4
    bool operator==(const MonomialKey &o) const {
        for (int i = 0; i < 5; ++i) if (e_ch[i] != o.e_ch[i]) return false;
        for (int i = 0; i < 3; ++i) if (e_m[i] != o.e_m[i]) return false;
        return true;
    }
};

struct MonomialHash {
    size_t operator()(const MonomialKey &k) const {
        uint64_t h = 1469598103934665603ULL;
        for (int i = 0; i < 5; ++i) { h ^= k.e_ch[i]; h *= 1099511628211ULL; }
        for (int i = 0; i < 3; ++i) { h ^= k.e_m[i]; h *= 1099511628211ULL; }
        return (size_t)h;
    }
};

struct MonomialAcc {
    uint64_t checked = 0;
    uint64_t ls_fail = 0;
    __uint128_t dep_fail_num = 0;
};

struct ModelData {
    int n_locs = 0;
    int n_det = 0;
    int n_obs = 0;
    int nw_det = 0;
    int nw_obs = 0;
    int det_range = 1;
    int r_ball = 1;
    int R = 2;
    int max_search_wt = 3;
    std::vector<int> m_bits;
    std::vector<int> ch_idx; // 0..4
    std::vector<std::vector<BitSyn>> gen_s; // [loc][g]
    std::vector<std::vector<BitSyn>> gen_o; // [loc][g]

    std::vector<std::vector<int>> loc_dets;
    std::vector<std::vector<int>> det_locs;
    std::vector<std::vector<int>> det_adj;
    std::vector<std::vector<int>> gr_adj;
};

static bool load_model(const std::string &path, ModelData &M) {
    std::ifstream in(path);
    if (!in) return false;
    std::string magic;
    if (!(in >> magic) || magic != "SYMP_CLUSTER_MODEL_V1") return false;
    if (!(in >> M.n_locs >> M.n_det >> M.n_obs >> M.det_range >> M.r_ball >> M.R >> M.max_search_wt)) return false;
    M.nw_det = std::max(1, (M.n_det + 63) / 64);
    M.nw_obs = std::max(1, (M.n_obs + 63) / 64);
    M.m_bits.resize(M.n_locs);
    M.ch_idx.resize(M.n_locs);
    M.gen_s.resize(M.n_locs);
    M.gen_o.resize(M.n_locs);
    M.loc_dets.resize(M.n_locs);
    M.det_locs.resize(M.n_det);

    std::vector<int> seen_det(M.n_det, 0);
    int mark = 0;
    for (int l = 0; l < M.n_locs; ++l) {
        int ml, ch;
        if (!(in >> ml >> ch)) return false;
        M.m_bits[l] = ml;
        M.ch_idx[l] = ch;
        M.gen_s[l].assign(ml, BitSyn(M.nw_det));
        M.gen_o[l].assign(ml, BitSyn(M.nw_obs));
        ++mark;
        for (int g = 0; g < ml; ++g) {
            int dc;
            if (!(in >> dc)) return false;
            for (int k = 0; k < dc; ++k) {
                int d;
                in >> d;
                M.gen_s[l][g].set_bit(d);
                if (seen_det[d] != mark) {
                    seen_det[d] = mark;
                    M.loc_dets[l].push_back(d);
                    M.det_locs[d].push_back(l);
                }
            }
            int oc;
            if (!(in >> oc)) return false;
            for (int k = 0; k < oc; ++k) {
                int o;
                in >> o;
                M.gen_o[l][g].set_bit(o);
            }
        }
        std::sort(M.loc_dets[l].begin(), M.loc_dets[l].end());
    }

    M.det_adj.resize(M.n_det);
    std::vector<int> vis_d(M.n_det, 0);
    int dmark = 0;
    for (int d = 0; d < M.n_det; ++d) {
        ++dmark;
        vis_d[d] = dmark;
        for (int l : M.det_locs[d]) {
            for (int d2 : M.loc_dets[l]) {
                if (vis_d[d2] != dmark) {
                    vis_d[d2] = dmark;
                    M.det_adj[d].push_back(d2);
                }
            }
        }
        std::sort(M.det_adj[d].begin(), M.det_adj[d].end());
    }

    std::vector<std::vector<int>> g1(M.n_locs);
    std::vector<int> vis_l(M.n_locs, 0);
    int lmark = 0;
    for (int l = 0; l < M.n_locs; ++l) {
        ++lmark;
        vis_l[l] = lmark;
        for (int d : M.loc_dets[l]) {
            for (int l2 : M.det_locs[d]) {
                if (vis_l[l2] != lmark) {
                    vis_l[l2] = lmark;
                    g1[l].push_back(l2);
                }
            }
        }
    }

    M.gr_adj.resize(M.n_locs);
    std::vector<int> q_bfs;
    q_bfs.reserve(1024);
    for (int src = 0; src < M.n_locs; ++src) {
        ++lmark;
        vis_l[src] = lmark;
        q_bfs.clear();
        q_bfs.push_back(src);
        size_t head = 0;
        for (int hop = 0; hop < M.R; ++hop) {
            size_t end = q_bfs.size();
            while (head < end) {
                int u = q_bfs[head++];
                for (int v : g1[u]) {
                    if (vis_l[v] != lmark) {
                        vis_l[v] = lmark;
                        q_bfs.push_back(v);
                        M.gr_adj[src].push_back(v);
                    }
                }
            }
        }
        std::sort(M.gr_adj[src].begin(), M.gr_adj[src].end());
    }
    return true;
}

static inline void branch_so(
    const ModelData &M,
    int loc,
    int b,
    BitSyn &s_out,
    BitSyn &o_out
) {
    int ml = M.m_bits[loc];
    std::fill(s_out.w.begin(), s_out.w.end(), 0ULL);
    std::fill(o_out.w.begin(), o_out.w.end(), 0ULL);
    for (int g = 0; g < ml; ++g) {
        if ((b >> g) & 1) {
            s_out.xor_with(M.gen_s[loc][g]);
            o_out.xor_with(M.gen_o[loc][g]);
        }
    }
}

struct Scratch {
    std::vector<int> det_stamp;
    int stamp = 1;
    std::vector<int> pool_locs;
    std::vector<int> pool_stamp;
    int pstamp = 1;
    std::vector<int> dist_stamp;
    int d_run = 1;
    std::vector<int> bfs_q;
    std::vector<BitSyn> loc_s;
    std::vector<BitSyn> loc_o;
    std::unordered_map<BitSyn, std::pair<int, BitSyn>, BitSynHash> wt1_map;
};

static bool solve_component_min_weight(
    const ModelData &M,
    const BitSyn &syn_comp,
    const std::vector<int> &pool_locs,
    Scratch &sc,
    BitSyn &obs_out
) {
    std::fill(obs_out.w.begin(), obs_out.w.end(), 0ULL);
    if (syn_comp.is_zero()) return true;
    int m = (int)pool_locs.size();
    sc.loc_s.assign((size_t)m * 16, BitSyn(M.nw_det));
    sc.loc_o.assign((size_t)m * 16, BitSyn(M.nw_obs));
    for (int idx = 0; idx < m; ++idx) {
        int loc = pool_locs[idx];
        int nbr = 1 << M.m_bits[loc];
        for (int b = 1; b < nbr; ++b) {
            branch_so(M, loc, b, sc.loc_s[(size_t)idx * 16 + b], sc.loc_o[(size_t)idx * 16 + b]);
            if (sc.loc_s[(size_t)idx * 16 + b] == syn_comp) {
                obs_out = sc.loc_o[(size_t)idx * 16 + b];
                return true;
            }
        }
    }
    if (M.max_search_wt < 2 || m < 2) return false;
    sc.wt1_map.clear();
    sc.wt1_map.reserve((size_t)m * 16);
    for (int idx = 0; idx < m; ++idx) {
        int nbr = 1 << M.m_bits[pool_locs[idx]];
        for (int b = 1; b < nbr; ++b) {
            const BitSyn &sb = sc.loc_s[(size_t)idx * 16 + b];
            sc.wt1_map.try_emplace(sb, idx, sc.loc_o[(size_t)idx * 16 + b]);
        }
    }
    BitSyn need(M.nw_det);
    for (int idx2 = 0; idx2 < m; ++idx2) {
        int nbr2 = 1 << M.m_bits[pool_locs[idx2]];
        for (int b2 = 1; b2 < nbr2; ++b2) {
            const BitSyn &s2 = sc.loc_s[(size_t)idx2 * 16 + b2];
            for (size_t w = 0; w < need.w.size(); ++w) need.w[w] = syn_comp.w[w] ^ s2.w[w];
            auto it = sc.wt1_map.find(need);
            if (it != sc.wt1_map.end() && it->second.first != idx2) {
                obs_out = it->second.second;
                obs_out.xor_with(sc.loc_o[(size_t)idx2 * 16 + b2]);
                return true;
            }
        }
    }
    if (M.max_search_wt < 3 || m < 3) return false;
    for (int i = 0; i < m; ++i) {
        int nbi = 1 << M.m_bits[pool_locs[i]];
        for (int j = i + 1; j < m; ++j) {
            int nbj = 1 << M.m_bits[pool_locs[j]];
            for (int bi = 1; bi < nbi; ++bi) {
                const BitSyn &si = sc.loc_s[(size_t)i * 16 + bi];
                for (int bj = 1; bj < nbj; ++bj) {
                    const BitSyn &sj = sc.loc_s[(size_t)j * 16 + bj];
                    for (size_t w = 0; w < need.w.size(); ++w) {
                        need.w[w] = syn_comp.w[w] ^ si.w[w] ^ sj.w[w];
                    }
                    auto it = sc.wt1_map.find(need);
                    if (it != sc.wt1_map.end() && it->second.first != i && it->second.first != j) {
                        obs_out = sc.loc_o[(size_t)i * 16 + bi];
                        obs_out.xor_with(sc.loc_o[(size_t)j * 16 + bj]);
                        obs_out.xor_with(it->second.second);
                        return true;
                    }
                }
            }
        }
    }
    if (M.max_search_wt < 4 || m < 4) return false;
    for (int i = 0; i < m; ++i) {
        int nbi = 1 << M.m_bits[pool_locs[i]];
        for (int j = i + 1; j < m; ++j) {
            int nbj = 1 << M.m_bits[pool_locs[j]];
            for (int k = j + 1; k < m; ++k) {
                int nbk = 1 << M.m_bits[pool_locs[k]];
                for (int bi = 1; bi < nbi; ++bi) {
                    const BitSyn &si = sc.loc_s[(size_t)i * 16 + bi];
                    for (int bj = 1; bj < nbj; ++bj) {
                        const BitSyn &sj = sc.loc_s[(size_t)j * 16 + bj];
                        for (int bk = 1; bk < nbk; ++bk) {
                            const BitSyn &sk = sc.loc_s[(size_t)k * 16 + bk];
                            for (size_t w = 0; w < need.w.size(); ++w) {
                                need.w[w] = syn_comp.w[w] ^ si.w[w] ^ sj.w[w] ^ sk.w[w];
                            }
                            auto it = sc.wt1_map.find(need);
                            if (it != sc.wt1_map.end() && it->second.first != i && it->second.first != j && it->second.first != k) {
                                obs_out = sc.loc_o[(size_t)i * 16 + bi];
                                obs_out.xor_with(sc.loc_o[(size_t)j * 16 + bj]);
                                obs_out.xor_with(sc.loc_o[(size_t)k * 16 + bk]);
                                obs_out.xor_with(it->second.second);
                                return true;
                            }
                        }
                    }
                }
            }
        }
    }
    return false;
}

static void decode_local(const ModelData &M, const BitSyn &syn, Scratch &sc, BitSyn &obs_hat) {
    std::fill(obs_hat.w.begin(), obs_hat.w.end(), 0ULL);
    if (syn.is_zero()) return;

    std::vector<int> active_dets;
    for (size_t wi = 0; wi < syn.w.size(); ++wi) {
        uint64_t x = syn.w[wi];
        while (x) {
            int tz = __builtin_ctzll(x);
            active_dets.push_back((int)(wi << 6) + tz);
            x &= x - 1;
        }
    }

    int act_mark = ++sc.stamp;
    int vis_mark = ++sc.stamp;
    for (int d : active_dets) sc.det_stamp[d] = act_mark;

    std::vector<int> comp_dets;
    BitSyn sc_syn(M.nw_det), co(M.nw_obs);

    for (int seed : active_dets) {
        if (sc.det_stamp[seed] != act_mark) continue;
        sc.det_stamp[seed] = vis_mark;
        comp_dets.clear();
        comp_dets.push_back(seed);
        size_t c_head = 0;
        while (c_head < comp_dets.size()) {
            sc.bfs_q.clear();
            int dr = ++sc.d_run;
            while (c_head < comp_dets.size()) {
                int u = comp_dets[c_head++];
                sc.bfs_q.push_back(u);
                sc.dist_stamp[u] = dr;
            }
            size_t b_head = 0;
            for (int hop = 0; hop < M.det_range; ++hop) {
                size_t b_end = sc.bfs_q.size();
                while (b_head < b_end) {
                    int u = sc.bfs_q[b_head++];
                    for (int v : M.det_adj[u]) {
                        if (sc.dist_stamp[v] != dr) {
                            sc.dist_stamp[v] = dr;
                            sc.bfs_q.push_back(v);
                            if (sc.det_stamp[v] == act_mark) {
                                sc.det_stamp[v] = vis_mark;
                                comp_dets.push_back(v);
                            }
                        }
                    }
                }
            }
        }
        std::fill(sc_syn.w.begin(), sc_syn.w.end(), 0ULL);
        for (int d : comp_dets) sc_syn.set_bit(d);

        sc.bfs_q = comp_dets;
        int dr2 = ++sc.d_run;
        for (int d : comp_dets) sc.dist_stamp[d] = dr2;
        size_t b_head = 0;
        for (int hop = 0; hop < M.r_ball - 1; ++hop) {
            size_t b_end = sc.bfs_q.size();
            while (b_head < b_end) {
                int u = sc.bfs_q[b_head++];
                for (int v : M.det_adj[u]) {
                    if (sc.dist_stamp[v] != dr2) {
                        sc.dist_stamp[v] = dr2;
                        sc.bfs_q.push_back(v);
                    }
                }
            }
        }
        int pm = ++sc.pstamp;
        sc.pool_locs.clear();
        for (int d : sc.bfs_q) {
            for (int l : M.det_locs[d]) {
                if (sc.pool_stamp[l] != pm) {
                    sc.pool_stamp[l] = pm;
                    sc.pool_locs.push_back(l);
                }
            }
        }
        std::sort(sc.pool_locs.begin(), sc.pool_locs.end());
        if (solve_component_min_weight(M, sc_syn, sc.pool_locs, sc, co)) {
            obs_hat.xor_with(co);
        }
    }
}

static std::string u128_to_str(__uint128_t x) {
    if (x == 0) return "0";
    std::string s;
    while (x > 0) {
        s.push_back((char)('0' + (int)(x % 10)));
        x /= 10;
    }
    std::reverse(s.begin(), s.end());
    return s;
}

int main(int argc, char **argv) {
    if (argc < 7) {
        std::cerr << "Usage: symplectic_cluster_enum <model.txt> <w_max> <shard_idx> <num_shards> <threads> <out.json>\n";
        return 2;
    }
    std::string model_path = argv[1];
    int w_max = std::stoi(argv[2]);
    int shard_idx = std::stoi(argv[3]);
    int num_shards = std::stoi(argv[4]);
    int n_threads = std::max(1, std::stoi(argv[5]));
    std::string out_path = argv[6];

    ModelData M;
    if (!load_model(model_path, M)) {
        std::cerr << "Failed to load model from " << model_path << "\n";
        return 1;
    }

    std::vector<int> roots;
    for (int u = shard_idx; u < M.n_locs; u += num_shards) roots.push_back(u);

    std::vector<std::unordered_map<MonomialKey, MonomialAcc, MonomialHash>> per_size_maps(w_max + 1);
    std::mutex mu;
    std::atomic<size_t> next_r(0);

    auto worker = [&]() {
        std::vector<std::unordered_map<MonomialKey, MonomialAcc, MonomialHash>> local_maps(w_max + 1);
        Scratch sc;
        sc.det_stamp.assign(M.n_det, 0);
        sc.pool_stamp.assign(M.n_locs, 0);
        sc.dist_stamp.assign(M.n_det, 0);
        std::vector<int> sub;
        std::vector<int> in_sub(M.n_locs, 0);
        std::vector<int> cand_seen(M.n_locs, 0);

        std::vector<BitSyn> cur_s(w_max + 1, BitSyn(M.nw_det));
        std::vector<BitSyn> cur_o(w_max + 1, BitSyn(M.nw_obs));
        std::vector<BitSyn> step_s(w_max + 1, BitSyn(M.nw_det));
        std::vector<BitSyn> step_o(w_max + 1, BitSyn(M.nw_obs));
        BitSyn dec_o(M.nw_obs);
        std::vector<int> b_max(w_max + 1, 0);

        auto eval_cluster = [&](const std::vector<int> &locs) {
            int sz = (int)locs.size();
            MonomialKey mk{};
            for (int l : locs) {
                mk.e_ch[M.ch_idx[l]] += 1;
                int ml = M.m_bits[l];
                mk.e_m[ml == 1 ? 0 : (ml == 2 ? 1 : 2)] += 1;
            }
            uint64_t fail_cnt = 0;
            for (int i = 0; i < sz; ++i) b_max[i] = 1 << M.m_bits[locs[i]];

            auto dfs_br = [&](auto &self, int depth) -> void {
                if (depth == sz) {
                    decode_local(M, cur_s[sz], sc, dec_o);
                    if (!(dec_o == cur_o[sz])) {
                        fail_cnt += 1;
                    }
                    return;
                }
                int loc = locs[depth];
                BitSyn &bs = step_s[depth];
                BitSyn &bo = step_o[depth];
                for (int b = 1; b < b_max[depth]; ++b) {
                    branch_so(M, loc, b, bs, bo);
                    for (size_t w = 0; w < M.nw_det; ++w) cur_s[depth + 1].w[w] = cur_s[depth].w[w] ^ bs.w[w];
                    for (size_t w = 0; w < M.nw_obs; ++w) cur_o[depth + 1].w[w] = cur_o[depth].w[w] ^ bo.w[w];
                    self(self, depth + 1);
                }
            };
            std::fill(cur_s[0].w.begin(), cur_s[0].w.end(), 0ULL);
            std::fill(cur_o[0].w.begin(), cur_o[0].w.end(), 0ULL);
            dfs_br(dfs_br, 0);

            MonomialAcc &acc = local_maps[sz][mk];
            acc.checked += 1;
            if (fail_cnt > 0) {
                acc.ls_fail += 1;
                acc.dep_fail_num += fail_cnt;
            }
        };

        auto esu_exact = [&](auto &self, int root, const std::vector<int> &cand) -> void {
            eval_cluster(sub);
            if ((int)sub.size() == w_max) return;
            for (size_t idx = 0; idx < cand.size(); ++idx) {
                int w = cand[idx];
                std::vector<int> next_cand(cand.begin() + idx + 1, cand.end());
                std::vector<int> local_added;
                in_sub[w] = 1;
                sub.push_back(w);
                for (int nb : M.gr_adj[w]) {
                    if (nb > root && !in_sub[nb] && cand_seen[nb] == 0) {
                        cand_seen[nb] = 1;
                        next_cand.push_back(nb);
                        local_added.push_back(nb);
                    }
                }
                self(self, root, next_cand);
                sub.pop_back();
                in_sub[w] = 0;
                for (int x : local_added) cand_seen[x] = 0;
            }
        };

        std::vector<int> init_cand;
        while (true) {
            size_t ri = next_r.fetch_add(1);
            if (ri >= roots.size()) break;
            int root = roots[ri];
            sub.clear();
            init_cand.clear();
            sub.push_back(root);
            in_sub[root] = 1;
            for (int nb : M.gr_adj[root]) {
                if (nb > root) {
                    init_cand.push_back(nb);
                    cand_seen[nb] = 1;
                }
            }
            esu_exact(esu_exact, root, init_cand);
            in_sub[root] = 0;
            for (int x : init_cand) cand_seen[x] = 0;
        }

        std::lock_guard<std::mutex> lk(mu);
        for (int s = 1; s <= w_max; ++s) {
            for (const auto &kv : local_maps[s]) {
                MonomialAcc &dst = per_size_maps[s][kv.first];
                dst.checked += kv.second.checked;
                dst.ls_fail += kv.second.ls_fail;
                dst.dep_fail_num += kv.second.dep_fail_num;
            }
        }
    };

    std::vector<std::thread> threads;
    for (int t = 0; t < n_threads; ++t) threads.emplace_back(worker);
    for (auto &th : threads) th.join();

    std::ofstream out(out_path);
    out << "{\n";
    out << "  \"shard_idx\": " << shard_idx << ",\n";
    out << "  \"num_shards\": " << num_shards << ",\n";
    out << "  \"w_max\": " << w_max << ",\n";
    out << "  \"monomial_counts_by_size\": {\n";
    for (int s = 1; s <= w_max; ++s) {
        out << "    \"" << s << "\": [\n";
        bool first = true;
        for (const auto &kv : per_size_maps[s]) {
            if (!first) out << ",\n";
            first = false;
            out << "      {\"key\": ["
                << kv.first.e_ch[0] << "," << kv.first.e_ch[1] << "," << kv.first.e_ch[2] << "," << kv.first.e_ch[3] << "," << kv.first.e_ch[4] << ","
                << kv.first.e_m[0] << "," << kv.first.e_m[1] << "," << kv.first.e_m[2]
                << "], \"checked\": " << kv.second.checked
                << ", \"ls_fail\": " << kv.second.ls_fail
                << ", \"dep_fail_num\": \"" << u128_to_str(kv.second.dep_fail_num) << "\"}";
        }
        out << "\n    ]" << (s < w_max ? "," : "") << "\n";
    }
    out << "  }\n}\n";
    return 0;
}
