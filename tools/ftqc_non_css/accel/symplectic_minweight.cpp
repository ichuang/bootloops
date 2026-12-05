// Symplectic Pauli-weight minimum-weight search & exact orbit branch-and-bound.
// Zero floating-point arithmetic; emits deterministic integer JSON.
// Build: g++ -O3 -std=c++17 -pthread symplectic_minweight.cpp -o symplectic_minweight

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <string>
#include <thread>
#include <vector>

struct SparsePauli {
    std::vector<int> x;
    std::vector<int> z;
};

struct BitVec {
    std::vector<uint64_t> w;
    explicit BitVec(size_t nwords = 0) : w(nwords, 0ULL) {}
    inline void set(int bit) { w[bit >> 6] |= (1ULL << (bit & 63)); }
    inline int get(int bit) const { return (int)((w[bit >> 6] >> (bit & 63)) & 1ULL); }
    inline void xor_with(const BitVec &other) {
        for (size_t i = 0; i < w.size(); ++i) w[i] ^= other.w[i];
    }
};

struct SplitPauli {
    std::vector<uint64_t> x;
    std::vector<uint64_t> z;
    explicit SplitPauli(size_t nw = 0) : x(nw, 0ULL), z(nw, 0ULL) {}
    inline int get_x(int q) const { return (int)((x[q >> 6] >> (q & 63)) & 1ULL); }
    inline int get_z(int q) const { return (int)((z[q >> 6] >> (q & 63)) & 1ULL); }
    inline void set_x(int q) { x[q >> 6] |= (1ULL << (q & 63)); }
    inline void set_z(int q) { z[q >> 6] |= (1ULL << (q & 63)); }
    inline void xor_with(const SplitPauli &o) {
        for (size_t i = 0; i < x.size(); ++i) {
            x[i] ^= o.x[i];
            z[i] ^= o.z[i];
        }
    }
    inline int weight() const {
        int tot = 0;
        for (size_t i = 0; i < x.size(); ++i) {
            tot += __builtin_popcountll(x[i] | z[i]);
        }
        return tot;
    }
    inline int symp(const SplitPauli &o) const {
        uint64_t acc = 0ULL;
        for (size_t i = 0; i < x.size(); ++i) {
            acc ^= (x[i] & o.z[i]) ^ (z[i] & o.x[i]);
        }
        return __builtin_popcountll(acc) & 1;
    }
};

static SplitPauli to_split(const SparsePauli &sp, size_t nwq) {
    SplitPauli out(nwq);
    for (int q : sp.x) out.set_x(q);
    for (int q : sp.z) out.set_z(q);
    return out;
}

struct Instance {
    std::string mode;
    int n = 0;
    int r_ind = 0;
    int n_log = 0;
    int w_max = 0;
    int num_threads = 1;
    uint64_t seed = 1;
    int trials = 256;
    bool enforce_earliest = true;
    std::vector<SparsePauli> checks;
    std::vector<SparsePauli> logicals;
    std::vector<int> roots;
};

static Instance parse_input(const std::string &path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open input file");
    Instance inst;
    in >> inst.mode >> inst.n >> inst.r_ind >> inst.n_log >> inst.w_max >> inst.num_threads >> inst.seed >> inst.trials;
    auto read_sp = [&](int cnt) {
        std::vector<SparsePauli> v(cnt);
        for (int i = 0; i < cnt; ++i) {
            int lx = 0, lz = 0;
            in >> lx;
            v[i].x.resize(lx);
            for (int j = 0; j < lx; ++j) in >> v[i].x[j];
            in >> lz;
            v[i].z.resize(lz);
            for (int j = 0; j < lz; ++j) in >> v[i].z[j];
        }
        return v;
    };
    inst.checks = read_sp(inst.r_ind);
    inst.logicals = read_sp(inst.n_log);
    int nroots = 0;
    if (in >> nroots) {
        inst.roots.resize(nroots);
        for (int i = 0; i < nroots; ++i) in >> inst.roots[i];
    }
    if (inst.roots.empty()) {
        inst.roots.resize(inst.n);
        std::iota(inst.roots.begin(), inst.roots.end(), 0);
    }
    int ear = 1;
    if (in >> ear) inst.enforce_earliest = (ear != 0);
    return inst;
}

static std::vector<SplitPauli> compute_centralizer(const Instance &inst) {
    int n = inst.n;
    size_t nwq = (size_t)((n + 63) / 64);
    size_t nw2 = (size_t)((2 * n + 63) / 64);
    int r = (int)inst.checks.size();
    std::vector<BitVec> M(r, BitVec(nw2));
    for (int i = 0; i < r; ++i) {
        for (int q : inst.checks[i].z) M[i].set(2 * q);
        for (int q : inst.checks[i].x) M[i].set(2 * q + 1);
    }
    std::vector<int> pivots;
    std::vector<BitVec> rref;
    for (int col = 0; col < 2 * n; ++col) {
        int piv = -1;
        for (int row = (int)rref.size(); row < r; ++row) {
            if (M[row].get(col)) {
                piv = row;
                break;
            }
        }
        if (piv < 0) continue;
        std::swap(M[rref.size()], M[piv]);
        int pr = (int)rref.size();
        for (int row = 0; row < r; ++row) {
            if (row != pr && M[row].get(col)) M[row].xor_with(M[pr]);
        }
        pivots.push_back(col);
        rref.push_back(M[pr]);
    }
    std::vector<char> is_piv(2 * n, 0);
    for (int p : pivots) is_piv[p] = 1;
    std::vector<SplitPauli> cent;
    for (int f = 0; f < 2 * n; ++f) {
        if (is_piv[f]) continue;
        SplitPauli sp(nwq);
        if ((f & 1) == 0) sp.set_x(f >> 1);
        else sp.set_z(f >> 1);
        for (size_t i = 0; i < pivots.size(); ++i) {
            if (M[i].get(f)) {
                int p = pivots[i];
                if ((p & 1) == 0) sp.set_x(p >> 1);
                else sp.set_z(p >> 1);
            }
        }
        cent.push_back(sp);
    }
    return cent;
}

static bool is_nontrivial(const SplitPauli &cand, const std::vector<SplitPauli> &logs) {
    for (const auto &l : logs) {
        if (cand.symp(l)) return true;
    }
    return false;
}

static void run_rand_ub(const Instance &inst, int &best_w, SplitPauli &best_wit, uint64_t &ops_done) {
    int n = inst.n;
    size_t nwq = (size_t)((n + 63) / 64);
    std::vector<SplitPauli> log_sp;
    for (const auto &l : inst.logicals) log_sp.push_back(to_split(l, nwq));
    std::vector<SplitPauli> cent = compute_centralizer(inst);
    int m = (int)cent.size();
    best_w = n + 1;
    best_wit = SplitPauli(nwq);
    for (const auto &l : log_sp) {
        int lw = l.weight();
        if (lw > 0 && lw < best_w) {
            best_w = lw;
            best_wit = l;
        }
    }
    std::mutex mtx;
    std::atomic<int> trial_idx{0};
    std::atomic<uint64_t> total_ops{0};
    int nt = std::max(1, inst.num_threads);

    auto worker = [&](int tid) {
        std::mt19937_64 rng(inst.seed + (uint64_t)tid * 1000003ULL);
        std::vector<int> qperm(n);
        std::iota(qperm.begin(), qperm.end(), 0);
        int local_best = n + 1;
        SplitPauli local_wit(nwq);

        while (true) {
            int tr = trial_idx.fetch_add(1);
            if (tr >= inst.trials) break;
            std::shuffle(qperm.begin(), qperm.end(), rng);
            std::vector<SplitPauli> work = cent;
            int cur_row = 0;
            for (int qi = 0; qi < n && cur_row < m; ++qi) {
                int q = qperm[qi];
                int order_xz[2] = {0, 1};
                if (rng() & 1ULL) std::swap(order_xz[0], order_xz[1]);
                for (int t = 0; t < 2 && cur_row < m; ++t) {
                    int bit_kind = order_xz[t];
                    int piv = -1;
                    for (int row = cur_row; row < m; ++row) {
                        int val = (bit_kind == 0) ? work[row].get_x(q) : work[row].get_z(q);
                        if (val) {
                            piv = row;
                            break;
                        }
                    }
                    if (piv < 0) continue;
                    std::swap(work[cur_row], work[piv]);
                    for (int row = 0; row < m; ++row) {
                        if (row != cur_row) {
                            int val = (bit_kind == 0) ? work[row].get_x(q) : work[row].get_z(q);
                            if (val) work[row].xor_with(work[cur_row]);
                        }
                    }
                    ++cur_row;
                }
            }
            total_ops.fetch_add((uint64_t)m);
            std::vector<int> cand_idx;
            for (int r = 0; r < m; ++r) {
                int w = work[r].weight();
                if (w > 0 && w <= local_best + 4) {
                    cand_idx.push_back(r);
                    if (w < local_best && is_nontrivial(work[r], log_sp)) {
                        local_best = w;
                        local_wit = work[r];
                    }
                }
            }
            int nc = std::min((int)cand_idx.size(), 96);
            for (int i = 0; i < nc; ++i) {
                for (int j = i + 1; j < nc; ++j) {
                    SplitPauli comb = work[cand_idx[i]];
                    comb.xor_with(work[cand_idx[j]]);
                    int w = comb.weight();
                    if (w > 0 && w < local_best && is_nontrivial(comb, log_sp)) {
                        local_best = w;
                        local_wit = comb;
                    }
                }
            }
        }
        std::lock_guard<std::mutex> lk(mtx);
        if (local_best < best_w) {
            best_w = local_best;
            best_wit = local_wit;
        }
    };

    std::vector<std::thread> pool;
    for (int t = 0; t < nt; ++t) pool.emplace_back(worker, t);
    for (auto &th : pool) th.join();
    ops_done = total_ops.load();
}

static void run_bnb(const Instance &inst, int &best_w, SplitPauli &best_wit, uint64_t &nodes_done) {
    int n = inst.n;
    int r = inst.r_ind;
    size_t nwq = (size_t)((n + 63) / 64);

    struct QAdj { int c; uint8_t mask; };
    std::vector<std::vector<QAdj>> q_adj(n);
    std::vector<std::vector<int>> c_qubits(r);
    for (int c = 0; c < r; ++c) {
        std::vector<uint8_t> cmask(n, 0);
        for (int q : inst.checks[c].z) cmask[q] |= 1;
        for (int q : inst.checks[c].x) cmask[q] |= 2;
        for (int q = 0; q < n; ++q) {
            if (cmask[q]) {
                q_adj[q].push_back({c, cmask[q]});
                c_qubits[c].push_back(q);
            }
        }
    }

    std::vector<std::vector<std::pair<int, uint8_t>>> q_log_adj(n);
    for (int j = 0; j < inst.n_log; ++j) {
        std::vector<uint8_t> lm(n, 0);
        for (int q : inst.logicals[j].z) lm[q] |= 1;
        for (int q : inst.logicals[j].x) lm[q] |= 2;
        for (int q = 0; q < n; ++q) {
            if (lm[q]) q_log_adj[q].push_back({j, lm[q]});
        }
    }

    std::atomic<int> best_w_atom{inst.w_max + 1};
    best_wit = SplitPauli(nwq);
    std::mutex mtx;
    std::atomic<size_t> next_root{0};
    std::atomic<uint64_t> tot_nodes{0};

    auto worker = [&]() {
        while (true) {
            size_t ridx = next_root.fetch_add(1);
            if (ridx >= inst.roots.size()) break;
            int rq = inst.roots[ridx];

            std::vector<uint8_t> assign(n, 0);
            std::vector<char> fixed_zero(n, 0);
            if (inst.enforce_earliest) {
                for (int q = 0; q < rq; ++q) fixed_zero[q] = 1;
            }
            std::vector<uint8_t> chk_unsat(r, 0);
            std::vector<int> chk_rem(r, 0);
            for (int c = 0; c < r; ++c) {
                int cnt = 0;
                for (int q : c_qubits[c]) {
                    if (!fixed_zero[q]) ++cnt;
                }
                chk_rem[c] = cnt;
            }

            uint64_t local_nodes = 0;
            SplitPauli cur_sp(nwq);
            std::vector<int> log_par(inst.n_log, 0);

            auto toggle_q = [&](int q, uint8_t ptype) {
                for (const auto &qa : q_adj[q]) {
                    if (__builtin_popcount((unsigned)(ptype & qa.mask)) & 1) chk_unsat[qa.c] ^= 1;
                }
                for (const auto &la : q_log_adj[q]) {
                    if (__builtin_popcount((unsigned)(ptype & la.second)) & 1) log_par[la.first] ^= 1;
                }
                if (ptype & 1) cur_sp.x[q >> 6] ^= (1ULL << (q & 63));
                if (ptype & 2) cur_sp.z[q >> 6] ^= (1ULL << (q & 63));
            };

            auto dfs = [&](auto &self, int w_cur, int last_free_q) -> void {
                ++local_nodes;
                int lim = best_w_atom.load(std::memory_order_relaxed) - 1;
                if (w_cur > lim) return;

                int unsat_cnt = 0;
                int unit_c = -1;
                int min_c = -1;
                int min_rem = n + 1;
                for (int c = 0; c < r; ++c) {
                    if (chk_unsat[c]) {
                        ++unsat_cnt;
                        if (chk_rem[c] == 0) return;
                        if (chk_rem[c] < min_rem) {
                            min_rem = chk_rem[c];
                            min_c = c;
                        }
                        if (chk_rem[c] == 1 && unit_c < 0) unit_c = c;
                    }
                }

                if (unsat_cnt > 0) {
                    std::vector<char> used_q(n, 0);
                    int indep = 0;
                    for (int c = 0; c < r; ++c) {
                        if (!chk_unsat[c]) continue;
                        bool overlap = false;
                        for (int q : c_qubits[c]) {
                            if (!fixed_zero[q] && assign[q] == 0 && used_q[q]) {
                                overlap = true;
                                break;
                            }
                        }
                        if (!overlap) {
                            ++indep;
                            for (int q : c_qubits[c]) {
                                if (!fixed_zero[q] && assign[q] == 0) used_q[q] = 1;
                            }
                        }
                    }
                    if (w_cur + indep > lim) return;

                    int pick_c = (unit_c >= 0) ? unit_c : min_c;
                    int branch_q = -1;
                    uint8_t c_mask = 0;
                    for (int q : c_qubits[pick_c]) {
                        if (!fixed_zero[q] && assign[q] == 0) {
                            branch_q = q;
                            break;
                        }
                    }
                    for (const auto &qa : q_adj[branch_q]) {
                        if (qa.c == pick_c) {
                            c_mask = qa.mask;
                            break;
                        }
                    }
                    fixed_zero[branch_q] = 1;
                    for (const auto &qa : q_adj[branch_q]) chk_rem[qa.c] -= 1;
                    for (uint8_t pt = 1; pt <= 3; ++pt) {
                        if (unit_c >= 0 && ((__builtin_popcount((unsigned)(pt & c_mask)) & 1) == 0)) continue;
                        assign[branch_q] = pt;
                        toggle_q(branch_q, pt);
                        self(self, w_cur + 1, last_free_q);
                        toggle_q(branch_q, pt);
                        assign[branch_q] = 0;
                    }
                    if (unit_c < 0) {
                        self(self, w_cur, last_free_q);
                    }
                    for (const auto &qa : q_adj[branch_q]) chk_rem[qa.c] += 1;
                    fixed_zero[branch_q] = 0;
                    return;
                }

                bool nontriv = false;
                for (int lp : log_par) {
                    if (lp & 1) {
                        nontriv = true;
                        break;
                    }
                }
                if (nontriv) {
                    std::lock_guard<std::mutex> lk(mtx);
                    if (w_cur < best_w_atom.load()) {
                        best_w_atom.store(w_cur);
                        best_wit = cur_sp;
                    }
                    return;
                }
                if (w_cur == lim) return;
                for (int q = last_free_q; q < n; ++q) {
                    if (!fixed_zero[q] && assign[q] == 0) {
                        fixed_zero[q] = 1;
                        for (const auto &qa : q_adj[q]) chk_rem[qa.c] -= 1;
                        for (uint8_t pt = 1; pt <= 3; ++pt) {
                            assign[q] = pt;
                            toggle_q(q, pt);
                            self(self, w_cur + 1, q + 1);
                            toggle_q(q, pt);
                            assign[q] = 0;
                        }
                        for (const auto &qa : q_adj[q]) chk_rem[qa.c] += 1;
                        fixed_zero[q] = 0;
                    }
                }
            };

            fixed_zero[rq] = 1;
            for (const auto &qa : q_adj[rq]) chk_rem[qa.c] -= 1;
            for (uint8_t pt = 1; pt <= 3; ++pt) {
                assign[rq] = pt;
                toggle_q(rq, pt);
                dfs(dfs, 1, rq + 1);
                toggle_q(rq, pt);
                assign[rq] = 0;
            }
            tot_nodes.fetch_add(local_nodes);
        }
    };

    int nt = std::max(1, inst.num_threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < nt; ++t) pool.emplace_back(worker);
    for (auto &th : pool) th.join();
    best_w = best_w_atom.load();
    nodes_done = tot_nodes.load();
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage: symplectic_minweight <input.txt>\n";
        return 2;
    }
    auto t0 = std::chrono::steady_clock::now();
    Instance inst = parse_input(argv[1]);
    size_t nwq = (size_t)((inst.n + 63) / 64);
    int best_w = inst.n + 1;
    SplitPauli best_wit(nwq);
    uint64_t work_done = 0;

    if (inst.mode == "rand_ub") {
        run_rand_ub(inst, best_w, best_wit, work_done);
    } else if (inst.mode == "bnb") {
        run_bnb(inst, best_w, best_wit, work_done);
    } else {
        std::cerr << "Unknown mode: " << inst.mode << "\n";
        return 2;
    }

    auto t1 = std::chrono::steady_clock::now();
    long long elapsed_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
    std::vector<int> wx, wz;
    for (int q = 0; q < inst.n; ++q) {
        if (best_wit.get_x(q)) wx.push_back(q);
        if (best_wit.get_z(q)) wz.push_back(q);
    }
    bool found = (inst.mode == "rand_ub") ? (best_w <= inst.n) : (best_w <= inst.w_max);
    int certified_lb = (inst.mode == "bnb" && !found) ? (inst.w_max + 1) : 0;

    std::cout << "{";
    std::cout << "\"mode\":\"" << inst.mode << "\",";
    std::cout << "\"n\":" << inst.n << ",";
    std::cout << "\"w_max\":" << inst.w_max << ",";
    std::cout << "\"found\":" << (found ? "true" : "false") << ",";
    std::cout << "\"best_ub\":" << (found ? best_w : -1) << ",";
    std::cout << "\"certified_lb\":" << certified_lb << ",";
    std::cout << "\"witness_x\":[";
    for (size_t i = 0; i < wx.size(); ++i) std::cout << (i ? "," : "") << wx[i];
    std::cout << "],\"witness_z\":[";
    for (size_t i = 0; i < wz.size(); ++i) std::cout << (i ? "," : "") << wz[i];
    std::cout << "],\"work_units\":" << work_done << ",";
    std::cout << "\"elapsed_ms\":" << elapsed_ms;
    std::cout << "}\n";
    return 0;
}
