// Symplectic Pauli-weight minimum-weight search & verifiable orbit branch-and-bound.
// Zero floating-point arithmetic; emits deterministic integer JSON + optional SBNB1 proof stream.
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

struct ProofBuf {
    std::vector<uint8_t> data;
    inline void emit_u8(uint8_t b) { data.push_back(b); }
    inline void emit_uvar(uint64_t v) {
        while (v >= 0x80ULL) {
            data.push_back((uint8_t)((v & 0x7fULL) | 0x80ULL));
            v >>= 7;
        }
        data.push_back((uint8_t)v);
    }
};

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
    int css_sector = 0; // 0 = symp {1,2,3}, 1 = X {1}, 2 = Z {2}
    std::string proof_path;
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
    int css_sec = 0;
    if (in >> css_sec) inst.css_sector = css_sec;
    std::string pp;
    if (in >> pp) {
        if (pp != "-") inst.proof_path = pp;
    }
    return inst;
}

struct StabEchelon {
    std::vector<int> piv_cols;
    std::vector<BitVec> rows;
    size_t nw2 = 0;

    void init(const Instance &inst) {
        int n = inst.n;
        nw2 = (size_t)((2 * n + 63) / 64);
        int r = (int)inst.checks.size();
        std::vector<BitVec> M(r, BitVec(nw2));
        for (int i = 0; i < r; ++i) {
            for (int q : inst.checks[i].x) M[i].set(2 * q);
            for (int q : inst.checks[i].z) M[i].set(2 * q + 1);
        }
        piv_cols.clear();
        rows.clear();
        for (int col = 0; col < 2 * n; ++col) {
            int piv = -1;
            for (int row = (int)rows.size(); row < r; ++row) {
                if (M[row].get(col)) {
                    piv = row;
                    break;
                }
            }
            if (piv < 0) continue;
            std::swap(M[rows.size()], M[piv]);
            int pr = (int)rows.size();
            for (int row = 0; row < r; ++row) {
                if (row != pr && M[row].get(col)) M[row].xor_with(M[pr]);
            }
            piv_cols.push_back(col);
            rows.push_back(M[pr]);
        }
    }

    bool contains(const SplitPauli &sp, int n) const {
        BitVec v(nw2);
        for (size_t wi = 0; wi < sp.x.size(); ++wi) {
            uint64_t xw = sp.x[wi], zw = sp.z[wi];
            if (!xw && !zw) continue;
            for (int b = 0; b < 64; ++b) {
                int q = (int)(wi * 64 + b);
                if (q >= n) break;
                if ((xw >> b) & 1ULL) v.set(2 * q);
                if ((zw >> b) & 1ULL) v.set(2 * q + 1);
            }
        }
        for (size_t i = 0; i < piv_cols.size(); ++i) {
            if (v.get(piv_cols[i])) v.xor_with(rows[i]);
        }
        for (uint64_t w : v.w) {
            if (w) return false;
        }
        return true;
    }
};

static std::vector<SplitPauli> compute_centralizer(const Instance &inst) {
    int n = inst.n;
    size_t nwq = (size_t)((n + 63) / 64);
    int r = (int)inst.checks.size();

    if (inst.css_sector == 1 || inst.css_sector == 2) {
        size_t nw1 = nwq;
        std::vector<BitVec> M(r, BitVec(nw1));
        int act_rows = 0;
        for (int i = 0; i < r; ++i) {
            const auto &vec = (inst.css_sector == 1) ? inst.checks[i].z : inst.checks[i].x;
            if (vec.empty()) continue;
            for (int q : vec) M[act_rows].set(q);
            ++act_rows;
        }
        M.resize(act_rows);
        std::vector<int> pivots;
        std::vector<BitVec> rref;
        for (int col = 0; col < n; ++col) {
            int piv = -1;
            for (int row = (int)rref.size(); row < act_rows; ++row) {
                if (M[row].get(col)) {
                    piv = row;
                    break;
                }
            }
            if (piv < 0) continue;
            std::swap(M[rref.size()], M[piv]);
            int pr = (int)rref.size();
            for (int row = 0; row < act_rows; ++row) {
                if (row != pr && M[row].get(col)) M[row].xor_with(M[pr]);
            }
            pivots.push_back(col);
            rref.push_back(M[pr]);
        }
        std::vector<char> is_piv(n, 0);
        for (int p : pivots) is_piv[p] = 1;
        std::vector<SplitPauli> cent;
        for (int f = 0; f < n; ++f) {
            if (is_piv[f]) continue;
            SplitPauli sp(nwq);
            if (inst.css_sector == 1) sp.set_x(f);
            else sp.set_z(f);
            for (size_t i = 0; i < pivots.size(); ++i) {
                if (M[i].get(f)) {
                    if (inst.css_sector == 1) sp.set_x(pivots[i]);
                    else sp.set_z(pivots[i]);
                }
            }
            cent.push_back(sp);
        }
        return cent;
    }

    size_t nw2 = (size_t)((2 * n + 63) / 64);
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

static bool is_nontrivial(
    const SplitPauli &cand,
    const std::vector<SplitPauli> &logs,
    const StabEchelon &stab,
    int n
) {
    if (!logs.empty()) {
        for (const auto &l : logs) {
            if (cand.symp(l)) return true;
        }
        return false;
    }
    return !stab.contains(cand, n);
}

static void run_rand_ub(const Instance &inst, int &best_w, SplitPauli &best_wit, uint64_t &ops_done) {
    int n = inst.n;
    size_t nwq = (size_t)((n + 63) / 64);
    std::vector<SplitPauli> log_sp;
    for (const auto &l : inst.logicals) log_sp.push_back(to_split(l, nwq));
    StabEchelon stab;
    if (log_sp.empty()) stab.init(inst);

    std::vector<SplitPauli> cent = compute_centralizer(inst);
    int m = (int)cent.size();
    best_w = n + 1;
    best_wit = SplitPauli(nwq);
    for (const auto &l : log_sp) {
        if (inst.css_sector == 1 && std::any_of(l.z.begin(), l.z.end(), [](uint64_t v) { return v != 0; })) continue;
        if (inst.css_sector == 2 && std::any_of(l.x.begin(), l.x.end(), [](uint64_t v) { return v != 0; })) continue;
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
                int kinds[2];
                int nk = 0;
                if (inst.css_sector == 1) {
                    kinds[nk++] = 0;
                } else if (inst.css_sector == 2) {
                    kinds[nk++] = 1;
                } else {
                    kinds[0] = 0;
                    kinds[1] = 1;
                    nk = 2;
                    if (rng() & 1ULL) std::swap(kinds[0], kinds[1]);
                }
                for (int t = 0; t < nk && cur_row < m; ++t) {
                    int bit_kind = kinds[t];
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
                    if (w < local_best && is_nontrivial(work[r], log_sp, stab, n)) {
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
                    if (w > 0 && w < local_best && is_nontrivial(comb, log_sp, stab, n)) {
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
    bool emit_proof = !inst.proof_path.empty();

    std::vector<uint8_t> allowed_pts;
    if (inst.css_sector == 1) allowed_pts = {1};
    else if (inst.css_sector == 2) allowed_pts = {2};
    else allowed_pts = {1, 2, 3};

    struct QAdj { int c; uint8_t mask; };
    std::vector<std::vector<QAdj>> q_adj(n);
    std::vector<std::vector<int>> c_qubits(r);
    for (int c = 0; c < r; ++c) {
        std::vector<uint8_t> cmask(n, 0);
        for (int q : inst.checks[c].z) cmask[q] |= 1;
        for (int q : inst.checks[c].x) cmask[q] |= 2;
        for (int q = 0; q < n; ++q) {
            if (!cmask[q]) continue;
            bool any_flip = false;
            for (uint8_t pt : allowed_pts) {
                if (__builtin_popcount((unsigned)(pt & cmask[q])) & 1) {
                    any_flip = true;
                    break;
                }
            }
            if (any_flip) {
                q_adj[q].push_back({c, cmask[q]});
                c_qubits[c].push_back(q);
            }
        }
    }

    std::vector<SplitPauli> log_sp;
    for (const auto &l : inst.logicals) log_sp.push_back(to_split(l, nwq));
    StabEchelon stab;
    if (log_sp.empty()) stab.init(inst);

    std::atomic<int> best_w_atom{inst.w_max + 1};
    std::atomic<bool> found_any{false};
    best_wit = SplitPauli(nwq);
    std::mutex mtx;
    std::atomic<size_t> next_root{0};
    std::atomic<uint64_t> tot_nodes{0};
    std::vector<ProofBuf> root_bufs(inst.roots.size());
    std::vector<char> root_ok_flags(inst.roots.size(), 0);

    auto worker = [&]() {
        while (true) {
            size_t ridx = next_root.fetch_add(1);
            if (ridx >= inst.roots.size()) break;
            if (emit_proof && found_any.load(std::memory_order_relaxed)) break;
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

            std::vector<int> stamp_q(n, 0);
            int stamp_val = 0;
            std::vector<int> q_unsat_deg(n, 0);
            std::vector<int> touched_q;
            std::vector<int> sub_deg(n, 0);
            std::vector<int> touched_sub;

            uint64_t local_nodes = 0;
            SplitPauli cur_sp(nwq);
            ProofBuf &pbuf = root_bufs[ridx];

            auto toggle_q = [&](int q, uint8_t ptype) {
                for (const auto &qa : q_adj[q]) {
                    if (__builtin_popcount((unsigned)(ptype & qa.mask)) & 1) chk_unsat[qa.c] ^= 1;
                }
                if (ptype & 1) cur_sp.x[q >> 6] ^= (1ULL << (q & 63));
                if (ptype & 2) cur_sp.z[q >> 6] ^= (1ULL << (q & 63));
            };

            auto dfs = [&](auto &self, int w_cur) -> bool {
                ++local_nodes;
                int lim = emit_proof ? inst.w_max : (best_w_atom.load(std::memory_order_relaxed) - 1);
                if (w_cur > lim) {
                    if (emit_proof) pbuf.emit_u8(0x01);
                    return true;
                }

                int unsat_cnt = 0;
                int dead_c = -1;
                int unit_c = -1;
                int min_c = -1;
                int min_rem = n + 1;
                std::vector<int> unsat_list;
                unsat_list.reserve(32);

                for (int c = 0; c < r; ++c) {
                    if (chk_unsat[c]) {
                        ++unsat_cnt;
                        unsat_list.push_back(c);
                        if (chk_rem[c] == 0) {
                            dead_c = c;
                            break;
                        }
                        if (chk_rem[c] < min_rem) {
                            min_rem = chk_rem[c];
                            min_c = c;
                        }
                        if (chk_rem[c] == 1 && unit_c < 0) unit_c = c;
                    }
                }
                if (dead_c >= 0) {
                    if (emit_proof) {
                        pbuf.emit_u8(0x02);
                        pbuf.emit_uvar((uint64_t)dead_c);
                    }
                    return true;
                }

                if (unsat_cnt == 0) {
                    if (w_cur >= 1) {
                        if (is_nontrivial(cur_sp, log_sp, stab, n)) {
                            found_any.store(true);
                            std::lock_guard<std::mutex> lk(mtx);
                            if (w_cur < best_w_atom.load()) {
                                best_w_atom.store(w_cur);
                                best_wit = cur_sp;
                            }
                            return false;
                        }
                        if (emit_proof) pbuf.emit_u8(0x05);
                        return true;
                    }
                }

                // Weight limit reached with >=1 unsatisfied check
                if (w_cur == lim && unsat_cnt > 0) {
                    if (emit_proof) {
                        pbuf.emit_u8(0x03);
                        pbuf.emit_uvar(1ULL);
                        pbuf.emit_uvar((uint64_t)unsat_list[0]);
                    }
                    return true;
                }

                // Greedy disjoint MIS over sorted-by-size unsatisfied checks
                std::vector<int> sorted_rem = unsat_list;
                std::sort(sorted_rem.begin(), sorted_rem.end(), [&](int a, int b) {
                    if (chk_rem[a] != chk_rem[b]) return chk_rem[a] < chk_rem[b];
                    return a < b;
                });
                ++stamp_val;
                if (stamp_val > 1000000000) {
                    std::fill(stamp_q.begin(), stamp_q.end(), 0);
                    stamp_val = 1;
                }
                std::vector<int> disj;
                disj.reserve(sorted_rem.size());
                for (int c : sorted_rem) {
                    bool overlap = false;
                    for (int q : c_qubits[c]) {
                        if (!fixed_zero[q] && assign[q] == 0 && stamp_q[q] == stamp_val) {
                            overlap = true;
                            break;
                        }
                    }
                    if (!overlap) {
                        disj.push_back(c);
                        for (int q : c_qubits[c]) {
                            if (!fixed_zero[q] && assign[q] == 0) stamp_q[q] = stamp_val;
                        }
                    }
                }
                if (w_cur + (int)disj.size() > lim) {
                    if (emit_proof) {
                        pbuf.emit_u8(0x03);
                        pbuf.emit_uvar((uint64_t)disj.size());
                        for (int c : disj) pbuf.emit_uvar((uint64_t)c);
                    }
                    return true;
                }

                // Compute free-qubit unsat degrees for degree packing & branching heuristic
                touched_q.clear();
                int d_max = 0;
                for (int c : unsat_list) {
                    for (int q : c_qubits[c]) {
                        if (!fixed_zero[q] && assign[q] == 0) {
                            if (q_unsat_deg[q] == 0) touched_q.push_back(q);
                            int nd = ++q_unsat_deg[q];
                            if (nd > d_max) d_max = nd;
                        }
                    }
                }
                int pack_lb = (d_max > 0) ? (((int)unsat_list.size() + d_max - 1) / d_max) : 1;
                if (w_cur + pack_lb > lim) {
                    for (int q : touched_q) q_unsat_deg[q] = 0;
                    if (emit_proof) {
                        pbuf.emit_u8(0x04);
                        pbuf.emit_uvar((uint64_t)unsat_list.size());
                        for (int c : unsat_list) pbuf.emit_uvar((uint64_t)c);
                    }
                    return true;
                }

                // Also try greedy <=2-degree check packing subset
                if (d_max >= 3) {
                    std::vector<int> deg2_checks;
                    touched_sub.clear();
                    for (int c : sorted_rem) {
                        bool ok_add = true;
                        for (int q : c_qubits[c]) {
                            if (!fixed_zero[q] && assign[q] == 0 && sub_deg[q] >= 2) {
                                ok_add = false;
                                break;
                            }
                        }
                        if (ok_add) {
                            deg2_checks.push_back(c);
                            for (int q : c_qubits[c]) {
                                if (!fixed_zero[q] && assign[q] == 0) {
                                    if (sub_deg[q] == 0) touched_sub.push_back(q);
                                    ++sub_deg[q];
                                }
                            }
                        }
                    }
                    for (int q : touched_sub) sub_deg[q] = 0;
                    if (w_cur + (((int)deg2_checks.size() + 1) / 2) > lim) {
                        std::sort(deg2_checks.begin(), deg2_checks.end());
                        for (int q : touched_q) q_unsat_deg[q] = 0;
                        if (emit_proof) {
                            pbuf.emit_u8(0x04);
                            pbuf.emit_uvar((uint64_t)deg2_checks.size());
                            for (int c : deg2_checks) pbuf.emit_uvar((uint64_t)c);
                        }
                        return true;
                    }
                }

                // 1-qubit horizon exact exhaustion when w_cur == lim - 1
                if (w_cur == lim - 1 && unsat_cnt > 0) {
                    bool found_sol_1 = false;
                    for (int q : c_qubits[min_c]) {
                        if (fixed_zero[q] || assign[q] != 0) continue;
                        if (q_unsat_deg[q] != unsat_cnt) continue;
                        for (uint8_t pt : allowed_pts) {
                            int match_cnt = 0;
                            bool broke_sat = false;
                            for (const auto &qa : q_adj[q]) {
                                if (__builtin_popcount((unsigned)(pt & qa.mask)) & 1) {
                                    if (chk_unsat[qa.c]) ++match_cnt;
                                    else {
                                        broke_sat = true;
                                        break;
                                    }
                                }
                            }
                            if (!broke_sat && match_cnt == unsat_cnt) {
                                toggle_q(q, pt);
                                bool nt_flag = is_nontrivial(cur_sp, log_sp, stab, n);
                                if (nt_flag) {
                                    found_any.store(true);
                                    std::lock_guard<std::mutex> lk(mtx);
                                    if (lim < best_w_atom.load()) {
                                        best_w_atom.store(lim);
                                        best_wit = cur_sp;
                                    }
                                    toggle_q(q, pt);
                                    found_sol_1 = true;
                                    break;
                                }
                                toggle_q(q, pt);
                            }
                        }
                        if (found_sol_1) break;
                    }
                    for (int q : touched_q) q_unsat_deg[q] = 0;
                    if (found_sol_1) return false;
                    if (emit_proof) pbuf.emit_u8(0x06);
                    return true;
                }

                // Pick branch qubit BEFORE resetting q_unsat_deg!
                int chosen_branch_q = -1;
                if (unit_c < 0) {
                    int best_deg = -1;
                    for (int q : c_qubits[min_c]) {
                        if (!fixed_zero[q] && assign[q] == 0) {
                            if (q_unsat_deg[q] > best_deg) {
                                best_deg = q_unsat_deg[q];
                                chosen_branch_q = q;
                            }
                        }
                    }
                }
                for (int q : touched_q) q_unsat_deg[q] = 0;

                if (unit_c >= 0) {
                    int branch_q = -1;
                    uint8_t c_mask = 0;
                    for (int q : c_qubits[unit_c]) {
                        if (!fixed_zero[q] && assign[q] == 0) {
                            branch_q = q;
                            break;
                        }
                    }
                    for (const auto &qa : q_adj[branch_q]) {
                        if (qa.c == unit_c) {
                            c_mask = qa.mask;
                            break;
                        }
                    }
                    if (emit_proof) {
                        pbuf.emit_u8(0x10);
                        pbuf.emit_uvar((uint64_t)unit_c);
                        pbuf.emit_uvar((uint64_t)branch_q);
                    }
                    fixed_zero[branch_q] = 1;
                    for (const auto &qa : q_adj[branch_q]) chk_rem[qa.c] -= 1;
                    bool ok_u = true;
                    for (uint8_t pt : allowed_pts) {
                        if ((__builtin_popcount((unsigned)(pt & c_mask)) & 1) == 0) continue;
                        assign[branch_q] = pt;
                        toggle_q(branch_q, pt);
                        ok_u = self(self, w_cur + 1);
                        toggle_q(branch_q, pt);
                        assign[branch_q] = 0;
                        if (!ok_u) break;
                    }
                    for (const auto &qa : q_adj[branch_q]) chk_rem[qa.c] += 1;
                    fixed_zero[branch_q] = 0;
                    return ok_u;
                }

                // General branch on chosen_branch_q
                int branch_q = chosen_branch_q;
                if (emit_proof) {
                    pbuf.emit_u8(0x11);
                    pbuf.emit_uvar((uint64_t)branch_q);
                }
                fixed_zero[branch_q] = 1;
                for (const auto &qa : q_adj[branch_q]) chk_rem[qa.c] -= 1;
                bool ok_b = true;
                for (uint8_t pt : allowed_pts) {
                    assign[branch_q] = pt;
                    toggle_q(branch_q, pt);
                    ok_b = self(self, w_cur + 1);
                    toggle_q(branch_q, pt);
                    assign[branch_q] = 0;
                    if (!ok_b) break;
                }
                if (ok_b) {
                    ok_b = self(self, w_cur);
                }
                for (const auto &qa : q_adj[branch_q]) chk_rem[qa.c] += 1;
                fixed_zero[branch_q] = 0;
                return ok_b;
            };

            if (emit_proof) {
                pbuf.data.clear();
                const char hdr[6] = {'S', 'B', 'N', 'B', '1', '\n'};
                pbuf.data.insert(pbuf.data.end(), hdr, hdr + 6);
                pbuf.emit_uvar((uint64_t)n);
                pbuf.emit_uvar((uint64_t)inst.w_max);
                pbuf.emit_uvar((uint64_t)inst.css_sector);
                pbuf.emit_uvar((uint64_t)rq);
            }
            fixed_zero[rq] = 1;
            for (const auto &qa : q_adj[rq]) chk_rem[qa.c] -= 1;
            bool ok_root = true;
            for (uint8_t pt : allowed_pts) {
                assign[rq] = pt;
                toggle_q(rq, pt);
                if (!dfs(dfs, 1)) {
                    ok_root = false;
                    toggle_q(rq, pt);
                    assign[rq] = 0;
                    break;
                }
                toggle_q(rq, pt);
                assign[rq] = 0;
            }
            root_ok_flags[ridx] = ok_root ? 1 : 0;
            tot_nodes.fetch_add(local_nodes);
        }
    };

    int nt = std::max(1, inst.num_threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < nt; ++t) pool.emplace_back(worker);
    for (auto &th : pool) th.join();
    best_w = best_w_atom.load();
    nodes_done = tot_nodes.load();

    if (emit_proof && best_w > inst.w_max) {
        std::ofstream pf(inst.proof_path, std::ios::binary);
        if (!pf) throw std::runtime_error("cannot write proof_path");
        auto write_uvar = [&](uint64_t v) {
            while (v >= 0x80ULL) {
                uint8_t b = (uint8_t)((v & 0x7fULL) | 0x80ULL);
                pf.write((const char *)&b, 1);
                v >>= 7;
            }
            uint8_t b = (uint8_t)v;
            pf.write((const char *)&b, 1);
        };
        const char fhdr[6] = {'B', 'N', 'N', 'P', '1', '\n'};
        pf.write(fhdr, 6);
        write_uvar((uint64_t)inst.roots.size());
        for (size_t i = 0; i < inst.roots.size(); ++i) {
            if (!root_ok_flags[i]) throw std::runtime_error("root incomplete during emit_proof");
            write_uvar((uint64_t)inst.roots[i]);
            write_uvar((uint64_t)root_bufs[i].data.size());
            if (!root_bufs[i].data.empty()) {
                pf.write((const char *)root_bufs[i].data.data(), (std::streamsize)root_bufs[i].data.size());
            }
        }
    }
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
    std::cout << "\"css_sector\":" << inst.css_sector << ",";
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
