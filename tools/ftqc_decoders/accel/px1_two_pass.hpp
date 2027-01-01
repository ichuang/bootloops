// Included after the stock decoder's primitives, inside its private namespace.
// The split mirrors css_sector_split.py. Keep the original mechanism order:
// it fixes the grouping order, product rounding, and the PX1 correction IDs.
// Flat CSR + open-addressing hash tables preserve exact column and mechanism
// order while eliminating millions of per-record heap allocations (DS1 A1 / EQ-1).
struct LinkedSector {
    int n_det = 0;
    int n_obs = 0;
    int n_obs_words = 1;
    size_t n_cols = 0;
    std::vector<int> local;
    std::vector<size_t> det_ptr;      // size n_cols + 1
    std::vector<int> dets;            // flat sorted local det indices
    std::vector<uint64_t> labels;     // size n_cols * n_obs_words
    std::vector<size_t> orig_ptr;     // size n_cols + 1
    std::vector<size_t> origs;        // flat original mech indices (ascending)

    inline size_t col_count() const { return n_cols; }
    inline const int *col_dets_data(size_t c) const { return dets.data() + det_ptr[c]; }
    inline size_t col_dets_size(size_t c) const { return det_ptr[c + 1] - det_ptr[c]; }
    inline const uint64_t *col_label_data(size_t c) const {
        return labels.data() + c * static_cast<size_t>(n_obs_words);
    }
    inline const size_t *col_orig_data(size_t c) const { return origs.data() + orig_ptr[c]; }
    inline size_t col_orig_size(size_t c) const { return orig_ptr[c + 1] - orig_ptr[c]; }
};

using LabelWords = std::vector<uint64_t>;

inline bool label_nonzero(const LabelWords &label) {
    return std::any_of(label.begin(), label.end(), [](uint64_t w) { return w != 0; });
}

inline bool label_nonzero_ptr(const uint64_t *label, int now) {
    for (int w = 0; w < now; ++w) if (label[w] != 0) return true;
    return false;
}

inline uint64_t hash_dets_and_obs(const int *dets, size_t dlen, const uint64_t *obs, int now) {
    uint64_t h = hash_ints(dets, dlen);
    for (int w = 0; w < now; ++w) {
        h ^= splitmix64(obs[w] + 0x9e3779b97f4a7c15ULL * static_cast<uint64_t>(w + 1));
        h = (h << 13) | (h >> 51);
        h *= 0xbf58476d1ce4e5b9ULL;
    }
    return h;
}

// Flat open-addressing map: sorted det slice -> linked list of unique obs labels.
// Stores det slices as offsets into RawMechStore::dets (zero copy).
class FlatSigTable {
    struct DetNode {
        size_t det_off;
        uint32_t det_len;
        uint32_t hash32;
        int32_t label_head;
    };
    const int *raw_dets_ = nullptr;
    int now_ = 1;
    std::vector<DetNode> nodes_;
    std::vector<uint64_t> label_pool_;
    std::vector<int32_t> label_next_;
    std::vector<uint32_t> table_; // 0 = empty, else node_idx + 1

    void rehash(size_t new_cap) {
        std::vector<uint32_t> nt(new_cap, 0);
        const size_t mask = new_cap - 1;
        for (uint32_t v : table_) {
            if (v == 0) continue;
            const uint32_t h32 = nodes_[v - 1].hash32;
            size_t pos = static_cast<size_t>(h32) & mask;
            while (nt[pos] != 0) pos = (pos + 1) & mask;
            nt[pos] = v;
        }
        table_.swap(nt);
    }

    inline bool eq_dets(const DetNode &nd, const int *d, size_t len) const {
        if (nd.det_len != len) return false;
        return len == 0 || std::memcmp(raw_dets_ + nd.det_off, d, len * sizeof(int)) == 0;
    }

    inline bool eq_obs(int32_t lidx, const uint64_t *obs) const {
        const uint64_t *p = label_pool_.data() + static_cast<size_t>(lidx) * static_cast<size_t>(now_);
        return std::memcmp(p, obs, static_cast<size_t>(now_) * sizeof(uint64_t)) == 0;
    }

public:
    FlatSigTable(const int *raw_dets, int now, size_t est_mechs)
        : raw_dets_(raw_dets), now_(now) {
        size_t cap = 1024;
        const size_t want = std::max<size_t>(1024, est_mechs * 2);
        while (cap < want) cap <<= 1;
        table_.assign(cap, 0);
        nodes_.reserve(est_mechs / 2 + 64);
        label_pool_.reserve((est_mechs / 2 + 64) * static_cast<size_t>(now_));
        label_next_.reserve(est_mechs / 2 + 64);
    }

    void insert(size_t det_off, size_t det_len, const uint64_t *obs) {
        if (det_len == 0) return;
        if ((nodes_.size() + 1) * 10 >= table_.size() * 6) rehash(table_.size() << 1);
        const int *d = raw_dets_ + det_off;
        const uint64_t h64 = hash_ints(d, det_len);
        const uint32_t h32 = static_cast<uint32_t>(h64 ^ (h64 >> 32));
        const size_t mask = table_.size() - 1;
        size_t pos = static_cast<size_t>(h32) & mask;
        int32_t nidx = -1;
        while (true) {
            const uint32_t v = table_[pos];
            if (v == 0) {
                nidx = static_cast<int32_t>(nodes_.size());
                nodes_.push_back({det_off, static_cast<uint32_t>(det_len), h32, -1});
                table_[pos] = static_cast<uint32_t>(nidx + 1);
                break;
            }
            const DetNode &nd = nodes_[v - 1];
            if (nd.hash32 == h32 && eq_dets(nd, d, det_len)) {
                nidx = static_cast<int32_t>(v - 1);
                break;
            }
            pos = (pos + 1) & mask;
        }
        DetNode &nd = nodes_[nidx];
        for (int32_t cur = nd.label_head; cur >= 0; cur = label_next_[cur]) {
            if (eq_obs(cur, obs)) return;
        }
        const int32_t lidx = static_cast<int32_t>(label_next_.size());
        label_next_.push_back(nd.label_head);
        label_pool_.insert(label_pool_.end(), obs, obs + now_);
        nd.label_head = lidx;
    }

    int32_t find_det(const int *d, size_t len) const {
        if (table_.empty() || len == 0) return -1;
        const uint64_t h64 = hash_ints(d, len);
        const uint32_t h32 = static_cast<uint32_t>(h64 ^ (h64 >> 32));
        const size_t mask = table_.size() - 1;
        size_t pos = static_cast<size_t>(h32) & mask;
        while (true) {
            const uint32_t v = table_[pos];
            if (v == 0) return -1;
            const DetNode &nd = nodes_[v - 1];
            if (nd.hash32 == h32 && eq_dets(nd, d, len)) return static_cast<int32_t>(v - 1);
            pos = (pos + 1) & mask;
        }
    }

    bool has_label(int32_t nidx, const uint64_t *obs) const {
        for (int32_t cur = nodes_[nidx].label_head; cur >= 0; cur = label_next_[cur]) {
            if (eq_obs(cur, obs)) return true;
        }
        return false;
    }

    bool contains(const int *d, size_t len, const uint64_t *obs) const {
        const int32_t nidx = find_det(d, len);
        return nidx >= 0 && has_label(nidx, obs);
    }

    int32_t label_head(int32_t nidx) const { return nodes_[nidx].label_head; }
    int32_t label_next(int32_t lidx) const { return label_next_[lidx]; }
    const uint64_t *label_ptr(int32_t lidx) const {
        return label_pool_.data() + static_cast<size_t>(lidx) * static_cast<size_t>(now_);
    }
};

// Flat open-addressing map for (local_dets, label) -> first-seen column id in LinkedSector.
class FlatColIndex {
    struct Slot {
        uint32_t id_plus1 = 0;
        uint32_t hash32 = 0;
    };
    LinkedSector &sec_;
    std::vector<Slot> table_;

    void rehash(size_t new_cap) {
        std::vector<Slot> nt(new_cap, Slot{});
        const size_t mask = new_cap - 1;
        for (const auto &s : table_) {
            if (s.id_plus1 == 0) continue;
            size_t pos = static_cast<size_t>(s.hash32) & mask;
            while (nt[pos].id_plus1 != 0) pos = (pos + 1) & mask;
            nt[pos] = s;
        }
        table_.swap(nt);
    }

    inline bool eq_col(size_t cid, const int *d, size_t dlen, const uint64_t *obs) const {
        if (sec_.col_dets_size(cid) != dlen) return false;
        if (dlen > 0 && std::memcmp(sec_.col_dets_data(cid), d, dlen * sizeof(int)) != 0) return false;
        return std::memcmp(sec_.col_label_data(cid), obs,
                           static_cast<size_t>(sec_.n_obs_words) * sizeof(uint64_t)) == 0;
    }

public:
    FlatColIndex(LinkedSector &sec, size_t est_cols) : sec_(sec) {
        size_t cap = 1024;
        const size_t want = std::max<size_t>(1024, est_cols * 2);
        while (cap < want) cap <<= 1;
        table_.assign(cap, Slot{});
    }

    size_t upsert(const int *d, size_t dlen, const uint64_t *obs) {
        if ((sec_.n_cols + 1) * 10 >= table_.size() * 6) rehash(table_.size() << 1);
        const uint64_t h64 = hash_dets_and_obs(d, dlen, obs, sec_.n_obs_words);
        const uint32_t h32 = static_cast<uint32_t>(h64 ^ (h64 >> 32));
        const size_t mask = table_.size() - 1;
        size_t pos = static_cast<size_t>(h32) & mask;
        while (true) {
            Slot &s = table_[pos];
            if (s.id_plus1 == 0) {
                const size_t cid = sec_.n_cols++;
                sec_.dets.insert(sec_.dets.end(), d, d + dlen);
                sec_.det_ptr.push_back(sec_.dets.size());
                sec_.labels.insert(sec_.labels.end(), obs, obs + sec_.n_obs_words);
                s.id_plus1 = static_cast<uint32_t>(cid + 1);
                s.hash32 = h32;
                return cid;
            }
            if (s.hash32 == h32) {
                const size_t cid = static_cast<size_t>(s.id_plus1 - 1);
                if (eq_col(cid, d, dlen, obs)) return cid;
            }
            pos = (pos + 1) & mask;
        }
    }
};

inline bool decomposable_flat(const int *dets, size_t dlen, const uint64_t *obs, int now,
                              const FlatSigTable &sigs, std::vector<uint64_t> &xored_heap) {
    const int limit = (1 << (dlen - 1)) - 1;
    int a[6], b[6];
    uint64_t xored_stack[8];
    uint64_t *xored = now <= 8 ? xored_stack : (xored_heap.resize(static_cast<size_t>(now)), xored_heap.data());
    for (int mask = 0; mask < limit; ++mask) {
        size_t na = 1, nb = 0;
        a[0] = dets[0];
        for (size_t k = 1; k < dlen; ++k) {
            if ((mask >> (k - 1)) & 1) a[na++] = dets[k];
            else b[nb++] = dets[k];
        }
        const int32_t ia = sigs.find_det(a, na);
        if (ia < 0) continue;
        const int32_t ib = sigs.find_det(b, nb);
        if (ib < 0) continue;
        for (int32_t cur = sigs.label_head(ia); cur >= 0; cur = sigs.label_next(cur)) {
            const uint64_t *la = sigs.label_ptr(cur);
            for (int w = 0; w < now; ++w) xored[w] = la[w] ^ obs[w];
            if (sigs.has_label(ib, xored)) return true;
        }
    }
    return false;
}

class TwoPassSectorError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

inline RawMechStore pack_raw_mech_store(const std::vector<RawMechRec> &raw, int nd, int no) {
    RawMechStore store;
    store.n_det = nd;
    store.n_obs = no;
    store.n_obs_words = std::max(1, (no + 63) / 64);
    store.n_mechs = raw.size();
    store.probs.reserve(raw.size());
    store.det_ptr.reserve(raw.size() + 1);
    store.det_ptr.push_back(0);
    size_t total_dets = 0;
    for (const auto &m : raw) total_dets += m.dets.size();
    store.dets.reserve(total_dets);
    store.obs_words.reserve(raw.size() * static_cast<size_t>(store.n_obs_words));
    for (const auto &m : raw) {
        store.probs.push_back(m.p);
        store.dets.insert(store.dets.end(), m.dets.begin(), m.dets.end());
        store.det_ptr.push_back(store.dets.size());
        for (int w = 0; w < store.n_obs_words; ++w) {
            store.obs_words.push_back(w < static_cast<int>(m.obs_dec.size()) ? m.obs_dec[w] : 0ULL);
        }
    }
    return store;
}

inline std::pair<LinkedSector, LinkedSector> split_two_pass(
    const RawMechStore &raw, int nd, int no) {
    const int now = std::max(1, (no + 63) / 64);
    const size_t nm = raw.n_mechs;
    FlatSigTable sigs(raw.dets.data(), now, nm);
    for (size_t i = 0; i < nm; ++i) {
        const size_t beg = raw.det_ptr[i], end = raw.det_ptr[i + 1];
        if (end > beg) sigs.insert(beg, end - beg, raw.obs_words.data() + i * static_cast<size_t>(now));
    }

    std::vector<int> parent(nd), rank(nd);
    std::iota(parent.begin(), parent.end(), 0);
    auto root = [&](int d) {
        while (d != parent[d]) { parent[d] = parent[parent[d]]; d = parent[d]; }
        return d;
    };
    auto join = [&](int a, int b) {
        a = root(a); b = root(b);
        if (a == b) return;
        if (rank[a] < rank[b]) std::swap(a, b);
        parent[b] = a;
        if (rank[a] == rank[b]) ++rank[a];
    };
    std::vector<uint64_t> xored_heap;
    for (size_t i = 0; i < nm; ++i) {
        const size_t beg = raw.det_ptr[i], end = raw.det_ptr[i + 1];
        const size_t dlen = end - beg;
        if (dlen < 2 || dlen > 6) continue;
        const int *ds = raw.dets.data() + beg;
        const uint64_t *obs = raw.obs_words.data() + i * static_cast<size_t>(now);
        if (decomposable_flat(ds, dlen, obs, now, sigs, xored_heap)) continue;
        const int d0 = ds[0];
        for (size_t k = 1; k < dlen; ++k) join(d0, ds[k]);
    }

    std::vector<int> sizes(nd), assignment(nd, -2);
    for (int d = 0; d < nd; ++d) ++sizes[root(d)];
    std::set<int> big, obs_big;
    for (int d = 0; d < nd; ++d) if (sizes[d] > 1) big.insert(d);
    auto common_root_ptr = [&](const int *ds, size_t dlen) {
        if (dlen == 0) return -1;
        const int r = root(ds[0]);
        for (size_t k = 1; k < dlen; ++k) if (root(ds[k]) != r) return -1;
        return r;
    };
    if (big.size() >= 2 && std::count(sizes.begin(), sizes.end(), 1)) {
        for (size_t i = 0; i < nm; ++i) {
            const size_t beg = raw.det_ptr[i], end = raw.det_ptr[i + 1];
            const int r = common_root_ptr(raw.dets.data() + beg, end - beg);
            if (big.count(r) && label_nonzero_ptr(raw.obs_words.data() + i * static_cast<size_t>(now), now))
                obs_big.insert(r);
        }
        std::vector<int> nonobs;
        for (int r : big) if (!obs_big.count(r)) nonobs.push_back(r);
        std::vector<int> rest;
        for (int pass = 0; pass < 2; ++pass) {
            for (size_t i = 0; i < nm; ++i) {
                const size_t beg = raw.det_ptr[i], end = raw.det_ptr[i + 1];
                if (end - beg < 2) continue;
                const uint64_t *obs = raw.obs_words.data() + i * static_cast<size_t>(now);
                if (pass && (nonobs.size() != 1 || !label_nonzero_ptr(obs, now))) continue;
                int singleton = -1;
                rest.clear();
                for (size_t k = beg; k < end; ++k) {
                    const int d = raw.dets[k];
                    if (sizes[root(d)] == 1 && (!pass || assignment[d] == -2)) {
                        if (singleton >= 0) { singleton = -1; break; }
                        singleton = d;
                    } else rest.push_back(d);
                }
                if (singleton < 0) continue;
                const int r = common_root_ptr(rest.data(), rest.size());
                if (!big.count(r)) continue;
                const int32_t idx = sigs.find_det(rest.data(), rest.size());
                if (!pass && idx < 0) {
                    int &old = assignment[singleton];
                    old = (old == -2 || old == r) ? r : -1;
                } else if (pass && obs_big.count(r) && idx >= 0 && sigs.has_label(idx, obs))
                    assignment[singleton] = nonobs[0];
            }
        }
        bool changed;
        do {
            changed = false;
            for (size_t i = 0; i < nm; ++i) {
                const size_t beg = raw.det_ptr[i], end = raw.det_ptr[i + 1];
                if (end - beg != 2 || label_nonzero_ptr(raw.obs_words.data() + i * static_cast<size_t>(now), now)) continue;
                const int a = raw.dets[beg], b = raw.dets[beg + 1];
                if (sizes[root(a)] != 1 || sizes[root(b)] != 1) continue;
                if (assignment[a] >= 0 && assignment[b] == -2) { assignment[b] = assignment[a]; changed = true; }
                else if (assignment[b] >= 0 && assignment[a] == -2) { assignment[a] = assignment[b]; changed = true; }
            }
        } while (changed);
        std::map<int, std::set<int>> remaining;
        for (size_t i = 0; i < nm; ++i) {
            const size_t beg = raw.det_ptr[i], end = raw.det_ptr[i + 1];
            if (end - beg < 2 || label_nonzero_ptr(raw.obs_words.data() + i * static_cast<size_t>(now), now)) continue;
            for (size_t k = beg; k < end; ++k) {
                const int d = raw.dets[k];
                if (sizes[root(d)] == 1 && assignment[d] == -2) {
                    rest.clear();
                    for (size_t j = beg; j < end; ++j) if (raw.dets[j] != d) rest.push_back(raw.dets[j]);
                    const int r = common_root_ptr(rest.data(), rest.size());
                    if (big.count(r)) remaining[d].insert(r);
                }
            }
        }
        for (const auto &p : remaining) if (p.second.size() == 1) assignment[p.first] = *p.second.begin();
        for (int d = 0; d < nd; ++d) if (assignment[d] >= 0) join(d, assignment[d]);
    }

    std::set<int> components, owners;
    for (int d = 0; d < nd; ++d) components.insert(root(d));
    for (size_t i = 0; i < nm; ++i) {
        const uint64_t *obs = raw.obs_words.data() + i * static_cast<size_t>(now);
        if (!label_nonzero_ptr(obs, now)) continue;
        const size_t beg = raw.det_ptr[i], end = raw.det_ptr[i + 1];
        if (beg == end) throw TwoPassSectorError("two-pass observable without detectors");
        const int r = common_root_ptr(raw.dets.data() + beg, end - beg);
        if (r >= 0) owners.insert(r);
    }
    if (components.size() != 2 || owners.size() != 1)
        throw TwoPassSectorError("two-pass requires two CSS components and one observable-bearing component");
    const int owner = *owners.begin();

    LinkedSector target, helper;
    target.n_obs = no; target.n_obs_words = now; target.det_ptr.push_back(0);
    helper.n_obs = 1;  helper.n_obs_words = 1;   helper.det_ptr.push_back(0);
    target.local.assign(nd, -1); helper.local.assign(nd, -1);
    for (int d = 0; d < nd; ++d) {
        auto &sector = root(d) == owner ? target : helper;
        sector.local[d] = sector.n_det++;
    }

    std::vector<int32_t> mech_tcol(nm, -1), mech_hcol(nm, -1);
    const std::vector<uint64_t> zero_obs(static_cast<size_t>(now), 0ULL);
    const uint64_t zero1 = 0ULL;
    size_t t_orig_total = 0, h_orig_total = 0;
    {
        FlatColIndex tg(target, std::max<size_t>(1024, nm / 4));
        FlatColIndex hg(helper, std::max<size_t>(1024, nm / 4));
        std::vector<int> a, b, la, lb;
        a.reserve(32); b.reserve(32); la.reserve(32); lb.reserve(32);
        for (size_t i = 0; i < nm; ++i) {
            const size_t beg = raw.det_ptr[i], end = raw.det_ptr[i + 1];
            const uint64_t *obs = raw.obs_words.data() + i * static_cast<size_t>(now);
            a.clear(); b.clear(); la.clear(); lb.clear();
            for (size_t k = beg; k < end; ++k) {
                const int d = raw.dets[k];
                const int tl = target.local[d];
                if (tl >= 0) { a.push_back(d); la.push_back(tl); }
                else { b.push_back(d); lb.push_back(helper.local[d]); }
            }
            if (!a.empty() && !b.empty()) {
                if (!sigs.contains(a.data(), a.size(), obs) ||
                    !sigs.contains(b.data(), b.size(), zero_obs.data()))
                    throw TwoPassSectorError("two-pass mixed mechanism lacks pure CSS lifts");
            }
            if (a.empty() && label_nonzero_ptr(obs, now))
                throw TwoPassSectorError("two-pass label lacks target");
            if (!la.empty()) {
                mech_tcol[i] = static_cast<int32_t>(tg.upsert(la.data(), la.size(), obs));
                ++t_orig_total;
            }
            if (!lb.empty()) {
                mech_hcol[i] = static_cast<int32_t>(hg.upsert(lb.data(), lb.size(), &zero1));
                ++h_orig_total;
            }
        }
    } // FlatColIndex tg, hg freed here before allocating origs!

    // Two-pass counting CSR scatter preserves exact ascending original mechanism order.
    auto build_orig_csr = [&](LinkedSector &sec, const std::vector<int32_t> &mcol, size_t total) {
        sec.orig_ptr.assign(sec.n_cols + 1, 0);
        for (size_t i = 0; i < nm; ++i) {
            const int32_t c = mcol[i];
            if (c >= 0) ++sec.orig_ptr[static_cast<size_t>(c) + 1];
        }
        for (size_t c = 0; c < sec.n_cols; ++c) sec.orig_ptr[c + 1] += sec.orig_ptr[c];
        std::vector<size_t> cursor(sec.orig_ptr.begin(), sec.orig_ptr.begin() + sec.n_cols);
        sec.origs.resize(total);
        for (size_t i = 0; i < nm; ++i) {
            const int32_t c = mcol[i];
            if (c >= 0) sec.origs[cursor[static_cast<size_t>(c)]++] = i;
        }
    };
    build_orig_csr(target, mech_tcol, t_orig_total);
    build_orig_csr(helper, mech_hcol, h_orig_total);
    return {std::move(target), std::move(helper)};
}

inline std::pair<LinkedSector, LinkedSector> split_two_pass(
    const std::vector<RawMechRec> &raw, int nd, int no) {
    return split_two_pass(pack_raw_mech_store(raw, nd, no), nd, no);
}

inline bool px1_window_trigger(const SolverOptions &o, const SolverWorkspace &w) {
    return o.hybrid_window_trigger == 1 || o.hybrid_force_all || !w.last_bp_conv ||
           w.last_s2_used || w.last_s2c_fired ||
           (o.hybrid_window_trigger == 2 && w.last_legs_used >= o.hybrid_window_legs_thresh);
}

struct RGShot {
    int window_stage = 0, window = 0, proposer = 0, fallback = 0, helper_invalid = 0, target_invalid = 0;
    int half = 0, complemented = 0, helper_selected = 0;
    int helper_half = 0, helper_complemented = 0;
    int b_trig = 0, h_trig = 0, t_trig = 0;
    const char *trial_status = nullptr;
    LabelWords trial_prediction;
    int trial_offered = 0, trial_selected = 0;
    bool graph_reused = false;
};

inline bool valid_correction(const SparseDem &dem, const std::vector<int> &ids,
                             std::vector<uint8_t> residual, const LabelWords &pred) {
    LabelWords label(pred.size(), 0);
    for (int id : ids) {
        if (id < 0 || id >= dem.n_mechs) return false;
        for (size_t k = dem.v_ptr[id]; k < dem.v_ptr[id+1]; ++k) residual[dem.v_checks[k]] ^= 1;
        for (size_t w = 0; w < pred.size(); ++w) label[w] ^= dem.obs_words[id*pred.size()+w];
    }
    return label == pred && std::none_of(residual.begin(),residual.end(),[](uint8_t x){ return x != 0; });
}

struct TwoPassWitness {
    std::vector<int> helper_groups, target_groups;
    bool helper_valid = false, target_valid = false;
    bool helper_capped = false, reused_graph = false;
};

struct SectorAnswer {
    LabelWords label;
    std::vector<uint8_t> selected;  // Uncomplemented, in linked group order (helper only).
    bool valid = false;
};

// Equivalent to reading the synthetic no-projection card in A5. Rows dropped by
// the dense guard lose the lookup between filtered and linked correction IDs.
class SectorPass {
    const LinkedSector &sector;
    MechStore ms;
    SparseDem dem;
    std::vector<SubProblem> components;
    MwpmGraph graph;
    bool mwpm = false;
    std::vector<int> groups;
    std::vector<int> group_mech, mech_component, mech_local;
    std::vector<uint8_t> shared_mech;
    std::vector<double> cached_priors;
    std::vector<uint8_t> det_offset, flips;
    LabelWords label_offset;
    int half = 0, complemented = 0;

    static double usable_prior(double p) {
        if (p == 0.5) return std::nextafter(0.5, 0.0);
        return p > 0.5 ? 1-p : p;
    }

public:
    SectorPass(const LinkedSector &sec, const std::vector<double> &priors, const SolverOptions &opts, bool reusable = false)
        : sector(sec), det_offset(sec.n_det), flips(priors.size()), label_offset(std::max(1,(sec.n_obs+63)/64)) {
        ms.n_det = sec.n_det;
        ms.n_obs = sec.n_obs;
        ms.n_obs_words = static_cast<int>(label_offset.size());
        ms.v_ptr.push_back(0);
        ms.init_table(std::max<size_t>(1024,priors.size()*2));
        if (reusable) {
            cached_priors = priors;
            group_mech.assign(priors.size(), -1);
        }
        for (size_t i = 0; i < priors.size(); ++i) {
            double p = priors[i];
            if (!std::isfinite(p)) throw std::runtime_error("non-finite two-pass grouped prior");
            const int *cdets = sec.col_dets_data(i);
            const size_t cdlen = sec.col_dets_size(i);
            const uint64_t *clabel = sec.col_label_data(i);
            if (p > 0.5) {
                ++complemented;
                flips[i] = 1;
                p = 1-p;
                for (size_t k = 0; k < cdlen; ++k) det_offset[cdets[k]] ^= 1;
                for (size_t w = 0; w < label_offset.size(); ++w) label_offset[w] ^= clabel[w];
            }
            if (p == 0.5) { ++half; p = std::nextafter(0.5,0.0); }
            if (p <= 0) continue;
            const int id = ms.upsert_map_slice(cdets, cdlen, p, clabel);
            if (id == static_cast<int>(groups.size())) {
                groups.push_back(static_cast<int>(i));
                if (reusable) shared_mech.push_back(false);
            } else {
                if (reusable) shared_mech[id] = true;
                const auto *label = ms.obs_words.data() + static_cast<size_t>(id)*ms.n_obs_words;
                if (std::memcmp(clabel, label, static_cast<size_t>(ms.n_obs_words)*sizeof(uint64_t)) == 0)
                    groups[id] = static_cast<int>(i);
            }
            if (reusable) group_mech[i] = id;
        }
        std::vector<uint8_t> dense;
        int dropped;
        dem = build_filtered_dem(ms,opts.dense_row_limit,dense,dropped);
        if (dropped) throw std::runtime_error("two-pass correction mapping unsupported after dense-row filtering");
        mwpm = dem.n_mechs && dem.max_mech_deg <= 2;
        if (mwpm) graph = build_pure_mwpm_graph(dem,true);
        else components = build_connected_components(dem);
        if (reusable && !mwpm) {
            mech_component.resize(ms.n_mechs);
            mech_local.resize(ms.n_mechs);
            for (size_t ci = 0; ci < components.size(); ++ci) {
                const auto &sp = components[ci];
                for (int v = 0; v < sp.n_v; ++v) {
                    mech_component[sp.global_mechs[v]] = static_cast<int>(ci);
                    mech_local[sp.global_mechs[v]] = v;
                }
            }
        }
    }

    bool can_update_priors(const std::vector<double> &priors, const std::vector<int> &dirty) const {
        for (int i : dirty) {
            const double p = priors[i];
            if (!std::isfinite(p)) return false;
            if (p == cached_priors[i]) continue;
            const int id = group_mech[i];
            if ((usable_prior(p) > 0) != (id >= 0)) return false;
            if (id >= 0 && (mwpm || shared_mech[id])) return false;
        }
        return true;
    }

    bool update_priors(const std::vector<double> &priors, const std::vector<int> &dirty) {
        if (!can_update_priors(priors, dirty)) return false;
        for (int i : dirty) {
            const double p = priors[i], prev = cached_priors[i];
            if (p == prev) continue;
            cached_priors[i] = p;
            half += (p == 0.5) - (prev == 0.5);
            complemented += (p > 0.5) - (prev > 0.5);
            if ((p > 0.5) != (prev > 0.5)) {
                flips[i] ^= 1;
                const int *cdets = sector.col_dets_data(static_cast<size_t>(i));
                const size_t cdlen = sector.col_dets_size(static_cast<size_t>(i));
                const uint64_t *clabel = sector.col_label_data(static_cast<size_t>(i));
                for (size_t k = 0; k < cdlen; ++k) det_offset[cdets[k]] ^= 1;
                for (size_t w = 0; w < label_offset.size(); ++w) label_offset[w] ^= clabel[w];
            }
            const int id = group_mech[i];
            if (id < 0) continue;
            const double exact = usable_prior(p);
            const double pc = std::min(0.4999999, std::max(1e-15, exact));
            const double llr = std::log((1.0 - pc) / pc);
            ms.probs[id] = dem.probs[id] = exact;
            dem.llrs[id] = static_cast<float>(llr);
            dem.w_int[id] = std::max<int64_t>(1, std::llround(1000000.0 * llr));
            auto &sp = components[mech_component[id]];
            const int v = mech_local[id];
            sp.exact_probs[v] = exact;
            sp.llrs[v] = dem.llrs[id];
            sp.w_int[v] = dem.w_int[id];
        }
        return true;
    }

    struct ShotTargetSpec {
        std::vector<uint8_t> det_offset;
        LabelWords label_offset;
        int half = 0;
        int complemented = 0;
        std::vector<std::vector<BatchShotInput::VarOverride>> comp_overrides;
    };

    size_t num_components() const { return components.size(); }
    bool is_mwpm() const { return mwpm; }
    int group_to_mech(int g) const { return group_mech[g]; }
    int mech_to_comp(int id) const { return mech_component[id]; }
    int mech_to_local(int id) const { return mech_local[id]; }
    const SubProblem &component(size_t ci) const { return components[ci]; }
    SubProblem &component_mut(size_t ci) { return components[ci]; }
    const std::vector<uint8_t> &cur_det_offset() const { return det_offset; }
    const LabelWords &cur_label_offset() const { return label_offset; }
    int cur_half() const { return half; }
    int cur_complemented() const { return complemented; }

    void run_batch(const std::vector<std::vector<int>> &syndromes,
                   const std::vector<size_t> &shot_indices,
                   const std::vector<ShotTargetSpec> *specs,
                   const SolverOptions &opts, bool is_helper,
                   std::vector<RGShot> &traces,
                   std::vector<SectorAnswer> &answers,
                   std::vector<std::vector<int>> *witnesses = nullptr) {
        const size_t M = shot_indices.size();
        if (M == 0) return;
        std::vector<std::vector<uint8_t>> syns(M);
        std::vector<std::vector<int>> ids_list(M);
        std::vector<uint8_t> used_mwpm(M, 0);
        struct CompJob { size_t k; std::vector<uint8_t> local_syn; };
        std::vector<std::vector<CompJob>> comp_jobs(components.size());

        for (size_t k = 0; k < M; ++k) {
            const size_t b = shot_indices[k];
            const auto &cur_do = specs ? (*specs)[k].det_offset : det_offset;
            const auto &cur_lo = specs ? (*specs)[k].label_offset : label_offset;
            syns[k] = cur_do;
            for (int d : syndromes[b]) if (sector.local[d] >= 0) syns[k][sector.local[d]] ^= 1;
            std::vector<int> lit;
            for (int d = 0; d < ms.n_det; ++d) if (syns[k][d]) lit.push_back(d);
            answers[b].label.assign(cur_lo.size(), 0);
            if (!lit.empty()) {
                const int hit = ms.find_mech(lit.data(), lit.size(), hash_ints(lit.data(), lit.size()));
                if (hit >= 0) {
                    ids_list[k].push_back(hit);
                } else if (mwpm) {
                    used_mwpm[k] = 1;
                    SolverWorkspace wb;
                    decode_shot_mwpm(graph, lit, wb, answers[b].label, &ids_list[k]);
                } else {
                    for (size_t ci = 0; ci < components.size(); ++ci) {
                        const auto &sp = components[ci];
                        std::vector<uint8_t> lsyn;
                        lsyn.reserve(sp.n_c);
                        bool any = false;
                        for (int d : sp.global_dets) {
                            const uint8_t bit = syns[k][d];
                            lsyn.push_back(bit);
                            if (bit) any = true;
                        }
                        if (any) comp_jobs[ci].push_back({k, std::move(lsyn)});
                    }
                }
            }
        }

        for (size_t ci = 0; ci < components.size(); ++ci) {
            auto &jobs = comp_jobs[ci];
            if (jobs.empty()) continue;
            auto &sp = components[ci];
            std::vector<BatchShotInput> b_in(jobs.size());
            for (size_t j = 0; j < jobs.size(); ++j) {
                b_in[j].target_syn = &jobs[j].local_syn;
                if (specs) b_in[j].overrides = &(*specs)[jobs[j].k].comp_overrides[ci];
            }
            std::vector<BatchShotOutput> b_out;
            solve_component_batch_soa(sp, b_in, opts, b_out);
            for (size_t j = 0; j < jobs.size(); ++j) {
                const size_t k = jobs[j].k;
                const size_t b = shot_indices[k];
                if (!b_out[j].solved) continue;
                if (opts.hybrid_window > 0) {
                    SolverWorkspace wb;
                    wb.last_bp_conv = b_out[j].last_bp_conv;
                    wb.last_s2_used = b_out[j].last_s2_used;
                    wb.last_s2c_fired = b_out[j].last_s2c_fired;
                    wb.last_legs_used = b_out[j].last_legs_used;
                    if (px1_window_trigger(opts, wb)) {
                        wb.best_e = std::move(b_out[j].best_e);
                        wb.best_post = std::move(b_out[j].best_post);
                        wb.last_unsat_checks = std::move(b_out[j].last_unsat_checks);
                        std::vector<BatchShotInput::VarOverride> saved;
                        if (specs && !(*specs)[k].comp_overrides[ci].empty()) {
                            for (const auto &ov : (*specs)[k].comp_overrides[ci]) {
                                saved.push_back({ov.v, sp.llrs[ov.v], sp.exact_probs[ov.v], sp.w_int[ov.v]});
                                sp.llrs[ov.v] = ov.llr;
                                sp.exact_probs[ov.v] = ov.exact_prob;
                                sp.w_int[ov.v] = ov.w_int;
                            }
                        }
                        ++traces[b].window_stage;
                        run_windowed_tesseract_stage(sp, dem, ms.n_obs, ms.n_obs_words, jobs[j].local_syn, opts, wb);
                        traces[b].window += wb.stat_hy_w_calls;
                        b_out[j].best_e = std::move(wb.best_e);
                        for (const auto &sv : saved) {
                            sp.llrs[sv.v] = sv.llr;
                            sp.exact_probs[sv.v] = sv.exact_prob;
                            sp.w_int[sv.v] = sv.w_int;
                        }
                    }
                }
                for (int v = 0; v < sp.n_v; ++v) {
                    if (b_out[j].best_e[v]) ids_list[k].push_back(sp.global_mechs[v]);
                }
            }
        }

        for (size_t k = 0; k < M; ++k) {
            const size_t b = shot_indices[k];
            const auto &cur_lo = specs ? (*specs)[k].label_offset : label_offset;
            if (!used_mwpm[k]) {
                for (int id : ids_list[k]) {
                    const uint64_t *label = dem.obs_words.data() + static_cast<size_t>(id) * ms.n_obs_words;
                    for (int w = 0; w < ms.n_obs_words; ++w) answers[b].label[w] ^= label[w];
                }
            }
            answers[b].valid = valid_correction(dem, ids_list[k], syns[k], answers[b].label);
            for (size_t w = 0; w < cur_lo.size(); ++w) answers[b].label[w] ^= cur_lo[w];
            if (is_helper || witnesses) {
                if (specs) throw std::logic_error("run_batch: specs cannot be combined with helper/witnesses");
                answers[b].selected = flips;
                for (int id : ids_list[k]) answers[b].selected[groups[id]] ^= 1;
                if (witnesses) {
                    (*witnesses)[b].clear();
                    for (size_t g = 0; g < answers[b].selected.size(); ++g)
                        if (answers[b].selected[g]) (*witnesses)[b].push_back(static_cast<int>(g));
                }
            }
            if (is_helper) {
                traces[b].helper_selected = static_cast<int>(std::count(answers[b].selected.begin(), answers[b].selected.end(), 1));
                traces[b].helper_half = specs ? (*specs)[k].half : half;
                traces[b].helper_complemented = specs ? (*specs)[k].complemented : complemented;
            } else {
                traces[b].half = specs ? (*specs)[k].half : half;
                traces[b].complemented = specs ? (*specs)[k].complemented : complemented;
            }
        }
    }

    SectorAnswer run(const std::vector<int> &syndrome, const SolverOptions &opts, bool helper,
                     RGShot &trace, std::vector<int> *witness = nullptr, bool *capped = nullptr) const {
        SolverWorkspace wb;
        std::vector<uint8_t> syn = det_offset;
        for (int d : syndrome) if (sector.local[d] >= 0) syn[sector.local[d]] ^= 1;
        std::vector<int> lit, ids;
        for (int d = 0; d < ms.n_det; ++d) if (syn[d]) lit.push_back(d);
        SectorAnswer answer;
        answer.label.assign(label_offset.size(),0);
        if (!lit.empty()) {
            int hit = ms.find_mech(lit.data(),lit.size(),hash_ints(lit.data(),lit.size()));
            if (hit >= 0) ids.push_back(hit);
            else if (mwpm) decode_shot_mwpm(graph,lit,wb,answer.label,&ids);
            else {
                for (const auto &sp : components) {
                    wb.local_syn.clear();
                    for (int d : sp.global_dets) wb.local_syn.push_back(syn[d]);
                    if (std::none_of(wb.local_syn.begin(),wb.local_syn.end(),[](uint8_t v){return v != 0;})) continue;
                    const bool solved = solve_component_telescope(sp,wb.local_syn,opts,wb);
                    if (wb.last_b_trig) {
                        trace.b_trig = 1;
                        if (helper) trace.h_trig = 1; else trace.t_trig = 1;
                    }
                    if (capped && !wb.last_bp_conv && wb.last_legs_used + 1 >= opts.n_legs) {
                        *capped = true;
                        return answer;
                    }
                    if (!solved) continue;
                    if (opts.hybrid_window > 0 && px1_window_trigger(opts,wb)) {
                        ++trace.window_stage;
                        run_windowed_tesseract_stage(sp,dem,ms.n_obs,ms.n_obs_words,wb.local_syn,opts,wb);
                    }
                    for (int v = 0; v < sp.n_v; ++v) if (wb.best_e[v]) ids.push_back(sp.global_mechs[v]);
                }
            }
            if (hit >= 0 || !mwpm) for (int id : ids) {
                const uint64_t *label = dem.obs_words.data() + static_cast<size_t>(id)*ms.n_obs_words;
                for (int w = 0; w < ms.n_obs_words; ++w) answer.label[w] ^= label[w];
            }
        }
        answer.valid = valid_correction(dem,ids,syn,answer.label);
        for (size_t w = 0; w < label_offset.size(); ++w) answer.label[w] ^= label_offset[w];
        trace.window += wb.stat_hy_w_calls;
        if (helper || witness) {
            answer.selected = flips;
            for (int id : ids) answer.selected[groups[id]] ^= 1;
            if (witness) {
                for (size_t g = 0; g < answer.selected.size(); ++g)
                    if (answer.selected[g]) witness->push_back(static_cast<int>(g));
            }
        }
        if (helper) {
            trace.helper_selected = std::count(answer.selected.begin(),answer.selected.end(),1);
            trace.helper_half = half;
            trace.helper_complemented = complemented;
        } else {
            trace.half = half;
            trace.complemented = complemented;
        }
        return answer;
    }
};

class TwoPassPx1 {
    std::pair<LinkedSector,LinkedSector> sectors;
    std::unique_ptr<SectorPass> helper;
    // Conditional mechanism probabilities for even / odd helper parity.
    std::vector<std::pair<double,double>> conditional;
    std::vector<int> helper_of;
    // Flat CSR mapping helper column g -> distinct target column indices (ascending)
    std::vector<size_t> tbh_ptr;
    std::vector<int> tbh_targets;
    std::vector<int> prev_selected;
    std::vector<double> target_priors;
    std::unique_ptr<SectorPass> target_cache;

    bool linked_helper_valid(const std::vector<int> &syndrome, const std::vector<uint8_t> &selected) const {
        const auto &sector = sectors.second;
        if (selected.size() != sector.col_count()) return false;
        std::vector<uint8_t> residual(sector.n_det);
        for (int d : syndrome) if (sector.local[d] >= 0) residual[sector.local[d]] ^= 1;
        for (size_t i = 0; i < selected.size(); ++i) {
            if (selected[i] > 1) return false;
            if (selected[i]) {
                const int *cd = sector.col_dets_data(i);
                const size_t cl = sector.col_dets_size(i);
                for (size_t k = 0; k < cl; ++k) residual[cd[k]] ^= 1;
            }
        }
        return std::none_of(residual.begin(), residual.end(), [](uint8_t bit) { return bit != 0; });
    }

    double target_prior(size_t i, const std::vector<uint8_t> &selected) const {
        double product = 1;
        const size_t *orig = sectors.first.col_orig_data(i);
        const size_t norig = sectors.first.col_orig_size(i);
        for (size_t k = 0; k < norig; ++k) {
            const size_t j = orig[k];
            const int g = helper_of[j];
            const double p = g >= 0 && !selected.empty() && selected[g] ?
                conditional[j].second : conditional[j].first;
            product *= 1-2*p;
        }
        return (1-product)/2;
    }

    void init_from_store(const RawMechStore &raw, const SolverOptions &opts) {
        if (opts.hybrid_enable) throw std::runtime_error("two-pass requires the PX1 telescope/window configuration");
        const size_t nm = raw.n_mechs;
        conditional.resize(nm);
        helper_of.assign(nm, -1);
        for (size_t j = 0; j < nm; ++j) conditional[j] = {raw.probs[j], raw.probs[j]};
        const size_t nh = sectors.second.col_count();
        std::vector<double> helper_priors;
        helper_priors.reserve(nh);
        for (size_t hcol = 0; hcol < nh; ++hcol) {
            const int g = static_cast<int>(hcol);
            const size_t *orig = sectors.second.col_orig_data(hcol);
            const size_t norig = sectors.second.col_orig_size(hcol);
            double product = 1, nonzero_product = 1;
            int zeros = 0;
            for (size_t k = 0; k < norig; ++k) {
                const size_t j = orig[k];
                const double f = 1 - 2 * raw.probs[j];
                product *= f;
                if (f == 0) ++zeros;
                else nonzero_product *= f;
            }
            const double q = (1 - product) / 2;
            helper_priors.push_back(q);
            for (size_t k = 0; k < norig; ++k) {
                const size_t j = orig[k];
                const double p = raw.probs[j], f = 1 - 2 * p;
                const double remaining = f != 0 ? product / f : (zeros == 1 ? nonzero_product : 0);
                const double other = (1 - remaining) / 2;
                conditional[j].first = q == 1 ? 0 : p * other / (1 - q);
                conditional[j].second = q == 0 ? 0 : p * (1 - other) / q;
                helper_of[j] = g;
            }
        }
        helper = std::make_unique<SectorPass>(sectors.second, helper_priors, opts);
    }

    void build_target_by_helper_csr() {
        const size_t nh = sectors.second.col_count();
        const size_t nt = sectors.first.col_count();
        tbh_ptr.assign(nh + 1, 0);
        std::vector<int> last_t(nh, -1);
        size_t total = 0;
        for (size_t i = 0; i < nt; ++i) {
            const size_t *orig = sectors.first.col_orig_data(i);
            const size_t norig = sectors.first.col_orig_size(i);
            const int ti = static_cast<int>(i);
            for (size_t k = 0; k < norig; ++k) {
                const int g = helper_of[orig[k]];
                if (g >= 0 && last_t[g] != ti) {
                    last_t[g] = ti;
                    ++tbh_ptr[static_cast<size_t>(g) + 1];
                    ++total;
                }
            }
        }
        for (size_t g = 0; g < nh; ++g) tbh_ptr[g + 1] += tbh_ptr[g];
        std::vector<size_t> cursor(tbh_ptr.begin(), tbh_ptr.begin() + nh);
        tbh_targets.resize(total);
        std::fill(last_t.begin(), last_t.end(), -1);
        for (size_t i = 0; i < nt; ++i) {
            const size_t *orig = sectors.first.col_orig_data(i);
            const size_t norig = sectors.first.col_orig_size(i);
            const int ti = static_cast<int>(i);
            for (size_t k = 0; k < norig; ++k) {
                const int g = helper_of[orig[k]];
                if (g >= 0 && last_t[g] != ti) {
                    last_t[g] = ti;
                    tbh_targets[cursor[static_cast<size_t>(g)]++] = ti;
                }
            }
        }
    }

public:
    TwoPassPx1(const RawMechStore &raw, int nd, int no, const SolverOptions &opts)
        : sectors(split_two_pass(raw, nd, no)) {
        init_from_store(raw, opts);
    }

    TwoPassPx1(const std::vector<RawMechRec> &raw, int nd, int no, const SolverOptions &opts)
        : TwoPassPx1(pack_raw_mech_store(raw, nd, no), nd, no, opts) {}

    const LinkedSector &target_sector() const { return sectors.first; }
    const LinkedSector &helper_sector() const { return sectors.second; }

    bool run(const std::vector<int> &syndrome, const SolverOptions &opts, RGShot &trace,
             LabelWords &out, TwoPassWitness *witness = nullptr) const {
        SolverOptions helper_opts = opts;
        if (opts.helper_n_legs > 0) helper_opts.n_legs = opts.helper_n_legs;
        if (opts.helper_s_stop > 0) helper_opts.s_stop = opts.helper_s_stop;
        auto h = helper->run(syndrome, helper_opts, true, trace, witness ? &witness->helper_groups : nullptr);
        if (witness) witness->helper_valid = h.valid;
        if (!h.valid) {
            trace.helper_invalid = trace.fallback = 1;
            if (opts.track_b_bounded) trace.b_trig = 1;
            return false;
        }
        const size_t nt = sectors.first.col_count();
        std::vector<double> tp;
        tp.reserve(nt);
        for (size_t i = 0; i < nt; ++i) tp.push_back(target_prior(i, h.selected));
        SolverOptions target_opts = opts;
        if (opts.target_n_legs > 0) target_opts.n_legs = opts.target_n_legs;
        if (opts.target_s_stop > 0) target_opts.s_stop = opts.target_s_stop;
        auto a = SectorPass(sectors.first, tp, target_opts).run(
            syndrome, target_opts, false, trace, witness ? &witness->target_groups : nullptr);
        trace.target_invalid = !a.valid;
        if (witness) witness->target_valid = a.valid;
        out = std::move(a.label);
        return true;
    }

    bool run_incremental(const std::vector<int> &syndrome, const SolverOptions &opts, RGShot &trace,
                         LabelWords &out, TwoPassWitness *witness, int helper_legs, bool &capped) {
        std::vector<int> selected;
        SolverOptions helper_opts = opts;
        if (opts.helper_n_legs > 0) helper_opts.n_legs = opts.helper_n_legs;
        if (opts.helper_s_stop > 0) helper_opts.s_stop = opts.helper_s_stop;
        const bool cap_main_legs = helper_legs > 0 && helper_legs <= helper_opts.n_legs;
        if (helper_legs > 0) {
            helper_opts.n_legs = std::min(helper_legs, helper_opts.n_legs);
            helper_opts.rescue_legs = std::min(opts.rescue_legs, helper_legs - helper_opts.n_legs);
            helper_opts.stop_at_leg_cap = cap_main_legs;
        }
        auto h = helper->run(syndrome, helper_opts, true, trace, &selected, cap_main_legs ? &capped : nullptr);
        const bool valid = h.valid && linked_helper_valid(syndrome, h.selected);
        if (witness) {
            witness->helper_groups = selected;
            witness->helper_valid = valid;
            witness->helper_capped = capped;
        }
        if (!valid) {
            trace.fallback = 1;
            trace.helper_invalid = !capped;
            if (opts.track_b_bounded) trace.b_trig = 1;
            return false;
        }

        bool reused = false;
        const size_t nt = sectors.first.col_count();
        if (!target_cache) {
            if (tbh_ptr.empty()) build_target_by_helper_csr();
            target_priors.resize(nt);
            for (size_t i = 0; i < nt; ++i) target_priors[i] = target_prior(i, h.selected);
        } else {
            std::vector<int> changed, dirty;
            std::set_symmetric_difference(selected.begin(), selected.end(), prev_selected.begin(),
                                          prev_selected.end(), std::back_inserter(changed));
            for (int g : changed) {
                const size_t beg = tbh_ptr[static_cast<size_t>(g)];
                const size_t end = tbh_ptr[static_cast<size_t>(g) + 1];
                dirty.insert(dirty.end(), tbh_targets.begin() + beg, tbh_targets.begin() + end);
            }
            std::sort(dirty.begin(), dirty.end());
            dirty.erase(std::unique(dirty.begin(), dirty.end()), dirty.end());
            for (int i : dirty) target_priors[i] = target_prior(static_cast<size_t>(i), h.selected);
            reused = target_cache->update_priors(target_priors, dirty);
        }
        if (!reused) target_cache = std::make_unique<SectorPass>(sectors.first, target_priors, opts, true);
        trace.graph_reused = reused;
        prev_selected = std::move(selected);
        SolverOptions target_opts = opts;
        if (opts.target_n_legs > 0) target_opts.n_legs = opts.target_n_legs;
        if (opts.target_s_stop > 0) target_opts.s_stop = opts.target_s_stop;
        auto a = target_cache->run(syndrome, target_opts, false, trace, witness ? &witness->target_groups : nullptr);
        trace.target_invalid = !a.valid;
        if (witness) {
            witness->target_valid = a.valid;
            witness->reused_graph = reused;
        }
        out = std::move(a.label);
        return true;
    }

    // Batched incremental two-pass (DS1 A2): bit-identical to calling run_incremental
    // sequentially on syndromes[0..B-1], preserving exact target_graph_reused/rebuilt.
    void run_batch_incremental(const std::vector<std::vector<int>> &syndromes,
                               const SolverOptions &opts,
                               std::vector<RGShot> &traces,
                               std::vector<LabelWords> &outs,
                               std::vector<uint8_t> &target_ran) {
        const size_t B = syndromes.size();
        std::vector<size_t> all_idx(B);
        std::iota(all_idx.begin(), all_idx.end(), 0);
        std::vector<SectorAnswer> h_ans(B), t_ans(B);
        std::vector<std::vector<int>> sel_lists(B);
        helper->run_batch(syndromes, all_idx, nullptr, opts, true, traces, h_ans, &sel_lists);

        const size_t nt = sectors.first.col_count();
        struct SavedBaseVar { int ci, v; float llr; double ep; int64_t wi; };
        std::vector<size_t> wave_idx;
        std::vector<SectorPass::ShotTargetSpec> wave_specs;
        std::vector<SavedBaseVar> base_saved;
        std::vector<int> touched_cols;
        std::vector<uint8_t> col_touched(nt, 0);

        auto record_base_for = [&](const std::vector<int> &cols) {
            if (!target_cache || target_cache->is_mwpm()) return;
            for (int i : cols) {
                if (col_touched[i]) continue;
                col_touched[i] = 1;
                touched_cols.push_back(i);
                const int id = target_cache->group_to_mech(i);
                if (id < 0) continue;
                const int ci = target_cache->mech_to_comp(id);
                const int v = target_cache->mech_to_local(id);
                const auto &sp = target_cache->component(static_cast<size_t>(ci));
                base_saved.push_back({ci, v, sp.llrs[v], sp.exact_probs[v], sp.w_int[v]});
            }
        };

        auto flush_wave = [&]() {
            if (wave_idx.empty()) return;
            // Save final target_cache state on touched vars, restore base state for batch,
            // run batched target pass, then restore final state so next chunk stays exact!
            std::vector<SavedBaseVar> final_saved;
            final_saved.reserve(base_saved.size());
            for (const auto &bs : base_saved) {
                auto &sp = target_cache->component_mut(static_cast<size_t>(bs.ci));
                final_saved.push_back({bs.ci, bs.v, sp.llrs[bs.v], sp.exact_probs[bs.v], sp.w_int[bs.v]});
                sp.llrs[bs.v] = bs.llr;
                sp.exact_probs[bs.v] = bs.ep;
                sp.w_int[bs.v] = bs.wi;
            }
            target_cache->run_batch(syndromes, wave_idx, &wave_specs, opts, false, traces, t_ans, nullptr);
            for (const auto &fs : final_saved) {
                auto &sp = target_cache->component_mut(static_cast<size_t>(fs.ci));
                sp.llrs[fs.v] = fs.llr;
                sp.exact_probs[fs.v] = fs.ep;
                sp.w_int[fs.v] = fs.wi;
            }
            for (size_t b : wave_idx) {
                traces[b].target_invalid = !t_ans[b].valid;
                outs[b] = std::move(t_ans[b].label);
            }
            for (int i : touched_cols) col_touched[i] = 0;
            touched_cols.clear();
            base_saved.clear();
            wave_idx.clear();
            wave_specs.clear();
        };

        auto snapshot_shot_spec = [&]() {
            SectorPass::ShotTargetSpec spec;
            spec.det_offset = target_cache->cur_det_offset();
            spec.label_offset = target_cache->cur_label_offset();
            spec.half = target_cache->cur_half();
            spec.complemented = target_cache->cur_complemented();
            spec.comp_overrides.resize(target_cache->num_components());
            if (!target_cache->is_mwpm()) {
                for (const auto &bs : base_saved) {
                    const auto &sp = target_cache->component(static_cast<size_t>(bs.ci));
                    if (sp.llrs[bs.v] != bs.llr || sp.exact_probs[bs.v] != bs.ep || sp.w_int[bs.v] != bs.wi) {
                        spec.comp_overrides[static_cast<size_t>(bs.ci)].push_back(
                            {bs.v, sp.llrs[bs.v], sp.exact_probs[bs.v], sp.w_int[bs.v]});
                    }
                }
            }
            return spec;
        };

        for (size_t b = 0; b < B; ++b) {
            const bool valid = h_ans[b].valid && linked_helper_valid(syndromes[b], h_ans[b].selected);
            if (!valid) {
                traces[b].fallback = 1;
                traces[b].helper_invalid = 1;
                target_ran[b] = 0;
                continue;
            }
            bool reused = false;
            if (!target_cache) {
                if (tbh_ptr.empty()) build_target_by_helper_csr();
                target_priors.resize(nt);
                for (size_t i = 0; i < nt; ++i) target_priors[i] = target_prior(i, h_ans[b].selected);
                target_cache = std::make_unique<SectorPass>(sectors.first, target_priors, opts, true);
                reused = false;
            } else {
                std::vector<int> changed, dirty;
                std::set_symmetric_difference(sel_lists[b].begin(), sel_lists[b].end(),
                                              prev_selected.begin(), prev_selected.end(),
                                              std::back_inserter(changed));
                for (int g : changed) {
                    const size_t beg = tbh_ptr[static_cast<size_t>(g)];
                    const size_t end = tbh_ptr[static_cast<size_t>(g) + 1];
                    dirty.insert(dirty.end(), tbh_targets.begin() + beg, tbh_targets.begin() + end);
                }
                std::sort(dirty.begin(), dirty.end());
                dirty.erase(std::unique(dirty.begin(), dirty.end()), dirty.end());
                for (int i : dirty) target_priors[i] = target_prior(static_cast<size_t>(i), h_ans[b].selected);
                if (target_cache->can_update_priors(target_priors, dirty)) {
                    record_base_for(dirty);
                    reused = target_cache->update_priors(target_priors, dirty);
                } else {
                    flush_wave();
                    target_cache = std::make_unique<SectorPass>(sectors.first, target_priors, opts, true);
                    reused = false;
                }
            }
            traces[b].graph_reused = reused;
            prev_selected = std::move(sel_lists[b]);
            target_ran[b] = 1;
            wave_idx.push_back(b);
            wave_specs.push_back(snapshot_shot_spec());
        }
        flush_wave();
    }
};

// Verify a full witness using one original pure mechanism per selected
// sector group, then map it to the exact columns used by unchanged arb3.
class TwoPassArbiterLift {
    struct Lift {
        std::vector<int> full_dets;
        LabelWords full_label;
        int active_id = -1;  // -1 denotes an empty projection.
        bool available = false;
    };
    std::vector<Lift> target, helper;
    int n_det;

public:
    TwoPassArbiterLift(const TwoPassPx1 &decoder, const std::vector<RawMechRec> &original,
                const SparseDem &active, const std::vector<int> &orig_to_proj, bool projected)
        : n_det(static_cast<int>(orig_to_proj.size())) {
        using Key = std::pair<std::vector<int>, LabelWords>;
        std::map<Key, int> active_ids;
        for (int id = 0; id < active.n_mechs; ++id) {
            const auto checks = active.v_checks.begin();
            const auto obs = active.obs_words.begin() + static_cast<size_t>(id) * active.n_obs_words;
            active_ids.emplace(Key({checks + active.v_ptr[id], checks + active.v_ptr[id + 1]},
                                   {obs, obs + active.n_obs_words}), id);
        }

        auto find_lifts = [&](const LinkedSector &sector, bool is_helper) {
            const size_t nc = sector.col_count();
            std::vector<Lift> lifts;
            lifts.reserve(nc);
            for (size_t c = 0; c < nc; ++c) {
                Lift lift;
                double best_probability = 0;
                const size_t cdlen = sector.col_dets_size(c);
                const size_t *orig = sector.col_orig_data(c);
                const size_t norig = sector.col_orig_size(c);
                for (size_t k = 0; k < norig; ++k) {
                    const size_t id = orig[k];
                    const auto &m = original[id];
                    if (m.dets.size() != cdlen || m.p <= best_probability) continue;
                    lift.full_dets = m.dets;
                    lift.full_label = m.obs_dec;
                    best_probability = m.p;
                }
                if (best_probability > 0) {
                    Key key;
                    for (int d : lift.full_dets) {
                        int a = projected ? orig_to_proj[d] : d;
                        if (a >= 0) key.first.push_back(a);
                    }
                    const uint64_t *cl = sector.col_label_data(c);
                    key.second = is_helper ? LabelWords(active.n_obs_words, 0)
                                           : LabelWords(cl, cl + sector.n_obs_words);
                    if (key.first.empty()) {
                        lift.available = !label_nonzero(key.second);
                    } else {
                        auto it = active_ids.find(key);
                        if (it != active_ids.end()) {
                            lift.active_id = it->second;
                            lift.available = true;
                        }
                    }
                }
                lifts.push_back(std::move(lift));
            }
            return lifts;
        };
        target = find_lifts(decoder.target_sector(), false);
        helper = find_lifts(decoder.helper_sector(), true);
    }

    // Status is recorded once per shot; offered/accepted are arbiter component counts.
    const char *run(const TwoPassPx1 &decoder, const SolverOptions &opts, const SparseDem &active,
                    const std::vector<int> &syndrome, const std::vector<uint8_t> &active_syn,
                    RGShot &trace, std::vector<uint8_t> &candidate) const {
        LabelWords prediction;
        TwoPassWitness witness;
        if (!decoder.run(syndrome, opts, trace, prediction, &witness))
            return "helper_invalid";
        if (trace.target_invalid) return "target_invalid";

        std::vector<uint8_t> full_residual(n_det, 0);
        for (int d : syndrome) full_residual[d] ^= 1;
        LabelWords full_label(prediction.size(), 0);
        std::vector<int> active_ids;
        auto apply_lifts = [&](const std::vector<Lift> &lifts, const std::vector<int> &groups) {
            for (int i : groups) {
                const auto &lift = lifts[i];
                if (!lift.available) return false;
                for (int d : lift.full_dets) full_residual[d] ^= 1;
                for (size_t w = 0; w < full_label.size(); ++w) full_label[w] ^= lift.full_label[w];
                if (lift.active_id >= 0) active_ids.push_back(lift.active_id);
            }
            return true;
        };
        if (!apply_lifts(target, witness.target_groups) || !apply_lifts(helper, witness.helper_groups))
            return "missing_lift";
        if (full_label != prediction ||
            std::any_of(full_residual.begin(), full_residual.end(), [](uint8_t x) { return x != 0; }))
            return "full_invalid";
        if (!valid_correction(active, active_ids, active_syn, prediction))
            return "active_invalid";
        candidate.assign(active.n_mechs, 0);
        for (int id : active_ids) candidate[id] ^= 1;
        trace.trial_prediction = std::move(prediction);
        return "verified";
    }
};
