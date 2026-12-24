// Zero-dependency C++17 core implementation of the Tesseract A* search QEC decoder.
//
// Attribution & License:
//   Algorithm and search optimizations derived from Google LLC's `tesseract-decoder`
//   (Apache License, Version 2.0; upstream commit c8f5e32):
//     - L. Beni, O. Higgott, N. Shutty, "Tesseract: A Search-Based Decoder for Quantum
//       Error Correction", arXiv:2503.10988 (2025).
//     - D. Grbic, L. Beni, N. Shutty, "Fast and Accurate Search-Based Decoding of
//       Quantum LDPC Codes", arXiv:2602.02985 (2026).
//   Adapted for BootLoops (`tools/ftqc_decoders/accel/tesseract_core.hpp`) with:
//     - Zero external dependencies (replaces Boost dynamic_bitset, Stim, HiGHS with STL).
//     - Preserves Opt 1 (eneighbors delta updates), Opt 2 (detector_cost_cache),
//       Opt 3 (error_chain_arena), PR #108 (division-free get_detcost), and PR #352
//       (incremental build_sparse_d2e with O(N) nth_element top-K reactivation).
//     - Adds exact admissible upper-bound pruning (`upper_bound`) so hybrid fallback
//       aborts provably sub-optimal A* branches immediately when `det_penalty == 0`.
//     - Deterministic cross-platform hashing and detector ordering (`-O2 -ffp-contract=off`).
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at http://www.apache.org/licenses/LICENSE-2.0

#ifndef BOOTLOOPS_TESSERACT_CORE_HPP
#define BOOTLOOPS_TESSERACT_CORE_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace bootloops_tesseract {

constexpr double INF_COST = std::numeric_limits<double>::infinity();

// ---------- Deterministic PRNG & Bitset (zero Boost dependency) ----------

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct DetRng {
    uint64_t state;
    explicit DetRng(uint64_t seed) : state(seed) {}
    inline uint64_t next_u64() { return splitmix64(state += 0x9e3779b97f4a7c15ULL); }
    inline size_t next_index(size_t bound) {
        if (bound <= 1) return 0;
        // Unbiased rejection sampling, identical across all platforms/libstdc++/libc++
        uint64_t limit = (std::numeric_limits<uint64_t>::max() / bound) * bound;
        uint64_t v = next_u64();
        while (v >= limit) v = next_u64();
        return static_cast<size_t>(v % bound);
    }
};

struct DynBitset {
    std::vector<uint64_t> words;
    size_t nbits = 0;

    DynBitset() = default;
    explicit DynBitset(size_t n) : words((n + 63) >> 6, 0ULL), nbits(n) {}

    inline void reset_size(size_t n) {
        nbits = n;
        words.assign((n + 63) >> 6, 0ULL);
    }
    inline void clear_bits() { std::fill(words.begin(), words.end(), 0ULL); }
    inline bool test(size_t i) const { return ((words[i >> 6] >> (i & 63)) & 1ULL) != 0ULL; }
    inline void set(size_t i) { words[i >> 6] |= (1ULL << (i & 63)); }
    inline void flip(size_t i) { words[i >> 6] ^= (1ULL << (i & 63)); }
    inline void or_with(const DynBitset &o) {
        for (size_t i = 0; i < words.size(); ++i) words[i] |= o.words[i];
    }
    inline void and_not(const DynBitset &o) {
        for (size_t i = 0; i < words.size(); ++i) words[i] &= ~o.words[i];
    }
    inline bool operator==(const DynBitset &o) const { return words == o.words; }
};

struct DynBitsetHash {
    size_t operator()(const DynBitset &bs) const noexcept {
        uint64_t h = 0x517cc1b727220a95ULL ^ static_cast<uint64_t>(bs.nbits);
        for (uint64_t w : bs.words) {
            if (w) {
                h = splitmix64(h ^ w);
            } else {
                h = h * 0x9e3779b97f4a7c15ULL + 1ULL;
            }
        }
        return static_cast<size_t>(h);
    }
};

// ---------- Core Configuration & Structures ----------

enum class DetOrderMethod {
    IndexAlternating = 0, // Forward / reverse detector index orderings (matches DetOrder::DetIndex)
    BFS = 1,              // Deterministic cross-platform graph BFS orderings
};

struct Mechanism {
    double probability = 0.0;
    double likelihood_cost = 0.0; // log((1-p)/p)
    std::vector<int> detectors;   // sorted, deduplicated
    std::vector<int> observables; // sorted, deduplicated
    size_t orig_index = 0;
};

struct TesseractCoreConfig {
    int det_beam = 15;
    bool beam_climbing = true;
    bool no_revisit_dets = true;
    bool merge_errors = true;
    size_t pqlimit = 200000;
    size_t num_det_orders = 16;
    DetOrderMethod order_method = DetOrderMethod::IndexAlternating;
    uint64_t det_order_seed = 2384753ULL;
    double det_penalty = 0.0;
    bool sparsify_errors = true;
    int sparsify_base_degree = 3;
    int sparsify_max_degree = -1;
    int sparsify_reactivate_limit = -1;
    // Fixed-point quantization (0 = IEEE double with -ffp-contract=off; >0 e.g. 2^30 = quantized cost)
    double cost_quant_scale = 0.0;
};

struct CoreDecodeResult {
    std::vector<size_t> predicted_errors; // indices into retained errors (or orig_index via error_to_orig)
    std::vector<int> flipped_observables;
    double total_cost = INF_COST;
    bool low_confidence = true;
    bool pruned_by_bound = false;
    size_t pq_pushed_total = 0;
};

struct DetectorCostTuple {
    uint32_t error_blocked = 0;
    uint32_t detectors_count = 0;
};

struct StampedTuple {
    uint32_t base_gen = 0;
    uint32_t next_gen = 0;
    uint32_t base_val = 0; // bits 0..29: detectors_count; bit 30: node_blocked; bit 31: iter_blocked
    uint32_t next_cnt = 0;

    static constexpr uint32_t CNT_MASK = 0x3fffffffU;
    static constexpr uint32_t NODE_BLK = 0x40000000U;
    static constexpr uint32_t ITER_BLK = 0x80000000U;
};

struct ErrorCost {
    double likelihood_cost = 0.0;
    double min_cost = 0.0;
    size_t num_detectors = 0;
};

struct ErrorChainNode {
    int error_index = -1;
    int min_detector = -1;
    int64_t parent_idx = -1;
};

struct SearchNode {
    double cost = 0.0;
    size_t num_dets = 0;
    size_t depth = 0;
    int64_t error_chain_idx = -1;

    inline bool operator>(const SearchNode &o) const {
        return cost > o.cost || (cost == o.cost && num_dets < o.num_dets);
    }
};

inline int suggest_sparsify_reactivate_limit(size_t num_detectors, int sparsify_base_degree, int max_limit) {
    if (sparsify_base_degree < 0) throw std::invalid_argument("sparsify_base_degree must be >= 0");
    if (num_detectors == 0 || max_limit <= 0) return 0;
    double exponent = static_cast<double>(sparsify_base_degree) - 2.0;
    double max_result = static_cast<double>(max_limit);
    double log_result =
        exponent * std::log(4.5) - std::log(3.0) + std::log(static_cast<double>(num_detectors));
    if (!std::isfinite(log_result) || log_result >= std::log(max_result)) return max_limit;
    double result = std::exp(log_result);
    if (!std::isfinite(result)) return max_limit;
    double rounded = std::round(result);
    if (rounded >= max_result) return max_limit;
    return static_cast<int>(rounded);
}

// ---------- TesseractCore Decoder ----------

class TesseractCore {
public:
    TesseractCoreConfig config;
    size_t num_detectors = 0;
    size_t num_observables = 0;
    size_t num_errors = 0;

    std::vector<Mechanism> errors;
    std::vector<size_t> orig_to_error;
    std::vector<size_t> error_to_orig;

    std::vector<std::vector<int>> d2e;
    std::vector<std::vector<int>> edets;
    std::vector<std::vector<int>> dneighbors;
    std::vector<std::vector<int>> eneighbors;
    std::vector<uint8_t> eneighbors_ready;
    std::vector<uint32_t> en_stamp;
    uint32_t en_stamp_cur = 0;
    std::vector<ErrorCost> error_costs;
    std::vector<std::vector<size_t>> detector_orders;

    // Incremental sparsification state (PR #352)
    std::vector<std::vector<int>> sparse_d2e;
    std::vector<std::vector<int>> sparse_mandatory_d2e;
    std::vector<std::vector<int>> sparse_reactivated_by_detector;
    std::vector<uint8_t> sparse_error_active;
    std::vector<uint8_t> sparsify_is_optional;
    std::vector<int> sparse_overlap;
    std::vector<int> sparse_overlap_counts;
    std::vector<int> sparse_touched_errors;
    std::vector<int> sparse_threshold_errors;
    std::vector<int> sparse_activated_errors;
    std::vector<int> sparse_dirty_detectors;
    std::vector<uint8_t> sparse_detector_fired;
    bool sparse_d2e_needs_full_rebuild = true;

    // Reusable arena and generation-stamped search buffers (Opt A: bit-exact)
    std::vector<ErrorChainNode> error_chain_arena;
    std::vector<StampedTuple> stamped_tuples;
    uint32_t tuple_base_gen = 0;
    uint32_t tuple_next_gen = 0;
    std::vector<double> det_cost_cache;
    std::vector<uint32_t> det_cost_gen;
    uint32_t cur_cache_gen = 0;

    TesseractCore() = default;

    void init(size_t n_det, size_t n_obs, const std::vector<Mechanism> &raw_mechs,
              const TesseractCoreConfig &cfg) {
        config = cfg;
        num_detectors = n_det;
        num_observables = n_obs;

        // 1. Canonicalize & optionally merge indistinguishable mechanisms (same dets & obs)
        orig_to_error.assign(raw_mechs.size(), std::numeric_limits<size_t>::max());
        errors.clear();
        error_to_orig.clear();

        if (config.merge_errors) {
            struct HashSlot {
                uint64_t hash = 0;
                uint32_t eid_plus1 = 0;
            };
            auto hash_key = [](const std::vector<int> &dets, const std::vector<int> &obs) -> uint64_t {
                uint64_t h = 0x517cc1b727220a95ULL ^ static_cast<uint64_t>(dets.size());
                for (int d : dets) h = splitmix64(h ^ static_cast<uint64_t>(static_cast<uint32_t>(d)));
                h = splitmix64(h ^ 0xffffffffffffffffULL ^ static_cast<uint64_t>(obs.size()));
                for (int o : obs) h = splitmix64(h ^ static_cast<uint64_t>(static_cast<uint32_t>(o)));
                return h;
            };
            size_t cap = 1024;
            while (cap < raw_mechs.size() * 2 + 16) cap <<= 1;
            std::vector<HashSlot> htab(cap);
            size_t hmask = cap - 1;
            size_t n_ins = 0;
            auto rehash_htab = [&]() {
                size_t ncap = cap << 1;
                std::vector<HashSlot> ntab(ncap);
                size_t nm = ncap - 1;
                for (const auto &sl : htab) {
                    if (!sl.eid_plus1) continue;
                    size_t pos = static_cast<size_t>(sl.hash) & nm;
                    while (ntab[pos].eid_plus1) pos = (pos + 1) & nm;
                    ntab[pos] = sl;
                }
                htab.swap(ntab);
                cap = ncap;
                hmask = nm;
            };
            std::vector<int> kd, ko;
            kd.reserve(16);
            ko.reserve(16);
            for (size_t i = 0; i < raw_mechs.size(); ++i) {
                double p = raw_mechs[i].probability;
                if (!(p > 0.0 && p < 1.0)) continue;
                kd = raw_mechs[i].detectors;
                if (kd.size() > 1) {
                    std::sort(kd.begin(), kd.end());
                    kd.erase(std::unique(kd.begin(), kd.end()), kd.end());
                }
                if (kd.empty()) continue;
                ko = raw_mechs[i].observables;
                if (ko.size() > 1) {
                    std::sort(ko.begin(), ko.end());
                    ko.erase(std::unique(ko.begin(), ko.end()), ko.end());
                }
                uint64_t h = hash_key(kd, ko);
                if (n_ins * 2 >= cap) rehash_htab();
                size_t pos = static_cast<size_t>(h) & hmask;
                size_t eid = std::numeric_limits<size_t>::max();
                while (htab[pos].eid_plus1) {
                    if (htab[pos].hash == h) {
                        size_t cand = static_cast<size_t>(htab[pos].eid_plus1 - 1);
                        if (errors[cand].detectors == kd && errors[cand].observables == ko) {
                            eid = cand;
                            break;
                        }
                    }
                    pos = (pos + 1) & hmask;
                }
                if (eid == std::numeric_limits<size_t>::max()) {
                    size_t new_eid = errors.size();
                    htab[pos] = {h, static_cast<uint32_t>(new_eid + 1)};
                    ++n_ins;
                    Mechanism m;
                    m.probability = p;
                    m.detectors = std::move(kd);
                    m.observables = std::move(ko);
                    kd.clear();
                    ko.clear();
                    m.orig_index = i;
                    errors.push_back(std::move(m));
                    error_to_orig.push_back(i);
                    orig_to_error[i] = new_eid;
                } else {
                    double p1 = errors[eid].probability;
                    errors[eid].probability = p1 * (1.0 - p) + p * (1.0 - p1);
                    orig_to_error[i] = eid;
                }
            }
        } else {
            for (size_t i = 0; i < raw_mechs.size(); ++i) {
                double p = raw_mechs[i].probability;
                if (!(p > 0.0 && p < 1.0)) continue;
                Mechanism m = raw_mechs[i];
                std::sort(m.detectors.begin(), m.detectors.end());
                m.detectors.erase(std::unique(m.detectors.begin(), m.detectors.end()), m.detectors.end());
                std::sort(m.observables.begin(), m.observables.end());
                m.observables.erase(std::unique(m.observables.begin(), m.observables.end()), m.observables.end());
                if (m.detectors.empty()) continue;
                m.orig_index = i;
                orig_to_error[i] = errors.size();
                error_to_orig.push_back(i);
                errors.push_back(std::move(m));
            }
        }

        // Compute likelihood costs log((1-p)/p) (optionally quantized for cross-arch bit exactness)
        for (auto &m : errors) {
            double p = std::min(std::max(m.probability, 1e-15), 1.0 - 1e-15);
            double c = std::log((1.0 - p) / p);
            if (c < 0.0) c = 0.0;
            if (config.cost_quant_scale > 0.0) {
                c = std::round(c * config.cost_quant_scale) / config.cost_quant_scale;
            }
            m.likelihood_cost = c;
        }
        num_errors = errors.size();

        // 2. Build d2e, edets, error_costs
        d2e.assign(num_detectors, {});
        edets.resize(num_errors);
        error_costs.resize(num_errors);
        for (size_t ei = 0; ei < num_errors; ++ei) {
            edets[ei] = errors[ei].detectors;
            for (int d : edets[ei]) {
                d2e[d].push_back(static_cast<int>(ei));
            }
            double mc = edets[ei].empty() ? errors[ei].likelihood_cost
                                          : (errors[ei].likelihood_cost / static_cast<double>(edets[ei].size()));
            error_costs[ei] = {errors[ei].likelihood_cost, mc, edets[ei].size()};
        }
        for (size_t d = 0; d < num_detectors; ++d) {
            std::sort(d2e[d].begin(), d2e[d].end(), [this](int a, int b) {
                return error_costs[a].min_cost < error_costs[b].min_cost ||
                       (error_costs[a].min_cost == error_costs[b].min_cost && a < b);
            });
        }

        // 3. Opt C: build compact per-detector dneighbors once; lazily materialize eneighbors[ei] on demand
        dneighbors.assign(num_detectors, {});
        {
            std::vector<uint32_t> stamp(num_detectors, 0);
            uint32_t cur = 0;
            for (size_t d = 0; d < num_detectors; ++d) {
                if (++cur == 0) {
                    std::fill(stamp.begin(), stamp.end(), 0);
                    cur = 1;
                }
                stamp[d] = cur;
                auto &nb = dneighbors[d];
                for (int oei : d2e[d]) {
                    for (int od : edets[oei]) {
                        if (stamp[od] != cur) {
                            stamp[od] = cur;
                            nb.push_back(od);
                        }
                    }
                }
                std::sort(nb.begin(), nb.end());
            }
        }
        eneighbors.assign(num_errors, {});
        eneighbors_ready.assign(num_errors, 0);
        en_stamp.assign(num_detectors, 0);
        en_stamp_cur = 0;

        // 4. Sparsification structures (PR #352)
        if (config.sparsify_errors) {
            if (config.sparsify_reactivate_limit == -1) {
                int cap = static_cast<int>(std::min(num_errors, static_cast<size_t>(std::numeric_limits<int>::max())));
                config.sparsify_reactivate_limit =
                    suggest_sparsify_reactivate_limit(num_detectors, config.sparsify_base_degree, cap);
            }
            sparse_error_active.assign(num_errors, 0);
            sparsify_is_optional.assign(num_errors, 0);
            for (size_t ei = 0; ei < num_errors; ++ei) {
                int deg = static_cast<int>(edets[ei].size());
                if (deg <= config.sparsify_base_degree) {
                    sparse_error_active[ei] = 1;
                } else if (config.sparsify_max_degree == -1 || deg <= config.sparsify_max_degree) {
                    sparsify_is_optional[ei] = 1;
                }
            }
            sparse_overlap.assign(num_errors, 0);
            sparse_detector_fired.assign(num_detectors, 0);
            sparse_d2e.assign(num_detectors, {});
            sparse_mandatory_d2e.assign(num_detectors, {});
            sparse_reactivated_by_detector.assign(num_detectors, {});
            sparse_d2e_needs_full_rebuild = true;
        }

        // 5. Build deterministic detector orderings
        build_detector_orders();

        // 6. Allocate generation-stamped reusable buffers (Opt A)
        stamped_tuples.assign(num_errors, StampedTuple{});
        tuple_base_gen = 0;
        tuple_next_gen = 0;
        det_cost_cache.assign(num_detectors, 0.0);
        det_cost_gen.assign(num_detectors, 0);
        cur_cache_gen = 0;
    }

    CoreDecodeResult decode(const std::vector<int> &detections, double upper_bound = INF_COST) {
        CoreDecodeResult out;
        out.low_confidence = false;
        out.total_cost = 0.0;
        if (detections.empty()) return out;

        if (config.sparsify_errors) {
            build_sparse_d2e(detections);
        }
        const auto &active_d2e = config.sparsify_errors ? sparse_d2e : d2e;

        std::vector<size_t> best_errors;
        double best_cost = upper_bound;
        bool found_any = false;
        bool any_pruned = false;
        size_t total_pushed = 0;

        const size_t active_n_ord = std::min(detector_orders.size(), std::max<size_t>(1, config.num_det_orders));
        const size_t n_trials = config.beam_climbing
                                    ? std::max(static_cast<size_t>(config.det_beam + 1), active_n_ord)
                                    : active_n_ord;
        for (size_t trial = 0; trial < n_trials; ++trial) {
            size_t order_idx = trial % active_n_ord;
            size_t beam = config.beam_climbing ? (trial % static_cast<size_t>(config.det_beam + 1))
                                               : static_cast<size_t>(config.det_beam);
            std::vector<size_t> trial_errs;
            bool trial_low_conf = false;
            bool trial_pruned = false;
            size_t pushed = 0;
            // Admissible upper-bound pruning is mathematically exact when det_penalty == 0.0
            double trial_ub = (config.det_penalty == 0.0) ? best_cost : INF_COST;
            run_single_search(detections, order_idx, beam, active_d2e, trial_ub,
                              trial_errs, trial_low_conf, trial_pruned, pushed);
            total_pushed += pushed;
            if (trial_pruned) any_pruned = true;
            if (!trial_low_conf) {
                double c = cost_of_errors(trial_errs);
                if (c < best_cost) {
                    best_cost = c;
                    best_errors = std::move(trial_errs);
                    found_any = true;
                }
            }
        }

        out.pq_pushed_total = total_pushed;
        out.pruned_by_bound = any_pruned && !found_any;
        if (!found_any) {
            out.low_confidence = true;
            out.total_cost = INF_COST;
            return out;
        }
        out.low_confidence = false;
        out.predicted_errors = std::move(best_errors);
        out.total_cost = best_cost;
        out.flipped_observables = flipped_observables(out.predicted_errors);
        return out;
    }

    double cost_of_errors(const std::vector<size_t> &eids) const {
        double c = 0.0;
        for (size_t ei : eids) c += errors[ei].likelihood_cost;
        return c;
    }

    std::vector<int> flipped_observables(const std::vector<size_t> &eids) const {
        std::vector<uint8_t> parity(num_observables, 0);
        for (size_t ei : eids) {
            for (int o : errors[ei].observables) {
                if (o >= 0 && static_cast<size_t>(o) < num_observables) parity[o] ^= 1;
            }
        }
        std::vector<int> res;
        for (size_t o = 0; o < num_observables; ++o) {
            if (parity[o]) res.push_back(static_cast<int>(o));
        }
        return res;
    }

private:
    void build_detector_orders() {
        detector_orders.clear();
        size_t n_ord = std::max<size_t>(1, config.num_det_orders);
        detector_orders.reserve(n_ord);

        // Opt C: BFS reuses prebuilt sorted, deduplicated dneighbors directly (zero extra RAM copy).

        for (size_t oi = 0; oi < n_ord; ++oi) {
            std::vector<size_t> ord;
            if (config.order_method == DetOrderMethod::IndexAlternating) {
                ord.resize(num_detectors);
                // Alternate forward/reverse deterministically
                DetRng rng(config.det_order_seed + oi);
                bool rev = (oi & 1U) != 0U;
                if (oi >= 2) rev = (rng.next_u64() & 1ULL) != 0ULL;
                if (rev) {
                    for (size_t i = 0; i < num_detectors; ++i) ord[i] = num_detectors - 1 - i;
                } else {
                    std::iota(ord.begin(), ord.end(), 0);
                }
            } else {
                DetRng rng(config.det_order_seed + oi);
                ord.reserve(num_detectors);
                std::vector<uint8_t> vis(num_detectors, 0);
                std::vector<size_t> unvis(num_detectors), pos(num_detectors);
                std::iota(unvis.begin(), unvis.end(), 0);
                std::iota(pos.begin(), pos.end(), 0);
                auto mark = [&](size_t d) {
                    vis[d] = 1;
                    size_t p = pos[d];
                    size_t last = unvis.back();
                    unvis[p] = last;
                    pos[last] = p;
                    unvis.pop_back();
                };
                std::queue<size_t> q;
                while (!unvis.empty()) {
                    size_t start = unvis[rng.next_index(unvis.size())];
                    mark(start);
                    q.push(start);
                    ord.push_back(start);
                    while (!q.empty()) {
                        size_t cur = q.front();
                        q.pop();
                        auto nb = dneighbors[cur];
                        // Deterministic Fisher-Yates shuffle
                        for (size_t i = nb.size(); i > 1; --i) {
                            size_t j = rng.next_index(i);
                            std::swap(nb[i - 1], nb[j]);
                        }
                        for (int nxt_i : nb) {
                            size_t nxt = static_cast<size_t>(nxt_i);
                            if (!vis[nxt]) {
                                mark(nxt);
                                q.push(nxt);
                                ord.push_back(nxt);
                            }
                        }
                    }
                }
            }
            detector_orders.push_back(std::move(ord));
        }
    }

    // Division-free get_detcost (upstream PR #108)
    inline double get_detcost(size_t d, const std::vector<DetectorCostTuple> &tuples,
                              const std::vector<std::vector<int>> &active_d2e) const {
        double min_cost = INF_COST;
        uint32_t min_cnt = std::numeric_limits<uint32_t>::max();
        for (int ei : active_d2e[d]) {
            const ErrorCost &ec = error_costs[ei];
            if (ec.likelihood_cost * static_cast<double>(min_cnt) >=
                min_cost * static_cast<double>(ec.num_detectors)) {
                break;
            }
            const DetectorCostTuple &dct = tuples[ei];
            if (!dct.error_blocked) {
                double c = ec.likelihood_cost;
                if (c * static_cast<double>(min_cnt) < min_cost * static_cast<double>(dct.detectors_count)) {
                    min_cost = c;
                    min_cnt = dct.detectors_count;
                }
            }
        }
        return (min_cost / static_cast<double>(min_cnt)) + config.det_penalty;
    }

    void flip_detectors_and_block_errors(int64_t chain_idx, DynBitset &detectors,
                                         std::vector<DetectorCostTuple> &tuples,
                                         const std::vector<std::vector<int>> &active_d2e) const {
        int64_t w = chain_idx;
        while (w != -1) {
            const auto &node = error_chain_arena[static_cast<size_t>(w)];
            int ei = node.error_index;
            int min_d = node.min_detector;
            for (int oei : active_d2e[static_cast<size_t>(min_d)]) {
                tuples[oei].error_blocked = 1;
                if (oei == ei) break;
            }
            for (int d : edets[ei]) {
                detectors.flip(static_cast<size_t>(d));
            }
            w = node.parent_idx;
        }
    }

    inline void ensure_base(size_t ei) {
        auto &st = stamped_tuples[ei];
        if (st.base_gen != tuple_base_gen) {
            st.base_gen = tuple_base_gen;
            st.base_val = 0U;
        }
    }

    inline void bump_tuple_base_gen() {
        if (++tuple_base_gen == 0U) {
            for (auto &st : stamped_tuples) st.base_gen = 0U;
            tuple_base_gen = 1U;
        }
    }

    inline void bump_tuple_next_gen() {
        if (++tuple_next_gen == 0U) {
            for (auto &st : stamped_tuples) st.next_gen = 0U;
            tuple_next_gen = 1U;
        }
    }

    inline const std::vector<int> &get_eneighbors(size_t ei) {
        if (!eneighbors_ready[ei]) {
            if (++en_stamp_cur == 0U) {
                std::fill(en_stamp.begin(), en_stamp.end(), 0U);
                en_stamp_cur = 1U;
            }
            for (int d : edets[ei]) en_stamp[static_cast<size_t>(d)] = en_stamp_cur;
            auto &nb = eneighbors[ei];
            for (int d : edets[ei]) {
                for (int od : dneighbors[static_cast<size_t>(d)]) {
                    if (en_stamp[od] != en_stamp_cur) {
                        en_stamp[od] = en_stamp_cur;
                        nb.push_back(od);
                    }
                }
            }
            std::sort(nb.begin(), nb.end());
            eneighbors_ready[ei] = 1;
        }
        return eneighbors[ei];
    }

    inline void bump_cache_gen() {
        if (++cur_cache_gen == 0U) {
            std::fill(det_cost_gen.begin(), det_cost_gen.end(), 0U);
            cur_cache_gen = 1U;
        }
    }

    inline double get_detcost_base(size_t d, const std::vector<std::vector<int>> &active_d2e) const {
        double min_cost = INF_COST;
        uint32_t min_cnt = std::numeric_limits<uint32_t>::max();
        const uint32_t bg = tuple_base_gen;
        for (int ei : active_d2e[d]) {
            const ErrorCost &ec = error_costs[ei];
            if (ec.likelihood_cost * static_cast<double>(min_cnt) >=
                min_cost * static_cast<double>(ec.num_detectors)) {
                break;
            }
            const StampedTuple &st = stamped_tuples[ei];
            if (st.base_gen != bg) continue; // blocked=0, count=0 -> never improves finite min
            if (!(st.base_val & StampedTuple::NODE_BLK)) {
                uint32_t cnt = st.base_val & StampedTuple::CNT_MASK;
                double c = ec.likelihood_cost;
                if (c * static_cast<double>(min_cnt) < min_cost * static_cast<double>(cnt)) {
                    min_cost = c;
                    min_cnt = cnt;
                }
            }
        }
        return (min_cost / static_cast<double>(min_cnt)) + config.det_penalty;
    }

    inline double get_detcost_next(size_t d, const std::vector<std::vector<int>> &active_d2e) const {
        double min_cost = INF_COST;
        uint32_t min_cnt = std::numeric_limits<uint32_t>::max();
        const uint32_t bg = tuple_base_gen;
        const uint32_t ng = tuple_next_gen;
        for (int ei : active_d2e[d]) {
            const ErrorCost &ec = error_costs[ei];
            if (ec.likelihood_cost * static_cast<double>(min_cnt) >=
                min_cost * static_cast<double>(ec.num_detectors)) {
                break;
            }
            const StampedTuple &st = stamped_tuples[ei];
            uint32_t bv = (st.base_gen == bg) ? st.base_val : 0U;
            if (!(bv & (StampedTuple::NODE_BLK | StampedTuple::ITER_BLK))) {
                uint32_t cnt = (st.next_gen == ng) ? st.next_cnt : (bv & StampedTuple::CNT_MASK);
                double c = ec.likelihood_cost;
                if (c * static_cast<double>(min_cnt) < min_cost * static_cast<double>(cnt)) {
                    min_cost = c;
                    min_cnt = cnt;
                }
            }
        }
        return (min_cost / static_cast<double>(min_cnt)) + config.det_penalty;
    }

    void flip_detectors_and_block_errors_stamped(int64_t chain_idx, DynBitset &detectors,
                                                 const std::vector<std::vector<int>> &active_d2e) {
        int64_t w = chain_idx;
        while (w != -1) {
            const auto &node = error_chain_arena[static_cast<size_t>(w)];
            int ei = node.error_index;
            int min_d = node.min_detector;
            for (int oei : active_d2e[static_cast<size_t>(min_d)]) {
                ensure_base(static_cast<size_t>(oei));
                stamped_tuples[oei].base_val |= StampedTuple::NODE_BLK;
                if (oei == ei) break;
            }
            for (int d : edets[ei]) {
                detectors.flip(static_cast<size_t>(d));
            }
            w = node.parent_idx;
        }
    }

    void reactivate_sparse_error(int ei) {
        sparse_error_active[ei] = 1;
        sparse_activated_errors.push_back(ei);
        for (int d : edets[ei]) {
            if (sparse_reactivated_by_detector[d].empty()) {
                sparse_dirty_detectors.push_back(d);
            }
            sparse_reactivated_by_detector[d].push_back(ei);
        }
    }

    void build_sparse_d2e(const std::vector<int> &detections) {
        for (int ei : sparse_activated_errors) sparse_error_active[ei] = 0;
        sparse_activated_errors.clear();
        if (sparse_d2e_needs_full_rebuild) {
            for (size_t d = 0; d < num_detectors; ++d) {
                sparse_mandatory_d2e[d].clear();
                for (int ei : d2e[d]) {
                    if (sparse_error_active[ei]) sparse_mandatory_d2e[d].push_back(ei);
                }
                sparse_d2e[d] = sparse_mandatory_d2e[d];
            }
            sparse_d2e_needs_full_rebuild = false;
        } else {
            for (int d : sparse_dirty_detectors) {
                sparse_d2e[d] = sparse_mandatory_d2e[d];
            }
        }
        sparse_dirty_detectors.clear();

        sparse_touched_errors.clear();
        int max_ov = 0;
        for (int d : detections) {
            if (d < 0 || static_cast<size_t>(d) >= num_detectors || sparse_detector_fired[d]) continue;
            sparse_detector_fired[d] = 1;
            for (int ei : d2e[d]) {
                if (sparsify_is_optional[ei]) {
                    int ov = ++sparse_overlap[ei];
                    if (ov == 1) sparse_touched_errors.push_back(ei);
                    if (ov > max_ov) max_ov = ov;
                }
            }
        }
        for (int d : detections) {
            if (d >= 0 && static_cast<size_t>(d) < num_detectors) sparse_detector_fired[d] = 0;
        }

        size_t limit = std::min(static_cast<size_t>(config.sparsify_reactivate_limit),
                                sparse_touched_errors.size());
        if (limit == sparse_touched_errors.size()) {
            for (int ei : sparse_touched_errors) reactivate_sparse_error(ei);
        } else if (limit > 0) {
            sparse_overlap_counts.assign(static_cast<size_t>(max_ov + 1), 0);
            for (int ei : sparse_touched_errors) ++sparse_overlap_counts[sparse_overlap[ei]];
            int thresh = max_ov;
            size_t num_above = 0;
            while (thresh > 0 && num_above + sparse_overlap_counts[thresh] < limit) {
                num_above += sparse_overlap_counts[thresh];
                --thresh;
            }
            sparse_threshold_errors.clear();
            for (int ei : sparse_touched_errors) {
                if (sparse_overlap[ei] > thresh) reactivate_sparse_error(ei);
                else if (sparse_overlap[ei] == thresh) sparse_threshold_errors.push_back(ei);
            }
            size_t need = limit - num_above;
            auto react_less = [this](int a, int b) {
                const ErrorCost &ca = error_costs[a];
                const ErrorCost &cb = error_costs[b];
                if (ca.num_detectors != cb.num_detectors) return ca.num_detectors < cb.num_detectors;
                if (ca.likelihood_cost != cb.likelihood_cost) return ca.likelihood_cost < cb.likelihood_cost;
                return a < b;
            };
            if (need < sparse_threshold_errors.size()) {
                std::nth_element(sparse_threshold_errors.begin(),
                                 sparse_threshold_errors.begin() + need,
                                 sparse_threshold_errors.end(), react_less);
            }
            for (size_t i = 0; i < need && i < sparse_threshold_errors.size(); ++i) {
                reactivate_sparse_error(sparse_threshold_errors[i]);
            }
        }
        for (int ei : sparse_touched_errors) sparse_overlap[ei] = 0;

        auto d2e_less = [this](int a, int b) {
            return error_costs[a].min_cost < error_costs[b].min_cost ||
                   (error_costs[a].min_cost == error_costs[b].min_cost && a < b);
        };
        for (int d : sparse_dirty_detectors) {
            auto &re = sparse_reactivated_by_detector[d];
            std::sort(re.begin(), re.end(), d2e_less);
            sparse_d2e[d].resize(sparse_mandatory_d2e[d].size() + re.size());
            std::merge(sparse_mandatory_d2e[d].begin(), sparse_mandatory_d2e[d].end(),
                       re.begin(), re.end(), sparse_d2e[d].begin(), d2e_less);
            re.clear();
        }
    }

    void run_single_search(const std::vector<int> &detections, size_t order_idx, size_t detector_beam,
                           const std::vector<std::vector<int>> &active_d2e, double upper_bound,
                           std::vector<size_t> &out_errors, bool &low_conf, bool &pruned_by_bound,
                           size_t &num_pq_pushed) {
        const auto &det_at_pos = detector_orders[order_idx];
        out_errors.clear();
        low_conf = false;
        pruned_by_bound = false;
        num_pq_pushed = 0;

        error_chain_arena.clear();
        if (config.pqlimit < (1ULL << 24)) error_chain_arena.reserve(std::min<size_t>(config.pqlimit, 65536));

        std::priority_queue<SearchNode, std::vector<SearchNode>, std::greater<SearchNode>> pq;
        std::unordered_map<size_t, std::unordered_set<DynBitset, DynBitsetHash>> visited;

        DynBitset initial_dets(num_detectors);
        bump_tuple_base_gen();
        size_t init_nd = 0;
        for (int d : detections) {
            if (d < 0 || static_cast<size_t>(d) >= num_detectors) continue;
            if (!initial_dets.test(static_cast<size_t>(d))) {
                initial_dets.set(static_cast<size_t>(d));
                ++init_nd;
                for (int ei : active_d2e[static_cast<size_t>(d)]) {
                    ensure_base(static_cast<size_t>(ei));
                    ++stamped_tuples[ei].base_val;
                }
            }
        }
        double init_cost = 0.0;
        for (int d : detections) {
            if (d >= 0 && static_cast<size_t>(d) < num_detectors && initial_dets.test(static_cast<size_t>(d))) {
                init_cost += get_detcost_base(static_cast<size_t>(d), active_d2e);
            }
        }
        if (!std::isfinite(init_cost)) {
            low_conf = true;
            return;
        }
        if (init_cost >= upper_bound) {
            low_conf = true;
            pruned_by_bound = true;
            return;
        }

        size_t min_num_dets = init_nd;
        size_t max_num_dets = min_num_dets + detector_beam;

        pq.push({init_cost, min_num_dets, 0, -1});
        num_pq_pushed = 1;

        DynBitset detectors(num_detectors);
        DynBitset next_detectors(num_detectors);

        while (!pq.empty()) {
            const SearchNode node = pq.top();
            pq.pop();

            // Exact admissible upper-bound pruning: since pq is min-ordered by f = g + h <= opt_cost,
            // once f >= upper_bound, no remaining search state can beat upper_bound.
            if (node.cost >= upper_bound) {
                low_conf = true;
                pruned_by_bound = true;
                return;
            }
            if (node.num_dets > max_num_dets) continue;

            detectors = initial_dets;
            bump_tuple_base_gen();
            flip_detectors_and_block_errors_stamped(node.error_chain_idx, detectors, active_d2e);

            if (node.num_dets == 0) {
                out_errors.resize(node.depth);
                int64_t w = node.error_chain_idx;
                for (size_t i = 0; i < node.depth; ++i) {
                    out_errors[node.depth - 1 - i] = static_cast<size_t>(error_chain_arena[static_cast<size_t>(w)].error_index);
                    w = error_chain_arena[static_cast<size_t>(w)].parent_idx;
                }
                return;
            }

            if (config.no_revisit_dets && !visited[node.num_dets].insert(detectors).second) continue;

            if (node.num_dets < min_num_dets) {
                min_num_dets = node.num_dets;
                if (config.no_revisit_dets) {
                    for (size_t i = min_num_dets + detector_beam + 1; i <= max_num_dets; ++i) {
                        auto it = visited.find(i);
                        if (it != visited.end()) it->second.clear();
                    }
                }
                max_num_dets = std::min(max_num_dets, min_num_dets + detector_beam);
            }

            // Fast bitset scan for lit detectors
            for (size_t wi = 0; wi < detectors.words.size(); ++wi) {
                uint64_t w = detectors.words[wi];
                while (w) {
                    size_t d = (wi << 6) + static_cast<size_t>(__builtin_ctzll(w));
                    w &= (w - 1);
                    for (int ei : active_d2e[d]) {
                        ensure_base(static_cast<size_t>(ei));
                        ++stamped_tuples[ei].base_val;
                    }
                }
            }

            size_t min_detector = std::numeric_limits<size_t>::max();
            for (size_t pos = 0; pos < num_detectors; ++pos) {
                size_t d = det_at_pos[pos];
                if (detectors.test(d)) {
                    min_detector = d;
                    break;
                }
            }
            if (min_detector == std::numeric_limits<size_t>::max()) {
                low_conf = true;
                return;
            }

            bump_cache_gen();

            for (int ei : active_d2e[min_detector]) {
                ensure_base(static_cast<size_t>(ei));
                if (stamped_tuples[ei].base_val & StampedTuple::NODE_BLK) continue;

                // Accumulate ITER_BLK across active_d2e[min_detector] identically to 81b7989 next_tuples
                stamped_tuples[ei].base_val |= StampedTuple::ITER_BLK;
                bump_tuple_next_gen();

                next_detectors = detectors;
                double next_cost = node.cost + errors[ei].likelihood_cost;
                size_t next_num_dets = node.num_dets;

                for (int d : edets[ei]) {
                    next_detectors.flip(static_cast<size_t>(d));
                    int fired = next_detectors.test(static_cast<size_t>(d)) ? 1 : -1;
                    next_num_dets += static_cast<size_t>(fired);
                    for (int oei : active_d2e[static_cast<size_t>(d)]) {
                        auto &st = stamped_tuples[oei];
                        uint32_t bc = (st.base_gen == tuple_base_gen) ? (st.base_val & StampedTuple::CNT_MASK) : 0U;
                        if (st.next_gen != tuple_next_gen) {
                            st.next_gen = tuple_next_gen;
                            st.next_cnt = static_cast<uint32_t>(static_cast<int32_t>(bc) + fired);
                        } else {
                            st.next_cnt = static_cast<uint32_t>(static_cast<int32_t>(st.next_cnt) + fired);
                        }
                    }
                }

                if (next_num_dets > max_num_dets) continue;

                if (config.no_revisit_dets) {
                    auto it = visited.find(next_num_dets);
                    if (it != visited.end() && it->second.find(next_detectors) != it->second.end()) {
                        continue;
                    }
                }

                for (int d : edets[ei]) {
                    size_t du = static_cast<size_t>(d);
                    if (detectors.test(du)) {
                        if (det_cost_gen[du] != cur_cache_gen) {
                            det_cost_cache[du] = get_detcost_base(du, active_d2e);
                            det_cost_gen[du] = cur_cache_gen;
                        }
                        next_cost -= det_cost_cache[du];
                    } else {
                        next_cost += get_detcost_next(du, active_d2e);
                    }
                }

                for (int od : get_eneighbors(ei)) {
                    size_t odu = static_cast<size_t>(od);
                    if (!detectors.test(odu) || !next_detectors.test(odu)) continue;
                    if (det_cost_gen[odu] != cur_cache_gen) {
                        det_cost_cache[odu] = get_detcost_base(odu, active_d2e);
                        det_cost_gen[odu] = cur_cache_gen;
                    }
                    next_cost -= det_cost_cache[odu];
                    next_cost += get_detcost_next(odu, active_d2e);
                }

                if (!std::isfinite(next_cost) || next_cost >= upper_bound) continue;

                error_chain_arena.push_back({ei, static_cast<int>(min_detector), node.error_chain_idx});
                pq.push({next_cost, next_num_dets, node.depth + 1,
                         static_cast<int64_t>(error_chain_arena.size() - 1)});
                ++num_pq_pushed;

                if (num_pq_pushed > config.pqlimit) {
                    low_conf = true;
                    return;
                }
            }
        }
        low_conf = true;
    }
};

} // namespace bootloops_tesseract

#endif // BOOTLOOPS_TESSERACT_CORE_HPP
