#ifndef GFI_FRONTIER_BP_HPP
#define GFI_FRONTIER_BP_HPP

// Flooding BP over sparse columns. LLRs are signed integers in units of 2^-16;
// positive values favor zero. Input priors must already be quantized and clipped.
// Output messages preserve the order of each input column. Duplicate incidences,
// invalid syndrome bits, and out-of-range inputs are rejected. SP requires a
// GFI_ARB build linked with FLINT/Arb; unresolved rounding throws, never guesses.
#include <algorithm>
#include <cstdint>
#include <limits>
#include <memory>
#include <unordered_map>
#include <stdexcept>
#include <utility>
#include <vector>
#ifdef GFI_ARB
#include <flint/arb.h>
#include <flint/arf.h>
#include <flint/fmpz.h>
#endif

namespace gfi_bp {
constexpr int32_t scale = 1 << 16;
constexpr int32_t limit = 32 * scale;
enum class Algorithm { min_sum, sp };
struct Result {
    std::vector<std::vector<int32_t>> messages;
    std::vector<int32_t> posterior;
    std::vector<uint8_t> decisions;
    bool syndrome_valid;
    bool confidence_gate; // syndrome-valid and every |posterior| >= 3/2
};
inline int32_t clip(int64_t x) {
    return static_cast<int32_t>(std::max<int64_t>(-limit, std::min<int64_t>(limit, x)));
}
// Nonnegative numerator; exact nearest integer with ties to even.
inline int64_t round_even(uint64_t n, uint64_t d) {
    uint64_t q = n / d, r = n % d;
    return static_cast<int64_t>(q + (r > d-r || (r == d-r && (q & 1))));
}
inline int32_t damp(int32_t raw, int32_t old, uint32_t num, uint32_t den) {
    int64_t n = int64_t(num)*raw + int64_t(den-num)*old;
    return clip(n < 0 ? -round_even(uint64_t(-n), den) : round_even(uint64_t(n), den));
}
#ifdef GFI_ARB
namespace detail {
struct Ball {
    arb_t v;
    Ball() { arb_init(v); }
    ~Ball() { arb_clear(v); }
    Ball(const Ball&) = delete;
    Ball& operator=(const Ball&) = delete;
};
// All operands are exact lattice points. Arb encloses the whole expression;
// rounding is accepted only when both endpoints round to the same integer.
// Cache is owned by one run; no state is shared between threads. Once full,
// unseen values are computed directly. Precision is part of the cache key.
using TanhCache = std::unordered_map<uint64_t, std::unique_ptr<Ball>>;
// Only reuse an answer when the complete Arb enclosure is identical. This
// preserves the precision escalation and the endpoint-rounding decision.
struct SpWorkspace {
    struct Rounded { Ball input; slong precision = 0; int32_t value = 0; };
    static constexpr size_t rounded_capacity = 64;
    std::unique_ptr<Rounded[]> rounded{new Rounded[rounded_capacity]};
    size_t rounded_size = 0, rounded_next = 0, capacity = 0;
    std::unique_ptr<Ball[]> factors, prefix, suffix;
    void reserve(size_t n) {
        if (n <= capacity) return;
        factors.reset(new Ball[n]); prefix.reset(new Ball[n+1]); suffix.reset(new Ball[n+1]);
        capacity = n;
    }
};
inline std::vector<int32_t> sp_all(const std::vector<int32_t>& vals, TanhCache& cache, SpWorkspace& work) {
    const size_t n = vals.size();
    std::vector<int32_t> result(n, 0);
    std::vector<uint8_t> done(n, 0);
    if (n == 1) { result[0] = limit; return result; }
    // 2*atanh(tanh(|x|/2)) = |x| exactly.
    if (n == 2) { result[0] = std::abs(vals[1]); result[1] = std::abs(vals[0]); return result; }
    size_t remaining = n;
    work.reserve(n);
    auto& factors = work.factors; auto& prefix = work.prefix; auto& suffix = work.suffix;
    // Reuse endpoint temporaries across all edges and precision attempts.
    arf_t lo, hi; arf_init(lo); arf_init(hi);
    fmpz_t a, b; fmpz_init(a); fmpz_init(b);
    for (slong prec = 64; prec <= 4096 && remaining; prec *= 2) {
        Ball x, prod, one, y; arb_one(one.v); arb_one(prefix[0].v); arb_one(suffix[n].v);
        for (size_t i = 0; i < n; ++i) {
            const int32_t magnitude = std::abs(vals[i]);
            const uint64_t key = (uint64_t(prec) << 32) | uint32_t(magnitude);
            auto found = cache.find(key);
            if (found != cache.end()) {
                arb_set(factors[i].v, found->second->v);
            } else {
                arb_set_si(x.v, magnitude); arb_mul_2exp_si(x.v, x.v, -17);
                arb_tanh(factors[i].v, x.v, prec);
                if (cache.size() < 4096) {
                    auto value = std::make_unique<Ball>();
                    arb_set(value->v, factors[i].v);
                    cache.emplace(key, std::move(value));
                }
            }
            arb_mul(prefix[i+1].v, prefix[i].v, factors[i].v, prec);
        }
        for (size_t i = n; i-- > 0;) arb_mul(suffix[i].v, suffix[i+1].v, factors[i].v, prec);
        for (size_t i = 0; i < n; ++i) if (!done[i]) {
            arb_mul(prod.v, prefix[i].v, suffix[i+1].v, prec);
            if (!arb_lt(prod.v, one.v)) continue;
            bool cached = false;
            for (size_t k = 0; k < work.rounded_size; ++k) {
                if (work.rounded[k].precision == prec && arb_equal(prod.v, work.rounded[k].input.v)) {
                    result[i] = work.rounded[k].value;
                    done[i] = 1; --remaining; cached = true; break;
                }
            }
            if (cached) continue;
            arb_atanh(y.v, prod.v, prec); arb_mul_2exp_si(y.v, y.v, 17);
            arb_get_interval_arf(lo, hi, y.v, prec);
            arf_get_fmpz(a, lo, ARF_RND_NEAR); arf_get_fmpz(b, hi, ARF_RND_NEAR);
            if (fmpz_equal(a,b)) {
                result[i] = fmpz_cmp_si(a, limit) >= 0 ? limit : static_cast<int32_t>(fmpz_get_si(a));
                done[i] = 1; --remaining;
                auto& entry = work.rounded[work.rounded_next];
                arb_set(entry.input.v, prod.v); entry.precision = prec; entry.value = result[i];
                work.rounded_next = (work.rounded_next + 1) % SpWorkspace::rounded_capacity;
                work.rounded_size = std::min(work.rounded_size + 1, SpWorkspace::rounded_capacity);
            }
        }
    }
    fmpz_clear(a); fmpz_clear(b); arf_clear(lo); arf_clear(hi);
    if (remaining) throw std::runtime_error("SP rounding unresolved at 4096 bits");
    return result;
}
}
#endif
inline Result run(const std::vector<std::vector<uint32_t>>& columns,
                  const std::vector<int32_t>& priors,
                  const std::vector<uint8_t>& syndrome, size_t iterations,
                  Algorithm algorithm = Algorithm::sp,
                  uint32_t damping_num = 1, uint32_t damping_den = 1) {
    if (columns.size() != priors.size() || !damping_den || damping_num > damping_den)
        throw std::invalid_argument("invalid BP dimensions or damping");
    if (columns.size() > (1u << 20) || syndrome.size() > (1u << 16))
        throw std::invalid_argument("BP dimensions exceed limits");
    for (auto b : syndrome) if (b > 1) throw std::invalid_argument("invalid syndrome");
    for (auto p : priors) if (p < -limit || p > limit) throw std::invalid_argument("prior LLR not clipped");
#ifndef GFI_ARB
    if (algorithm == Algorithm::sp) throw std::runtime_error("SP requires GFI_ARB");
#endif
    struct Edge { uint32_t col, slot; };
    std::vector<std::vector<Edge>> rows(syndrome.size());
    Result out; out.messages.resize(columns.size());
    size_t edge_count = 0;
    for (size_t j = 0; j < columns.size(); ++j) {
        auto copy = columns[j]; std::sort(copy.begin(), copy.end());
        if (std::adjacent_find(copy.begin(), copy.end()) != copy.end())
            throw std::invalid_argument("duplicate check in column");
        if (columns[j].size() > (1u << 24) - edge_count) throw std::invalid_argument("too many incidences");
        edge_count += columns[j].size();
        out.messages[j].assign(columns[j].size(), 0);
        for (size_t k = 0; k < columns[j].size(); ++k) {
            auto r = columns[j][k]; if (r >= rows.size()) throw std::invalid_argument("invalid check index");
            rows[r].push_back({static_cast<uint32_t>(j), static_cast<uint32_t>(k)});
        }
    }
#ifdef GFI_ARB
    detail::TanhCache tanh_cache;
    tanh_cache.reserve(4096);
    detail::SpWorkspace sp_work;
#endif
    auto variable = out.messages;
    auto next = out.messages;
    std::vector<int32_t> vals;
    for (size_t iter = 0; iter < iterations; ++iter) {
        for (size_t j = 0; j < columns.size(); ++j) {
            int64_t sum = priors[j]; for (auto v : out.messages[j]) sum += v;
            for (size_t k = 0; k < columns[j].size(); ++k) variable[j][k] = clip(sum - out.messages[j][k]);
        }
        for (size_t r = 0; r < rows.size(); ++r) {
            const auto& edges = rows[r]; vals.clear(); vals.reserve(edges.size());
            int negatives = syndrome[r], min1 = limit+1, min2 = limit+1; size_t minindex = 0;
            for (size_t i = 0; i < edges.size(); ++i) {
                auto e = edges[i]; int32_t v = variable[e.col][e.slot]; vals.push_back(v); negatives += v < 0;
                int a = std::abs(v); if (a < min1) { min2 = min1; min1 = a; minindex = i; } else if (a < min2) min2 = a;
            }
#ifdef GFI_ARB
            std::vector<int32_t> sp_values;
            if (algorithm == Algorithm::sp && !edges.empty()) sp_values = detail::sp_all(vals, tanh_cache, sp_work);
#endif
            for (size_t i = 0; i < edges.size(); ++i) {
                int mag;
                if (algorithm == Algorithm::min_sum) {
                    mag = edges.size() == 1 ? limit : static_cast<int>(round_even(3u * (i == minindex ? min2 : min1), 4));
                } else {
#ifdef GFI_ARB
                    mag = sp_values[i];
#else
                    throw std::runtime_error("SP requires GFI_ARB");
#endif
                }
                auto e = edges[i]; int32_t raw = ((negatives - (vals[i] < 0)) & 1) ? -mag : mag;
                next[e.col][e.slot] = damp(raw, out.messages[e.col][e.slot], damping_num, damping_den);
            }
        }
        out.messages.swap(next);
    }
    out.posterior.resize(columns.size()); out.decisions.resize(columns.size());
    std::vector<uint8_t> observed(syndrome.size(), 0); bool confident = true;
    for (size_t j = 0; j < columns.size(); ++j) {
        int64_t sum = priors[j]; for (auto v : out.messages[j]) sum += v;
        out.posterior[j] = clip(sum); out.decisions[j] = out.posterior[j] < 0;
        confident &= std::abs(out.posterior[j]) >= 3*scale/2;
        if (out.decisions[j]) for (auto r : columns[j]) observed[r] ^= 1;
    }
    out.syndrome_valid = observed == syndrome; out.confidence_gate = out.syndrome_valid && confident;
    return out;
}
} // namespace gfi_bp
#endif
