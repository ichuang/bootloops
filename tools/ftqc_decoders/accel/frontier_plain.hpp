#ifndef GFI_PLAIN_FAST_HPP
#define GFI_PLAIN_FAST_HPP

#include <array>
#include <limits>
#include <unordered_map>

// This path is used only for plain, non-Arb sweeps. The caller performs all
// input validation and closure construction before invoking it.
namespace plain_fast {
template <size_t N> struct Key {
    std::array<uint64_t, N> h{};
    uint64_t label = 0;
    bool operator==(const Key& b) const { return label == b.label && h == b.h; }
    bool operator<(const Key& b) const {
        for (size_t i = N; i-- > 0;) if (h[i] != b.h[i]) return h[i] < b.h[i];
        return label < b.label;
    }
};
// A collision only triggers an exact key comparison. Unsigned wrapping
// is intentional and confined to the lookup fingerprint.
static uint64_t mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
struct RowTable { bool present[2] = {}; int64_t score[2] = {}; };
struct Update { unsigned row; RowTable table; bool active; };
struct Step {
    std::vector<unsigned> flipped, closed;
    uint64_t label, delta = 0;
    std::vector<Update> updates;
    gfi::Mass weights[2];
};
template <size_t N> struct State { Key<N> key; uint64_t fingerprint; int64_t estimate; gfi::Mass mass; };

static bool bit(const uint64_t* words, unsigned row) {
    return (words[row / 64] >> (row % 64)) & 1;
}
static int64_t scale(int64_t x) {
    __int128 n = __int128(x) * 4;
    bool neg = n < 0; if (neg) n = -n;
    __int128 q = n / 5, r = n % 5;
    if (2*r > 5 || (2*r == 5 && (q & 1))) ++q;
    return static_cast<int64_t>(neg ? -q : q);
}

template <size_t N>
static bool run(std::ostream &output, const std::vector<Column>& columns, const cpp_int& syndrome,
                unsigned cap, unsigned window) {
    std::vector<Step> steps;
    steps.reserve(columns.size());
    cpp_int budget = 0, seen = 0;
    const cpp_int limit = std::numeric_limits<int64_t>::max() / 16;
    for (const auto& c : columns) {
        Step step;
        step.label = c.label.convert_to<uint64_t>();
        for (cpp_int h = c.h; h != 0; h &= h - 1)
            step.flipped.push_back(boost::multiprecision::lsb(h));
        for (cpp_int h = c.close; h != 0; h &= h - 1)
            step.closed.push_back(boost::multiprecision::lsb(h));
        for (auto r : step.flipped) step.delta ^= mix(r);
        for (uint64_t x = step.label; x; x &= x-1) step.delta ^= mix(4096 + __builtin_ctzll(x));
        seen |= c.h;
        for (const auto& u : c.updates) {
            if (u.first == 0 || (u.first & (u.first - 1)) != 0) return false;
            Update update{};
            update.row = boost::multiprecision::lsb(u.first);
            for (const auto& v : u.second) {
                unsigned b;
                if (v.first == 0) b = 0;
                else if (v.first == u.first) b = 1;
                else return false;
                cpp_int absval = v.second;
                if (absval < 0) absval = -absval;
                budget += absval;
                if (budget > limit) return false;
                update.table.present[b] = true;
                update.table.score[b] = v.second.convert_to<int64_t>();
            }
            update.active = !(u.second.size() == 1 && u.second.begin()->first == 0 && u.second.begin()->second == 0);
            step.updates.push_back(update);
        }
        step.weights[0] = gfi::Mass::ratio(c.d-c.n,c.d);
        step.weights[1] = gfi::Mass::ratio(c.n,c.d);
        steps.push_back(std::move(step));
    }
    std::vector<State<N>> states;
    if ((syndrome & ~seen) == 0) {
        State<N> s{};
        cpp_int h = syndrome;
        for (size_t i = 0; i < N; ++i) {
            s.key.h[i] = (h & std::numeric_limits<uint64_t>::max()).convert_to<uint64_t>();
            h >>= 64;
        }
        s.mass = gfi::Mass::ratio(1,1); states.push_back(s);
    }
    std::array<const RowTable*, N * 64> active{};
    uint64_t transitions = 0, peak = 0, total = 0, processed = 0;
    bool truncated = false;
    std::vector<State<N>> children;
    // The initial syndrome is common to all states. Hash the difference
    // from it, updating by XOR on every selected fault.
    std::vector<int> index;
    for (const auto& step : steps) {
        if (states.empty()) break;
        std::vector<std::pair<unsigned, const RowTable*>> old;
        for (const auto& u : step.updates) {
            if (active[u.row]) old.emplace_back(u.row, active[u.row]);
            active[u.row] = u.active ? &u.table : nullptr;
        }
        children.clear();
        children.reserve(states.size() * 2);
        size_t slots=4;
        while (slots < 4*states.size()) slots *= 2;
        index.assign(slots,-1);
        transitions += 2 * states.size();
        for (const auto& parent : states) {
            int64_t base = parent.estimate;
            for (const auto& u : old) {
                unsigned b = bit(parent.key.h.data(), u.first);
                if (!u.second->present[b]) throw std::out_of_range("missing old row pattern");
                base -= u.second->score[b];
            }
            for (unsigned b = 0; b < 2; ++b) {
                if (!step.weights[b].lower.m) continue;
                Key<N> key = parent.key;
                if (b) {
                    for (unsigned row : step.flipped) key.h[row / 64] ^= uint64_t(1) << (row % 64);
                    key.label ^= step.label;
                }
                bool valid = true;
                for (unsigned row : step.closed) if (bit(key.h.data(), row)) { valid = false; break; }
                if (!valid) continue;
                int64_t score = base;
                for (const auto& u : step.updates) if (u.active) {
                    unsigned pattern = bit(key.h.data(), u.row);
                    if (!u.table.present[pattern]) { valid = false; break; }
                    score += u.table.score[pattern];
                }
                if (!valid) continue;
                gfi::Mass mass = parent.mass * step.weights[b];
                uint64_t hash = parent.fingerprint ^ (b ? step.delta : 0);
                size_t slot=hash & (slots-1);
                while (index[slot]>=0 && !(children[index[slot]].key==key))
                    slot=(slot+1)&(slots-1);
                if (index[slot]<0) {
                    index[slot]=static_cast<int>(children.size());
                    children.push_back({key,hash,score,mass});
                } else {
                    auto& child = children[index[slot]];
                    if (child.estimate != score) throw std::logic_error("inconsistent score");
                    child.mass = child.mass + mass;
                }
            }
        }
        struct Ranked { int64_t score; size_t index; };
        std::vector<Ranked> ranked;
        ranked.reserve(children.size());
        for (size_t i = 0; i < children.size(); ++i) {
            cpp_int log = log_units(children[i].mass.lower);
            // The input bounds make this true, but retain an explicit check.
            cpp_int sum = log + scale(children[i].estimate);
            if (sum < std::numeric_limits<int64_t>::min() || sum > std::numeric_limits<int64_t>::max()) return false;
            ranked.push_back({sum.convert_to<int64_t>(), i});
        }
        auto better = [&](const Ranked& a, const Ranked& b) {
            return a.score != b.score ? a.score > b.score : children[a.index].key < children[b.index].key;
        };
        if (!ranked.empty()) {
            int64_t best = std::max_element(ranked.begin(), ranked.end(),
                [](const Ranked& a, const Ranked& b) { return a.score < b.score; })->score;
            __int128 cutoff = __int128(best) - __int128(window) * 65536;
            auto end = std::partition(ranked.begin(), ranked.end(), [&](const Ranked& r) { return __int128(r.score) >= cutoff; });
            if (static_cast<size_t>(end - ranked.begin()) > cap) {
                truncated = true;
                std::nth_element(ranked.begin(), ranked.begin() + cap, end, better);
                end = ranked.begin() + cap;
            }
            ranked.erase(end, ranked.end());
        }
        std::sort(ranked.begin(), ranked.end(), [&](const Ranked& a, const Ranked& b) {
            return children[a.index].key < children[b.index].key;
        });
        states.clear(); states.reserve(ranked.size());
        for (const auto& r : ranked) states.push_back(std::move(children[r.index]));

        peak = std::max(peak, static_cast<uint64_t>(states.size()));
        total += states.size(); ++processed;
    }
    std::map<uint64_t, gfi::Mass> labels;
    for (const auto& state : states) labels[state.key.label] = state.mass;
    output << transitions << ' ' << peak << ' ' << total << ' ' << processed << ' ' << (truncated ? 1 : 0) << ' ' << labels.size();
    for (const auto& item : labels) {
        const auto& m = item.second;
        output << ' ' << item.first << ' ' << m.lower.m << ' ' << m.lower.e << ' ' << m.upper.m << ' ' << m.upper.e;
    }
    output << '\n';
    return true;
}
} // namespace plain_fast

static bool try_plain_fast(std::ostream &output, const std::vector<Column>& columns, const cpp_int& syndrome,
                           unsigned cap, unsigned window) {
    if (!fits(syndrome, 4096)) return false;
    unsigned bits = syndrome == 0 ? 0 : boost::multiprecision::msb(syndrome) + 1;
    for (const auto& c : columns) {
        if (!fits(c.h,4096) || !fits(c.close,4096) || !fits(c.label,64)) return false;
        if (c.h != 0) bits = std::max<unsigned>(bits, boost::multiprecision::msb(c.h) + 1);
        for (const auto& u : c.updates) {
            if (!fits(u.first,4096)) return false;
            if (u.first != 0) bits = std::max<unsigned>(bits, boost::multiprecision::msb(u.first) + 1);
        }
    }
    if (bits <= 64) return plain_fast::run<1>(output, columns, syndrome, cap, window);

    if (bits <= 256) return plain_fast::run<4>(output, columns, syndrome, cap, window);

    if (bits <= 1024) return plain_fast::run<16>(output, columns, syndrome, cap, window);
    if (bits <= 2048) return plain_fast::run<32>(output, columns, syndrome, cap, window);
    return plain_fast::run<64>(output, columns, syndrome, cap, window);
}
#endif
