#ifndef GFI_FRONTIER_SUFFIX_HPP
#define GFI_FRONTIER_SUFFIX_HPP

// Include after Column and log_units have been declared by the caller.
#include "frontier_mass.hpp"
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace gfi {
namespace suffix_detail {
using Table = std::map<cpp_int, Dyadic>;
using Guide = std::pair<cpp_int, cpp_int>;

// Python's _nearest preserves a carry as (2^63, e), rather than
// renormalizing that exact representation to (2^62, e+1).
inline Dyadic nearest_u128(unsigned __int128 m, __int128 e) {
    if (!m) return {};
    std::uint64_t hi = static_cast<std::uint64_t>(m >> 64);
    unsigned bits = hi ? 64 + detail::bits(hi) : detail::bits(static_cast<std::uint64_t>(m));
    if (bits > 63) {
        unsigned shift = bits - 63;
        unsigned __int128 q = m >> shift;
        unsigned __int128 rem = m - (q << shift);
        unsigned __int128 half = static_cast<unsigned __int128>(1) << (shift - 1);
        if (rem > half || (rem == half && (q & 1))) ++q;
        m = q; e += shift;
    }
    return {static_cast<std::uint64_t>(m), detail::exponent(e)};
}

inline Dyadic normalize(Dyadic x) {
    if (!x.m) return {};
    unsigned n = detail::bits(x.m);
    if (n < 63) {
        unsigned shift = 63 - n;
        return {x.m << shift, detail::exponent(static_cast<__int128>(x.e) - shift)};
    }
    if (n == 64 && (x.m & 1) == 0)
        return {x.m >> 1, detail::exponent(static_cast<__int128>(x.e) + 1)};
    return x;
}
inline Dyadic add(Dyadic a, Dyadic b) {
    if (!a.m) return normalize(b);
    if (!b.m) return normalize(a);
    __int128 ta = static_cast<__int128>(a.e) + detail::bits(a.m);
    __int128 tb = static_cast<__int128>(b.e) + detail::bits(b.m);
    __int128 scale = (ta > tb ? ta : tb) - 66;
    unsigned __int128 total = 0;
    bool sticky = false;
    for (Dyadic x : {a, b}) {
        __int128 delta = static_cast<__int128>(x.e) - scale;
        if (delta >= 0) total += static_cast<unsigned __int128>(x.m) << static_cast<unsigned>(delta);
        else if (-delta >= detail::bits(x.m)) sticky = true;
        else {
            unsigned shift = static_cast<unsigned>(-delta);
            auto q = x.m >> shift;
            total += q;
            sticky |= x.m != (q << shift);
        }
    }
    // At most one term loses bits: the highest term has at most 64 bits,
    // while scale leaves at least two guard bits below it.
    if (sticky) { total = (total << 1) | 1; --scale; }
    return nearest_u128(total, scale);
}

// Scale a dyadic by an exact rational and round once to nearest, ties even.
// cpp_int is required for arbitrary input rational components.
inline Dyadic product(Dyadic x, const cpp_int& n, const cpp_int& d) {
    if (!x.m || n == 0) return {};
    cpp_int numerator = cpp_int(x.m) * n;
    __int128 k = static_cast<__int128>(boost::multiprecision::msb(numerator)) -
                 static_cast<__int128>(boost::multiprecision::msb(d));
    if (k >= 0) { if (numerator < (d << static_cast<std::size_t>(k))) --k; }
    else { if ((numerator << static_cast<std::size_t>(-k)) < d) --k; }
    __int128 e = k - 62;
    cpp_int scaled_n = numerator, scaled_d = d;
    if (e >= 0) scaled_d <<= static_cast<std::size_t>(e);
    else scaled_n <<= static_cast<std::size_t>(-e);
    cpp_int q = scaled_n / scaled_d, r = scaled_n % scaled_d;
    if (2*r > scaled_d || (2*r == scaled_d && (q & 1) != 0)) ++q;
    return {q.convert_to<std::uint64_t>(), detail::exponent(static_cast<__int128>(x.e) + e)};
}
}

// guides[i] maps each block touched by columns[i].h to its exact q=n/d.
// Replaces columns[i].updates with the sparse suffix tables scored by the
// caller's log_units(Dyadic), in the original sweep order.
template<class Column>
void guided_suffix(std::vector<Column>& columns,
                   const std::vector<std::map<cpp_int, std::pair<cpp_int, cpp_int>>>& guides) {
    using namespace suffix_detail;
    if (guides.size() != columns.size()) throw std::invalid_argument("guide length mismatch");
    std::set<cpp_int> blocks;
    cpp_int union_h = 0;
    for (std::size_t i = 0; i < columns.size(); ++i) {
        union_h |= columns[i].h;
        for (const auto& entry : guides[i]) {
            const cpp_int& mask = entry.first;
            const cpp_int& n = entry.second.first;
            const cpp_int& d = entry.second.second;
            if (mask <= 0 || (mask & columns[i].h) == 0 || n < 0 || d <= 0 || n > d)
                throw std::invalid_argument("invalid guide");
            cpp_int t = mask; unsigned pop = 0;
            while (t != 0) { t &= t - 1; if (++pop > 4) throw std::invalid_argument("invalid block"); }
            blocks.insert(mask);
        }
    }
    cpp_int covered = 0;
    for (const auto& mask : blocks) {
        if ((covered & mask) != 0) throw std::invalid_argument("overlapping blocks");
        covered |= mask;
    }
    if (covered != union_h) throw std::invalid_argument("incomplete block partition");
    std::map<cpp_int, Table> current;
    for (const auto& mask : blocks) current[mask].emplace(0, Dyadic{1,0});
    for (std::size_t i = columns.size(); i-- > 0;) {
        auto& updates = columns[i].updates;
        updates.clear();
        cpp_int touched = 0;
        for (const auto& entry : guides[i]) {
            const cpp_int& mask = entry.first;
            touched |= mask & columns[i].h;
            const cpp_int mu = mask & columns[i].h;
            const cpp_int& n = entry.second.first;
            const cpp_int& d = entry.second.second;
            const Table& table = current.at(mask);
            auto& scores = updates[mask];
            std::set<cpp_int> patterns;
            for (const auto& item : table) {
                scores.emplace(item.first, log_units(item.second));
                patterns.insert(item.first); patterns.insert(item.first ^ mu);
            }
            Table next;
            for (const auto& pattern : patterns) {
                auto a = table.find(pattern), b = table.find(pattern ^ mu);
                Dyadic x{}, y{};
                if (a != table.end()) x = product(a->second, d-n, d);
                if (b != table.end()) y = product(b->second, n, d);
                if (x.m || y.m) next.emplace(pattern, add(x,y));
            }
            current[mask] = std::move(next);
        }
        if (touched != columns[i].h) throw std::invalid_argument("missing block guide");
    }
}
} // namespace gfi
#endif
