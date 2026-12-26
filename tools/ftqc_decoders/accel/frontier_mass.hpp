#ifndef GFI_FRONTIER_MASS_HPP
#define GFI_FRONTIER_MASS_HPP

#include <boost/multiprecision/cpp_int.hpp>
#include <cstdint>
#include <limits>
#include <initializer_list>
#include <new>
#include <stdexcept>
#include <string>
#include <utility>
#ifdef GFI_ARB
#include <flint/arb.h>
#include <flint/arf.h>
#include <flint/fmpz.h>
#include <flint/flint.h>
#endif

namespace gfi {
using boost::multiprecision::cpp_int;

struct Dyadic { std::uint64_t m = 0; std::int64_t e = 0; };

namespace detail {
inline std::int64_t exponent(__int128 e) {
    if (e < std::numeric_limits<std::int64_t>::min() ||
        e > std::numeric_limits<std::int64_t>::max())
        throw std::overflow_error("dyadic exponent overflow");
    return static_cast<std::int64_t>(e);
}
inline unsigned bits(std::uint64_t x) {
    return x ? 64U - static_cast<unsigned>(__builtin_clzll(x)) : 0U;
}
inline Dyadic round(cpp_int m, __int128 e, bool up) {
    if (m < 0) throw std::invalid_argument("negative mass");
    if (m == 0) return {};
    auto n = boost::multiprecision::msb(m) + 1;
    if (n > 63) {
        auto shift = n - 63;
        cpp_int q = m >> shift;
        bool rem = m != (q << shift);
        m = q + (up && rem ? 1 : 0);
        e += shift;
        if (boost::multiprecision::msb(m) + 1 > 63) { m >>= 1; ++e; }
    }
    return {m.convert_to<std::uint64_t>(), exponent(e)};
}
inline Dyadic round_u128(unsigned __int128 m, __int128 e, bool up) {
    if (!m) return {};
    std::uint64_t high = static_cast<std::uint64_t>(m >> 64);
    unsigned n = high ? 64U + bits(high) : bits(static_cast<std::uint64_t>(m));
    if (n > 63) {
        unsigned shift = n - 63;
        unsigned __int128 q = m >> shift;
        bool rem = m != (q << shift);
        m = q + (up && rem ? 1 : 0);
        e += shift;
        if (m >= (static_cast<unsigned __int128>(1) << 63)) { m >>= 1; ++e; }
    }
    return {static_cast<std::uint64_t>(m), exponent(e)};
}
inline Dyadic ratio(const cpp_int& n, const cpp_int& d, bool up) {
    if (n < 0 || d <= 0) throw std::invalid_argument("invalid nonnegative rational");
    if (n == 0) return {};
    const auto nb = boost::multiprecision::msb(n) + 1;
    const auto db = boost::multiprecision::msb(d) + 1;
    __int128 k = static_cast<__int128>(nb) - static_cast<__int128>(db);
    if (k >= 0) { if (n < (d << static_cast<std::size_t>(k))) --k; }
    else { if ((n << static_cast<std::size_t>(-k)) < d) --k; }
    __int128 e = k - 62;
    cpp_int numerator = n, denominator = d;
    if (e >= 0) denominator <<= static_cast<std::size_t>(e);
    else numerator <<= static_cast<std::size_t>(-e);
    cpp_int q = numerator / denominator;
    if (up && numerator % denominator != 0) ++q;
    return round(q, e, up);
}
inline Dyadic add(Dyadic a, Dyadic b, bool up) {
    if (!a.m) return b;
    if (!b.m) return a;
    __int128 topa = static_cast<__int128>(a.e) + bits(a.m);
    __int128 topb = static_cast<__int128>(b.e) + bits(b.m);
    __int128 scale = (topa > topb ? topa : topb) - 65;
    unsigned __int128 total = 0;
    bool sticky = false;
    for (Dyadic x : {a, b}) {
        __int128 delta = static_cast<__int128>(x.e) - scale;
        if (delta >= 0) total += static_cast<unsigned __int128>(x.m) << static_cast<unsigned>(delta);
        else if (-delta >= bits(x.m)) sticky = true;
        else {
            unsigned s = static_cast<unsigned>(-delta);
            std::uint64_t q = x.m >> s;
            total += q;
            sticky |= (x.m != (q << s));
        }
    }
    if (sticky) { total = (total << 1) | 1; --scale; }
    return round_u128(total, scale, up);
}
inline Dyadic multiply(Dyadic a, Dyadic b, bool up) {
    if (!a.m || !b.m) return {};
    return round_u128(static_cast<unsigned __int128>(a.m) * b.m,
                      static_cast<__int128>(a.e) + b.e, up);
}
}

struct Mass {
    Dyadic lower, upper;
    static Mass ratio(const cpp_int& n, const cpp_int& d) {
        return {detail::ratio(n, d, false), detail::ratio(n, d, true)};
    }
    friend Mass operator+(const Mass& a, const Mass& b) {
        return {detail::add(a.lower, b.lower, false), detail::add(a.upper, b.upper, true)};
    }
    friend Mass operator*(const Mass& a, const Mass& b) {
        return {detail::multiply(a.lower, b.lower, false), detail::multiply(a.upper, b.upper, true)};
    }
};

#ifdef GFI_ARB
// Raw Arb components may have signed and arbitrarily large mantissas/exponents.
struct RawDyadic { cpp_int m, e; };
struct RawBall { RawDyadic midpoint, radius; };
namespace detail {
inline void set_fmpz(fmpz_t out, const cpp_int& n) {
    std::string s = n.convert_to<std::string>();
    if (fmpz_set_str(out, s.c_str(), 10) != 0) throw std::runtime_error("fmpz conversion failed");
}
inline cpp_int get_fmpz(const fmpz_t n) {
    char* s = fmpz_get_str(nullptr, 10, n);
    if (!s) throw std::bad_alloc();
    try { cpp_int result(s); flint_free(s); return result; }
    catch (...) { flint_free(s); throw; }
}
inline RawDyadic raw_arf(const arf_t x) {
    if (!arf_is_finite(x)) throw std::overflow_error("non-finite Arb component");
    fmpz_t m, e; fmpz_init(m); fmpz_init(e);
    try {
        arf_get_fmpz_2exp(m, e, x);
        RawDyadic result{get_fmpz(m), get_fmpz(e)};
        fmpz_clear(m); fmpz_clear(e); return result;
    } catch (...) { fmpz_clear(m); fmpz_clear(e); throw; }
}
}
class Ball {
    arb_t value_;
    inline static thread_local slong precision_ = 64;
public:
    Ball() { arb_init(value_); }
    Ball(const Ball& other) { arb_init(value_); arb_set(value_, other.value_); }
    Ball(Ball&& other) noexcept { arb_init(value_); arb_swap(value_, other.value_); }
    Ball& operator=(const Ball& other) { if (this != &other) arb_set(value_, other.value_); return *this; }
    Ball& operator=(Ball&& other) noexcept { if (this != &other) arb_swap(value_, other.value_); return *this; }
    ~Ball() { arb_clear(value_); }
    static void set_precision(slong bits) {
        if (bits < 2) throw std::invalid_argument("precision must be at least 2");
        precision_ = bits;
    }
    static slong precision() { return precision_; }
    static Ball ratio(const cpp_int& n, const cpp_int& d) {
        if (n < 0 || d <= 0) throw std::invalid_argument("invalid nonnegative rational");
        fmpz_t fn, fd; fmpz_init(fn); fmpz_init(fd);
        try {
            detail::set_fmpz(fn, n); detail::set_fmpz(fd, d);
            Ball a, b, result;
            arb_set_fmpz(a.value_, fn); arb_set_fmpz(b.value_, fd);
            arb_div(result.value_, a.value_, b.value_, precision_);
            fmpz_clear(fn); fmpz_clear(fd); return result;
        } catch (...) { fmpz_clear(fn); fmpz_clear(fd); throw; }
    }
    friend Ball operator+(const Ball& a, const Ball& b) {
        Ball r; arb_add(r.value_, a.value_, b.value_, precision_); return r;
    }
    friend Ball operator*(const Ball& a, const Ball& b) {
        Ball r; arb_mul(r.value_, a.value_, b.value_, precision_); return r;
    }
    RawBall raw() const {
        arb_t mid, rad; arb_init(mid); arb_init(rad);
        try {
            arb_get_mid_arb(mid, value_); arb_get_rad_arb(rad, value_);
            RawBall result{detail::raw_arf(arb_midref(mid)), detail::raw_arf(arb_midref(rad))};
            arb_clear(mid); arb_clear(rad); return result;
        } catch (...) { arb_clear(mid); arb_clear(rad); throw; }
    }
};
#endif
}
#endif
