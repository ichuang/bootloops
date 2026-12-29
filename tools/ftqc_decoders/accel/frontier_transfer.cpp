#include "frontier_streams.hpp"
// C++17, FLINT 3.4. Batch S1 mechanism transfer, target regrouping and
// round-to-nearest-even 2^-48 quantization. No BP or sector inference.
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/arb.h>
#include <flint/arf.h>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>
#include <limits>

struct Q {
    fmpq_t v;
    Q() { fmpq_init(v); }
    explicit Q(long n) { fmpq_init(v); fmpq_set_si(v, n, 1); }
    Q(const Q& x) { fmpq_init(v); fmpq_set(v, x.v); }
    Q& operator=(const Q& x) { if (this != &x) fmpq_set(v, x.v); return *this; }
    ~Q() { fmpq_clear(v); }
};
struct Z {
    fmpz_t v;
    Z() { fmpz_init(v); }
    ~Z() { fmpz_clear(v); }
    Z(const Z&) = delete;
    Z& operator=(const Z&) = delete;
};
static Q add(const Q& a, const Q& b) { Q r; fmpq_add(r.v, a.v, b.v); return r; }
static Q sub(const Q& a, const Q& b) { Q r; fmpq_sub(r.v, a.v, b.v); return r; }
static Q mul(const Q& a, const Q& b) { Q r; fmpq_mul(r.v, a.v, b.v); return r; }
static Q divq(const Q& a, const Q& b) { Q r; fmpq_div(r.v, a.v, b.v); return r; }
static bool zero(const Q& a) { return fmpq_is_zero(a.v); }
static bool one(const Q& a) { return fmpq_is_one(a.v); }
static Q read_probability(std::istream &input) {
    std::string n, d;
    // At most 1234 decimal digits in a 4096-bit component.
    if (!(input >> std::setw(1235) >> n) || n.size() > 1234 ||
        !(input >> std::setw(1235) >> d) || d.size() > 1234)
        throw std::runtime_error("missing or oversized probability");
    Q q;
    if (fmpz_set_str(fmpq_numref(q.v), n.c_str(), 10) ||
        fmpz_set_str(fmpq_denref(q.v), d.c_str(), 10) ||
        fmpz_sgn(fmpq_numref(q.v)) < 0 || fmpz_sgn(fmpq_denref(q.v)) <= 0 ||
        fmpz_cmp(fmpq_numref(q.v), fmpq_denref(q.v)) > 0)
        throw std::runtime_error("invalid probability");
    if (fmpz_bits(fmpq_denref(q.v)) > 4096) throw std::runtime_error("oversized probability");
    fmpq_canonicalise(q.v);
    return q;
}
static size_t read_size(std::istream &input, size_t maximum) {
    std::string s;
    if (!(input >> std::setw(8) >> s) || s.size() > 7)
        throw std::runtime_error("missing or oversized size");
    size_t value = 0;
    for (char c : s) {
        if (c < '0' || c > '9' || static_cast<size_t>(c - '0') > maximum ||
            value > (maximum - static_cast<size_t>(c - '0')) / 10)
            throw std::runtime_error("invalid size");
        value = value * 10 + static_cast<size_t>(c - '0');
        if (value > maximum) throw std::runtime_error("size limit");
    }
    return value;
}
static std::vector<size_t> read_group(std::istream &input, size_t n, std::vector<bool>& seen) {
    size_t count = read_size(input, n);
    std::vector<size_t> group;
    group.reserve(count);
    for (size_t k = 0; k < count; ++k) {
        size_t i = read_size(input, n); // n itself is invalid, including when n is zero.
        if (i >= n || seen[i]) throw std::runtime_error("invalid or repeated index");
        seen[i] = true;
        group.push_back(i);
    }
    return group;
}
static Q factor(const Q& p) { return sub(Q(1), mul(Q(2), p)); }
static Q parity(const std::vector<Q>& p, const std::vector<size_t>& group) {
    Q prod(1);
    for (size_t i : group) prod = mul(prod, factor(p[i]));
    return divq(sub(Q(1), prod), Q(2));
}
static void transfer(const std::vector<Q>& prior, std::vector<Q>& out,
                     const std::vector<size_t>& group, const Q& q) {
    std::vector<Q> factors;
    factors.reserve(group.size());
    Q product(1);
    size_t zeros = 0;
    for (size_t i : group) {
        factors.push_back(factor(prior[i]));
        if (zero(factors.back())) ++zeros;
        else product = mul(product, factors.back());
    }
    Q odd = divq(sub(Q(1), zeros ? Q(0) : product), Q(2));
    if (zero(odd) || one(odd)) return;
    for (size_t k = 0; k < group.size(); ++k) {
        Q rest;
        if (!zeros) rest = divq(product, factors[k]);
        else if (zeros == 1 && zero(factors[k])) rest = product;
        Q other = divq(sub(Q(1), rest), Q(2));
        Q a = divq(mul(q, sub(Q(1), other)), odd);
        Q b = divq(mul(sub(Q(1), q), other), sub(Q(1), odd));
        out[group[k]] = mul(prior[group[k]], add(a, b));
    }
}
static std::string quantized(const Q& p) {
    Z numerator, quotient, remainder, twice;
    fmpz_mul_2exp(numerator.v, fmpq_numref(p.v), 48);
    fmpz_fdiv_qr(quotient.v, remainder.v, numerator.v, fmpq_denref(p.v));
    fmpz_mul_2exp(twice.v, remainder.v, 1);
    int cmp = fmpz_cmp(twice.v, fmpq_denref(p.v));
    if (cmp > 0 || (cmp == 0 && fmpz_is_odd(quotient.v))) fmpz_add_ui(quotient.v, quotient.v, 1);
    char* str = fmpz_get_str(nullptr, 10, quotient.v);
    if (!str) throw std::runtime_error("allocation failure");
    std::string result(str);
    flint_free(str);
    return result;
}
// The ball computation is only an accelerator: any unresolved deterministic
// parity or rounding boundary causes the entire request to use exact rationals.
struct B {
    arb_t v;
    B() { arb_init(v); }
    B(const B& x) { arb_init(v); arb_set(v, x.v); }
    B& operator=(const B& x) { if (this != &x) arb_set(v, x.v); return *this; }
    ~B() { arb_clear(v); }
};
struct Source { Q q; std::vector<size_t> group; };
static constexpr slong ball_prec = 128;
static B ball(const Q& q) { B r; arb_set_fmpq(r.v, q.v, ball_prec); return r; }
static B bfactor(const B& p) {
    B r;
    arb_mul_2exp_si(r.v, p.v, 1);
    arb_neg(r.v, r.v);
    arb_add_ui(r.v, r.v, 1, ball_prec);
    return r;
}
static B bodd(const B& product) {
    B r;
    arb_neg(r.v, product.v);
    arb_add_ui(r.v, r.v, 1, ball_prec);
    arb_mul_2exp_si(r.v, r.v, -1);
    return r;
}
static bool ball_quantized(const B& p, std::string& result) {
    B shifted;
    arb_mul_2exp_si(shifted.v, p.v, 48);
    B half;
    arb_one(half.v);
    arb_mul_2exp_si(half.v, half.v, -1);
    arb_add(shifted.v, shifted.v, half.v, ball_prec);
    arf_t lo, hi;
    arf_init(lo); arf_init(hi);
    arb_get_interval_arf(lo, hi, shifted.v, ball_prec);
    Z a, b;
    bool finite = arf_is_finite(lo) && arf_is_finite(hi);
    if (finite) {
        arf_get_fmpz(a.v, lo, ARF_RND_FLOOR);
        arf_get_fmpz(b.v, hi, ARF_RND_FLOOR);
    }
    // An integer lower bound could itself be an exact half-way value.
    bool certain = finite && !arf_is_int(lo) && fmpz_equal(a.v, b.v);
    arf_clear(lo); arf_clear(hi);
    if (!certain) return false;
    char* str = fmpz_get_str(nullptr, 10, a.v);
    if (!str) throw std::runtime_error("allocation failure");
    result = str;
    flint_free(str);
    return true;
}
static bool fast_request(const std::vector<Q>& priors,
                         const std::vector<Source>& sources,
                         const std::vector<std::vector<size_t>>& targets,
                         std::vector<std::string>& result) {
    std::vector<B> p;
    p.reserve(priors.size());
    for (const Q& q : priors) p.push_back(ball(q));
    std::vector<B> updated = p;
    for (const Source& source : sources) {
        const auto& group = source.group;
        // Prefix and suffix products avoid division by 1-2p, including zero.
        std::vector<B> prefix(group.size() + 1);
        arb_one(prefix[0].v);
        for (size_t k = 0; k < group.size(); ++k) {
            B f = bfactor(p[group[k]]);
            arb_mul(prefix[k + 1].v, prefix[k].v, f.v, ball_prec);
        }
        B odd = bodd(prefix.back());
        B even;
        arb_neg(even.v, odd.v);
        arb_add_ui(even.v, even.v, 1, ball_prec);
        if (arb_contains_zero(odd.v) || arb_contains_zero(even.v)) return false;
        B q = ball(source.q), qeven;
        arb_neg(qeven.v, q.v);
        arb_add_ui(qeven.v, qeven.v, 1, ball_prec);
        B suffix;
        arb_one(suffix.v);
        for (size_t k = group.size(); k-- > 0;) {
            B rest, other, other_even, a, b, sum;
            arb_mul(rest.v, prefix[k].v, suffix.v, ball_prec);
            other = bodd(rest);
            arb_neg(other_even.v, other.v);
            arb_add_ui(other_even.v, other_even.v, 1, ball_prec);
            arb_mul(a.v, q.v, other_even.v, ball_prec);
            arb_div(a.v, a.v, odd.v, ball_prec);
            arb_mul(b.v, qeven.v, other.v, ball_prec);
            arb_div(b.v, b.v, even.v, ball_prec);
            arb_add(sum.v, a.v, b.v, ball_prec);
            arb_mul(updated[group[k]].v, p[group[k]].v, sum.v, ball_prec);
            B f = bfactor(p[group[k]]);
            arb_mul(suffix.v, suffix.v, f.v, ball_prec);
        }
    }
    result.clear();
    result.reserve(targets.size());
    for (const auto& group : targets) {
        B product;
        arb_one(product.v);
        for (size_t i : group) {
            B f = bfactor(updated[i]);
            arb_mul(product.v, product.v, f.v, ball_prec);
        }
        B odd = bodd(product);
        std::string value;
        if (!ball_quantized(odd, value)) return false;
        result.push_back(value);
    }
    return true;
}
void gfi::run_transfer(std::istream &input, std::ostream &output) {
    constexpr size_t max_columns = size_t(1) << 20;
    while (input >> std::ws && input.peek() != std::char_traits<char>::eof()) {
        size_t n = read_size(input, max_columns);
        size_t ns = read_size(input, max_columns);
        size_t nt = read_size(input, max_columns);
        std::vector<Q> priors;
        priors.reserve(n);
        for (size_t i = 0; i < n; ++i) priors.push_back(read_probability(input));
        std::vector<bool> seen_source(n, false), seen_target(n, false);
        std::vector<Source> sources;
        sources.reserve(ns);
        for (size_t g = 0; g < ns; ++g) {
            Source source;
            source.q = read_probability(input);
            source.group = read_group(input, n, seen_source);
            sources.push_back(source);
        }
        std::vector<std::vector<size_t>> targets;
        targets.reserve(nt);
        for (size_t g = 0; g < nt; ++g)
            targets.push_back(read_group(input, n, seen_target));
        std::vector<std::string> result;
        if (!fast_request(priors, sources, targets, result)) {
            std::vector<Q> updated = priors;
            for (const Source& source : sources)
                transfer(priors, updated, source.group, source.q);
            result.clear();
            result.reserve(nt);
            for (const auto& group : targets)
                result.push_back(quantized(parity(updated, group)));
        }
        for (size_t g = 0; g < nt; ++g) {
            if (g) output << ' ';
            output << result[g];
        }
        output << '\n';
    }
}

#ifndef GFI_LIBRARY
int main() {
    try {
        gfi::run_transfer(std::cin, std::cout);
    } catch (const std::exception& e) {
        std::cerr << "invalid input: " << e.what() << '\n';
        return 1;
    }
}
#endif
