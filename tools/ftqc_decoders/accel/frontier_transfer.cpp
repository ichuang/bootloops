// C++17, FLINT 3.4. Batch S1 mechanism transfer, target regrouping and
// round-to-nearest-even 2^-48 quantization. No BP or sector inference.
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <iostream>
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
static Q read_probability() {
    std::string n, d;
    if (!(std::cin >> n >> d)) throw std::runtime_error("missing probability");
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
static size_t read_size(size_t maximum) {
    std::string s;
    if (!(std::cin >> s) || s.empty()) throw std::runtime_error("missing size");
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
static std::vector<size_t> read_group(size_t n, std::vector<bool>& seen) {
    size_t count = read_size(n);
    std::vector<size_t> group;
    group.reserve(count);
    for (size_t k = 0; k < count; ++k) {
        size_t i = read_size(n); // n itself is invalid, including when n is zero.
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
int main() {
    try {
        constexpr size_t max_columns = size_t(1) << 20;
        while (std::cin >> std::ws && std::cin.peek() != std::char_traits<char>::eof()) {
            size_t n = read_size(max_columns);
            size_t ns = read_size(max_columns);
            size_t nt = read_size(max_columns);
            std::vector<Q> priors;
            priors.reserve(n);
            for (size_t i = 0; i < n; ++i) priors.push_back(read_probability());
            std::vector<Q> updated = priors;
            std::vector<bool> seen_source(n, false), seen_target(n, false);
            for (size_t g = 0; g < ns; ++g) {
                Q q = read_probability();
                auto group = read_group(n, seen_source);
                transfer(priors, updated, group, q);
            }
            std::vector<std::string> result;
            result.reserve(nt);
            for (size_t g = 0; g < nt; ++g) {
                auto group = read_group(n, seen_target);
                result.push_back(quantized(parity(updated, group)));
            }
            for (size_t g = 0; g < nt; ++g) {
                if (g) std::cout << ' ';
                std::cout << result[g];
            }
            std::cout << '\n';
        }
    } catch (const std::exception& e) {
        std::cerr << "invalid input: " << e.what() << '\n';
        return 1;
    }
}
