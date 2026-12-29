#include "frontier_mass.hpp"
#include "frontier_streams.hpp"
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include <memory>
#include <fstream>
#include <cstdlib>
#include <limits>
#include <filesystem>
#include <sstream>
#include <fcntl.h>
#include <unistd.h>

using gfi::cpp_int;
using Key = std::pair<cpp_int, cpp_int>;
using Table = std::map<cpp_int, cpp_int>;
struct Column { cpp_int h, label, n, d, close; std::map<cpp_int, Table> updates; };
struct Value {
#ifdef RG1_WITNESS
    bool witness_valid = false;
    int64_t witness_cost = 0;
    std::shared_ptr<const std::vector<unsigned>> witness;
#endif
    cpp_int estimate = 0;
    gfi::Mass mass;
#ifdef GFI_ARB
    gfi::Ball ball;
#endif
};

static cpp_int integer(const std::string& s, bool nonnegative = true) {
    if (s.empty()) throw std::runtime_error("empty integer");
    std::size_t i = s[0] == '-' ? 1 : 0;
    if (i == s.size() || (nonnegative && i)) throw std::runtime_error("invalid integer");
    cpp_int v = 0;
    for (; i < s.size(); ++i) {
        if (s[i] < '0' || s[i] > '9') throw std::runtime_error("invalid integer");
        v *= 10; v += s[i] - '0';
    }
    return s[0] == '-' ? -v : v;
}
// 65536 bits need at most 19729 decimal digits. Read a sentinel
// character past the allowed width so an overlong field cannot split.
static std::string token(std::istream &input, int limit = 19730) {
    std::string s;
    if (!(input >> std::setw(limit + 1) >> s)) throw std::runtime_error("unexpected end of input");
    if (s.size() > static_cast<size_t>(limit)) throw std::runtime_error("oversized integer token");
    return s;
}
static cpp_int probability_part(std::istream &input) { return integer(token(input, 1234)); }
static cpp_int readint(std::istream &input, bool nonnegative = true) { return integer(token(input), nonnegative); }
static unsigned size_limit(const cpp_int& x, unsigned max) {
    if (x < 0 || x > max) throw std::runtime_error("integer out of range");
    return x.convert_to<unsigned>();
}
static bool fits(const cpp_int& x, unsigned n) { return x == 0 || boost::multiprecision::msb(x) < n; }

// Round a signed rational to nearest integer, ties to even.
static cpp_int nearest(cpp_int n, const cpp_int& d) {
    bool neg = n < 0; if (neg) n = -n;
    cpp_int q = n / d, r = n % d;
    if (2 * r > d || (2 * r == d && (q & 1) != 0)) ++q;
    if (neg) q = -q;
    return q;
}
static std::pair<cpp_int, cpp_int> ln_bounds(const cpp_int& num, const cpp_int& den, unsigned bits) {
    cpp_int a = num - den, b = num + den, aa = a*a, bb = b*b;
    cpp_int acc = 0, u = a, v = b;
    for (unsigned k = 0; k < bits / 3 + 2; ++k) {
        acc += (u << (bits + 1)) / (v * (2*k + 1));
        u *= aa; v *= bb;
    }
    return {acc, acc + bits / 3 + 3};
}
// Lower bound for log(m / base) in Q62, base <= m <= 2*base.
// z=(m-base)/(m+base) <= 1/3. Truncating z and z^2 costs <1 and
// <2 units respectively. Each odd power has error <4 by induction
// (previous error/9 + 2 + 1). The 22 terms thus lose <220 units
// after division and doubling. The omitted tail costs <1 more.
using Wide = unsigned __int128;
static uint64_t fast_log(uint64_t m, uint64_t base) {
    uint64_t z = (Wide(m - base) << 62) / (m + base);
    uint64_t zz = Wide(z) * z >> 62;
    uint64_t acc = 0, power = z;
    for (unsigned i = 1; i <= 43 && power; i += 2) {
        acc += power / i;
        power = Wide(power) * zz >> 62;
    }
    return 2 * acc;
}
static __int128 lattice(__int128 x) {
    bool negative = x < 0;
    Wide a = negative ? -x : x;
    Wide q = a >> 46;
    Wide r = a & ((Wide(1) << 46) - 1);
    Wide half = Wide(1) << 45;
    __int128 y = q + (r > half || (r == half && (q & 1)));
    return negative ? -y : y;
}
static cpp_int log_units(gfi::Dyadic x) {
    if (!x.m) throw std::runtime_error("log of zero");
    if (x.m == (uint64_t(1) << 63)) { x.m >>= 1; x.e = gfi::detail::exponent(__int128(x.e) + 1); }
    unsigned shift = gfi::detail::bits(x.m) - 1;
    static const uint64_t ln2 = fast_log(2, 1);
    __int128 power = __int128(x.e) + shift;
    __int128 center = fast_log(x.m, uint64_t(1) << shift) + power * ln2;
    __int128 low = lattice(center + (power < 0 ? power * 256 : 0));
    __int128 high = lattice(center + 256 + (power > 0 ? power * 256 : 0));
    if (low == high && low >= INT64_MIN && low <= INT64_MAX)
        return static_cast<int64_t>(low);
    static thread_local std::map<std::pair<std::uint64_t,std::int64_t>, cpp_int> cache;
    auto key = std::make_pair(x.m, x.e);
    auto found = cache.find(key); if (found != cache.end()) return found->second;
    unsigned s = gfi::detail::bits(x.m) - 1;
    for (unsigned b : {64U, 96U, 160U, 320U, 640U}) {
        auto v = ln_bounds(cpp_int(x.m), cpp_int(1) << s, b);
        auto l2 = ln_bounds(2, 1, b);
        cpp_int exponent = cpp_int(x.e) + s;
        cpp_int a = l2.first * exponent, c = l2.second * exponent;
        cpp_int lo = nearest((v.first + std::min(a,c)) << 16, cpp_int(1) << b);
        cpp_int hi = nearest((v.second + std::max(a,c)) << 16, cpp_int(1) << b);
        if (lo == hi) {
            if (cache.size() >= 65536) cache.clear();
            cache.emplace(key, lo); return lo;
        }
    }
    throw std::runtime_error("ambiguous logarithm");
}
#include "frontier_suffix.hpp"

static Value weight(const cpp_int& n, const cpp_int& d, bool ball) {
    Value v; v.mass = gfi::Mass::ratio(n,d);
#ifdef GFI_ARB
    if (ball) v.ball = gfi::Ball::ratio(n,d);
#else
    (void)ball;
#endif
    return v;
}
static Value multiply(const Value& a, const Value& b, bool ball) {
    Value v; v.mass = a.mass * b.mass;
#ifdef GFI_ARB
    if (ball) v.ball = a.ball * b.ball;
#else
    (void)ball;
#endif
    return v;
}
static void add(Value& a, const Value& b, bool ball) {
    a.mass = a.mass + b.mass;
#ifdef GFI_ARB
    if (ball) a.ball = a.ball + b.ball;
#else
    (void)ball;
#endif
}
#include "frontier_plain.hpp"
static void run_case(std::istream &input, std::ostream &output, unsigned n, cpp_int syndrome,
                     unsigned cap, unsigned window, unsigned precision, unsigned mode,
                     std::istream *costs, std::ostream *witness) {
    bool guided = mode != 0;
#ifdef RG1_WITNESS
    bool witness_mode = costs != nullptr;
    std::vector<int64_t> witness_costs;
    if (witness_mode) {
        if (!guided) throw std::runtime_error("witness requires guided mode");
        std::string tok;
        while (*costs >> tok) {
            if (witness_costs.size() >= n || tok.size() > 20) throw std::runtime_error("invalid witness cost count or token");
            cpp_int v = integer(tok, false);
            if (v < std::numeric_limits<int64_t>::min() || v > std::numeric_limits<int64_t>::max())
                throw std::runtime_error("witness cost out of range");
            witness_costs.push_back(v.convert_to<int64_t>());
        }
        if (!costs->eof() || witness_costs.size() != n) throw std::runtime_error("invalid witness cost file");
    }
#else
    (void)costs;
    (void)witness;
#endif
#ifndef GFI_ARB
    if (precision) throw std::runtime_error("Arb support not compiled");
#else
    if (precision) gfi::Ball::set_precision(precision);
#endif
    bool ball = precision != 0;
    std::vector<Column> columns(n);
    std::uint64_t incidences = 0;
    std::vector<std::map<cpp_int, std::pair<cpp_int, cpp_int>>> guides(mode == 2 ? n : 0);
    for (auto& col : columns) {
        col.h = readint(input); col.label = readint(input); col.n = probability_part(input); col.d = probability_part(input);
        if (!fits(col.h, 65536) || !fits(col.label, 64) || !fits(col.n, 4096) || !fits(col.d, 4096) || col.d == 0 || col.n > col.d) throw std::runtime_error("invalid column");
        cpp_int h = col.h; while (h != 0) { h &= h-1; if (++incidences > (1U << 24)) throw std::runtime_error("too many incidences"); }
        unsigned count = size_limit(readint(input), 65536);
        for (unsigned j = 0; j < count; ++j) {
            cpp_int mask = readint(input);
            if (mode == 2) {
                cpp_int qn = probability_part(input), qd = probability_part(input);
                if (mask == 0 || !fits(mask,65536) || qd == 0 || !fits(qd,4096) || qn>qd ||
                    !guides[&col - columns.data()].emplace(mask, std::make_pair(qn,qd)).second)
                    throw std::runtime_error("invalid guide entry");
                continue;
            }
            unsigned k = size_limit(readint(input), 16);
            if (mask == 0 || !fits(mask,65536) || (mask & col.h) == 0) throw std::runtime_error("invalid update mask");
            cpp_int t = mask; unsigned pop = 0; while (t != 0) { t &= t-1; ++pop; }
            if (pop > 4 || (!guided && pop != 1)) throw std::runtime_error("invalid block");
            Table table;
            for (unsigned z = 0; z < k; ++z) {
                cpp_int pattern = readint(input), score = readint(input, false);
                if ((pattern & mask) != pattern || !table.emplace(pattern, score).second) throw std::runtime_error("invalid pattern");
            }
            if (!col.updates.emplace(mask, std::move(table)).second) throw std::runtime_error("duplicate update");
        }
    }
    if (mode == 2) gfi::guided_suffix(columns, guides);
    // Every step must update precisely the blocks touched by its column.
    // Then all other block scores are constant across either branch.
    cpp_int assigned = 0;
    std::map<cpp_int, bool> known;
    for (const auto& col : columns) {
        cpp_int covered = 0;
        for (const auto& u : col.updates) {
            if (known.emplace(u.first, true).second) {
                if ((assigned & u.first) != 0) throw std::runtime_error("overlapping blocks");
                assigned |= u.first;
            }
            covered |= u.first;
        }
        if ((covered & col.h) != col.h) throw std::runtime_error("missing block");
    }
    cpp_int seen = 0;
    for (auto it = columns.rbegin(); it != columns.rend(); ++it) { it->close = it->h & ~seen; seen |= it->h; }
    if (!guided && !ball && try_plain_fast(output, columns, syndrome, cap, window)) return;
    std::map<Key, Value> states;
    if ((syndrome & ~seen) == 0) {
        Value initial = weight(1,1,ball);
#ifdef RG1_WITNESS
        initial.witness_valid = witness_mode;
        if (witness_mode) initial.witness = std::make_shared<const std::vector<unsigned>>();
#endif
        states.emplace(Key{syndrome,0}, std::move(initial));
    }
    std::map<cpp_int, Table> active;
    std::uint64_t transitions = 0, peak = 0, total = 0, processed = 0;
    bool truncated = false;
    for (const auto& col : columns) {
        if (states.empty()) break;
        using Update = std::pair<cpp_int, Table>;
        std::vector<Update> old;
        std::vector<const cpp_int*> changed;
        for (const auto& u : col.updates) {
            auto prior = active.find(u.first);
            if (prior != active.end()) {
                old.emplace_back(u.first, std::move(prior->second));
                active.erase(prior);
            }
            if (u.second.size() != 1 || u.second.begin()->first != 0 || u.second.begin()->second != 0) {
                active.emplace(u.first,u.second);
                changed.push_back(&u.first);
            }
        }
        std::vector<std::pair<const cpp_int*, const Table*>> fresh;
        for (auto b : changed) fresh.emplace_back(b, &active.at(*b));
        Value weights[2] = {weight(col.d-col.n,col.d,ball), weight(col.n,col.d,ball)};
        std::map<Key, Value> children;
        transitions += 2 * states.size();
        for (const auto& parent : states) {
            cpp_int base = parent.second.estimate;
            for (const auto& u : old) base -= u.second.at(parent.first.first & u.first);
            for (unsigned bit = 0; bit < 2; ++bit) {
                Key key = parent.first;
                if (bit) { key.first ^= col.h; key.second ^= col.label; }
                if ((key.first & col.close) != 0 || !weights[bit].mass.lower.m) continue;
                cpp_int score = base;
                bool supported = true;
                for (const auto& u : fresh) {
                    auto at = u.second->find(key.first & *u.first);
                    if (at == u.second->end()) { supported = false; break; }
                    score += at->second;
                }
                if (!supported) continue;
                Value child = multiply(parent.second, weights[bit], ball);
                child.estimate = score;
#ifdef RG1_WITNESS
                if (witness_mode) {
                    if (!parent.second.witness_valid) throw std::logic_error("missing parent witness");
                    child.witness_valid = true;
                    child.witness_cost = parent.second.witness_cost;
                    child.witness = parent.second.witness;
                    if (bit) {
                        int64_t sum;
                        if (__builtin_add_overflow(child.witness_cost, witness_costs[processed], &sum))
                            throw std::runtime_error("witness cost overflow");
                        child.witness_cost = sum;
                        if (child.witness->size() >= 16384) throw std::runtime_error("witness path exceeds 16384 selected columns");
                        auto next = std::make_shared<std::vector<unsigned>>(*child.witness);
                        next->push_back(static_cast<unsigned>(processed));
                        child.witness = std::move(next);
                    }
                }
#endif
                auto pos = children.try_emplace(std::move(key),std::move(child));
                if (!pos.second) {
                    if (pos.first->second.estimate != score) throw std::logic_error("inconsistent score");
#ifdef RG1_WITNESS
                    if (witness_mode && child.witness_cost < pos.first->second.witness_cost) {
                        pos.first->second.witness_cost = child.witness_cost;
                        pos.first->second.witness = child.witness;
                    }
#endif
                    add(pos.first->second, child, ball);
                }
            }
        }
        struct Ranked { cpp_int negscore; decltype(children)::iterator item; };
        std::vector<Ranked> ranked;
        ranked.reserve(children.size());
        for (auto it = children.begin(); it != children.end(); ++it) {
            auto& child = *it;
            cpp_int estimate = child.second.estimate;
            if (!guided) estimate = nearest(4 * estimate, 5);
            ranked.push_back({-(log_units(child.second.mass.lower) + estimate), it});
        }
        // Select by total rank but keep the state map in ascending key order.
        // Erasing other nodes preserves all iterators to survivors, and avoids
        // a full sort plus a second allocation for every retained key.
        auto better = [](const Ranked& a, const Ranked& b) {
            return a.negscore != b.negscore ? a.negscore < b.negscore : a.item->first < b.item->first;
        };
        if (!ranked.empty()) {
            const cpp_int cutoff = std::min_element(ranked.begin(), ranked.end(), better)->negscore
                                  + cpp_int(window) * 65536;
            auto end = std::partition(ranked.begin(), ranked.end(),
                                      [&](const Ranked& a) { return a.negscore <= cutoff; });
            if (static_cast<size_t>(end - ranked.begin()) > cap) {
                truncated = true;
                std::nth_element(ranked.begin(), ranked.begin() + cap, end, better);
                end = ranked.begin() + cap;
            }
            for (auto it = end; it != ranked.end(); ++it) children.erase(it->item);
        }
        states.swap(children);
        peak = std::max(peak, static_cast<std::uint64_t>(states.size()));
        total += states.size(); ++processed;
    }
    std::map<cpp_int, Value> labels;
    for (auto& state : states) labels[state.first.second] = std::move(state.second);
    output << transitions << ' ' << peak << ' ' << total << ' ' << processed << ' ' << (truncated ? 1 : 0) << ' ' << labels.size();
    for (const auto& item : labels) {
        const auto& m = item.second.mass;
        output << ' ' << item.first << ' ' << m.lower.m << ' ' << m.lower.e << ' ' << m.upper.m << ' ' << m.upper.e;
#ifdef GFI_ARB
        if (ball) { auto raw = item.second.ball.raw(); output << ' ' << raw.midpoint.m << ' ' << raw.midpoint.e << ' ' << raw.radius.m << ' ' << raw.radius.e; }
#endif
    }
    output << '\n';
#ifdef RG1_WITNESS
    if (witness_mode) {
        auto &out = *witness;
        out << "RG1W 1 " << labels.size() << '\n';
        for (const auto& item : labels) {
            if (!item.second.witness_valid) throw std::logic_error("missing final witness");
            const auto& path = *item.second.witness;
            out << item.first << ' ' << item.second.witness_cost << ' ' << path.size();
            for (auto i : path) out << ' ' << i;
            out << '\n';
        }
        if (!out) throw std::runtime_error("witness formatting failed");
    }
#endif
}

void gfi::run_sweep(std::istream &input, std::ostream &output, std::istream *costs,
                    std::ostream *witness) {
    if (!!costs != !!witness) throw std::runtime_error("witness requires cost and output streams");
#ifndef RG1_WITNESS
    if (costs) throw std::runtime_error("witness support not compiled");
#endif
    bool first = true;
    while (input >> std::ws && input.peek() != std::char_traits<char>::eof()) {
        if (costs && !first) throw std::runtime_error("witness mode supports one case per call");
        first = false;
        const unsigned n = size_limit(integer(token(input, 7)), 1U << 20);
        const cpp_int syndrome = readint(input);
        if (!fits(syndrome,65536)) throw std::runtime_error("invalid syndrome");
        const unsigned cap = size_limit(readint(input), 16384);
        const unsigned window = size_limit(readint(input), 0xffffffffU);
        const unsigned precision = size_limit(readint(input), 4096);
        const unsigned guided = size_limit(readint(input), 2);
        if (!cap || (precision && precision < 64)) throw std::runtime_error("invalid settings");
        run_case(input, output, n, syndrome, cap, window, precision, guided, costs, witness);
    }
    if (!input.eof()) throw std::runtime_error("input error");
}

#ifndef GFI_LIBRARY
int main() {
    try {
#ifdef RG1_WITNESS
        const char *cost_path = std::getenv("RG1_WITNESS_COSTS");
        const char *out_path = std::getenv("RG1_WITNESS_OUT");
        if (!!cost_path != !!out_path) throw std::runtime_error("witness needs both side-file paths");
        if (cost_path) {
            if (std::cin >> std::ws && std::cin.peek() == std::char_traits<char>::eof()) return 0;
            if (!*cost_path || !*out_path) throw std::runtime_error("witness requires nonempty paths");
            std::error_code ec;
            if (std::string(cost_path) == out_path || std::filesystem::equivalent(cost_path, out_path, ec))
                throw std::runtime_error("witness input and output must differ");
            std::ifstream costs(cost_path);
            if (!costs) throw std::runtime_error("cannot open witness costs");
            std::ostringstream witness;
            gfi::run_sweep(std::cin, std::cout, &costs, &witness);
            const std::string data = witness.str();
            int fd = ::open(out_path, O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC | O_NOFOLLOW, 0600);
            if (fd < 0) throw std::runtime_error("cannot exclusively create witness output");
            size_t written = 0;
            while (written < data.size()) {
                ssize_t count = ::write(fd, data.data() + written, data.size() - written);
                if (count <= 0) { ::close(fd); throw std::runtime_error("witness output failed"); }
                written += static_cast<size_t>(count);
            }
            if (::close(fd) != 0) throw std::runtime_error("witness output close failed");
            return 0;
        }
#endif
        gfi::run_sweep(std::cin, std::cout);
    } catch (const std::exception& e) {
        std::cerr << "frontier_exact: " << e.what() << '\n';
        return 1;
    }
}
#endif
