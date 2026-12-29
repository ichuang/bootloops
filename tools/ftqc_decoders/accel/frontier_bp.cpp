#include "frontier_bp.hpp"
#include "frontier_streams.hpp"
#include <iostream>
#include <stdexcept>

// Repeated whitespace-delimited cases; output preserves column and slot order.
void gfi::run_bp(std::istream &input, std::ostream &output) {
    size_t n, m, iterations;
    unsigned algorithm;
    uint32_t numerator, denominator;
    while (input >> n) {
        if (!(input >> m >> iterations >> algorithm >> numerator >> denominator))
            throw std::invalid_argument("incomplete case header");
        if (n > (1u << 20) || m > (1u << 16) || algorithm > 1 || iterations > 28)
            throw std::invalid_argument("invalid dimensions or algorithm");
        std::vector<uint8_t> syndrome(m);
        for (auto& bit : syndrome) {
            unsigned v;
            if (!(input >> v) || v > 1) throw std::invalid_argument("invalid syndrome");
            bit = static_cast<uint8_t>(v);
        }
        std::vector<int32_t> priors(n);
        std::vector<std::vector<uint32_t>> columns(n);
        size_t incidences = 0;
        for (size_t j = 0; j < n; ++j) {
            size_t degree;
            if (!(input >> priors[j] >> degree) || degree > (1u << 24) - incidences)
                throw std::invalid_argument("invalid column");
            incidences += degree;
            columns[j].resize(degree);
            for (auto& row : columns[j]) if (!(input >> row)) throw std::invalid_argument("missing incidence");
        }
        auto result = gfi_bp::run(columns, priors, syndrome, iterations,
            algorithm ? gfi_bp::Algorithm::sp : gfi_bp::Algorithm::min_sum, numerator, denominator);
        output << result.syndrome_valid << ' ' << result.confidence_gate;
        for (auto v : result.posterior) output << ' ' << v;
        for (const auto& col : result.messages) for (auto v : col) output << ' ' << v;
        output << '\n';
    }
    if (!input.eof()) throw std::invalid_argument("invalid case header");
}

#ifndef GFI_LIBRARY
int main() {
    try {
        gfi::run_bp(std::cin, std::cout);
    } catch (const std::exception& e) {
        std::cerr << "frontier_bp: " << e.what() << '\n';
        return 1;
    }
}
#endif
