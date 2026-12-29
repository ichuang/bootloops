#ifndef GFI_FRONTIER_STREAMS_HPP
#define GFI_FRONTIER_STREAMS_HPP

#include <iosfwd>

namespace gfi {
void run_bp(std::istream &input, std::ostream &output);
void run_transfer(std::istream &input, std::ostream &output);
void run_sweep(std::istream &input, std::ostream &output, std::istream *costs = nullptr,
               std::ostream *witness = nullptr);
}

#endif
