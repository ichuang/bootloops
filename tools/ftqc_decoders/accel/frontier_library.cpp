#include "frontier_streams.hpp"
#include <cstdlib>
#include <cstring>
#include <new>
#include <sstream>
#include <stdexcept>

// The library borrows request strings and returns allocator-owned replies.
// Its in-process caller must serialize requests on one thread.
extern "C" int gfi_library_call(int engine, const char *request, const char *cost_request,
                                char **reply, char **witness, char **error) {
    *reply = *witness = *error = nullptr;
    try {
        std::istringstream input(request);
        std::ostringstream output;
        std::ostringstream witness_output;
        if (engine == 0) {
            if (cost_request) {
                std::istringstream costs(cost_request);
                gfi::run_sweep(input, output, &costs, &witness_output);
                *witness = ::strdup(witness_output.str().c_str());
                if (!*witness) throw std::bad_alloc();
            } else {
                gfi::run_sweep(input, output);
            }
        } else if (engine == 1 && !cost_request) {
            gfi::run_bp(input, output);
        } else if (engine == 2 && !cost_request) {
            gfi::run_transfer(input, output);
        } else {
            throw std::invalid_argument("invalid Frontier engine or cost request");
        }
        *reply = ::strdup(output.str().c_str());
        if (!*reply) throw std::bad_alloc();
        return 0;
    } catch (const std::exception &e) {
        *error = ::strdup(e.what());
        return 1;
    }
}

extern "C" void gfi_library_free(char *data) { std::free(data); }
