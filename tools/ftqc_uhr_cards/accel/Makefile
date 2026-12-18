CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -pthread -Wall -Wextra -Werror

all: uhr_bposd_relay uhr_telescope_dec uhr_oracle_runner

uhr_bposd_relay: uhr_bposd_relay.cpp uhr_solver_core.hpp
	$(CXX) $(CXXFLAGS) -o $@ uhr_bposd_relay.cpp

uhr_telescope_dec: uhr_telescope_dec.cpp uhr_solver_core.hpp
	$(CXX) $(CXXFLAGS) -o $@ uhr_telescope_dec.cpp

uhr_oracle_runner: uhr_oracle_runner.cpp uhr_solver_core.hpp
	$(CXX) $(CXXFLAGS) -o $@ uhr_oracle_runner.cpp

clean:
	rm -f uhr_bposd_relay uhr_telescope_dec uhr_oracle_runner *.o
