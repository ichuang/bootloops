CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -march=native -Wall -Wextra

all: orbit_cluster_enum relay_bp_exact

orbit_cluster_enum: orbit_cluster_enum.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -f orbit_cluster_enum relay_bp_exact

relay_bp_exact: relay_bp_exact.cpp
	$(CXX) -O3 -std=c++17 -Wall -Wextra -o $@ $<
