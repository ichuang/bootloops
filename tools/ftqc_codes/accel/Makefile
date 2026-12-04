CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -march=native -Wall -Wextra

all: orbit_minweight_fast

orbit_minweight_fast: orbit_minweight_fast.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -f orbit_minweight_fast
