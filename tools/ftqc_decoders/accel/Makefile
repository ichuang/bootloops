CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -march=native -Wall -Wextra

all: orbit_cluster_enum relay_bp_exact hybrid_card_decoder tesseract_core_cli

orbit_cluster_enum: orbit_cluster_enum.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -f orbit_cluster_enum relay_bp_exact hybrid_card_decoder tesseract_core_cli

relay_bp_exact: relay_bp_exact.cpp
	$(CXX) -O3 -std=c++17 -Wall -Wextra -o $@ $<

hybrid_card_decoder: hybrid_card_decoder.cpp tesseract_core.hpp proofreader.hpp
	$(CXX) -O2 -ffp-contract=off -std=c++17 -Wall -Wextra -o $@ hybrid_card_decoder.cpp

tesseract_core_cli: tesseract_core_cli.cpp tesseract_core.hpp
	$(CXX) -O2 -ffp-contract=off -std=c++17 -Wall -Wextra -o $@ tesseract_core_cli.cpp
