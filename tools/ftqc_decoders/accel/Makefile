CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -march=native -Wall -Wextra

all: orbit_cluster_enum relay_bp_exact hybrid_card_decoder tesseract_core_cli proofreader_cli

orbit_cluster_enum: orbit_cluster_enum.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -f orbit_cluster_enum relay_bp_exact hybrid_card_decoder tesseract_core_cli proofreader_cli frontier_exact frontier_bp frontier_arb frontier_transfer frontier_witness frontier_library.so pbp3_library.so

relay_bp_exact: relay_bp_exact.cpp proofreader.hpp
	$(CXX) -O3 -ffp-contract=off -std=c++17 -Wall -Wextra -o $@ relay_bp_exact.cpp

HYBRID_HEADERS = tesseract_core.hpp proofreader.hpp px1_two_pass.hpp pbp3.hpp px1_avx2.hpp px1_simd.hpp px1_batch_soa.hpp

hybrid_card_decoder: hybrid_card_decoder.cpp $(HYBRID_HEADERS)
	$(CXX) -O2 -ffp-contract=off -std=c++17 -pthread -DBOOTLOOPS_PX1_AVX2 -Wall -Wextra -o $@ hybrid_card_decoder.cpp

tesseract_core_cli: tesseract_core_cli.cpp tesseract_core.hpp
	$(CXX) -O2 -ffp-contract=off -std=c++17 -Wall -Wextra -o $@ tesseract_core_cli.cpp

proofreader_cli: proofreader_cli.cpp proofreader.hpp
	$(CXX) -O2 -ffp-contract=off -std=c++17 -Wall -Wextra -o $@ proofreader_cli.cpp

# Optional Frontier accelerators; the default all target remains unchanged.
# The Arb target requires FLINT 3 with a working pkg-config file.
PKG_CONFIG ?= pkg-config

frontier_exact: frontier_exact.cpp frontier_mass.hpp frontier_suffix.hpp frontier_plain.hpp frontier_streams.hpp
	@if $(PKG_CONFIG) --atleast-version=3 flint; then \
	  $(CXX) $(CXXFLAGS) -DGFI_ARB $$($(PKG_CONFIG) --cflags flint) -o $@ frontier_exact.cpp $$($(PKG_CONFIG) --libs flint); \
	else \
	  echo "FLINT 3 unavailable; building fixed-only Frontier"; 	  $(CXX) $(CXXFLAGS) -o $@ frontier_exact.cpp; \
	fi

frontier_bp: frontier_bp.cpp frontier_bp.hpp frontier_streams.hpp
	@if $(PKG_CONFIG) --atleast-version=3 flint; then \
	  $(CXX) $(CXXFLAGS) -DGFI_ARB $$($(PKG_CONFIG) --cflags flint) -o $@ frontier_bp.cpp $$($(PKG_CONFIG) --libs flint); \
	else \
	  $(CXX) $(CXXFLAGS) -o $@ frontier_bp.cpp; \
	fi

frontier_arb: frontier_exact.cpp frontier_mass.hpp frontier_suffix.hpp frontier_plain.hpp frontier_streams.hpp
	@$(PKG_CONFIG) --atleast-version=3 flint || { echo "FLINT 3 not found via pkg-config" >&2; exit 2; }
	$(CXX) $(CXXFLAGS) -DGFI_ARB $$($(PKG_CONFIG) --cflags flint) -o $@ frontier_exact.cpp $$($(PKG_CONFIG) --libs flint)

.PHONY: frontier-test
frontier-test:
	cd ../../.. && PYTHONPATH=tools $${PYTHON:-python3} -m unittest discover -s tools/ftqc_decoders -t tools -p 'test_frontier*.py'

frontier_transfer: frontier_transfer.cpp frontier_streams.hpp
	@$(PKG_CONFIG) --atleast-version=3 flint || { echo "FLINT 3 required" >&2; exit 2; }
	$(CXX) $(CXXFLAGS) $$($(PKG_CONFIG) --cflags flint) -o $@ $< $$($(PKG_CONFIG) --libs flint)

frontier_witness: frontier_exact.cpp frontier_mass.hpp frontier_suffix.hpp frontier_plain.hpp frontier_streams.hpp
	@$(PKG_CONFIG) --atleast-version=3 flint || { echo "FLINT 3 not found via pkg-config" >&2; exit 2; }
	$(CXX) $(CXXFLAGS) -DGFI_ARB -DRG1_WITNESS $$($(PKG_CONFIG) --cflags flint) -o $@ frontier_exact.cpp $$($(PKG_CONFIG) --libs flint)

# Optional same-process exact Frontier engines. Example for a non-system FLINT:
# make frontier_library.so GFI_CPPFLAGS=-I/path/include GFI_LDLIBS='-L/path/lib -lflint'
GFI_CPPFLAGS ?= $(shell $(PKG_CONFIG) --cflags flint)
GFI_LDLIBS ?= $(shell $(PKG_CONFIG) --libs flint)
FRONTIER_LIBRARY_SOURCES = frontier_library.cpp frontier_exact.cpp frontier_bp.cpp frontier_transfer.cpp

frontier_library.so: $(FRONTIER_LIBRARY_SOURCES) frontier_streams.hpp frontier_mass.hpp frontier_suffix.hpp frontier_plain.hpp frontier_bp.hpp
	$(CXX) $(CXXFLAGS) $(GFI_CPPFLAGS) -DGFI_ARB -DRG1_WITNESS -DGFI_LIBRARY -fPIC -shared -o $@ $(FRONTIER_LIBRARY_SOURCES) $(GFI_LDLIBS)

pbp3_library.so: hybrid_card_decoder.cpp $(HYBRID_HEADERS)
	$(CXX) -O2 -ffp-contract=off -std=c++17 -pthread -DBOOTLOOPS_PX1_AVX2 -Wall -Wextra -DPBP3_LIBRARY -fPIC -shared -o $@ hybrid_card_decoder.cpp
