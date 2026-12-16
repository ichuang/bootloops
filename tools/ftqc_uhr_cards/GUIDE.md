# `ftqc_uhr_cards`: Certified Competition-Contract UHR Price-Card Builder & Verifier

Zero-float (`Decimal` + `Fraction`, zero IEEE-754 floats, zero `ast.Div`) companion package closing the seven `ftqc_*` tool gaps required to compile, verify, witness-audit, decode, and price Ultra-High-Rate (UHR) FTQC competition price cards.

## Supported Primitives & Modules

- **`circuit_ir.py`**: Three-zone (`ENCODE -> BODY -> READOUT`) ticked Clifford IR, mandatory uniform `D1` on untouched live body qubits, exact Rational `backward_sweep` and independent `forward_dem_crosscheck`, bitpacked `SignedTableau` (`verify_noiseless_tableau`), and `2k` entangled Choi encoder/readout (`symplectic_choi_rank`, `verify_choi_interface`).
- **`schedules.py`**: Pullback-verified CSS CNOT scheduler (`schedule_css_round`), caching $Z_P$-equivariant 9–10 CNOT-tick interleaved schedules for `PP104`, `PP248`, and `PP576` while reserving generic $Z_P$ search symmetrically for `PP184` (holdout) and new codes, Konig bipartite coloring for arbitrary merged complexes, and rotated surface `[[d^2, 1, d]]` 6-tick N/Z layers.
- **`surgery_compiler.py`**: Full 3-stage surgery compiler (`compile_three_stage_surgery`) with Claim-C1 merge/split determinism, split Pauli frame completion ($T_{\mathrm{anc}} p_\ell = s_\ell$) across all $k-m$ surviving spectators, and Claim-C3 `r_in + r_merge` unified split detector placement (`Delta_t_max == 1`). Also provides `compile_uhr_memory_context` (`MEM`) and `compile_uhr_io_context` (`IO`).
- **`hybrid_bridge.py`**: Tanner-Induced Chord-Split Ladder bridge `(G_0, F_0) \square P_m` (`build_tanner_chord_ladder_bridge`, `compile_hybrid_surface_uhr_ppm`) coupling rotated surface patches or identical UHR blocks with bounded check weight and exact merged logical distance.
- **`aut_and_inj.py`**: Certified `AUT_SHIFT` (`<= 2`-involution SWAP network), `AUT_TCX` (parallel transversal `CX` with weight-2/3 crossing detectors), `INJ_HYBRID` (noisy Li corner preparation + post-selection detectors `D_ps` + Tanner-chord surface->UHR loading), and `INJ_NATIVE` (Liu et al. simultaneous `k`-carrier encoder + `D_ps`).
- **`witness_audit.py`**: DEM-level fault-witness search (`find_fault_witness`: exact `w=1,2,3` + randomized sparse GF(2) information-set RREF) and independent XOR verifier (`verify_fault_witness`) producing Rule 7.6 slope caps $\lceil w/2 \rceil$.
- **`referee_bridge.py`**: 80-digit pure-`Decimal` Clopper–Pearson exact upper/lower confidence bounds, Rule 7.6 3-anchor extrapolation, sparse `DEM_UHR_V1` + `.rounds` exporter, and untrusted subprocess hex-syndrome referee driver + 256-shot shuffled statelessness verifier.
- **`uhr_cards.py`**: Roster (`PP104`, `PP248`, `PP576`, cold holdout `PP184`, `mitten150`, Tier-E `APM1152` & `Halved_PP52`, calibration control `BB144`), basis completion, card assembly (`build_full_uhr_card`), and JSON bundle serialization.
- **`accel/`**: Standalone zero-dependency C++17 solver core (`uhr_solver_core.hpp`), untrusted CLI hex-syndrome decoder (`uhr_bposd_relay.cpp`), and multi-threaded geometric-skip oracle runner (`uhr_oracle_runner.cpp`) supporting multi-leg stateless Relay-BP, sparse check-space OSD-0/CS, and Claim-C3 sliding-window decoding (`--windowed`).

## Running Self-Tests & Building C++17 Accelerators

```bash
# Python zero-float AST audit + P0-P8 structural & holdout suite
python3 -m ftqc_uhr_cards.selftest

# Compile C++17 decoder and oracle (GCC 8.5+ / 11+ / 12+ / 14+)
cd tools/ftqc_uhr_cards/accel
g++ -O3 -std=c++17 -Wall -Wextra -Werror uhr_bposd_relay.cpp -o uhr_bposd_relay
g++ -O3 -std=c++17 -pthread -Wall -Wextra -Werror uhr_oracle_runner.cpp -o uhr_oracle_runner
```

## Negative Controls & Refusals

- Any IEEE-754 `float` / `complex` literal or `ast.Div` (`/` operator) fails the package AST gate (`FLOAT-FORBIDDEN`).
- Non-deterministic detectors or wrong split Pauli frames fail `backward_sweep` (`BACKWARD-NONDET`) and `SignedTableau`.
- Sliding-window decoding with `w_buf < Delta_t_max` fails explicitly (`REFUSE [C3-BUFFER-VIOLATION]`).
