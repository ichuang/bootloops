# `ftqc_lp_extractor`

Constructs ZZJX canonical lifted-product (LP) extractors (`arXiv:2607.28605v2`, Def. IV.9,
Def. D.8, Lemma D.7, Theorem 20) with exact `R_l = F_2[x]/(x^l + 1)` graph chains, adaptive
path-matching masks (`Lemma C.23/C.37`), symmetric-`Y` vertex checks (`Eq. D37-D38`), and
asymmetric-`Y` one-way permutation rewiring (`Eq. D40-D50`).

**Tool-stewardship justification:** Checked `ftqc_codes` (provides `gf2` and `lp_mitten`
base code matrices, reused directly here) and `ftqc_extractors` (implements Blue et al.
HGP `canonical` extractors and generic graph surgery, phenomenological only, with no
`R_l`-linear cyclic-pair extractor, Lemma D.7 spectral/small-set soundness certifier,
or ZZJX asymmetric-`Y` one-way permutation rewiring).

## Four-question guide

1. **What it does:** Builds exact lifted-product column-canonical and full Theorem 20
   extractors over `R_l`, checks commutation Eq. (40), exactness `im ∂0^T = ker ∂1^T`,
   merged degrees, and exact rational small-set soundness `ρ_d` via Lemma D.7.
2. **When to reach for it:** Measuring arbitrary canonical logical Pauli products on
   symmetric canonical LP codes (`LP2x4_5`, `LP2x3_36`, `LP3x5_33`, `LP3x5_28`, `LP3x7_75`).
   For HGP extractors or BB144 in-block measurements, use `ftqc_extractors` instead.
3. **What its output means:** Exact integer matrices, GF(2) ranks, degree tuples, and
   `Fraction` soundness certificates (`ρ_d` exact). **Failure vs. success:** a non-zero
   Eq. (40) residual, `rk(∂0) != |E| - |V| + 1`, or `ρ_d < r_A` flags an invalid extractor
   (never silently accepted).
4. **What test its answer must pass:** `pytest tools/ftqc_lp_extractor/tests/test_c1_repro.py`
   reproduces Example IV.10 Eqs. (50)-(51) entry-for-entry, T1 Eq. (D26) entry-for-entry,
   all four Table VIII counts, cycle ranks, and exact `ρ_d` (`18/7, 9/2, 9/2, 8/3`), plus
   planted faults `P0-P3`.

## Step B-Wave 2 Modules (Seed Gadgets & Split-Step Compiler)

- `seed_gadget.py`: ZZJX Theorem 4 / Table II single-slot seed surgery gadgets (`Z_{i,0,0}`),
  with Fiedler-vector chord boosting (Ghosh-Boyd heuristic) and weighted balanced minimal cycle
  bases (`|C| = |E| - |V| + 1`), certifying `rho_d >= 1` on Toy, T1, and T2 seeds. Also
  provides `transform_seed_gadget` (fibre shift, info-column map, ZX-duality fold `tau`),
  `bridge_seed_gadgets` (Prop. IV.6), and `parallel_disjoint_seed_gadgets` (Prop. V.1).
- `circuit_compiler.py`: General symplectic 3-zone `.stim` compiler executing ZZJX Def. C.5
  (`MEM_in -> RX(E) -> MERGE -> MX(E) -> MEM_out`) for ANY `MergedGadget` (extractor, seed,
  bridged, or parallel disjoint) across CSS `Z`, CSS `X`, mixed `X+Z`, symmetric `Y`, and
  asymmetric `Y` operators:
  - Strictly `free`-contract gates (`R, RX, H, S, S_DAG, CX, CZ, M, MX`; **no `CY`**). Every
    `Y` coupling uses `S_DAG(q); TICK; CX(a, q); TICK; S(q)`.
  - Sub-phase separated check blocks (`Q0`, `Q2`, `V`, `C`) prevent cross-check `CX`/`CZ`
    interleaving.
  - Reference `Y` basis rotation (`S_DAG` on `ref_y_qs`) is placed in noiseless `ZONE_ENCODE`
    so `ZONE_BODY` never touches reference qubits and `ZONE_READOUT` stays pure `M`/`MX`.
  - Surviving logical split-step frame updates solve `d1^T w_E = <L_surv, Phi_1>_symp` over
    GF(2) independently on each connected graph component.
  - Includes `build_phenom_surgery_circuit` for exact Theorem 16 (Control C3) phenomenological
    noise verification and Control C10 vertex-check flip witness testing.
- `tests/test_seed_and_compiler.py`: End-to-end verification across Toy (8 cases), T1 (5), and
  T2 (8, including `asym_Y`, both seeds, and parallel disjoint) checking unmodified
  `parse_card_circuit(free)`, A1-A3, C12 (1,000 noiseless shots), C10 (weight `r_merge`),
  C3 (`d_phenom == 4` on Toy), and P1/P2/P3/P10/P11 planted controls.
