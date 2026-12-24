# ftqc_lppm.msd — GUIDE

Overview of the FTQC tools: [`../../FTQC.md`](../../FTQC.md).

KIND: package (100% Python standard library; zero floating-point literals or
`ast.Div`; imports exact primitives from `ftqc_magic` and `ftqc_lppm.factories.exact_math`
without modifying any `ftqc_magic/*.py` source file). Battery class: selftest.

## PURPOSE

`ftqc_lppm.msd` searches, audits, and compiles qLDPC, abelian group-algebra,
binary-extension-field (`GF(2^s)`), extended-BCH (`ebch_triorth_builder.py`),
quasi-cyclic/doubled triorthogonal, symmetry-certified Reed--Muller (`RM(2,9)` and
non-uniform `RM(2,8)`), cyclic regular-summand (`regular_orbit_macwilliams`,
`slot_marginals`), and parity-projection (`CCZ -> TOF`) magic-state factories into
zero-float discrete-time L-PPM schedules compatible with `custom_msd_arithmetic_competition`
(`affine_proof.py`, `symbol_proof.py`, and `symmetry.py`), and audits high-rate
cultivation / single-shot qLDPC boundaries.

## WHEN TO REACH FOR IT

- You want to pack single or multi-copy cubic magic-state targets (`PP_aXb`,
  `CCZ_kSTAR`, `TOF#_H0`, `SYM_PP_k`, `CHI_k`, `FFM_k`, `MM_3X3X3`, `MM_2X3X6`,
  `MM_*`, `TOF`/`CCZ`) into `RM(2,9)` (`n=512, r=46, d_Z=8, w_j=1`) via
  `rm2_exterior_packer.py` (graded exterior partitions, `(A,B)` bilinear-dual, and
  84-bit `H_84` ILS packing) or into `RM(2,8)` (`n=256, r=37, d_Z=8`) via non-uniform
  `w_j in {1,3,5,7}`.
- You want to construct extended-BCH triorthogonal codes (`eBCH(256, 25)`,
  `eBCH(512, 28)`) with `GF(2^m)` coordinate maps and direct-complement
  `regular_summand` certificates (`ebch_triorth_builder.py`) or search cyclic /
  multi-block-cyclic triorthogonal `T`/`CCZ` codes (`cyclic_sym_search.py`,
  `sym_cert_builder.py`).
- You want to compile any CZ-free or output-only-CZ stabilizer CSS `(G1, G0)` factory
  (`solve_stabilizer_cz_free_powers` + proven 2-cycle `INIT "0"` lattice-surgery
  star CZ cleanup) into a Pure Z-Projection direct-readout schedule with exact
  4-flat hole absorption (`pure_z_projection_compiler.py`) or a sparse check-ancilla
  schedule (`sparse_lppm_compiler.py`).
- You want to search 3D abelian group-algebra cup-product CSS factories,
  quasi-cyclic/doubled triorthogonal codes, `GF(8)` `CCZ -> TOF` projections, or
  Schur-square cultivation boundaries.

## WHAT ITS OUTPUT MEANS

- `compile_pure_z_projection_lppm` and `compile_sparse_css_lppm` return
  `(factory_dict, {"V_run", "T_run", "W_peak", "z_layers"})` where `V_run` is exact
  inclusive qubit-cycles and `factory_dict["error_model"]` carries the tightest
  rigorous 80-digit method (including `symmetric_tail_upper_bound`,
  `regular_orbit_macwilliams`, and `RM2` certificates).
- `pack_target_m9`, `pack_target_m8_nonuniform`, and `build_ebch256_ffm4` return
  exterior-algebra or BCH `G1` bitmasks (and `w_j` powers for `m=8`) independently
  verified by `2^m`-bit ANF / exact trivariate phase forms.
- All probabilities and bounds emitted by `evaluate_symmetric_error_80d`,
  `evaluate_css_error_80d`, and `evaluate_symbol_macwilliams_80d` are exact 80-digit
  `Decimal` strings (never IEEE-754 floats). Failure returns `None` or raises
  `ValueError`/`AssertionError`.

## WHAT TEST ITS ANSWER MUST PASS

Run from the BootLoops root with `export PYTHONPATH="$PWD/tools"`:

```bash
python3 -B tools/ftqc_lppm/msd/selftest.py
```

The battery enforces `P0` (zero float literals and zero `/` AST nodes),
`P1` (landmark recovery including `r=16`, `[[127,1,7]]` QRM `1.189401e-17`, and `PP_4X10`
`A_8=50,364,800, P_blk <= 5.076954e-17`), `P2` (loud failure on symmetry certificate
corruptions, planted weight-3 check leaks, and corrupted `CCZ -> TOF` phases),
`P3`–`P5` (exterior-algebra vs ANF parity, basis/column permutation invariance, Schur
capacity), `P6` (canonical wire-order target credit check), `P7` (`PP_4X10`, `2xMM_3X3X3`,
`6xCCZ_3STAR`, `SYM_PP_8`, `eBCH(256,25)` Pure Z-Projection & lattice-surgery star CZ
compilation & schedule integrity), and `P8` (live parity against
`custom_msd_arithmetic_competition/verify_factory.py` when present).

## CHANGELOG (2026-12-14)

- Added heterogeneous multi-state `RM(2,9)` packing support (`make_hetero_bundle_spec` in
  `rm2_exterior_packer.py` and `slot_specs` wire-slot metadata emission in
  `pure_z_projection_compiler.py`).
- Added `ebch_triorth_builder.py` (`eBCH(256, 25)`, `eBCH(512, 28)`), expanded
  `rm2_exterior_packer.py` (`MM_3X3X3`, `MM_2X3X6`, `SYM_PP_8`, graded partitions,
  `(A,B)` bilinear-dual, 84-bit `H_84` ILS), added `solve_stabilizer_cz_free_powers`
  with proven `INIT "0"` star CZ cleanup, and upgraded `pure_z_projection_compiler.py`
  with exact 2-flat-over-`U` / 4-flat hole absorption, `_approx_pack_v` cycle polish,
  and multi-copy `coord_map` un-mapping.
- Added `sym_cert_builder.py`, `rm2_exterior_packer.py`, `cyclic_sym_search.py`, and
  `pure_z_projection_compiler.py` supporting symmetry-certified judging (`RM(2,9)`,
  non-uniform `RM(2,8)`, cyclic `regular_orbit_macwilliams`, and `slot_marginals`) and
  Pure Z-Projection direct-readout compilation; expanded `selftest.py` to `P0`–`P8`.

- **2026-12-15 (`AGL(m,2)` affine-subgroup punctured RM):** Added `affine_rm2_subspace_punctured`,
  `search_affine_punctured_rm` (using true Frobenius trace orbits $\mathrm{Tr}(x^{1+2^j})$ in
  `RM(2,m)*`), and `search_track1_affine_rm_d4` in `cyclic_sym_search.py`.
