# ftqc_lppm.msd

## What it does

`ftqc_lppm.msd` designs large magic-state factories from algebraic codes and compiles them into L-PPM schedules. It
packs one or many copies of a target state into Reed-Muller codes of length 512 and 256 or extended BCH codes,
searches cyclic, group-algebra and parity-projection codes, and builds the symmetry data that lets a verifier check a
large code quickly.

It is a Python library. It has no command line apart from its selftest.

## When to use it

Use it when the factory has hundreds of input states, or when several target states should share one code.

Use a neighbour instead in these cases:

- You already have the code, or it is small: `ftqc_lppm.factories`.
- You want to shorten or reshape an existing schedule: `ftqc_lppm.peak`.
- You need the published factories used as a reference: `ftqc_lppm.reference`.
- You want the error polynomial and acceptance of a catalogued code: `ftqc_magic`.

## What the output means

- A compile function returns the factory and its metrics: `V_run` (qubit-cycles), `T_run` (cycles), `W_peak` (qubits)
  and `z_layers`. These are logical, not physical.
- A packing function returns generator rows as integer bit masks.
- Error probabilities are 80-digit decimal strings. Some are upper bounds, not exact values. The method is named in
  the factory's `error_model`.
- `None` means that no schedule or packing was found within the search. It does not prove that none exists. A
  malformed code raises `ValueError` or `AssertionError`.

## Before you believe it

The battery takes about 40 seconds. It recovers known values, including a block error of 1.189401e-17 for the
127-qubit Reed-Muller code, and rejects planted corruptions:

```sh
python3 -B tools/ftqc_lppm/msd/selftest.py
```

If a checkout named `custom_msd_arithmetic_competition` or `competition` sits beside this repository, the battery also
runs its `verify_factory.py`, which is the independent check. It then takes up to two minutes. The `COMP_ROOT`
variable is not read here.

## Usage

Overview of the FTQC tools: [`../../FTQC.md`](../../FTQC.md).

KIND: package (100% Python standard library; zero floating-point literals or
`ast.Div`; imports exact primitives from `ftqc_magic` and `ftqc_lppm.factories.exact_math`
without modifying any `ftqc_magic/*.py` source file). Battery class: selftest.

### PURPOSE

`ftqc_lppm.msd` searches, audits, and compiles qLDPC, abelian group-algebra,
binary-extension-field (`GF(2^s)`), extended-BCH (`ebch_triorth_builder.py`),
quasi-cyclic/doubled triorthogonal, symmetry-certified Reed-Muller (`RM(2,9)` and
non-uniform `RM(2,8)`), cyclic regular-summand (`regular_orbit_macwilliams`,
`slot_marginals`), and parity-projection (`CCZ -> TOF`) magic-state factories into
zero-float discrete-time L-PPM schedules compatible with `custom_msd_arithmetic_competition`
(`affine_proof.py`, `symbol_proof.py`, and `symmetry.py`), and audits high-rate
cultivation / single-shot qLDPC boundaries.

### WHEN TO REACH FOR IT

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

### WHAT ITS OUTPUT MEANS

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

### WHAT TEST ITS ANSWER MUST PASS

Run from the repository root with `export PYTHONPATH="$PWD/tools"`:

```bash
python3 -B tools/ftqc_lppm/msd/selftest.py
```

The battery enforces `P0` (zero float literals and zero `/` AST nodes),
`P1` (landmark recovery including `r=16` and `[[127,1,7]]` QRM `1.189401e-17`), `P2` (loud failure on symmetry certificate
corruptions, planted weight-3 check leaks, and corrupted `CCZ -> TOF` phases),
`P3`–`P5` (exterior-algebra vs ANF parity, basis/column permutation invariance, Schur
capacity), `P6` (canonical wire-order target credit check), `P7` (packing and phase-form checks
of `2xMM_3X3X3`, `6xCCZ_3STAR` and `SYM_PP_8`; Pure Z-Projection compilation and schedule integrity of `2xFFM_3` in
`RM(2,9)`, `CCZ` in `RM(2,8)` and `FFM_4` in `eBCH(256,25)`, including lattice-surgery star CZ), and `P8` (live parity against
`custom_msd_arithmetic_competition/verify_factory.py` when present).

### Change notes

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

- `AGL(m,2)` affine-subgroup punctured RM: added `affine_rm2_subspace_punctured`,
  `search_affine_punctured_rm` (using true Frobenius trace orbits $\mathrm{Tr}(x^{1+2^j})$ in
  `RM(2,m)*`), and `search_track1_affine_rm_d4` in `cyclic_sym_search.py`.

## Modules

- `rm2_exterior_packer.py`: packs target states into Reed-Muller codes of length 512 and 256.
- `ebch_triorth_builder.py`: builds factories from extended BCH codes, with their symmetry data.
- `cyclic_sym_search.py`: searches cyclic and block-cyclic codes, and punctured Reed-Muller codes.
- `sym_cert_builder.py`: builds symmetry certificates and evaluates error bounds to 80 digits.
- `pure_z_projection_compiler.py`: compiles a code into a schedule that reads its checks out directly.
- `sparse_lppm_compiler.py`: compiles a code into a schedule with low-weight checks and reused check qubits.
- `ag_ccz_proj.py`: factories that turn CCZ states into Toffoli states, and codes from larger fields.
- `sparse_triorth.py`: sparse, doubled and catalogued triorthogonal codes.
- `tricycle_search.py`: searches codes built from products of three cyclic groups.
- `cultivation_audit.py`: tests whether a code can support cultivation or Clifford-check factories.
- `selftest.py`: the acceptance battery.
