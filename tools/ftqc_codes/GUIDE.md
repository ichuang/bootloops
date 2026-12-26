# ftqc_codes guide

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

## What it does

`ftqc_codes` builds CSS quantum codes and writes receipts for facts about them:

- `n`, `k`, the distances `d_x`, `d_z` and `d`, the radius `t`, and the lightest stabilizer weights. Each
  weight is an interval. The upper end is a checked witness. The lower end names the search or theorem that
  proves it.
- constructions: hypergraph products, lifted products, two-block group algebra codes, balanced products,
  quantum Tanner codes, radial codes and pair-partition codes, or matrices imported from other programs.
- named, paired logical X and Z representatives.
- the signed action of a permutation, Clifford layer or phase fold on those logical operators. This part
  also accepts stabilizer codes that are not CSS.

It works on the static code. It knows nothing about circuits, noise or decoders.

## When to use it

- An argument needs a code's distance, `t`, check weights or logical basis as an input that can be replayed.
- You pass a code to `ftqc_extractors`, `ftqc_gadgets`, `ftqc_decoders` or `ftqc_compose` and must bind its
  code digest and basis digest.
- You want a claimed automorphism or transversal gate checked with signs.

Use another package for these cases:

- Distance of a circuit under faults: `ftqc_faults` for one gadget, `ftqc_distance` for a large detector
  error model.
- Distance of a stabilizer code that is not CSS, or a symmetry-reduced proof for a pair-partition code:
  `ftqc_non_css`.
- What a real decoder corrects: `ftqc_decoders`.
- Whether a gate can be installed on hardware with couplers and faults: `ftqc_gadgets`.

## What the output means

Distances and check weights are Pauli weights, counted in qubits. `t` is floor((d-1)/2). `n` and `k` are
qubit counts.

`certify` prints one line per leg and one summary line. A leg line reads:

- `proved`: this leg proves the bound shown.
- `skipped`: the leg did not run, and the reason follows, for example a missing solver.

In the summary, `d=7` means that the two ends of the interval agree. An interval with different ends is
open: the distance lies between them, and the code is not refuted. `n/a` means that no leg gave the value.
A run whose legs were all skipped still exits 0, so read the leg lines.

Published distances are stored under `claims.paper_claims`. They are not proved by this package.

Refusals print `REFUSED` and exit 1: matrices that do not commute, a receipt that fails a check, or two legs
that disagree. Exit 2 is a usage error or a malformed code specification. Exit 0 means that the command
finished or that the receipt passed.

## Before you believe it

Known answers: the Golay code is [[23,1,7]] and the Steane code is [[7,1,3]]. Leg A needs no extra software.

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
python3 -m ftqc_codes certify golay -o "$out/golay.json"
python3 -m ftqc_codes verify "$out/golay.json" --full
python3 -m ftqc_codes certify qr:47 --legs A,D
```

The first must print `n=23 k=1 d=7`. The last gives d=11 from enumeration, while the BCH bound (leg D) alone
proves only d >= 5.

`verify` without `--full` checks the digest, the ranks, the witnesses and the recorded evidence. It does not
repeat the searches. `--full` repeats the lower bounds of legs A and G. The lower bounds of legs B (SAT), C
(Lean) and D (BCH) are not repeated by `verify` in either form. For those, run `certify` again with the leg
named, or check the kept proof files.

For a second, independent proof run `python3 -m ftqc_codes certify steane --legs A,B`. Leg B needs CaDiCaL
and checks its LRAT proof with a separate checker. Without CaDiCaL the leg is skipped by name.

The self-test includes planted defects that must be refused:

```sh
python3 tools/ftqc_codes/selftest.py
```

## Usage

KIND: package (Python, standard library for the default tier). Construction
and GF(2) algebra: `gf2.py`, `codes.py`, `interchange.py`, `constructions.py`,
`families_highrate.py`, `lp_mitten.py`, `galois_qudits.py`, `quantum_rs.py`,
`packet_basis.py`. Logical bases, symmetries and actions: `basis.py`,
`symmetry.py`, `automorphisms.py`, `action_domain.py`. Distance legs:
`minweight.py` (A), `cnf.py` + `sat.py` + `lrat.py` (B), `leangen.py` (C),
`bch.py` (D), `cuts.py` (E), `concat.py` (F), `orbit_minweight.py` (G).
`hier.py` (hierarchical decoding), `certify.py` (receipts), `producers/`
(optional exporters run in separate environments), `selftest.py`,
`examples/`. Graded blocks and memories, each with its own page:
`carry_rm.py`, `packed_idle.py` (imports `ftqc_compose`), `concatenated_idle.py`
(imports `ftqc_compose` and `ftqc_gadgets`), `bch_address.py`, `polynomial_digit.py`.
Battery class: partial (the SAT leg needs `cadical`, the Lean leg needs `lake`
and a built Lean-QEC; both skip with a named line otherwise).

### PURPOSE

Certified facts about CSS quantum error-correcting codes, as receipts that the
other FTQC tools take as inputs.

- **Code facts** (`ftqc_codes-receipt-1`): n, k, d_X, d_Z, d = min(d_X, d_Z), t = ⌊(d−1)/2⌋, the lightest
  stabilizer weights `wmin_x` and `wmin_z`, and the flags `self_dual`,
  `doubly_even_x/z` and `all_ones_logical`. Every number is an interval. The
  upper end has a witness checked with dot products; the lower end names the
  leg that proved it.
- **Constructions** (`ftqc_codes-construction-1`): hypergraph products,
  cyclic and finite-group lifted products, two-block group algebra codes,
  balanced products, quantum Tanner codes, radial codes and pair-partition
  codes (`pp104`, `pps110a`, `pp160`, `pp180`, `pp184`, `pp232`, `pp248`, `pp256`, `pp276`, `pp576`, `apm1152`, `apm2304_i1`, `apm2304_i2`, `apm4608_i1`, `apm4608_i2`), CRT maximal-abelian subgroup linearization, and packet-guided / systematic standard-form logical bases (`packet_basis.py`), and imports of sparse JSON and
  MatrixMarket matrices with explicit coordinate maps (`ftqc_codes-import-1`).
  Published claims, upper witnesses, proved lower bounds and simulation
  estimates are kept in separate fields.
- **Logical bases** (`ftqc_codes-basis-1`): named, paired symplectic logical
  slots bound to both the code digest and the basis digest, with signs
  (Y = +iXZ), stabilizer dressings and basis changes.
- **Signed actions** (`ftqc_codes-action-1`): an ordered word of push permutations, local Clifford
  layers and phase folds, with the signed image of every logical X and Z on a
  named basis. Signed (non-CSS) stabilizer codes are accepted here.

The seven legs for lower bounds have separate lineages:

- **A, exact enumeration** (`minweight.py`): Brouwer–Zimmermann
  information-set enumeration, integer arithmetic only. The default leg.
- **B, SAT** (`cnf.py`, `sat.py`, `lrat.py`): a CNF stating that a logical of
  weight at most d − 1 exists. CaDiCaL refutes it and writes an LRAT proof,
  which the checker in `lrat.py` re-checks against the CNF this package wrote.
  The solver is not trusted.
- **C, Lean** (`leangen.py`): a Lean 4 file in the form of the Lean-QEC
  examples (Ehatamm, Lee, Wu, Tao), built against a Lean-QEC checkout and
  ending in `theorem <name>_dist : d ≤ <css>.toBSM.distance`. The receipt
  records the axioms printed by `#print axioms`.
- **D, BCH bound** (`bch.py`), cyclic codes of odd length: the zeros of the
  generator polynomial are computed exactly in GF(2^m), and the longest run of
  zeros in arithmetic progression gives the bound.
- **E, cuts** (`cuts.py`), k = 1: m pairwise disjoint supports of nontrivial
  Z logicals force every X logical to have weight at least m, and the mirror
  statement.
- **F, concatenation** (`concat.py`, library only): checks that the
  stabilizer spaces are exactly those of the outer code with each position
  replaced by an inner k = 1 code, then applies d ≥ d(inner)·d(outer).
- **G, symmetry orbits** (`orbit_minweight.py`): verifies supplied or
  inferred automorphism generators, certifies a complete partition of the
  qubits into orbits with generator words to each root, and runs the
  orbit-restricted branch-and-bound of Okada and Kasai.

`hier.py` is not a distance leg. It gives the blockwise inner-then-outer
decoder of a concatenated code (`hier.Hier`) and its radius certificate
(`hier.certificate`), which `ftqc_gadgets` uses.

### SCOPE

Binary CSS codes on qubits, given by check matrices or a named family, for
code facts, constructions and bases. Signed stabilizer codes with explicit
logical slots for the `action` command only. Lower bounds come only from the
legs above. A published distance that no leg reaches stays in
`claims.paper_claims`.

### USE-WHEN

- A fault-tolerance argument takes a code's distance, t, lightest stabilizer
  weight, construction or named logical basis as an input, and that input
  should carry its own replayable evidence.
- A high-rate block (LP, BB, radial, quantum Tanner, pair-partition) is passed
  to `ftqc_extractors`, `ftqc_gadgets`, `ftqc_decoders` or `ftqc_compose`,
  which must bind both its code digest and its basis digest.
- A claimed automorphism or transversal gate should be checked with signs
  before it is installed or used in a decoder ensemble.

### NOT-FOR

- Anything about circuits: hook errors, measurement faults, schedules and
  couplers are invisible to static distance. Use `ftqc_faults`,
  `ftqc_extractors` and `ftqc_gadgets`.
- Decoder performance: use `ftqc_decoders`.
- Distance proofs for non-CSS, subsystem or qudit codes. `interchange.py` and
  the pair-partition constructors refuse non-CSS input.

### INVOKE

From the BootLoops root with `export PYTHONPATH="$PWD/tools"`:

    out=$(mktemp -d); ex=tools/ftqc_codes/examples
    python3 -m ftqc_codes certify golay -o "$out/golay.json"             # leg A by default
    python3 -m ftqc_codes certify steane --legs A,B --workdir "$out/sat" -o "$out/steane_sat.json"    # leg B needs CaDiCaL, else skipped
    python3 -m ftqc_codes certify steane --legs C --workdir "$out/lean" -o "$out/steane_lean.json"    # needs lake and FTQC_CODES_LEANQEC, else skipped
    python3 -m ftqc_codes certify bb18 --legs G -o "$out/bb18_orbit.json"
    python3 -m ftqc_codes certify qr:47 --legs A,D -o "$out/qr47.json"
    python3 -m ftqc_codes verify "$out/golay.json" --full                # --full re-runs legs A and G
    python3 -m ftqc_codes construct pp256 -o "$out/pp256.construct.json"
    python3 -m ftqc_codes basis lp6_2 --method spectral -o "$out/lp6_2.basis.json"
    python3 -m ftqc_codes verify "$out/lp6_2.basis.json" --code lp6_2
    gb='bb:9,1,x0+x1,x1+x2+x3+x5+x7+x8'
    python3 -m ftqc_codes action "$gb" "$ex/gb18-fold.steps.json" -o "$out/fold.json"
    python3 -m ftqc_codes verify "$out/fold.json" --code "$gb"
    python3 -m ftqc_codes spec radial90 -o "$out/radial90.json"
    python3 -m ftqc_codes families

`SPEC` is a JSON file (`CSSCode` matrices, an `ftqc_codes-import-1` manifest,
an `ftqc_codes-construction-spec-1` spec, or an `ftqc_codes-stabilizer-1`
signed code for `action`) or `family[:args]`. Families: `steane`, `golay`,
`rm15`, `qr:P`, `cyclic:N,l1,...`, `rotated_surface:D`, `planar:L`, `toric:L`,
`bb:L,M,A,B`; named instances such as `bb18 bb54 gb54 bb70 bb72 bb90 bb108 bb144
radial90 lp6_2 pp184 pp256 pp576 apm1152 qt_d8_36 qt_s3_288`. `python3 -m ftqc_codes families`
prints the full list, which also has the `apm*`, `gb*`, `lp35_*`, `lp37_*`, `mitten*` and
`na2bga_*` codes.

`certify` options: `--legs A,B,C,D,E,G|none`; `--target q=v`, which stops the
search for quantity q once q ≥ v is proved; `--max-combos N` (leg A budget,
default 5,000,000); `--workdir` (CNF, LRAT and Lean files); `--sat-timeout`;
`--lean-timeout`. `basis --method binary|candidate|spectral`.

Leg B: put `cadical` on `PATH` or set `FTQC_CODES_CADICAL`; `--workdir` retains
the generated `.cnf` and `.lrat` files that `lrat.py` checks. Leg C: set
`FTQC_CODES_LEANQEC` to a Lean-QEC checkout built with
`lake exe cache get && lake build` (the generator follows commit
`3ecc50283caa`), and make `lake` findable (`PATH`, `FTQC_CODES_LAKE` or
`~/.elan/bin/lake`). `python3 tools/ftqc_codes/selftest.py --lean` adds the
Lean tier. Without a Lean-QEC build, `leangen.render(code, {"d_x": 3, "d_z": 3},
"Steane")` still emits the standalone `.lean` proof source in pure Python.

Library: `ftqc_codes.codes.CSSCode`, `ftqc_codes.certify`,
`ftqc_codes.lrat`, `ftqc_codes.leangen` (`render`, `run_leg`,
`classify_axioms`), `ftqc_codes.concat.run_leg` (leg F),
`ftqc_codes.hier.Hier`, `ftqc_codes.basis`, `ftqc_codes.automorphisms`.

Exit codes: 0 ok; 1 refusal (not a CSS code, receipt fails verification, two
legs disagree); 2 usage or malformed spec.

### INPUTS

Check matrices as rows of bits, an import manifest with `perm_q`, `perm_hx`
and `perm_hz`, or a construction spec. Bit 0 is coordinate 0. For `action`, a
steps file: a list of `{"perm": [...]}`, `{"fold": [...], "sdg": [...]}` and
`{"layer": [[gate, site, ...], ...]}` items, or
`{"actions": [...], "word": [...]}` to compose verified actions. Input files
are trusted JSON; do not run files from sources you do not trust.

### OUTPUTS

JSON receipts: `ftqc_codes-receipt-1` (code facts with per-quantity `lower`
and `upper`, witnesses and evidence per leg), `ftqc_codes-construction-1`,
`ftqc_codes-basis-1`, and `ftqc_codes-action-1` (`basis`, `steps`, `code_sha256`,
`basis_sha256`, signed `logical_x` and `logical_z` images). `certify` prints
one summary line, for example `QR47: n=47 k=1 d=11 (d_x=11, d_z=11) t=5
wmin_x=12 wmin_z=12 self_dual=True legs=A`. `ftqc_codes-receipt-1` receipts also
carry a deterministic `bootloops` provenance block (`version`, `git_commit`,
`git_dirty`, `package_source_sha256`); `verify` ignores `bootloops` so legacy
and newly minted receipts both verify cleanly.

### GATES

The registered battery runs `python3 tools/ftqc_codes/selftest.py` and then
the unit tests `test_discovered_actions`, `test_carry_rm`, `test_packed_idle`,
`test_concatenated_idle`, `test_bch_address`, `test_polynomial_digit`, `test_galois_qudits`
and `test_quantum_rs`, plus `test_lp_mitten` (non-Abelian/cyclic LP & Mitten planted controls).
`test_packet_basis` is not in the registered battery; run it with
`python3 -m unittest ftqc_codes.test_packet_basis`.
Without CaDiCaL or Lean it skips two legs (SAT, Lean) with named lines. The
self-test alone runs 3,187 checks in 6.5 s on an Apple M2, and the whole battery takes 11 s
([FTQC overview](../FTQC.md#run-all-ftqc-batteries)).

- GF(2) identities; leg A against full enumeration; hierarchical decoding;
  the CNF direction test; the LRAT checker on banked proofs; BCH; cuts;
  concatenation; CLI exit codes.
- Interchange: qLDPC BB144, a mapped LP(6,2), the Okada–Kasai PP256 `.mtx`,
  the QuantumExpanders.jl D₈ [[36,8,3]]; coordinate-map validation; expansion
  budgets checked before allocation; construction replay.
- Bases: paired-basis verification, slot swaps and stabilizer dressings,
  signed Y checks, Lee's odd-order spectral bases with the even-order
  refusal, cyclic LP seed orbits, Hirasaki–Lee extension maps.
- High-rate families: L = 1 HGP equivalence, finite LP, nonabelian two-block
  group algebra and BB reconciliation, balanced products, D₈ and S₃ quantum
  Tanner codes with `checked`/`assumed` hypothesis tags, pair-partition codes
  with `paper_claims` kept apart from `proved_lower`; leg G against leg A.
- Actions: signed replay of externally discovered generators and of the GB
  phase fold.
- Graded blocks: the finite checks described on the pages for the
  Reed–Muller carry, packed and concatenated idle memory, BCH slot addresses
  and polynomial digits.
- Planted controls, each refused: a lower bound above the witness or without
  evidence, a forged lighter witness, a stabilizer offered as a logical, a
  matrix edited under a stale digest, a wrong k or t, edited cut
  certificates, and a forged enumeration count (caught by `--full`).

### FOOTGUNS

- `lower` is what a leg proved, never a paper claim. Read `claims` before
  quoting a distance for a large family.
- Leg A is the default. For large codes it stops at its combination budget
  and says so; a lower end below the upper end is an open interval, not a
  refutation.
- Leg D rests on the BCH theorem (cited, not kernel-checked) and an exact
  computation of the zeros; leg E on a five-line lemma; leg F on a ten-line
  product lemma. Leg C rests on the Lean kernel and the compiled-evaluation
  axioms that Lean-QEC's `bv_decide` and `native_decide` tactics introduce:
  `leangen.classify_axioms` partitions `#print axioms` into `standard`
  (`propext`, `Classical.choice`, `Quot.sound`), `compiler_trust`
  (`Lean.ofReduceBool`, `Lean.trustCompiler`), and `unexpected` (such as
  `sorryAx`, which fails the leg). For small codes where a pure-kernel proof
  without `compiler_trust` is desired, decide over finite vectors (`decide`)
  in custom Lean 4 code instead of the BitVec/SAT template.
- Reordering logical slots or dressing representatives by stabilizers keeps
  `code_sha256` and changes `basis_sha256` and the physical Paulis that a
  surgery measures. Consumers must bind both digests.
- Lee's character-packet spectral basis needs an odd group order. For even
  lifts (`LP(8,4)`, `PP256`) use `--method binary`.
- An action receipt is a statement about the code and its basis. It says
  nothing about couplers, timing or faults; `ftqc_gadgets installed-action`
  checks a physical route.
- The optional producers under `producers/` need packages that shadow
  BootLoops names (the PyPI `galois`). Run them with `PYTHONPATH` unset.

### KNOWN GAPS

- Exact distances of the large high-rate families are out of reach; their
  receipts carry upper witnesses and partial lower bounds.
- Lean proofs exist only where leg C was run against a built Lean-QEC; the
  default battery does not run it.
- No distance legs for non-CSS codes.

CREDIT: Lean-QEC SAT/BitVec distance reduction: M. Ehatamm, Y. Lee, X. Wu,
R. Tao (arXiv:2605.16523, Apache-2.0). Information-set enumeration: A. Brouwer
and K.-H. Zimmermann (Grassl 2006). Sinz sequential counter (CP 2005); LRAT:
Cruz-Filipe et al. (CADE 2017); CaDiCaL: A. Biere et al. High-rate QEC
constructions and symmetries: J.-P. Tillich & G. Zémor (arXiv:0903.0566),
P. Panteleev & G. Kalachev (arXiv:2012.04068, arXiv:2111.03654), N. P.
Breuckmann & J. N. Eberhardt (arXiv:2012.09271), A. Leverrier & G. Zémor
(arXiv:2202.13641), H.-K. Lin & L. P. Pryadko (arXiv:2306.16400), S. Bravyi et
al. (Nature 627, 2024), T. R. Scruby, T. Hillmann & J. Roffe (arXiv:2406.14445),
N. Raveendran, D. Declercq & B. Vasić (arXiv:2503.07567), J. Y. Lee
(arXiv:2607.05386), K. Okada & K. Kasai (arXiv:2607.14091), H. Zheng et al.
(arXiv:2607.28605), Y. Hirasaki & J. Y. Lee (arXiv:2607.28621), L. Berent,
L. Z. Cohen & A. O. Quintavalle (arXiv:2609.11723), J. Y. Lee et al.
(arXiv:2609.30069), and N. Maskara et al. (arXiv:2610.06749). The optional
producers drive qLDPC and AutQEC.

#### C++17 Sharded Orbit Minimum-Weight Accelerator (`orbit_minweight_fast`)

- `tools/ftqc_codes/accel/orbit_minweight_fast.cpp` (`export_orbit_minweight_spec` and
  `eval_orbit_minweight_cpp` in `orbit_minweight.py`) provides zero-float bitset
  branch-and-bound distance exclusion matching `orbit_min_weight` node counts and
  witnesses bit-for-bit, with exact prefix-tree sharding (`--shard-idx`, `--shard-mod`)
  for HPC batch runs up to `n <= 2048, m <= 1024`. Build via `make -C tools/ftqc_codes/accel`.

### Code automorphisms

`action` certifies an ordered push
permutation, Clifford layers or a phase fold on a named logical basis, and
`verify --code` regenerates the signed images. The
[worked examples](../FTQC.md#code-automorphisms) include a non-CSS code, a
signed GB fold and optional external discovery. `certify rm15` gives the
punctured Reed–Muller code of the [staged logical gates](../ftqc_gadgets/STAGED.md);
its first seven sites (0 to 6) follow the Steane code's site order.

### Transversal arithmetic on graded blocks

Five modules give exact parameters and finite checks for blocks used by the
arithmetic gadgets. Each has its own page with the proof and a replay command.

- [Punctured Reed–Muller carry](CARRY_RM.md) (`carry_rm.py`): both CSS
  distances of the degree-graded blocks and the degree condition under which
  a coordinatewise CCX is a logical CCX.
- [Packed idle memory](PACKED_IDLE.md) (`packed_idle.py`): idle spectator
  qubits stored in dual-containing BCH blocks, with an exact memory bound.
- [Concatenated idle memory](../ftqc_experimental/codes/CONCATENATED_IDLE.md) (`concatenated_idle.py`):
  the same memory charged over a whole idle interval, optionally with
  five-qubit inner blocks.
- [BCH address certificate](BCH_ADDRESS.md) (`bch_address.py`): a paired
  63-site logical X and Z for slot 3 of the packed memory, and its relation to
  all other slots.
- [Polynomial field digits](POLYNOMIAL_DIGIT.md) (`polynomial_digit.py`): a
  prime-field digit stored in evaluation symbols, where logical addition is a
  cyclic permutation of the symbols.

### Non-Abelian LP and Mitten Codes (`lp_mitten.py`)

**What it does:** Wraps `constructions.group_lifted_product`, `constructions.lifted_product`,
and `families_highrate.two_block_ga` to build Pinnacle weight-6 GB codes (`gb30`..`gb510`),
Lifted-Surgery codes (`radial198`, `gb210`, `ghp882`, `bb144_lp3x3`, Pandey non-Abelian 2BGA
`na2bga_*`), Oratomic cyclic LP/BB codes (`lp35_1122`, `lp37_*`, `bb_248`), and Oratomic/Caltech
Mitten (`mitten150`..`mitten975`, structured mittens) using validated GAP group multiplication
tables (`data/mitten_groups.json.gz`), while adding `verify_square_invertible` and
centralizer-based automorphism inference (`orbit_minweight.infer_default_automorphisms`).

**When to reach for it:** Whenever benchmarking high-rate cyclic or non-Abelian lifted-product
or two-block group-algebra processor/memory families, or verifying whether `L(a_1)` and `R(b_1)`
are invertible over `GF(2)` for canonical logical bases.

**What its output means:** Constructors return standard `CSSCode` objects with provenance and
square-invertibility metadata; `verify_square_invertible` raises `certify.Refusal`
(`SQUARE-INVERTIBILITY-FAILED`) if either block has rank `< |G|`. Large `NAMED` entries report
published upper distance bounds under `paper_claims`, distinct from proved `lower` bounds.

**Acceptance test:** `python3 -m unittest ftqc_codes.test_lp_mitten` checks independent `D_5`
and `Z_7` planted-truth constructions, 4 single-defect failure controls (`B1-a`..`B1-d`),
Leg G vs. SAT/LRAT distance agreement on `gb30`/`gb62`/`na2bga_72`, and catalog commutation.

### Galois Extension Qudits and Quantum Reed--Solomon (`galois_qudits.py`, `quantum_rs.py`)

**What it does:** Implements exact bitmask GF(2^s) field arithmetic (`s = 1..12`), trace-dual and
self-dual bases (including constructive non-normal self-dual bases when `4 | s` and the Wills
`s = 11` self-dual normal basis on `t^11 + t^2 + 1` with `97`), plus generalized quantum
Reed--Solomon codes over GF(2^s) and symplectic binarization into binary CSS codes. Provides exact
MDS weight enumerators, Theorem 4.4 collision numerators, Tier-1 space and time-like repetition
tails (failing closed on strict-majority even-`r` ties), exact Fubini-tilde moments, and
hardened Remark 13 / TLF-3 cat-retry bounds (`RSBB-1`, `RSBB-4`). Zero IEEE-754 floats.

**Acceptance test:** `python3 -m unittest ftqc_codes.test_galois_qudits ftqc_codes.test_quantum_rs`
verifies `O1` cross-checks against `ftqc_magic.galois.GF2Ext`, small-field `s = 2, 3, 4` exact
MDS checks (`P0`--`P2`, `P4`), `4 | s` impossibility refusals, and AST zero-float compliance.

### License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).

## Modules

Test modules and `__init__.py` files are not listed.

- `__main__.py`: command line: `certify`, `verify`, `construct`, `basis`, `action`, `spec`, `families`
- `action_domain.py`: signed stabilizer inputs for `action`, including codes that are not CSS
- `automorphisms.py`: signed Clifford actions on a code and a named logical basis (`ftqc_codes-action-1`)
- `basis.py`: paired logical bases, signs and basis changes (`ftqc_codes-basis-1`)
- `bch.py`: leg D: BCH distance bound for cyclic codes
- `bch_address.py`: paired logical coordinates and read parities for packed BCH memory
- `carry_rm.py`: punctured Reed-Muller blocks for coordinatewise Toffoli gates
- `certify.py`: builds and verifies code-fact receipts (`ftqc_codes-receipt-1`)
- `cnf.py`: leg B: the CNF whose unsatisfiability proves a weight bound
- `codes.py`: the `CSSCode` type, code families and named codes
- `concat.py`: leg F: distance bound for a concatenated code
- `constructions.py`: algebraic constructors and their receipts (`ftqc_codes-construction-1`)
- `cuts.py`: leg E: distance bound from disjoint logical supports, for k = 1
- `families_highrate.py`: named high-rate families built from the constructors
- `galois_qudits.py`: exact GF(2^s) arithmetic and trace-dual bases
- `gf2.py`: GF(2) linear algebra on Python integers
- `gf2ext.py`: exact arithmetic in GF(2^s)
- `hier.py`: inner-then-outer decoder of a concatenated code and its radius certificate
- `interchange.py`: imports JSON and MatrixMarket matrices with coordinate maps (`ftqc_codes-import-1`)
- `leangen.py`: leg C: writes and builds a Lean 4 distance proof
- `lp_mitten.py`: lifted-product and Mitten codes from group multiplication tables
- `lrat.py`: LRAT proof checker
- `minweight.py`: leg A: exact minimum weight by information-set enumeration
- `orbit_minweight.py`: leg G: minimum weight reduced by verified automorphisms, with an optional C++ search
- `packed_idle.py`: BCH block memory for qubits that only idle
- `packet_basis.py`: packet decomposition and systematic logical bases
- `polynomial_digit.py`: a prime-field digit stored in evaluation symbols
- `producers/discover_actions.py`: optional external search for automorphisms (needs qLDPC and GAP, or AutQEC)
- `producers/qldpc_export.py`: optional exporter from the Python `qLDPC` package
- `quantum_rs.py`: binarized quantum Reed-Solomon codes and exact failure bounds
- `sat.py`: leg B: runs CaDiCaL and checks its proof
- `selftest.py`: the test battery
- `symmetry.py`: structured logical bases and checks of symmetry and lift maps
- `transversal_ccz_verify.py`: exact test that a transversal CCZ acts correctly on a code.
- `uhr_css.py`: load the ultra-high-rate CSS codes by name or descriptor

## PP4 Wave 1 Extension: Minimum-Support Logical Product (T9; 2026-12-26)
- **`find_min_support_logical_product` (`orbit_minweight.py`):** Searches free placement of `weight` distinct logical operators (pure `Z` or pure `X`) using overlap-guided greedy expansion plus multi-start stabilizer-coset reduction, checking commutation, nontriviality, and exact dual symplectic indices. **Believe it when:** verified on `[[4,2,2]]` known answer and dual-pairing assertions pass.
