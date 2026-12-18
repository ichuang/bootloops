# tools/ — the BootLoops toolkit packages

One directory per package. Every package carries a `GUIDE.md` — purpose, when to
reach for it, its acceptance gates and known hazards, and a link to its page on
[bootloops.ai](https://www.bootloops.ai). The thematic roster (what belongs to what) is `../toolkit/ours/README.md`; the
working recipes are `../toolkit/ours/RECIPES.md`; external engines the packages drive are catalogued in
`../toolkit/external/TOOLS.md`. The engines Eichler.jl, SOFIA.jl (a Julia translation of SOFIA) and
Leviathan (a Julia port, in part translated from the code of Chestnov, Crisanti and Giroux and of
DiscKosky) ship in full
under `../upgrades/`; the patched forks of Kira, Blade and AMFlow.cpp that several packages drive
live in their own repositories, listed in [`../upgrades/ENGINES.md`](../upgrades/ENGINES.md)
together with the environment variables through which the packages find the built binaries.

The [FTQC automorphism workflow](FTQC.md#code-automorphisms) links signed code actions, installed circuits, decoders and resource accounting across the eight core FTQC tools.

**Scope.** These are the general-purpose packages. Code specific to an individual
problem (per-problem evaluators, results-table scripts, single-result engines) is not
in this repository — it ships with the problem pages on
[bootloops.ai](https://www.bootloops.ai), beside the results it produced.

**Time standard.** A package's default battery completes in ~20 s on a laptop; heavier tiers go behind flags.

**Two terms used throughout.** A *banked* value, fixture or receipt is one that passed its acceptance
battery and was then stored read-only as reference data; batteries compare fresh output against banked
objects. The *value of record* (form, figure, point of record) is the single banked object a package
treats as authoritative when several candidates exist; anything else is a candidate or a control.

**Flat files at this level** are compatibility shims and members that provide the
packages' flat import names (`mplll*.py` and `pslq_gate.py` →
lockpick; `thiele_gate.py`, `li2close.py`, `pathgrid.py` → ratfit;
`quad_probe.py`, `ell_subst.py`, `oracle_registry.py` → gatekeeper;
`numkin_harvest.py`, `numkin_sweep.sh`,
`shift_opt.py` → numkin; `parallel_kira_gen*.py` → kira-stack; `maxcut_*.py`,
`deriv_m2.py`, `sparse_cascade.py`, `pf_rank.jl` → maxcut/dipstick).
`fixtures/` is the shared fixture home.

## Verification classes

Every package ships behind an acceptance battery. What runs from a cold
clone differs by package:

- **selftest** — the battery or selftest runs green from the clone as shipped.
- **partial** — the public legs run green from the clone; legs that read internal
  reference data, or need an external engine you must build first, are marked in the
  GUIDE and skip or fail closed with a named error.
- **smoke** — no battery of record; smoke checks (worked examples, refusal paths,
  positive/negative controls) verified.
- **data-gated** — the package operates on data you supply (or a reference-data
  root that does not ship with the clone); without it, it refuses loudly by design.
  The refusal is exit code 4 with the reason printed; `run_selftests.py` reports
  that as REFUSED (by design). Any other nonzero exit of a data-gated battery
  (an import error, an assertion, a timeout) is a FAIL, as in every other class,
  and so is an exit 4 without a printed reason.

## Package index

The [FTQC tool guide](FTQC.md) explains what the eight core FTQC tools check, what they do not, how their receipts connect, worked examples, the loosely coupled `ftqc_non_css` companion for non-CSS and rate-one-half codes, and the [command for running all the FTQC batteries](FTQC.md#run-all-ftqc-batteries).

| package | what it is | battery |
|---|---|---|
| `abacus/` | certified point counts, Frobenius charpolys, and L-factors for abelian fourfolds from a period lattice | selftest |
| `amflow-kit/` | the house kit around the AMFlow.cpp fork: three gates that validate `amflow_cli solve_integrals` output (lint, smoke, A/B compare), the offline IBP-cache key predictor hashing the canonical jobs.yaml form the fork hashes (`amflow_kit.keypred`), and the shared launch memory fence with post-spawn `/proc/<pid>/environ` readback and abort by pid (`amflow_kit.memfence`) | partial |
| `annihilator/` | Picard–Fuchs / holonomic operator from an exact series alone (minimal P-finite recurrence + θ-form ODE) | selftest |
| `ansatzer/` | Ansatzer — predicts residual symbol-ansatz dimension per weight after structural cuts, before oracle-farming | selftest |
| `baller/` | arbitrary-precision ball arithmetic for science — the certified instruments under one front door; its hygiene wing owns the dps_lint mpmath import-time-dps AST linter (`python3 tools/baller/baller/dps_lint.py FILE_OR_DIR ...` / `python3 -m baller.hygiene lint ...`, battery leg L21) and the purity-scan literal scanner | partial |
| `blade/` | Python port of Blade (X. Guan, X. Liu, Y.-Q. Ma, W.-H. Wu; MIT): Wolfram-free block-triangular IBP pipeline (BT search, per-point probes, symbolic tables) | partial |
| `clinch/` | certified local interval-Newton convergence certificates for fitted hierarchy optima | partial |
| `coalescer/` | connection coefficients of a Fuchsian operator onto its fractional-power (finite-monodromy) Frobenius branches by spectral projection of the local monodromy; generic door --op FILE.json (your operator + exact seed; template examples/gauss_2f1.json), banana threshold = the worked example (--masses) | selftest |
| `cosmoflow/` | FRW/dS wavefunction and correlator integrands and letter alphabets for an arbitrary site graph (chains, rings, stars, multi-loop polygons) via `alphabet_graph(nv, edges)` / CLI kind `graph`, plus the Cayley-Menger Baikov polynomial of any 1-loop n-gon; the 1-loop triangle numerics (oracle, maxcut periods, two-site chain) ship as the worked example under `examples/triangle/`. Unrelated to the CosmoFlow package of Werth, Pinol and Renaux-Petel (arXiv:2402.03693). | selftest |
| `counterweight/` | Counterweight: an implementation of R. N. Lee's algorithm (arXiv:1411.0911) for ε-factorization of Kira-built connections, without Mathematica (with `canonical_form/` member) | selftest |
| `cutbasis/` | geometric master-basis selector on the maximal cut (arXiv:2511.15381 Algorithms 1–3) writing Kira preferred_masters, with the certified reducer comparison (`evaluate`) | partial (the reducer check needs Kira and Fermat; skipped with a named line otherwise) |
| `dipstick/` | pre-compute triage: PF order / GKZ rank / count / cycle-type probes before committing a farm, plus the expansion-by-regions completeness certifier (`regions` member: Newton-polytope facet census, two independent checks; julia + Oscar, skips by name without them); carries `run_msolve_capped.sh`, the mandatory address-space-cap wrapper for every msolve exec | selftest |
| `dogtag/` | Dogtag — integral-family identity checks before compute is spent on a family file: isomorphism to a catalog family up to loop-momentum relabeling, planar or crossed in the physical leg order, cut signature, family-versus-drawn-graph compare (catches family/topology mislabels; formerly `topology-audit`, script `topology_audit.py`); member loomcheck/: Yangian/loom/fishnet applicability screen for position-space conformal integrals | selftest |
| `eichler/` | members of the Eichler.jl family (engine in `../upgrades/Eichler.jl`): `mirror6`, an exact mirror-map / instanton-number fingerprint engine for MUM points of D-finite operators with a published-number control battery; `theta9`, certified Siegel theta-constant observables; and `genus2`, genus-2 curve identification and recognition hygiene (Igusa–Clebsch invariants, Mestre reconstruction, recognition-free candidate arbitration, the PSLQ recognition law as structure) | partial |
| `ellipticus/` | Ellipticus: certified evaluator for elliptic multiple polylogarithms and iterated integrals on an elliptic curve from an exact curve/family spec (letters, word, point, precision in; certified values out); members ellred (standard-elliptic reduction) and gmtel (Gauss-Manin q-telescoper); formerly empl_eval | selftest |
| `emitall/` | claims-integrity harness: re-emit every quoted headline number from its receipt, fail on drift; document-side members `battery.py` (paper claims rows) and `paper_seams.py` (comment-swallow seam gate over a paper's tex tree) | selftest |
| `eras/` | ERAS — dependency-tamed certified enclosure forms in a shared parameter, with the consumer-pluggable adversarial verification battery | selftest |
| `famhar/` | multi-sheet family evaluator harness over a 2-var dlog connection (one JSON config per family; affine + polynomial letters) | selftest |
| `ffcapital/` | exact salvage of FireFly `ff_save` reconstruction state from dead or capped runs, fail-closed | data-gated |
| `formglue/` | glue around FORM 5: traces, color, term-stream rewriting, MZV evaluation, GRACE integration | partial |
| `frobenius-boundary/` | family-agnostic Frobenius-branch boundary machinery at var=∞ for non-analytic anchors | data-gated |
| `ftqc_aft/` | algorithmic fault tolerance with correlated decoding (`ftqc_aft-circuit-1`, `ftqc_aft-factory-1`, `ftqc_aft-compose-1`, `aft-correlated-cert-1`): active-epoch spanning-tree LOP pullback projector (`AFT-1-v7`, `AFT-2-v2`), Resolvent Sub-Harmonic CW window partition and split Placement-B Knill barriers (`AFT-3-v6`), `Rule P-B` qLDPC cluster routing, and two-stage inside-Bayes transversal AFT magic factories (`AFT-5-v2`) with controls `C95`–`C104`, plus placed-window engine `aft-correlated-cert-2` (`placed_compiler.py`, `placed_verify.py`, `baseline_all2all.py`, `C123`–`C130`) | selftest |
| `ftqc/` | shared FTQC receipt provenance, schema compatibility registry, four-tier cross-version verifier (`EXACT`, `CLAIM-EQUIVALENT`, `SOUND-STRONGER`, `REFUSED`), historical `replay-at`, spec migration, and standard SVG/HTML/MD/text visualization (`python3 -m ftqc`) | selftest |
| `ftqc_codes/` | certified facts about CSS codes (`ftqc_codes-receipt-1`): n, k, d_X, d_Z, t and lightest stabilizers as intervals with witnesses and the proof leg behind each lower bound (enumeration, SAT with re-checked LRAT, Lean 4 on Lean-QEC (Ehatamm, Lee, Wu, Tao, arXiv:2605.16523), BCH, cuts, concatenation, symmetry orbits); construction and logical-basis receipts for high-rate families (including Pinnacle GB, Lifted-Surgery Radial/2BGA, Oratomic cyclic LP, and Mitten codes); signed code-action receipts; GF(2^s) self-dual qudit bases and quantum Reed--Solomon binarization (`galois_qudits.py`, `quantum_rs.py`) | partial (the SAT leg needs cadical, the Lean leg needs lake and a built Lean-QEC; both skip with a named line otherwise) |
| `ftqc_compose/` | [standard grid decode/compute error floor](ftqc_compose/STANDARD_DECODE_GRID.md), [certified native carry-output arithmetic](ftqc_compose/RUNWAY_ADDER.md#eight-bit-public-addition-with-an-overflow-output), [joins of certified operations](ftqc_compose/README.md), including [two-stage carry bounds and a 512-bit workload](ftqc_compose/CARRY_HANDOFF.md) and [three stages with a physical rail-window shift](ftqc_compose/RAIL_WINDOW_SHIFT.md), [their protected packed fetch](ftqc_compose/PACKED_FETCH.md), and a [complete 512-bit CRT coset adder](ftqc_compose/CRT_ADDER.md), a [264,034-qubit polynomial implementation](ftqc_compose/POLYNOMIAL_ADDER.md), the [54-tick radix implementation and 512-bit Cuccaro comparison](ftqc_compose/CUCCARO_COMPARISON.md), the [shared-gauge reverse Toffoli](ftqc_compose/PROTECTED_REVERSE.md), [three active forward stages](ftqc_compose/PROTECTED_FORWARD_THREE.md), the [complete modular-share Cuccaro evaluator](ftqc_compose/MEASURED_SHARE_ADDER.md), and a [certified packed writeback](ftqc_compose/PACKED_WRITEBACK.md): typed contracts and level reduction after He, Nguyen and Pattison (including `verified-gadget` discharge), [extended-rectangle renormalization and threshold lower bounds](ftqc_compose/GUIDE.md#discharged-level-reduction-and-multivariate-renormalization), local-stochastic and [fault-cone tail bounds](ftqc_compose/GUIDE.md#tail-bounds-over-fault-cones), [purification-tree contracts](ftqc_compose/GUIDE.md#filter-calculus-for-purification-trees) under independent or local-stochastic noise, the [closure of a two-level program](ftqc_compose/GUIDE.md#closure-of-a-two-level-program) from the noise condition alone, [regions of several noise rates](ftqc_compose/GUIDE.md#regions-of-several-noise-rates), [schedule volumes](ftqc_compose/GUIDE.md#volume-of-a-schedule), [whole-algorithm space-time and error certificates (`algorithm-cert`, `multi-call-runway-adder`, physical `and2` factories)](ftqc_compose/GUIDE.md#algorithm-space-time-and-error-certification), distillation carried into a logical T; compiled surface PPR & two-stage factories (`surface_magic_factory.py`), pooled corridor retry banks, spectator memory & 5-rate Bernoulli Peierls; Pinnacle in-block & Oratomic 5-block magic accounting (`inblock_factory.py`); concatenated quantum RS-over-BB engine `concat-rs-bb` (`rs_over_bb.py`, `rs_over_bb_gates.py`, `rs_over_bb_bicycle.py`); `ftqc_algo_cert-4` QASM3 DAG/Window-Wall/clock enforcement (`qasm_dag.py`), GF(2) transversal-CCZ verification (`transversal_ccz_verify.py`), and certified qLDPC magic factories (`qldpc_magic_factories.py`) | selftest |
| `ftqc_decoders/` | checks of concrete decoders in exact arithmetic (BP+OSD, BP+LSD, Relay-BP, Union-Find, Blossom matching, SSF with metachecks, SAT minimum-weight): exhaustive radius certificates at small radius, trapping-set witnesses, logical-error bounds under printed assumptions, all-order [matching-graph Peierls bounds](ftqc_decoders/GUIDE.md#matching-graph-peierls-enclosure-matching_peierls) for surface codes and [exhaustive cluster-Peierls bounds](ftqc_decoders/GUIDE.md#hypergraph-cluster-peierls-enclosure-cluster_cert) for qLDPC codes under localized decoders, a [two-sided linked-cluster enclosure](ftqc_decoders/GUIDE.md#linked-cluster-enclosure) for localized decoders, [exact eigenvalues](ftqc_decoders/GUIDE.md#exact-eigenvalue-by-the-web-expansion) of small problems to all orders, Stim `.dem` and sinter interchange, exact Bernoulli MGF & 5-rate J3 noise in `matching_peierls`, audited external decoders (Tesseract, PyMatching, ldpc) | selftest |
| `ftqc_extractors/` | [logical measurements on encoded memory](ftqc_extractors/README.md): static, phenomenological and circuit-level receipts for HGP, BB144 and general CSS surgery and extractors, transversal block readings, Clifford+T compilation onto installed couplers, logical T with an ideal magic state, in-situ injection | selftest |
| `ftqc_faults/` | physical faults in scheduled Clifford circuits: the audit engine (location faults in one circuit) and the ZX engine (fault equivalence between circuits), with a bridge that checks both on the five-ancilla Steane extractor. The audit engine gives the fault model, circuit and fault distance as intervals with replayable witnesses, strict fault tolerance at low order and a location census, by exact enumeration and SAT with a re-checked LRAT proof, optionally cross-checked against Stim; the ZX engine computes w-fault equivalence two independent ways, checks ZX rewrite proofs, synthesizes cat/Shor/Steane gadgets and flag decoders after Rodatz, Poór and Kissinger (arXiv:2506.17181v4), and writes exact-rational stochastic gadget contracts (`ftqc_faults-zx-contract-1`). [Guide](ftqc_faults/GUIDE.md) | partial (the SAT leg needs cadical, the Stim leg needs the stim package; both skip with a named line otherwise) |
| `ftqc_lppm_factories/` | [exact zero-float L-PPM compiler, optimizer, and qLDPC/catalytic auditor](ftqc_lppm_factories/GUIDE.md): arbitrary CSS/`BinaryFactory`/`BorrowedIdentityFactory` L-PPM compilation (`compile_css_factory`), exact P-Thm-2 `symbol_proof` CCZ->TOF projection synthesis and Frobenius-triorthogonal even-weight code finder (`compile_symbol_ccz_factory`, `search_open_box_r9`, `search_open_box_r12_even`), multi-start DSATUR/`C!` cycle-permutation `V_run` compression (`compress_lppm_schedule`), disjoint `Q(omega_8)` statevector & CPTP catalyst/W1-EC receipt verifiers (`statevector_verify_lppm`, `catalytic_lppm`, `qldpc_audit`), SPEC-§4.3 competition champion DAG rewirer (`champion_wiring`), and GF(2)-pivot mixed-fleet surgical optimizer (`mixed_fleet_opt`: `surgical_optimize_champion_dag`, `pack_1d_hetero_batches`, `gf2_independent_syndrome_pivots`, `P0`–`P6`) | partial (P4 competition-verifier leg needs `COMP_ROOT` or sibling `comp/` checkout; skips with named line otherwise) |
| `ftqc_lppm_peak/` | zero-float peak-qubit × duration (`V_box`) and total-volume (`V_total`) optimizer for L-PPM FTQC schedules, factories, and DAG buffers (`optimize_factory_peak`, `optimize_factory_vrun`, `joint_optimize_buffer_and_jit`, `joint_optimize_vtotal`) | selftest (P4 data-gated on `COMP_ROOT`) |
| `ftqc_lang/` | [hermetic zero-float gas-metered AST-sandboxed competition entry DSL](ftqc_lang/GUIDE.md) (`ftql-2`/`v2.1`, `.ftq`, optional `max_int_bits=None` + `max_arith_gas`), canonical `ftqc_cert_ir-1` IR, mechanical `trust_boundary.py` provenance registry, hash-verified `cert_cache.py`, timer/scheduler verifier, `9`-engine legacy lifter/compiler, `E1`–`E3` physical/`LS`-additive `placed_factory` extensions, dual `volume`/`latency` tracks, and orthogonal `composed-zones-1` hybrid engine (`C105`–`C170`) | selftest |
| `ftqc_gadgets/` | what a gadget with its decoder does to an arbitrary encoded input: the properties of Aliferis, Gottesman and Preskill at low order with replayable counterexamples, zero-postselection Steane gadgets with [coherent channel certificates and extended-rectangle malignant-pair enumerators](ftqc_gadgets/GUIDE.md#unconditional-coherent-channels-and-extended-rectangle-malignant-pairs), refinement and composition receipts, a coordinate-locality certificate for large codes, two-level receipts, purification-tree certificates, fault cones of whole correction schedules ([worked example](FTQC.md#trace-a-fault-through-a-correction-schedule)), signed surgery instruments and staged switched-T and pieceable-CCZ gates | selftest |
| `ftqc_borrowed_id/` | [zero-float companion for borrowed-identity, catalytic, malleable, and surface-compiled Singh-Gidney-Jones factories](ftqc_borrowed_id/GUIDE.md): arbitrary-level `Z[omega_{2^l}]` phase polynomials and ANF moment decoupling (`phase_poly.py`, `cyclotomic.py`), exact catalytic `[[10,2,2]]`/`[[11,1,2]]` and compressed `[[8,4,2]]` channel auditing (`catalytic.py`), Prop. 6 malleable parent cuts and check-qubit BnB recycling (`borrowed_id.py`), check-symmetry-broken `d >= 3` SAT+LRAT synthesis (`sat_d3.py`), and 19 closed-box 2D `matching_peierls` surface factory schemes (`surface_compile.py`, `ftqc_borrowed_id-receipt-1`) | selftest (CaDiCaL leg skips with a named line) |
| `ftqc_non_css/` | [loosely coupled FTQC companion for non-CSS codes and rate-one-half codes at n ≥ 1000](ftqc_non_css/GUIDE.md): stabilizer codes as symplectic bit masks with halving folds, Pauli distance proofs (`prove-distance`: CaDiCaL LRAT, symmetry-sharded `SBNB1` with an optional C++ search), Knill, Steane and flagged extraction circuits with compiled Shor-cat Steane/Knill ancilla factories (`ancilla_factory.py`), Stage-I LRAT trapping fixtures (`stage1_*.json`), and cryptographically distance-bound two-stage percolation certificates (`ftqc_non_css-percolation-2`; Stage-I contraction, Stage-II Kotecký–Preiss on the orbit quotient) whose threshold does not depend on n; enters `ftqc_compose` as `windowed-percolation-cert` and `windowed-symplectic-cluster-cert` (`ftqc_non_css-cluster-1`, `two_round_symplectic.py`, compiled Mode S2 SPAM, `cross_code_bridge`) with pinned `noise_rates` (`ftqc_problem-3`) | selftest (CaDiCaL and C++ legs skip with a named line) |
| `ftqc_uhr_gadgets/` | [certified non-Clifford gadgets for ultra-high-rate qLDPC blocks](ftqc_uhr_gadgets/GUIDE.md): generalized 2-block diagonal automorphism lifting (`two_block_automorphisms.py`), interleaved $Z_P$-equivariant CPM-PP schedules (`interleaved_schedules.py`, `group_lp_uhr_fast`), Maskara convolved Stage-0 seeds (`convolved_seed.py`), $GF(2^6)$-parallel outer Quantum Reed–Solomon + sound Bayes `[8,1,2]_8` two-tier RS-CCZ factories (`two_tier_uhr_factory.py`), and exact bipartite Moore/Higman girth-8 bounds plus depth-1 asymmetric transversal-CCZ CSS factories (`girth_and_ccz_codes.py`) | selftest |
| `lppm_reference/` | [literature reference witnesses](lppm_reference/GUIDE.md) for the L-PPM magic-state arithmetic competition: temporary-AND/unary-iteration/QROAM/adder/GF(2^n) emitters with a fixed ASAP scheduler, exhaustive factory-stack enumeration scored by the competition's verify.py, circuit × factory factorial cells, and Stride-2 Cubic Ghost Exorcism (`cge_uncompute.py`) | selftest |
| `ftqc_priced_cards/` | [Priced QEC card builders & miniature L-PPM lifters](ftqc_priced_cards/GUIDE.md): rotated surface-code (`surface_card_builder.py`) and `[[144,12,12]]` gross BB code (`gross_card_builder.py`, seq/interleaved) context/circuit generators with source-compiled C++ decoder launchers (`decoder_launcher.py`), compact 8-miniature builders including 36-AND `GF((2^4)^2)` AES S-box (`miniature_builders.py`), and single-card and mixed-distance QROM/LCU timeline and factory-DAG lifters (`lppm_lifter.py`) and fixed-start surface patch placement (`placement.py`) | selftest |
| `ftqc_qldpc_msd/` | [Symmetry-certified qLDPC, Reed-Muller & algebraic magic-state factory tools](ftqc_qldpc_msd/GUIDE.md): 3D abelian tricycle/quasi-cyclic/AG codes, zero-float symmetry certificates (`sym_cert_builder.py`), extended-BCH triorthogonal builders (`ebch_triorth_builder.py`), exterior-algebra `RM(2,9)`/`RM(2,8)` dense packers (`rm2_exterior_packer.py`), slot-transitive cyclic/multi-block search (`cyclic_sym_search.py`), output-CZ-tolerant sparse & Pure Z-Projection direct-readout compilers (`sparse_lppm_compiler.py`, `pure_z_projection_compiler.py`) (plus heterogeneous multi-state `make_hetero_bundle_spec` / `slot_specs`) with `P0`-`P8` controls | selftest |
| `ftqc_magic/` | exact statements about magic-state factories (binary, PPR, GF(2^s) trace and non-triorthogonal codes for T, CS, CCZ, CCCZ) under the standard input-error model, check-qubit recycling, Clifford-hook cultivation distances, open-boundary escape gaps, analytical SOFT cultivation and live surface transfers, qLDPC CCZ factories, and pipeline contracts with correlation rules (`ftqc_magic-receipt-1`) | selftest |
| `ftqc_uhr_cards/` | Certified competition-contract UHR price-card compiler, decoder, and 2-stage `Program-League` pricer (`circuit_ir.py`, `compact_surgery.py`, `schedules.py`, `surgery_compiler.py`, `hybrid_bridge.py`, `aut_and_inj.py`, `witness_audit.py`, `referee_bridge.py`, `program_pricing.py`, `uhr_cards.py`) with 3-zone IR, $2k$ Choi verification, 9-tick BB & hook-preserving merged schedules, `ps_radius=6` local-corner injection, exact Blossom MWPM + Telescoping Relay-BP+OSD-CS+B&B oracle (`accel/`), strict Rule 7.6 bounds, and exact 2-stage `[[15,1,3]]` pricing (`P0`–`P8`) | selftest |
| `ftqc_uncompute/` | [exact coherent arithmetic channels](ftqc_uncompute/GUIDE.md#competition-arithmetic-channel) and logical-level checks of measurement-based uncomputation (HMR with phase fix-ups, after Khattar et al.), spooky pebbling schedules and superposition masks, compositional proofs of [wide arithmetic bound to a correction schedule](ftqc_uncompute/GUIDE.md#wide-arithmetic-cuts-and-block-programs), and a rewrite advisor (R1–R7) whose results are re-checked | selftest |
| `galois/` | motivic Galois coaction-cut engine + the exact MZV relation ring it reduces against | data-gated |
| `gatekeeper/` | Gatekeeper — data-integrity + held-out-CV honesty layer that gates every closure | selftest |
| `geotriage/` | GeoTriage — per-graph maximal-cut geometry and value-fittability triage with mandatory honesty gates | selftest |
| `gpl-eval/` | GPLEval.jl — GPL/HPL evaluator matching the fit's basis conventions at arbitrary precision | partial (GiNaC cross-check legs need the external GiNaC library; see GUIDE) |
| `holonomic/` | certified analytic continuation of holonomic ODEs with Arb ball enclosures (house recipe over the ore_algebra engine; the independent oracle the house transport evaluators check against) | partial |
| `kira-stack/` | IBP reduction to masters + raw DE, with the operational recipes that keep it alive at scale | smoke |
| `landau-alphabet/` | Landau Alphabet — face-by-face Landau / symbol-alphabet derivation from a graph spec, with a completeness-honesty contract; members: the capped msolve/Singular Gröbner escalation backend for heavy faces, and `LandauAlphabet.jl/`, the Julia iterated-integral bootstrap engine (weight-graded ansätze, exact constraint assembly over Q, LLL/PSLQ acceptance gates) behind GPLEval.jl | selftest |
| `lockpick/` | the integer-relation / lattice value-fit family: mplll + pslq_gate + the curated ring-basis member | partial |
| `longhand/` | Longhand — independent numerical ground truth for Feynman integrals, done the slow honest way: (A) the arbitrary-precision Feynman-parametric evaluator (fixed Gauss-Legendre product to 40+ digits at effective dimension ≤3, nested tanh-sinh, parallel CBC-lattice QMC, closed-form elimination of F-linear parameters, the UF-spec JSON front end) and (B) `longhand.disteval`, the pySecDec disteval driver (one compiled package at one Euclidean point in three checkpointed stages, a three-way lattice compare and an acceptance check with planted-fail and foreign controls; the generic-mass five-point double-pentagon top sector as the worked example under `examples/ndpent_top`) | selftest |
| `maxcut/` | maximal-cut kit: cut-geometry classification, canonical UT rotation, maxcut DE assembly | partial |
| `membound/` | soft-region (ω→0) boundary constants as frequency-space Bessel-kernel integrals for worldline/post-Minkowskian-type expansions: ε-layer moments of user-supplied two- and three-frequency ω-cores from a JSON spec (`python3 -m membound --spec core.json`), assembled into ω^(−kε)-layer boundary vectors, with retarded/advanced i0⁺ per frequency factor and a phase-only 'fey' diagnostic flag; worked example and gate: the PM memory family (c_M = 1) | partial |
| `mixalot/` | exact Bayesian evidence for mixture models, in a box (sha-pinned assembly package); members include the exact box-moment contiguity walker `mixalot/boxwalk/` (mod-p walk + CRT, `python3 -m mixalot.boxwalk`) | selftest |
| `nestor/` | high-precision quadrature front door (digits are measured agreement between refinements, not a proven bound): node-farmed nested tanh-sinh with per-level precision ladder, plus singularity-subtracted dispersion quadrature (nestor.dispersion) with a worked one-loop-box kernel example | selftest |
| `numkin/` | freeze-one-scale rescue for stuck multi-var FireFly reductions (with basisland member) | smoke |
| `pmflow/` | self-consistent auxiliary-mass-flow CLI for cut-eikonal (PM) integral families | smoke |
| `popcorn/` | certified population-genetics likelihoods: exact/ball-certified selection-SFS vectors + gradients, certified DFE-mixing kernel, dominance; plus exact Lambda-coalescent expected SFS, float-validated two-locus moments and transient selected SFS under piecewise-constant N(t), an EPO ancestral-state join utility; exact linked two-site frequency spectra E[L_i L_j] under Lambda-coalescents with exact in/out certificates against every variable-size Kingman history, exact minor-allele folding of two-site spectra with class-membership deciders, and an exact two-site genotype projection + two-site spectrum estimator (VCF/TSV, cM or bp bins, block jackknife); certified (Arb-ball, model-conditional) enclosures of the transient selected SFS under piecewise-constant N(t) at small n, and msprime simulation harnesses — planted SFS/two-site truths with seeded synthetic genotype + polarization tables, and a two-window/two-locus Monte Carlo with jackknife errors | selftest |
| `posq/` | certified two-sided Bayesian evidence / Bayes-factor quadrature (BALLER member) | partial |
| `qinvert/` | exact consistency certificates for published summary statistics over partially released entity-level tables | selftest |
| `rankscreen/` | multi-prime parallel rank + inconsistency screen for exact-Q eliminations | selftest |
| `ratfit/` | exact rational-function reconstruction and gating suite for sampled path-DE data (Thiele/Newton/mod-p core, thiele_gate, li2close, design_grid), now with degree_alias: failure-axis triage for reconstruction failures, grid alias vs CRT height | partial |
| `seedling/` | pre-reduction front door for kira: certified predictive staging (pin/run/preflight/certify/census) + family preflight (`audit` symmetry group, `identity` transcription check) | partial |
| `subtropica/` | Unofficial Julia port of the front end of SubTropica (M. Giroux, S. Mizera, G. Salvatori, arXiv:2604.20954, MIT), driving their HyperFLINT hyperlogarithm engine without Wolfram (one GPL-3.0 file, see its NOTICE) | partial (build the engine first) |
| `surd/` | Surd — exact hyperlogarithm integration of three-fold Cheng-Wu integrals on a one-parameter kinematic slice with radical (square- and cube-root) last-variable letters carried exactly: a-priori-alphabet fibration in Q[x,t,j]/(j²+1), function-level third step in Q(i)(t)[ρ]/(L), weight ≤ 3 hyperlogs with exact coefficients, structure tools and certified Arb reference evaluators (LO QCD/N=4 collinear four-point energy correlator as the worked case) | partial |
| `terrier/` | unified string-vacua/F-theory suite: certified CY period values, lattice wing, census wing | partial |
| `tropical-sampler/` | Borinsky–Sattelberger–Sturmfels–Telen (BSST) tropical importance sampling (arXiv:2204.06414 Algorithm 1, exact-fraction reimplementation) + `cegm_gj/` certified-value leg (tropical-cone Gauss-Jacobi, 30-60d two-run gates) | selftest |
| `trust/` | the reduction-verification triad — three checks with disjoint core lineages (vendored lpsyz + the strata streamed-IBP certifier + the receipt per-(point, prime) lambda-multiplier certificate tool for IBP/Laporta reduction tables, all inside); one command `sh tools/trust/selftest.sh` runs the import/pin gates, the receipt member battery and the strata member gates | partial |
| `vopclose/` | full-A function-level closure engine for a UT/graded 1-D path-DE | selftest |
| `wayfinder/` | Wayfinder — the eps-graded DE-transport pipeline: one evaluator contract, certified transport, Frobenius landings, the dlog-connection sampler wing, the engine-agnostic eps->0 limit extractor (epslimit: Laurent/Richardson extrapolation of an external engine's eps-grid) and the FLINT exact rational-function exporter (flintexport) | partial |
| `winnow/` | upgraded-Laporta F_p eliminator library with native lambda-witness receipts — Seedling's exact elimination engine (`import ibplapper`) | partial |

62 battery entries (`wayfinder` includes the sampler wing; `counterweight`
includes `canonical_form/`; `landau-alphabet` includes the Gröbner escalation
backend and `LandauAlphabet.jl/`, the Julia engine `gpl-eval` builds on).
The one operations package, Turnstile (admission control for long jobs on a
shared machine), lives under [`../ops/`](../ops/README.md) rather than here; it
is outside this index and outside `run_selftests.py`, and its self-test is
`bash ops/turnstile/selftest.sh` from the repository root.

## Not in this repository

- **Problem-specific code** — per-problem evaluators, results-table scripts, and
  single-result engines ship with their problem pages on
  [bootloops.ai](https://www.bootloops.ai), not here. The per-row closed-form
  evaluators are an instance: they ship with
  their problem pages — the sunrise, kite, and banana bundles on the site.
  Three packages the site's tool pages describe — Recount, Actuary and
  Trireme — are in the same position: as built they are tied to the projects
  they served, so they are not part of this release; their general kernels
  return in a later one.
- **External engines** — Kira, FireFly, FORM, AMFlow, Blade, FLINT, msolve,
  Singular, OSCAR, and the rest are catalogued with versions, licenses, and
  obtain-upstream notes in `../toolkit/external/TOOLS.md`. The engines Eichler.jl,
  SOFIA.jl and Leviathan ship in full under `../upgrades/`; the patched forks of Kira, Blade and
  AMFlow.cpp live in their own repositories, listed in
  [`../upgrades/ENGINES.md`](../upgrades/ENGINES.md).
- **JaCK & Jill** — the exact and certified Bayesian-evidence package for
  phylogenetic models (Python package `phyloexact`) lives in its own
  repository, `jackandjill` (published beside this one),
  with its own self-certification suite. Its big-integer printer follows CPython's
  int_to_decimal (Tim Peters, PSF License) and its sampling kernel uses Vigna's public-domain
  generators. The Mixalot `boxwalk` member's example that builds a
  Jukes–Cantor quartet vendors the two small kit modules it needs under
  `mixalot/mixalot/boxwalk/examples/jc_kit/`.

Some packages keep sha-pinned records (pin ledgers, battery logs) in-tree; these are the packages' verification chain and are not meant
to be edited — the selftests check the pins first and refuse to run on a modified
tree.
