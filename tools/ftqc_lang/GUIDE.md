# ftqc_lang

## What it does

`ftqc_lang` is a small language for writing a fault-tolerant program entry: the problem, the logical circuit, the
code blocks, the magic-state factories, the links between them and the schedule. A `.ftq` file looks like Python
but runs in a restricted interpreter with no imports, no file access and no floating-point numbers.

The package compiles a `.ftq` file into a fixed intermediate form (`ftqc_cert_ir-1`) and then into an
`algorithm-cert` input for `ftqc_compose`, which does the certification. It can also turn an existing
`algorithm-cert` input back into a `.ftq` file.

## When to use it

Use it when an entry is easier to write as a program than as JSON, when several kinds of code block are combined
in one entry, or when the file comes from someone you do not trust and must be evaluated safely.

Use a neighbour instead in these cases:

- You already have an `algorithm-cert` JSON input, or one study of another kind: call `ftqc_compose` directly.
- You want the error of one transversal circuit or factory: `ftqc_aft`.
- You want to check that a circuit computes the right arithmetic: `ftqc_uncompute`.
- You want to check an existing receipt: `python3 -m ftqc verify`.

## What the output means

- `check` prints JSON with `status: "OK"` and the hash of the intermediate form. It checks that the file compiles.
  It does not certify an error bound.
- `compile` writes the intermediate form and the `algorithm-cert` input. Neither is a certificate.
- `verify` recompiles the entry, compares it with the files you pass, and runs the certification. It prints
  `status`, `engine`, `Q_peak` (physical qubits), `D_ticks` (ticks), `V_QxD` (qubit-ticks) and `eps_total_sci`
  (bound on total error). With `--receipt-out` it writes an `ftqc_compose-2` receipt.
- `lift` writes a `.ftq` file. `fmt` prints a summary of the intermediate form.

A refusal prints `ERROR: CODE: reason` and exits 2. For example, a file with no `ENTRY` gives
`FTQL-MISSING-ENTRY`. The table under Usage lists the code families. The status words and their meaning are
those of `algorithm-cert` in the [`ftqc_compose` guide](../ftqc_compose/GUIDE.md).

## Before you believe it

This test compiles a two-zone entry twice, checks that the outputs are identical, and certifies it. The second
test plants circuit errors that must be caught. Together they take about 10 seconds:

```sh
PYTHONPATH=tools python3 -m unittest \
  ftqc_lang.test_ftqc_lang_controls.FtqcLangControlsTests.test_L0_determinism_and_composed_zones_end_to_end \
  ftqc_lang.test_ftqc_lang_controls.FtqcLangControlsTests.test_L10_planted_truth_netlist_checker
```

The full battery takes one to two minutes. It needs a checkout of FTQC_Certificates beside this repository.
Without it, three tests fail and six are skipped:

```sh
PYTHONPATH=tools python3 tools/ftqc_lang/selftest.py
```

For your own entry, write a receipt with `verify --receipt-out` and check it with
`python3 -m ftqc verify RECEIPT --spec SPEC`. The verdict must be `EXACT`.

## Usage

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

Hermetic, zero-float, pure-stdlib Pythonic competition DSL (`ftql-2`, `v2.1`) lowering deterministically to canonical Core IR (`ftqc_cert_ir-1`) and `ftqc_compose` (`ftqc_algo_cert-4` + orthogonal `composed-zones-1` multi-zone hybrid composition engine, with a Lean counterpart, `FTQC/Judge/ComposedZonesSoundness.lean`, in the separate Lean-FTQC repository).

### 1. Core Guarantees (`S1`–`S5`, `A1`–`A4`, `E1`–`E4`, `B1`–`B5`, `P1`–`P5`, `Q1`–`Q5`)

1. **Zero IEEE-754 floats & zero `ast.Div` (`/`):** Only exact integers and `rat(p, q)` rationals are permitted in source, IR, specs, caches, and verdicts. On import, `ftqc_lang` preserves `sys.get_int_max_str_digits() == 4300` globally (bounded decimal formatting via `format_int_capped`).
2. **Gas-metered parameterized AST sandbox (`B4`, `Q2`, `S2`, `A4`, `C105`–`C108`, `C132`, `C139`, `C142`, `C150`–`C154`):**
   - No imports, file/network I/O, `while`, recursion, generators, lambdas, or dunder/private access.
   - **No fixed hard-coded scalar bit cap (`Q2`):** `max_int_bits` defaults to `None` (arbitrary exact precision when parameterized), configurable via `--max-int-bits`. Operand-size-weighted **arithmetic gas** (`max_arith_gas`, default `50_000_000`) plus scalar word allocation (`max_alloc_words`, default `2_000_000` 64-bit words) meter shifts, multiplies, GCD/rational ops, and decimal parsing (`O(G)` envelope).
   - Closed DoS/nondeterminism channels: `%` string formatting (`str % ...`) is forbidden (`SANDBOX-FORBIDDEN`); container `str()` / `repr()` tracks cumulative serialized output against `MAX_STR_LEN` (`200_000`); user/builtin callables return a constant deterministic string (no heap addresses); `is` / `is not` is restricted to `None` / `bool` (`is` on scalars/strings/containers is refused).
   - Deterministic radix-16 trie dicts (`_SandboxDict` / `_SandboxSet`) eliminate Python hash-randomization order dependence and integer/tuple key-hashing DoS.
   - SHA-256-pinned DAG `include_ftq(path, sha256=...)` (`MAX_INCLUDE_DEPTH = 4`, `MAX_TOTAL_INCLUDES = 16`, supporting `stdlib:{common,surface,hybrid}.ftq`).
3. **Mechanical Trust-Boundary Registry (`B3`, `C149`, `ftqc_lang/trust_boundary.py`):**
   - Every contestant-reachable key across `ir`, `ir.metadata`, `ir.problem`, `ir.qasm`, `ir.architecture`, `ir.architecture.{zones[],factories[],bridges[]}`, `ir.lowering`, `ir.schedule`, and `ft_bound.composed_zones` is mechanically classified as `derived` (`PROVEN_BY_CERTIFIER`), `checked` (`CONSTRAINED_BY_CHECK`), `design_choice`, or `meta_only`.
   - Unknown keys fail closed with `UNCLASSIFIED-CONTESTANT-FIELD`.
4. **Magic-State Accounting & QASM Binding Hardening (`B1`, `B2`, `RT-1`–`RT-8`, `C147`, `C148`, `C162`–`C169`):**
   - `B1`: Magic yields derive from certified `outputs_per_delivery` and typed resource identity (`T`/`TDG` vs `CCZ`/`CCX`/`AND` with canonical weights `T = 1`, `CCX/CCZ/AND = 4`). Contestant overrides of `resource_to_magic_units` or `magic_resource_weights` in strict competition mode (`ftqc_algo_cert-4` / `strict_netlist`) are refused (`MAGIC-UNIT-OVERRIDE-FORBIDDEN`, `MAGIC-TYPE-MISMATCH`).
   - `B2`: Problems with `requires_qasm_arith_binding` enforce `qasm.kind == "qasm3-arith"` strictly (forbidding `"block-program"` substitution via `ARITH-BINDING-FORBIDDEN-KIND`), forbid secondary `logical_checks` from overriding the bound circuit (`ARITH-BINDING-SPLIT`), and forbid `spec_extras` reserved keys (`kind`, `qasm3`, `qasm_sha256`, `problem_spec`, `spec`, `arith_spec`, `oracle`, `circuit` -> `SPEC-EXTRAS-RESERVED-KEY`).
5. **Typed Clock Units, Bridges, Equality Semantics & Uniform `S3` (`S1`, `S3`, `P5`, `Q5`, `C109`–`C125`, `C157`, `C161`):**
   - `ticks(n)` vs `rounds(r, kappa=6)` refuse implicit addition (`MIXED-CLOCK-UNIT`); surface/BYO factories verify `unit_ticks >= 6 * unit_rounds` (`MIXED-CLOCK-FACTORY-UNIT`).
   - `P5`: Multi-zone netlists enforce certified cross-zone bridge transfer counts (`BRIDGE-COUNT-UNDERCOUNT`) and bridge latency floors (`BRIDGE-LATENCY-BELOW-CERT`), forbid `retry_disjoint=False` in strict competition mode (`SHARED-BATCH-RETRY-FORBIDDEN`), and unify `strict_less=False` (`<=` comparison) by default.
   - `Q5`: Uniform `S3` Knill-barrier / refresh epoch containment is enforced identically across `surface_peierls`, `cluster_cert` / `non_css_cluster`, `percolation_cert`, and `symplectic_cluster_cert` whenever they host active windows (`MEMORY-CONTAINMENT-GAP`, `SPECTATOR-MEMORY-MISSING`).
6. **Physical Extensions & `LS`-Additive Soundness (`E1`–`E4`, `Q1`, `C143`–`C146`, `C158`):**
   - `E1` (`borrowed_id_factory`): `(k, r, l, columns, coeffs)` compiled via `certify_surface_borrowed_id_factory` (`d >= 2`, mandatory `ftqc_codes.lrat` proof for `d >= 3`, `batch_correlated=True` for multi-output factories).
   - `E2` (`receipt_ref` / `receipt_contracts`): live `ftqc.verify.verify_receipt`, 5-rate `noise_rates` dominance, connectivity & `d_eff >= target_d >= 3`, and `L9` `model_scope == "static"` guard.
   - `E3` (`placed_factory` / `schedule_placed_factories`) & `Q1`: multi-stage placed-box DAG verification checking spacetime disjointness, stage/buffer distance monotonicity, causal expand/idle coverage, delivery conservation, Stage-2 Bayes conditional error, and retry exhaustion. Under general `LS` noise, `placed_factory` uses sharp **additive** union retention `p_acc_eff = p_acc - eps_pre - eps_cliff` (stated in the separate Lean-FTQC repository as `placed_factory_stage2_bayes_LS_soundness`, `placed_factory_retry_exhaustion_coin_LS_soundness`, and exact rational `placed_factory_T1_LS_exact`), while preserving `(1 - eps_pre)(1 - eps_cliff)` only when `noise_model == "IID-Dep"`.
7. **Dual Leaderboard Tracks & Verified Cache (`Q3`, `Q4`, `B5`, `P4`, `C155`–`C160`, `C170`):**
   - The external judge reports both `leaderboard_tracks.volume` (`V_QxD_per_call`) and `leaderboard_tracks.latency` (`D_ticks_per_call`, ranking under qubit caps).
   - Hash-verified Peierls/LRAT verdict cache (`ftqc_lang/cert_cache.py`, CLI `--cert-cache`, `--no-cache`, `--update-cache`) keyed by problem/QASM/source/IR/provenance/bundle digest/sandbox limits/`legacy_v2`/`strict_clean`/`registry_sha256`, failing closed with `MANIFEST-INTEGRITY-FAIL` on any tamper or JSON error.
   - The standalone judge, `judge/ftqc_judge.py` in a separate FTQC_Certificates checkout (not part of this repository), enforces `-I` / stripped `sys.path`, refuses `--bootloops-tools --strict-clean`, pins `problem_ref` SHA-256 against `--problem` overrides, runs resource-bounded worker subprocesses (`--max-cpu-seconds`, `--max-ram-mb`), emits `canonical_verdict_sha256` (identical across Python `3.12` and `3.14`), and records `bootloops` git provenance (`VENDOR_PROVENANCE.json`).

### 2. Language Builtins, Constructors & Units

#### 2.1 Sandbox Builtins & Exact Arithmetic (`ftqc_lang/ast_sandbox.py`, `units.py`)

Only exact safe Python builtins (`True`, `False`, `None`, `len`, `range`, `min`, `max`, `sum`, `abs`, `sorted`, `enumerate`, `zip`, `all`, `any`, `int`, `str`, `bool`, `list`, `dict`, `set`, `tuple`) plus `include_ftq(path, sha256=...)` and the exact unit/arithmetic helpers below are exposed inside `.ftq` files:

| Helper | Semantics | Notes |
|---|---|---|
| `rat(num, den=None)` | Exact `Fraction` wrapper (`Rat`) | Parses decimal/fraction strings safely; `/` (`ast.Div`) is banned across `.ftq` |
| `ticks(n)` | Physical clock ticks (`Ticks`) | Positive integer count |
| `rounds(r, kappa=6)` | Surface/QEC code rounds (`Rounds`) | Explicit `kappa` (default `6` ticks/round) |
| `rounds_to_ticks(dur, kappa=None)` | Explicit conversion `Rounds -> Ticks` | Required before mixing `Rounds` with `Ticks` |
| `qubits(q)` | Physical/logical qubit count (`Qubits`) | Physical qubit allocation helper |
| `ceil_div(a, b)` / `floor_div(a, b)` | Exact integer ceiling / floor division | Replaces forbidden `/` |

(Internal host-side gas/formatting helpers `beta_int`, `beta_rat`, `gamma_2_cost`, and `format_int_capped` live in `ftqc_lang/units.py`.)

#### 2.2 DSL Constructors (`ftqc_lang/types.py`)

All top-level entries assign `ENTRY = entry(...)` and pin problem/circuit hashes:

- `problem_ref(path="problem.json", *, sha256=None, algorithm=None, interface=None, calls=None, hardware=None, connectivity=None, noise_model=None, p=None, noise_rates=None, target_eps=None, strict_less=None, latency_ticks=None, division_name=None, division_id=None, intrinsic=None, problem_spec=None)`
- `qasm_ref(path="circuit.qasm", *, sha256=None, kind="qasm3-arith", name=None, problem_spec=None, extra_checks=None, spec_extras=None)`
- `receipt_ref(role, *, sha256, path=None, spec_path=None, spec_sha256=None, receipt=None, spec=None, target_d=3, expected_op=None, connectivity=None, exhibition=False, dep_dir=None, params=None)` (`role` in `{"factory", "memory", "bridge", "gadget"}`)
- `zone(zone_id, kind, *, n_blocks=1, k_block=1, physical_qubits_per_block=None, connectivity="All-to-All", terms=None, windows=None, decoder=None, distance=None, buffer_rounds=None, cold_family=None, cold_blocks=None, hot_alu_patches=None, hot_alu_windows=None, unpack_events=None, d_alu=None, peierls_options=None, non_css_spam=None, noise_rates=None, addressability=None, omit_spectator_idles=False, receipt=None, extras=None)`
  - Supported zone `kind`s: `"surface_peierls"`, `"cluster_cert"`, `"non_css_cluster"`, `"percolation_cert"`, `"symplectic_cluster_cert"`, `"concat_2d_grid"`, `"receipt_contract"`, `"transversal_block"`, `"aft_lop_cw"`.
- `factory(resource, kind, scheme, *, code_family=None, target_zone=None, connectivity=None, unit_ticks=None, unit_rounds=None, unit_qubits=None, outputs_per_delivery=None, output_patches_per_delivery=None, accept_prob_lower=None, batch_correlated=None, retry_mode="parallel", retry_cap=1, params=None, receipt=None, noise_rates=None, peierls_options=None)`
- `borrowed_id_factory(resource, k, r, l, columns, coeffs, *, d0=7, d_fac=15, r_inj=6, target_zone=None, connectivity="2D-Grid", code_family="surface", lrat_proof=None, claimed_distance=None, use_recycle=True, name=None, unit_ticks=None, unit_rounds=None, unit_qubits=None, outputs_per_delivery=None, output_patches_per_delivery=None, accept_prob_lower=None, batch_correlated=None, retry_mode="parallel", retry_cap=1, noise_rates=None, peierls_options=None, params=None)`
- `placed_factory_stage(stage_id, *, q_start, q_end, t_start, t_end, distance, mode="parallel", unit_qubits, unit_ticks, n_del=1, outputs_per_delivery=1, retry_cap=1, pool_size=None, t_batches=1, mux_qubits=0, drain_ticks=0, error_mode="conditional", eps_cond=None, p_acc_eff=None, eps_dist=None, eps_uncond=None, eps_cliff=None, p_acc=None, factory_spec=None)`
- `placed_factory_edge(src, dst, *, k_in=1, d_buf=None, patches_per_input=1, eps_grow=0, eps_buf=0, retry_disjoint=True, eps_shared=None)`
- `placed_factory_box(kind, src, dst, *, q_start, q_end, t_start, t_end, name=None)` (`kind` in `{"expand", "idle"}`)
- `placed_factory(resource, *, stages, edges=None, idle_boxes=None, expand_boxes=None, output_stage=None, Q_fac=None, D_fac=None, target_zone=None, connectivity="2D-Grid", code_family="surface", peierls_options=None, noise_rates=None, scheme="placed-factory-netlist")`
- `bridge(bridge_id, kind, *, source, target, bridge_qubits=None, latency=None, latency_ticks=None, connectivity=None, count=1, distance=None, b_rounds=None, windows=None, registry_id=None, registry_sha256=None, sector="XZ", error_upper=None, fault_order=None, noise_rates=None, t_start=None, t_end=None, blocks=None, receipt=None, params=None)`
- `lowering_spec(*, reaction_latency=None, nonclifford_op_ticks=None, pipeline_depth=None, pipeline_buffer_qubits=None, contended_buffer_qubits_per_stage=None, conditional_dependencies=None, block_packing=None, magic_resource_weights=None, resource_to_magic_units=None, min_logical_depth_ticks=None, live_duration_ticks=None, window_ticks=None, window_ticks_certified=False, magic_templates=None, placed_windows=None, reserved_barrier_qubits=None, omit_spectator_idles=False, extras=None)`
- Netlist helpers: `placed_window(win_id, *, blocks, t_start, t_end, ...)`, `barrier(win_id, *, blocks=None, t_start=None, t_end=None, ancilla_qubits=0, b_rounds=7, window_ticks=None, cert=None)`, `magic_template(spec)`, `windows_from_netlist_spec(...)`.
- Schedulers:
  - `schedule_waves(*, data_qubits=None, waves, clock_unit="physical_ticks", reaction_latency=None, warmup_ticks=None, tail_ticks=None, bridge_qubits=0, pipeline_buffer_qubits=0, require_zero_wait=False, live_label="data", grid=None, grid_floorplan=None)`
  - `schedule_pooled(*, data_qubits=None, active_ticks=None, consumes, factory_pool, ...)`
  - `schedule_placed_factories(*, data_qubits=None, waves, placed_factories=None, ...)`
  - `schedule_boxes(*, Q_peak, D_ticks, boxes, live_intervals, ...)`
  - `schedule_native(study)` / `legacy_engine(engine, ft_bound)`
- `entry(*, problem, qasm=None, schedule, architecture=None, zones=None, factories=None, bridges=None, consumed_resources=None, lowering=None, closed_box=True, schema_version=4, strict_competition=True, strict_netlist=None, cert_schema=None, provenance=None, premises=None, uncosted=None, assumed_contracts=None)`

### 3. Pure Memoized Oracle Queries (`A1`), `"auto"` Fields (`A2`), and Stdlib (`ftqc_lang/stdlib/`)

#### 3.1 Oracle Queries (`ftqc_lang/oracle_queries.py`, max `64` distinct queries/compile)

- `problem_meta(path_or_ref=None)`: returns sanitized exact metadata (`algorithm`, `calls`, `hardware`, `connectivity`, `noise_model`, `p`, `noise_rates`, `target_eps`, `strict_less`). Validates & meters arguments BEFORE memo cache lookup.
- `derive_factory(kind, scheme, params=None, *, noise_rates=None, peierls_options=None, code_family=None, connectivity=None)`: runs exact Peierls / two-stage / AFT / borrowed-ID factory certifier and returns `unit_qubits`, `unit_ticks`, `unit_rounds`, `outputs_per_delivery`, `output_patches_per_delivery`, `accept_prob_lower`, `batch_correlated`, `max_output_error_upper`.
- `derive_zone_window(registry_id, *, kind=None, registry_sha256=None)`: looks up registry cluster/percolation window duration & `physical_qubits_per_block`.
- `cover_count(live_ticks, window_ticks)`: exact `ceil_div(live_ticks, window_ticks)` epoch cover count.
- `retry_cap_for_budget(accept_prob_lower, demand, budget, *, retry_mode="parallel", batch_correlated=False, outputs_per_delivery=1)`: computes minimal sound retry cap within exact gas & rational size meters (`MAX_RETRY_CAP_PROBE = 256`).
- `knill_barrier_min_qubits(distance_or_stride, *, is_stride=False)`: derives minimal Knill barrier ancilla qubit budget.

#### 3.2 Supported `"auto"` Fields (`A2`)

Setting fields to `"auto"` (or leaving judge-derivable fields `None`) instructs the compiler to populate certified lower-bound / oracle values deterministically from `problem_ref`, `qasm_ref`, `oracle_sess`, and netlist scheduling:
- **Factories:** `unit_ticks`, `unit_rounds`, `unit_qubits`, `outputs_per_delivery`, `output_patches_per_delivery`, `accept_prob_lower`, `batch_correlated` (from `derive_factory` / `verify_receipt_contract`); wave `retry_cap="auto"` and `retry_batches="auto"` (via binary search against exact target error or remaining budget).
- **Zones & Windows:** `physical_qubits_per_block` (from `surface_peierls` `2 * d * d` or registry window), `windows` / `terms` counts (`"auto"` -> exact `cover_count(live_duration, window_ticks)`).
- **Bridges & Barriers:** `knill_barrier_bridge` / `bridge` `b_rounds`, `distance`, `bridge_qubits`, `count`; `lowering_spec` / `windows_from_netlist_spec` `barrier_distance`, `barrier_ancilla_qubits`, `reserved_barrier_qubits`, `window_ticks`.
- **Schedule:** `data_qubits`, `bridge_qubits`, `active_ticks`, `factory_lead_ticks`, `consumes` (`"auto"` derived from zone footprint, QASM magic counts, and netlist DAG).

#### 3.3 Built-in Stdlib (`import`-less via `STDLIB_API` or `include_ftq("stdlib:...", sha256=...)`)

- **Zone helpers (`stdlib/zones.py`):** `surface_zone`, `pp104_memory_zone`, `aft_alu_zone`, `bb_memory_zone`
- **Factory helpers (`stdlib/factories.py`):** `sgj_ccz_factory`, `aft_ccz_factory`, `surface_t_factory`, `surface_ccz_factory`
- **Bridge helpers (`stdlib/bridges.py`):** `knill_barrier_bridge`, `teleport_bridge`, `lattice_surgery_bridge`
- **Schedule helpers (`stdlib/schedules.py`):** `single_wave_schedule`, `pooled_schedule`, `endpoint_closed_netlist`
- **Stdlib `.ftq` includes (`stdlib/ftq/`):** `stdlib:common.ftq` (`ccx_magic_map`, `make_sgj_ccz`, `auto_single_wave`), `stdlib:surface.ftq` (`make_surface_zone`, `make_surface_t_factory`), `stdlib:hybrid.ftq` (`make_knill_bus`, `make_endpoint_closed_netlist`)

### 4. CLI & Standalone Judge

Run these from the repository root. `entry.ftq`, `ir.json` and `spec.json` stand for your own files; the
`problem.json` and `circuit.qasm` that an entry names are read from beside it. The registry and the judge need a
checkout of FTQC_Certificates next to this repository.

```sh
# 1. Run package AST purity & controls selftest (L0-L8, C105-C170)
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=tools python3 -B -m ftqc_lang selftest

# 2. Check / compile / lift / verify .ftq entries
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=tools python3 -B -m ftqc_lang check entry.ftq
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=tools python3 -B -m ftqc_lang compile entry.ftq --ir-out ir.json -o spec.json
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=tools python3 -B -m ftqc_lang lift spec.json -o entry.ftq [--extract-qasm]
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=tools python3 -B -m ftqc_lang verify entry.ftq --ir ir.json --spec spec.json --registry ../FTQC_Certificates/registry/registry_manifest.json
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=tools python3 -B -m ftqc_lang fmt entry.ftq

# 3. Standalone hermetic judge (python3 -I -B recommended)
python3 -I -B ../FTQC_Certificates/judge/ftqc_judge.py \
  --problem problem.json --entry-ftq entry.ftq --strict-clean --explain-json \
  [--cert-cache cert_cache.json --update-cache | --no-cache] \
  [--max-int-bits N] [--max-arith-gas 50000000] \
  [--max-cpu-seconds 3600] [--max-ram-mb 32768]
```

### 5. Refusal Codes Summary

| Code Family | Meaning / Trigger |
|---|---|
| `FLOAT-FORBIDDEN`, `DIV-FORBIDDEN`, `IEEE-754`, `NON-RATIONAL-RECEIPT-NUMBER` | Floating-point literal, `float()`, `ast.Div` (`/`), `NaN`/`Inf`, or float JSON token |
| `SANDBOX-FORBIDDEN`, `SANDBOX-LIMIT`, `NAME-ERROR`, `TYPE-ERROR`, `CALL-ERROR` | Disallowed AST node, `%` format, callable `repr`, invalid `is`, gas/step/word/string cap, or explicit `--max-int-bits` exceeded |
| `MIXED-CLOCK-UNIT`, `MIXED-CLOCK-FACTORY-UNIT`, `INVALID-CLOCK-VALUE`, `CLOCK-UNIT-MISSING` | Implicit `Ticks`+`Rounds` mixing or `unit_ticks < 6 * unit_rounds` |
| `HASH-MISMATCH`, `INCLUDE-UNPINNED`, `INCLUDE-CYCLE`, `DUPLICATE-JSON-KEY`, `SPEC-FTQ-MISMATCH` | Problem/QASM/include/IR/spec SHA-256 tamper, cyclic/unpinned `include_ftq`, or duplicate JSON keys |
| `UNCLASSIFIED-CONTESTANT-FIELD`, `SPEC-EXTRAS-RESERVED-KEY`, `ARITH-BINDING-FORBIDDEN-KIND`, `ARITH-BINDING-SPLIT` | Unknown contestant field, `spec_extras` overwrite, non-`qasm3-arith` substitution, or split binding |
| `MAGIC-UNIT-OVERRIDE-FORBIDDEN`, `MAGIC-TYPE-MISMATCH`, `MAGIC-CONSUMPTION-UNLOWERED`, `LOWERING-MISSING` | Invalid magic unit override, `T`-for-`CCZ` mismatch, or unlowered non-Clifford gate |
| `BRIDGE-COUNT-UNDERCOUNT`, `BRIDGE-LATENCY-BELOW-CERT`, `SHARED-BATCH-RETRY-FORBIDDEN`, `MEMORY-CONTAINMENT-GAP` | Under-counted cross-zone bridges, sub-cert latency, un-disjoint batch retry, or uncontained active `percolation`/`symplectic_cluster`/Peierls window (`S3`) |
| `WINDOW-DURATION-BELOW-CERT`, `WINDOW-COVERAGE-GAP`, `WINDOW-COVERAGE-OVERLAP`, `DEPTH-BELOW-WINDOW-PATH`, `REACTION-LATENCY-VIOLATION` | Certified window floor violation, uncovered/double-counted QASM op, critical path undercount, or `[t_meas, t_fix]` causality violation |
| `PLACED-FACTORY-INVALID`, `PLACED-FACTORY-CYCLE`, `PLACED-ACCEPTANCE-COLLAPSED`, `CAUSAL-HANDOFF-VIOLATION`, `DELIVERY-CONSERVATION-VIOLATION`, `STAGE-ERROR-UNDERSTATED`, `STAGE-ACCEPTANCE-OVERSTATED` | `placed_factory` DAG/conservation/buffer/`LS-additive` Stage-2 Bayes or retry violation |
| `MANIFEST-INTEGRITY-FAIL`, `DIRTY-PROVENANCE`, `STRICT-CLEAN-VIOLATION`, `JUDGE-CPU-LIMIT-EXCEEDED`, `JUDGE-RAM-LIMIT-EXCEEDED` | Tampered/corrupt `cert_cache` or judge manifest, dirty provenance under `--strict-clean`, external `--bootloops-tools --strict-clean`, or judge resource limit hit |

### License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).

## Modules

- `__main__.py`: the `check`, `compile`, `lift`, `verify`, `fmt` and `selftest` commands.
- `ast_sandbox.py`: the restricted interpreter for `.ftq` files, with limits on work and memory.
- `units.py`: exact rationals, ticks, rounds and qubit counts, and the cost of arithmetic on them.
- `types.py`: the constructors available in a `.ftq` file (`problem_ref`, `zone`, `factory`, `bridge`, `entry` and others).
- `ir.py`: builds and hash-checks the intermediate form `ftqc_cert_ir-1`.
- `lower.py`: turns the intermediate form into an `algorithm-cert` input.
- `lift.py`: turns an `algorithm-cert` input back into a `.ftq` file.
- `composed_zones.py`: the engine that combines several kinds of code block in one bound.
- `placed_factory.py`: checks multi-stage factories laid out as boxes in space and time.
- `netlist_checker.py`: checks the QASM circuit, its windows and its critical path against the schedule.
- `scheduler.py`: builds and checks schedules of space-time boxes.
- `oracle_queries.py`: the read-only queries a `.ftq` file may make about the problem and about factories.
- `receipt_contracts.py`: lets an entry use a receipt from another tool after verifying it.
- `trust_boundary.py`: classifies every field an author can set, and refuses unknown ones.
- `cert_cache.py`: hash-checked cache of certification results.
- `stdlib/zones.py`: ready-made code-block constructors.
- `stdlib/factories.py`: ready-made factory constructors.
- `stdlib/bridges.py`: ready-made links between blocks.
- `stdlib/schedules.py`: ready-made schedules.
- `stdlib/ftq/common.ftq`: shared helpers written in the language itself.
- `stdlib/ftq/surface.ftq`: surface-code helpers written in the language itself.
- `stdlib/ftq/hybrid.ftq`: helpers for entries that mix a memory code with a compute code.
- `selftest.py`: the acceptance battery.
