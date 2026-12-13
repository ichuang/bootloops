"""Mechanical fail-closed Trust-Boundary Provenance Schema (`B3`, `C149`).

Every field reachable from contestant `.ftq` entries or Core IR into `ft_bound`
MUST appear in `TRUST_BOUNDARY_SCHEMA` with:
  - `classification`: one of `"derived"`, `"checked"`, `"trusted_by_rule"`,
    `"design_choice"`, or `"meta_only"`;
  - `provenance_role`: one of `"PROVEN_BY_CERTIFIER"`,
    `"CONSTRAINED_BY_CHECK"`, `"DESIGN_CHOICE"`, or `"META_ONLY"`.

Any unrecognized contestant field fails closed with `UNCLASSIFIED-CONTESTANT-FIELD`.
Zero IEEE-754 floats; zero `ast.Div` (`/`).
"""

from __future__ import annotations

from typing import Any


TRUST_BOUNDARY_SCHEMA: dict[str, dict[str, dict[str, str]]] = {
    "ir": {
        "schema": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "IR schema version identifier (`ftqc_cert_ir-1`)"},
        "ftql_version": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "FTQL compiler language version tag"},
        "entry_source_sha256": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "SHA-256 of normalized .ftq entry source"},
        "ir_sha256": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Canonical Core IR digest"},
        "oracle_queries": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Deterministic oracle query session trace"},
        "includes": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "SHA-pinned include_ftq DAG ledger"},
        "metadata": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Pinned problem/division metadata envelope"},
        "problem": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Problem digest reference and binding"},
        "qasm": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "OpenQASM3 source digest and binding"},
        "architecture": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Zones, factories, bridges, or legacy engine block"},
        "schedule": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Spacetime boxes/waves schedule envelope"},
        "lowering": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Causal lowering map and netlist audit"},
        "sandbox_limits": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Sandbox gas/bit parameters active at compile time"},
    },
    "ir.metadata": {
        "algorithm": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Must match pinned problem.json"},
        "calls": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Must match pinned problem.json"},
        "cert_schema": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Target certificate schema"},
        "closed_box": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Must be True under competition rules"},
        "connectivity": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Must match pinned problem.json"},
        "division_id": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Verified against problem.json and R7"},
        "division_name": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Verified against problem.json and R7"},
        "emit_division_in_spec": {"classification": "meta_only", "provenance_role": "META_ONLY", "desc": "Controls optional division key emission"},
        "emit_empty_contracts": {"classification": "meta_only", "provenance_role": "META_ONLY", "desc": "Controls empty uncosted/assumed fields"},
        "exhibition": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Exhibition static-noise allowance flag"},
        "hardware": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Must match pinned problem.json"},
        "interface": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Type-I / Track-II-S / Track-II-C match"},
        "latency_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Pinned target latency cap"},
        "legacy_audit_flags": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Forbidden non-empty under strict mode"},
        "noise_model": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "IID-Dep or LS pinned match"},
        "noise_rates": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Multi-parameter noise rates pinned >= p/5-param"},
        "p": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Physical noise parameter match"},
        "premises": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional declared assumption tags"},
        "provenance": {"classification": "meta_only", "provenance_role": "META_ONLY", "desc": "Submission provenance metadata"},
        "require_zero_wait": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Strict zero-wait causality flag"},
        "schema_version": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Integer cert schema version (4)"},
        "strict_competition": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Must be True in competition mode"},
        "strict_less": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Comparison operator flag (default False -> <=)"},
        "strict_netlist": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Enforces R1-R7 netlist check"},
        "target_eps": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Target total error budget"},
        "window_binding": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Window-to-QASM3 binding mode"},
    },
    "ir.problem": {
        "path": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Relative path under entry directory"},
        "sha256": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Pinned SHA-256 of problem JSON (including --problem override)"},
        "algorithm": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional inline algorithm check"},
        "interface": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional inline interface check"},
        "calls": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional inline call count"},
        "exhibition": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Exhibition static-noise flag"},
        "hardware": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional inline hardware menu"},
        "connectivity": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional inline connectivity"},
        "noise_model": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional inline noise model"},
        "p": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional inline physical p"},
        "noise_rates": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional inline 5-param noise rates"},
        "target_eps": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional inline error budget"},
        "strict_less": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Strict inequality toggle"},
        "latency_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Latency ceiling"},
        "division_name": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Division label"},
        "division_id": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Division identifier"},
        "intrinsic": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Circuit intrinsic approximation spec"},
        "problem_spec": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Pinned arithmetic verification spec"},
    },
    "ir.qasm": {
        "kind": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Logical check kind (`qasm3-arith` required for binding)"},
        "path": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Relative path to QASM3 source"},
        "sha256": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Pinned QASM3 digest"},
        "name": {"classification": "meta_only", "provenance_role": "META_ONLY", "desc": "Human-readable check label"},
        "problem_spec": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Exact match against pinned problem_spec"},
        "extra_checks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Additional logical verification checks"},
        "spec_extras": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Non-reserved check metadata only"},
    },
    "ir.architecture": {
        "mode": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "composed-zones or legacy-engine"},
        "engine": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Target FT bound engine"},
        "ft_bound": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Explicit legacy ft_bound (None for composed-zones)"},
        "zones": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Zones verified individually by composed_zones"},
        "factories": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Factories certified by oracle/placed_factory/receipt"},
        "bridges": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Cross-zone & barrier bridges validated for qubits, latency, count"},
        "consumed_resources": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Directional typed magic-state consumption ledger"},
    },
    "ir.architecture.zones[]": {
        "zone_id": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Contestant zone identifier"},
        "kind": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Certified zone architecture kind"},
        "n_blocks": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Block count checked against QASM width & Q_peak"},
        "k_block": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Logical qubits per block checked against code"},
        "physical_qubits_per_block": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Floor-checked against certified block size"},
        "connectivity": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Checked against hardware connectivity"},
        "terms": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "SHA-pinned registry / percolation / symplectic / CW terms"},
        "windows": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Peierls / LOP windows certified & duration-checked"},
        "decoder": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Decoder configuration passed to exact certifier"},
        "distance": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Distance checked against code/oracle distance"},
        "buffer_rounds": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Checked >= code distance"},
        "cold_family": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "concat_2d_grid cold storage family"},
        "cold_blocks": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Verified concat_2d_grid cold blocks"},
        "hot_alu_patches": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Hot ALU patch count"},
        "hot_alu_windows": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Checked by Peierls + S3 epoch containment"},
        "unpack_events": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Checked cross-zone unpack events"},
        "d_alu": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Hot ALU distance checked by concat_2d_grid"},
        "peierls_options": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Peierls MGF mode validated by certifier"},
        "non_css_spam": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Verified non-CSS SPAM parameters"},
        "noise_rates": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Pinned against problem 5-param noise rates"},
        "addressability": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Requires costed bridge or hot ALU when addressed"},
        "omit_spectator_idles": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Must be False"},
        "receipt": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "SHA-pinned live-verified ftqc receipt contract"},
        "extras": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Validated zone extras (code_family)"},
    },
    "ir.architecture.factories[]": {
        "resource": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Resource identifier linked to consumed_resources"},
        "kind": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Certified factory kind"},
        "scheme": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Factory distillation/protocol scheme"},
        "code_family": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Code family validated against zone"},
        "target_zone": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Requires costed injection bridge if mismatched"},
        "connectivity": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Validated against problem connectivity"},
        "unit_ticks": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Floor-checked >= oracle certified ticks"},
        "unit_rounds": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Converted & floor-checked against oracle rounds"},
        "unit_qubits": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Floor-checked >= oracle certified footprint"},
        "outputs_per_delivery": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Checked <= certified outputs_per_delivery"},
        "output_patches_per_delivery": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Checked against pooled drain corridors"},
        "accept_prob_lower": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Ceiling-checked <= certified accept_prob_lower"},
        "batch_correlated": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Forced True when certified batch_correlated"},
        "retry_mode": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "parallel / sequential / pooled validated against footprint & drain"},
        "retry_cap": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Positive integer retry bound"},
        "params": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Validated distances, BYO LRAT proof, or placed_factory netlist"},
        "receipt": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "SHA-pinned live-verified factory receipt"},
        "noise_rates": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Pinned against problem noise rates"},
        "peierls_options": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Peierls options passed to factory certifier"},
        "decoupling_registry_id": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "SHA-pinned decoupling certificate for pooled/BYO factory"},
        "max_output_error_upper": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Optional user upper assertion"},
    },
    "ir.architecture.bridges[]": {
        "bridge_id": {"classification": "design_choice", "provenance_role": "DESIGN_CHOICE", "desc": "Bridge identifier"},
        "kind": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Certified bridge kind"},
        "source": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Source zone or factory node"},
        "target": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Target zone node"},
        "bridge_qubits": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Floor-checked >= certified / 2*stride qubits"},
        "latency_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Floor-checked >= certified min bridge latency (`BRIDGE-LATENCY-BELOW-CERT`)"},
        "connectivity": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "2D-Grid forbids All-to-All bridges"},
        "count": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Lower-bounded by cuts, factory transfers, & cross-zone gates (`BRIDGE-COUNT-UNDERCOUNT`)"},
        "distance": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Checked >= touched zone distance"},
        "b_rounds": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Checked >= distance"},
        "windows": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Bridge sub-windows"},
        "registry_id": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Pinned cluster/AFT registry artifact"},
        "registry_sha256": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Pinned registry digest"},
        "sector": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Knill XZ sector coverage"},
        "error_upper": {"classification": "trusted_by_rule", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Overridden by certified oracle upper bound"},
        "fault_order": {"classification": "trusted_by_rule", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Computed/checked >= 2"},
        "noise_rates": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Pinned against problem noise rates"},
        "t_start": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Placed bridge start tick for sweep-line concurrency"},
        "t_end": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Placed bridge end tick >= t_start + latency"},
        "blocks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Coupled block indices"},
        "receipt": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Live-verified bridge receipt contract"},
        "params": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Decoder / peierls / registry_kind params"},
    },
    "ir.schedule": {
        "sched_kind": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "waves / pooled / placed-factories / macro-boxes / native-study"},
        "mode": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Compiled schedule mode (`macro-boxes` etc.)"},
        "clock_unit": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "physical_ticks (required for v4 composed-zones)"},
        "data_qubits": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Data zone qubits"},
        "bridge_qubits": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Bridge/barrier pool qubits"},
        "pipeline_buffer_qubits": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "K_pipe buffer qubits"},
        "reaction_latency": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Reaction delay Delta_lat"},
        "reaction_latency_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Reaction delay Delta_lat"},
        "warmup_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Initial factory warmup ticks"},
        "tail_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Trailing memory duration"},
        "active_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Active execution span"},
        "require_zero_wait": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Strict zero-wait ancilla toggle"},
        "live_label": {"classification": "meta_only", "provenance_role": "META_ONLY", "desc": "Interval tag label"},
        "waves": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Synthesized wave items"},
        "consumes": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Pooled consumption counts"},
        "factory_pool": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Pooled factory parameters"},
        "placed_factories": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Embedded placed factory netlists"},
        "Q_peak": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Verified peak simultaneous spacetime footprint"},
        "D_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Total physical ticks checked >= critical path"},
        "boxes": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Exhaustive non-overlapping spacetime macro-boxes"},
        "live_intervals": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Active/idle data intervals checked against boxes"},
        "grid": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "2D-Grid geometry"},
        "grid_floorplan": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "2D-Grid disjoint rectangle/seam routing check"},
        "study": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Track-II-C native study config"},
    },
    "ir.lowering": {
        "reaction_latency_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Delta_lat >= 0"},
        "nonclifford_op_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "tau_op"},
        "pipeline_depth": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "k_pipe checked against buffer_qubits"},
        "pipeline_buffer_qubits": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Checked >= k_pipe - 1 buffer qubits"},
        "contended_buffer_qubits_per_stage": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Per-stage contended buffer requirement"},
        "min_logical_depth_ticks": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Verified against QASM3 causal DAG depth"},
        "live_duration_ticks": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Verified >= D_ticks"},
        "conditional_dependencies": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Causal conditional fixups checked against DAG"},
        "magic_resource_weights": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Enforced canonical directional magic weights under v4 (`B1`)"},
        "resource_to_magic_units": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Multiplier != 1 rejected under strict v4 (`B1`)"},
        "magic_templates": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "QASM gate expansion templates"},
        "placed_windows": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CERTIFIER" if False else "CONSTRAINED_BY_CHECK", "desc": "Exhaustive R1-R7 QASM3 window cover"},
        "reserved_barrier_qubits": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Reserved Knill ancilla pool"},
        "omit_spectator_idles": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Must be False"},
        "min_cluster_windows": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Cluster window count floor"},
        "min_percolation_windows": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Percolation window floor"},
        "min_symplectic_cluster_windows": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Symplectic cluster floor"},
        "min_clifford_windows": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Clifford window floor"},
        "min_spectator_memory_windows": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Spectator idle window floor"},
        "min_aft_windows": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "AFT window count floor"},
        "block_packing": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "n_blocks * k_block >= width check"},
        "lowering_path": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Concat RS path1/path2 check"},
        "window_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Upper-bounded by certified min"},
        "window_ticks_certified": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Certified window duration flag"},
        "live_qldpc_windows": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Live qLDPC block count"},
        "netlist_audit": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Verifier R1-R7 audit summary"},
        "extras": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Restricted lowering extras (`min_aft_windows`)"},
    },
    "ft_bound.composed_zones": {
        "engine": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Must equal `composed-zones`"},
        "connectivity": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Validated against problem"},
        "live_duration_ticks": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Validated >= D_ticks and critical path"},
        "zones": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Certified zone specs"},
        "factories": {"classification": "derived", "provenance_role": "PROVEN_BY_CERTIFIER", "desc": "Certified factory specs"},
        "bridges": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Validated bridge specs"},
        "consumed_resources": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Validated resource consumption ledger"},
        "pipeline_buffer_qubits": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Non-factory pipeline buffer budget"},
        "reserved_barrier_qubits": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Reserved Knill barrier pool"},
        "division_name": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Division compatibility R7 check"},
        "division_id": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Division compatibility R7 check"},
        "exhibition": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Exhibition static-noise allowance flag"},
        "heuristic_formula": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Forbidden heuristic escape key"},
        "magic_formula": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Forbidden heuristic escape key"},
        "verified_component_radius": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Forbidden unverified radius key"},
        "mwd_ceiling": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Forbidden MWD ceiling key"},
        "split_hyperedges": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Forbidden hyperedge-split flag"},
        "single_block_weight_override": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Forbidden weight-override flag"},
        "omit_spectator_idles": {"classification": "checked", "provenance_role": "CONSTRAINED_BY_CHECK", "desc": "Forbidden omit-spectator-idle flag"},
    },
}

_ALLOWED_ZONE_EXTRAS = frozenset({"code_family"})
_ALLOWED_LOWERING_EXTRAS = frozenset({
    "min_aft_windows",
    "clock_unit",
    "expected_toffoli_depth",
    "lowering_path",
    "min_clifford_windows",
    "min_cluster_windows",
    "min_percolation_windows",
    "min_spectator_memory_windows",
    "min_symplectic_cluster_windows",
    "live_qldpc_windows",
    "problem_latency_rounds",
    "r1_r2_comment",
    "ticks_per_round",
})
_ALLOWED_QASM_SPEC_EXTRAS = frozenset({
    "kmx",
    "postconditions",
    "description",
    "notes",
    "meta",
})
_ALLOWED_EXTRA_CHECK_KEYS = frozenset({
    "kind",
    "name",
    "description",
    "notes",
    "meta",
    "status",
    "verified",
})


def _check_map_keys(
    obj: Any,
    section: str,
    path: str,
    *,
    strict: bool,
) -> list[str]:
    if not isinstance(obj, dict):
        return []
    allowed = TRUST_BOUNDARY_SCHEMA[section]
    unknown = [k for k in sorted(obj.keys(), key=lambda x: str(x)) if k not in allowed]
    if unknown and strict:
        raise ValueError(
            f"UNCLASSIFIED-CONTESTANT-FIELD: unknown field(s) {unknown!r} at {path} "
            f"(not registered in TRUST_BOUNDARY_SCHEMA[{section!r}])"
        )
    return [f"{path}.{k}" for k in unknown]


def audit_composed_zones_ft_bound(ft_spec: dict[str, Any], *, strict: bool = True) -> list[str]:
    """Fail closed if any unknown field appears on `composed-zones` `ft_bound`, zones, factories, or bridges."""
    unclassified: list[str] = []
    unclassified.extend(_check_map_keys(ft_spec, "ft_bound.composed_zones", "ft_bound", strict=strict))
    for i, z in enumerate(ft_spec.get("zones") or []):
        unclassified.extend(_check_map_keys(z, "ir.architecture.zones[]", f"ft_bound.zones[{i}]", strict=strict))
        if isinstance(z, dict) and isinstance(z.get("extras"), dict):
            unk_e = [k for k in sorted(z["extras"].keys()) if k not in _ALLOWED_ZONE_EXTRAS]
            if unk_e and strict:
                raise ValueError(
                    f"UNCLASSIFIED-CONTESTANT-FIELD: unknown zone extras {unk_e!r} at ft_bound.zones[{i}].extras"
                )
            unclassified.extend(f"ft_bound.zones[{i}].extras.{k}" for k in unk_e)
    for i, f in enumerate(ft_spec.get("factories") or []):
        unclassified.extend(_check_map_keys(f, "ir.architecture.factories[]", f"ft_bound.factories[{i}]", strict=strict))
    for i, br in enumerate(ft_spec.get("bridges") or []):
        unclassified.extend(_check_map_keys(br, "ir.architecture.bridges[]", f"ft_bound.bridges[{i}]", strict=strict))
    return unclassified


def audit_ir_trust_boundary(ir_doc: dict[str, Any], *, strict: bool = True) -> list[str]:
    """Audit Core IR (`ftqc_cert_ir-1`) against `TRUST_BOUNDARY_SCHEMA` and fail closed on unknown keys."""
    if not isinstance(ir_doc, dict):
        raise ValueError("UNCLASSIFIED-CONTESTANT-FIELD: Core IR root must be a dict")
    unclassified: list[str] = []
    unclassified.extend(_check_map_keys(ir_doc, "ir", "ir", strict=strict))
    for sec, key in (
        ("ir.metadata", "metadata"),
        ("ir.problem", "problem"),
        ("ir.qasm", "qasm"),
        ("ir.architecture", "architecture"),
        ("ir.schedule", "schedule"),
        ("ir.lowering", "lowering"),
    ):
        sub = ir_doc.get(key)
        if isinstance(sub, dict):
            unclassified.extend(_check_map_keys(sub, sec, f"ir.{key}", strict=strict))

    q_doc = ir_doc.get("qasm")
    if isinstance(q_doc, dict) and isinstance(q_doc.get("spec_extras"), dict):
        unk_se = [k for k in sorted(q_doc["spec_extras"].keys()) if k not in _ALLOWED_QASM_SPEC_EXTRAS]
        if unk_se and strict:
            raise ValueError(
                f"UNCLASSIFIED-CONTESTANT-FIELD: unknown qasm.spec_extras key(s) {unk_se!r}"
            )
        unclassified.extend(f"ir.qasm.spec_extras.{k}" for k in unk_se)
    if isinstance(q_doc, dict) and q_doc.get("extra_checks") is not None:
        ec_list = q_doc["extra_checks"]
        if not isinstance(ec_list, list):
            if strict:
                raise ValueError("UNCLASSIFIED-CONTESTANT-FIELD: ir.qasm.extra_checks must be a list")
            unclassified.append("ir.qasm.extra_checks")
        else:
            p_doc = ir_doc.get("problem")
            req_bind = (
                isinstance(p_doc, dict)
                and isinstance(p_doc.get("problem_spec"), dict)
                and bool(p_doc["problem_spec"].get("requires_qasm_arith_binding", False))
            )
            for idx_ec, ec in enumerate(ec_list):
                if not isinstance(ec, dict):
                    if strict:
                        raise ValueError(f"UNCLASSIFIED-CONTESTANT-FIELD: ir.qasm.extra_checks[{idx_ec}] must be a dict")
                    unclassified.append(f"ir.qasm.extra_checks[{idx_ec}]")
                    continue
                unk_ec = [k for k in sorted(ec.keys(), key=lambda x: str(x)) if k not in _ALLOWED_EXTRA_CHECK_KEYS]
                if unk_ec and strict:
                    raise ValueError(
                        f"UNCLASSIFIED-CONTESTANT-FIELD: disallowed extra_checks key(s) {unk_ec!r} at ir.qasm.extra_checks[{idx_ec}]"
                    )
                if req_bind and ec.get("kind") in ("qasm3-arith", "block-program") and strict:
                    raise ValueError(
                        f"ARITH-BINDING-SPLIT: ir.qasm.extra_checks[{idx_ec}] cannot use kind={ec.get('kind')!r}"
                    )
                unclassified.extend(f"ir.qasm.extra_checks[{idx_ec}].{k}" for k in unk_ec)

    l_doc = ir_doc.get("lowering")
    if isinstance(l_doc, dict) and isinstance(l_doc.get("extras"), dict):
        unk_le = [k for k in sorted(l_doc["extras"].keys()) if k not in _ALLOWED_LOWERING_EXTRAS]
        if unk_le and strict:
            raise ValueError(
                f"UNCLASSIFIED-CONTESTANT-FIELD: unknown lowering.extras key(s) {unk_le!r}"
            )
        unclassified.extend(f"ir.lowering.extras.{k}" for k in unk_le)

    arch = ir_doc.get("architecture")
    if isinstance(arch, dict):
        for i, z in enumerate(arch.get("zones") or []):
            unclassified.extend(_check_map_keys(z, "ir.architecture.zones[]", f"ir.architecture.zones[{i}]", strict=strict))
            if isinstance(z, dict) and isinstance(z.get("extras"), dict):
                unk_ze = [k for k in sorted(z["extras"].keys()) if k not in _ALLOWED_ZONE_EXTRAS]
                if unk_ze and strict:
                    raise ValueError(
                        f"UNCLASSIFIED-CONTESTANT-FIELD: unknown zone extras {unk_ze!r} at ir.architecture.zones[{i}].extras"
                    )
                unclassified.extend(f"ir.architecture.zones[{i}].extras.{k}" for k in unk_ze)
        for i, f in enumerate(arch.get("factories") or []):
            unclassified.extend(_check_map_keys(f, "ir.architecture.factories[]", f"ir.architecture.factories[{i}]", strict=strict))
        for i, br in enumerate(arch.get("bridges") or []):
            unclassified.extend(_check_map_keys(br, "ir.architecture.bridges[]", f"ir.architecture.bridges[{i}]", strict=strict))
        ftb = arch.get("ft_bound")
        if isinstance(ftb, dict) and ftb.get("engine") == "composed-zones":
            unclassified.extend(audit_composed_zones_ft_bound(ftb, strict=strict))

    return unclassified


def export_trust_boundary_table() -> list[dict[str, str]]:
    """Return sorted flat list of every registered field and its trust classification (`C149` / `P1`)."""
    rows: list[dict[str, str]] = []
    for section in sorted(TRUST_BOUNDARY_SCHEMA.keys()):
        fields = TRUST_BOUNDARY_SCHEMA[section]
        for fname in sorted(fields.keys()):
            meta = fields[fname]
            rows.append({
                "section": section,
                "field": fname,
                "classification": meta["classification"],
                "provenance_role": meta["provenance_role"],
                "description": meta["desc"],
            })
    return rows
