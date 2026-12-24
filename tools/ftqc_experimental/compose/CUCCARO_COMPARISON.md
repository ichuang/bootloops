# The 512-bit comparison at a whole-channel tolerance of 10⁻¹⁰

The revised polynomial circuit takes **5,060,880 qubit-ticks**, with half-diamond error at most **9.7097160 × 10⁻¹¹** for every addend at independent elementary fault rates up to 0.0001. The previous polynomial circuit used 35,644,590 qubit-ticks. The new design uses ordinary nearest-neighbor CXs and idles throughout the operation. Both benchmarks admit their own ideally encoded inputs and one fixed mathematical decoder at the external boundary. The polynomial decoder includes a measured range flag. [New circuit](../../ftqc_compose/RUNWAY_ADDER.md) · [Original circuit](POLYNOMIAL_ADDER.md)

| Circuit or required allocation | Peak physical qubits | Elementary ticks | Q × D | Cuccaro floor divided by new polynomial Q × D |
|---|---:|---:|---:|---:|
| Revised polynomial adder | 93,720 | 54 | 5,060,880 | |
| Original polynomial adder | 264,034 | 135 | 35,644,590 | |
| Reversible Cuccaro with separate rotated output patches | ≥24,316 | ≥1,531 | ≥37,227,796 | ≥7.355× |
| Also restores separate data and carry patches at the forward midpoint | ≥49,355 | ≥1,531 | ≥75,562,505 | ≥14.93× |
| Also reserves a dedicated extraction meter for each independent check there | ≥97,687 | ≥1,531 | ≥149,558,797 | ≥29.55× |

The Cuccaro figures are necessary costs for the increment, a member of the required workload, with the retained reversible MAJ/UMA order. Mixed distances and up to three operands in a physical fault location are allowed. The first row of baseline bounds already gives a saving of at least **86.40%** and requires no interior checkpoint. The midpoint improves it to at least **93.30%**. A distance-d rotated patch has d² data sites and d²−1 independent stabilizer generators. If the 1,023 live patches each have their own meter per generator reserved, the midpoint area increases to at least twice 49,355 minus 1,023. The revised polynomial adder then also uses fewer physical qubits and less depth separately. Shared or time-multiplexed meters are covered by the preceding rows whenever their respective premises hold. There is no general peak-qubit advantage proved by the output-only row. A whole physical Cuccaro schedule meeting the noise target would be needed to quote its actual resource ratio. [Output-bound proof](CUCCARO_SCREEN.md) · [Midpoint proof](CUCCARO_MIDPOINT.md) · [Replayed ratios](examples/cuccaro-runway-512.receipt.json)

## Status of the physical baseline

Two native-CCZ Toffolis now pass together with an actively corrected carry on 6,538,208,719 occupied qubits for 21 ticks. Keeping the carry in a graded outer code avoids the six gauge changes of the first construction. A joint decoder gives half-diamond error at most 1.677005 × 10⁻¹⁵ from ideally encoded inputs. A separate 23-tick circuit also implements the central top-bit CNOT and first reverse Toffoli, including storage of the full 1,025-register bank, below 7.016 × 10⁻²¹. These are intervals within the conventional reversible ripple. [Pair and physical feedback](PROTECTED_PAIR.md) · [Independent audit](active_cut_pair_audit.md) · [Midpoint and register bank](PROTECTED_PAIR_TURN.md)

In the next reverse Toffoli, the target carry shares a gauge with the sum. A 33-tick circuit extends the five-gate midpoint through this Toffoli, with joint error at most 4.099185 × 10⁻¹⁷ on all 1,025 registers. A separately graded 36-tick circuit also performs the following sum with error at most 1.659583 × 10⁻²². The recovery separates the residual gauge coherently, leaving the physically extracted output bits in place. The earlier 26-tick circuit's six outer grades do not give a passing upper bound on the extended tape. [Shared-gauge proof](PROTECTED_REVERSE.md) · [Independent reconstruction](reverse_shared_noise_audit.py) · [Common midpoint for every public addend](CUCCARO_PUBLIC_FRAME.md)

A 28-tick circuit certifies three forward carries and two measured handoffs at 3.071005 × 10⁻²⁹ on 1,025 registers. The stage-four examples exhibit a wrong decoded bit at zero noise for one extension and an elementary logical fault for another. An all-addend independent-patch circuit still needs an interface between these forward and reverse encodings and protection for registers throughout the join. A separate 3,590-tick certificate covers a compatible memory bank followed by a CNOT. [Three forward carries and tested fourth-stage interfaces](PROTECTED_FORWARD_THREE.md) · [Active bank and CNOT](cuccaro_uniform_storage.md) · [Passive-memory obstruction](cuccaro_uniform_passive.md)

The primary Clifford+T gate sequence with the original six gauge changes fails even with active surface checks. In one physical tick a logical X on the moving carry has support on four data sites. Separate non-Clifford and memory certificates cannot erase that ambiguity. A static product of graded punctured Reed–Muller codes also cannot be extended cheaply through the entire reversible MAJ/UMA chain. Further gates need a protected change of representation or a different joint implementation. [Active extraction](ACTIVE_SIX.md) · [Physical cut](active_cut.md) · [Full-width grade constraints](ACTIVE_SIX_WIDTH.md)

For each of the eight addends k·2^509, a constant-specialized circuit with the last carry written directly into the top sum has a complete 512-bit certificate on both gate menus. All 509 lower registers and every idle enter the bound. This is a fused specialization. The all-addend baseline's physical costs and error upper bound remain open. The resource table above compares the polynomial circuit with the stated necessary costs of a reversible Cuccaro increment. [Eight complete word channels](CUCCARO_TOP_SLICE.md)

Sixteen complete native-CCZ commands k·2^508 now pass from independent input blocks with a command-aware joint terminal recovery. A cyclic four-bit encoding implements those sixteen commands on 2,032,149 occupied qubits in at most 23 ticks with a common decoder. [Separate input blocks](CUCCARO_FOUR_ROOT.md) · [Four-bit cyclic words](four_root_cyclic.md)

## Complete Cuccaro evaluation on a measured modular share

A different two-share construction runs the full Cuccaro evaluator on a uniformly random measurement record while 512 surface patches preserve the coherent partner. It covers every 512-bit addend with a fixed, command-independent external recovery. The distance-25 native circuit uses 644,096 physical qubits for 75,666 ticks, with error at most 9.604619 × 10⁻¹¹. The Clifford+T distance-27 circuit uses 750,592 for 84,846 ticks, below 5.097304 × 10⁻¹². Both menus support two consecutive calls at distance 27. Against the explicit native two-share schedule the polynomial circuit uses about 9,630 times fewer qubit-ticks. The two-share circuit requires a different input isometry from the conventional independent-patch baseline. [End-to-end circuit and boundaries](MEASURED_SHARE_ADDER.md) · [Fixed encoded-state recovery](SHARE_CHANNEL_AUDIT.md)


Replay from the BootLoops root.

~~~sh
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.cuccaro_runway tools/ftqc_compose/examples --verify tools/ftqc_experimental/compose/examples/cuccaro-runway-512.receipt.json
~~~
