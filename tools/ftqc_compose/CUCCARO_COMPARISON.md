# The 512-bit comparison at a whole-channel tolerance of 10⁻¹⁰

The revised polynomial circuit takes **5,060,880 qubit-ticks**, with half-diamond error at most **9.7097160 × 10⁻¹¹** for every addend at independent elementary fault rates up to 0.0001. The previous polynomial circuit used 35,644,590 qubit-ticks. The new design uses ordinary nearest-neighbor CXs and idles throughout the operation. Both benchmarks admit their own ideally encoded inputs and one fixed mathematical decoder at the external boundary. The polynomial decoder includes a measured range flag. [New circuit](RUNWAY_ADDER.md) · [Original circuit](POLYNOMIAL_ADDER.md)

| Circuit or required allocation | Peak physical qubits | Elementary ticks | Q × D | Cuccaro floor divided by new polynomial Q × D |
|---|---:|---:|---:|---:|
| Revised polynomial adder | 93,720 | 54 | 5,060,880 | |
| Original polynomial adder | 264,034 | 135 | 35,644,590 | |
| Reversible Cuccaro with separate rotated output patches | ≥24,316 | ≥1,531 | ≥37,227,796 | ≥7.355× |
| Also restores separate data and carry patches at the forward midpoint | ≥49,355 | ≥1,531 | ≥75,562,505 | ≥14.93× |
| Also reserves a dedicated extraction meter for each independent check there | ≥97,687 | ≥1,531 | ≥149,558,797 | ≥29.55× |

The Cuccaro figures are necessary costs for the increment, a member of the required workload, with the retained reversible MAJ/UMA order. Mixed distances and up to three operands in a physical fault location are allowed. The first row of baseline bounds already gives a saving of at least **86.40%** and requires no interior checkpoint. The midpoint improves it to at least **93.30%**. A distance-d rotated patch has d² data sites and d²−1 independent stabilizer generators. If the 1,023 live patches each have their own meter per generator reserved, the midpoint area increases to at least twice 49,355 minus 1,023. The revised polynomial adder then also uses fewer physical qubits and less depth separately. Shared or time-multiplexed meters are covered by the preceding rows whenever their respective premises hold. There is no general peak-qubit advantage proved by the output-only row. A whole physical Cuccaro schedule meeting the noise target would be needed to quote its actual resource ratio. [Output-bound proof](CUCCARO_SCREEN.md) · [Midpoint proof](CUCCARO_MIDPOINT.md) · [Replayed ratios](examples/cuccaro-runway-512.receipt.json)

## Status of the physical baseline

A joint decoder verifies the final two control phase gates of a seven-T Toffoli between two actual CNOTs, at error below 1.836 × 10⁻¹⁴. A separate nearest-neighbor construction implements a complete 16-tick Toffoli using Reed–Muller outer blocks over surface patches, at joint error below 2.216 × 10⁻¹⁴. Its target must use the dual outer encoding and its controls the ordinary encoding. The resulting carry cannot immediately occupy a control port of the next copy. A concrete zero-noise stabilizer violation identifies that interface. At one outer level a 675-qubit circuit now physically converts the carry between two successive Toffolis with no ancillas. A single final recovery corrects every single-location fault. Over its 652 ticks, however, nine always-idle physical sites support a logical Z. Permitted noise there gives whole-pair half-diamond error above 8.73 × 10⁻⁵. This defeats the installed pair at the benchmark rate. The standalone active memory result covers 1,023 stored surface patches through 60 million ticks. Maintaining that protection during role conversion and subsequent non-Clifford gates remains open. There is no end-to-end upper bound for this Cuccaro baseline. [Two-carry circuit and fault witness](CUCCARO_SIX_PIVOTS.md) · [Systematic carry-cut counterexample](CUCCARO_ROLE_BOUNDS.md) [Two-block phase handoff](CUCCARO_CONTROL_TAIL.md) · [Complete Toffoli and carry obstruction](surface_universal.md) · [Register memory](CUCCARO_MEMORY.md)

Replay from the BootLoops root.

~~~sh
PYTHONPATH=tools python3 -B -m ftqc_compose.cuccaro_runway tools/ftqc_compose/examples --verify tools/ftqc_compose/examples/cuccaro-runway-512.receipt.json
~~~
