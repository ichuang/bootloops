# A measured Cuccaro circuit for a classical share

Given a 512-bit share already present in reliable classical records and a public 512-bit addend, this circuit returns their modular sum to reliable classical records. Every carry Toffoli runs physically on fifteen disjoint connected three-site lines. Each measured target feeds the next operation. At elementary quantum rates up to 0.0001, the probability of an incorrect output record is at most **2.820991 × 10⁻¹⁶**, uniformly over both words. The evaluator uses **45 physical qubits** and takes **75,630 ticks**, including reliable, bounded-fanout classical processing. This duration is exactly **12,605 six-tick memory rounds**. The input and output are classical. Applying this result to an arbitrary quantum input requires an independently justified sharing isometry, physical share readout, protected storage of its coherent partner and a coherent output interface. [Circuit and service receipt](examples/cuccaro-measured-eval-512.receipt.json)

## Feedback and classical service

Use the [all-command Cuccaro compilation](CUCCARO_PUBLIC_FRAME.md). There are 512 data records and 511 initially clear scratch records. The common path contains 1,020 Toffolis and 511 CNOTs. A public odd addend also selects a low-bit input CNOT and its reverse. Six reliable classical ticks suffice for the remaining public operations. One tick initializes scratch and constants. Two binary fanout ticks provide four copies of each public bit, enough for its adjacent differences and direct flips. One XOR tick forms all adjacent public differences. One parallel mask layer runs at entry and one at exit. At exit the low output flip has its own target alongside the other masks. For even commands the two optional quantum-gate slots can remain empty up to the common deadline.

For each controlled gate, four rounds of classical copying retain each input record and create fifteen copies. A copy writes the XOR of a source bit and a fresh classical zero to the fresh slot, preserving its source. Each round uses disjoint pairs. Each column of three measured qubits resets, then loads the three bits by simultaneous conditional X gates or idles. A Toffoli column applies H to the target, a native connected CCZ, and H to the target. Controls idle during both Hadamards. All three qubits are measured in Z. A CNOT lane uses two reset qubits, two conditional X gates, a neighboring CNOT and two measurements. The reliable control and target records are kept until the vote replaces just the target. A reset separates successive gate invocations. Qubits may be released while the classical sorter runs.

The fifteen target readings and one fixed zero enter a sixteen-input bitonic sorting network. Each of its ten stages uses disjoint comparators. Each comparator occupies four reliable ticks. First copy both inputs to fresh slots. Then compute the low output by AND on the originals while complementing the two copies with separate fixed ones. AND the complemented copies, then complement that result for the high output. Sorting direction is a wire label. The ninth ascending output is one exactly when eight or more target readings are one. The vote is the physical gate result for subsequent gates. The circuit uses no reliable classical calculation of the carry product. This prices 50 ticks per Toffoli and 48 per CNOT under the classical connectivity and timing in the benchmark.

## Reliability and tests

A fault-free lane has the exact required action on all basis inputs. Each Toffoli lane has sixteen locations and each CNOT lane seven, including preparations, conditional X or idle, gate pulses, idles and measurements. For each invocation the probability that eight specified lanes each contain a fault is at most (Lp)⁸ for L locations per lane. The lanes use disjoint elementary indicators. Taking a union over all eight-lane subsets and then over gates bounds the probability that any target vote may be wrong. On every other support, induction gives exact intermediate records, final modular sum and all scratch clear simultaneously, for every combination of fault labels. This argument allows labels correlated across the circuit and avoids conditioning fault probabilities on input-dependent intermediate records. For a classical share correlated with another system, the same support argument bounds the error weight of the classical update when it is composed with properly certified quantum interfaces.

The tests reconstruct the signed scalar or two-Hadamard columns from the pulse list, delete the CCZ as a control, verify all 32,768 vote inputs and all 256 four-bit sums with seven wrong readings per gate. The full-width correctness for all commands follows from the public compiler's carry induction. Run from the BootLoops root with

~~~sh
export PYTHONPATH=tools
python3 -B -m unittest ftqc_compose.test_cuccaro_measured_eval
python3 -B -m ftqc_compose.cuccaro_measured_eval --verify tools/ftqc_compose/examples/cuccaro-measured-eval-512.receipt.json
~~~

## Primary Clifford+T menu

The same evaluator on the primary hardware uses the installed phase-exact seven-T circuit on the three-site line to replace each native CCZ. Its ten adjacent CNOT and phase layers include all idle sites. The exact phase in units of π/4 is four on input 111 and zero modulo eight on each other column, with every bit restored. The enclosing two target Hadamards implement the Toffoli with the same positive output columns as the native gate. The independent test checks all eight phases, catches a reversed T, and validates every two-site edge and disjoint time layer. A Toffoli lane now has 37 elementary locations over 15 quantum ticks, or 59 ticks with classical service. The full evaluation costs **84,810 ticks**, including public masks, or 14,135 six-tick storage rounds. The all-command record error is at most **2.305489 × 10⁻¹³**. The peak remains 45 quantum sites. [Primary pulse list and exact probability](examples/cuccaro-measured-eval-primary-512.receipt.json)

~~~sh
PYTHONPATH=tools python3 -B -m ftqc_compose.cuccaro_measured_eval --primary --verify tools/ftqc_compose/examples/cuccaro-measured-eval-primary-512.receipt.json
~~~
