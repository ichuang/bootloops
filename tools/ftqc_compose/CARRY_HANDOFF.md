# Two consecutive protected carry stages

For read-only classical bits $a,b$, the five-wire operation on $(x,y,c,z,d)$
toggles $c$ by the majority of $x,y,a$, then toggles $d$ by the majority
of the **updated** $c$ and the bits $z,b$. The gate works on arbitrary encoded inputs,
including dirty targets and arbitrary entanglement with a reference. Zero
targets give the usual arithmetic carries. The deadline and the gate tape may
depend on the public bits.

From the BootLoops directory, generate and replay evidence with

```sh
PYTHONPATH=tools python3 -m ftqc_compose check tools/ftqc_compose/examples/graded-carry-512-prefix.json -o /tmp/carry-proof.json
PYTHONPATH=tools python3 -m ftqc_compose verify tools/ftqc_compose/examples/graded-carry-512-prefix.json /tmp/carry-proof.json
```

The example implements the first two nonlinear forward carries of the 512-bit
workload for classical addend one. It charges 510 other idle binary blocks,
giving a separate conservative allowance for spectator storage. At this cut
three active ports are input data and two are carry targets. The example does
not claim that 510 additional blocks are needed by the logical compiler. Use
`carry-workload-512.json` for the exact logical wire and scratch census.

### Graded blocks and physical handoff

`levels` lists code parameters from the innermost to the outermost encoding.
At each level the five block degrees are $r,r,2r,r,3r$. The same nonzero-point
ordering is used in every block. Each physical coordinate occupies its own
five-site line. The geometry needs no routing across lines and can be embedded
in a square grid. Logical CCX multiplies the control polynomials into the
target polynomial. Logical CX adds its control polynomial to its target.
The degree inequalities, and exact verification of the entire physical gate
on all 32 basis columns including phases, establish the ideal map.
[Code and distance proof](../ftqc_codes/CARRY_RM.md).

The independent Bernoulli indicators belong to elementary gates and idles.
Their rates are bounded by the supplied `p`. The post-gate Pauli labels may
be correlated. On each wire, the receipt records one set of physical source
IDs for each of its X and Z components. A joint gate contributes the same ID
to all legs. The output ledger of the first stage is the input to the second,
including the carry itself. An optional explicit two-stage `schedule` is
checked with the same exact action, locality, occupied-tick, and source tests.

For a set of $L$ sources, the probability of at least one mark is bounded by
$1-(1-p)^L$. Non-Clifford gates can produce coherent combinations of Paulis.
Every Pauli term in that expansion respects the sector-specific source envelope.
For each block and sector the deterministic bad-support predicate is an
increasing event on coordinate marks. Its probability follows from the
logical-word intersection counts and all-orders remainder in the
[decoder proof](../ftqc_decoders/CARRY_BOUND.md). After a syndrome measurement
at the final boundary, a good X sector has trivial logical X component in every
surviving term. The same holds separately for Z. The resulting outer support
can therefore be bounded separately for each sector. Disjoint coordinates of
a given block depend on disjoint physical marks, also at higher levels.
The checker charges the union across wires and sectors by addition. Every
recursion rounds upward on a fixed probability grid of $10^{-35}$.

The endpoints are ideal encoding and an ideal recursive decoder. Only the
physical tape between them is counted in the resources. There is no syndrome
measurement or ideal recovery at the internal cut. A stochastic mixture of
good patterns realizes the ideal channel for every input and reference. The
remaining probability upper-bounds half the diamond norm of the difference.
`target_achieved` uses strict inequality. A vacuous upper bound can be one.

### Other receipt kinds

* `carry-rails` uses 32 rails, an independent physical realization on the
  same five logical ports. [Circuit and proof](../ftqc_gadgets/CARRY_RAILS.md).
* `carry-workload` verifies the full logical adder for all classical addends
  and identifies the first incompatible encoded port in a direct extension.
  [Logical workload and placement](../ftqc_uncompute/CARRY_WORKLOAD.md).

A full-width physical receipt needs an encoded carry of the right degree
at each gate, protected scratch supply and disposal, each carry-to-data sum,
cleanup, and timed storage until the common endpoint. Multiplying the pair
bound by a gate count assumes an interface that the pair receipt does not supply.

### Comparison with all 512 data and 510 scratch slots reserved

`carry-comparison-512.json` runs both designs on each of the four known-bit
pairs and charges the full 1,022 logical slots of the peak logical workload.
Five slots participate and 1,017 remain idle on every tick. The graded design
uses the base degree for these idle slots and the rails design uses a single
concatenated binary block for each. The subspace and decoder at entry and exit
are specific to each design. Future conversions of stored slots into working
ports belong to the subsequent schedule.

| Two-stage implementation | Worst half-diamond upper | Physical qubits | Worst depth | Worst qubit-ticks |
|---|---:|---:|---:|---:|
| Graded blocks, three levels, native CCZ | 9.41870e-14 | 136,368,353,282 | 8 | 1,090,946,826,256 |
| One-hot rails, four levels, nearest-neighbor CX | 1.1197e-14 | 655,625 | 102 | 66,873,750 |

Both maxima occur at known bits (1,1). The 512-bit workload and the two-stage
physical experiment have separate output fields. The resource totals in the
table price the two stages between encoded endpoints.
