# Three consecutive protected carries at 512-bit occupancy

At an independent elementary fault rate at most 0.0001, the physical exchange
circuit has joint half-diamond error at most **1.27902 × 10⁻¹²** over three
consecutive carries. It reserves **42,044 physical qubits for 31 ticks**.
The bound includes stored quantum data and scratch and is uniform over the
eight triples of classical carry bits, arbitrary entangled input and reference,
and correlated choices of local Pauli fault labels.

| Physical carry transfer | Active qubits | Idle memory qubits | Depth | Reserved qubit-ticks | Joint half-diamond upper |
|---|---:|---:|---:|---:|---:|
| Exchange with a binary port | 39,997 | 2,047 | 31 | 1,303,364 | 1.27902 × 10⁻¹² |
| Load and unload a Fourier-encoded borrower | 486,680 | 7,665 | 50 | 24,717,250 | 2.67081 × 10⁻¹⁴ |

### Which data moves

The first two carries use the original five-bit one-hot arithmetic map. At
entry, the next data bit x₃ belongs to a physically separate receiving bank.
The entry isometry factors between the two banks. In the first implementation
the circuit gathers the outgoing carry into an encoded boundary rail and
exchanges it with x₄ in the receiving bank. The third carry uses x₃ and
the transferred carry there. The circuit returns x₄ and restores the
old bank's encoding. The incoming bit can differ from the borrower and
from every bit on the old bank. The exact checks use all 256 basis inputs,
including dirty carry targets and an unknown borrower, and compare relative
phases. This verifies the linear map on superpositions.
[Physical exchange and proof](../gadgets/FOLDED_RAIL_SHIFT.md).

The second circuit uses a parity-controlled phase between the two windows.
It transfers the outgoing carry masked by x₄, cancels the mask contribution
to the new carry, and restores x₄. Its inner and outer encodings trade space
and time for a smaller certified error. [Phase transfer](../gadgets/RAIL_SHIFT_TAPE.md)
and [decoded action](../uncompute/RAIL_SHIFT.md).

### Fault and interface accounting

The workload reserves 512 data ports and 510 scratch ports. Five data bits
and three carry targets participate. The remaining 1,014 logical slots
receive a noisy idle on every tick. In the first construction a rail uses
a 23-site Golay inner code and a 47-site quadratic-residue outer code.
There are 37 rails. One high-rate BCH block stores the spectators.
The worst active contribution is at most 9.55270 × 10⁻¹³, and the memory
contributes at most 3.23748 × 10⁻¹³. The union bound allows correlations
between all registers. For the longer circuit, the active rails use three
Golay levels and the BCH memory uses five-qubit inner blocks.
[Active decoder proof](../decoders/RAIL_SHIFT_BOUND.md) and
[idle-memory proof](../codes/CONCATENATED_IDLE.md).

Both experiments start with ideally encoded data in the stated bank layout
and end with a fixed ideal recovery, inverse rail isometries, and an abort
flag for invalid rail occupation. The receiver already holds x₃ at entry.
Accessing x₃ from a separately specified packed-memory layout would require
a memory-access circuit. The active CSS blocks are used from the first tick.
The earlier [two-stage certificate](CARRY_HANDOFF.md) used concatenated
five-qubit active rails. The two certificates therefore describe different
physical entry formats. The three-stage result charges both earlier carries
again and never invokes an intermediate recovery or a code conversion.
It covers a compiled forward prefix. Additional stages, sum operations,
scratch supply and cleanup remain obligations for a full physical adder.

### Replay

From the BootLoops root run

```sh
export PYTHONPATH=tools
python3 -m ftqc_compose verify tools/ftqc_experimental/compose/examples/rail-window-shift-512.json tools/ftqc_experimental/compose/examples/rail-window-shift-512.receipt.json
python3 -m ftqc_compose verify tools/ftqc_experimental/compose/examples/rail-window-fourier-512.json tools/ftqc_experimental/compose/examples/rail-window-fourier-512.receipt.json
```

The receipt records each triple's compiled wire IDs, signed checks at every
cut, physical location count, depth, bound, and hashes of the elementary
tape and decoder evidence. It includes the full limiting rail-sector paths
and the spectator certificate. A strict target comparison uses the rational
bounds. The package tests independently inject all single-location Pauli
generators on all eight tapes for both designs. Removing the physical
exchange, the final return, or a relative phase fails the signed checks.
[Exchange receipt](examples/rail-window-shift-512.receipt.json) and
[Fourier-borrow receipt](examples/rail-window-fourier-512.receipt.json).
