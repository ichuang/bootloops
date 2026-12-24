# Coherent sum writeback into BCH slot 3

After the third forward carry has consumed the original x₃, this circuit
adds the public bit k and the second carry d, modulo two, to that packed
slot. For the six-bit one-hot receiving label w, d is bit 4 and the
third target's Fourier branch v is bit 5. Select the 32 rails whose
d differs from k, including both values of v. Their occupation parity
on every one-hot label equals d XOR k. Thus a phase-free controlled
logical X from that parity writes the sum while preserving the relative
phase of the third target. Linearity extends the action to arbitrary
superpositions, including inputs entangled with other packed slots or
an external reference.

On the [fetch geometry](BCH_FETCH_TAPE.md), fold each of the two selected
rows to its central column. A four-CX circuit combines the two roots
across the intermediate row and restores its unknown bit. In parallel,
use the 63-site BCH parity tree with each CX direction reversed. Let P
be the binary matrix of the original parity tree on column vectors,
and e the boundary root. Its defining equation is Pᵀe = A, the indicator
of all 63 sites. Reversing each gate direction in execution order
realizes P⁻ᵀ. A remote CX then adds the selected rail parity to this
memory root. Undoing the two reductions propagates the injected e to
exactly A while restoring every receiver rail. For k=0 the remote CX
crosses two arbitrary intermediate bits in eight elementary gates.
For k=1 it crosses one in four. Every tick has a gate or idle for
each of the 128 tile sites.

The support A represents logical X₃ as well as Z₃. Its X operation
changes the named computational bit and preserves every other one of the
1,365 packed logical slots. The physical circuit verifier checks all
128 raw input generators, the intermediate control and coupling, and
the pairing with all 1,365 logical Z operators. Because its gates are
only CNOTs and idles, the reported linear map determines every matrix
element including its phase. Tests evolve the joined fetch and writeback
on dirty basis words and both Fourier branches with signed integer
amplitudes. They also corrupt the parity selection, coupling, memory
tree and a relative phase. [BCH logical basis](../../ftqc_codes/BCH_ADDRESS.md).

### Joined fault diagnostic

For 512 data bits and 510 scratch bits, there are 2,112 live inner-code
blocks. They include 1,984 idle BCH sites. With three Golay levels the
joined circuit uses 25,696,704 physical qubits. It takes 66 ticks for
k=0 and 59 for k=1. At independent elementary fault rate p = 0.0001,
the present terminal-decoder upper bound on half the diamond distance
is 1 for every public setting. For public bits 000, the phase-error cone
of receiver rail 16 contains 1,867 elementary locations per inner
coordinate. The probability enclosure for a mark at that coordinate
is 1 − 0.9999¹⁸⁶⁷, about 0.1703. The recursive radius-three bound
cannot establish the requested accuracy for this circuit. Its value
provides no lower bound on the physical error. The diagnostic propagates
faults through both tapes together and charges all idle sites through
the last tick. Terminal ideal recovery occurs only at the output.

The writeback is a verified operation on this live interface. The usual
reversible ripple schedule still needs the original x₃ for uncomputing
the outgoing carry. A full compiler must place the sum update after
that use or prove a changed cleanup circuit. The eight joined tests here
represent the forward prefix followed immediately by the sum update.

From the BootLoops root run

```sh
export PYTHONPATH=tools
python3 -m unittest ftqc_experimental.gadgets.test_bch_writeback
python3 -m ftqc_experimental.gadgets.bch_writeback --verify tools/ftqc_experimental/gadgets/examples/bch-writeback-512.receipt.json
```

The [diagnostic receipt](examples/bch-writeback-512.receipt.json)
records a limiting rail's complete recursive bound, tape and fault-evidence
hashes, and physical counts for every public setting.
