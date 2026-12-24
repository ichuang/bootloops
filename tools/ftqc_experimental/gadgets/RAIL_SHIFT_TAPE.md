# A coherent carry shift between two rail windows

`rail_shift_tape.shift_tape((a0,a1,k))` generates three consecutive carry
updates on two independently encoded windows. Use this tape when the next
quantum data bit enters from a separate register and a borrowed interface bit
must be returned. It extends the two old-window permutations in
[CARRY_RAILS.md](../../ftqc_gadgets/CARRY_RAILS.md) with a cross-window phase and a receiving
carry. All three public bits select the circuit before execution.

The old window encodes five logical bits as an excitation of one of 32 rails.
Its labels, in increasing order of significance, are `x,y,c,z,d`. The first
two stages toggle `c` by the majority of `x,y,a0`, then toggle `d` by the
majority of the updated `c,z,a1`. Write `D` for that updated `d`.

The eight receiving rails encode the borrowed bit `h`, incoming data `b`,
and target `t`. Their independent external encoding is

```text
|h,b,t>  ↦  (1/2) ∑_{u,v=0,1} (−1)^(h u + t v) |excitation at 32+u+2b+4v>.
```

The map is an isometry because distinct `b` occupy disjoint groups and the
two binary Fourier characters are orthogonal. Its product with the old
isometry accepts arbitrary entanglement between registers or a reference.
The external basis may thus include dirty, entangled `h` and `t`. Eight
input rails encode three logical bits. This basis choice belongs to the
port specification at both ends.

## Six cuts

All formulas below use binary arithmetic. Define
`G=b⊕k` and `M(s,b,k)=bk⊕sG`, the carry of three one-bit addends.

| Section | Logical action on the two windows | Ticks |
|---|---|---:|
| 1 | Old carry into c | 3 |
| 2 | Old carry into d | 3 |
| 3 | t receives t ⊕ hG | 3 |
| 4 | h receives h ⊕ D | 19 |
| 5 | t receives t ⊕ M(h,b,k) using the current h | 3 |
| 6 | h receives h ⊕ D, restoring its initial value | 19 |

Sections 3 and 5 act only on receiving rails. Multiplied into their encoded
amplitudes, the phase `(−1)^(v h G)` changes the Fourier label from `u` to
`u⊕vG`. A fixed set of SWAPs realizes this permutation for every quantum
input. Section 5 also contributes `(−1)^(v b k)` through Z gates. The Z
sites lie outside the matching, allowing the signs during its first CX
tick. Sections 4 and 6 contribute `(−1)^(uD)`, which changes the logical
borrowed bit by `D`. Therefore the complete action on the new register is
`|h,b,t> → |h,b,t⊕M(D,b,k)>`. Both old carry results are preserved. No
measurement, recovery, prescribed state of a scratch bit, or classical
disclosure of a data bit occurs at any internal cut.

## Grid and verifier

For one code coordinate, the 32 old sites occupy an 8×4 rectangle. For an
old word with bits `x,y,c,z,d`, the position has column `2(x+2y)+c` and
row `d` when `z=0` or `3−d` when `z=1`. Its unit squares support the
same two matchings as the original plaquette construction. The vertical
reflection puts all sixteen `D=1` rails in rows 1 and 2. A receiving rail
at `32+u+2b+4v` has column `8+b+2v` and row `u`.

A transversal CSS implementation uses a disjoint copy of these 40 sites
at each leaf. To implement the bridge phase, first reduce the XOR of the
sixteen marked old occupation bits into (7,1). A vertical CX layer folds
row 2 into row 1 and seven adjacent CX gates accumulate its parity toward
column 7. During the last three of those ticks, adjacent CXs reduce the
receiving row-1 parity into (8,1). On the one-excitation subspace the two
parities are exactly `D` and `u`. Apply H, CX, H to implement CZ on the
adjacent roots. Reverse the parity ladders. The bridge restores all
occupation bits and supplies only the specified joint sign. The full tape
uses 50 ticks. Every site has a gate or an explicit idle every tick.

`verify_shift_tape(constants,tape)` checks all 256 excitation pairs at every
cut. It tracks exact signed integer path amplitudes with a common power of
the square root of two for the Hadamards. It also checks site coverage,
gate arity, nearest-neighbor placement, and the isolation of the two local
receiving sections. Its result counts verified columns, cuts, ticks and
elementary locations for one coordinate. The code-level recovery and
whole-register error bound are separate parts of the composed receipt.

Run `PYTHONPATH=tools python3 -m unittest ftqc_experimental.gadgets.test_rail_shift_tape`
from the BootLoops root. Controls remove a phase without changing the
label permutation, remove the prebias or unloading bridge, corrupt a
Hadamard, omit an idle and insert a nonlocal or cross-boundary gate.
