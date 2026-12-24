# Two consecutive carry updates on five sites

Use `ftqc_experimental.gadgets.carry_tape` to produce the physical leaf circuit for a
known pair of classical addend bits. On the path `0--1--2--3--4`, the
first stage XORs the carry of sites 0 and 1 and constant `a` into site 2.
The second uses that updated site and site 3 with constant `b` and XORs the
carry into site 4. Both targets may start in arbitrary states. Setting
them to zero gives the usual forward carry calculation. Site 2 stays live
at the stage boundary.

```python
from ftqc_experimental.gadgets.carry_tape import carry_schedule, locations, verify_schedule

tape = carry_schedule(0, 1, "clifford_t")
verify_schedule(tape, 0, 1, "clifford_t")
for (stage, tick, slot), operation in locations(tape):
    pass  # Bind a physical location in this particular tape.
```

The schedule has two lists of ticks. Each tick lists gate tuples with an
operation name followed by physical sites in operand order. Every site
participates once per tick, including an explicit `I` at each idle site.
The zero-based tuple `(stage,tick,slot)` uniquely identifies a location
within that tape. An additional instance identifier distinguishes repeated
uses of a tape. The known bits are Python integers 0 or 1.

| Primitive | Known bit | Ticks per stage | Locations including idles |
| --- | ---: | ---: | ---: |
| `native_ccz` | 0 | 3 | 13 |
| `native_ccz` | 1 | 4 | 18 |
| `clifford_t` | 0 | 11 | 47 |
| `clifford_t` | 1 | 14 | 59 |

The native circuit sandwiches a connected three-site CCZ between two
target Hadamards. For known bit 1 the controls are complemented during
each Hadamard tick and a fourth tick complements the target. De Morgan's
identity then gives the OR of the original controls. Retaining the final
target complement gives the specified carry at the intermediate boundary
even when stage two begins by complementing the same site. The verifier
also accepts the earlier six-tick native OR built from a CCX and three
neighbor CXs.

The Clifford+T circuit implements the same CCZ with
four T, three T† and eight nearest-neighbor CX gates. In units of π/4 its
phase is the sum of the three input bits and their joint parity, less the
three pair parities. This equals four times their product. Alternating
the left and right neighbor CXs exposes the required parities and restores
all three wires. In this synthesis, for known bit 1 three further CXs XOR the control parity
into the target. Each declared primitive, including an idle, occupies one
tick in this discrete model.

`verify_schedule` checks topology and complete tick coverage, then applies
the supplied gates to each of the 32 basis vectors using the integer
cyclotomic ring from `ftqc_magic.rings`. Each Hadamard contributes an
explicit common denominator of √2. The specification computes the carry by
integer division of the sum of the two input bits and the constant by two.
At each stage boundary the checker requires amplitude +1 at the specified
output and zero everywhere else. Linearity extends the result to arbitrary
input states, including entangled inputs. A mismatch raises `ValueError`.
This test establishes ideal gate action. A fault bound additionally needs a
noise model, a code, and a recovery rule.

The existing staged gadget verifier covers encoded pieceable and switch
circuits. The magic factory checker specializes its exact arithmetic to
factory states. The carry tape reuses its ring with a five-site gate
interpreter and an integer-addition oracle. The battery exercises the
interpreter on hand-entered CCXs, removes a Hadamard, and inserts a terminal
phase that preserves all computational-basis measurement distributions.
Run it from the BootLoops root.

```sh
PYTHONPATH=tools python3 -m unittest -v ftqc_experimental.gadgets.test_carry_tape
```
