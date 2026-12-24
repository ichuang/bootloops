# Physical fetch of a packed BCH bit

The input factors into a packed memory, a receiving one-hot register, and an
independent binary borrower. The receiving label has the old five
computational bits and a sixth label bit v for the third carry target.
Encoding target t gives the two label amplitudes (−1)^(tv)/√2.
An arbitrary reference may be entangled with all three inputs. The receiving
isometry contains no source data bit x₃. The bit must be presented by the
memory's address certificate as the parity of 63 BCH coordinates.

Within each coordinate copy of the inner rail code, sites 0 through 63
belong to the receiver and site 64 initially holds an unknown borrower.
Sites 65 through 127 are the selected coordinates in increasing address
list order. These 63 sites occupy a 9×7 rectangle directly above the
receiver. The address mapping is part of the input placement. The
remaining memory sites must be provided and charged by the parent schedule.

The first six ticks execute two logical carry permutations on the old label
bits. In parallel, vertical CX layers begin to accumulate each memory column
toward its bottom site. Horizontal reductions then collect the column
parities at the middle of that boundary. A nearest-neighbor three-CX
SWAP brings the exact parity to site 64 and stores the borrower's quantum
state at the memory boundary. In the receiver, a horizontal reduction folds
the rails for v=1 and d ≠ k into a separate root, where d is the updated
second carry and k is the third classical bit.

At the transfer cut the original memory codeword generally occupies a
different subspace. The local third carry applies a CZ from the fetched
binary value to the selected receiver parity. If k=1 it also applies a Z
on every rail with d=v=1. The exponent in the one-hot subspace is
v[(d XOR k)b XOR dk], precisely v times majority(d,b,k) for the fetched b.
The phase toggles the Fourier target. Every gate in this third section
is on the receiving side. CZ uses H, nearest-neighbor CX and H. In the
distant-root case the CX crosses one arbitrary intermediate rail by four
nearest-neighbor CX gates that restore the intermediate. Finally the
physical exchange and both parity reductions are reversed. This restores
every raw BCH coordinate and the independent borrower, with the intended
logical correlation between memory and target.

The section depths are 3, 3, 8, 6, 14 for k=0 and 3, 3, 8, 3, 14 for
k=1. All 128 sites have a gate or idle in every tick. No decoder, verified
ancilla, reset or measurement is inserted within the tape. The
`verify_fetch_tape(constants,tape)` verifier checks the grid geometry and
conjugates all X and Z generators through the actual elementary operations.
At every cut the vacuum is preserved up to a global phase. The X images
then give the full computational-basis linear label map, 128 linear phase
coefficients and 8,128 quadratic phase coefficients. Checking these
coefficients verifies the entire signed operation for every raw binary
input. At the fetch cut it requires that site 64 equals the XOR of exactly
the 63 source sites, checks the stored borrower, and checks the other
receiver parity. At the endpoint it requires that every raw memory generator
maps back to its original site, with only the intended joint phase.
For an addressed CSS code, the source parity is constant over the codeword
coset for its logical value, so the final coupling preserves all other
packed logicals.

Run `PYTHONPATH=tools python3 -m unittest ftqc_experimental.gadgets.test_bch_fetch_tape`
from the BootLoops root. An independent integer path-sum check uses dirty
words and verifies the final Fourier amplitudes. Dropping one BCH coordinate,
a sign or a return layer fails replay. A memory-side operation during the
local carry is also rejected.
