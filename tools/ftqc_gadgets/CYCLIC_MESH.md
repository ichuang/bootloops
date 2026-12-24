# Two-pass cyclic shifts on the square lattice

For a known shift s, the mesh physically moves indexed quantum register j to
the fixed location of (j+s) modulo m. The registers can hold arbitrary states
entangled with each other and with an external reference. The circuit
implements a tensor-factor permutation on the entire grid. The unused sites
also undergo a known permutation among themselves, which preserves their
joint all-zero state. The verifier reports that permutation for arbitrary
initial dummy states.

The largest depth among moduli 1 through 433 is 129 elementary ticks,
including every idle. Modulus 433 uses 460 sites in a 20-column, 23-row
rectangle. At modulus 599 the circuit uses 625 sites and 150 ticks. These
are depth and space for one coordinate copy. A blockwise layout replicates
the same schedule on each coordinate and charges the copies separately.

## Fixed addresses for every shift

Choose a row span b and write m = hb + r with 0 ≤ r < b. Form a circular list
of h blocks. Each block begins with the column labels 0 through b−1.
Distribute r additional entries among the blocks as evenly as possible.
Append the required prefix of the labels b, b+1, … to each block. The list
has m entries. Consecutive occurrences of a base label, including the
wraparound pair, are separated by at least b positions. The same holds
for an extra label because its offset within each block containing it is
fixed. Consequently any cyclic interval of at most b positions has
distinct column labels.

Put register j in row floor(j/b) and the column given by circular-list
entry j. The number of columns is b + ceil(r/h) and the number of rows is
ceil(m/b). The compiler tries all b from 1 to m and minimizes the sum of
these dimensions. Ties take the smaller area, then the smaller b.
Each source row holds a consecutive interval of at most b register indices.
A cyclic shift sends that interval to another cyclic interval of the same
length, so its destination columns are all distinct.

## Two physical passes

Each source row first routes its indexed registers into their destination
columns. Unused sites take the remaining columns in increasing order. Now
each column has at most one indexed register for each destination row,
since the destination is itself the fixed placement. A second pass routes
each column to the destination rows, again assigning the remaining
positions to the dummies. The two bijections establish the required action
on every indexed register and leave all dummy registers in the dummy set.

Each row sorts its known target indices by odd-even transposition in at
most one round per column. All rows run together. The columns analogously
use at most one round per row. Empty rounds idle up to this fixed deadline.
Every round uses disjoint nearest-neighbor SWAP gates, each expressed as
three CX gates. A rectangle of W columns by H rows therefore costs
D = 3(W+H) ticks for every s. With A = WH sites and M SWAPs it uses 3M
CXs, AD−6M idles, and AD−3M elementary locations. A backwards cone on one
output rail contains one location per tick, by the same complete-SWAP
argument as in the [three-pass router](../ftqc_experimental/gadgets/CRT_ROTATION.md).

## Replay

`mesh_layout(m)` returns the dimensions, uniform depth, and physical site
of every indexed register. Physical sites are numbered row-major.
`mesh_route(m,s)` emits the successive SWAP matchings.
`verify_mesh(m,s,route)` checks all sites, edges, disjointness, depths,
indexed destinations and the final dummy permutation. Its `dummy_sources`
list gives the source occupying each site in `dummy_sites`.
`mesh_ticks(m,s,route)` expands the verified route into CX and idle ticks.

The tests check every small shift, the uniform deadline through modulus
600, malformed permutations and direct physical CX propagation of every
basis generator for representative large routes. From the BootLoops root,
run `PYTHONPATH=tools python3 -m unittest ftqc_gadgets.test_cyclic_mesh`.

### Exhaustive polynomial route audit

The 512-bit polynomial architecture uses consecutive prime moduli starting
at 79 until their product reaches (2³⁶+1)2⁵¹². The last prime is 467.
Its 70 fixed meshes have 20,324 sites, including 1,456 dummy sites, and
share a 135-tick deadline. The audit checks every one of the 18,868
distinct digit shifts. For each public digit value it derives the physical
shift from the monic polynomial action, traces the actual matchings, and
checks the destination of each indexed and dummy input. The indexed
positions can carry arbitrary quantum field symbols. Each symbol uses
ceil(log₂ p) binary coordinates before any further code concatenation.
[Polynomial digit construction](../ftqc_codes/polynomial_digit.py).

The [audit receipt](examples/polynomial-routes-512.receipt.json) records
the full prime list, per-prime placement, route and dummy-permutation
hashes, min/max SWAP counts, and numbers of checked columns. To regenerate
every route and compare the complete receipt, run

```sh
PYTHONPATH=tools python3 -m ftqc_experimental.gadgets.polynomial_route_audit --verify tools/ftqc_gadgets/examples/polynomial-routes-512.receipt.json
```
