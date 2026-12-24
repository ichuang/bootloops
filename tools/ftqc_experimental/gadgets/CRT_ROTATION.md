# Cyclic rail rotation on a square mesh

Use `rotation_route(m,s)` to move source rail j to (j+s) modulo m for a
public integer s. The physical ordering stays fixed for every s. A square
of side L=ceil(√m) holds the m indexed rails followed by padding rails.
Padding returns to its starting positions and is charged for the whole
tape. The action on a superposition of one-hot inputs follows by linearity.
It also permutes the physical tensor factors correctly on every multi-rail
input state.

Associate a token with each grid site and an edge with that token from
its initial row to its destination row. Every source and destination row
has L tokens, so this bipartite multigraph is L-regular. For any set S of
source rows, its L|S| edges end in at least |S| destination rows. By Hall's
theorem a perfect matching exists. Removing it gives a regular graph of
degree L−1. The routine finds the matchings with augmenting paths and assigns
one intermediate column to each matching. Inside each source row the
intermediate columns now form a permutation. In each intermediate column
the destination rows also form a permutation.

Use three passes. Sort within source rows by intermediate column, then
within columns by destination row, then within rows by destination column.
The existing line router implements odd-even transposition sorting in
at most L alternating neighbor phases, checks the resulting order, and
drops empty matching layers. Each parallel pass reserves L rounds. Finished
lines and whole empty rounds idle. The compiled array is checked against
the intended destination of every individual token.

Each neighboring SWAP uses three CXs with directions alternating, and every
unpaired site idles for all three ticks. Thus depth D=9L is independent of s.
If the tape contains W individual SWAPs it has 3W CXs and L²D−6W idles.
The quantum volume is L²D. The CZ-free physical permutation introduces no
relative signs. A post-location Pauli on a local CX may hit either rail of
that SWAP. On any *one* fixed output line its three possible sources are
precisely the three physical locations of that SWAP. An idle line instead has
three one-site sources. Later complete SWAPs just permute the affected
lines. Every backward line cone therefore uses one location per tick.
Different coordinate copies have disjoint indicators even when faults on
two rails of the same copy are correlated. If a larger schedule synchronizes
several moduli to a common deadline, charge all the extra one-site idle ticks
to those lines.

`verify_rotation(m,s,route)` checks all edge endpoints, locality, disjointness,
label transport, restored padding and round counts. `rotation_ticks` emits
the actual dense CX/idle tape after verification. From the BootLoops root run
`PYTHONPATH=tools python3 -m unittest ftqc_experimental.gadgets.test_crt_rotation`.
The tests check all shifts through m=27, sizes surrounding square boundaries,
and a 449-rail case with an independent binary-matrix propagation of every
physical CX. Wrong shift, distant edge, colliding swaps and missing rounds
are rejected.
