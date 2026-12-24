# Idle spectators through a whole shift interval

`shift_memory(bits, depth, p, budget)` bounds the failure of `bits` spectator
qubits that wait idle for `depth` physical ticks, for example during the rail
shift of [`ftqc_experimental.compose.rail_window_shift`](../compose/RAIL_WINDOW_SHIFT.md).
It compares three code profiles: the [packed BCH memory](../../ftqc_codes/PACKED_IDLE.md)
alone, and the same memory with one or two levels of the five-qubit perfect
code inside each BCH site.

A physical site that waits for D ticks is marked with probability at most
1−(1−p)^D. An inner block is good when at most one of its five children is
marked. Disjoint child subtrees give a binomial tail starting at weight two.
The recursion tracks only which sites are marked, so the actual Pauli labels
may be correlated. The code verifies the single-error syndrome table of the
five-qubit code and rounds each effective site rate upward before passing it
to the BCH memory checker. All recoveries occur at the ideal external
boundary: inner recovery, then outer recovery, both noiseless, at the output.

Among the three profiles and their tested BCH packings, the result is the
passing configuration with the fewest physical qubits. Every raw site is
charged an idle for every physical tick. The BCH certificate itself uses one
effective site event for the entire interval. The result records separately
the full physical depth, the location count and the storage layout.

Run `PYTHONPATH=tools python3 -m unittest ftqc_experimental.codes.test_concatenated_idle`
from the BootLoops root to replay the short- and long-duration selections, the
exact endpoint tests, and an independent check of the inner tail.
