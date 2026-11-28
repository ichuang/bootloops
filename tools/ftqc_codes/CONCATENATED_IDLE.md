# Charge spectators through a rail shift

`shift_memory(bits, depth, p, budget)` compares the existing packed BCH
memory with zero, one or two levels of the five-qubit perfect code inside
each BCH site. A physical site that waits for D ticks is marked with
probability at most 1−(1−p)^D. An inner block is good when at most one of
its five children is marked. Disjoint child subtrees give a binomial tail
from weight two. Recursion concerns support marks and allows the actual
Pauli labels to be correlated. The code verifies the single-error syndrome
table and rounds each effective site rate upward before passing it to the
[BCH memory checker](PACKED_IDLE.md). All recoveries occur at the ideal
external boundary.

The chosen passing configuration minimizes physical qubits over these
three candidate reservations and their tested BCH packings. Every raw site
is charged an idle for every physical tick. The BCH certificate internally
uses one effective site event for the entire interval. The result separately
records the full physical depth, location count, and storage layout.
Run `PYTHONPATH=tools python3 -m unittest ftqc_codes.test_concatenated_idle`
to replay the short- and long-duration selections, exact endpoint tests,
and an independent check of the inner tail.
