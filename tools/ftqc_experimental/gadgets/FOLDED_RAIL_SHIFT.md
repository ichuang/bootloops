# Move the carry into the receiving bank

The source has 32 one-hot rails for five binary ports. The independent receiver
has a binary borrower and four rails encoding the incoming data bit and carry
target. In terms of the ordinary data bit b and target t, their external
encoding has amplitude (−1)^(tv)/√2 on rail 33+b+2v for each v in {0,1}.
The borrower may contain unknown data entangled with any other port. The
input and output use the same isometry. An ideal external recovery decodes
the physical blocks and flags an invalid one-hot sector.

The first two stages take three ticks each. On the reflected source grid all
rails with outgoing carry d=1 occupy rows 1 and 2. Eight nearest-neighbor
CX layers XOR their occupations into the boundary rail at (7,1). Its
computational value is exactly d on every one-hot column. The other rails
temporarily retain the prefix parities produced by this reversible fold.
Three CX gates physically exchange the boundary rail with the receiver's
borrower at (8,1). At this cut the receiver holds the actual carry, including
its quantum correlations, and the source boundary holds the borrower.

Let k be the third classical bit. Majority(d,b,k) equals bk XOR d(b XOR k).
A CZ from the received d to the rail with b=1−k and v=1 applies the phase
for the second term. When k=1 a Z on the b=v=1 rail applies the first term.
The circuit implements CZ by H, nearest-neighbor CX and H. The extra Z
runs concurrently on a different site. The resulting phase is exactly the
Fourier representation of XORing majority(d,b,k) into t. Only receiver
sites participate in this third carry. Reversing the exchange and fold
restores the borrower's original quantum state and the source one-hot
encoding. The five cut depths are 3, 3, 11, 3 and 11 ticks.

`verify_folded_shift_tape` checks signed physical columns against explicit
occupation masks at each cut. `verify_folded_logical_shift` conjugates Pauli
operators and checks the decoded Walsh columns by a separate route. Both
cover all 256 input columns for each of eight public triples. The tests
remove the exchange, conditional phase and return circuit, and attempt an
illegal gate on the old bank during the third carry.

From the BootLoops root run
`PYTHONPATH=tools python3 -m unittest ftqc_experimental.gadgets.test_folded_rail_shift`.
The [decoder proof](../decoders/RAIL_SHIFT_BOUND.md) supplies the
separate all-orders noise bound for this circuit.
