# Timed destructive readout for the graded Bell relay

The Bell measurements produce two classical words. The relay needs one
logical sign from each word. `readout_service(m,high,levels)` gives a
binary-gate implementation of the same recursive minimum-weight decoder used
in the relay's error bound. It charges every classical round needed to
compute the signs and, separately, to distribute them for physical feedback.

## Single-block decision

Let $n=2^m-1$. The Z-basis measurement word has polynomial degree $d=high$
and the X-basis word has $d=m-1-high$. In a clean word every nonconstant
monomial of degree below $m$ has even full-cube weight and vanishes at the
origin, while the punctured constant-one word has odd weight. Thus parity
of the physical word gives its logical bit. The same argument applies to
the dual polynomial degrees in the X basis. For a noisy word $y$ compute

$$
b(y)=\operatorname{parity}(y)\mathbin{\oplus}
     \operatorname{parity}(e_{H y}),
$$

where $e_s$ is the minimum-weight correction for syndrome $s$. The rows of
$H$ are positive-degree evaluation monomials of degree through $m-1-d$.
Their independence follows from injectivity of puncturing below degree $m$.
The check count is $h=\sum_{j=1}^{m-1-d}\binom mj$.

The circuit needs one fixed truth bit per syndrome. A uniform offline
algorithm enumerates the $2^h$ syndromes and calls `rm_sector_correction`
for each. This enumerates candidate supports by weight and lexicographic
order of the increasing site tuple, accepting the first with the required
syndrome. Store the parity of that support. All syndromes occur because $H$
has full row rank. The rule therefore specifies every bit even when the table
is too large to materialize. The relay's stochastic decoder bound uses this
same minimum-weight rule. Hard-wiring its parity table does not change the
error being bounded.

## Gate schedule

Classical XOR and AND of at most two inputs each take one tick. A NOT is
XOR with a private fixed one, and a binary copy XORs its source with a
fresh zero. The original source remains readable in a later tick. Each
tick uses disjoint live operands and fresh outputs. Gates have ideal
reliability and arbitrary classical wiring. All constants and workspace
must be provisioned. The following durations apply to a node with $h>0$.

| Operation | Ticks |
| --- | ---: |
| Replicate each input bit for $h$ syndrome parities and total parity | $\lceil\log_2(h+1)\rceil$ |
| Evaluate all XOR trees in parallel, using private zero padding | $\lceil\log_2 n\rceil$ |
| Make $2^h$ copies of each syndrome bit by doubling | $h$ |
| Complement a separate literal for each zero address bit | $1$ |
| Match all addresses in parallel with AND trees | $\lceil\log_2 h\rceil$ |
| Complement matches whose offline table bit is one | $1$ |
| AND those complemented matches and fixed ones for unselected addresses | $h$ |
| Complement the reduction to obtain the correction bit | $1$ |
| XOR correction parity with the saved total parity | $1$ |

Each tree pads to a power of two with its operation's neutral element.
Exactly one match can be true. The last AND and complement therefore compute
the selected table value. For $h=0$ the sole correction is empty and the
circuit consists just of the total-parity tree. The concrete small-circuit
generator emits this schedule and its interpreter rejects overlapping operands.

At a concatenation level all disjoint nodes and the two sectors run in
parallel. Decoded outputs feed the next level. With $L$ identical levels the
service reserves $L$ times the larger single-node depth. It includes
$1+n+\cdots+n^{L-1}$ nodes per sector. The two final bits can be recorded
at this point. Conditional transversal pulses additionally require each bit
at all $n^L$ output coordinates. Disjoint binary doubling trees take
$\lceil\log_2(n^L)\rceil$ further ticks to deliver both sets of copies in
parallel. The physical X and Z pulses follow and have separate costs.

## Example and resource boundary

At $m=9$, high degree 6 and two levels, the words have 45 and 465 syndrome
bits. The larger node takes 961 ticks. Both levels take 1,922 ticks, and
broadcast adds 18, for **1,940 classical ticks before physical feedback**.
The larger table has $2^{465}$ bits even for a single node. This construction
establishes a finite latency in the stated parallel hardware model. Its
offline synthesis and storage would dominate a practical controller.

The receipt includes classical gate and bit upper bounds. Each gate can
allocate an output and at most two private fixed inputs. The storage upper
also charges measured inputs and a separate table at every node. It keeps
all temporary bits through the end, so memory reuse can reduce this count.
`ticks` and `readout_ticks` cover computing the two output signs.
`broadcast_ticks` and `ticks_with_broadcast` expose the cost at the physical
feedback boundary. The broadcast gate count uses two trees ending with exactly
$n^L$ copies each.

These are online classical costs. The caller must schedule a noisy idle on
every frame-live quantum site during the declared service, and charge later
conditional pulses when applied. The symbolic receipt does not materialize
giant tables or model classical wiring delay, fabrication, offline synthesis
time, or faults in the controller.

## Finite replay

`readout_circuit(m,degree,max_gates)` explicitly instantiates the table and
binary gates of a small node within a supplied gate budget. `run_readout`
executes its schedule with disjointness checks. From the project root run

```sh
PYTHONPATH=tools python3 -m unittest ftqc_experimental.decoders.test_carry_readout
```

The tests compare every word through $m=3$ to an independent nearest-codeword
search using a recursive construction of the full Reed–Muller words. They
recover majority vote at degree zero and raw parity at the opposite endpoint.
Bypassing the correction changes 112 of 128 Steane outputs. An illegal
simultaneous fanout and a deleted copy both fail the gate interpreter.
