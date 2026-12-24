# A clean constant adder and the limits of a two-carry RM implementation

For any known $N$-bit constant $a$, `constant_adder(N,a)` emits a reversible
KickMix circuit for $|x\rangle|0\rangle\mapsto
|(x+a)\bmod 2^N\rangle|0\rangle$. Its public register is the little-endian
$N$-qubit register `x`. The circuit uses only logical X, CX and CCX gates.
The workload study counts these gates and checks which carry interfaces fit a
uniform-length punctured Reed–Muller placement. Its width range is 4 through
512 inclusive.

## Arithmetic and scratch restoration for every addend

Let $c_i$ be the carry into bit $i$, starting with $c_0=0$. Write $z_i$ for
the output bit. For $a_i=0$, generate $c_{i+1}=x_i c_i$. For $a_i=1$,
generate $c_{i+1}=x_i\lor c_i$. In both cases set
$z_i=x_i\oplus a_i\oplus c_i$. The compiler writes the carry into a fresh
zero target by toggling it with this Boolean function. The OR macro uses one
CCX with both controls complemented and an X on the target. It restores the
controls. On arbitrary incoming target $t$ the macro yields $t\oplus c_{i+1}$.

When $a=0$ the circuit is empty. Otherwise let $h$ be the position of its
least-significant set bit. The first $h$ data bits remain unchanged,
the carry into bit $h$ is zero, and $c_{h+1}=x_h$. The compiler uses $x_h$
itself whenever this carry is needed, until it flips $x_h$ to produce its
sum. For an odd addend, in particular, $c_1$ aliases $x_0$. The last carry
needed is $c_{N-1}$ into the most-significant sum bit. The circuit omits
overflow. When $h=N-1$, only a single X remains.

The forward sweep constructs $c_{h+2},\ldots,c_{N-1}$ in that order. The
descending sweep first writes the most-significant sum. At each lower
position $i$, it undoes the macro that wrote $c_{i+1}$, then turns $x_i$
into $z_i$. The undo sees the original $x_i$ and $c_i$, since lower sums
are still pending and higher gates restored their controls. It therefore
returns the scratch target to zero. The descending order proves this at
every position, including the last use of the alias $x_h$.

The checker's independent arithmetic identity is the integer conservation law

$$
x_i+a_i+c_i=z_i+2c_{i+1}.
$$

It applies the emitted local carry, inverse-carry and sum instructions for
both values of each of $x_i,a_i,c_i,t$, checks the restored controls and
target, and compares the observed outputs to this identity. Multiply by
$2^i$ and sum over $i$. Internal carries cancel. The hypothetical final
carry has coefficient $2^N$ and vanishes modulo $2^N$. The first-set-bit
classes have sizes $2^{N-h-1}$ and the identity circuit covers the remaining
addend. This proves the logical action for all $2^N$ classical addends. The
circuit is a phase-free permutation and the scratch state factors out on
each basis input. Linearity then gives the claimed action for quantum data
entangled with a reference.

## Logical gate counts

For nonzero $a$, let $L=\max(0,N-h-2)$ and let $J$ count its set bits in
positions $h+1$ through $N-2$. This compiler uses $L$ CCXs forward, $L$
CCXs backward, $N-h-1$ sum CXs, and $\mathrm{popcount}(a)+10J$ X gates.
Each OR uses four Xs on the controls and one on the target, once in each
direction. All $L$ carry scratch qubits are live at the turnaround. These
counts describe the emitted schedule before gate simplification.

All maxima occur simultaneously at $a=2^N-1$. The study compares the
resulting formulas to the emitted KickMix instruction count. At width 512 it
counts 510 forward CCXs, 510 inverse CCXs, 511 CXs, 5,612 Xs, and 510 clean
logical scratch qubits. Gate counts are in logical units.

## Which carry interfaces fit the RM seed?

Take the specific odd addend $a=1$. Put each data bit in a degree-$r$ block
and use the same $m$ and binary coordinate order for every block. A direct
uniform ripple here means that each next carry uses a fresh degree-$r$ data
operand and the unchanged encoded output of the preceding carry, with
coordinatewise CCX and no code conversion. A register's degree is its allowed
polynomial degree, including the randomness in encoded basis states.

The existing [logical CCX criterion](../../ftqc_codes/CARRY_RM.md) requires
$w\ge u+v$ for control degrees $u,v$ and target degree $w$. Starting with
the degree-$r$ alias $c_1$, induction gives $\deg C_i\ge i r$.
Equality is achievable for every forward carry by assigning exactly those
degrees. For $a=1$ these are ANDs. For a set higher addend bit the complemented
AND construction additionally uses transversal all-ones logical Xs. All
degrees must be strictly below $m$. The exact minimum for direct forward
placement of the worst-case ripple therefore satisfies

$$
m_{\min}=(N-1)r+1,\qquad n_{\min}=2^{(N-1)r+1}-1
$$

per block. At this minimum the last block has $d_X=1$. To retain distance
at least $2^{r+1}-1$ in every block one needs $m\ge Nr+1$, from
$d_X=2^{m-\deg C_i}-1$ at the last carry and
$d_Z=2^{\deg C_i+1}-1$ at the first. Thus width 512 at $r=1$ requires
at least $2^{512}-1$ coordinates per block for the forward placement, or
$2^{513}-1$ for distance three. These bounds apply to the specified ripple
and uniform coordinatewise architecture.

The first two forward CCXs of $a=1$ act on
$(x_0,x_1,c_2,x_2,c_3)$ with degrees $(r,r,2r,r,3r)$.
The workload checks the emitted prefix on all 32 five-port basis words,
including occupied carry targets. For a longer word, the next CCX needs
control degrees $3r,r$ and a target of degree at least $4r$.
A second copy of the original two-stage seed expects an incoming carry of
degree $r$. Directly connecting its first input to the degree-$3r$ output
changes the required encoded interface.

The sums present a separate issue even at width four. Coordinatewise CX
from degree $u$ to degree $v$ adds the control polynomial to the target.
The coset-bijection proof gives a logical CX for $u\le v$. At $u>v$, a
vanishing-constant control monomial of degree $v+1$ sends a zero target
representative outside its intended zero coset. The wire for $z_2$ already
requires CX from the degree-$2r$ carry into degree-$r$ data. The
most-significant sum uses the highest-degree carry. Choosing a sufficiently
large $m$ allows the forward and inverse CCXs on their original triples,
but leaves this sum obstruction in place. Alternative encodings, sum gadgets
or code conversions would need their own implementations and costs.

The companion five-rail study can supply a physical fault bound for its
particular two-forward-carry tape, inputs, physical parameters, and terminal
recovery. Connecting the $a=1$ arithmetic prefix to that tape identifies
the workload segment it covers. A full hardware-level adder would additionally
need the sum interfaces, encoded scratch preparation and cleanup, recovery
boundaries, and fault accounting on the combined schedule. The workload
result therefore sets `full_clean_adder_certified` to `false`.

## Replay

Call `ftqc_experimental.uncompute.carry_workload.workload_result` with the JSON-style
mapping below. Coordinates are reported exactly as a power of two minus one.
For exponents up to 4,096 the report also includes the integer value.

```json
{"kind":"carry-workload","width":512,"base_degree":1,"m":5}
```

The existing `blocks.adder` retains an overflow output and uses measured carry
erasure. This study reuses the KickMix logical circuit representation and its
independent bit-packed simulator for an in-place adder with coherent inverse
gates. Run its regression checks from the repository root.

```sh
PYTHONPATH=tools python3 -m unittest ftqc_experimental.uncompute.test_carry_workload
```

The tests exhaust every $(x,a)$ for widths 4, 5 and 6, check wraparound and
long carries at width 512, and detect a deleted inverse CCX or missing sum X.
