# Fourier addition with a logical error budget

For $1\le N\le512$ and $1\le b\le N$, `fourier-add` bounds the coherent
approximation error for in-place addition of every known $N$-bit constant.
The register may be entangled with an arbitrary reference. All bounds in the
receipt are rational and its pass condition is strict. The circuit has no
arithmetic scratch. At $N=512$ and $b=45$, the combined truncation and rounding
upper bound is below $9.717\times10^{-11}$.

## Gate sequence

With $M=2^N$, use the positive Fourier transform
$F|x\rangle=M^{-1/2}\sum_y\exp(2\pi ixy/M)|y\rangle$. The exact
diagonal $D_a|y\rangle=\exp(2\pi iay/M)|y\rangle$ gives
$F^\dagger D_aF|x\rangle=|(x+a)\bmod M\rangle$. The rotated circuit
uses the following two approximations.

* In both transforms keep each controlled phase of angle $2\pi/2^j$ for
  $2\le j\le b$. The inverse is the reversed gate list with negated phases.
* Combine the known middle rotations into one per Fourier digit, then round
  each to the nearest multiple of $2^{-b}$ turns. Ties round upward,
  including a possible wrap to the identity.

The usual reversal networks cancel when the middle angles move to the reversed
wires. Numbering wires from the least significant, wire $h$ gets angle
$2\pi a/2^{h+1}$ before rounding modulo a turn. The circuit exits in its
original wire order. The generator `fourier_gates(N,b,a)` yields H, CP and P
instructions with signed integer phase units of $1/M$ turn.

## Half-diamond bound

Removing a P or CP of angle $2\pi t$, or shifting its angle by $2\pi t$,
changes its channel by half-diamond distance $|\sin(\pi t)|$ for
$|t|\le1/2$. The two unitary eigenphases differ by $2\pi t$ and the
closest point in their convex hull to the origin has modulus
$|\cos(\pi t)|$. A telescoping sum bounds the composed channel by the
sum of these individual distances, each at most $\pi|t|$. This argument
also applies to inputs entangled with the reference.

Put $L=N-b$. For either transform there are $N-j+1$ occurrences of the
omitted denominator $2^j$. Their turns sum to

$$
T_F=\sum_{j=b+1}^N (N-j+1)2^{-j}
=2^{-b}(L-1+2^{-L}).
$$

For middle digit $j=b+k$, the absolute error in turns is $2^{-b}d_k$,
where $d_k=\operatorname{dist}(a/2^k,\mathbb Z)$ and $d_0=0$. Every
lower digit is exact. One more binary place gives either $d_k/2$ or
$(1-d_k)/2$ as the next distance. To find the largest sum of $L$ distances,
let $V_t(d)$ be the largest sum of the next $t$ distances starting from
$d$. Begin with $V_0=0$. If $V_{t-1}$ is affine with slope in $[-1/2,0]$,
then $d'+V_{t-1}(d')$ increases with $d'$. The larger next distance
$(1-d)/2$ therefore maximizes the sum, and the resulting $V_t$ is again
affine with slope in $[-1/2,0]$. Induction yields the maximizing recurrence
$d_k=(1-d_{k-1})/2$. The addend whose low bits are $1,0,1,0,\ldots$
realizes it at every digit. Solving and summing this recurrence gives

$$
T_D=2^{-b}\max_a\sum_{k=1}^{L}d_k
=2^{-b}\left(\frac L3+\frac{1-(-1/2)^L}{9}\right).
$$

A uniform rational upper bound is $\min(1,(22/7)(2T_F+T_D))$, using
$\pi<22/7$. At $b=N$ the circuit is exact and the bound equals zero.
`target_achieved` compares the combined upper bound with the target using
strict inequality. A failed upper-bound comparison can leave the cutoff
undecided.

For a concrete *lower* witness when $b<N$, set $a=1$ and $x=0$. Just
before the inverse transform, the actual state and the forward truncated
transform of the ideal output $|1\rangle$ are product states. Both assign
the exact phases to digits $j\le b$. On digit $b+1$ the middle rotation
rounds a half step up to $2^{-b}$ turns, whereas the corresponding phase in
the truncated transform of $|1\rangle$ is zero. All higher digits have
zero phase in both states. The output trace distance is therefore
$\sin(\pi/2^b)$. The receipt reports a rational lower bound from
$\sin t\ge 2t/\pi$ on $[0,\pi/2]$ and
$\sin t\ge t(1-t^2/6)$ with $333/106<\pi<22/7$.

An earlier width screen (`ANALYSIS-classical-quantum-adder/fourier/widths.py`
in a separate quantum-arithmetic research project, not part of BootLoops)
keeps the middle diagonal exact. Its two-transform upper bound is the
$2(22/7)T_F$ term above. Its lower witness uses that exact diagonal. Here
the different tie rule and phase approximation require the product-state
witness just derived.

## Counts and 512-bit results

Both transforms together contain $(b-1)(2N-b)$ controlled phases and $2N$
Hadamards. There are at most $N$ nonidentity middle phases. The alternating
addend realizing $T_D$ also attains that count. Each of its unrounded
fractional phases lies between one quarter and three quarters of a turn,
with the upper endpoint excluded, so each survives rounding even at $b=1$.
The table counts a CP as one logical controlled rotation and P as a single
logical phase. Decimal upper bounds round upward and positive margins round
downward.

| Cutoff at $N=512$ | CP | Maximum P | H | Combined upper | Remaining margin below $10^{-10}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 44 | 42,140 | 512 | 1,024 | $1.9475\times10^{-10}$ | 0 |
| 45 | 43,076 | 512 | 1,024 | $9.7167\times10^{-11}$ | $2.8338\times10^{-12}$ |
| 46 | 44,010 | 512 | 1,024 | $4.8479\times10^{-11}$ | $5.1521\times10^{-11}$ |
| 512 | 261,632 | 512 | 1,024 | 0 | $10^{-10}$ |

The margin is available collectively for rotation synthesis, encoded-gate and
storage faults, routing, recovery and other scheduled physical services. At a
strict total target their combined upper bound must be *less* than that margin.
The receipt certifies only the logical coherent term and rejects additional
input fields, including unsupported physical error rates.

## Replay

Use `ftqc_uncompute.fourier_add.fourier_result` with a study of the form

```json
{"kind":"fourier-add","width":512,"cutoff":45,"target":"1e-10"}
```

From the BootLoops root run

```sh
PYTHONPATH=tools python3 -m unittest ftqc_uncompute.test_fourier_add
```

The tests use the toolkit's exact eighth-root ring to compare every signed
translation column at widths one, two and three against integer modular
addition. Dropping phases or adding a relative sign changes the expected
columns. For widths through six they enumerate every classical addend and
check the rounding grid, tie rule and worst sum of deviations. Literal gate
counts and independent omitted-angle sums also run at width 512.
