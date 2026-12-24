# Three carries across two encoded rail windows

Use `verify_logical_shift(constants, stages)` to verify the coherent logical
operation of a six-section physical tape. The constants are the three
classical addend bits. The verifier reads elementary CX, H, Z and idle
instructions and compares every signed column with binary arithmetic at six
cuts. Its output concerns the ideal action and the wire interface. The noisy
terminal bound also requires a code, fault-cone accounting and recovery.

The original two-stage rail tape kept all five active variables in one
one-hot register. A new data bit must arrive independently of those variables.
Here register A has one excitation among 32 rails and register B has one
excitation among eight other rails. At entry the encoding is a tensor
product of isometries, even when the input data themselves are entangled.
The five-bit label of A is ordinary binary. B holds a borrowed data bit
$h$, the incoming data bit $b$, and a dirty output target $t$. Its fixed
encoding is

$$
|h,b,t\rangle\ \longmapsto\ \frac12\sum_{u,v=0}^1
  (-1)^{hu+tv}|1_{u+2b+4v}\rangle .
$$

The same B encoding is used at exit. It is the one-hot isometry preceded
by Hadamards on the two indicated *logical* inputs. The two groups of rails
are present from the beginning. This input convention assigns the incoming
bit to B before the experiment. Moving data from another encoding into B
would require a separately costed circuit.

## Coherent transfer with a dirty borrower

The first two carry updates act on A, toggling label bit 2 and then bit 4 by
the corresponding majority. Let $d$ be the resulting bit 4. For the third
classical bit $k$ write $L=b\oplus k$ and $e=bk$. Binary majority satisfies
$\operatorname{maj}(s,b,k)=e\oplus Ls$. The four further cuts have these
actions in the decoded basis.

| Cut | Update |
|---|---|
| Before loading the new carry | $t\gets t\oplus Lh$ |
| Load into B | $h\gets h\oplus d$ |
| Third carry within B | $t\gets t\oplus\operatorname{maj}(h,b,k)$ |
| Unload | $h\gets h\oplus d$ |

The complete operation therefore maps the original $t$ to
$t\oplus Lh\oplus e\oplus L(h\oplus d)
=t\oplus\operatorname{maj}(d,b,k)$. It restores the original $h$.
The argument holds on every initial value of $h,b,t$. A zero borrower
physically holds $d$ at the load cut. An unknown borrower holds the
reversibly masked carry and the first update cancels the mask's contribution
to the third result. The only gates of the third carry are on B.

In the Fourier labels of B, multiplying by $(-1)^{du}$ replaces $h$ by
$h\oplus d$. The physical load computes the old $d$ parity from the
occupied A rails with bit 4 set, computes the $u$ parity from the occupied
B rails with low bit set, applies CZ through H–CX–H at their shared boundary,
and uncomputes both parities. A basis held in A alone cannot pre-specify this
phase for an arbitrary B input. The first update on B permutes
$u\gets u\oplus Lv$. The third update makes the same permutation and
multiplies the amplitude by $(-1)^{ev}$. The second load restores the
borrowed port. All relative signs arise from physical elementary gates.
No intermediate ideal decoder or measurement is inserted.

## Verification and workload binding

At each cumulative cut the verifier conjugates the 80 single-rail Pauli
generators through the physical tape. The positive Z images are diagonal
and independent, proving the cut preserves the physical vacuum up to one
common phase. If the images of $X_i,X_j$ are
$(-1)^{s_i}X(x_i)Z(z_i),(-1)^{s_j}X(x_j)Z(z_j)$, the output on an
excitation at $i$ and at $j$ occupies $x_i\oplus x_j$ with amplitude sign
$(-1)^{s_i+s_j+z_i\cdot x_j}$ relative to that vacuum. The checker
inserts the four Fourier amplitudes of each input and compares the
resulting vector, including every relative sign, to the independent
binary arithmetic oracle. Each specified triple is checked on 256
logical inputs at six cuts. Linearity proves channel equality on
arbitrary states with an external reference. The physical circuit and
this checker share the input tape; the oracle reconstructs the arithmetic
from integer majority and does not use the routing generator.

`verify_workload_prefix(width, constants)` also applies the emitted
logical constant-adder instructions on the assigned bits and compares all
256 columns. At width 512, choose any odd addend with the indicated bits
at positions 1, 2 and 3. A concrete representative sets all higher bits
to zero. The port ordering is $x_0,x_1,c_2,x_2,c_3,x_4,x_3,c_4$.
The high data bit $x_4$ is borrowed and restored. The new data bit
$x_3$ and the third carry target are in B independently of the old carry.
The workload binding covers the three forward carries. Sum writes,
reverse cleanup and further shifts require additional physical gates.

From the BootLoops root run

```sh
PYTHONPATH=tools python3 -m unittest ftqc_experimental.uncompute.test_rail_shift
```

The tests include all eight classical triples, a planted phase on an old
rail that preserves every occupation, a missing load and a missing unload.
