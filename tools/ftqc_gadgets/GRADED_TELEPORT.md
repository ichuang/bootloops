# Bell transfer from a higher to a lower polynomial degree

`ftqc_gadgets.graded_teleport.teleport_result` evaluates a physically scheduled online transfer from the punctured Reed–Muller block of degree $s$ to one of degree $r<s$ on the same evaluation points. At every concatenation level the high degree is $s$ and the low degree is $r$. Incoming quantum data may be entangled with other registers and an external reference. The fresh supply must provide an ideally encoded low-degree $|+\rangle$ and high-degree $|0\rangle$ at the start of the first tick. The reported probability, time, and space cover the online transfer under that supply assumption. An upstream preparation circuit and its protected delivery require a separate certification and ledger.

## Encoded action and layout

Write $V_d$ for the punctured evaluation code of Boolean polynomials of order at most $d$, and $B_d$ for the subspace with zero constant. The degree-$d$ encoding of $j$ is the uniform superposition over the evaluations with constant $j$. Bitwise CNOT from a degree-$r$ control to a degree-$s$ target is an encoded CNOT. For each fixed control word, XORing it into the target permutes the target coset onto the one with the required logical sum, since $V_r\subseteq V_s$ and $B_r\subseteq B_s$. Applied to the two fresh codewords it produces the Bell pair between the low and high grades. The next CNOT has two high-degree operands. Both facts extend by induction through equal-depth concatenation.

Each coordinate owns an isolated line of three sites, ordered from left to right as low output, fresh high, old high. All coordinate lines can run concurrently in a rectangular square-grid array. The old block and both fresh blocks must already occupy these triples.

| Tick | Site operations | Fault locations per coordinate |
|---|---|---:|
| 1 | CX from low to fresh high, idle on old high | 2 |
| 2 | CX from old high to fresh high, idle on low | 2 |
| 3 | Destructive X readout of old high, destructive Z readout of fresh high, idle on low | 3 |
| Next $w$ ticks | Idle on each surviving low site during the declared frame service | $w$ |
| Optional final 2 ticks | Conditional X on every surviving site, then conditional Z. Each disabled gate is a noisy idle | 2 |

Let $a$ be the decoded X readout on the old block and $b$ the decoded Z readout on the fresh high block. For a logical input $|j\rangle$, the first two ticks give $\sum_{t=0}^1|t,t\oplus j,j\rangle/\sqrt2$. Projection gives $(-1)^{aj}|j\oplus b\rangle/2$. All four Kraus operators are $X^b Z^a/2$, with input-independent probability $1/4$. The circuit checks both columns of each signed branch. The low logical X and Z both have all-sites representatives, recursively through all levels. With `apply_frame=true`, a physical $X^b$ followed by $Z^a$ removes the branch operator. With `apply_frame=false`, the gadget delivers those Pauli-frame bits. A subsequent nonlinear stage must consume the specified frame.

## From faulty readouts to a decoded bound

The physical indicators are independent, each with probability at most $p$. A faulty two-site gate can apply any joint Pauli on its sites. Readouts can flip. The proof permits arbitrarily correlated Pauli labels. On this Clifford circuit, propagate a local Pauli X or Z from each location through all subsequent CX gates. An X on a control is copied into the target. A Z on a target is copied into the control. A Z on the X meter's data site or an X on the Z meter's data site flips its readout. The last two columns of a binary Pauli add under multiplication, so the union of the single-generator source sets includes all multiple faults.

The surviving low block receives both its X and Z support only from the first CX, the second-tick low idle, the readout-tick low idle, and its later physical operations. Each high readout has four possible online sources: the first CX and its old-block idle, the second CX, and the relevant meter. In particular a Z on the fresh high target after Bell preparation flips the *old* high X reading via the second CX. It remains a single marked coordinate. Old-input X marks can additionally flip the fresh high Z reading, and old-input Z marks can flip the old high X reading. No old-input error propagates into the physical low output before any classical frame correction.

Given raw incoming mark probabilities $u_X,u_Z$, respectively, the two readout rates are bounded by $1-(1-u_X)(1-p)^4$ and $1-(1-u_Z)(1-p)^4$. These optional inputs require, in each sector, stochastic domination by independent marks across coordinates and independence of their dominating sets from the fresh tape indicators. The two input sectors may be correlated. Their zero defaults denote clean input. At $w$ service ticks the raw low rate is $1-(1-p)^{3+w+2f}$, where $f$ is one for a physical frame correction.

A fault-free transversal destructive readout of a high block in Z yields a word in $V_s$ with the measured logical constant. X readout gives a word in $V_{m-s-1}$, by binary Fourier duality of the CSS cosets. To reconstruct each bit, use the syndrome of the measured word, choose a minimum-weight correction in its sector, and take the parity of the corrected word (all nontrivial cosets here have odd punctured weight). Recursively decode each child bit before decoding the parent. Apply the [minimum-weight support enclosure](../ftqc_decoders/CARRY_BOUND.md) to the two readout sectors and the matching two sectors on the low output. On the low output the raw support set is shared, and the sector of larger degree contains all witnesses in the smaller one. This holds recursively because enlarging the input marked set and the logical word family can only enlarge the marked-child event. Every good sector corrects the whole Pauli span, also in superpositions of errors left by a previous nonlinear carry.

`wrong_frame_upper` bounds either wrong Bell sign. `output_cell_upper` bounds the remaining physical low-coordinate marks from the stated online sources. For a further physical consumer, charge the wrong-frame event once and propagate these raw output marks unconditionally. Conditioning on a successful sign decode can correlate locations. `upper` additionally includes external ideal recovery of the low block and bounds half the diamond distance to identity transfer, with the frame convention above. It can be used directly at an external decoded boundary. The remaining data registers of a larger machine need separate idle charges. At 24 significant digits the evaluator rounds upward after each recursive level. Positive rates below $10^{-48}$ are conservatively raised to $10^{-48}$ to bound integer sizes.

## Replay and limits

From the BootLoops root run `PYTHONPATH=tools python3 -m unittest ftqc_gadgets.test_graded_teleport`. One control enumerates all 64 pairs of raw physical measurement words on the full nine-qubit $m=2,r=0,s=1$ encoding and both input columns, with independent switches for an incoming X and a Z on the auxiliary after the first CX. It checks the relative phase between logical columns. A reversed Bell-preparation CX fails the branch checker. Timing and source-set controls also exercise the charged physical-frame option.

```python
from ftqc_gadgets.graded_teleport import teleport_result
result = teleport_result(dict(kind="graded-teleport", m=9, low_degree=2,
                              high_degree=6, levels=2, physical_p="1/10000"))
```

For this frame-output example, the three online ticks occupy 783,363 sites at peak and include 1,827,847 fault locations. The conditional external decoded bound is $8.044\times10^{-18}$ rounded upward. The standalone evaluator accepts $0\le r<s<m\le9$, one through eight identical concatenation levels, and zero through $2^{63}-1$ service ticks. For source lists longer than 4,096 locations, repeated squaring rounds the clean probability down at 56 decimal places before taking its complement. This requires at most 64 squarings. Its input convention is an exact probability string, integer or fraction. `service_ticks` is an assumed duration of a reliable classical decoder and optional frame distribution. At zero the pending record accompanies the quantum output. No latency proof for a large minimum-weight decoding circuit is supplied. The adjacent staged Steane/RM15 conversion relies on particular gauge checks and ideal cat and seed services. The generic purification-tree machinery needs an instantiated factory and acceptance/latency proof for these particular ancillary blocks before it can close the cold relay.
