# Hadamard consumers on two installed surface-code tapes

The physical patch T instrument followed immediately by a Hadamard has
half-diamond error below **$3.927\times10^{-13}$** after seven levels of
Reed–Muller protection. It uses **3,075,468,750 physical sites for 35
ticks**. The distance-25 joined CNOT followed by a Hadamard on its target
uses **3,749 sites for 1,514 ticks** with half-diamond error below
**$2.949\times10^{-12}$**. In each case the Hadamard produces a named dual
CSS output encoding. The T implementation starts in the nested
RM-over-surface encoding and the CNOT starts on ordinary rotated patches.
Both guarantees put the ideal decoder after the Hadamard. The input
instruments are documented in the research checkout under
`ANALYSIS-classical-quantum-adder/surface/RAW_T.md` and `JOINED.md`.
[Exact receipt](examples/cuccaro-clifford-join.receipt.json)

### T followed by H

Append one parallel one-site H tick on all nine survivors of each
34-tick raw T instrument. All measurements, noisy feedback, and physical
residuals of that instrument reach the new tick. Conjugation by H carries
an added X fault back to a Z and vice versa. A Y changes only its scalar
sign. Thus each new location gives three explicit endpoint displacements
for the joint raw-T decoder. The fixed terminal decoder on the dual code
can conjugate the output back by H, use the original decoder and apply
the ideal logical H. These three mathematical operations describe one
terminal map. The experiment contains no physical recovery between T and H.

Freeze the original table that predicts the two logical Pauli signs and
the majority error from the actual branch, measured magic checks, and
terminal syndrome. The original single-mode responses match an adjoint
propagation. Add the nine new location groups and rerun the single-site
and site-pair enumeration. There are 77 malignant singleton sites among
491, a further 65,526 malignant pairs avoiding those sites, and
11,740,764 triples of the remaining sites. Independence of the location
indicators gives the bound

$$
77p+65{,}526p^2+11{,}740{,}764p^3=0.008367000764
$$

at $p=10^{-4}$, uniformly over the allowed Pauli labels. A good outer
node corrects any one bad child. Its children have disjoint indicator
sets. Applying the fifteen-child binomial tail recursively with upward
rounding gives the stated seven-level result. The elementary leaf uses
the complex conjugate raw circuit, with T-dagger and conditional
S-dagger, because an odd number of RM15 encodings reverses the
transversal T sign. Complex conjugation preserves the indicator cover
and Pauli labels up to scalar signs. Each of the $15^7$ leaves occupies
540 qubit-ticks, giving 92,264,062,500 occupied qubit-ticks in total.

On any one-logical-qubit CSS block with X stabilizer space $C$, the binary
Walsh transform of a basis-state coset is supported on $C^\perp$. Label
the dual block's logical X by the old Z support and its logical Z by the
old X support. The signs on its two cosets are then the two entries of
the corresponding logical H column. The checker sums the signed
integer amplitudes in both columns at every physical output word of the
nine-qubit and 15-qubit codes. This proves the dual encoding and the
logical H on each concatenation layer, including relative phase.

### CNOT followed by target H

The last tick of the surgery CNOT reads the mediator in Z while all
control and target data wires idle. Exchange the target idles for
physical one-qubit Hadamards. The suffix acts independently of those
measurement results. Conjugate the bilateral target frame by H and swap
the target logical X and Z sign names for the dual CSS output. Every
post-H physical Pauli maps bijectively to an allowed Pauli at the same
location of the original tape. Faults before the final tick, local
indicator sets, and controller reservations remain as in the CNOT proof.
This establishes the identical four-sign union bound. The new receipt
rebuilds both installed tape geometries from their generators, matches
them to the original geometry hashes, checks the changed final locations
on the actual tapes, and records the new tape hashes. Each logical
boundary uses its own specified installation.

### Returning one dual Reed–Muller block to its original code

There is an exact six-measurement conversion at the logical-symbol
level. Write $C$ for the four-dimensional simplex X stabilizer space,
$\ell$ for the all-ones word, and $D=(C+\langle\ell\rangle)^\perp$ for
the ten-dimensional original Z stabilizer space. A dual basis state
is uniform on $D+b\ell$. An ordinary one is uniform on $C+b\ell$.
Measure six commuting Z checks whose supports form a basis of $D/C$.
The following supports use sites 1 through 15.

$$
\{2,3,4,5\},\quad \{1,3,4,6\},\quad \{1,2,4,7\},\quad
\{2,3,8,9\},\quad \{1,3,8,10\},\quad \{1,5,8,12\}.
$$

Every check has even weight, so its outcome is insensitive to $b$.
Each outcome string $s$ identifies one coset $u_s+C$ inside $D$.
Apply $X^{u_s}$ to move the measured branch to $C+b\ell$. All input
amplitudes have the same positive normalization. Every corrected branch
has Kraus operator $I/8$ in the two named logical bases and probability
$1/64$, including on a register entangled with a reference. In particular,
simply projecting onto the original codespace succeeds only with
probability $1/64$ even at zero noise. The receipt contains all 64
corrections and verifies both basis columns in each branch. Removing
the correction for syndrome one leaves a detectable nonzero syndrome.

Each of these six parities acts on four *encoded* child symbols of an
outer RM node. Implementing the conversion between actual physical gates
still requires cold protected meters, grid routing, real syndrome outcomes,
data storage and an accepted downstream residual. The two certified joined
channels end on explicitly identified dual blocks. They establish individual
gate sequences for a Cuccaro decomposition and leave the additional
non-Clifford and two-block handoffs of a full Toffoli open.

A [first physical gauge pivot](CUCCARO_GAUGE.md) continues the T and H sequence on one innermost node. Its receipt includes all previous faults and the other nodes’ waits.

The optional full client replay uses the
`RESEARCH-fault-tolerant-quantum-arithmetic-2026` checkout. The source
reference is commit `80e353bee18a3b5b921fa6406bf22d89797d387a`. The
verifier checks all eleven required Python and JSON files against their
Git blob IDs before it imports any research module. A research checkout
with the same files at a different revision also works. The installed
BootLoops checkout supplies the FTQC packages. From the BootLoops root
run the following command, replacing the final path with the research
checkout's location.

~~~sh
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.cuccaro_clifford_join --verify tools/ftqc_experimental/compose/examples/cuccaro-clifford-join.receipt.json --research-root /path/to/RESEARCH-fault-tolerant-quantum-arithmetic-2026
~~~
