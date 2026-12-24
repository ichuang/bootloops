# A fixed phase recovery for a measured additive share

Let $M=2^n$. Encode an arbitrary state of a word with two modular shares using
$$
V|x\rangle=M^{-1/2}\sum_{r\in\mathbb Z_M}|r,x-r\rangle .
$$
Each row can have its own inner encoding. The following argument starts and ends on the row logical systems. No comparison between this layout and the separate-patch Cuccaro data layout follows from the identity alone.

Measure the first row in the computational basis and keep its value $r$. Install the classical word $r+a$ in its place for the public addend $a$. For $P_t=|t\rangle\langle t|_1\otimes I$ and logical translation $X_L^a$, the exact physical branch on the encoded input is
$$
(|r+a\rangle\langle r|_1\otimes I)V=P_{r+a}V X_L^a .
$$
On each logical column both sides have coefficient $M^{-1/2}$ on physical word $|r+a,x-r\rangle$. In particular the recorded value is uniform and independent of the input and its reference. Summing over the readout yields dephasing of the first share of the correctly translated codeword.

A fixed recovery restores that **encoded** codeword. Put $X|r\rangle=|r+1\rangle$, $Z|r\rangle=\omega^r|r\rangle$, $\omega=\exp(2\pi i/M)$. Every encoded column has eigenvalue one under $S=X_1 X_2^{-1}$. Its displacement $Z_1^k$ has eigenvalue $\omega^{-k}$. Measure $S$, and on eigenvalue $\omega^{-k}$ apply $Z_1^{-k}$. The expansion $P_t=M^{-1}\sum_k\omega^{-kt} Z_1^k$ makes each resulting branch $\omega^{-k(r+a)} V X_L^a/M$. The phase and norm are independent of $x$, including for a superposition entangled with a reference. The recovery uses its syndrome alone. It produces the shifted encoded word before any optional inverse encoding. In particular no physical decoder input carrying the applied command or the measured share is needed. The same correction restores an arbitrary diagonal disturbance on row one, as also follows from $V^\dagger P_s P_t V=\delta_{st} I/M$.

An encoded physical implementation still has to bound every error that changes the measured or restored classical word, as well as errors in the coherent rows. A shift of the renewed share by a hidden $\delta$ implements logical translation by $\delta$, distinguishable with certainty on a basis input. For independent computational repetitions in one bit, ideal measurement and majority in the computational basis commute with arbitrary diagonal phases. A minority of marked readouts cannot change the recovered bit. Discarding the row erases its internal phases. Preparation, idle opportunities and the subsequent fixed inner decoding need their own location counts. Errors or side information depending on the *unmeasured* logical word require separate protection. If the physical unit undergoes a known-good event with the stated circuit guarantees and its complement has probability $q$, convexity bounds the half-diamond error by $q$.

With three shares, $V|x\rangle=M^{-1}\sum_{r,s}|r,s,x-r-s\rangle$ obeys the same branch identity and has the same stabilizer recovery. The third row stays coherent while the syndrome measurement acts on the first two. Which repetitive and memory blocks occupy the device, and whether they implement the conventional Cuccaro baseline or a distinct share architecture, are separate operational choices. A proof that charges a classical reversible Cuccaro on the measured share certifies that version of the circuit.

The audit enumerates exact powers of $\omega$ on every computational term of every branch, checks the entire recovered support and verifies phase equality across all input columns. The control battery covers moduli 2, 4 and 8 for two and three shares, and detects both a wrong restored word and an omitted syndrome correction.

~~~sh
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.share_channel_audit --modulus 8 --rows 2
PYTHONPATH=tools python3 -B -m unittest ftqc_experimental.compose.test_share_channel_audit
~~~
