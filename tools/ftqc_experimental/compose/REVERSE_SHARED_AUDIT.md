# The logical state after reversing the first carry

Use this audit when a reverse Toffoli follows a carry-to-sum CNOT with unequal graded encodings. It answers whether the six physical wire operations preserve coherence on the six logical outputs. The numerical test enumerates finite noiseless columns. Physical location errors require the separate joined-circuit analysis.

## A fixed output gauge correction

Write each input word as a scalar constant times the all-ones word plus a zero-constant evaluation word. Addition is XOR, multiplication is coordinatewise AND. The six operations on words give

$$
(A,B,C,D+C+AB,E,F+E+(C+AB)D).
$$

This follows directly by computing the two carries, writing the top sum, reversing the second carry, writing the next sum and reversing the first carry. Ancillary active checks act as the identity on the noiseless coordinate codespace. At each layer, products of the control grades fit the first carry grade and products of this grade with D fit the top grade, all below the number of variables. XOR of the punctured evaluations returns the logical constant of any such polynomial. Interior full monomials are excluded, and the XOR of the evaluations on the entire cube vanishes. Recursive constant extraction gives the same rule through concatenated layers. The product and sum inclusions used here follow inductively by evaluating on each child, extracting its constant, then applying the grade rules at the parent.

Let the A and B logical values be $a,b$, their zero-constant parts $u,v$, and the C and D zero-constant parts $w,t$. Subtract the extracted logical output constant from each of the six output words. The fourth residual word is

$$
t+w+uv+a v+b u .
$$

The following reversible permutation of the joint output residuals leaves every logical label fixed. Add $av+bu$ to the fourth residual conditioned on the recovered A and B labels and residuals. Control words A and B stay in the output, so this is a single fixed coherent XOR and is its own inverse. No record of the logical bits may be copied to a discarded classical register. The fourth residual becomes $t+w+uv$. For each choice of the first five input words, the original F gauge is uniform on its zero space. Its translation by the residual of $E+(C+AB)D$ lies in that space and leaves the uniform superposition invariant. The resulting joint residual has precisely the same positive amplitudes as the all-logical-zero column, for every input column. Thus the logical state factors from a common pure gauge even for inputs with an arbitrary reference. This explicitly specifies the output encoding independently of a decoder that simply inverts the intended addition.

If the D zero space contains both control zero spaces, the independent uniform sum over $t$ absorbs $av+bu$ and the separate local constant extractions themselves give this factorization. In all other cases the coherent joint correction above still exists at a mathematical endpoint. A physical next stage consumes the uncorrected words unless that correction is actually implemented. The next conventional reverse sum adds A into B. After this sum one can use the two output logical bits and their residuals to recover the control information reversibly by XOR. This establishes the ideal output convention only. Its fault locations and fault propagation have to enter an extended interval bound.

## What goes wrong if the correction is omitted

Take all logical input bits zero apart from B in a superposition. Let $U,L$ be the A and D zero spaces. Conditional on B=1 the fourth residual is shifted by $u$. For a fixed A residual $u$, the two uniform fourth residuals overlap exactly if $u$ belongs to $L$. The F uniform sum is unchanged, and the other wires are the same. The coherence after local extraction and trace of the gauges is therefore multiplied by $|U\cap L|/|U|$. For a plus input the trace distance from the intended pure output is half of one minus this ratio. A single missing dimension in D gives at least $1/4$ error for this decoder even with ideal physical gates.

The independent finite check uses seven punctured positions. Both control words may have a varying coefficient, and their product contributes a quadratic. It evaluates all 64 logical inputs against an independent Boolean output formula. It then compares their complete quantum columns, represented by equal positive coefficients on distinct computational terms. The target gauge support is the same zero column for every logical input. The compatible example covers 524,288 terms. Removing one generator from the fourth wire gives another 262,144 terms and exact overlap $1/2$ before the joint correction. The tests also omit the physical reverse Toffoli and omit the mixed gauge correction to ensure the audit detects both defects.

~~~sh
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.reverse_shared_audit --verify
PYTHONPATH=tools python3 -B -m unittest ftqc_experimental.compose.test_reverse_shared_audit
~~~

## A top register with smaller input grade

The 33- and 36-tick [reverse circuits](PROTECTED_REVERSE.md) allow the top register F to have input grade below the transient product grade. A joint output gauge correction can give the exact ideal isometry in this case as well. First extract all six logical constants by local parity. Each intermediate polynomial degree is below the number of variables at its layer, as required by the checker. If the last reverse CNOT adds A into B, undo that XOR on the two extracted labels and on their two residuals **for the calculation of the gauge correction**. Keep all six actual output labels. The A, B, C and E residuals $u,v,w,j$ are now known coherently. From the final D label obtain its initial logical value $d$ by adding $Q=c+ab$. Write $R_D,R_F$ for the two remaining output residuals and set

$$
W=w+uv+av+bu,\qquad t=R_D+W,\qquad k=R_F+j+Qt+dW+Wt.
$$

Here $W$ is the gauge part of the first forward carry. The six recovered residuals $(u,v,w,t,j,k)$ are precisely the six independent *initial* residual words, as follows by expanding the physical coordinate operations. This triangular permutation of residuals leaves all extracted logical output bits fixed and is injective on their joint support. Its reversible extension provides a coherent output isometry even when the input F zero space is too small to absorb the product $Wt$. The stronger factorization requirement of discarding residuals immediately after the local parity extractions can fail for these grades. Two additional seven-position examples put F in degree zero and audit all 64 columns of both the six- and seven-gate circuits. Dropping the $Wt$ correction fails the planted test.

## Independent physical fault calculation

The noise audit takes the literal gate tape and input grades as its specification. It conjugates every single-location Pauli label backwards through the entire executed unitary suffix. The independent Walsh expansion uses integer coefficients with a common denominator of eight at each CCZ. Contributions to the same Pauli label interfere, including the sign of a Y conjugated by a Hadamard. The circuit simplifications in the production checker are unnecessary in this replay. Before the cut the audit visits the ordered extraction operations with the physical output-to-meter wiring on the widened grid. It rebuilds the minimum-weight leaf decoder, the three location counts in each of the twelve sectors, and then the outer bound. At low quadratic degree it counts alternating forms by adding one row at a time. At low dual degree it uses a direct binomial MacWilliams sum. The unrestricted shells use the minimum-flat count. Finally it enumerates all 512 marked idle masks of a held patch and sums both sectors of all 1,019 held registers. All final probabilities use exact rational arithmetic.

Both full-bank fractions and all 72 singleton, pair and triple counts across the two schedules match the production receipts. Applying the same 33-tick screen at the *previous* 26-tick circuit's six archived grades instead saturates at one in four sectors (A phase, B phase, D phase and F bit). This leaves the original grades unresolved.

~~~sh
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.reverse_shared_noise_audit --verify tools/ftqc_experimental/compose/examples/protected-reverse-six.receipt.json
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.reverse_shared_noise_audit --sum --verify tools/ftqc_experimental/compose/examples/protected-reverse-seven.receipt.json
PYTHONPATH=tools python3 -B -m unittest ftqc_experimental.compose.test_reverse_shared_noise_audit
~~~
