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
PYTHONPATH=tools python3 -B -m ftqc_compose.reverse_shared_audit --verify
PYTHONPATH=tools python3 -B -m unittest ftqc_compose.test_reverse_shared_audit
~~~
