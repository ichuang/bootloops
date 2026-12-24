# Translating a protected prime-field digit by permuting its symbols

For an odd prime p, the fixed code below stores one p-dimensional quantum digit in p field symbols. A cyclic permutation of those complete symbols implements every known modular addition exactly. Each symbol uses the ordinary binary representation of its value, with ⌈log₂ p⌉ qubits. The code distance in symbols is (p+1)/2.

The [CRT coset construction](../ftqc_experimental/uncompute/CRT_COSET.md) requires a known translation within each of its coprime factors. Use this code when an odd prime factor needs both a translation by a physical permutation and correction of symbol errors or erasures. The binary [polynomial carry codes](CARRY_RM.md) instead encode a bit by a missing evaluation. This module specifies the digit isometry, the signed logical action of the symbol permutation, and the terminal recovery guarantee. Preparing the code, routing symbols through noisy gates and counting the resulting joint failures belong to the consuming circuit.

## The fixed isometry

Let $r=(p+1)/2$. Number the physical symbol positions by $t\in\mathbb F_p$ in the order $0,1,\ldots,p-1$. For logical basis label $x\in\mathbb F_p$ define

$$
E|x\rangle=p^{-(r-1)/2}\sum_{u_0,\dots,u_{r-2}\in\mathbb F_p}
\left|\left(t^r+xt^{r-1}+\sum_{i=0}^{r-2}u_it^i\right)_{t\in\mathbb F_p}\right\rangle.
$$

Two distinct polynomials occurring here have a nonzero difference of degree at most $r-1<p$. They cannot agree at all p field points. All columns consequently have $p^{r-1}$ distinct words, and columns for distinct digits have disjoint supports. Positive coefficients give normalized, mutually orthogonal columns. The encoding is independent of the addend.

To translate by $a$, send the entire symbol at position $t$ to position $t+s$ modulo p, where $s=-a/r$. Since $2r=1$ in the field, $s=-2a$ there. The receiving position $t$ now holds $f(t-s)$. Its two highest-degree terms are

$$
f(t-s)=t^r+(x-rs)t^{r-1}+\text{terms of degree at most } r-2.
$$

Thus the new label is $x+a$. Substitution by $-s$ is a bijection between the two sets of polynomials, with inverse substitution by $s$. Every output word retains its positive amplitude. The physical permutation acting on the encoding is exactly $E|x+a\rangle$ on every column, with a common phase of one. The same identity holds on arbitrary inputs entangled across digits or with a reference. An implementation using physical SWAPs must permute all binary bit planes of a symbol in the same direction.

## Distances and mixed errors

An X-type field Pauli adds a vector independently at each position. For it to preserve the code while changing the logical label, that vector must be evaluations of a polynomial of degree $r-1$ with nonzero top coefficient. A nonzero polynomial of that degree has at most $r-1$ roots. A product of $r-1$ distinct linear factors attains the resulting X weight $d_X=p-r+1$.

For Z, consider the diagonal phase $\omega^{\sum_j w_j f(t_j)}$, where $\omega=e^{2\pi i/p}$. Its phase on every word within one encoded column must agree. On $m\le r-1$ positions the free lower polynomial can have any prescribed evaluations, by interpolation. Thus every nonzero functional on those positions varies within the column and fails to preserve it. For an upper witness choose $r$ positions. Interpolate the degree-$r-1$ polynomial $f(t)-t^r$ from these positions. Its highest coefficient is $x$. The corresponding linear combination of evaluations has nonzero coefficients $1/\prod_{k\ne j}(t_j-t_k)$ on all chosen coordinates. Acting directly on $f$ gives $\omega^x$ times a fixed phase from the known monic term. The Z distance is $d_Z=r$.

The guarantee for arbitrary error operators follows directly from reduced density matrices. Choose any set $T$ of $m<d=\min(d_X,d_Z)$ positions. When tracing out its complement, two words contribute to the same term only when their polynomials agree outside $T$. The complement contains at least $r$ field points. Their difference has degree at most $r-1$, so the polynomials must coincide everywhere. All off-diagonal logical density matrices therefore have zero reduction. In a diagonal column each tuple of values on $T$ occurs exactly $p^{r-1-m}$ times: interpolate the $m$ prescribed values of the lower polynomial and count its free coefficients. Hence

$$
\operatorname{Tr}_{T^c}\bigl(E|x\rangle\langle y|E^\dagger\bigr)
  =\delta_{xy}\, I_{p^m}/p^m .
$$

For a fixed set of $e$ flagged erasures and up to $h$ further corrupt symbols at unspecified positions, the product $A^\dagger B$ of any two candidate error operators has support of size at most $e+2h$. When $2h+e<d$, the displayed identity gives $E^\dagger A^\dagger B E=\lambda_{AB} I$. These are the Knill–Laflamme conditions for one recovery depending only on the reported erasure set. They hold for all linear combinations of the error operators, including coherent and correlated errors on the admitted supports. One can construct a recovery by diagonalizing the matrix of constants $\lambda_{AB}$, resolving the resulting mutually orthogonal error spaces, and reversing the associated isometries. This is an ideal external recovery statement. A value of false from `correctable` means the stated radius provides no general guarantee for those counts.

## Binary symbols and leakage

At each site let $J$ take field label $j$ to the computational binary label $j$; the remaining binary labels are outside its image. Let $V=J^{\otimes p}E$. For a binary operator $O$ supported on $T$, compress $O$ by $J^{\otimes |T|}$ on those sites. This produces an ordinary field-symbol operator on the same set. In particular for two binary errors $A,B$, compress their **product** $A^\dagger B$. The intermediate action can leave the field alphabet and return. The reduced-density identity still makes $V^\dagger A^\dagger B V$ scalar. This proves correction with the same mixed error-and-erasure budget for arbitrary binary errors within the affected symbols, including leakage. A decoder that explicitly flags a received out-of-alphabet symbol can count it among the erasures when its error accounting proves that flag. An unflagged corrupted symbol consumes two units of the radius.

## Replay

From the BootLoops root run

```sh
PYTHONPATH=tools python3 -m unittest -v ftqc_codes.test_polynomial_digit
```

`polynomial_digit(p)` returns the symbol count, binary width, polynomial degree and exact symbol distances. `physical_shift(p,a)` returns the source-to-destination displacement between 0 and $p-1$. `verify_translation` checks an actual unsigned complete-symbol permutation, and `evaluation_word` expands one specified term in a column.

The tests at p = 3, 5 and 7 reconstruct every signed translated column, independently recover each logical coefficient by finite differences, and directly form the partial trace on every set of fewer than d positions. They detect a lost random coefficient, an opposite rotation, and a phase error invisible to computational-basis distributions. They check a group of d positions where correction fails and evaluate explicit binary leakage amplitudes for p = 3. These finite tests exercise the formulas whose proofs above hold for every odd prime.
