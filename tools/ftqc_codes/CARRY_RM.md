# Two successive transversal Toffoli gates on punctured Reed–Muller blocks

Five qubits occupy five blocks of equal length. Their polynomial degrees
are chosen so the target of the first logical Toffoli can immediately control
the second. The input may be any encoded state, including a state entangled
with an external reference. The following proof gives the ideal logical
action and the exact static distances of the five blocks.

## A logical qubit from a missing evaluation

Let $m\ge1$, $0\le s<m$, and $E_s$ be the evaluations on
$\mathbb F_2^m$ of multilinear binary polynomials of degree at most $s$.
Write $p(f)$ for the evaluation word with the origin omitted. Bit $j-1$
of a physical word refers to the point with binary label $j$, for
$1\le j\le n=2^m-1$. Use the computational-basis encoding

$$
C_s^b=\{p(f):\deg f\le s,\ f(0)=b\},\qquad
V_s|b\rangle=|C_s^b|^{-1/2}\sum_{x\in C_s^b}|x\rangle .
$$

Every Boolean function has a unique multilinear polynomial. Indeed, evaluating
at the indicator of a subset $S$ gives the sum of coefficients indexed by
subsets of $S$, which determines them successively in order of size.
The indicator $\prod_{i=1}^m(1+x_i)$ of the origin has degree $m$. Thus
puncturing is injective on $E_s$, since a nonzero member supported only on the
origin would have to be this indicator. The two sets $C_s^0,C_s^1$ are disjoint
and have equal size, as translation by the all-ones word exchanges them.

Set $A=C_s^0$ and $B=p(E_s)=A+\langle\mathbf1\rangle$.
The X stabilizers have supports in $A$ and the Z stabilizers have supports in
$B^\perp$. In the computational basis, every stabilized state is supported in $B$
and has constant amplitude on each coset of $A$. The two displayed columns
therefore span the entire CSS codespace and $k=1$.

## Exact asymmetric distances

Put $q=m-s-1$. The full-length dual satisfies $E_s^\perp=E_q$. To see
orthogonality, multiply two monomials of degrees at most $s$ and $q$.
After replacing $x_i^2$ by $x_i$, their product omits at least one variable
and consequently has even weight on the full cube. Dimensions sum to $2^m$
by pairing subsets with complements, giving equality.

A punctured word $z$ orthogonal to $A$ has a unique extension in $E_q$.
The value at the missing origin must equal $z\cdot\mathbf1$ to give
orthogonality to the full-length constant function. This choice suffices,
since full-length polynomials vanishing at the origin already pair to zero
with $z$. Moreover, $z\in B^\perp$ exactly when the extension has value zero
there. Thus the check matrices can use vanishing-constant monomials of degrees
through $s$ for X and through $q$ for Z. Logical X supports are $C_s^1$
and logical Z supports are $C_q^1$.

For completeness, the minimum nonzero weight in $E_j$ is $2^{m-j}$
for $0\le j\le m$. For $j=m$ the claim follows from the singleton indicator.
For $j<m$, split a function into its two slices $(a,a+b)$, with
$\deg a\le j$ and $\deg b\le j-1$. When $b=0$, the weight is twice
that of $a$. Otherwise the two slices have combined weight at least
$\mathrm{wt}(b)$. Induction on $m$ gives the lower bound in both cases,
starting with the one-point cube. The polynomial $\prod_{i=1}^j(1+x_i)$
attains it and contains the origin in its support. Puncturing subtracts
exactly one from the weight of every word in either logical coset, giving

$$
d_X=2^{m-s}-1,\qquad d_Z=2^{s+1}-1,\qquad d=\min(d_X,d_Z).
$$

Any nontrivial mixed Pauli contains a nontrivial X or Z logical component,
so its support is at least $d$. The distance is attained by the lighter pure
component. The block corrects arbitrary errors on up to
$t=\lfloor(d-1)/2\rfloor$ unknown physical sites under ideal recovery.

## Transversal product and coherent carry

Take degrees $u,v,w<m$ with $u+v\le w$ and put one native CCX at each
coordinate, with the third block as target. On three evaluation words the
result is $\big(p(f),p(g),p(h+fg)\big)$. Fix the two control words.
The map $h\mapsto h+fg$ is its own inverse, has degree at most $w$
on the target space, and shifts the origin value from $c$ to $c+ab$,
where $a=f(0)$ and $b=g(0)$. Thus it permutes the entire target column
bijectively onto $C_w^{c+ab}$, independently of the physical control
representatives. Summing over those representatives yields exactly the same
uniform control columns, with the same positive normalization and phase in
every logical column. For $V=V_u\otimes V_v\otimes V_w$ this proves

$$
U_{\rm coordinatewise}V=V\,\mathrm{CCX}.
$$

Tensoring this identity with the reference identity and applying linearity
covers superpositions and mixed or entangled inputs. The target may already
contain unknown logical data.

The degree criterion is also necessary for this choice of encoding and
coordinatewise CCX. If $u+v>w$, partition $w+1\le m$ variables into
two groups of sizes at most $u$ and $v$. Take the two control polynomials
to be the respective monomials, using 1 for an empty group. Their product is a
nonconstant degree-$(w+1)$ monomial and vanishes at the origin. With target
polynomial zero, the desired target column would be $C_w^0$. Membership would
give a degree-at-most-$w$ polynomial agreeing with the product on every point,
including the origin. Uniqueness of multilinear representation excludes it.
The offending control words have positive amplitude and the physical CCX is
a permutation, so their contribution survives in the output.

For $3r<m$ use degrees $(r,r,2r,r,3r)$ on wires $(A,B,C,D,E)$. First
apply CCX to $(A,B,C)$ and then to $(C,D,E)$, matching the binary coordinate
labels throughout. Both degree inequalities hold. On a logical basis word
the circuit gives, in $\mathbb F_2$ arithmetic,

$$
(a,b,c,d,e)\longmapsto
(a,b,c+ab,d,e+d(c+ab)).
$$

When $c=0$, the carried bit is $ab$. It stays in block $C$ and controls
the second target without a measurement, a block conversion, or a fresh
copy. For general $c$ the same isometry applies. The product code has
distance $\min(2^{r+1}-1,2^{m-3r}-1)$, the minimum over its five blocks.
In particular $m=4r+1$, $r\ge1$, gives $n=2^{4r+1}-1$ per block,
distance $2^{r+1}-1$, and radius $2^r-1$. Preparation and recovery circuits
are separate resources.

## API and finite checks

The existing RM15 constructor supplies one fixed block and the signed action
checker handles Clifford actions. The module `ftqc_codes.carry_rm` adds
heterogeneous degree queries and the logical product criterion.

- `code_parameters(m,r)` returns integer fields `n,k,d_x,d_z,d,t` with
  the two input parameters.
- `ccx_check(m,u,v,w)` returns the three degrees and `valid`, the exact
  criterion for the stated logical frame.
- `carry_profile(m,r)` returns per-block and register distances and radii,
  per-block length `n`, the ordered degree list, and the two gates with
  zero-based control, control, target wire indices.
- `make_code(m,r)` materializes both check matrices as a toolkit `CSSCode`
  in binary point order for small $m$. Formula queries avoid allocating the
  matrices. Invalid degrees raise `ValueError`.

From the repository root run `PYTHONPATH=bootloops/tools python3 -m unittest
ftqc_codes.test_carry_rm`. The finite oracle constructs full classical words
with the recursive $(a,a+b)$ construction. It shares the binary point order
with the kernel. It enumerates every physical pure-X and pure-Z mask for
$m\le4$ and compares the first nontrivial weights to both formulas. At
$m=4,r=1$ it checks the target-coset shift for all 1,024 control-word pairs
of the first gate and all 65,536 of the second. At $m=3$ it compares all
32,768 nonzero physical amplitudes in each of two entangled-reference sectors
for a single CCX. Reducing the target degree produces a wrong-support witness.
Injecting a relative minus sign preserves all word probabilities and fails the
amplitude comparison.
