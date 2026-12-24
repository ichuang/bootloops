# Theory

Back to the [FTQC guide](../../FTQC.md).

This page explains the argument that the tools check: why failure probabilities can be written as
exact formulas, how a fault-tolerance argument is built in levels, and what the fault model is.
You do not need it to run a tool.

## Why fault tolerance belongs in BootLoops

BootLoops began as a toolkit for perturbative field theory: exact reductions,
certified numerics and a receipt for every number. Fault tolerance has the
same structure. A quantum computer is built from parts that each fail with a
small probability p, and fault tolerance is the theory of how the whole can
fail much less often than its parts. That theory is a perturbation expansion
in p, and its results can be stated and checked the way BootLoops states and
checks results about Feynman integrals.

### The problem

Every operation in a quantum computer (a preparation, a gate, an idle step, a
measurement) goes wrong with probability p, which in present hardware is of
order 10⁻³. A useful computation has billions of operations, so run without
protection it fails with certainty. The remedy is redundancy with repeated
checking. One *logical* qubit is stored in n physical qubits, in the subspace
fixed by a set of commuting parity checks (an error-correcting code). The
checks are measured again and again. Their outcomes, the *syndrome*, carry no
information about the stored state and a lot of information about which
faults occurred. A classical program, the *decoder*, reads the syndrome and
chooses a correction. The computation fails only when enough faults occur, in
the right places, for the decoder to choose wrongly.

The task is to bound the probability of that event for a whole computation,
in which every gate acts on encoded qubits and every check is itself built
from faulty operations. The *threshold theorem* says that below a critical p
the failure probability can be made as small as desired at modest cost. It
proves existence; it does not say how many qubits and ticks a given
computation needs at a given p. Estimates of that cost usually come from
Monte Carlo sampling fitted with an ansatz and extrapolated into the low-p
tail. A failure rate of 10⁻¹⁰ cannot be sampled directly.

### From sampling to formulas

![Monte Carlo sampling against exact polynomials in the noise strength](../../figures/ftqc-sampling-to-formulas.png)

The tools replace sampled estimates with exact formulas in p. A failure
bound is a sum of terms of the form (count) × p^k, each count found by
enumeration, SAT with a checked proof, or a structural lemma, and each sum is
evaluated in rational arithmetic and rounded upward. Given the same input, the
verifier recomputes the same number. In BootLoops terms, such a bound is a
certificate rather than an estimate.

### Why it looks like field theory

- **A free theory with a gauge symmetry.** For Pauli faults in Clifford
  circuits, each fault flips a fixed set of checks and a fixed set of logical
  observables, and the effects of several faults add modulo two. Before
  decoding, the theory is linear over GF(2), and linearity plays the role
  that Gaussianity plays for a free field. Fault sets that differ by a
  stabilizer are physically the same (a gauge redundancy). A logical error is
  a closed loop that no check sees and that cannot be contracted, the
  analogue of a Wilson loop around a handle. The code distance is the length
  of the shortest such loop. For the surface code this is more than an
  analogy: decoding maps onto a Z₂ lattice gauge theory with quenched
  disorder, and the threshold is its phase transition (Dennis, Kitaev,
  Landahl and Preskill, 2002).
- **A process forbidden at low order.** A decoder that corrects any t faults
  has no failure through order p^t. The leading term is A·p^(t+1), where A
  counts the smallest failing fault sets. Finding A is a finite enumeration,
  the counterpart of evaluating the leading diagrams exactly.
- **Two dual expansions.** One can sum over fault sets weighted by p per
  fault, or Fourier transform and sum over *Pauli webs* damped by (1 − 2p) per
  location. These are the low- and high-temperature expansions of one
  quantity, related by the MacWilliams identity (Kramers–Wannier duality).
- **Connected diagrams and Peierls arguments.** When a decoder treats
  far-apart fault clusters independently, the logarithm of the logical
  fidelity is a sum over connected clusters. For a surface code a logical
  error needs a connected chain of faults across the patch. Counting such
  chains, each weighted by p per fault, is a Peierls argument: it gives a
  bound to all orders that decays exponentially in the distance
  ([bounds to all orders](all-orders.md)).
- **A renormalization group.** Nesting codes maps an effective fault rate ε
  to C·ε^(t+1). The map has an unstable fixed point (the threshold), and below
  it the rate flows to zero doubly exponentially in the number of levels
  (Aliferis, Gottesman and Preskill, 2006).
- **Several small parameters.** When gates, idles and measurements fail at
  different rates, the leading exponent is a tropical polynomial, and the
  regions where each class of failing set dominates are normal cones of a
  Newton polytope, as in expansion by regions.

The analogy has limits. The bounds are sums of positive terms with no
cancellations. The interaction is a classical algorithm rather than a local
action, so decoder locality has to be proved decoder by decoder. Rigorous
expansions converge only well below device rates. Non-Clifford operations
break the linear structure and need separate treatment.

## Theory of operation

### One inequality, two budgets

![The total error splits into an algorithmic budget and a fault-tolerance budget](../../figures/ftqc-two-budgets.png)

The goal is a single inequality for a whole computation,

    ε_total(p) = ε_alg + ε_FT(p) < ε_target ,

where ε_alg is the error of the noiseless circuit (for Grover search, an
exact dyadic rational) and ε_FT(p) bounds the chance that physical faults
change the outcome. Every fault cone, factory rejection and idle wire
contributes a polynomial in p. Each term is a rational number, rounded
upward, and the verifier re-checks it.

### The argument passes through levels

A fault-tolerance argument is built in levels. Each level makes its own
statement, counts faults in its own way, and takes receipts from the level
below as inputs.

| Level | Typical statement | What is counted | Tool |
|---|---|---|---|
| Code | every nontrivial logical operator has weight ≥ d | data qubits (static distance) | [`ftqc_codes`](../../ftqc_codes/GUIDE.md) |
| Circuit | no set of fewer than d faulty locations passes every detector and changes a protected result | faulty locations (circuit distance) | [`ftqc_faults`](../../ftqc_faults/GUIDE.md) |
| Logical operation | a gadget acts correctly on every encoded input, up to some number of faults | faults plus incoming errors | [`ftqc_gadgets`](../../ftqc_gadgets/GUIDE.md), [`ftqc_extractors`](../../ftqc_extractors/GUIDE.md) |
| Decoding | a concrete decoder corrects every pattern up to radius t, or fails with probability at most ε | decoder radius; connected fault chains and clusters | [`ftqc_decoders`](../../ftqc_decoders/GUIDE.md) |
| Composition | joined operations meet each other's input requirements, and the whole fails with probability at most ε | bad fault supports, decoding events, tails, windows | [`ftqc_compose`](../../ftqc_compose/GUIDE.md) |
| Resources | a factory delivers magic states of given quality; a logical circuit restores its scratch | output error polynomials; symbolic cleanup checks | [`ftqc_magic`](../../ftqc_magic/GUIDE.md), [`ftqc_uncompute`](../../ftqc_uncompute/GUIDE.md) |

The levels are separate because their numbers really differ. Static distance
counts qubits and circuit distance counts locations. One faulty CNOT is one
location even when it damages both of its qubits, so a distance-3 surface
code can sit inside a schedule of circuit distance 2
([hook example](examples-ftqc_faults.md#find-a-hook-in-a-surface-code-schedule)). In the same way, a
code that can correct three errors can come with a practical decoder that
corrects only two ([Golay example](examples-ftqc_decoders.md#certify-and-break-a-decoder)).

### The fault model

A *location* is one preparation, gate, idle or measurement in a scheduled
circuit. A fault there is any non-identity Pauli after the operation (all 15
two-qubit Paulis after a CNOT count as one location) or a flipped measurement
outcome. The weight of a fault set is its number of locations. Idles exist
only where the schedule writes them, and closed-box algorithm receipts require
them on every live wire. Because effects of Pauli faults in a Clifford
circuit add over GF(2), "at most j faults" means "a sum of at most j columns
of a binary matrix", and circuit distance becomes a minimum-weight problem of
the same form as code distance.

Two noise laws are used throughout.

- **Independent (depolarizing, `IID-Dep`)**: each location fails
  independently with a stated probability.
- **Local-stochastic (`LS`)**: for every set S of locations,
  Pr[every location of S is faulty] ≤ p^|S|. This bounds every correlation of
  the fault indicators and assumes nothing else. Faults need not be
  independent, and what a faulty location does may be chosen adversarially.
