# End-to-end theorems and what is machine-checked

Back to the [FTQC guide](../../FTQC.md).

This page states the theorems behind the `closure` and `renormalize` studies, and says which parts
are proved in Lean 4.

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

The receipts of single studies check finite instances. The statement one ultimately
wants has the form: *under a stated assumption about the noise, and nothing
else about the noise, a given computation fails with probability at most
U(p).* Two chains support such statements for concatenated codes.

## Probabilistic closure of a two-level program

**Setting.** A program acts on qubits encoded at two levels: an inner code
whose decoder corrects t₁ errors, and an outer code on n₂ columns whose
decoder corrects t₂. Gates act transversally. Error correction consumes
encoded ancillas made by *purification trees*: fresh blocks are checked
against one another, a block is kept only if its check accepts, and a
rejected check is repeated with fresh blocks. A *decoding event* is one run
of a decoder on one block, and a coordinate is *dirty* for it if a fault that
can reach it has occurred.

**Noise assumption.** Local-stochastic: for every finite set S of
locations, Pr[every location of S is faulty] ≤ p^|S|.

**Deterministic statements** (no probability in them; the tools check their
hypotheses on the instance):

1. *Cone theorem.* If every decoding event has at most its radius of dirty
   coordinates, every decoder returns the pattern it faces, and likewise one
   level up with columns for coordinates (`ftqc_gadgets cones`).
2. *Filter rule.* A block that leaves an accepted check is bad only in the
   ways the rule lists (`ftqc_gadgets` factory certificates).
3. *Acceptance.* A check accepts when its inputs are trivial and nothing in
   its own step that can cause rejection is faulty.
4. *Bookkeeping.* Distinct roles occupy distinct physical locations, and a
   survivor shares faults with its partner's side only through its latest
   correction.

**Theorem (probabilistic closure).** Under the noise assumption and
statements 1–4, for p small enough that every check rejects with weight
below one, the probability that an outer ancilla delivered to the program is
bad, or that some outer decoding event has more than t₂ dirty columns, is at
most an explicit rational U(p). Single inner decoding events may fail; their
failures are the dirty columns that the outer code corrects.

**Why it is true.** Call an event *covered with weight w* when it forces
every location of some member of a family of sets to be faulty, with
Σ p^|G| ≤ w. Three rules do the work: a covered event has probability at
most w; covers of events on disjoint locations multiply and covers of
alternatives add (the cluster property); and if a procedure is repeated on
fresh locations until it accepts, a delivered-output event is covered with
weight (event weight)/(1 − rejection weight), a geometric series over
attempts that replaces conditioning on acceptance (Ng and Preskill, 2009). No
independence is assumed anywhere: not of faults, ancillas or columns. The
arguments are in the docstrings of [`filters_ls.py`](../../ftqc_compose/filters_ls.py),
[`tails.py`](../../ftqc_compose/tails.py) and [`closure.py`](../../ftqc_compose/closure.py).

**Instance.** Two levels of the Steane code, eight inner and four outer
decoding events, four-leaf trees at both levels:

```sh
python3 -m ftqc_compose check tools/ftqc_compose/examples/closure-two-level-steane.json -o "$out/closure.json"
python3 -m ftqc_compose verify tools/ftqc_compose/examples/closure-two-level-steane.json "$out/closure.json"
```

The receipt gives U = 5.121 × 10⁻¹³ at p = 10⁻⁶ (5.15 × 10⁻⁹ at 10⁻⁵,
5.12 × 10⁻¹⁷ at 10⁻⁷: fourth order, as two levels with t = 1 should give).
[Closure guide](../../ftqc_compose/GUIDE.md#closure-of-a-two-level-program)

<a id="what-is-machine-checked"></a>
## What is machine-checked

Two Lean 4 developments (with Mathlib; no `sorry`, no added axiom) stand
behind the [closure theorem](#probabilistic-closure-of-a-two-level-program). They live in a separate repository,
[Lean-FTQC](https://github.com/QMITcode/Lean-FTQC), built with `lake build`.
The tools do not generate or rebuild them; the `closure` receipt reports
them, with repository and commit, in its `formalization` field.

- *The probabilistic theorem.* `FTQC.Main.two_level_closure` proves the
  theorem with statements 1–4 as hypotheses. Evaluated on the instance
  (`FTQC.Main.steane_bound`), its U is 5.299 × 10⁻¹³, 3.5% above the receipt,
  because it charges an inner ancilla's junk at every event whose cone holds
  it and allows a fixed number of attempts per check.
- *The deterministic half, for the instance.* `FTQC.Main.steane_circuit_bound`
  assumes none of statements 1–4. In a circuit-level pattern model (one finite
  set of locations, an adversary choosing each Pauli error, syndrome decoders
  never assumed to succeed), the cone theorem at both levels, the filter and
  acceptance rules, disjointness and the smallness condition are theorems. For
  every adversary and every noise satisfying the assumption at p = 10⁻⁶, the
  decoded output has an X-type logical error with probability at most
  **3.450 × 10⁻¹²**.

The formal proof corrected three points that readers of the receipts should
know.

- *The number.* A block delivered by a check with several attempts depends
  on the latest correction of every attempt, because the faults decide which
  attempt is delivered. The study counts one copy. With all copies the bound
  is 3.450 × 10⁻¹², 6.7 times the printed value, and the formal proof does not
  derive the smaller number.
- *The sectors.* "Every decoder returns the pattern it faces" does not mean
  "no logical error in either sector". A |0⟩ block may carry a logical Z that
  acts trivially; the Z-type statement that holds is that the output's logical
  value is such a gauge term (`FTQC.Main.steane_circuit_Z`).
- *Statement 4.* Consecutive Steane corrections have overlapping cones, so
  the real outer check does not satisfy the sharing clause as written. The
  formal theorem allows this sharing and gives the same numbers.

The formal result does not cover any other program or noise strength, the
link from patterns to quantum states, idles of waiting data or ancillas, the
acceptance circuit of an outer check, or unbounded attempts per check.

## All-level concatenation without postselection

A second chain avoids purification trees and postselection on the Steane
code and extends to any concatenation depth and to Clifford+T programs.
Goto's flagged encoder, Knill teleportation error correction and a
three-ancilla phase gate give a zero-postselection Clifford set.
`ftqc_gadgets` checks its single-fault channel coherence, including
off-diagonal Pauli terms, and enumerates the exact two-location
extended-rectangle malignant-pair counts:

```sh
python3 -m ftqc_gadgets analyze prep:steane,zero,goto,idles --sector --coherent prep:1:1 -o "$out/prep0.json"
python3 -m ftqc_gadgets analyze exrec:steane,cnot --sector --malignant-pairs 1 -o "$out/exrec_cnot.json"
python3 -m ftqc_gadgets verify "$out/exrec_cnot.json" --full
python3 -m ftqc_compose check tools/ftqc_compose/examples/renormalize-steane-knill.json -o "$out/renorm.json"
python3 -m ftqc_compose verify tools/ftqc_compose/examples/renormalize-steane-knill.json "$out/renorm.json"
```

The `renormalize` study feeds these pair matrices, recursive 15-to-1
distillation and an `ftqc_uncompute` cleanup receipt into a nine-role
quadratic map. It proves strict contraction under local-stochastic noise for
every p below 575922301/10¹⁴ (5.759 × 10⁻⁶; 6.818 × 10⁻⁶ under depolarizing
noise), and compiles a three-qubit reversible AND at p = 10⁻⁶ to level k = 4
with output variation at most 2.86 × 10⁻¹⁵. Three general steps are proved in
Lean (`FTQC/ExRec` of Lean-FTQC): truncated extended rectangles are pairwise
disjoint on any DAG, so local-stochastic noise bounds their joint failure by
a product (`FTQC.ExRec.bad_set_bound`), and a monotone map that scales
quadratically along a vector it does not increase contracts doubly
exponentially (`FTQC.ExRec.doubly_exponential_contraction`). The step
between them, that a failing extended rectangle contains a malignant fault
set (Aliferis, Gottesman and Preskill; He, Nguyen and Pattison), is quoted.
[Gadget guide](../../ftqc_gadgets/GUIDE.md#unconditional-coherent-channels-and-extended-rectangle-malignant-pairs) ·
[Composition guide](../../ftqc_compose/GUIDE.md#discharged-level-reduction-and-multivariate-renormalization)

## The exact companion

For independent Pauli faults and a decoder that decodes each group of nearby
fired checks on its own, the logical flip probability is (1 − λ)/2 with

    | log λ + 2 S_m |  ≤  2 M θ^min(m+1, t+2) ,

where S_m sums x^|C| over failing connected fault sets of size at most m,
x = p/(1 − p), M is the number of fault mechanisms and θ < 1 measures how far
p is inside the radius of convergence. The leading term is exact and the
bound is two-sided (`enclose_linked_cluster`,
[guide](../../ftqc_decoders/GUIDE.md#linked-cluster-enclosure)).
