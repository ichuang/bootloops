# What the tools do not do

Back to the [FTQC guide](../../FTQC.md).

Read this page before quoting a result. The [FTQC guide](../../FTQC.md#what-the-tools-do-not-do) has the
short version.

Before quoting a result, keep these gaps in mind.

- **Certified is not proved.** Receipts are checked by a Python verifier.
  The only Lean theorems a tool produces directly are the code-distance
  proofs of `ftqc_codes` (leg C). The [Lean results](theorems.md#what-is-machine-checked) were written
  by hand for one instance and general lemmas; they are reported, not
  rebuilt. The Peierls, cluster and algorithm receipts have no Lean
  counterpart yet.
- **Decoding and classical control are ideal.** Decoders run instantly and
  without error, feed-forward and record storage are ideal, and the windowed
  surgery engine models only a stated latency. Leakage, loss, crosstalk,
  drift and every-tick coherent rotations are not modelled. Coherent errors
  supported on a local-stochastic fault set are covered by the `--coherent`
  gadget check in the `renormalize` chain.
- **Noise laws are declared.** Independence and the local-stochastic
  condition are user hypotheses; a finite law is checked against the
  condition on up to 16 sites. The `closure`, `syndrome-envelope`,
  local-stochastic `renormalize` and LS Peierls studies avoid independence.
- **Low order at a single level.** Circuit and gadget properties hold for
  every set of at most j faults, with j usually 1–3. Beyond that, bounds come
  from union bounds (often loose: about 1.2 × 10⁻⁴ for the decoded ZZ surgery
  at p = 10⁻⁵), from structure (concatenation, locality), or from the Peierls
  engines in [bounds to all orders](all-orders.md).
- **Peierls bounds have their own limits.** `matching_peierls` needs
  graphlike fault modes and equal-weight matching; under local-stochastic
  noise it needs a long walk length to avoid a plateau. `cluster_cert` needs
  a provably local decoder, and its scalar tail certifies no circuit-level
  qLDPC memory at p = 10⁻⁴. Rigorous thresholds lie far below device rates.
- **Non-Clifford steps are special cases.** Logical T is checked as a channel
  identity, priced recursively in `renormalize`, or built by the closed-box
  surface factories. Standalone factories in `ftqc_magic` assume independent
  input errors and ideal Clifford checks, and its pipeline composer uses the
  heuristic 0.1(100p)^((d+1)/2), which closed-box `algorithm-cert` refuses.
  Cultivation has no all-order bound.
- **Decoders are certified only at small radius.** Radius certificates check
  every pattern up to the radius; trapping-set search is not exhaustive. The
  older connected-cluster study takes the cluster radius as an input named
  `verified_component_radius` that nothing verifies; use `cluster_cert`.
- **Published theorems are dependencies.** Extractor receipts check the
  finite hypotheses of results such as Proposition 3.9 of Cowtan, He,
  Williamson and Yoder, and then apply them.
- **Hardware is an input.** Couplers, placements, durations and latency are
  supplied, not calibrated.
- **Codes.** In the eight core packages, distance proofs are for binary CSS
  codes, and signed stabilizer codes enter only through action receipts and
  surgery instruments. Non-CSS distances and bounds are in the companion
  package [`ftqc_non_css`](examples-ftqc_non_css.md), with its own conditions. Subsystem and qudit codes
  are out of scope.
- **Sampling is a different kind of evidence.** The tools can drive Stim,
  sinter and external decoders, but sampled histograms are labelled
  empirical and are never bounds.
- **Provenance.** The code was written by Claude under the author's
  direction and is tested against brute force, dense simulation, planted
  defects and, where installed, Stim and CaDiCaL.
