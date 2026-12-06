# `ftqc_non_css` Guide

1. **What it does:**  
   Provides loosely-coupled symplectic non-CSS (and unified CSS) stabilizer machinery (`SymplecticCode`, plain/reversing/twisted halving folds, monomial local-Clifford automorphism checking), exact CaDiCaL `.lrat` + pure-Python `ftqc_codes.lrat.check` distance verification (`d_lb`), atomic multi-branch Pauli circuit fault-bundle compilation (Knill-EC, Steane-EC, flagged split-checks `2Flag-L` / `CatSplit`, closed-box `Alt-3C` Verified Mode S2 non-CSS SPAM, Ng-Preskill retry budgets), sub-diameter Zero-Spill Stage-I contraction + LRAT trapping-core completeness, and Stage-II interior-valid cluster percolation + equitable orbit rational Kotecky-Preiss (KP) upper bounds.

2. **When to reach for `ftqc_non_css` vs. `ftqc_codes` / `ftqc_decoders`:**  
   - Use `ftqc_codes` + `ftqc_decoders` for legacy CSS-split cluster enumeration on small/moderate CSS blocks (`BB144`, `PP104`).
   - Use `ftqc_non_css` whenever analyzing **symplectically halved non-CSS codes** (`Halved-PP52/90/140/186/200/336/450/1038/2082`), **mixed-Pauli** (`CX`/`CY`/`CZ`) extraction, **transversal Knill-EC**, or **rate-1/2 CSS/non-CSS codes at $n \ge 1000$** (`APM1152`, `APM2304`, `APM4608`, `Halved-PP1038`, `Halved-PP2082`) where fixed-range `decode_localized` saturates at $G^3 = K_M$ or sector-splitting breaks non-CSS stabilizers.

3. **Outputs & Refusal Guarantees:**  
   Every computation uses exact `fractions.Fraction` and Python ints (**zero** IEEE-754 floats, **zero** float divisions) and returns SHA-256-bound deterministic JSON receipts (`ftqc_non_css-stabilizer-1`, `ftqc_non_css-distance-1`, `ftqc_non_css-trapping-1`, `ftqc_non_css-percolation-1`). It fails closed on:
   - `NON-COMMUTING-STABILIZERS` / `NON-WEIGHT-PRESERVING-AUTOMORPHISM` (e.g. cyclic shifts on reversing folds)
   - `TRIVIAL-STABILIZER-WITNESS` / `INCOMPLETE-ORBIT-ROOTS` / `DISTANCE-REFUTED` / `ProofError` (1-bit `.lrat` tampering)
   - `MISSING-LIVE-IDLE` / `UNCOSTED-NONCSS-SPAM` / `UNVERIFIED-NONCSS-SPAM` / `NON-DETERMINISTIC-DETECTOR` / `HOOK-DISTANCE-DROP` / `UNCOSTED-RETRY-EXHAUSTION`
   - `INCOMPLETE-TRAPPING-TABLE` / `AMBIGUOUS-TRAPPING-TABLE` / `DISTANCE-BUDGET-EXCEEDED`
   - `FORGED-BIPARTITE-KP-WITNESS` / `STAGE1-KP-BINDING-MISMATCH`

4. **Belief-Test Gates:**  
   Run `python3 tools/ftqc_non_css/selftest.py` (or `python3 -m ftqc_non_css selftest`). This executes AST zero-float/zero-div/zero-hostname checks, `P0`-`P6` deliberate-corruption refusal tests, unmodified `ftqc_codes.lrat.check` proofs, disjoint $4^n$ exact channel oracle comparisons across 10 training rates, 30- vs 60-digit outward interval nesting, and zero-error `U(0/1) == 0/1` verification in under 15 seconds.

5. **Competition & Registry Integration:**  
   Registered distance (`kind: non_css_distance`, `ftqc_non_css-distance-1`) and percolation (`kind: percolation_cert`, `ftqc_non_css-percolation-1`) entries are replayed live by `ftqc.registry` / `ftqc.verify` and composed into `ftqc_algo_cert-3` (`engine: windowed-percolation-cert`) with closed-box `non_css_spam` (`verified_s2`), proved ancilla retry accounting, and full physical register sizing (`3n` for Knill/Steane EC).
