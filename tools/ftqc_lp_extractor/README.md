# `ftqc_lp_extractor`

Constructs ZZJX canonical lifted-product (LP) extractors (`arXiv:2607.28605v2`, Def. IV.9,
Def. D.8, Lemma D.7, Theorem 20) with exact `R_l = F_2[x]/(x^l + 1)` graph chains, adaptive
path-matching masks (`Lemma C.23/C.37`), symmetric-`Y` vertex checks (`Eq. D37-D38`), and
asymmetric-`Y` one-way permutation rewiring (`Eq. D40-D50`).

**Tool-stewardship justification:** Checked `ftqc_codes` (provides `gf2` and `lp_mitten`
base code matrices, reused directly here) and `ftqc_extractors` (implements Blue et al.
HGP `canonical` extractors and generic graph surgery, phenomenological only, with no
`R_l`-linear cyclic-pair extractor, Lemma D.7 spectral/small-set soundness certifier,
or ZZJX asymmetric-`Y` one-way permutation rewiring).

## Four-question guide

1. **What it does:** Builds exact lifted-product column-canonical and full Theorem 20
   extractors over `R_l`, checks commutation Eq. (40), exactness `im ∂0^T = ker ∂1^T`,
   merged degrees, and exact rational small-set soundness `ρ_d` via Lemma D.7.
2. **When to reach for it:** Measuring arbitrary canonical logical Pauli products on
   symmetric canonical LP codes (`LP2x4_5`, `LP2x3_36`, `LP3x5_33`, `LP3x5_28`, `LP3x7_75`).
   For HGP extractors or BB144 in-block measurements, use `ftqc_extractors` instead.
3. **What its output means:** Exact integer matrices, GF(2) ranks, degree tuples, and
   `Fraction` soundness certificates (`ρ_d` exact). **Failure vs. success:** a non-zero
   Eq. (40) residual, `rk(∂0) != |E| - |V| + 1`, or `ρ_d < r_A` flags an invalid extractor
   (never silently accepted).
4. **What test its answer must pass:** `pytest tools/ftqc_lp_extractor/tests/test_c1_repro.py`
   reproduces Example IV.10 Eqs. (50)-(51) entry-for-entry, T1 Eq. (D26) entry-for-entry,
   all four Table VIII counts, cycle ranks, and exact `ρ_d` (`18/7, 9/2, 9/2, 8/3`), plus
   planted faults `P0-P3`.
