# Stage-I Completeness LRAT Fixtures (`stage1_*`)

Deterministic pure-Python LRAT fixtures generated with CaDiCaL (`prove_trapping_completeness_lrat`
with `include_observables=True` and `gzip.compress(..., mtime=0)`) so `ftqc_non_css` selftests and
`ftqc_compose.test_competition_exploits` run with zero external binary dependencies.

- `stage1_five_qubit_static_t1.json`: `five_qubit_5_1_3` static (`d_lb=3, t_core=1`)
- `stage1_steane_static_t1.json`: `steane_7_1_3` static (`d_lb=3, t_core=1`)
- `stage1_steane_ec_t1.json`: `steane_7_1_3` Steane EC (`d_lb=3, t_core=1`, compiled ancilla factory)
- `stage1_five_qubit_knill_t1.json`: `five_qubit_5_1_3` Knill EC (`d_lb=3, t_core=1`, compiled ancilla factory)
- `stage1_halved_pp52_knill_t1.json`: `halved_pp52` Knill EC (`d_lb=3, t_core=1`, all 8 location orbit roots)
