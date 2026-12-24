# Battery times and optional comparisons

Back to the [FTQC guide](../../FTQC.md).

The [FTQC guide](../../FTQC.md#run-all-ftqc-batteries) shows how to run the batteries.

## What to expect

Measured from a cold clone on an Apple M5 Ultra with Python 3.15, four batteries at a time, without
CaDiCaL, Stim, C++ programs or an FTQC_Certificates checkout. Merged packages are listed by part.

| Battery | Result | Time |
|---|---|---|
| `ftqc` | pass | 5 s |
| `ftqc_aft` | pass | 41 s |
| `ftqc_borrowed_id` | pass | 4 s |
| `ftqc_cards.hgp` | pass | 1 s |
| `ftqc_cards.priced` | pass | 1 s |
| `ftqc_cards.uhr` | pass | 11 s |
| `ftqc_codes` | pass | 9 s |
| `ftqc_compose` | 12 errors: needs FTQC_Certificates, CaDiCaL and `symplectic_cluster_enum` | 349 s |
| `ftqc_decoders` | pass | 45 s |
| `ftqc_distance` | pass | 1 s |
| `ftqc_extractors` | pass | 29 s |
| `ftqc_extractors.inblock` | pass | 1 s |
| `ftqc_faults` | pass | 4 s |
| `ftqc_gadgets` | pass | 25 s |
| `ftqc_lang` | 3 failures: needs FTQC_Certificates | 53 s |
| `ftqc_lppm.factories` | pass | 28 s |
| `ftqc_lppm.msd` | pass | 35 s |
| `ftqc_lppm.peak` | pass | 3 s |
| `ftqc_lppm.reference` | pass | 240 s |
| `ftqc_magic` | pass | 5 s |
| `ftqc_non_css` | fails: needs `accel/symplectic_cluster_enum`; passes with it | 5 s |
| `ftqc_uhr_gadgets` | pass | 48 s |
| `ftqc_uncompute` | pass | 6 s |

### Earlier measurements

There is one battery per tool; the `ftqc_faults` entry runs both engines and
the cross-engine checks. Batteries that need CaDiCaL, Stim or Lean-QEC skip
those legs with a named line, except the three failures in the table above.

Measured on an Apple M2 with Python 3.15, without CaDiCaL or Stim, on
30 November 2026 (`ftqc_non_css` on 6 December 2026):

| Battery | Result | Time |
|---|---|---|
| `ftqc_codes` | pass (SAT and Lean legs skipped) | 11 s |
| `ftqc_faults` | pass (SAT and Stim legs skipped) | 6 s |
| `ftqc_extractors` | pass | 44 s |
| `ftqc_decoders` | pass | 10 s |
| `ftqc_gadgets` | pass | 36 s |
| `ftqc_compose` | pass | 83 s |
| `ftqc_uncompute` | pass | 4 s |
| `ftqc_magic` | pass | 5 s |
| `ftqc_borrowed_id` | pass (CaDiCaL leg skipped when absent) | 8 s |
| `ftqc_non_css` | pass (CaDiCaL and C++ legs skipped) | 1 s |

Three batteries exceed the toolkit's 20 s standard.

## Optional discovery and comparisons

Native verification uses only the standard library. Optional producers run
in separate environments with `PYTHONPATH` unset, so that the BootLoops
`galois` package does not shadow the PyPI one. Set `QEC_PYTHON` and `BICYCLE_PYTHON` to the Python
of each environment, `out` to an output directory, and `ex` to `tools/ftqc_codes/examples`:

```text
env -u PYTHONPATH "$QEC_PYTHON" tools/ftqc_codes/producers/discover_actions.py qldpc steane "$out/qldpc" --gates H
env -u PYTHONPATH "$QEC_PYTHON" tools/ftqc_codes/producers/discover_actions.py autqec "$ex/five_qubit.stabilizer.json" "$out/autqec"
env -u PYTHONPATH "$QEC_PYTHON" tools/ftqc_experimental/compose/compare_autdec.py
env -u PYTHONPATH "$BICYCLE_PYTHON" tools/ftqc_experimental/compose/compare_bicycle_compiler.py --table "$out/table_gross.dat"
```

These compare action discovery with [qLDPC](https://github.com/qLDPCOrg/qLDPC)
and [AutQEC](https://github.com/hsayginel/autqec/tree/db614a9bfc91f384d324a647557aa9213c6cdc3b),
decoding with [AutDEC](https://github.com/hsayginel/autdec/tree/00746ced028ebc6edca1b4e56ee6db3d9039d553),
and gross-code compilation with the
[Bicycle Architecture Compiler](https://github.com/qiskit-community/bicycle-architecture-compiler).
They give finite counts for the stated implementations, and none is part of
the default batteries.

## Credit

Each package's `GUIDE.md` names the papers and programs it follows,
and bracketed keys resolve in [`REFERENCES.md`](../../../REFERENCES.md). Treating
fault tolerance as properties over fault counts follows Aliferis, Gottesman
and Preskill and Chen et al.; fault equivalence follows Rodatz, Poór and
Kissinger; typed composition follows He, Nguyen and Pattison; the surface
and qLDPC bounds are Peierls arguments in the line of Dennis, Kitaev, Landahl
and Preskill; the percolation bounds of `ftqc_non_css` use the cluster
expansion of Kotecký and Preiss. The slide figures come from the executive overview of the
FTQC certification study, and the surface-code figures from its monograph on
surface-code and qLDPC certification.
