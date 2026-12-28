# ftqc_cards

## What it does

`ftqc_cards` prices quantum error correction. A price card states, for each basic operation of a code block, the
circuit, the physical qubits, the ticks and a bound on the error. A program can then be priced by adding up the
operations it uses.

| Subpackage | Job |
|---|---|
| [`ftqc_cards.uhr`](uhr/GUIDE.md) | cards for high-rate codes, and for interfaces between them and surface patches |
| [`ftqc_cards.priced`](priced/GUIDE.md) | cards for surface patches, the gross code and factories; pricing of whole programs |
| [`ftqc_cards.hgp`](hgp/GUIDE.md) | three cyclic hypergraph-product codes from one paper, with Stim circuits and a decoder |

## When to use it

Choose by the code and the job:

- **Surface code, gross-code memory, or a factory card:** `priced`.
- **A logical program that needs a physical price:** `priced`.
- **Any other high-rate code, or a joint measurement between such a block and a surface patch:** `uhr`.
- **Reproducing the hypergraph-product paper, or working on its three codes:** `hgp`.

Use another package in these cases:

- The logical program or its factories: `ftqc_lppm`.
- Code distance: `ftqc_codes` or `ftqc_distance`.
- Fault distance of a circuit: `ftqc_faults`.
- An error bound for a whole algorithm, proved without sampling: `ftqc_compose`.

## What the output means

Space is in physical qubits, time is in ticks of the chosen contract, and volume is in physical qubit-ticks. A contract
fixes the noise, the gate timing and the allowed connections: `grid` for nearest neighbours in the plane, `free` for any pair.

Errors on cards come in two kinds. Block cards usually hold confidence bounds from sampling. Factory cards hold computed
bounds. An unscored surface card holds the placeholder `"0.5"`.

The card files use the competition's formats: `uhr-ftqc-card-v1`, `uhr-ftqc-interface-v1`, `uhr-ftqc-factory-card-v1`
and `uhr-ftqc-physical-v2`. `python3 -m ftqc verify` does not handle them. The verdict comes from `verify_card.py`,
`verify_factory.py` and `verify.py` in a checkout of the card competition, which report `passed` and a list of `errors`.

Refusals are Python exceptions, usually `ValueError` with a reason.

## Before you believe it

Two batteries need nothing outside this repository. They take about 1 and 10 seconds:

```sh
python3 tools/ftqc_cards/priced/selftest.py
python3 -B tools/ftqc_cards/uhr/selftest.py
```

The tests of `hgp` need extra packages and are mostly skipped without them:

```sh
PYTHONPATH=tools python3 -m unittest tools/ftqc_cards/hgp/tests/test_season0_hgp1.py
```

None of these scores a card. For that, run the referee from a competition checkout on the exported directory.

## Usage

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

Run commands from the repository root with `export PYTHONPATH=tools`.

The subpackages used to be separate packages. The old names still work as forwarding names:

| Old name | New name |
|---|---|
| `ftqc_uhr_cards` | `ftqc_cards.uhr` |
| `ftqc_priced_cards` | `ftqc_cards.priced` |
| `season0_hgp1_rebuild_and_reproduce_2026_12_20` | `ftqc_cards.hgp` |

Decoders are C++ programs that are compiled on first use. Scoring a card therefore needs a C++17 compiler. Building
circuits and running the first two batteries above does not.

## Modules

- `noise_profiles.py` defines named rational noise profiles shared by the card builders.

The subpackage guides list the remaining modules.

- [`uhr`](uhr/GUIDE.md#modules): code list, circuits, schedules, surgery, witness search, confidence bounds, export, decoders.
- [`priced`](priced/GUIDE.md#modules): surface, gross-code and factory cards, program lifting, placement, rescheduling, what-if prices.
- [`hgp`](hgp/GUIDE.md#modules): code and ancilla builders, fault-distance certificate, Stim circuits, decoder.
