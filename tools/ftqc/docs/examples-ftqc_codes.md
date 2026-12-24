# Examples: `ftqc_codes`

Back to the [FTQC guide](../../FTQC.md).

Certify a code, replay a code automorphism, and build a high-rate block with named logical qubits. The reference is the [`ftqc_codes` guide](../../ftqc_codes/GUIDE.md).

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

## Certify a code

```sh
python3 -m ftqc_codes certify steane -o "$out/steane.json"
python3 -m ftqc_codes verify "$out/steane.json" --full
python3 -m ftqc_codes certify qr:47 -o "$out/qr47.json"
python3 -m ftqc_codes verify "$out/qr47.json" --full
```

Steane has n = 7, k = 1, d = 3 and lightest stabilizers of weight 4. The
[[47,1,11]] quadratic-residue code has d = 11 and lightest stabilizers of
weight 12. Both distances are proved by exhaustive information-set
enumeration (leg A), and every upper end is a logical operator that `verify`
checks. For codes beyond enumeration, the receipt falls back to the BCH
bound, disjoint logical cuts, symmetry-orbit branch and bound, or the
concatenation product bound, and records which leg it used.

With CaDiCaL or a built Lean-QEC checkout, `certify` also produces
solver-independent SAT refutations (leg B) and Lean 4 distance theorems
(leg C):

```sh
python3 -m ftqc_codes certify steane --legs A,B --workdir "$out/sat" -o "$out/steane_sat.json"
FTQC_CODES_LEANQEC=/path/to/Lean-QEC python3 -m ftqc_codes certify steane --legs C --workdir "$out/lean" -o "$out/steane_lean.json"
```

Leg B re-checks every LRAT deduction in `ftqc_codes/lrat.py` without trusting
the solver. Leg C writes `theorem Steane_dist : 3 ≤ steane.toBSM.distance`,
runs `lake env lean`, and classifies `#print axioms` into standard, compiler
trust and unexpected.

## Code automorphisms

An action receipt names a memory, an ordered logical basis, a physical
Clifford word and the signed image of every logical X and Z. A virtual
relabelling carries no timing or distance evidence; each physically
installed two-qubit gate needs a coupler.

```sh
ex=tools/ftqc_codes/examples
python3 -m ftqc_codes verify "$ex/steane.qldpc-h.action.json" --code steane
python3 -m ftqc_codes verify "$ex/five_qubit.autqec.action.json" --code "$ex/five_qubit.stabilizer.json"
gb='bb:9,1,x0+x1,x1+x2+x3+x5+x7+x8'
python3 -m ftqc_codes action "$gb" "$ex/gb18-fold.steps.json" -o "$out/fold.json"
python3 -m ftqc_codes verify "$out/fold.json" --code "$gb"
```

The first two receipts come from external discovery programs (qLDPC, AutQEC)
and are replayed here. The third is a phase fold on an 18-qubit generalized
bicycle code (Table 4 of the GBAutomorphisms examples): an involution with CZ
on each two-cycle and S on each fixed point, followed by Z on sites 1, 3, 4
and 7. It preserves the signed checks and maps the two logical X generators
to +XZ and −ZX. The CZ layer alone fails signed replay. A steps file
`{"actions":[...],"word":[0,{"inverse":0}]}` composes verified generators
into one action, and non-CSS codes use schema `ftqc_codes-stabilizer-1`.
[GBAutomorphisms Table 4 input](https://github.com/ajdav136/GBAutomorphisms/blob/4fc6b77ec17bb9f43de381384a9228f83fde52ce/Examples_table4.ipynb)

Reaching a logical state and installing the operation are separate claims.
Logical H on Steane sends +Y to −Y, and seven parallel Hadamards implement it
in one tick:

```sh
python3 - "$ex/steane.qldpc-h.action.json" "$out" <<'PY'
import json, sys
from pathlib import Path
a = json.loads(Path(sys.argv[1]).read_text())
out = Path(sys.argv[2])
orbit = dict(schema=1, kind="action_orbit", code="steane", basis=a["basis"],
             actions=[a], seed="+Y", targets=["-Y", "+X"])
install = dict(kind="installed-action", code="steane", action=a, width=7,
               ticks=[[["H", q] for q in range(7)]], couplers=[])
for name, spec in [("orbit", orbit), ("route", install)]:
    (out / (name + ".json")).write_text(json.dumps(spec))
PY
python3 -m ftqc_extractors check "$out/orbit.json" -o "$out/orbit-proof.json"
python3 -m ftqc_extractors verify "$out/orbit.json" "$out/orbit-proof.json"
python3 -m ftqc_gadgets installed-action "$out/route.json"
python3 -m ftqc_compose check "$out/route.json" -o "$out/route-proof.json"
python3 -m ftqc_compose verify "$out/route.json" "$out/route-proof.json"
```

The orbit receipt reaches −Y with a one-generator word and proves +X
unreachable under the supplied generators. The installed route has 21
single-location faults, each leaving data weight one. A circuit distance
would also need a detection or recovery protocol. In the batteries, the same
receipts compare a translated seed with ordinary surgery on LP(8,4) (42
couplers and a single harmful fault, against six couplers and distance two),
and find 36 signed logical actions from the 12-by-6 translations of BB144, as
in the shift group of the Qiskit bicycle compiler.

## Addressable high-rate blocks

`ftqc_codes` emits construction and basis receipts that bind matrices, named
symplectic logical slots and lift symmetries for lifted-product, two-block
group algebra, quantum Tanner, radial and pair-partition codes.
`ftqc_extractors.addressable_surgery` installs signed slot measurements on an
explicit coupler inventory, and `ftqc_compose.addressable_magic` delivers a
verified T state into a named slot while preserving the other slots.

```sh
python3 -m ftqc_codes construct pp256 -o "$out/pp256.construct.json"
python3 -m ftqc_codes basis lp6_2 --method spectral -o "$out/lp6_2.basis.json"
python3 -m unittest ftqc_extractors.test_highrate_qec ftqc_compose.test_addressable_magic
```

Published distances that exceed the search budget stay under `paper_claims`
and are not used as proved bounds.
