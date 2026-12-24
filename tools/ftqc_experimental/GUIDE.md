# ftqc_experimental

Finished experiments and one-off studies that no verifier uses. They stay so that their results can be
repeated, and they move back to a core package if a verifier ever needs them.

## Rules

- Nothing outside this package may import it; `ftqc/test_layers.py` checks that. It may import anything.
- Each folder holds what used to sit in the package of the same name: `compose/` holds modules from
  `ftqc_compose`, and so on. Tests, notes and data files sit beside the module.
- Old import names still work.
- Ten compose study kinds belong to experiments and are listed in `studies.py`. `python3 -m ftqc_compose`
  still accepts them, and their receipts also record the hash of this package.

## Modules

- `codes/`: 1 modules, 1 test files
- `compose/`: 64 modules, 42 test files
- `decoders/`: 5 modules, 7 test files
- `extractors/`: 2 modules, 0 test files
- `gadgets/`: 12 modules, 12 test files
- `uncompute/`: 3 modules, 3 test files

## Tests

`python3 -m unittest discover -s tools/ftqc_experimental -t tools`
