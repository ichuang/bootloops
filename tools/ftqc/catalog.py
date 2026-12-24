"""The catalog of FTQC packages, and the documentation generated from it.

`catalog.json`, beside this file, has one entry per package directory:

    {"packages": {NAME: {"layer": int, "status": STATUS, "purpose": str, "use_when": str,
                         "schemas": {SCHEMA: how it is verified}, "guide": path}},
     "accepted_gaps": [SCHEMA, ...]}

STATUS is `core`, `companion`, `competition`, `experimental` or `forwarding`. The guide path may start
at the repository root or at `tools/`. A package may also have `battery`, the text of the battery
column in `tools/README.md` (default `selftest`).
`parts` maps the name of a part with a battery of its own (`BATTERIES.json` key PACKAGE/PART) to its
purpose; `only_parts` says the package has no battery besides those.
A forwarding entry needs only its status; its purpose, if given, says what the new name is.

    python3 -m ftqc.catalog --write    rewrite the generated blocks in FTQC.md and README.md
    python3 -m ftqc.catalog --check    exit 1 and name the stale blocks, if any

A block is the text between `<!-- catalog:NAME:begin -->` and `<!-- catalog:NAME:end -->`.
The tests that keep the documentation current are in `test_catalog.py`.
"""
from __future__ import annotations

import argparse
import json
import sys
import textwrap
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[1]
STATUSES = ("core", "companion", "competition", "experimental", "forwarding")
REQUIRED = {"layer": int, "purpose": str, "use_when": str, "schemas": dict, "guide": str}


class CatalogError(ValueError):
    """The catalog, a marker or BATTERIES.json is missing or malformed."""


def _read_json(path: Path) -> dict:
    def pairs(items):
        out = {}
        for key, value in items:
            if key in out:
                raise CatalogError(f"{path.name}: duplicate key {key!r}")
            out[key] = value
        return out

    try:
        data = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=pairs)
    except (OSError, json.JSONDecodeError) as err:
        raise CatalogError(f"{path.name}: {err}") from err
    if not isinstance(data, dict):
        raise CatalogError(f"{path.name}: expected a JSON object")
    return data


def load(root: Path = TOOLS) -> dict:
    """Read and validate `ftqc/catalog.json` under the tools directory `root`."""
    data = _read_json(Path(root) / "ftqc" / "catalog.json")
    packages = data.get("packages")
    if not isinstance(packages, dict) or not packages:
        raise CatalogError("catalog.json: 'packages' must be a non-empty object")
    for name, entry in packages.items():
        if not isinstance(entry, dict) or entry.get("status") not in STATUSES:
            raise CatalogError(f"catalog.json: {name}: status must be one of {', '.join(STATUSES)}")
        if entry["status"] == "forwarding":
            continue
        for field, kind in REQUIRED.items():
            value = entry.get(field)
            if not isinstance(value, kind) or isinstance(value, bool) or (kind is str and not value.strip()):
                raise CatalogError(f"catalog.json: {name}: {field!r} must be a non-empty {kind.__name__}")
        entry["guide"] = entry["guide"].removeprefix("tools/")
    gaps = data.setdefault("accepted_gaps", [])
    if not isinstance(gaps, list) or not all(isinstance(g, str) for g in gaps):
        raise CatalogError("catalog.json: 'accepted_gaps' must be a list of schema names")
    return data


def active(catalog: dict) -> list[tuple[str, dict]]:
    """Packages that are not forwarding names: low layer first, experimental last, then by name."""
    items = [(n, e) for n, e in catalog["packages"].items() if e["status"] != "forwarding"]
    return sorted(items, key=lambda x: (x[1]["status"] == "experimental", x[1]["layer"], x[0]))


def parts(entry: dict) -> list[str]:
    """The battery parts of a package: its `parts`, or the package itself (the empty string)."""
    own = [] if entry.get("only_parts") else [""]
    return own + sorted(entry.get("parts", {}))


def _cell(text: str) -> str:
    return " ".join(str(text).split()).replace("\\|", "|").replace("|", "\\|")


def _table(header: tuple[str, ...], rows: list[tuple[str, ...]]) -> str:
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    return "\n".join(lines + ["| " + " | ".join(row) + " |" for row in rows])


def render_packages(catalog: dict, root: Path) -> str:
    rows = []
    for name, e in active(catalog):
        layer = "beside" if e["status"] == "experimental" else str(e["layer"])
        rows.append((layer, f"[`{name}`]({e['guide']})", e["status"], _cell(e["purpose"]), _cell(e["use_when"])))
    text = _table(("Layer", "Package", "Status", "What it is for", "Use it when"), rows)
    old = sorted((n, e) for n, e in catalog["packages"].items() if e["status"] == "forwarding")
    if old:
        text += "\n\nThese old names still import. New work should use the new name.\n\n"
        text += _table(("Old name", "Now"), [(f"`{n}`", _cell(e.get("purpose") or "see `ftqc/MIGRATION.tsv`"))
                                             for n, e in old])
    return text


def render_receipts(catalog: dict, root: Path) -> str:
    by_method: dict[str, set[str]] = {}
    for _, e in active(catalog):
        for schema, how in e["schemas"].items():
            by_method.setdefault(_cell(how), set()).add(f"`{schema}`")
    order = sorted(by_method, key=lambda how: (how.lower().startswith("no verifier"), how))
    return _table(("How to verify", "Schemas"), [(how, ", ".join(sorted(by_method[how]))) for how in order])


def render_batteries(catalog: dict, root: Path) -> str:
    # The longest battery passes the 300 s default time limit of run_selftests.py.
    batteries = _read_json(Path(root) / "BATTERIES.json")
    names = [f"{name}/{part}" if part else name for name, e in active(catalog) for part in parts(e)]
    missing = [name for name in names if name not in batteries]
    if missing:
        raise CatalogError(f"BATTERIES.json has no entry for {', '.join(missing)}")
    command = textwrap.wrap("python3 run_selftests.py --timeout 900 " + " ".join(names), 90,
                            break_long_words=False, break_on_hyphens=False)
    return "```sh\n" + " \\\n    ".join(command) + "\n```"


def render_index(catalog: dict, root: Path) -> str:
    # run_selftests.py reads the package name and the battery class from these rows.
    rows = [(f"`{name}/`", f"{_cell(e['purpose'])} ([guide]({e['guide']}))", _cell(e.get("battery", "selftest")))
            for name, e in active(catalog)]
    for name, e in active(catalog):
        for part, purpose in e.get("parts", {}).items():
            rows.append((f"`{name}/{part}/`", _cell(purpose), _cell(e.get("battery", "selftest"))))
    rows = [r for r in rows if not catalog["packages"].get(r[0].strip("`/"), {}).get("only_parts")]
    return _table(("package", "what it is", "battery"), sorted(rows))


BLOCKS = {
    "FTQC.md": {"packages": render_packages, "receipts": render_receipts, "batteries": render_batteries},
    "README.md": {"index": render_index},
}


def replace_block(text: str, name: str, body: str, where: str) -> str:
    begin, end = f"<!-- catalog:{name}:begin -->", f"<!-- catalog:{name}:end -->"
    if text.count(begin) != 1 or text.count(end) != 1 or text.index(begin) > text.index(end):
        raise CatalogError(f"{where}: needs exactly one '{begin}' followed by one '{end}'")
    head, rest = text.split(begin)
    return f"{head}{begin}\n\n{body}\n\n{end}{rest.split(end)[1]}"


def stale_blocks(root: Path = TOOLS) -> tuple[list[str], dict[Path, str]]:
    """Names of the blocks that differ from the catalog, and the corrected text of each changed file."""
    root = Path(root)
    catalog = load(root)
    stale, updates = [], {}
    for filename, blocks in BLOCKS.items():
        path = root / filename
        if not path.is_file():
            raise CatalogError(f"{filename}: missing")
        old = text = path.read_text(encoding="utf-8")
        for name, render in blocks.items():
            new = replace_block(text, name, render(catalog, root), filename)
            if new != text:
                stale.append(f"{filename}: block '{name}' does not match the catalog")
            text = new
        if text != old:
            updates[path] = text
    return stale, updates


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m ftqc.catalog", description=__doc__.split("\n")[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true", help="rewrite stale blocks")
    mode.add_argument("--check", action="store_true", help="exit 1 if a block is stale")
    parser.add_argument("--root", type=Path, default=TOOLS, help="tools directory (default: this one)")
    args = parser.parse_args(argv)
    try:
        stale, updates = stale_blocks(args.root)
    except CatalogError as err:
        print(f"catalog error: {err}", file=sys.stderr)
        return 2
    if args.write:
        for path, text in updates.items():
            path.write_text(text, encoding="utf-8")
            print(f"wrote {path.name}")
        return 0
    for line in stale:
        print(f"stale: {line}; run python3 -m ftqc.catalog --write")
    return 1 if stale else 0


if __name__ == "__main__":
    sys.exit(main())
