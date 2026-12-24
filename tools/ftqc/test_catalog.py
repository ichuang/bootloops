"""Keep the FTQC documentation current.

Each `check_*` function takes a tools directory and returns a list of problems, so it runs the same
way on this repository and on the small planted trees below. `RealTree` runs every check here.
"""
from __future__ import annotations

import ast
import contextlib
import io
import json
import os
import re
import tempfile
import unittest
from pathlib import Path
from urllib.parse import unquote

from ftqc import catalog as cat

OPENING = ["What it does", "When to use it", "What the output means", "Before you believe it"]
MAX_LINES = 400
NOT_MODULES = {"tests", "examples", "fixtures", "golden_receipts", "__pycache__"}
SCHEMA_NAME = re.compile(r"[a-z][A-Za-z0-9_]*(?:-[A-Za-z0-9_]+)*-v?\d+")


# Reading Markdown

def without_code(text: str, spans: bool = True) -> str:
    """Blank out fenced code blocks, and the contents of inline code if `spans`."""
    out, fence = [], None
    for line in text.split("\n"):
        mark = re.match(r" {0,3}(`{3,}|~{3,})(.*)", line)
        if fence is None and mark and "`" not in mark[2]:
            fence = mark[1]
            line = ""
        elif fence is not None:
            if mark and mark[1].startswith(fence) and not mark[2].strip():
                fence = None
            line = ""
        out.append(line)
    text = "\n".join(out)
    return re.sub(r"(?<!`)(`+)(?!`)(.+?)(?<!`)\1(?!`)", "code", text, flags=re.S) if spans else text


def headings(text: str) -> list[tuple[int, str]]:
    found = re.findall(r"^ {0,3}(#{1,6})[ \t]+(.*?)[ \t]*#*[ \t]*$", without_code(text, spans=False), re.M)
    return [(len(marks), title) for marks, title in found]


def section(text: str, title: str) -> str | None:
    """The text under the level-two heading `title`, or None."""
    lines = text.split("\n")
    visible = without_code(text, spans=False).split("\n")
    start = next((i for i, line in enumerate(visible) if line.rstrip() == f"## {title}"), None)
    if start is None:
        return None
    end = next((i for i in range(start + 1, len(lines)) if re.match(r"#{1,2} ", visible[i])), len(lines))
    return "\n".join(lines[start + 1:end])


def anchors(text: str) -> set[str]:
    """Anchors that GitHub gives the page: heading slugs and explicit ids."""
    seen: dict[str, int] = {}
    out = set(re.findall(r"<a\s+(?:id|name)=\"([^\"]+)\"", without_code(text)))
    for _, title in headings(text):
        title = re.sub(r"!?\[([^\]]*)\]\([^)]*\)", r"\1", title)
        slug = re.sub(r"[^\w\- ]", "", title.lower()).replace(" ", "-")
        n = seen.get(slug, 0)
        seen[slug] = n + 1
        out.add(f"{slug}-{n}" if n else slug)
    return out


def links(text: str) -> list[str]:
    text = without_code(text)
    found = re.findall(r"\]\(\s*<([^>\n]*)>[^)\n]*\)|\]\(\s*([^)\s]+)(?:\s+[\"'][^)\n]*)?\s*\)", text)
    found += re.findall(r"^ {0,3}\[[^\]^][^\]]*\]:\s*<?([^\s>]+)()", text, re.M)
    found += re.findall(r"<(?:a|img)\s[^>]*?(?:href|src)=\"([^\"]+)()\"", text)
    return [a or b for a, b in found]


# Finding files

def package_dirs(root: Path) -> list[str]:
    """FTQC package directories. A directory left with only `__pycache__` does not count."""
    return sorted(d.name for d in Path(root).iterdir()
                  if d.is_dir() and d.name.startswith(("ftqc", "lppm_", "season0_"))
                  and any(p.name not in ("__pycache__", ".DS_Store") for p in d.iterdir()))


def active_dirs(root: Path) -> list[tuple[Path, dict]]:
    return [(Path(root) / n, e) for n, e in cat.active(cat.load(root)) if (Path(root) / n).is_dir()]


def modules(package: Path) -> list[Path]:
    """Non-test modules. `__init__.py`, `selftest.py` and files under tests, examples or fixtures do not count."""
    out = []
    for p in sorted(package.rglob("*.py")):
        test = p.name in ("__init__.py", "selftest.py", "conftest.py") or p.name.startswith("test_") \
            or p.name.endswith("_test.py")
        if not test and not NOT_MODULES & set(p.relative_to(package).parts[:-1]):
            out.append(p)
    return out


def guides(package: Path) -> list[Path]:
    return sorted(package.rglob("GUIDE.md"))


def written_schemas(path: Path) -> set[str]:
    """Schema names that a module writes: `"schema": NAME`, `x["schema"] = NAME`, `schema=NAME`, `*SCHEMA* = NAME`."""
    values = []
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.Dict):
            values += [v for k, v in zip(node.keys, node.values) if isinstance(k, ast.Constant) and k.value == "schema"]
        elif isinstance(node, ast.keyword) and node.arg == "schema":
            values.append(node.value)
        elif isinstance(node, (ast.Assign, ast.AnnAssign)):
            for target in node.targets if isinstance(node, ast.Assign) else [node.target]:
                named = isinstance(target, ast.Name) and "SCHEMA" in target.id.upper()
                keyed = isinstance(target, ast.Subscript) and isinstance(target.slice, ast.Constant) \
                    and target.slice.value == "schema"
                if (named or keyed) and isinstance(node.value, (ast.Constant, ast.IfExp)):
                    values.append(node.value)
    return {c.value for v in values for c in ast.walk(v)
            if isinstance(c, ast.Constant) and isinstance(c.value, str) and SCHEMA_NAME.fullmatch(c.value)}


# The checks

def check_directories(root: Path) -> list[str]:
    listed = cat.load(root)["packages"]
    return [f"{name}: directory has no entry in catalog.json" for name in package_dirs(root) if name not in listed]


def check_entries(root: Path) -> list[str]:
    present = package_dirs(root)
    return [f"{name}: catalog entry has no directory" for name in sorted(cat.load(root)["packages"])
            if name not in present]


def check_blocks(root: Path) -> list[str]:
    return cat.stale_blocks(root)[0]


def check_links(root: Path) -> list[str]:
    """Relative links and anchors in FTQC.md, the active packages, and README.md where it points at them."""
    root = Path(root)
    pages = [root / "FTQC.md"] + [p for d, _ in active_dirs(root) for p in sorted(d.rglob("*.md"))]
    known: dict[Path, set[str]] = {}
    out = []
    for page in pages + [root / "README.md"]:
        for link in links(page.read_text(encoding="utf-8")):
            if re.match(r"[A-Za-z][A-Za-z0-9+.-]*:|//", link):
                continue
            if page.name == "README.md" and page.parent == root and not re.match(r"(\./)?(FTQC\.md|ftqc)", link):
                continue
            name, _, anchor = unquote(link).partition("#")
            target = Path(os.path.normpath(page.parent / name)) if name else page
            where = f"{page.relative_to(root)}: link {link}"
            # The listing also catches wrong letter case, which macOS would accept.
            if not target.exists() or target.name not in os.listdir(target.parent):
                out.append(f"{where}: no such file")
            elif anchor and target.suffix == ".md":
                if target not in known:
                    known[target] = anchors(target.read_text(encoding="utf-8"))
                if anchor not in known[target]:
                    out.append(f"{where}: no such anchor")
    return out


def check_guides(root: Path) -> list[str]:
    """Every GUIDE.md of an active package opens with the four sections, in order."""
    root, out = Path(root), []
    for package, entry in active_dirs(root):
        if not (root / entry["guide"]).is_file():
            out.append(f"{package.name}: guide {entry['guide']} does not exist")
        for guide in guides(package):
            found = [t for level, t in headings(guide.read_text(encoding="utf-8")) if level == 2]
            missing = [t for t in OPENING if t not in found]
            where = guide.relative_to(root)
            if missing:
                out.append(f"{where}: missing section {', '.join(missing)}")
            elif found[:4] != OPENING:
                out.append(f"{where}: must open with {', '.join(OPENING)}; found {', '.join(found[:4])}")
    return out


def check_modules(root: Path) -> list[str]:
    """Every module is named in the `## Modules` section of its guide, or of a guide in a directory above it.

    A bare file name is enough if it is unique in the package. Otherwise give the path from the guide.
    A listed module that does not exist is also reported.
    """
    root, out = Path(root), []
    for package, _ in active_dirs(root):
        listed: dict[Path, set[str]] = {}
        for guide in guides(package):
            text = section(guide.read_text(encoding="utf-8"), "Modules")
            if text is None:
                if guide.parent == package:
                    out.append(f"{guide.relative_to(root)}: no '## Modules' section")
                continue
            listed[guide.parent] = set(re.findall(r"[\w./-]+\.py\b", text))
            for first in re.findall(r"^\s*(?:[-*|]\s*)\[?`([\w./-]+\.py)`", text, re.M):
                if not (guide.parent / first).is_file() and not any(p.name == first for p in package.rglob("*.py")):
                    out.append(f"{guide.relative_to(root)}: lists {first}, which does not exist")
        found = modules(package)
        names = [p.name for p in found]
        for p in found:
            ok = any(p.is_relative_to(d) and (p.relative_to(d).as_posix() in names_here
                                              or (names.count(p.name) == 1 and p.name in names_here))
                     for d, names_here in listed.items())
            if not ok and listed:
                out.append(f"{p.relative_to(root)}: not in the '## Modules' section of its guide")
    return out


def check_schemas(root: Path) -> list[str]:
    """Every schema has a stated verifier; `no verifier` is allowed only for schemas in `accepted_gaps`."""
    catalog, out, gaps = cat.load(root), [], set()
    listed = {s for _, e in cat.active(catalog) for s in e["schemas"]}
    for name, entry in cat.active(catalog):
        for schema, how in sorted(entry["schemas"].items()):
            if not isinstance(how, str) or not how.strip():
                out.append(f"{name}: schema {schema} has no stated verifier")
            elif how.strip().lower().startswith("no verifier"):
                gaps.add(schema)
                if schema not in catalog["accepted_gaps"]:
                    out.append(f"{name}: schema {schema} has no verifier and is not in accepted_gaps")
    out += [f"accepted_gaps: {s} is not a schema marked 'no verifier'"
            for s in catalog["accepted_gaps"] if s not in gaps]
    for package, _ in active_dirs(root):
        for path in modules(package):
            out += [f"{path.relative_to(root)}: writes schema {s}, which is not in catalog.json"
                    for s in sorted(written_schemas(path) - listed)]
    return out


def check_length(root: Path) -> list[str]:
    n = len((Path(root) / "FTQC.md").read_text(encoding="utf-8").splitlines())
    return [f"FTQC.md has {n} lines; the limit is {MAX_LINES}"] if n > MAX_LINES else []


CHECKS = (check_directories, check_entries, check_blocks, check_links, check_guides, check_modules,
          check_schemas, check_length)


class RealTree(unittest.TestCase):
    """The checks on this repository."""

    def test_documentation_is_current(self):
        for check in CHECKS:
            with self.subTest(check=check.__name__):
                problems = check(cat.TOOLS)
                self.assertFalse(problems, "\n" + "\n".join(problems))


# Planted defects

GUIDE = "# {0}\n\n" + "\n".join(f"## {t}\n\nText.\n" for t in OPENING) + "\n## Usage\n\n## Modules\n\n- `core.py`: work.\n"
TOP = "# Guide\n\n[a](ftqc_a/GUIDE.md#when-to-use-it) [here](#guide)\n\n" + "\n".join(
    f"<!-- catalog:{b}:begin -->\n<!-- catalog:{b}:end -->\n" for b in ("packages", "receipts", "batteries"))
INDEX = "# Index\n\n<!-- catalog:index:begin -->\n<!-- catalog:index:end -->\n"


class PlantedTree(unittest.TestCase):
    """A small correct tree passes every check; each planted defect fails exactly the check meant for it."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.catalog = {"packages": {"ftqc_old": {"status": "forwarding"}}, "accepted_gaps": ["b-gap-1"]}
        for layer, (name, schemas) in enumerate({"ftqc": {}, "ftqc_a": {"a-1": "`verify`"},
                                                 "ftqc_b": {"b-gap-1": "no verifier"}}.items()):
            self.catalog["packages"][name] = {"layer": layer, "status": "core", "purpose": f"Purpose of {name}",
                                              "use_when": "Always", "schemas": schemas, "guide": f"{name}/GUIDE.md"}
            self.put(f"{name}/GUIDE.md", GUIDE.format(name))
            self.put(f"{name}/core.py", "")
            self.put(f"{name}/test_core.py", "")
        self.put("ftqc_a/core.py", 'r = {"schema": "a-1"}\n')
        self.put("ftqc_old/__init__.py", "")
        self.put("BATTERIES.json", json.dumps({n: {"cmd": "true"} for n in ("ftqc", "ftqc_a", "ftqc_b")}))
        self.put("FTQC.md", TOP)
        self.put("README.md", INDEX)
        self.save()
        self.run_cli("--write")

    def put(self, name, text):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")

    def edit(self, name, old, new):
        text = (self.root / name).read_text(encoding="utf-8")
        self.assertIn(old, text)
        self.put(name, text.replace(old, new, 1))

    def save(self):
        self.put("ftqc/catalog.json", json.dumps(self.catalog))

    def run_cli(self, mode):
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            return cat.main([mode, "--root", str(self.root)])

    def caught(self, check, *words):
        """Only `check` reports a problem, it reports one, and the message has `words`."""
        for other in CHECKS:
            problems = other(self.root)
            if other is not check:
                self.assertEqual(problems, [], other.__name__)
                continue
            self.assertEqual(len(problems), 1, problems)
            for word in words:
                self.assertIn(word, problems[0])

    def test_correct_tree_passes(self):
        for check in CHECKS:
            self.assertEqual(check(self.root), [], check.__name__)
        self.assertEqual(self.run_cli("--check"), 0)

    def test_output_does_not_depend_on_entry_order(self):
        before = [(self.root / f).read_bytes() for f in cat.BLOCKS]
        self.catalog["packages"] = dict(reversed(self.catalog["packages"].items()))
        self.save()
        self.assertEqual(self.run_cli("--write"), 0)
        self.assertEqual(before, [(self.root / f).read_bytes() for f in cat.BLOCKS])

    def test_guide_path_may_start_at_the_repository_root(self):
        self.catalog["packages"]["ftqc_a"]["guide"] = "tools/ftqc_a/GUIDE.md"
        self.save()
        self.assertEqual([p for check in CHECKS for p in check(self.root)], [])

    def test_missing_guide(self):
        self.catalog["packages"]["ftqc_b"]["guide"] = "ftqc_b/OTHER.md"
        self.save()
        self.assertIn("does not exist", check_guides(self.root)[0])

    def test_uncatalogued_directory(self):
        for name in ("ftqc_new", "lppm_new", "season0_new"):
            with self.subTest(name):
                self.put(f"{name}/x.py", "")
                self.caught(check_directories, name)
                (self.root / name / "x.py").unlink()

    def test_entry_without_directory(self):
        self.catalog["packages"]["ftqc_gone"] = {"status": "forwarding"}
        self.save()
        self.run_cli("--write")
        self.caught(check_entries, "ftqc_gone")

    def test_hand_edit_in_each_block(self):
        for name, blocks in cat.BLOCKS.items():
            for block in blocks:
                with self.subTest(block):
                    good = (self.root / name).read_text(encoding="utf-8")
                    self.edit(name, f"<!-- catalog:{block}:end -->", f"by hand\n<!-- catalog:{block}:end -->")
                    self.caught(check_blocks, name, block)
                    self.assertEqual(self.run_cli("--check"), 1)
                    self.assertEqual(self.run_cli("--write"), 0)
                    self.assertEqual((self.root / name).read_text(encoding="utf-8"), good)

    def test_missing_marker_or_battery_is_an_error(self):
        self.edit("FTQC.md", "<!-- catalog:receipts:end -->", "")
        self.assertEqual(self.run_cli("--check"), 2)
        self.put("FTQC.md", TOP)
        self.put("BATTERIES.json", "{}")
        self.assertEqual(self.run_cli("--write"), 2)

    def test_broken_links(self):
        for link, word in (("nowhere.md", "no such file"), ("../FTQC.md#nowhere", "no such anchor"),
                           ("core.PY", "no such file"), ("#nowhere", "no such anchor")):
            with self.subTest(link):
                self.put("ftqc_a/NOTE.md", f"[x]({link})\n")
                self.caught(check_links, "ftqc_a/NOTE.md", word)
        self.put("ftqc_a/NOTE.md", "```sh\n[x](nowhere.md)\n```\n`[x](nowhere.md)` [w](https://example.org/#x)\n")
        self.assertEqual(check_links(self.root), [])

    def test_broken_link_in_the_top_guide_and_the_index(self):
        for page in ("FTQC.md", "README.md"):
            with self.subTest(page):
                good = (self.root / page).read_text(encoding="utf-8")
                self.put(page, good + "\n[x](FTQC.md#nowhere)\n")
                self.caught(check_links, page, "no such anchor")
                self.put(page, good)

    def test_guide_without_a_required_section(self):
        for title in OPENING:
            with self.subTest(title):
                self.put("ftqc_b/GUIDE.md", GUIDE.format("b").replace(f"## {title}\n", ""))
                self.caught(check_guides, "ftqc_b/GUIDE.md", "missing", title)

    def test_guide_out_of_order(self):
        self.edit("ftqc_b/GUIDE.md", "## What it does", "## X")
        self.edit("ftqc_b/GUIDE.md", "## When to use it", "## What it does")
        self.edit("ftqc_b/GUIDE.md", "## X", "## When to use it")
        self.caught(check_guides, "ftqc_b/GUIDE.md", "must open with")

    def test_heading_inside_a_code_block_does_not_count(self):
        self.edit("ftqc_b/GUIDE.md", "## What it does", "```\n## What it does\n```")
        self.caught(check_guides, "missing", "What it does")

    def test_unlisted_module(self):
        self.put("ftqc_b/sub/extra.py", "")
        self.caught(check_modules, "ftqc_b/sub/extra.py")
        self.edit("ftqc_b/GUIDE.md", "- `core.py`: work.", "- `core.py`: work.\n- `extra.py`: more.")
        self.assertEqual(check_modules(self.root), [])

    def test_shared_file_name_needs_its_path(self):
        self.put("ftqc_b/sub/core.py", "")
        self.caught(check_modules, "ftqc_b/sub/core.py")
        self.edit("ftqc_b/GUIDE.md", "- `core.py`: work.", "- `core.py`: work.\n- `sub/core.py`: more.")
        self.assertEqual(check_modules(self.root), [])

    def test_module_named_outside_the_modules_section(self):
        self.put("ftqc_b/extra.py", "")
        self.edit("ftqc_b/GUIDE.md", "## Usage", "## Usage\n\n`extra.py`")
        self.caught(check_modules, "ftqc_b/extra.py")

    def test_listed_module_that_does_not_exist(self):
        self.edit("ftqc_b/GUIDE.md", "- `core.py`: work.", "- `core.py`: work.\n- `gone.py`: old.")
        self.caught(check_modules, "gone.py", "does not exist")

    def test_schema_without_a_stated_verifier(self):
        self.catalog["packages"]["ftqc_a"]["schemas"]["a-1"] = " "
        self.save()
        self.run_cli("--write")
        self.caught(check_schemas, "a-1", "no stated verifier")

    def test_unaccepted_and_outdated_gaps(self):
        self.catalog["accepted_gaps"] = []
        self.save()
        self.caught(check_schemas, "b-gap-1", "not in accepted_gaps")
        self.catalog["accepted_gaps"] = ["b-gap-1", "a-1"]
        self.save()
        self.caught(check_schemas, "a-1", "not a schema marked")

    def test_schema_written_by_code_but_not_catalogued(self):
        for code in ('r = {"schema": "a-2"}', 'r["schema"] = "a-2"', 'RECEIPT_SCHEMA = "a-2"', 'f(schema="a-2")'):
            with self.subTest(code):
                self.put("ftqc_a/core.py", code + "\n")
                self.caught(check_schemas, "ftqc_a/core.py", "a-2")

    def test_top_guide_too_long(self):
        self.put("FTQC.md", (self.root / "FTQC.md").read_text(encoding="utf-8") + "line\n" * MAX_LINES)
        self.caught(check_length, str(MAX_LINES))


if __name__ == "__main__":
    unittest.main()
