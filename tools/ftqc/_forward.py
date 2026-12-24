"""Old import names of moved FTQC packages and modules, in one table.

`import old`, `import old.sub`, `from old.sub import name` and `python3 -m old.sub` give the same module
objects as the new names, whichever is imported first. To move something, add a line to `TABLE` (it
covers everything below that name) and make the old name's top-level package run this file:

* whole package moved: its old directory keeps only an `__init__.py` that calls `forward(__name__)`;
* single modules moved out of a package that stays: that package's `__init__.py` calls `install()`.
"""

from __future__ import annotations

import importlib
import importlib.util
import sys
from importlib.machinery import ModuleSpec

TABLE = {
    "ftqc_lppm_factories": "ftqc_lppm.factories",
    "ftqc_lppm_peak": "ftqc_lppm.peak",
    "ftqc_qldpc_msd": "ftqc_lppm.msd",
    "lppm_reference": "ftqc_lppm.reference",
}


def resolve(name: str) -> str | None:
    """New name of `name`, from its longest prefix in `TABLE`; None if it did not move."""
    head, tail = name, ""
    while head:
        if head in TABLE:
            return TABLE[head] + tail
        head, dot, last = head.rpartition(".")
        tail = dot + last + tail
    return None


class _Loader:
    """Puts the module imported under its new name in `sys.modules` under the old one."""

    def __init__(self, spec: ModuleSpec) -> None:
        self.spec = spec

    def create_module(self, spec: ModuleSpec) -> None:
        return None

    def exec_module(self, module) -> None:
        # The import system returns whatever is in sys.modules once this is done.
        sys.modules[module.__name__] = importlib.import_module(self.spec.name)

    def get_code(self, name: str):
        """For `python3 -m`."""
        return self.spec.loader.get_code(self.spec.name)


class _Finder:
    @staticmethod
    def find_spec(name: str, path=None, target=None) -> ModuleSpec | None:
        new = resolve(name)
        if new is None:
            return None
        try:
            found = importlib.util.find_spec(new)
        except ModuleNotFoundError as exc:
            if not f"{new}.".startswith(f"{exc.name}."):
                raise  # the new package exists but one of its own imports is missing
            found = None
        if found is None:
            if name in TABLE:
                raise ModuleNotFoundError(
                    f"ftqc/_forward.py forwards {name!r} to {new!r}, which does not exist", name=new)
            return None
        spec = ModuleSpec(name, _Loader(found), origin=found.origin)
        spec.submodule_search_locations = found.submodule_search_locations
        return spec


def install() -> None:
    """Make the old names importable. Safe to call more than once."""
    if _Finder not in sys.meta_path:
        sys.meta_path.insert(0, _Finder)


def forward(name: str) -> None:
    """Called by the `__init__.py` left in a moved package's old directory."""
    install()
    del sys.modules[name]  # so that the finder, not this placeholder, answers
    importlib.import_module(name)
