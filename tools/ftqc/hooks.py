"""Services that a low layer calls and a high layer provides.

A few low-level checks need the answer of a whole-algorithm verifier: a language receipt can cite any
other receipt, and a magic-state delivery replays a composed one. Importing the verifier from there
would close an import cycle, so the low layer asks for a service by name and `ftqc.services`, in the
top layer, provides it. `import ftqc` installs the providers, so every service is always available.
"""

from __future__ import annotations

from typing import Any, Callable

_PROVIDERS: dict[str, Callable[..., Any]] = {}


def provide(name: str, function: Callable[..., Any]) -> None:
    _PROVIDERS[name] = function


def service(name: str) -> Callable[..., Any]:
    """The provider of `name`; an unknown name is an error, never a silent default."""
    if name not in _PROVIDERS:
        raise LookupError(f"FTQC-SERVICE-MISSING: no provider for {name!r}; known: {sorted(_PROVIDERS)}")
    return _PROVIDERS[name]
