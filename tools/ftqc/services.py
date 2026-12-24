"""Providers for `ftqc.hooks`: each looks up its function when called, so installing them is cheap."""

from __future__ import annotations

from importlib import import_module

from ._forward import resolve
from .hooks import provide

PROVIDERS = {
    "experiment_study": ("ftqc_experimental.studies", "run"),
    "verify_receipt": ("ftqc.verify", "verify_receipt"),
    "compose_receipt": ("ftqc_compose.__main__", "receipt"),
    "algorithm_cert_result": ("ftqc_compose.algorithm_cert", "algorithm_cert_result"),
    "surface_sgj_factory": ("ftqc_borrowed_id.surface_compile", "certify_surface_sgj_factory"),
    "extractor_problem": ("ftqc_extractors.decoder_problems", "load"),
}


# Names that moved to a higher layer: the old package still answers for them (module `__getattr__`).
MOVED_NAMES = {
    ("ftqc_decoders", "with_procedural_decoders"): "ftqc_gadgets.decoder_bridge",
    ("ftqc_decoders.bridges", "with_procedural_decoders"): "ftqc_gadgets.decoder_bridge",
    ("ftqc_extractors.addressable_surgery", "run_full_composed_chain"): "ftqc_compose.highrate_chain",
    ("ftqc_codes.transversal_ccz_verify", "load_swapped_tricycle_css"): "ftqc_magic.tricycle_css",
    ("ftqc_uhr_gadgets", "verify_uhr_convolved_injection"): "ftqc_compose.convolved_seed",
}


def moved_name(module: str, name: str):
    if resolve(f"{module}.{name}"):  # a submodule that moved, reached as an attribute of its old package
        return import_module(f"{module}.{name}")
    if (module, name) not in MOVED_NAMES:
        raise AttributeError(f"module {module!r} has no attribute {name!r}")
    return getattr(import_module(MOVED_NAMES[module, name]), name)


def _late(module: str, name: str):
    def call(*args, **kwargs):
        return getattr(import_module(module), name)(*args, **kwargs)

    return call


def install() -> None:
    provide("moved_name", moved_name)
    for name, (module, function) in PROVIDERS.items():
        provide(name, _late(module, function))
