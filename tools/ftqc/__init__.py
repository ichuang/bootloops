"""BootLoops FTQC receipt provenance, cross-version verification, replay, and visualization."""

from .compat import SCHEMA_REGISTRY, compare_claims, detect_schema, diff_dicts, extract_claim
from .migrate import migrate_spec
from .provenance import (
    bootloops_provenance,
    canonical,
    clear_provenance_caches,
    compute_package_source_sha256,
    digest,
    parse_strict_json,
    read_bootloops_version,
    reject_floats,
)
from .replay import replay_at_commit
from .services import install as _install_services
from .verify import verify_receipt
from .viz import audit_rendered_output, render_compare, render_receipt

_install_services()

__all__ = [
    "SCHEMA_REGISTRY",
    "audit_rendered_output",
    "bootloops_provenance",
    "canonical",
    "clear_provenance_caches",
    "compare_claims",
    "compute_package_source_sha256",
    "detect_schema",
    "diff_dicts",
    "digest",
    "extract_claim",
    "migrate_spec",
    "parse_strict_json",
    "read_bootloops_version",
    "reject_floats",
    "render_compare",
    "render_receipt",
    "replay_at_commit",
    "verify_receipt",
]
