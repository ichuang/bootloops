"""Offline trainer, counterfactual labeller, and zero-float C++ integer-tree exporter
for BootLoops Proofreader (`tools/ftqc_decoders/accel/proofreader.hpp`).

Uses strictly exact integer and Decimal arithmetic (zero IEEE-754 floats) throughout
training, validation, and C++17 code generation. Exported `int64_t` decision trees
pass the C4 Step-0 UB-free validator (WF-1..WF-5) in `proofreader.hpp`.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from typing import Any, Dict, List, Sequence, Tuple

NUM_SHOT_FEATURES = 20
FEATURE_NAMES: Tuple[str, ...] = (
    "stage_id",
    "s0_valid",
    "s1_converged",
    "s3_improved",
    "n_valid_legs",
    "n_legs_run",
    "max_cl0",
    "min_unsat",
    "fired_dets",
    "c0_weight",
    "c0_cost_k",
    "weight_excess",
    "n_distinct_leg_costs",
    "leg_cost_gap_k",
    "c0_vs_best_leg_gap_k",
    "n_disagree_vars",
    "fired_early_third",
    "fired_mid_third",
    "fired_late_third",
    "obs0_bit",
)

INT64_MIN = -(1 << 63)
INT64_MAX = (1 << 63) - 1
_PROB_SCALE = 10_000


def _to_int_scaled(val: Any, scale: int) -> int:
    if isinstance(val, int):
        return val * scale
    if isinstance(val, Fraction):
        num = val.numerator * scale
        den = val.denominator
        if num >= 0:
            return (num + den // 2) // den
        return -((-num + den // 2) // den)
    d = Decimal(str(val)) * Decimal(scale)
    return int(d.to_integral_value())


def _sigmoid_scaled(z_scaled: int, scale: int) -> int:
    """Exact Decimal sigmoid(z_scaled / scale) quantized to [1, _PROB_SCALE - 1]."""
    z_clamped = max(-20 * scale, min(20 * scale, z_scaled))
    with localcontext() as ctx:
        ctx.prec = 28
        z_dec = Decimal(z_clamped) / Decimal(scale)
        p_dec = Decimal(1) / (Decimal(1) + (-z_dec).exp())
        p_int = int((p_dec * Decimal(_PROB_SCALE)).to_integral_value())
    return max(1, min(_PROB_SCALE - 1, p_int))


def _logit_scaled(pos_w: int, neg_w: int, scale: int) -> int:
    """Exact Decimal log(pos_w / neg_w) * scale."""
    tot = max(1, pos_w + neg_w)
    num = max(1, min(tot - 1, pos_w))
    den = max(1, tot - num)
    with localcontext() as ctx:
        ctx.prec = 28
        r = (Decimal(num) / Decimal(den)).ln()
        return int((r * Decimal(scale)).to_integral_value())


@dataclass(frozen=True)
class IntTreeNode:
    feat_idx: int      # -1 => leaf
    threshold: int     # int64_t
    left: int          # node index
    right: int         # node index
    leaf_val: int      # int64_t


@dataclass
class IntTreeEnsemble:
    name: str
    manifest_sha256: str
    n_features: int
    bias: int
    tree_roots: List[int]
    nodes: List[IntTreeNode]

    def validate(self) -> None:
        """Step-0 UB-free validator matching C4 WF-1..WF-5 in proofreader.hpp."""
        if self.n_features <= 0 or self.n_features > NUM_SHOT_FEATURES:
            raise ValueError(f"invalid n_features={self.n_features}")
        if self.bias == INT64_MIN or self.bias > INT64_MAX or self.bias < INT64_MIN:
            raise ValueError(f"invalid bias={self.bias}")
        acc_bound = abs(self.bias)
        n_nodes = len(self.nodes)
        for root in self.tree_roots:
            if not (0 <= root < n_nodes):
                raise ValueError(f"root {root} out of range")
            color = [0] * n_nodes
            tree_max_abs = 0

            def dfs(u: int) -> None:
                nonlocal tree_max_abs
                if color[u] == 1:
                    raise ValueError("cycle detected in decision tree")
                if color[u] == 2:
                    return
                color[u] = 1
                nd = self.nodes[u]
                if nd.feat_idx == -1:
                    if nd.leaf_val == INT64_MIN or not (INT64_MIN < nd.leaf_val <= INT64_MAX):
                        raise ValueError(f"invalid leaf_val={nd.leaf_val}")
                    av = abs(nd.leaf_val)
                    if av > tree_max_abs:
                        tree_max_abs = av
                else:
                    if not (0 <= nd.feat_idx < self.n_features):
                        raise ValueError(f"feat_idx {nd.feat_idx} out of range")
                    if not (INT64_MIN <= nd.threshold <= INT64_MAX):
                        raise ValueError(f"threshold {nd.threshold} out of int64 range")
                    if not (0 <= nd.left < n_nodes and 0 <= nd.right < n_nodes):
                        raise ValueError("child index out of range")
                    dfs(nd.left)
                    dfs(nd.right)
                color[u] = 2

            dfs(root)
            if tree_max_abs > INT64_MAX - acc_bound:
                raise ValueError("cumulative L1 leaf bound exceeds INT64_MAX")
            acc_bound += tree_max_abs

    def predict_one(self, feat: Sequence[int]) -> int:
        s = int(self.bias)
        for root in self.tree_roots:
            u = root
            while True:
                nd = self.nodes[u]
                if nd.feat_idx < 0:
                    s += int(nd.leaf_val)
                    break
                u = nd.left if int(feat[nd.feat_idx]) <= int(nd.threshold) else nd.right
        return s

    def predict_batch(self, X: Sequence[Sequence[int]]) -> List[int]:
        return [self.predict_one(x) for x in X]


def _div_round_int(num: int, den: int) -> int:
    if den <= 0:
        return 0
    if num >= 0:
        return (num + den // 2) // den
    return -((-num + den // 2) // den)


def _fit_regression_tree(
    X: Sequence[Sequence[int]],
    grads: Sequence[int],
    hess: Sequence[int],
    max_depth: int,
    min_leaf: int,
    l2_reg_int: int,
    eff_scale: int,
    nodes_out: List[IntTreeNode],
    sample_idxs: List[int],
    depth: int = 0,
) -> int:
    """Deterministic exact-integer CART tree fitting with exact cross-multiplied gain."""
    g_sum = sum(grads[i] for i in sample_idxs)
    h_sum = sum(hess[i] for i in sample_idxs)
    denom_p = h_sum + l2_reg_int
    leaf_int = _div_round_int(-g_sum * eff_scale, denom_p) if denom_p > 0 else 0

    if depth >= max_depth or len(sample_idxs) < 2 * min_leaf or denom_p <= 0:
        idx = len(nodes_out)
        nodes_out.append(IntTreeNode(-1, 0, -1, -1, leaf_int))
        return idx

    n_feats = len(X[0])
    # Maximize g_l^2 / (h_l + lam) + g_r^2 / (h_r + lam) > g_sum^2 / (h_sum + lam)
    best_num = g_sum * g_sum
    best_den = denom_p
    best_feat = -1
    best_thr = 0

    for fj in range(n_feats):
        pairs = sorted((int(X[i][fj]), i) for i in sample_idxs)
        g_l = 0
        h_l = 0
        n_l = 0
        n_tot = len(pairs)
        for k in range(n_tot - 1):
            val_k, idx_k = pairs[k]
            g_l += grads[idx_k]
            h_l += hess[idx_k]
            n_l += 1
            val_next = pairs[k + 1][0]
            if val_k == val_next:
                continue
            n_r = n_tot - n_l
            if n_l < min_leaf or n_r < min_leaf:
                continue
            g_r = g_sum - g_l
            h_r = h_sum - h_l
            dl = h_l + l2_reg_int
            dr = h_r + l2_reg_int
            cand_num = g_l * g_l * dr + g_r * g_r * dl
            cand_den = dl * dr
            if cand_num * best_den > best_num * cand_den:
                best_num = cand_num
                best_den = cand_den
                best_feat = fj
                best_thr = (val_k + val_next) // 2

    if best_feat < 0:
        idx = len(nodes_out)
        nodes_out.append(IntTreeNode(-1, 0, -1, -1, leaf_int))
        return idx

    left_idxs = [i for i in sample_idxs if int(X[i][best_feat]) <= best_thr]
    right_idxs = [i for i in sample_idxs if int(X[i][best_feat]) > best_thr]
    if len(left_idxs) < min_leaf or len(right_idxs) < min_leaf:
        idx = len(nodes_out)
        nodes_out.append(IntTreeNode(-1, 0, -1, -1, leaf_int))
        return idx

    my_idx = len(nodes_out)
    nodes_out.append(IntTreeNode(best_feat, best_thr, -1, -1, 0))
    l_child = _fit_regression_tree(
        X, grads, hess, max_depth, min_leaf, l2_reg_int, eff_scale, nodes_out, left_idxs, depth + 1
    )
    r_child = _fit_regression_tree(
        X, grads, hess, max_depth, min_leaf, l2_reg_int, eff_scale, nodes_out, right_idxs, depth + 1
    )
    nodes_out[my_idx] = IntTreeNode(best_feat, best_thr, l_child, r_child, 0)
    return my_idx


def train_boosted_int_classifier(
    X: Sequence[Sequence[int]],
    y: Sequence[int],
    sample_weights: Sequence[Any] | None = None,
    *,
    name: str = "trigger",
    manifest_sha256: str = "",
    n_trees: int = 16,
    max_depth: int = 3,
    min_leaf: int = 10,
    lr: Fraction | int | str = Fraction(1, 4),
    l2_reg: Fraction | int | str = 1,
    scale: int = 10_000,
) -> IntTreeEnsemble:
    """Train a deterministic exact-integer gradient-boosted binary logistic ensemble.

    Positive score (`predict_one(x) > 0`) predicts class 1. Zero IEEE-754 floats.
    """
    n = len(X)
    if n == 0:
        raise ValueError("Empty training set")
    n_feats = len(X[0])
    sw = [_to_int_scaled(w, 100) for w in sample_weights] if sample_weights is not None else [100] * n
    pos_w = sum(sw[i] for i in range(n) if y[i])
    neg_w = sum(sw[i] for i in range(n) if not y[i])
    bias_int = _logit_scaled(pos_w, neg_w, scale)

    lr_frac = Fraction(str(lr))
    eff_scale = max(1, _div_round_int(lr_frac.numerator * scale, lr_frac.denominator))
    l2_int = max(1, _to_int_scaled(l2_reg, 100 * _PROB_SCALE))

    preds_int = [bias_int] * n
    nodes: List[IntTreeNode] = []
    roots: List[int] = []
    all_idxs = list(range(n))

    for _t in range(n_trees):
        grads: List[int] = []
        hess: List[int] = []
        for i in range(n):
            p_int = _sigmoid_scaled(preds_int[i], scale)
            w = sw[i]
            # grad scaled by 100 * _PROB_SCALE; hess scaled by 100 * _PROB_SCALE
            g_i = w * (p_int - (_PROB_SCALE if y[i] else 0))
            h_i = max(1, (w * p_int * (_PROB_SCALE - p_int)) // _PROB_SCALE)
            grads.append(g_i)
            hess.append(h_i)

        root = _fit_regression_tree(
            X, grads, hess, max_depth, min_leaf, l2_int, eff_scale, nodes, all_idxs, 0
        )
        roots.append(root)
        for i in range(n):
            u = root
            while True:
                nd = nodes[u]
                if nd.feat_idx < 0:
                    preds_int[i] += nd.leaf_val
                    break
                u = nd.left if int(X[i][nd.feat_idx]) <= nd.threshold else nd.right

    ens = IntTreeEnsemble(
        name=name,
        manifest_sha256=manifest_sha256,
        n_features=n_feats,
        bias=bias_int,
        tree_roots=roots,
        nodes=nodes,
    )
    ens.validate()
    return ens


def train_boosted_int_regressor(
    X: Sequence[Sequence[int]],
    y_val: Sequence[Any],
    sample_weights: Sequence[Any] | None = None,
    *,
    name: str = "ranker",
    manifest_sha256: str = "",
    n_trees: int = 12,
    max_depth: int = 3,
    min_leaf: int = 8,
    lr: Fraction | int | str = Fraction(1, 4),
    l2_reg: Fraction | int | str = 1,
    scale: int = 10_000,
) -> IntTreeEnsemble:
    """Train a deterministic exact-integer squared-error boosted tree ensemble."""
    n = len(X)
    if n == 0:
        raise ValueError("Empty training set")
    n_feats = len(X[0])
    sw = [_to_int_scaled(w, 100) for w in sample_weights] if sample_weights is not None else [100] * n
    yv = [_to_int_scaled(v, scale) for v in y_val]
    w_tot = max(1, sum(sw))
    bias_int = _div_round_int(sum(sw[i] * yv[i] for i in range(n)), w_tot)

    lr_frac = Fraction(str(lr))
    eff_scale = max(1, _div_round_int(lr_frac.numerator * scale, lr_frac.denominator))
    l2_int = max(1, _to_int_scaled(l2_reg, 100 * scale))

    preds_int = [bias_int] * n
    nodes: List[IntTreeNode] = []
    roots: List[int] = []
    all_idxs = list(range(n))

    for _t in range(n_trees):
        grads = [sw[i] * (preds_int[i] - yv[i]) for i in range(n)]
        hess = [sw[i] * scale for i in range(n)]
        root = _fit_regression_tree(
            X, grads, hess, max_depth, min_leaf, l2_int, eff_scale, nodes, all_idxs, 0
        )
        roots.append(root)
        for i in range(n):
            u = root
            while True:
                nd = nodes[u]
                if nd.feat_idx < 0:
                    preds_int[i] += nd.leaf_val
                    break
                u = nd.left if int(X[i][nd.feat_idx]) <= nd.threshold else nd.right

    ens = IntTreeEnsemble(
        name=name,
        manifest_sha256=manifest_sha256,
        n_features=n_feats,
        bias=bias_int,
        tree_roots=roots,
        nodes=nodes,
    )
    ens.validate()
    return ens


def export_models_cpp_header(
    models: Sequence[IntTreeEnsemble],
    manifest: Dict[str, Any],
    header_guard: str = "BOOTLOOPS_PROOFREADER_MODEL_HPP",
) -> Tuple[str, str]:
    """Export one or more validated IntTreeEnsemble models as a zero-float C++17 header.

    Returns (cpp_source_text, manifest_sha256).
    """
    manifest_bytes = json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode("utf-8")
    manifest_sha = hashlib.sha256(manifest_bytes).hexdigest()

    lines: List[str] = [
        "// Auto-generated zero-float integer decision tree model for BootLoops Proofreader.",
        f"// Training manifest SHA-256: {manifest_sha}",
        f"#ifndef {header_guard}",
        f"#define {header_guard}",
        "",
        '#include "proofreader.hpp"',
        "#include <cstdint>",
        "",
        "namespace bootloops_proofreader_model {",
        f'static constexpr const char *kManifestSha256 = "{manifest_sha}";',
        "",
    ]

    for m in models:
        m.validate()
        pfx = m.name
        roots_str = ", ".join(str(r) for r in m.tree_roots) if m.tree_roots else "0"
        lines.append(f"static constexpr int32_t {pfx}_roots[{max(1, len(m.tree_roots))}] = {{{roots_str}}};")
        lines.append(f"static constexpr bootloops_proofreader::IntTreeNode {pfx}_nodes[{max(1, len(m.nodes))}] = {{")
        if not m.nodes:
            lines.append("    {-1, 0LL, -1, -1, 0LL},")
        else:
            for nd in m.nodes:
                lines.append(
                    f"    {{{nd.feat_idx}, {nd.threshold}LL, {nd.left}, {nd.right}, {nd.leaf_val}LL}},"
                )
        lines.append("};")
        lines.append(f"static constexpr bootloops_proofreader::IntTreeModel {pfx}_model = {{")
        lines.append("    kManifestSha256,")
        lines.append(f"    {m.n_features},")
        lines.append(f"    {len(m.tree_roots)},")
        lines.append(f"    {len(m.nodes)},")
        lines.append(f"    {m.bias}LL,")
        lines.append(f"    {pfx}_roots,")
        lines.append(f"    {pfx}_nodes,")
        lines.append("};")
        lines.append("")

    lines.append("} // namespace bootloops_proofreader_model")
    lines.append(f"#endif // {header_guard}")
    lines.append("")
    return "\n".join(lines), manifest_sha


def audit_training_seeds_no_holdout(
    seed_records: Sequence[int],
    holdout_lo: int = 2660000,
    holdout_hi: int = 2729999,
) -> Tuple[bool, List[int]]:
    """Control P6 seed audit: verify zero holdout seeds appear in any training dataset."""
    bad = [s for s in seed_records if holdout_lo <= int(s) <= holdout_hi]
    return (len(bad) == 0), bad


# ==============================================================================
# PV2 Close-Out Extensions (T3, T3b, T4, Track N1/N2/N3, Claims C5 & C7)
# Strictly zero IEEE-754 floats (no float/complex literals or identifier names).
# ==============================================================================

import re as _re

ARB_TEL_ARM = "ARB_TEL"
ARB_MULTI_ARM = "ARB_MULTI"
BPOSD_ARM = "BPOSD"
RELAY_OSD_ARM = "RELAY_OSD"
SF_ARM = "SF"
WEX_ARM = "WEX"
G2_ARM = "G2"

SUPPORTED_ARMS: Tuple[str, ...] = (
    "V0",
    "V1",
    "V2",
    "VW",
    "BPOSD",
    "RELAY_OSD",
    "VAR",
    "V3",
    "ARB_TEL",
    "ARB_MULTI",
    "SF",
    "WEX",
    "G2",
    "ALL",
)

PROOFREAD_PRESETS: Dict[str, Dict[str, str]] = {
    "off": {"UHR_PROOFREAD_ENABLE": "0"},
    "ranger": {
        "UHR_TELE_PRESET": "dmem_relay_px1",
        "UHR_PROOFREAD_ENABLE": "0",
        "UHR_PROOFREAD_PROPOSERS": "frontier",
        "UHR_RANGER_TRACE": "1",
    },
    "bposd_default": {
        "UHR_PROOFREAD_ENABLE": "1",
        "UHR_PROOFREAD_ARM": "BPOSD",
        "UHR_PROOFREAD_TRIG_S2A_ONLY": "1",
        "UHR_PROOFREAD_TRIG_MIN_CL": "32",
        "UHR_HYBRID_WINDOW": "0",
    },
    "relay_osd_fallback": {
        "UHR_PROOFREAD_ENABLE": "1",
        "UHR_PROOFREAD_ARM": "RELAY_OSD",
        "UHR_PROOFREAD_NO_ARBITER": "1",
        "UHR_PROOFREAD_TRIG_S2A_ONLY": "1",
        "UHR_PROOFREAD_TRIG_MIN_CL": "32",
        "UHR_HYBRID_WINDOW": "0",
    },
    "arb_tel": {
        "UHR_PROOFREAD_ENABLE": "1",
        "UHR_PROOFREAD_ARM": "ARB_TEL",
        "UHR_PROOFREAD_TRIG_S2A_ONLY": "1",
        "UHR_PROOFREAD_TRIG_MIN_CL": "32",
        "UHR_HYBRID_WINDOW": "0",
    },
    "arb_multi": {
        "UHR_PROOFREAD_ENABLE": "1",
        "UHR_PROOFREAD_ARM": "ARB_MULTI",
        "UHR_PROOFREAD_CONCURRENT": "1",
        "UHR_PROOFREAD_PROPOSERS": "bposd,tel,relay",
        "UHR_PROOFREAD_TRIG_S2A_ONLY": "1",
        "UHR_PROOFREAD_TRIG_MIN_CL": "32",
        "UHR_HYBRID_WINDOW": "0",
    },
    "v3_portfolio": {
        "UHR_PROOFREAD_ENABLE": "1",
        "UHR_PROOFREAD_ARM": "V3",
        "UHR_PROOFREAD_TRIG_S2A_ONLY": "1",
        "UHR_PROOFREAD_TRIG_MIN_CL": "32",
        "UHR_PROOFREAD_V3_OPIN_MARGIN": "10000000",
    },
    "wex_paper_d": {
        "UHR_PROOFREAD_ENABLE": "1",
        "UHR_PROOFREAD_ARM": "WEX",
        "UHR_PROOFREAD_WEX_MODE": "2",
        "UHR_PROOFREAD_WEX_TAU": "4",
        "UHR_HYBRID_WINDOW": "0",
    },
    "sf_stage1": {
        "UHR_PROOFREAD_ENABLE": "1",
        "UHR_PROOFREAD_ARM": "SF",
        "UHR_PROOFREAD_SF_ENABLE": "1",
        "UHR_PROOFREAD_SF_POOL": "48",
        "UHR_PROOFREAD_SF_SINGLE": "48",
        "UHR_PROOFREAD_SF_PAIR": "32",
        "UHR_PROOFREAD_SF_TRIPLE": "32",
        "UHR_PROOFREAD_SF_MAX_EVALS": "224",
        "UHR_HYBRID_WINDOW": "0",
    },
    "g2_learned": {
        "UHR_PROOFREAD_ENABLE": "1",
        "UHR_PROOFREAD_ARM": "G2",
        "UHR_HYBRID_WINDOW": "0",
    },
}


def arbiter_env(
    *,
    arm: str = ARB_TEL_ARM,
    cost_log: str = "",
    feature_log: str = "",
    model_file: str = "",
    withhold_tel: bool = False,
    plant_corr: str = "",
    trig_min_cl: int = 32,
    trig_s2a_only: bool = True,
    wex_mode: int = 0,
    wex_tau: int = 4,
    sf_enable: bool = False,
    sf_max_evals: int = 224,
    no_arbiter: bool = False,
    stats: bool = True,
    concurrent: bool = True,
    proposers: Sequence[str] | None = None,
    arb_relay_n_legs: int | None = None,
    arb_relay_s_stop: int | None = None,
    arb_relay_bp_iters: int | None = None,
    arb_relay_s1_damp_milli: int | None = None,
    arb_relay_alpha_milli: int | None = None,
    arb_relay_early_s2a: int | None = None,
    arb_relay_osd_cand: int | None = None,
) -> Dict[str, str]:
    """Return zero-float environment overrides for any Proofreader arm."""
    if arm not in SUPPORTED_ARMS:
        raise ValueError(f"Unsupported Proofreader arm: {arm!r}")
    env: Dict[str, str] = {
        "UHR_PROOFREAD_ENABLE": "1",
        "UHR_PROOFREAD_ARM": arm,
        "UHR_PROOFREAD_STATS": "1" if stats else "0",
        "UHR_PROOFREAD_TRIG_S2A_ONLY": "1" if trig_s2a_only else "0",
        "UHR_PROOFREAD_TRIG_MIN_CL": str(int(trig_min_cl)),
        "UHR_HYBRID_WINDOW": "0",
    }
    if cost_log:
        env["UHR_PROOFREAD_COST_LOG"] = cost_log
    if feature_log:
        env["UHR_PROOFREAD_FEATURE_LOG"] = feature_log
    if model_file:
        env["UHR_PROOFREAD_MODEL_FILE"] = model_file
    if withhold_tel:
        env["UHR_PROOFREAD_WITHHOLD_TEL"] = "1"
    if plant_corr:
        env["UHR_PROOFREAD_PLANT_CORR"] = plant_corr
    if wex_mode:
        env["UHR_PROOFREAD_WEX_MODE"] = str(int(wex_mode))
        env["UHR_PROOFREAD_WEX_TAU"] = str(int(wex_tau))
    if sf_enable or arm == SF_ARM:
        env["UHR_PROOFREAD_SF_ENABLE"] = "1"
        env["UHR_PROOFREAD_SF_MAX_EVALS"] = str(int(sf_max_evals))
    if no_arbiter or arm == RELAY_OSD_ARM:
        env["UHR_PROOFREAD_NO_ARBITER"] = "1"
    if not concurrent:
        env["UHR_PROOFREAD_CONCURRENT"] = "0"
    if proposers is not None:
        env["UHR_PROOFREAD_PROPOSERS"] = ",".join(str(p) for p in proposers)
    for key, val in (
        ("UHR_ARB_RELAY_N_LEGS", arb_relay_n_legs),
        ("UHR_ARB_RELAY_S_STOP", arb_relay_s_stop),
        ("UHR_ARB_RELAY_BP_ITERS", arb_relay_bp_iters),
        ("UHR_ARB_RELAY_S1_DAMP_MILLI", arb_relay_s1_damp_milli),
        ("UHR_ARB_RELAY_ALPHA_MILLI", arb_relay_alpha_milli),
        ("UHR_ARB_RELAY_EARLY_S2A", arb_relay_early_s2a),
        ("UHR_ARB_RELAY_OSD_CAND", arb_relay_osd_cand),
    ):
        if val is not None:
            env[key] = str(int(val))
    return env


def _reject_json_num_token(tok: str) -> Any:
    raise ValueError(f"Non-integer JSON literal forbidden in Proofreader model/receipt: {tok!r}")


def export_models_json(
    models: Sequence[IntTreeEnsemble],
    manifest: Dict[str, Any],
    *,
    example_only: bool = False,
    is_default: bool = False,
    seed_bases_used: Sequence[int] = (),
    note: str = "",
) -> Tuple[str, str]:
    """Serialize validated IntTreeEnsemble models as strict zero-float JSON."""
    manifest_bytes = json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode("utf-8")
    manifest_sha = hashlib.sha256(manifest_bytes).hexdigest()
    payload_models: List[Dict[str, Any]] = []
    for m in models:
        m.validate()
        payload_models.append({
            "name": m.name,
            "manifest_sha256": m.manifest_sha256 or manifest_sha,
            "n_features": int(m.n_features),
            "bias": int(m.bias),
            "tree_roots": [int(r) for r in m.tree_roots],
            "nodes": [
                [int(nd.feat_idx), int(nd.threshold), int(nd.left), int(nd.right), int(nd.leaf_val)]
                for nd in m.nodes
            ],
        })
    obj: Dict[str, Any] = {
        "schema": "bootloops-proofreader-int-trees-1",
        "example_only": bool(example_only),
        "is_default": bool(is_default),
        "manifest_sha256": manifest_sha,
        "seed_bases_used": [int(s) for s in seed_bases_used],
        "note": note,
        "models": payload_models,
    }
    return json.dumps(obj, indent=2, sort_keys=True) + "\n", manifest_sha


def load_int_tree_json(text_or_path: str) -> Tuple[Dict[str, Any], Dict[str, IntTreeEnsemble]]:
    """Load and WF-1..WF-5 validate a zero-float bootloops-proofreader-int-trees-1 JSON."""
    from pathlib import Path

    p = Path(text_or_path)
    raw = p.read_text(encoding="utf-8") if (len(text_or_path) < 4096 and "\n" not in text_or_path and p.is_file()) else text_or_path
    data = json.loads(raw, parse_float=_reject_json_num_token)
    msha = str(data.get("manifest_sha256", ""))
    out: Dict[str, IntTreeEnsemble] = {}
    for md in data.get("models", []):
        nodes = [
            IntTreeNode(int(r[0]), int(r[1]), int(r[2]), int(r[3]), int(r[4]))
            for r in md["nodes"]
        ]
        ens = IntTreeEnsemble(
            name=str(md["name"]),
            manifest_sha256=str(md.get("manifest_sha256", msha)),
            n_features=int(md["n_features"]),
            bias=int(md["bias"]),
            tree_roots=[int(r) for r in md["tree_roots"]],
            nodes=nodes,
        )
        ens.validate()
        out[ens.name] = ens
    return data, out


def exact_dem_weights(mechs: Sequence[Any], scale: int = 1_000_000) -> Tuple[List[int], List[Decimal]]:
    """Promoted from pp1_verify_p7_cost.py: 80-digit Decimal DEM log-odds weights."""
    w_int: List[int] = []
    w_dec: List[Decimal] = []
    with localcontext() as ctx:
        ctx.prec = 80
        one = Decimal(1)
        half = Decimal("0.5")
        sc = Decimal(int(scale))
        for m in mechs:
            p = Decimal(str(m[0]))
            if p <= 0:
                wd = Decimal(10**9)
                wi = 10**9
            elif p >= half:
                wd = Decimal(0)
                wi = 1
            else:
                wd = ((one - p) / p).ln()
                wi = max(1, int((wd * sc).to_integral_value()))
            w_int.append(wi)
            w_dec.append(wd)
    return w_int, w_dec


def build_projected_dem_exact(mechs: Sequence[Any], n_det: int) -> List[Any] | None:
    """Promoted from pp1_verify_p7_cost.py: exact 80-digit Decimal CSS projected DEM."""
    if n_det <= 0 or not mechs:
        return None
    det_tuples: List[Tuple[int, ...]] = [tuple(sorted(int(d) for d in m[1])) for m in mechs]
    obs_vals: List[int] = [int(m[2]) for m in mechs]
    sig_set = {dt for dt in det_tuples if dt}
    by_d0: List[List[Tuple[int, ...]]] = [[] for _ in range(n_det)]
    for dt in det_tuples:
        if dt:
            by_d0[dt[0]].append(dt)

    pure = [True] * len(mechs)
    for idx, dm in enumerate(det_tuples):
        sz_m = len(dm)
        if sz_m < 2:
            continue
        dm_set = set(dm)
        for dc in by_d0[dm[0]]:
            if len(dc) >= sz_m:
                continue
            if all(d in dm_set for d in dc):
                dc_set = set(dc)
                rem = tuple(d for d in dm if d not in dc_set)
                if rem and rem in sig_set:
                    pure[idx] = False
                    break

    uf = list(range(n_det))

    def uf_find(x: int) -> int:
        r = x
        while uf[r] != r:
            r = uf[r]
        while uf[x] != r:
            p = uf[x]
            uf[x] = r
            x = p
        return r

    for idx, dm in enumerate(det_tuples):
        if not pure[idx] or len(dm) < 2:
            continue
        r0 = uf_find(dm[0])
        for d in dm[1:]:
            rb = uf_find(d)
            if rb != r0:
                uf[rb] = r0

    root_rel = [False] * n_det
    for idx, dm in enumerate(det_tuples):
        if pure[idx] and dm and obs_vals[idx] != 0:
            root_rel[uf_find(dm[0])] = True

    orig_to_rel = [-1] * n_det
    rel_nd = 0
    for d in range(n_det):
        if root_rel[uf_find(d)]:
            orig_to_rel[d] = rel_nd
            rel_nd += 1
    if rel_nd == 0 or rel_nd == n_det:
        return None

    for idx, dm in enumerate(det_tuples):
        if obs_vals[idx] != 0 and not any(orig_to_rel[d] >= 0 for d in dm):
            return None

    proj_index: Dict[Tuple[Tuple[int, ...], int], int] = {}
    proj_dets_list: List[Tuple[int, ...]] = []
    proj_obs_list: List[int] = []
    proj_prob_list: List[Decimal] = []
    with localcontext() as ctx:
        ctx.prec = 80
        two = Decimal(2)
        for idx, dm in enumerate(det_tuples):
            pd = tuple(orig_to_rel[d] for d in dm if orig_to_rel[d] >= 0)
            ov = obs_vals[idx]
            if not pd and ov == 0:
                continue
            pm = Decimal(str(mechs[idx][0]))
            key = (pd, ov)
            pos = proj_index.get(key)
            if pos is None:
                proj_index[key] = len(proj_prob_list)
                proj_dets_list.append(pd)
                proj_obs_list.append(ov)
                proj_prob_list.append(pm)
            else:
                acc = proj_prob_list[pos]
                proj_prob_list[pos] = acc + pm - two * acc * pm
    return [[format(p, "f"), list(pd), ov] for p, pd, ov in zip(proj_prob_list, proj_dets_list, proj_obs_list)]


class ExactArbiterPy:
    """Pure exact-integer Python reference arbiter matching C++ ExactArbiter (Claim C5 Form B)."""

    def __init__(self, n_det: int, n_obs: int, mechs: Sequence[Any], w_int: Sequence[int]) -> None:
        self.n_det = int(n_det)
        self.n_obs = int(n_obs)
        self.mechs = mechs
        self.n_v = len(mechs)
        if len(w_int) != self.n_v:
            raise ValueError("ExactArbiterPy: w_int length mismatch")
        acc = 0
        w_checked: List[int] = []
        for w in w_int:
            wi = int(w)
            if wi < 1:
                raise ValueError("ExactArbiterPy: non-positive integer weight W_j < 1")
            if wi > INT64_MAX - acc:
                raise ValueError("ExactArbiterPy: sum(W_j) exceeds INT64_MAX")
            acc += wi
            w_checked.append(wi)
        self.w_int = w_checked
        self.obs_mask = (1 << self.n_obs) - 1 if self.n_obs > 0 else 0
        self.mech_obs: List[int] = []
        for m in mechs:
            ov = m[2]
            if isinstance(ov, list):
                mask = 0
                for oi in ov:
                    mask |= (1 << int(oi))
                self.mech_obs.append(mask & self.obs_mask)
            else:
                self.mech_obs.append(int(ov) & self.obs_mask)

    @staticmethod
    def mod2_dedup(idxs: Sequence[int]) -> List[int]:
        s: set[int] = set()
        for raw_v in idxs:
            v = int(raw_v)
            if v in s:
                s.remove(v)
            else:
                s.add(v)
        return sorted(s)

    def evaluate(self, target_dets: Sequence[int], cand_idxs: Sequence[int]) -> Tuple[bool, int, int]:
        u = self.mod2_dedup(cand_idxs)
        par: set[int] = {int(d) for d in target_dets}
        cost = 0
        obs = 0
        for v in u:
            if not (0 <= v < self.n_v):
                return False, 0, 0
            cost += self.w_int[v]
            obs ^= self.mech_obs[v]
            for d in self.mechs[v][1]:
                di = int(d)
                if di in par:
                    par.remove(di)
                else:
                    par.add(di)
        return (len(par) == 0), cost, (obs & self.obs_mask)

    def arbitrate_candidates(
        self,
        target_dets: Sequence[int],
        candidates: Sequence[Sequence[int]],
        *,
        trigger: bool = True,
        min_margin: int = 0,
        no_arbiter: bool = False,
        base_claimed_valid: bool = True,
    ) -> Tuple[int, bool, int, int]:
        """Returns (winner_idx_or_-1, best_valid, best_cost, best_obs_mask)."""
        if not candidates:
            return -1, False, -1, 0
        best_valid = False
        best_cost = -1
        best_obs = 0
        winner = -1
        if base_claimed_valid:
            ok0, c0, o0 = self.evaluate(target_dets, candidates[0])
            if ok0:
                best_valid, best_cost, best_obs, winner = True, c0, o0, 0
        if not trigger:
            return winner, best_valid, best_cost, best_obs
        margin = int(min_margin) if int(min_margin) > 0 else 0
        for k in range(1, len(candidates)):
            ok, ck, ok_obs = self.evaluate(target_dets, candidates[k])
            if not ok:
                continue
            if no_arbiter:
                if not best_valid:
                    best_valid, best_cost, best_obs, winner = True, ck, ok_obs, k
                    break
                continue
            if not best_valid or (ck < best_cost and (best_cost - ck) > margin):
                best_valid, best_cost, best_obs, winner = True, ck, ok_obs, k
        return winner, best_valid, best_cost, best_obs


def check_acceptance_record(
    rec: Dict[str, Any],
    mechs: Sequence[Any],
    w_int: Sequence[int],
    w_dec: Sequence[Decimal],
) -> Dict[str, Any]:
    """Promoted from pp1_verify_p7_cost.py: independent P7 acceptance verifier."""
    c0_u = ExactArbiterPy.mod2_dedup([int(i) for i in rec["c0_gm"]])
    acc_u = ExactArbiterPy.mod2_dedup([int(i) for i in rec["acc_gm"]])
    det_par: set[int] = set()
    for i in c0_u:
        for d in mechs[i][1]:
            di = int(d)
            if di in det_par:
                det_par.remove(di)
            else:
                det_par.add(di)
    for i in acc_u:
        for d in mechs[i][1]:
            di = int(d)
            if di in det_par:
                det_par.remove(di)
            else:
                det_par.add(di)
    parity_ok = (len(det_par) == 0)
    c0_wi = sum(w_int[i] for i in c0_u)
    acc_wi = sum(w_int[i] for i in acc_u)
    with localcontext() as ctx:
        ctx.prec = 80
        c0_wd = sum((w_dec[i] for i in c0_u), Decimal(0))
        acc_wd = sum((w_dec[i] for i in acc_u), Decimal(0))
    int_strict_lower = (acc_wi < c0_wi)
    exact_strict_lower = (acc_wd < c0_wd)
    exact_nonincreasing = (acc_wd <= c0_wd)
    cost_match_ok = True
    if "c0_cost" in rec and "acc_cost" in rec:
        cost_match_ok = (
            abs(c0_wi - int(rec["c0_cost"])) <= max(2, len(c0_u))
            and abs(acc_wi - int(rec["acc_cost"])) <= max(2, len(acc_u))
        )
    return {
        "shot": int(rec.get("shot", -1)),
        "comp": int(rec.get("comp", -1)),
        "use_proj": bool(rec.get("use_proj", False)),
        "parity_ok": parity_ok,
        "cost_match_ok": cost_match_ok,
        "n_unmatched_dets": len(det_par),
        "c0_cost_int": int(c0_wi),
        "acc_cost_int": int(acc_wi),
        "c0_cost_logged": int(rec["c0_cost"]) if "c0_cost" in rec else -1,
        "acc_cost_logged": int(rec["acc_cost"]) if "acc_cost" in rec else -1,
        "c0_cost_dec": format(c0_wd, ".20f"),
        "acc_cost_dec": format(acc_wd, ".20f"),
        "int_strict_lower": int_strict_lower,
        "exact_strict_lower": exact_strict_lower,
        "exact_nonincreasing": exact_nonincreasing,
        "violation": (not parity_ok) or (not cost_match_ok) or (not int_strict_lower) or (not exact_nonincreasing),
    }


def verify_cost_log(dem_path: str, cost_logs: Sequence[str], scale: int = 1_000_000) -> Dict[str, Any]:
    """Run P7 audit over one or more UHR_PROOFREAD_COST_LOG JSONL files + negative control."""
    from pathlib import Path

    dem = json.loads(Path(dem_path).read_text(encoding="utf-8"), parse_float=_reject_json_num_token)
    n_det = int(dem["num_detectors"])
    mechs = dem["mechanisms"]
    w_int, w_dec = exact_dem_weights(mechs, scale=scale)
    proj_built = False
    proj_mechs: List[Any] | None = None
    proj_w_int: List[int] = []
    proj_w_dec: List[Decimal] = []

    n_records = n_checked = n_parity_fail = n_cost_mismatch = n_int_fail = n_exact_heavier = n_unverified = 0
    violations: List[Dict[str, Any]] = []
    first_valid: Dict[str, Any] | None = None
    for lp in cost_logs:
        p = Path(lp)
        if not p.is_file():
            continue
        for ln in p.read_text(encoding="utf-8").splitlines():
            if not ln.strip():
                continue
            n_records += 1
            rec = json.loads(ln, parse_float=_reject_json_num_token)
            if bool(rec.get("use_proj", False)):
                if not proj_built:
                    proj_mechs = build_projected_dem_exact(mechs, n_det)
                    if proj_mechs is not None:
                        proj_w_int, proj_w_dec = exact_dem_weights(proj_mechs, scale=scale)
                    proj_built = True
                if proj_mechs is None:
                    n_unverified += 1
                    continue
                r = check_acceptance_record(rec, proj_mechs, proj_w_int, proj_w_dec)
            else:
                r = check_acceptance_record(rec, mechs, w_int, w_dec)
            n_checked += 1
            if first_valid is None and not r["violation"]:
                first_valid = rec
            if not r["parity_ok"]:
                n_parity_fail += 1
            if not r["cost_match_ok"]:
                n_cost_mismatch += 1
            if not r["int_strict_lower"]:
                n_int_fail += 1
            if not r["exact_nonincreasing"]:
                n_exact_heavier += 1
            if r["violation"] and len(violations) < 20:
                violations.append(r)

    if first_valid is not None:
        neg = {
            "shot": -999,
            "comp": 0,
            "use_proj": bool(first_valid.get("use_proj", False)),
            "c0_gm": first_valid["acc_gm"],
            "acc_gm": first_valid["c0_gm"],
        }
        if "c0_cost" in first_valid and "acc_cost" in first_valid:
            neg["c0_cost"] = first_valid["acc_cost"]
            neg["acc_cost"] = first_valid["c0_cost"]
        if neg["use_proj"] and proj_mechs is not None:
            neg_res = check_acceptance_record(neg, proj_mechs, proj_w_int, proj_w_dec)
        else:
            neg_res = check_acceptance_record(neg, mechs, w_int, w_dec)
    else:
        neg_res = check_acceptance_record({"shot": -999, "comp": 0, "c0_gm": [], "acc_gm": [0]}, mechs, w_int, w_dec)
    neg_caught = bool(neg_res["violation"])
    ok = (
        n_parity_fail == 0
        and n_cost_mismatch == 0
        and n_int_fail == 0
        and n_exact_heavier == 0
        and n_unverified == 0
        and n_checked == n_records
        and neg_caught
    )
    return {
        "status": "PASS" if ok else "FAIL",
        "n_records": n_records,
        "n_checked": n_checked,
        "n_unverified": n_unverified,
        "n_parity_fail": n_parity_fail,
        "n_cost_mismatch": n_cost_mismatch,
        "n_int_fail": n_int_fail,
        "n_exact_heavier": n_exact_heavier,
        "neg_ctrl_heavier_caught": neg_caught,
        "violations": violations,
    }


_HEX64_RE = _re.compile(r"^[0-9a-f]{64}$")


def _strict_int(v: Any, field: str) -> int:
    if isinstance(v, bool) or not isinstance(v, int):
        raise ValueError(f"P17: {field} must be strict int, got {v!r}")
    return v


def audit_generation_hygiene(
    *,
    collection_pools: Dict[str, Sequence[Dict[str, Any]]],
    train_records_by_gen: Dict[str, Sequence[Dict[str, Any]]],
    mode_by_gen: Dict[str, str],
    source_pools_by_gen: Dict[str, Sequence[str]],
    model_sha256_by_gen: Dict[str, str],
    eval_records: Sequence[Dict[str, Any]],
    accept_records: Sequence[Dict[str, Any]],
    prior_campaign_ranges: Sequence[Tuple[int, int]] = (),
    rng_modulus: int | None = None,
) -> Tuple[bool, List[str]]:
    """Control P17 (Claim C7 Form B): certify zero leakage across Track N generations."""
    errors: List[str] = []
    if not collection_pools or not eval_records or not accept_records:
        errors.append("empty required pool (collection_pools, eval_records, or accept_records)")
        return False, errors

    def expand_intervals(recs: Sequence[Dict[str, Any]], label: str) -> List[Tuple[int, int, str, str]]:
        out: List[Tuple[int, int, str, str]] = []
        for idx, r in enumerate(recs):
            if "seed_start" not in r or "seed_end" not in r:
                errors.append(f"{label}[{idx}]: missing explicit seed_start/seed_end (seed_base-only rejected)")
                continue
            lo = _strict_int(r["seed_start"], f"{label}[{idx}].seed_start")
            hi = _strict_int(r["seed_end"], f"{label}[{idx}].seed_end")
            if lo < 0 or hi < lo:
                errors.append(f"{label}[{idx}]: invalid interval [{lo}, {hi}]")
                continue
            ns = _strict_int(r.get("num_shots", 0), f"{label}[{idx}].num_shots")
            if ns <= 0:
                errors.append(f"{label}[{idx}]: num_shots must be > 0")
            ps = r.get("noise_p_str")
            if not isinstance(ps, str) or not ps:
                errors.append(f"{label}[{idx}]: noise_p_str must be non-empty string")
                continue
            ctx = str(r.get("context_id", ""))
            offsets = r.get("derived_offsets", [0])
            if not offsets:
                errors.append(f"{label}[{idx}]: empty derived_offsets")
                continue
            for off_raw in offsets:
                off = _strict_int(off_raw, f"{label}[{idx}].derived_offsets")
                a, b = lo + off, hi + off
                if a < 0:
                    errors.append(f"{label}[{idx}]: negative shifted interval [{a}, {b}]")
                    continue
                if rng_modulus is not None:
                    mod = _strict_int(rng_modulus, "rng_modulus")
                    if mod <= 0 or b >= mod:
                        errors.append(f"{label}[{idx}]: RNG wraparound [{a}, {b}] mod {mod}")
                        continue
                out.append((a, b, ctx, ps))
        return out

    def check_intra_pool_unique(ivs: List[Tuple[int, int, str, str]], label: str) -> None:
        by_key: Dict[Tuple[str, str], List[Tuple[int, int]]] = {}
        for a, b, ctx, ps in ivs:
            by_key.setdefault((ctx, ps), []).append((a, b))
        for (ctx, ps), segs in by_key.items():
            segs.sort()
            max_hi = segs[0][1]
            for a, b in segs[1:]:
                if a <= max_hi:
                    errors.append(f"{label}: intra-pool dup ({ctx}, {ps}) overlap at {a} <= {max_hi}")
                if b > max_hi:
                    max_hi = b

    all_pools: Dict[str, List[Tuple[int, int, str, str]]] = {}
    for pname, precs in sorted(collection_pools.items()):
        ivs = expand_intervals(precs, f"pool:{pname}")
        check_intra_pool_unique(ivs, f"pool:{pname}")
        all_pools[pname] = ivs
    ev_ivs = expand_intervals(eval_records, "E_val")
    ac_ivs = expand_intervals(accept_records, "E_acc")
    check_intra_pool_unique(ev_ivs, "E_val")
    check_intra_pool_unique(ac_ivs, "E_acc")
    all_pools["E_val"] = ev_ivs
    all_pools["E_acc"] = ac_ivs

    # Global cross-pool integer seed-interval disjointness
    pool_names = sorted(all_pools.keys())
    for i in range(len(pool_names)):
        ni = pool_names[i]
        for j in range(i + 1, len(pool_names)):
            nj = pool_names[j]
            for a0, a1, _, _ in all_pools[ni]:
                for b0, b1, _, _ in all_pools[nj]:
                    if a0 <= b1 and b0 <= a1:
                        errors.append(f"cross-pool seed overlap {ni}[{a0}..{a1}] vs {nj}[{b0}..{b1}]")

    # Disjointness vs prior campaign ranges
    for p_idx, (plo, phi) in enumerate(prior_campaign_ranges):
        lo = _strict_int(plo, f"prior[{p_idx}][0]")
        hi = _strict_int(phi, f"prior[{p_idx}][1]")
        if lo < 0 or hi < lo:
            errors.append(f"prior[{p_idx}]: invalid range [{lo}, {hi}]")
            continue
        for pn, ivs in all_pools.items():
            for a0, a1, _, _ in ivs:
                if a0 <= hi and lo <= a1:
                    errors.append(f"prior-band overlap {pn}[{a0}..{a1}] vs prior[{lo}..{hi}]")

    # Check 64-hex model SHA-256 bindings and collector provenance per generation
    for gname, sha in sorted(model_sha256_by_gen.items()):
        if not isinstance(sha, str) or not _HEX64_RE.match(sha):
            errors.append(f"model_sha256[{gname}]: invalid 64-hex digest")

    for pname, precs in sorted(collection_pools.items()):
        for idx, r in enumerate(precs):
            cm = r.get("collector_model")
            cs = r.get("collector_model_sha256")
            if not cm or not cs:
                errors.append(f"pool:{pname}[{idx}]: missing collector_model/collector_model_sha256")
                continue
            exp_sha = model_sha256_by_gen.get(str(cm))
            if exp_sha is None or str(cs) != exp_sha:
                errors.append(f"pool:{pname}[{idx}]: collector provenance mismatch for {cm}")

    # Verify declared mode + source_pools + exact record multiset match
    for gname, trecs in sorted(train_records_by_gen.items()):
        mode = mode_by_gen.get(gname)
        if mode not in ("cumulative", "non_cumulative"):
            errors.append(f"gen:{gname}: invalid mode {mode!r}")
            continue
        spools = list(source_pools_by_gen.get(gname, ()))
        if not spools:
            errors.append(f"gen:{gname}: empty source_pools")
            continue
        if mode == "non_cumulative" and len(spools) != 1:
            errors.append(f"gen:{gname}: non_cumulative requires exactly 1 source pool, got {spools}")
        t_ivs = expand_intervals(trecs, f"train:{gname}")
        check_intra_pool_unique(t_ivs, f"train:{gname}")
        expected_ivs: List[Tuple[int, int, str, str]] = []
        for spn in spools:
            if spn not in collection_pools:
                errors.append(f"gen:{gname}: unknown source pool {spn!r}")
                continue
            expected_ivs.extend(all_pools[spn])
            for idx, r in enumerate(collection_pools[spn]):
                if r.get("collector_model") == gname:
                    errors.append(f"gen:{gname}: self-labeling detected in pool {spn}[{idx}]")
        if sorted(t_ivs) != sorted(expected_ivs):
            errors.append(f"gen:{gname}: train_records do not match declared source_pools {spools}")

    return (len(errors) == 0), errors
