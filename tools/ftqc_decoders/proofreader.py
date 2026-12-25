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


ARB_TEL_ARM = "ARB_TEL"
BPOSD_ARM = "BPOSD"


def arbiter_env(
    *,
    arm: str = ARB_TEL_ARM,
    cost_log: str = "",
    withhold_tel: bool = False,
    plant_corr: str = "",
    trig_min_cl: int = 32,
    trig_s2a_only: bool = True,
    stats: bool = True,
) -> Dict[str, str]:
    """Return zero-float environment overrides for Proofreader BPOSD/ARB_TEL arms."""
    if arm not in (ARB_TEL_ARM, BPOSD_ARM):
        raise ValueError(f"Unsupported arbiter arm: {arm!r}")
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
    if withhold_tel:
        env["UHR_PROOFREAD_WITHHOLD_TEL"] = "1"
    if plant_corr:
        env["UHR_PROOFREAD_PLANT_CORR"] = plant_corr
    return env
