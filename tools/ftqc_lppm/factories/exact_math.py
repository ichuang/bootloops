"""Exact zero-float, zero-ast.Div rational, cyclotomic Q(omega_8), & JSON hygiene core."""
from __future__ import annotations

import ast
from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
import gzip
import json
from math import comb
from pathlib import Path
from typing import Any, Dict, Iterable, List, Sequence, Tuple


DECIMAL_PREC = 80


def _reject_float_token(tok: str) -> Any:
    raise ValueError(f"IEEE-754 float/special literal {tok!r} forbidden under P0 gate")


def parse_exact_fraction(value: Any) -> Fraction:
    """Parse int, Fraction, or exact string into Fraction, strictly rejecting float."""
    if isinstance(value, Fraction):
        return value
    if type(value) is int:
        return Fraction(value, 1)
    if isinstance(value, str):
        s = value.strip()
        if not s:
            raise ValueError("Empty string cannot be parsed as exact Fraction")
        if "/" in s:
            num_s, den_s = s.split("/", 1)
            den_i = int(den_s.strip())
            if den_i == 0:
                raise ZeroDivisionError("Denominator cannot be zero")
            return Fraction(int(num_s.strip()), den_i)
        return Fraction(Decimal(s))
    raise TypeError(f"Unsupported type for exact Fraction (float forbidden): {type(value)!r}")


def frac_div(num: Any, den: Any) -> Fraction:
    """Exact rational division num / den without using ast.Div (`/`)."""
    nf = parse_exact_fraction(num)
    df = parse_exact_fraction(den)
    if df == 0:
        raise ZeroDivisionError("Division by zero in frac_div")
    return nf * Fraction(df.denominator, df.numerator)


def pow_frac(base: Fraction, exp: int) -> Fraction:
    """Exact integer power of a Fraction without floats."""
    if exp == 0:
        return Fraction(1, 1)
    if exp < 0:
        if base == 0:
            raise ZeroDivisionError("Zero raised to negative power")
        return Fraction(base.denominator, base.numerator) ** (-exp)
    return base ** exp


def frac_to_dec_str(value: Any, digits: int = 80, *, rounding: str = "down") -> str:
    """Format exact Fraction into decimal string with `digits` decimal places using integer //."""
    if type(digits) is not int or digits < 0:
        raise ValueError(f"digits must be int >= 0, got {digits!r}")
    f = parse_exact_fraction(value)
    sign = "-" if f < 0 else ""
    af = -f if f < 0 else f
    scale = 10 ** digits
    num = af.numerator * scale
    den = af.denominator
    q, rem = divmod(num, den)
    want_up = (rounding == "up" and f >= 0) or (rounding == "down" and f < 0)
    if rounding not in ("down", "up", "nearest"):
        raise ValueError(f"Unknown rounding mode {rounding!r}")
    if rounding == "up" and rem and f > 0:
        q += 1
    elif rounding == "down" and rem and f < 0:
        q += 1
    elif rounding == "nearest" and rem:
        if 2 * rem >= den:
            q += 1
    elif want_up and rem and f == 0:
        pass
    if digits == 0:
        return f"{sign}{q}" if q else "0"
    ip, fp = divmod(q, scale)
    frac_s = str(fp).rjust(digits, "0")
    return f"{sign}{ip}.{frac_s}"


def frac_to_dec80(value: Any, *, rounding: str = ROUND_CEILING) -> Decimal:
    """Convert exact Fraction to 80-digit Decimal without ast.Div."""
    f = parse_exact_fraction(value)
    if f == 0:
        return Decimal(0)
    ctx = Context(prec=DECIMAL_PREC, rounding=rounding)
    guard = Context(prec=DECIMAL_PREC + 24, rounding=rounding)
    return ctx.plus(guard.divide(Decimal(f.numerator), Decimal(f.denominator)))


def reject_float_json_load(path: str | Path) -> Any:
    """Load JSON or .json.gz strictly refusing IEEE-754 float/NaN/Inf literals."""
    p = Path(path)
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", encoding="utf-8") as fh:
        data = json.load(fh, parse_float=_reject_float_token, parse_constant=_reject_float_token)
    _assert_no_floats_in_obj(data, str(p))
    return data


def _assert_no_floats_in_obj(obj: Any, loc: str = "root") -> None:
    if isinstance(obj, (float, complex)):
        raise ValueError(f"Forbidden IEEE-754 float/complex at {loc}: {obj!r}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _assert_no_floats_in_obj(v, f"{loc}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            _assert_no_floats_in_obj(v, f"{loc}[{i}]")


def dump_json_strict(obj: Any, path: str | Path, *, gzip_out: bool = False) -> None:
    """Serialize JSON strictly refusing any float/complex inside `obj`."""
    _assert_no_floats_in_obj(obj, str(path))
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if gzip_out or p.suffix == ".gz":
        with gzip.GzipFile(filename=str(p), mode="wb", mtime=0) as gz:
            gz.write(text.encode("utf-8"))
    else:
        p.write_text(text, encoding="utf-8")


def ast_zero_float_div_audit(pkg_dir: str | Path) -> Dict[str, Any]:
    """Scan every `.py` file under `pkg_dir` for float/complex literals/calls and ast.Div nodes."""
    root = Path(pkg_dir)
    py_files = sorted(root.rglob("*.py"))
    violations: List[Dict[str, Any]] = []
    for pf in py_files:
        tree = ast.parse(pf.read_text(encoding="utf-8"), filename=str(pf))
        rel = str(pf.relative_to(root))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                violations.append({"file": rel, "line": node.lineno, "kind": "float_or_complex_literal"})
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                violations.append({"file": rel, "line": node.lineno, "kind": f"call_{node.func.id}"})
            elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
                violations.append({"file": rel, "line": getattr(node, "lineno", 0), "kind": "ast_Div"})
            elif isinstance(node, ast.Div):
                violations.append({"file": rel, "line": 0, "kind": "ast_Div"})
    if violations:
        raise ValueError(f"P0 AST audit failed with {len(violations)} violations: {violations[:5]}")
    return {"checked_files": len(py_files), "violations": 0}


def exact_poly_mul(a: Sequence[Any], b: Sequence[Any], *, mod_degree: int | None = None) -> List[Fraction]:
    """Exact polynomial product over Fraction (truncated to <= mod_degree if set)."""
    fa = [parse_exact_fraction(x) for x in a]
    fb = [parse_exact_fraction(x) for x in b]
    if not fa or not fb:
        return []
    deg = (len(fa) + len(fb) - 2) if mod_degree is None else min(len(fa) + len(fb) - 2, mod_degree)
    out = [Fraction(0, 1)] * (deg + 1)
    for i, ca in enumerate(fa):
        if ca == 0:
            continue
        limit = min(len(fb), deg - i + 1)
        for j in range(limit):
            out[i + j] += ca * fb[j]
    return out


def exact_eval_from_enumerator(weights: Sequence[int], n: int, p: Any) -> Fraction:
    """Evaluate sum_w A_w p^w (1-p)^{n-w} exactly in Fraction."""
    pf = parse_exact_fraction(p)
    qf = Fraction(1, 1) - pf
    total = Fraction(0, 1)
    for w, aw in enumerate(weights):
        if aw:
            total += Fraction(int(aw), 1) * pow_frac(pf, w) * pow_frac(qf, n - w)
    return total


def binomial_tail_sum(n: int, d_min: int, p: Any) -> Fraction:
    """Exact binomial tail sum_{w >= d_min} C(n, w) p^w (1-p)^{n-w}."""
    pf = parse_exact_fraction(p)
    qf = Fraction(1, 1) - pf
    total = Fraction(0, 1)
    for w in range(d_min, n + 1):
        total += Fraction(comb(n, w), 1) * pow_frac(pf, w) * pow_frac(qf, n - w)
    return total


@dataclass(frozen=True)
class QOmega8:
    """Exact element of Q(omega_8) where omega = exp(i*pi/4) and omega^4 = -1."""

    c: Tuple[Fraction, Fraction, Fraction, Fraction]

    @classmethod
    def zero(cls) -> QOmega8:
        z = Fraction(0, 1)
        return cls((z, z, z, z))

    @classmethod
    def one(cls) -> QOmega8:
        z = Fraction(0, 1)
        return cls((Fraction(1, 1), z, z, z))

    @classmethod
    def omega(cls, power: int = 1) -> QOmega8:
        k = power & 7
        sgn = Fraction(-1, 1) if (k & 4) else Fraction(1, 1)
        idx = k & 3
        vals = [Fraction(0, 1)] * 4
        vals[idx] = sgn
        return cls((vals[0], vals[1], vals[2], vals[3]))

    @classmethod
    def inv_sqrt2(cls) -> QOmega8:
        # 1/sqrt(2) = (omega - omega^3) / 2
        z = Fraction(0, 1)
        return cls((z, Fraction(1, 2), z, Fraction(-1, 2)))

    @classmethod
    def from_int(cls, v: int) -> QOmega8:
        z = Fraction(0, 1)
        return cls((Fraction(int(v), 1), z, z, z))

    @classmethod
    def from_fraction(cls, v: Fraction) -> QOmega8:
        z = Fraction(0, 1)
        return cls((v, z, z, z))

    def __add__(self, other: QOmega8) -> QOmega8:
        return QOmega8((
            self.c[0] + other.c[0],
            self.c[1] + other.c[1],
            self.c[2] + other.c[2],
            self.c[3] + other.c[3],
        ))

    def __sub__(self, other: QOmega8) -> QOmega8:
        return QOmega8((
            self.c[0] - other.c[0],
            self.c[1] - other.c[1],
            self.c[2] - other.c[2],
            self.c[3] - other.c[3],
        ))

    def __neg__(self) -> QOmega8:
        return QOmega8((-self.c[0], -self.c[1], -self.c[2], -self.c[3]))

    def scale_frac(self, f: Fraction) -> QOmega8:
        return QOmega8((self.c[0] * f, self.c[1] * f, self.c[2] * f, self.c[3] * f))

    def __mul__(self, other: QOmega8) -> QOmega8:
        a = self.c
        b = other.c
        res = [Fraction(0, 1)] * 4
        for i in range(4):
            ai = a[i]
            if ai == 0:
                continue
            for j in range(4):
                bj = b[j]
                if bj == 0:
                    continue
                s = i + j
                if s < 4:
                    res[s] += ai * bj
                else:
                    res[s - 4] -= ai * bj
        return QOmega8((res[0], res[1], res[2], res[3]))

    def conj(self) -> QOmega8:
        # conj(omega^k) = omega^{-k} => w0->w0, w1->-w3, w2->-w2, w3->-w1
        return QOmega8((self.c[0], -self.c[3], -self.c[2], -self.c[1]))

    def norm_sq_qsqrt2(self) -> Tuple[Fraction, Fraction]:
        """Exact real squared norm (a, b) representing a + b*sqrt(2) in Q(sqrt(2)) <= Q(omega_8)."""
        prod = self * self.conj()
        if prod.c[2] != 0 or (prod.c[1] + prod.c[3]) != 0:
            raise AssertionError(f"Non-real norm_sq: {prod}")
        # omega_8 - omega_8^3 = sqrt(2), so prod.c[1]*w + (-prod.c[1])*w^3 = prod.c[1] * sqrt(2)
        return prod.c[0], prod.c[1]

    def norm_sq(self) -> Fraction:
        a, b = self.norm_sq_qsqrt2()
        if b != 0:
            raise AssertionError(f"Irrational Q(sqrt(2)) norm_sq: {a} + {b}*sqrt(2)")
        return a

    def is_zero(self) -> bool:
        return self.c[0] == 0 and self.c[1] == 0 and self.c[2] == 0 and self.c[3] == 0


def div_qsqrt2(
    num: Tuple[Fraction, Fraction],
    den: Tuple[Fraction, Fraction],
) -> Tuple[Fraction, Fraction]:
    """Exact division (a + b*sqrt(2)) / (c + d*sqrt(2)) inside Q(sqrt(2))."""
    a, b = num
    c, d = den
    norm_d = (c * c) - (2 * d * d)
    if norm_d == 0:
        raise ZeroDivisionError("Zero denominator in Q(sqrt(2))")
    return frac_div((a * c) - (2 * b * d), norm_d), frac_div((b * c) - (a * d), norm_d)
