"""Exact rational and clock/qubit unit system for FTQL (zero floats, zero ast.Div)."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import sys
from typing import Any

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def reject_floats(obj: Any, path: str = "ftql") -> None:
    """Reject any IEEE-754 float or complex value recursively."""
    if isinstance(obj, (float, complex)):
        raise ValueError(f"FLOAT-FORBIDDEN: {path}: IEEE-754 float {obj!r} is forbidden")
    if isinstance(obj, dict):
        for k, v in obj.items():
            reject_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            reject_floats(item, f"{path}[{idx}]")


def exact_fraction(val: Any, label: str = "value") -> Fraction:
    """Convert int, Fraction, Rat, or exact decimal/rational string to Fraction without float."""
    if isinstance(val, (float, complex)) or isinstance(val, bool):
        raise ValueError(f"FLOAT-FORBIDDEN: {label}: invalid numeric type {type(val).__name__}")
    if isinstance(val, Rat):
        return val.value
    if isinstance(val, Fraction):
        return val
    if type(val) is int:
        return Fraction(val, 1)
    if isinstance(val, str):
        s = val.strip()
        if not s:
            raise ValueError(f"INVALID-RATIONAL: {label}: empty string")
        try:
            return Fraction(s)
        except Exception as exc:
            raise ValueError(f"INVALID-RATIONAL: {label}: {val!r} ({exc})") from exc
    raise ValueError(f"INVALID-RATIONAL: {label}: expected exact int, str, or Rat, got {val!r}")


def rat_str(val: Any) -> str:
    """Serialize an exact rational cleanly as '0', 'n', or 'num/den'."""
    f = exact_fraction(val, "rat_str")
    if f == 0:
        return "0"
    if f.denominator == 1:
        return str(f.numerator)
    return f"{f.numerator}/{f.denominator}"


def ceil_div(num: int, den: int) -> int:
    """Exact integer ceiling division for positive integer denominator."""
    if isinstance(num, bool) or isinstance(den, bool) or type(num) is not int or type(den) is not int:
        raise ValueError("ceil_div requires exact integer arguments")
    if den <= 0:
        raise ValueError(f"ceil_div requires positive denominator, got {den}")
    return (num + den - 1) // den


def floor_div(num: int, den: int) -> int:
    """Exact integer floor division."""
    if isinstance(num, bool) or isinstance(den, bool) or type(num) is not int or type(den) is not int:
        raise ValueError("floor_div requires exact integer arguments")
    if den == 0:
        raise ZeroDivisionError("integer division by zero")
    return num // den


def exact_pos_int(val: Any, label: str = "int") -> int:
    if isinstance(val, bool) or type(val) is not int or val < 1:
        raise ValueError(f"INVALID-INT: {label}: expected integer >= 1, got {val!r}")
    return val


def exact_nonneg_int(val: Any, label: str = "int") -> int:
    if isinstance(val, bool) or type(val) is not int or val < 0:
        raise ValueError(f"INVALID-INT: {label}: expected integer >= 0, got {val!r}")
    return val


@dataclass(frozen=True)
class Rat:
    """Exact immutable rational number disallowing `/` operator directly in FTQL."""

    value: Fraction

    def __init__(self, num: Any, den: Any = None):
        if den is None:
            object.__setattr__(self, "value", exact_fraction(num, "rat"))
        else:
            if isinstance(num, bool) or isinstance(den, bool) or type(num) is not int or type(den) is not int:
                raise ValueError(f"INVALID-RATIONAL: rat(num, den) requires exact integers, got ({num!r}, {den!r})")
            if den <= 0:
                raise ValueError(f"INVALID-RATIONAL: rat denominator must be > 0, got {den}")
            object.__setattr__(self, "value", Fraction(num, den))

    def to_json(self) -> str:
        return rat_str(self.value)

    def _coerce(self, other: Any) -> Fraction:
        return exact_fraction(other, "Rat operand")

    def __add__(self, other: Any) -> Rat:
        return Rat(self.value + self._coerce(other))

    def __radd__(self, other: Any) -> Rat:
        return Rat(self._coerce(other) + self.value)

    def __sub__(self, other: Any) -> Rat:
        return Rat(self.value - self._coerce(other))

    def __rsub__(self, other: Any) -> Rat:
        return Rat(self._coerce(other) - self.value)

    def __mul__(self, other: Any) -> Rat:
        return Rat(self.value * self._coerce(other))

    def __rmul__(self, other: Any) -> Rat:
        return Rat(self._coerce(other) * self.value)

    def __truediv__(self, other: Any) -> Rat:
        raise ValueError("DIV-FORBIDDEN: '/' division on Rat is forbidden; use exact_inv or integer '//'")

    def __rtruediv__(self, other: Any) -> Rat:
        raise ValueError("DIV-FORBIDDEN: '/' division is forbidden")

    def __neg__(self) -> Rat:
        return Rat(-self.value)

    def __pos__(self) -> Rat:
        return self

    def __abs__(self) -> Rat:
        return Rat(abs(self.value))

    def __lt__(self, other: Any) -> bool:
        return self.value < self._coerce(other)

    def __le__(self, other: Any) -> bool:
        return self.value <= self._coerce(other)

    def __gt__(self, other: Any) -> bool:
        return self.value > self._coerce(other)

    def __ge__(self, other: Any) -> bool:
        return self.value >= self._coerce(other)

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, (Ticks, Rounds, Qubits)) or other is None:
            return False
        if isinstance(other, (Rat, Fraction, int)) and not isinstance(other, bool):
            return self.value == self._coerce(other)
        return False

    def __hash__(self) -> int:
        return hash(self.value)

    def __repr__(self) -> str:
        return f"rat({self.value.numerator}, {self.value.denominator})"


@dataclass(frozen=True)
class Ticks:
    """Physical tick duration (`clock_kappa = 1`)."""

    count: int

    def __init__(self, count: Any):
        object.__setattr__(self, "count", exact_nonneg_int(count, "ticks"))

    def __add__(self, other: Any) -> Ticks:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot add Ticks and Rounds without rounds_to_ticks()")
        if isinstance(other, Ticks):
            return Ticks(self.count + other.count)
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __sub__(self, other: Any) -> Ticks:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot subtract Rounds from Ticks")
        if isinstance(other, Ticks):
            return Ticks(exact_nonneg_int(self.count - other.count, "ticks_diff"))
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __mul__(self, other: Any) -> Ticks:
        return Ticks(self.count * exact_nonneg_int(other, "ticks scalar"))

    def __rmul__(self, other: Any) -> Ticks:
        return Ticks(exact_nonneg_int(other, "ticks scalar") * self.count)

    def __lt__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            return self.count < other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __le__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            return self.count <= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __gt__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            return self.count > other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __ge__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            return self.count >= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks and Rounds")
        return isinstance(other, Ticks) and self.count == other.count

    def __repr__(self) -> str:
        return f"ticks({self.count})"


@dataclass(frozen=True)
class Rounds:
    """Syndrome/surface code round duration (`default kappa = 6 physical ticks/round`)."""

    count: int
    kappa: int = 6

    def __init__(self, count: Any, kappa: Any = 6):
        object.__setattr__(self, "count", exact_nonneg_int(count, "rounds"))
        object.__setattr__(self, "kappa", exact_pos_int(kappa, "rounds.kappa"))

    def __add__(self, other: Any) -> Rounds:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot add Rounds and Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return Rounds(self.count + other.count, self.kappa)
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __sub__(self, other: Any) -> Rounds:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot subtract Ticks from Rounds")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return Rounds(exact_nonneg_int(self.count - other.count, "rounds_diff"), self.kappa)
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __mul__(self, other: Any) -> Rounds:
        return Rounds(self.count * exact_nonneg_int(other, "rounds scalar"), self.kappa)

    def __rmul__(self, other: Any) -> Rounds:
        return Rounds(exact_nonneg_int(other, "rounds scalar") * self.count, self.kappa)

    def __lt__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return self.count < other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __le__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return self.count <= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __gt__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return self.count > other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __ge__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return self.count >= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds and Ticks")
        return isinstance(other, Rounds) and self.count == other.count and self.kappa == other.kappa

    def __repr__(self) -> str:
        return f"rounds({self.count})" if self.kappa == 6 else f"rounds({self.count}, kappa={self.kappa})"


@dataclass(frozen=True)
class Qubits:
    """Physical qubit count wrapper."""

    count: int

    def __init__(self, count: Any):
        object.__setattr__(self, "count", exact_nonneg_int(count, "qubits"))

    def __add__(self, other: Any) -> Qubits:
        if isinstance(other, Qubits):
            return Qubits(self.count + other.count)
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {other!r}")

    def __mul__(self, other: Any) -> Qubits:
        return Qubits(self.count * exact_nonneg_int(other, "qubits scalar"))

    def __rmul__(self, other: Any) -> Qubits:
        return Qubits(exact_nonneg_int(other, "qubits scalar") * self.count)

    def __lt__(self, other: Any) -> bool:
        if isinstance(other, Qubits):
            return self.count < other.count
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {other!r}")

    def __le__(self, other: Any) -> bool:
        if isinstance(other, Qubits):
            return self.count <= other.count
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {other!r}")

    def __repr__(self) -> str:
        return f"qubits({self.count})"


def rat(num: Any, den: Any = None) -> Rat:
    return Rat(num, den)


def ticks(n: Any) -> Ticks:
    return Ticks(n)


def rounds(r: Any, kappa: Any = 6) -> Rounds:
    return Rounds(r, kappa=kappa)


def qubits(q: Any) -> Qubits:
    return Qubits(q)


def rounds_to_ticks(dur: Any, kappa: Any = None) -> Ticks:
    """Explicitly convert Rounds (or Ticks) to physical Ticks."""
    if isinstance(dur, Ticks):
        return dur
    if isinstance(dur, Rounds):
        use_k = dur.kappa if kappa is None else exact_pos_int(kappa, "kappa")
        return Ticks(dur.count * use_k)
    raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks or Rounds, got {dur!r}")


def ticks_to_int(dur: Any) -> int:
    """Extract integer physical ticks; refuses raw unconverted Rounds."""
    if isinstance(dur, Rounds):
        raise ValueError("MIXED-CLOCK-UNIT: expected Ticks, got unconverted Rounds (wrap with rounds_to_ticks())")
    if isinstance(dur, Ticks):
        return dur.count
    if isinstance(dur, int) and not isinstance(dur, bool) and dur >= 0:
        return dur
    raise ValueError(f"INVALID-CLOCK-VALUE: expected Ticks or nonnegative int, got {dur!r}")


def rounds_to_int(dur: Any) -> int:
    """Extract integer code rounds; refuses Ticks."""
    if isinstance(dur, Ticks):
        raise ValueError("MIXED-CLOCK-UNIT: expected Rounds, got Ticks")
    if isinstance(dur, Rounds):
        return dur.count
    if isinstance(dur, int) and not isinstance(dur, bool) and dur >= 0:
        return dur
    raise ValueError(f"INVALID-CLOCK-VALUE: expected Rounds or nonnegative int, got {dur!r}")


def qubits_to_int(val: Any) -> int:
    if isinstance(val, Qubits):
        return val.count
    if isinstance(val, int) and not isinstance(val, bool) and val >= 0:
        return val
    raise ValueError(f"INVALID-QUBITS-VALUE: expected Qubits or nonnegative int, got {val!r}")
