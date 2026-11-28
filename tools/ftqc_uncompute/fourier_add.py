"""Logical coherent-error budget for constant addition by truncated Fourier transforms."""

from fractions import Fraction

from ftqc_compose.stochastic import probability
from ftqc_compose.supports import fields

PI_UPPER = Fraction(22, 7)
PI_LOWER = Fraction(333, 106)


def _dimensions(width, cutoff):
    if type(width) is not int or not 1 <= width <= 512:
        raise ValueError("width must be an integer from 1 through 512")
    if type(cutoff) is not int or not 1 <= cutoff <= width:
        raise ValueError("cutoff must be an integer from 1 through width")


def _middle_units(width, cutoff, addend, wire):
    """Rounded elementary phase in integer units of 1/2^width turn."""
    bits = wire + 1
    period = 1 << bits
    residue = addend % period
    if bits > cutoff:
        step = 1 << (bits - cutoff)
        residue = ((residue + step // 2) // step * step) % period
    return residue << (width - bits)


def fourier_gates(width, cutoff, addend):
    """Yield (opcode, wires, signed phase units) in execution order, low bit first.

    The phase is measured in 1/2^width turns. Reversal permutations cancel by
    assigning each middle rotation to its reversed wire.
    """
    _dimensions(width, cutoff)
    if type(addend) is not int or not 0 <= addend < 1 << width:
        raise ValueError("addend must be an unsigned width-bit integer")
    for high in reversed(range(width)):
        yield "H", (high,), 0
        for low in range(high - 1, max(-1, high - cutoff), -1):
            yield "CP", (high, low), 1 << (width - (high - low + 1))
    for wire in range(width):
        phase = _middle_units(width, cutoff, addend, wire)
        if phase:
            yield "P", (wire,), phase
    for high in range(width):
        for low in range(max(0, high - cutoff + 1), high):
            yield "CP", (high, low), -(1 << (width - (high - low + 1)))
        yield "H", (high,), 0


def _error_bounds(width, cutoff):
    omitted = width - cutoff
    if omitted == 0:
        return Fraction(0), Fraction(0), Fraction(0)
    resolution = Fraction(1, 1 << cutoff)
    transform = PI_UPPER * resolution * (omitted - 1 + Fraction(1, 1 << omitted))
    # d_k = dist(a/2^k,Z). Given d_k, the larger possible next distance
    # is (1-d_k)/2. The maximizing alternating low bits take it every time.
    max_sum = Fraction(omitted, 3) + (1 - Fraction(-1, 2)**omitted) / 9
    middle = PI_UPPER * resolution * max_sum
    # For a=1 and x=0, the two compared Fourier product states differ on
    # exactly digit b+1. The trace distance is sin(pi/2^b).
    theta_upper = PI_UPPER * resolution
    witness = max(2 * resolution, PI_LOWER * resolution * (1 - theta_upper**2 / 6))
    return transform, middle, witness


def fourier_result(spec):
    fields(spec, "kind", "width", "cutoff", "target")
    if spec["kind"] != "fourier-add":
        raise ValueError("expected kind fourier-add")
    width, cutoff = spec["width"], spec["cutoff"]
    _dimensions(width, cutoff)
    target = probability(spec["target"])
    transform, middle, witness = _error_bounds(width, cutoff)
    upper = min(Fraction(1), 2 * transform + middle)
    control_count = (cutoff - 1) * (2 * width - cutoff)
    # The low-bit pattern 10101... has every rounded middle angle nonzero.
    count_witness = sum(1 << i for i in range(0, width, 2))
    size = 1 << width
    deviation_units = 0
    for wire in range(width):
        phase = _middle_units(width, cutoff, count_witness, wire)
        if not phase:
            raise ArithmeticError("middle-phase count witness failed")
        exact = (count_witness << (width - 1 - wire)) % size
        deviation_units += min((phase - exact) % size, (exact - phase) % size)
    if PI_UPPER * Fraction(deviation_units, size) != middle:
        raise ArithmeticError("middle-phase rounding witness failed")
    return dict(
        kind="fourier-add", status="proved", scope="logical Fourier approximation", width=width, cutoff=cutoff, target=str(target),
        action="x <- (x+a) mod 2^width", classical_addends_covered=1 << width,
        metric="half diamond distance, arbitrary quantum data and reference",
        middle_rounding="nearest multiple of 2^-cutoff turns, ties upward",
        transform_upper_each=str(transform), both_transforms_upper=str(2 * transform),
        middle_phase_upper=str(middle), worst_middle_absolute_turns=str(middle / PI_UPPER),
        logical_upper=str(upper),
        target_achieved=upper < target, remaining_budget=str(max(0, target - upper)),
        witness_lower=str(witness), witness_excludes_strict_target=witness >= target,
        logical_gates=dict(H=2 * width, CP=control_count, P_max=width,
                           rotation_max=control_count + width, middle_count_addend=count_witness,
                           swaps=0, scratch=0),
        full_physical_adder_certified=False,
        physical_requirements=["rotation synthesis and delivery", "storage and routing",
                               "encoded gates, recovery, and a scheduled noise bound"])
