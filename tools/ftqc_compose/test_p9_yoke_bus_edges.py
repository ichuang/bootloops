"""P9 edge tests for `yoke_bus`: every refusal fires with its own tag, every boundary value on the
accepted side is accepted, and `audit_yoke_bus` is run on planted toy codes (two one-qubit
"patches") whose answers are known by hand."""

from __future__ import annotations

import unittest
from unittest import mock

from ftqc_compose import yoke_bus as yb
from ftqc_compose.yoke_bus import YokeBusError


def _toy(axis: str, *, same=(0b11,), other=(), bars=(0b01, 0b10), dual=(0b11, 0b01), target=0b11) -> dict:
    """n = 2, w = 2: the `axis`-type checks are `same`, the other type `other`; `bars` are the
    axis-type patch logicals, `dual` the other type's (chosen so that a sub-product of `dual`
    is measured: an audit reading the wrong bars refuses)."""
    hz, hx = (list(same), list(other)) if axis == "Z" else (list(other), list(same))
    zb, xb = (list(bars), list(dual)) if axis == "Z" else (list(dual), list(bars))
    return {"n_merged": 2, "n_base": 2, "w": 2, "axis": axis, "hx_merged": hx, "hz_merged": hz,
            "z_bars": zb, "x_bars": xb, "target_ops": [target]}


class TestRefusals(unittest.TestCase):
    def _code(self, fn, *a, **kw) -> str:
        with self.assertRaises(YokeBusError) as ctx:
            fn(*a, **kw)
        return ctx.exception.code

    def test_build_bus_code(self) -> None:
        for d in (4, 1, 3.0):
            self.assertEqual(self._code(yb.build_bus_code, d, [(0, 0)], [], "Z"), "INVALID-DISTANCE")
        self.assertEqual(self._code(yb.build_bus_code, 3, [(0, 0)], [], "Y"), "INVALID-AXIS")
        self.assertEqual(self._code(yb.build_bus_code, 3, [], [], "Z"), "NO-PATCHES")
        self.assertEqual(self._code(yb.build_bus_code, 3, [(0, 0), (2, 0)], [], "Z"), "PATCH-OVERLAP")

    def test_linear(self) -> None:
        self.assertEqual(self._code(yb.linear_yoke_bus, 1, 3), "INVALID-W")
        self.assertEqual(self._code(yb.linear_yoke_bus, 2.0, 3), "INVALID-W")
        self.assertEqual(self._code(yb.linear_yoke_bus, 2, 3, bus_height=0), "INVALID-BUS-HEIGHT")
        self.assertEqual(yb.linear_yoke_bus(2, 3)["w"], 2)  # w = 2 is the smallest accepted
        self.assertEqual(yb.linear_yoke_bus(2, 3, bus_height=1)["w"], 2)  # height 1 is accepted

    def test_array_layout(self) -> None:
        self.assertEqual(self._code(yb.array_layout, 1, 3), "INVALID-W")
        self.assertEqual(self._code(yb.array_layout, 2.0, 3), "INVALID-W")
        self.assertEqual(self._code(yb.array_layout, 2, 3, strip=1), "INVALID-STRIP")  # odd but < d
        self.assertEqual(self._code(yb.array_layout, 2, 3, strip=4), "INVALID-STRIP")  # >= d but even
        self.assertEqual(yb.array_layout(2, 3)["w"], 2)
        self.assertEqual(yb.array_layout(2, 3, strip=3)["strip"], 3)  # strip = d is accepted

    def test_array_yoke_bus(self) -> None:
        self.assertEqual(self._code(yb.array_yoke_bus, 3, 3, "Z", "bicol", 0), "INVALID-W")
        self.assertEqual(self._code(yb.array_yoke_bus, 3, 3, "Z", "birow", 0), "INVALID-W")
        self.assertEqual(self._code(yb._array_z_bus, 4, 3, "diag", 0), "INVALID-LINE")
        self.assertEqual(self._code(yb.array_yoke_bus, 4, 3, "Z", "diag", 0), "INVALID-LINE")
        self.assertEqual(self._code(yb.array_yoke_bus, 4, 3, "X", "diag", 0), "INVALID-LINE")
        self.assertEqual(self._code(yb.array_yoke_bus, 4, 3, "Z", "row", 4), "INVALID-INDEX")
        self.assertEqual(self._code(yb.array_yoke_bus, 4, 3, "Z", "row", -1), "INVALID-INDEX")
        self.assertEqual(self._code(yb.array_yoke_bus, 4, 3, "Y", "row", 0), "INVALID-AXIS")
        self.assertEqual(yb.array_yoke_bus(4, 3, "Z", "row", 3)["w"], 4)  # last index accepted


class TestAuditToy(unittest.TestCase):
    def test_toy_accepted_both_axes(self) -> None:
        for axis in ("Z", "X"):
            a = yb.audit_yoke_bus(_toy(axis), distance=False)
            self.assertEqual((a["k_merged"], a["subproducts_measured"]), (1, 0))

    def test_planted_defects(self) -> None:
        cases = [
            (_toy("Z", other=(0b01,)), "MERGED-ANTICOMMUTE"),
            (_toy("Z", same=()), "MERGED-K"),
            (_toy("Z", target=0b01), "PRODUCT-NOT-MEASURED"),
            (_toy("X", target=0b01), "PRODUCT-NOT-MEASURED"),
            (_toy("Z", bars=(0b11, 0b10)), "SUBPRODUCT-MEASURED"),
            (_toy("X", bars=(0b11, 0b10)), "SUBPRODUCT-MEASURED"),
        ]
        for bc, code in cases:
            with self.assertRaises(YokeBusError) as ctx:
                yb.audit_yoke_bus(bc, distance=False)
            self.assertEqual(ctx.exception.code, code)

    def test_distance_exact_rule(self) -> None:
        # (dz, dx) as (exact, lower) pairs -> distance_exact; min_weight is called for d_z first
        def mw(exact, lower):
            return {"exact": exact, "lower": lower, "upper": lower if exact else lower + 3}

        cases = [
            ((True, 3), (False, 3), True),   # d_z exact; d_x's lower bound reaches it
            ((False, 3), (True, 3), True),
            ((True, 3), (False, 2), False),  # the smaller side (d_x) is not exact
            ((False, 2), (True, 3), False),
            ((False, 3), (False, 3), False),
            ((True, 2), (True, 3), True),
            ((True, 3), (True, 2), True),
        ]
        for (ez, lz), (ex, lx), want in cases:
            it = iter([mw(ez, lz), mw(ex, lx)])
            with mock.patch.object(yb, "min_weight", lambda *a, **k: next(it)):
                a = yb.audit_yoke_bus(_toy("Z"), distance=True)
            self.assertIs(a["distance_exact"], want, ((ez, lz), (ex, lx)))
            self.assertEqual(a["d_merged"], min(lz, lx))


if __name__ == "__main__":
    unittest.main()
