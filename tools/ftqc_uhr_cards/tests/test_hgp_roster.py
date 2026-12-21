from ftqc_codes import gf2
from ftqc_uhr_cards.uhr_cards import _hgp_cyclic_seed, UHR_ROSTER

def test_hgp_cyclic_roster_dimensions():
    for name, n, offsets in [("HGP450", 15, (0, 3, 4)), ("HGP882", 21, (0, 1, 5))]:
        code = _hgp_cyclic_seed(n, offsets, name)
        assert code.n == UHR_ROSTER[name]["n"]
        assert code.n - gf2.rank(code.hx) - gf2.rank(code.hz) == UHR_ROSTER[name]["k"]
        assert all((x & z).bit_count() % 2 == 0 for x in code.hx for z in code.hz)
