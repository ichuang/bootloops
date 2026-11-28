"""Exact eigenvalues by the web expansion against brute-force sums over fault sets."""

import unittest
from fractions import Fraction
from itertools import combinations

from ftqc_decoders.decimal_bounds import RefusalError
from ftqc_decoders.dem import DecodingProblem, repetition_problem, toric_x_problem
from ftqc_decoders.effective_distance import run_decoder
from ftqc_decoders.web_series import exact_eigenvalue, per_round_series, walsh


def brute(problem, decoder, kappa, rates):
    """lambda by summing over every fault set."""
    M = problem.num_mechanisms
    cache = {0: 0}
    lam = Fraction(0)
    shell = [0] * (M + 1)
    for w in range(M + 1):
        for F in combinations(range(M), w):
            s = o = 0
            pr = Fraction(1)
            for i in range(M):
                if i in F:
                    s ^= problem.mech_detectors[i]
                    o ^= problem.mech_observables[i]
                    pr *= rates[i]
                else:
                    pr *= 1 - rates[i]
            if s not in cache:
                r = run_decoder(problem, s, decoder)
                cache[s] = r.observable_mask if r.converged else 0
            sign = -1 if ((o ^ cache[s]) & kappa).bit_count() & 1 else 1
            lam += sign * pr
            shell[w] += sign
    return lam, shell


def memory(d, T):
    nc = d - 1
    cols, obs = [], []
    for t in range(T + 1):
        for q in range(d):
            cols.append(sum(1 << (t * nc + c) for c in (q - 1, q) if 0 <= c < nc))
            obs.append(1 if q == 0 else 0)
    for t in range(T):
        for c in range(nc):
            cols.append((1 << (t * nc + c)) | (1 << ((t + 1) * nc + c)))
            obs.append(0)
    D = (T + 1) * nc
    rows = [sum(((cols[i] >> r) & 1) << i for i in range(len(cols))) for r in range(D)]
    return DecodingProblem.from_matrices(rows, [sum(b << i for i, b in enumerate(obs))], len(cols), name=f"rep{d}_T{T}")


class WebSeries(unittest.TestCase):
    def test_walsh_is_an_involution_up_to_scale(self):
        v = [3, -1, 4, 1, -5, 9, 2, -6]
        self.assertEqual(walsh(walsh(v)), [8 * x for x in v])

    def test_uniform_rate_against_brute_force(self):
        for prob, dec in ((repetition_problem(5), "union_find"), (toric_x_problem(2), "mwpm"), (memory(3, 1), "mwpm")):
            p = Fraction(1, 37)
            r = exact_eigenvalue(prob, dec, physical_p=p)
            lam, shell = brute(prob, dec, 1, [p] * prob.num_mechanisms)
            self.assertEqual(Fraction(r["eigenvalue"]), lam)
            self.assertEqual([int(x) for x in r["shell_sums"]], shell)
            self.assertLessEqual(Fraction(r["ler_lo"]), (1 - lam) / 2)
            self.assertLessEqual((1 - lam) / 2, Fraction(r["ler_hi"]))

    def test_own_priors_and_a_second_observable(self):
        prob = toric_x_problem(2)
        rows = list(prob.check_rows)
        rates = [Fraction(1, 11 + 3 * i) for i in range(prob.num_mechanisms)]
        two = DecodingProblem.from_matrices(rows, list(prob.observable_rows), prob.num_mechanisms, priors=rates)
        for kappa in range(1, 1 << two.num_observables):
            r = exact_eigenvalue(two, "mwpm", kappa=kappa)
            self.assertEqual(Fraction(r["eigenvalue"]), brute(two, "mwpm", kappa, rates)[0])

    def test_series_and_radius(self):
        r = exact_eigenvalue(memory(3, 2), "union_find", physical_p="1/1000", series_order=4)
        self.assertEqual(r["corrected_through_weight"], 1)
        c = [Fraction(x) for x in r["log_series_in_activity"]]
        self.assertEqual(c[1], 0)
        self.assertLess(c[2], 0)                                   # minus twice the failing pairs
        lam, shell = brute(memory(3, 2), "union_find", 1, [Fraction(1, 1000)] * 13)
        self.assertEqual(c[2], shell[2] - Fraction(13 * 12, 2))    # a_2 - C(M, 2), since a_1 = M

    def test_rate_per_round_settles_for_a_local_decoder(self):
        series = [exact_eigenvalue(memory(3, T), "union_find", physical_p="1/100", series_order=3,
                                   max_detectors=12)["log_series_in_activity"] for T in (2, 3, 4, 5)]
        r = per_round_series(series)
        self.assertGreaterEqual(r["settled_through"], 3)
        self.assertEqual([x["per_round"] for x in r["per_round_coefficients"]], ["0", "-18", "98"])

    def test_refusals(self):
        prob = toric_x_problem(3)
        with self.assertRaises(RefusalError):
            exact_eigenvalue(prob, "mwpm", physical_p="1/100", max_detectors=8)
        with self.assertRaises(RefusalError):
            exact_eigenvalue(repetition_problem(3), "mwpm", kappa=0)
        with self.assertRaises(RefusalError):
            per_round_series([["0", "1"], ["0", "2"]])


if __name__ == "__main__":
    unittest.main()
