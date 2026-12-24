import unittest
from fractions import Fraction
from itertools import product

from discretetvlab.core import (
    catalan,
    cyclic_distribution,
    cyclic_variation,
    defect_leading,
    defect_poly,
    defect_prob,
    distribution,
    distribution_bruteforce,
    edge_mean,
    joint_runs_defect,
    lah,
    moment_poly,
    moments,
    moments_unequal,
    occupancy,
    poly_eval,
    runs,
    total_variation,
)


class TestDistribution(unittest.TestCase):
    def test_dp_matches_bruteforce(self):
        for N in range(1, 6):
            for n in range(1, 8):
                self.assertEqual(distribution(N, n),
                                 distribution_bruteforce(N, n))

    def test_total_counts(self):
        for N, n in ((3, 10), (6, 7), (5, 12)):
            self.assertEqual(sum(distribution(N, n).values()), n ** N)

    def test_max_d_is_2N_for_n_at_least_3(self):
        for N in range(1, 7):
            for n in range(3, 10):
                self.assertEqual(max(distribution(N, n)), 2 * N)

    def test_single_cell(self):
        self.assertEqual(distribution(4, 1), {0: 1})

    def test_known_moments(self):
        mean, m2, var = moments(3, 10)
        self.assertEqual(mean, Fraction(1107, 250))
        self.assertEqual(var, Fraction(96051, 62500))
        self.assertEqual(m2, var + mean * mean)

    def test_edge_mean_consistency(self):
        # E[d] = (n-1) * E|X-Y| by symmetry of adjacent pairs.
        for N, n in ((4, 5), (5, 8), (6, 10)):
            self.assertEqual(moments(N, n)[0], (n - 1) * edge_mean(N, n))


class TestMomentPolynomials(unittest.TestCase):
    def test_degrees_and_verification(self):
        for N in range(1, 8):
            for which, deg in (("mean", N), ("m2", N), ("var", 2 * N)):
                coef, ok = moment_poly(N, which)
                self.assertTrue(ok, (N, which))
                self.assertEqual(len(coef) - 1, deg)
                self.assertNotEqual(coef[deg], 0)

    def test_mean_top_coefficient_catalan(self):
        for N in range(2, 9):
            coef, _ = moment_poly(N, "mean")
            self.assertEqual(coef[N], (-1) ** N * 2 * N * catalan(N - 1))

    def test_mean_constant_and_linear(self):
        for N in range(1, 8):
            coef, _ = moment_poly(N, "mean")
            self.assertEqual(coef[0], 2 * N)
            self.assertEqual(coef[1], -2 * N * N)

    def test_var_structure(self):
        for N in range(1, 8):
            coef, _ = moment_poly(N, "var")
            mean_coef, _ = moment_poly(N, "mean")
            self.assertEqual(coef[0], 0)
            self.assertEqual(coef[1], 2 * (2 * N) * (2 * N - 1) // 2)
            self.assertEqual(coef[2 * N], -mean_coef[N] ** 2)
            self.assertTrue(all(c.denominator == 1 for c in coef))

    def test_m2_coefficient_quadratic_in_N(self):
        from math import comb

        from discretetvlab.core import interpolate
        for k in range(2, 6):
            Ns = list(range(k, k + 6))
            vals = [moment_poly(N, "m2")[0][k] / (8 * comb(N, k)) for N in Ns]
            quad = interpolate([Fraction(N) for N in Ns[:3]], vals[:3])
            for N, v in zip(Ns, vals):
                self.assertEqual(poly_eval(quad, Fraction(N)), v)


class TestDefectPolynomials(unittest.TestCase):
    def test_degree_N_and_verification(self):
        for N in range(2, 7):
            for j in range(2 * N):
                coef, ok = defect_poly(N, j)
                self.assertTrue(ok, (N, j))
                self.assertEqual(len(coef) - 1, N)

    def test_probabilities_sum_to_one_as_polynomials(self):
        for N in range(2, 7):
            total = [Fraction(0)] * (N + 1)
            for j in range(2 * N):
                coef, _ = defect_poly(N, j)
                total = [a + b for a, b in zip(total, coef)]
            # defect ranges over 0..2N-1 in the sparse regime (d >= 1)
            self.assertEqual(total[0], 1)
            self.assertTrue(all(c == 0 for c in total[1:]))

    def test_even_defect_leading_is_lah(self):
        for N in range(2, 8):
            for k in range(N):
                power, lead = defect_leading(N, 2 * k)
                self.assertEqual(power, k)
                self.assertEqual(lead, lah(N, N - k))

    def test_odd_defect_leading(self):
        for N in range(2, 8):
            for k in range(1, N + 1):
                power, lead = defect_leading(N, 2 * k - 1)
                self.assertEqual(power, k)
                self.assertEqual(lead, 2 * (N - k + 1) * lah(N, N - k + 1))

    def test_extrapolation_fails_below_sparse_regime(self):
        for N in range(3, 7):
            bad = 0
            for j in range(2 * N):
                coef, _ = defect_poly(N, j)
                for n in range(1, N + 1):
                    if poly_eval(coef, Fraction(1, n)) != defect_prob(N, n, j):
                        bad += 1
            self.assertGreaterEqual(bad, 2 * N * N - 1)


class TestRunsAndCyclic(unittest.TestCase):
    def test_joint_matches_bruteforce(self):
        N, n = 4, 6
        expect = {}
        for assignment in product(range(n), repeat=N):
            occ = occupancy(assignment, n)
            key = (runs(occ), 2 * N - total_variation(occ),
                   occ[0] > 0, occ[-1] > 0)
            expect[key] = expect.get(key, 0) + 1
        self.assertEqual(joint_runs_defect(N, n), expect)

    def test_full_runs_defect_at_most_2(self):
        # N isolated occupied cells: d = 2N minus boundary occupancy.
        for N, n in ((4, 8), (5, 10)):
            joint = joint_runs_defect(N, n)
            defects = {df for (r, df, _l, _rr) in joint if r == N}
            self.assertEqual(defects, {1, 2})

    def test_cyclic_always_even(self):
        for N, n in ((3, 6), (4, 8), (5, 5)):
            dc = cyclic_distribution(N, n)
            self.assertTrue(all(d % 2 == 0 for d in dc))
            self.assertEqual(sum(dc.values()), n ** N)

    def test_cyclic_mean_ratio(self):
        for N, n in ((3, 6), (4, 8), (5, 10)):
            dc = cyclic_distribution(N, n)
            cmean = sum(Fraction(d * c, n ** N) for d, c in dc.items())
            self.assertEqual(cmean, moments(N, n)[0] * Fraction(n, n - 1))

    def test_cyclic_bruteforce(self):
        N, n = 4, 5
        expect = {}
        for assignment in product(range(n), repeat=N):
            d = cyclic_variation(occupancy(assignment, n))
            expect[d] = expect.get(d, 0) + 1
        self.assertEqual(cyclic_distribution(N, n), expect)


class TestUnequal(unittest.TestCase):
    def test_uniform_matches(self):
        for N, n in ((4, 4), (5, 6)):
            mean, var = moments_unequal(N, [Fraction(1, n)] * n)
            self.assertEqual((mean, var), (moments(N, n)[0], moments(N, n)[2]))

    def test_position_matters_same_sum_p2(self):
        edge = [Fraction(7, 10), Fraction(1, 10), Fraction(1, 10), Fraction(1, 10)]
        centre = [Fraction(1, 10), Fraction(7, 10), Fraction(1, 10), Fraction(1, 10)]
        self.assertEqual(sum(p * p for p in edge), sum(p * p for p in centre))
        self.assertEqual(moments_unequal(4, edge)[0], Fraction(4593, 1250))
        self.assertEqual(moments_unequal(4, centre)[0], Fraction(6921, 1250))

    def test_separated_support(self):
        ps = [Fraction(1, 2), Fraction(0), Fraction(1, 2), Fraction(0)]
        mean, var = moments_unequal(4, ps)
        self.assertEqual((mean, var), (Fraction(6), Fraction(1)))


if __name__ == "__main__":
    unittest.main()
