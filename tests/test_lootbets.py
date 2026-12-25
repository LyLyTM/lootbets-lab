import unittest
from fractions import Fraction as F

from lootbets.core import (
    binom_pmf, ump_phi, threshold, power, nonrandomised_phi,
    lp_optimal_power, loo_betas, wealth_from_betas, ternary_rejection,
    randomised_lower_bound, expected_width_lower, coverage_lower,
)


class TestUMP(unittest.TestCase):
    def test_exact_size(self):
        for n in (5, 10, 20, 30):
            for mu0 in (F(1, 2), F(3, 10), F(1, 5)):
                for alpha in (F(1, 20), F(1, 10), F(1, 100)):
                    phi = ump_phi(n, mu0, alpha)
                    self.assertEqual(power(phi, n, mu0), alpha)

    def test_threshold_form(self):
        phi = ump_phi(10, F(1, 2), F(1, 20))
        self.assertEqual(phi[8], F(67, 75))
        self.assertEqual(phi[9:], [F(1), F(1)])
        self.assertTrue(all(v == 0 for v in phi[:8]))
        self.assertEqual(threshold(phi), (8, F(67, 75)))

    def test_size_below_mu0(self):
        # monotone phi => size sup over p <= mu0 attained at mu0
        phi = ump_phi(20, F(1, 2), F(1, 20))
        for p in (F(1, 10), F(3, 10), F(2, 5), F(49, 100)):
            self.assertLess(power(phi, 20, p), F(1, 20))

    def test_ump_matches_lp(self):
        for n, mu0, alpha in [(10, F(1, 2), F(1, 20)),
                              (12, F(3, 10), F(1, 10)),
                              (8, F(1, 5), F(1, 20))]:
            phi = ump_phi(n, mu0, alpha)
            for p1 in (mu0 + F(1, 10), mu0 + F(1, 5), F(9, 10)):
                if p1 < 1:
                    self.assertEqual(power(phi, n, p1),
                                     lp_optimal_power(n, mu0, alpha, p1))

    def test_nonrandomised_conservative(self):
        phi = nonrandomised_phi(10, F(1, 2), F(1, 20))
        self.assertEqual(power(phi, 10, F(1, 2)), F(11, 1024))
        self.assertLess(power(phi, 10, F(1, 2)), F(1, 20))

    def test_randomisation_power_gain(self):
        n, mu0, alpha = 10, F(1, 2), F(1, 20)
        gain = (power(ump_phi(n, mu0, alpha), n, F(4, 5))
                - power(nonrandomised_phi(n, mu0, alpha), n, F(4, 5)))
        self.assertGreater(gain, F(1, 5))

    def test_alpha_monotonicity(self):
        prev = None
        for alpha in (F(1, 100), F(1, 50), F(1, 20), F(1, 10), F(1, 5)):
            phi = ump_phi(15, F(1, 2), alpha)
            if prev is not None:
                self.assertTrue(all(a >= b for a, b in zip(phi, prev)))
            prev = phi

    def test_power_values(self):
        phi = ump_phi(20, F(1, 2), F(1, 20))
        self.assertAlmostEqual(float(power(phi, 20, F(7, 10))),
                               0.5683015821, places=9)


class TestLOOBets(unittest.TestCase):
    def test_betas_realise_wealth(self):
        for n, mu0, alpha in [(10, F(1, 2), F(1, 20)),
                              (20, F(1, 2), F(1, 20)),
                              (10, F(3, 10), F(1, 10)),
                              (7, F(1, 5), F(1, 10))]:
            beta, residual = loo_betas(n, mu0, alpha)
            self.assertEqual(residual, 0)
            phi = ump_phi(n, mu0, alpha)
            for k in range(n + 1):
                self.assertEqual(wealth_from_betas(beta, n, mu0, k),
                                 phi[k] / alpha)

    def test_betas_positive(self):
        for n in (5, 10, 20, 30):
            beta, _ = loo_betas(n, F(1, 2), F(1, 20))
            self.assertTrue(all(b > 0 for b in beta))

    def test_beta_first_value(self):
        beta, _ = loo_betas(10, F(1, 2), F(1, 20))
        self.assertEqual(beta[0], F(1, 5))  # 1/(n*mu0) when W(0)=0

    def test_wealth_evalue(self):
        n, mu0, alpha = 12, F(2, 5), F(1, 20)
        beta, _ = loo_betas(n, mu0, alpha)
        ew = sum(w * p for w, p in zip(
            [wealth_from_betas(beta, n, mu0, k) for k in range(n + 1)],
            binom_pmf(n, mu0)))
        self.assertEqual(ew, 1)

    def test_wealth_nonnegative_and_cap(self):
        n, mu0, alpha = 10, F(1, 2), F(1, 20)
        beta, _ = loo_betas(n, mu0, alpha)
        ws = [wealth_from_betas(beta, n, mu0, k) for k in range(n + 1)]
        self.assertTrue(all(w >= 0 for w in ws))
        self.assertEqual(max(ws), 1 / alpha)


class TestTernary(unittest.TestCase):
    def test_bernoulli_extreme_worst(self):
        for n in (10, 20):
            vals = [ternary_rejection(n, F(1, 2), F(1, 20), F(i, 20))
                    for i in range(11)]
            self.assertEqual(vals[-1], F(1, 20))
            self.assertTrue(all(v < F(1, 20) for v in vals[:-1]))
            self.assertTrue(all(a <= b for a, b in zip(vals, vals[1:])))

    def test_degenerate_centre(self):
        self.assertEqual(
            ternary_rejection(10, F(1, 2), F(1, 20), F(0)), 0)


class TestRandomisedCP(unittest.TestCase):
    def test_standard_cp_is_u1(self):
        # known CP lower bound n=10,k=8,alpha=0.05 one-sided ~0.4931
        self.assertAlmostEqual(
            randomised_lower_bound(10, 8, 1.0, 0.05), 0.4931, places=3)

    def test_randomised_bound_higher(self):
        self.assertGreater(randomised_lower_bound(10, 8, 0.5, 0.05),
                           randomised_lower_bound(10, 8, 1.0, 0.05))

    def test_coverage_exact_randomised(self):
        for p in (0.3, 0.5, 0.7):
            cov = coverage_lower(20, p, 0.05, randomised=True, grid=200)
            self.assertAlmostEqual(cov, 0.95, delta=0.01)

    def test_coverage_conservative_standard(self):
        cov = coverage_lower(20, 0.5, 0.05, randomised=False)
        self.assertGreater(cov, 0.97)

    def test_width_randomised_smaller(self):
        for p in (0.3, 0.5, 0.7):
            wr = expected_width_lower(20, p, 0.05, randomised=True,
                                      grid=100)
            ws = expected_width_lower(20, p, 0.05, randomised=False)
            self.assertLess(wr, ws)


class TestAblations(unittest.TestCase):
    def test_order_dependent_first_obs(self):
        # reject w.p. 2*alpha if x1=1 (exact size at mu0=1/2):
        # power at p is 2*alpha*p, far below UMP.
        phi = ump_phi(10, F(1, 2), F(1, 20))
        self.assertGreater(power(phi, 10, F(4, 5)),
                           2 * F(1, 20) * F(4, 5))

    def test_evalue_threshold_is_nonrandomised(self):
        # deterministic rejection {W >= 1/alpha} = non-randomised test
        n, mu0, alpha = 10, F(1, 2), F(1, 20)
        beta, _ = loo_betas(n, mu0, alpha)
        det = [F(1) if wealth_from_betas(beta, n, mu0, k) >= 1 / alpha
               else F(0) for k in range(n + 1)]
        self.assertEqual(det, nonrandomised_phi(n, mu0, alpha))


if __name__ == "__main__":
    unittest.main()
