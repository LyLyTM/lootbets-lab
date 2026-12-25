"""Exact laboratory for leave-one-out betting tests on binary data.

Self-formalised binary specialisation inspired by the abstract of
Orabona, "Leave-One-Out Testing by Betting" (arXiv:2612.40567).
Only the abstract was read; the betting formula of the paper is NOT
reproduced.  Everything here is derived from first principles:

* An order-independent test of H0: p <= mu0 against p > mu0 for
  Bernoulli(p) data depends only on the sum S = k through a rejection
  probability phi(k) in [0, 1].  The uniformly most powerful (UMP)
  exact-size test is the Neyman-Pearson threshold test with
  randomisation at one boundary point.
* Its wealth W(k) = phi(k) / alpha is an e-value under mu0 and admits
  an explicit symmetric leave-one-out betting representation
      W(x) = 1 + sum_i beta_{S - x_i} (x_i - mu0),
  where the bet on observation i depends only on the others.
  The betas are solved exactly (Fractions) by a triangular recursion;
  the final equation is consistent iff E_{mu0}[W] = 1.
* Inverting the family of tests gives a randomised Clopper-Pearson
  lower confidence bound with exact coverage.
"""
from fractions import Fraction
from math import comb, factorial

F = Fraction


def binom_pmf(n, p):
    """Exact Binomial(n, p) pmf as Fractions (p a Fraction)."""
    return [F(comb(n, k)) * p ** k * (1 - p) ** (n - k)
            for k in range(n + 1)]


def ump_phi(n, mu0, alpha):
    """UMP exact-size rejection probabilities phi(k), k = 0..n.

    Threshold form: phi = 1 above k*, gamma in (0, 1] at k*, else 0,
    with E_{mu0}[phi] = alpha exactly.
    """
    pmf = binom_pmf(n, mu0)
    phi = [F(0)] * (n + 1)
    rem = alpha
    for k in range(n, -1, -1):
        if pmf[k] <= rem:
            phi[k] = F(1)
            rem -= pmf[k]
        else:
            phi[k] = rem / pmf[k]
            rem = F(0)
            break
    return phi


def threshold(phi):
    """(k*, gamma): first index with phi > 0 and its value."""
    for k, v in enumerate(phi):
        if v > 0:
            return k, v
    return None, F(0)


def power(phi, n, p):
    """Exact rejection probability at Bernoulli(p)."""
    return sum(a * b for a, b in zip(phi, binom_pmf(n, p)))


def nonrandomised_phi(n, mu0, alpha):
    """Best deterministic threshold test with size <= alpha."""
    pmf = binom_pmf(n, mu0)
    phi = [F(0)] * (n + 1)
    tail = F(0)
    for k in range(n, -1, -1):
        if tail + pmf[k] <= alpha:
            phi[k] = F(1)
            tail += pmf[k]
        else:
            break
    return phi


def lp_optimal_power(n, mu0, alpha, p1):
    """Exact LP optimum: max E_{p1}[phi] s.t. E_{mu0}[phi] <= alpha,
    0 <= phi <= 1.  Fractional knapsack by likelihood ratio."""
    pmf0 = binom_pmf(n, mu0)
    pmf1 = binom_pmf(n, p1)
    order = sorted(range(n + 1),
                   key=lambda k: pmf1[k] / pmf0[k], reverse=True)
    rem, total = alpha, F(0)
    for k in order:
        take = min(F(1), rem / pmf0[k])
        total += take * pmf1[k]
        rem -= take * pmf0[k]
        if rem == 0:
            break
    return total


def loo_betas(n, mu0, alpha):
    """Symmetric leave-one-out bets beta_t, t = 0..n-1, realising the
    wealth W(k) = phi(k)/alpha of the UMP test:
        W(k) = 1 + k*beta_{k-1}*(1-mu0) - (n-k)*mu0*beta_k
    (with the obvious end terms).  Triangular recursion from k = 0;
    the k = n equation then holds iff E_{mu0}[W] = 1.
    Returns (betas, residual at k = n)."""
    phi = ump_phi(n, mu0, alpha)
    W = [v / alpha for v in phi]
    beta = [(1 - W[0]) / (n * mu0)]
    for k in range(1, n):
        beta.append((1 + k * beta[k - 1] * (1 - mu0) - W[k])
                    / ((n - k) * mu0))
    residual = 1 + n * beta[n - 1] * (1 - mu0) - W[n]
    return beta, residual


def wealth_from_betas(beta, n, mu0, k):
    """Final wealth when the sample sum is k, from the LOO bets."""
    total = F(1)
    if k > 0:
        total += k * beta[k - 1] * (1 - mu0)
    if k < n:
        total -= (n - k) * mu0 * beta[k]
    return total


def ternary_rejection(n, mu0, alpha, q):
    """Rejection probability of the binary-calibrated threshold test
    (reject if S > k*, with prob. gamma if S = k*) when observations
    are i.i.d. on {0, 1/2, 1} with P(0) = P(1) = q (mean 1/2).
    Exact Fraction.  q = 1/2 is the Bernoulli extreme."""
    phi = ump_phi(n, mu0, alpha)
    kstar, gamma = threshold(phi)
    q = F(q)
    ph = 1 - 2 * q
    total = F(0)
    for a in range(n + 1):          # number of 1s
        for b in range(n + 1 - a):  # number of 1/2s
            c = n - a - b           # number of 0s
            prob = (F(factorial(n),
                      factorial(a) * factorial(b) * factorial(c))
                    * q ** a * ph ** b * q ** c)
            s = F(2 * a + b, 2)
            if s > kstar:
                total += prob
            elif s == kstar:
                total += gamma * prob
    return total


# ---- randomised Clopper-Pearson lower bound (numeric endpoints) ----

def _binom_sf_float(n, k, p):
    """P_p(S > k) + ... helpers in float for root finding."""
    return sum(comb(n, j) * p ** j * (1 - p) ** (n - j)
               for j in range(k + 1, n + 1))


def _binom_eq_float(n, k, p):
    return comb(n, k) * p ** k * (1 - p) ** (n - k)


def randomised_lower_bound(n, k, u, alpha):
    """Lower bound L(k, u) solving P_L(S > k) + u*P_L(S = k) = alpha,
    u in [0, 1] the randomisation.  u = 1 is standard Clopper-Pearson
    (conservative); u ~ Uniform gives exact coverage 1 - alpha."""
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        val = _binom_sf_float(n, k, mid) + u * _binom_eq_float(n, k, mid)
        if val < alpha:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def expected_width_lower(n, p, alpha, randomised, grid=400):
    """E_p[1 - L(S, U)] for the one-sided interval [L, 1].
    Randomised: average over U on a midpoint grid.  Standard CP: u=1."""
    pmf = [comb(n, k) * p ** k * (1 - p) ** (n - k)
           for k in range(n + 1)]
    total = 0.0
    for k in range(n + 1):
        if randomised:
            avg = sum(randomised_lower_bound(n, k, (i + 0.5) / grid,
                                             alpha)
                      for i in range(grid)) / grid
        else:
            avg = randomised_lower_bound(n, k, 1.0, alpha)
        total += pmf[k] * (1.0 - avg)
    return total


def coverage_lower(n, p, alpha, randomised, grid=400):
    """P_p(L(S, U) <= p); exact 1-alpha when randomised (grid approx)."""
    pmf = [comb(n, k) * p ** k * (1 - p) ** (n - k)
           for k in range(n + 1)]
    total = 0.0
    for k in range(n + 1):
        if randomised:
            frac = sum(1 for i in range(grid)
                       if randomised_lower_bound(n, k, (i + 0.5) / grid,
                                                 alpha) <= p) / grid
        else:
            frac = 1.0 if randomised_lower_bound(n, k, 1.0, alpha) <= p \
                else 0.0
        total += pmf[k] * frac
    return total
