"""Benchmark tables for lootbets-lab (exact Fractions where stated)."""
from fractions import Fraction as F

from lootbets.core import (
    ump_phi, threshold, power, nonrandomised_phi, lp_optimal_power,
    loo_betas, ternary_rejection, expected_width_lower, coverage_lower,
)


def t1_phi_tables():
    print("== T1 phi UMP (exact) ==")
    for n, mu0, alpha in [(10, F(1, 2), F(1, 20)),
                          (20, F(1, 2), F(1, 20)),
                          (10, F(3, 10), F(1, 10))]:
        phi = ump_phi(n, mu0, alpha)
        k, g = threshold(phi)
        print(f"n={n} mu0={mu0} alpha={alpha}: k*={k} gamma={g} "
              f"({float(g):.4f}) size={power(phi, n, mu0)}")


def t2_power_gain():
    print("== T2 power: UMP randomised vs non-randomised ==")
    for n in (10, 20, 30):
        mu0, alpha = F(1, 2), F(1, 20)
        phi, det = ump_phi(n, mu0, alpha), nonrandomised_phi(n, mu0, alpha)
        print(f"n={n} size_det={float(power(det, n, mu0)):.4f} "
              f"(alpha=0.05)")
        for p in (F(3, 5), F(7, 10), F(4, 5)):
            print(f"  p={float(p):.1f} power_ump="
                  f"{float(power(phi, n, p)):.4f} power_det="
                  f"{float(power(det, n, p)):.4f}")


def t3_lp_check():
    print("== T3 UMP = LP optimum (exact, all alternatives) ==")
    bad = tot = 0
    for n in (6, 8, 10, 12, 15):
        for mu0 in (F(1, 5), F(3, 10), F(1, 2)):
            for alpha in (F(1, 100), F(1, 20), F(1, 10)):
                phi = ump_phi(n, mu0, alpha)
                for num in range(1, 20):
                    p1 = F(num, 20)
                    if p1 <= mu0:
                        continue
                    tot += 1
                    if power(phi, n, p1) != lp_optimal_power(
                            n, mu0, alpha, p1):
                        bad += 1
    print(f"cases={tot} mismatches={bad}")


def t4_betas():
    print("== T4 leave-one-out bets beta_t (exact) ==")
    for n, mu0, alpha in [(10, F(1, 2), F(1, 20)),
                          (20, F(1, 2), F(1, 20))]:
        beta, res = loo_betas(n, mu0, alpha)
        print(f"n={n} residual={res} all_positive="
              f"{all(b > 0 for b in beta)} "
              f"beta={[round(float(b), 4) for b in beta]}")


def t5_beta_shape():
    print("== T5 beta shape: peak location / max ==")
    for n in (10, 20, 30, 50):
        beta, _ = loo_betas(n, F(1, 2), F(1, 20))
        peak = max(range(n), key=lambda t: beta[t])
        print(f"n={n} peak_t={peak} beta_max={float(beta[peak]):.4f} "
              f"beta_0={float(beta[0]):.4f} beta_last="
              f"{float(beta[-1]):.4f}")


def t6_ternary():
    print("== T6 ternary {0,1/2,1} mean 1/2: rejection vs spread q ==")
    for n in (10, 20):
        vals = [(i / 20, float(ternary_rejection(
            n, F(1, 2), F(1, 20), F(i, 20)))) for i in range(0, 11, 2)]
        print(f"n={n} " + " ".join(f"q={q:.2f}:{v:.4f}"
                                   for q, v in vals))


def t7_alpha_monotone():
    print("== T7 phi monotone in alpha (exact census) ==")
    bad = 0
    alphas = [F(1, 200), F(1, 100), F(1, 50), F(1, 20), F(1, 10),
              F(1, 5), F(3, 10)]
    for n in (8, 12, 20):
        prev = None
        for alpha in alphas:
            phi = ump_phi(n, F(1, 2), alpha)
            if prev and any(a < b for a, b in zip(phi, prev)):
                bad += 1
            prev = phi
    print(f"violations={bad}")


def t8_cp_width():
    print("== T8 one-sided interval [L,1]: expected width ==")
    for n in (10, 20, 50):
        for p in (0.3, 0.5, 0.7):
            wr = expected_width_lower(n, p, 0.05, True, grid=100)
            ws = expected_width_lower(n, p, 0.05, False)
            print(f"n={n} p={p} width_rand={wr:.4f} width_CP={ws:.4f} "
                  f"saving={100 * (ws - wr) / ws:.1f}%")


def t9_cp_coverage():
    print("== T9 coverage of [L,1] at alpha=0.05 ==")
    for n in (10, 20, 50):
        for p in (0.3, 0.5, 0.7):
            cr = coverage_lower(n, p, 0.05, True, grid=200)
            cs = coverage_lower(n, p, 0.05, False)
            print(f"n={n} p={p} cov_rand={cr:.4f} cov_CP={cs:.4f}")


def t10_ablations():
    print("== T10 ablations: order-dependent / e-value threshold ==")
    n, mu0, alpha = 10, F(1, 2), F(1, 20)
    phi = ump_phi(n, mu0, alpha)
    for p in (F(3, 5), F(7, 10), F(4, 5)):
        print(f"p={float(p):.1f} UMP={float(power(phi, n, p)):.4f} "
              f"first-obs-only={float(2 * alpha * p):.4f} "
              f"det-threshold="
              f"{float(power(nonrandomised_phi(n, mu0, alpha), n, p)):.4f}")


if __name__ == "__main__":
    for fn in (t1_phi_tables, t2_power_gain, t3_lp_check, t4_betas,
               t5_beta_shape, t6_ternary, t7_alpha_monotone,
               t8_cp_width, t9_cp_coverage, t10_ablations):
        fn()
