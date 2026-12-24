"""Benchmark tables for discretetv-lab. Run: python3 -m benchmarks.bench"""

from fractions import Fraction

from discretetvlab.core import (
    catalan,
    cyclic_distribution,
    defect_leading,
    defect_poly,
    defect_prob,
    distribution,
    edge_mean,
    edge_mean_normal_approx,
    interpolate,
    joint_runs_defect,
    lah,
    moment_poly,
    moments,
    moments_unequal,
    poly_eval,
)


def fmt(fr):
    return f"{fr} (~{float(fr):.4f})" if isinstance(fr, Fraction) else str(fr)


def table1_census():
    print("== 1. Census: mean / variance of d (exact) ==")
    for N in range(1, 7):
        row = []
        for n in (N + 1, 2 * N + 2, 10 * N):
            mean, _m2, var = moments(N, n)
            row.append(f"n={n}: E={float(mean):.4f} Var={float(var):.4f}")
        print(f"  N={N}  " + " | ".join(row) + f"   (2N={2*N})")


def table2_mean_poly():
    print("== 2. Mean as polynomial in x=1/n: coefficients, degree N ==")
    for N in range(1, 9):
        coef, ok = moment_poly(N, "mean")
        top = coef[N]
        expect = (-1) ** N * 2 * N * catalan(N - 1) if N >= 2 else None
        print(f"  N={N} verified={ok} coef={[str(c) for c in coef]}"
              + (f" top={top} (-1)^N*2N*Catalan(N-1)={expect} match={top == expect}"
                 if expect is not None else ""))


def table3_var_poly():
    print("== 3. Variance polynomial: degree 2N, integer coefficients ==")
    for N in range(1, 9):
        coef, ok = moment_poly(N, "var")
        mean_coef, _ = moment_poly(N, "mean")
        print(f"  N={N} verified={ok} deg={len(coef) - 1} "
              f"coef_x={coef[1]} (2*C(2N,2)={2 * (2 * N) * (2 * N - 1) // 2}) "
              f"top={coef[2 * N]} = -mean_top^2: {coef[2 * N] == -mean_coef[N] ** 2} "
              f"all_integer={all(c.denominator == 1 for c in coef)} "
              f"constant={coef[0]}")


def table4_defect_leading():
    print("== 4. Defect probabilities (n>N): lowest power and leading coefficient ==")
    for N in range(2, 8):
        cells = []
        ok_all = True
        for j in range(2 * N):
            power, lead = defect_leading(N, j)
            if j % 2 == 0:
                k = j // 2
                expect_power, expect_lead = k, lah(N, N - k)
            else:
                k = (j + 1) // 2
                expect_power = k
                expect_lead = 2 * (N - k + 1) * lah(N, N - k + 1)
            ok = (power == expect_power and lead == expect_lead)
            ok_all &= ok
            cells.append(f"def{j}: x^{power}*{lead}")
        print(f"  N={N} Lah-formula match={ok_all}  " + ", ".join(cells))


def table5_extrapolation():
    print("== 5. Defect polynomial fitted at n>N, extrapolated to n<=N ==")
    for N in range(2, 7):
        bad = 0
        total = 0
        for j in range(2 * N):
            coef, ok = defect_poly(N, j)
            assert ok
            for n in range(1, N + 1):
                total += 1
                if poly_eval(coef, Fraction(1, n)) != defect_prob(N, n, j):
                    bad += 1
        print(f"  N={N} mismatches {bad}/{total} at n<=N "
              f"(polynomial identity is a sparse-regime statement)")


def table6_runs():
    print("== 6. Occupied runs vs defect ==")
    for N, n in ((4, 8), (5, 10), (6, 12)):
        joint = joint_runs_defect(N, n)
        tot = n ** N
        by_runs = {}
        for (r, defect, _l, _rr), c in joint.items():
            lo, hi = by_runs.get(r, (defect, defect))
            by_runs[r] = (min(lo, defect), max(hi, defect))
        p_even = Fraction(sum(c for (_r, df, _l, _rr), c in joint.items()
                              if df % 2 == 0), tot)
        print(f"  N={N} n={n} defect range by runs={dict(sorted(by_runs.items()))} "
              f"P(defect even)={fmt(p_even)}")


def table7_cyclic():
    print("== 7. Path vs cyclic variation ==")
    for N, n in ((3, 6), (4, 8), (5, 10), (6, 6)):
        mean, _m2, var = moments(N, n)
        dc = cyclic_distribution(N, n)
        tot = n ** N
        cmean = sum(Fraction(d * c, tot) for d, c in dc.items())
        cm2 = sum(Fraction(d * d * c, tot) for d, c in dc.items())
        odd = sum(c for d, c in dc.items() if d % 2)
        print(f"  N={N} n={n} path E={fmt(mean)} Var={float(var):.4f} | "
              f"cyclic E={fmt(cmean)} Var={float(cm2 - cmean ** 2):.4f} "
              f"E ratio={cmean / mean} (n/(n-1)={Fraction(n, n - 1)}) "
              f"cyclic odd-count={odd}")


def table8_unequal():
    print("== 8. Unequal cell probabilities, N=4, n=4 (exact) ==")
    cases = [
        ("uniform", [Fraction(1, 4)] * 4),
        ("heavy edge 1/2", [Fraction(1, 2), Fraction(1, 6), Fraction(1, 6), Fraction(1, 6)]),
        ("heavy edge 7/10", [Fraction(7, 10), Fraction(1, 10), Fraction(1, 10), Fraction(1, 10)]),
        ("heavy centre 7/10", [Fraction(1, 10), Fraction(7, 10), Fraction(1, 10), Fraction(1, 10)]),
        ("two adjacent cells", [Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(0)]),
        ("two separated cells", [Fraction(1, 2), Fraction(0), Fraction(1, 2), Fraction(0)]),
    ]
    for name, ps in cases:
        mean, var = moments_unequal(4, ps)
        print(f"  {name:22s} sum p^2={fmt(sum(p * p for p in ps))} "
              f"E[d]={fmt(mean)} Var={float(var):.4f}")


def table9_dense():
    print("== 9. Dense regime: exact E|X-Y| vs normal approx 2*sqrt(N/(pi n)) ==")
    for n in (2, 5, 10):
        row = []
        for N in (5, 20, 80, 320):
            em = edge_mean(N, n)
            row.append(f"N={N}: ratio={float(em) / edge_mean_normal_approx(N, n):.5f}")
        print(f"  n={n}  " + " | ".join(row))


def table10_m2_quadratic():
    print("== 10. Second-moment coefficients: coef_x^k / (8*C(N,k)) quadratic in N? ==")
    from math import comb
    for k in range(2, 7):
        Ns = list(range(k, k + 7))
        vals = []
        for N in Ns:
            coef, ok = moment_poly(N, "m2")
            assert ok
            vals.append(coef[k] / (8 * comb(N, k)))
        quad = interpolate([Fraction(N) for N in Ns[:3]], vals[:3])
        ok = all(poly_eval(quad, Fraction(N)) == v for N, v in zip(Ns, vals))
        print(f"  k={k} values={[str(v) for v in vals]} "
              f"quadratic={[str(c) for c in quad]} exact_on_7_points={ok}")


def main():
    table1_census()
    table2_mean_poly()
    table3_var_poly()
    table4_defect_leading()
    table5_extrapolation()
    table6_runs()
    table7_cyclic()
    table8_unequal()
    table9_dense()
    table10_m2_quadratic()


if __name__ == "__main__":
    main()
