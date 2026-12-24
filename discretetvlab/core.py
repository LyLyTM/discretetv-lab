"""Exact census for discrete total variation of sparse multinomial histograms.

Model (lab-defined, following the abstract of arXiv:2612.39104): throw ``N``
labelled balls independently and uniformly into ``n`` cells in a row.  With
occupancies ``x_1..x_n`` let

    d = sum_i |x_{i+1} - x_i|          (discrete total variation)
    defect = 2N - d.

Everything is exact: counts are integers, probabilities/moments are
``Fraction``.  ``float`` is used only for printing approximations and for the
dense-regime normal comparison.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, factorial, pi, sqrt


# --------------------------------------------------------------------------
# Basic quantities
# --------------------------------------------------------------------------

def occupancy(assignment, n):
    occ = [0] * n
    for a in assignment:
        occ[a] += 1
    return tuple(occ)


def total_variation(occ):
    return sum(abs(occ[i + 1] - occ[i]) for i in range(len(occ) - 1))


def cyclic_variation(occ):
    n = len(occ)
    return sum(abs(occ[(i + 1) % n] - occ[i]) for i in range(n))


def runs(occ):
    return sum(1 for i, x in enumerate(occ) if x > 0 and (i == 0 or occ[i - 1] == 0))


def catalan(m):
    return comb(2 * m, m) // (m + 1)


def lah(n, k):
    """Unsigned Lah number L(n, k) = C(n-1, k-1) * n! / k!."""
    if k < 1 or k > n:
        return 0
    return comb(n - 1, k - 1) * factorial(n) // factorial(k)


# --------------------------------------------------------------------------
# Exact distributions
# --------------------------------------------------------------------------

def distribution(N, n):
    """Exact counts {d: number of assignments} via DP over cells.

    Filling cells left to right, choosing which ``x`` of the remaining
    labelled balls land in the current cell contributes a factor C(rem, x),
    so the DP counts assignments exactly (total ``n**N``).
    """
    dp = {(0, -1, 0): 1}  # (balls used, last occupancy, d so far)
    for _ in range(n):
        nd = defaultdict(int)
        for (used, last, d), c in dp.items():
            for x in range(N - used + 1):
                w = c * comb(N - used, x)
                nd[(used + x, x, d + (abs(x - last) if last >= 0 else 0))] += w
        dp = nd
    out = defaultdict(int)
    for (used, _last, d), c in dp.items():
        if used == N:
            out[d] += c
    return dict(out)


def distribution_bruteforce(N, n):
    out = defaultdict(int)
    for assignment in product(range(n), repeat=N):
        out[total_variation(occupancy(assignment, n))] += 1
    return dict(out)


def cyclic_distribution(N, n):
    """Exact counts for the cyclic variation (extra edge |x_n - x_1|)."""
    dp = {(0, -1, -1, 0): 1}  # (used, first occupancy, last occupancy, d)
    for _ in range(n):
        nd = defaultdict(int)
        for (used, first, last, d), c in dp.items():
            for x in range(N - used + 1):
                w = c * comb(N - used, x)
                nd[(used + x,
                    x if first < 0 else first,
                    x,
                    d + (abs(x - last) if last >= 0 else 0))] += w
        dp = nd
    out = defaultdict(int)
    for (used, first, last, d), c in dp.items():
        if used == N:
            out[d + abs(first - last)] += c
    return dict(out)


def joint_runs_defect(N, n):
    """Exact counts keyed by (occupied runs, defect, left occupied, right occupied)."""
    # state: (used, last occupancy, d, runs, first occupied flag)
    dp = {(0, -1, 0, 0, False): 1}
    for _ in range(n):
        nd = defaultdict(int)
        for (used, last, d, r, first_occ), c in dp.items():
            for x in range(N - used + 1):
                w = c * comb(N - used, x)
                nd[(used + x, x,
                    d + (abs(x - last) if last >= 0 else 0),
                    r + (1 if x > 0 and last == 0 else 0),
                    first_occ if last >= 0 else x > 0)] += w
        dp = nd
    out = defaultdict(int)
    for (used, last, d, r, first_occ), c in dp.items():
        if used == N:
            # first cell starts a run iff occupied; DP counted later starts
            rr = r + (1 if first_occ else 0)
            out[(rr, 2 * N - d, first_occ, last > 0)] += c
    return dict(out)


def moments(N, n):
    """(mean, second moment, variance) of d, exact Fractions."""
    dist = distribution(N, n)
    tot = n ** N
    mean = sum(Fraction(d * c, tot) for d, c in dist.items())
    m2 = sum(Fraction(d * d * c, tot) for d, c in dist.items())
    return mean, m2, m2 - mean * mean


def defect_prob(N, n, j):
    return Fraction(distribution(N, n).get(2 * N - j, 0), n ** N)


# --------------------------------------------------------------------------
# Polynomials in x = 1/n by exact interpolation
# --------------------------------------------------------------------------

def interpolate(xs, ys):
    """Coefficients (low to high) of the unique polynomial through the points."""
    m = len(xs)
    A = [[x ** k for k in range(m)] + [y] for x, y in zip(xs, ys)]
    for c in range(m):
        p = next(r for r in range(c, m) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        for r in range(m):
            if r != c and A[r][c]:
                f = A[r][c] / A[c][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return [A[i][m] / A[i][i] for i in range(m)]


def poly_eval(coef, x):
    return sum(c * x ** k for k, c in enumerate(coef))


def moment_poly(N, which, extra_checks=4):
    """Polynomial in x=1/n for mean/second moment/variance.

    Fits at the claimed degree (N, N, 2N) using the smallest n values and
    verifies against ``extra_checks`` further values of n.  Returns
    (coefficients, verified_bool).
    """
    idx = {"mean": 0, "m2": 1, "var": 2}[which]
    deg = 2 * N if which == "var" else N
    ns = list(range(2, 2 + deg + 1 + extra_checks))
    vals = [moments(N, n)[idx] for n in ns]
    coef = interpolate([Fraction(1, n) for n in ns[:deg + 1]], vals[:deg + 1])
    ok = all(poly_eval(coef, Fraction(1, n)) == v for n, v in zip(ns, vals))
    return coef, ok


def defect_poly(N, j, extra_checks=4):
    """Polynomial in x=1/n for P(defect=j), fitted in the regime n > N.

    Fits degree N at n = N+1 .. 2N+1 and verifies at further n > N.
    Returns (coefficients, verified_bool).
    """
    ns = list(range(N + 1, N + 1 + N + 1 + extra_checks))
    vals = [defect_prob(N, n, j) for n in ns]
    coef = interpolate([Fraction(1, n) for n in ns[:N + 1]], vals[:N + 1])
    ok = all(poly_eval(coef, Fraction(1, n)) == v for n, v in zip(ns, vals))
    return coef, ok


def defect_leading(N, j):
    """Lowest-power term (power, coefficient) of the defect polynomial."""
    coef, _ = defect_poly(N, j)
    for k, c in enumerate(coef):
        if c != 0:
            return k, c
    return None, Fraction(0)


# --------------------------------------------------------------------------
# Unequal cell probabilities (exact)
# --------------------------------------------------------------------------

def moments_unequal(N, ps):
    """(mean, variance) of d when ball falls in cell i with probability ps[i]."""
    ps = [Fraction(p) for p in ps]
    assert sum(ps) == 1
    dp = {(0, -1, 0): Fraction(1)}
    for p in ps:
        nd = defaultdict(Fraction)
        for (used, last, d), c in dp.items():
            for x in range(N - used + 1):
                w = c * comb(N - used, x) * p ** x
                nd[(used + x, x, d + (abs(x - last) if last >= 0 else 0))] += w
        dp = nd
    mean = Fraction(0)
    m2 = Fraction(0)
    total = Fraction(0)
    for (used, _last, d), c in dp.items():
        if used == N:
            total += c
            mean += c * d
            m2 += c * d * d
    assert total == 1
    return mean, m2 - mean * mean


# --------------------------------------------------------------------------
# Dense regime: exact edge mean vs normal approximation
# --------------------------------------------------------------------------

def edge_mean(N, n):
    """E|X - Y| for two cells of the uniform multinomial, exact Fraction."""
    p = Fraction(1, n)
    s = Fraction(0)
    for a in range(N + 1):
        for b in range(N + 1 - a):
            prob = (Fraction(factorial(N),
                             factorial(a) * factorial(b) * factorial(N - a - b))
                    * p ** (a + b) * (1 - 2 * p) ** (N - a - b))
            s += abs(a - b) * prob
    return s


def edge_mean_normal_approx(N, n):
    """Var(X-Y) = 2N/n exactly, so E|X-Y| ~ sqrt(2/pi * 2N/n)."""
    return 2.0 * sqrt(N / (pi * n))
