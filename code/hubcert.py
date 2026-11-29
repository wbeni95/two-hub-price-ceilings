"""Exact certified bounds for two-hub sum-of-norms problems (Section 8 of the note; used for Remark 9 and Section 6).

Problem:  OPT = min over z0, z1 in R^m of   sum_t c_t * |p_t - z_{h_t}|  +  kappa * |z0 - z1|
with rational points p_t, hubs h_t in {0, 1}, weights c_t >= 0, kappa >= 0 (all Fractions).

Certified LOWER bound (dual certificate, exact rationals): vectors y_t, y0 with |y|^2 <= 1 (checked exactly) and
    sum_{h_t = 0} c_t y_t = kappa * y0 ,   sum_{h_t = 1} c_t y_t = -kappa * y0      (checked exactly)
give OPT >= sum_t c_t <y_t, p_t>   (because c|p - z| >= c<y, p - z> and kappa|z0 - z1| >= kappa<y0, z0 - z1>).
Certified UPPER bound: the cost at a rational point (z0, z1), with every square root rounded UP exactly.
Floating point (numpy/scipy) is used only to SEARCH for (z, y); every reported bound is recomputed exactly.
"""
from fractions import Fraction
from math import isqrt

import numpy as np
from scipy.optimize import minimize

S_SQRT = 10 ** 15
DEN = 10 ** 9


def sqrt_up(x):
    """Rational r >= sqrt(x) for a Fraction x >= 0 (exact)."""
    if x == 0:
        return Fraction(0)
    f = (x.numerator * S_SQRT * S_SQRT) // x.denominator
    n = isqrt(f) + 1
    r = Fraction(n, S_SQRT)
    assert r * r >= x
    return r


def sq(v):
    return sum(a * a for a in v)


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def solve(points, hubs, weights, kappa, m, x0=None):
    """Return dict with exact 'lb', 'ub' (Fractions), float 'opt_float', and the rational certificate."""
    P = np.array([[float(c) for c in p] for p in points])
    H = np.array(hubs)
    C = np.array([float(c) for c in weights])
    K = float(kappa)

    def f(z, eps):
        z0, z1 = z[:m], z[m:]
        Z = np.where(H[:, None] == 0, z0[None, :], z1[None, :])
        d = np.sqrt(((P - Z) ** 2).sum(1) + eps * eps)
        dd = np.sqrt(((z0 - z1) ** 2).sum() + eps * eps)
        val = (C * d).sum() + K * dd
        g = -(C / d)[:, None] * (P - Z)
        g0 = g[H == 0].sum(0) + K * (z0 - z1) / dd
        g1 = g[H == 1].sum(0) - K * (z0 - z1) / dd
        return val, np.concatenate([g0, g1])

    best = None
    starts = [np.zeros(2 * m)] if x0 is None else [np.asarray(x0, float)]
    rng = np.random.default_rng(12345)
    for _ in range(6):
        starts.append(rng.normal(scale=0.4, size=2 * m))
    for st in starts:
        z = st
        for eps in (1e-2, 1e-4, 1e-6, 1e-8):
            r = minimize(lambda q: f(q, eps), z, jac=True, method="L-BFGS-B",
                         options={"maxiter": 5000, "gtol": 1e-12, "ftol": 1e-15})
            z = r.x
        val = f(z, 0.0)[0]
        if best is None or val < best[0]:
            best = (val, z)
    zf = best[1]
    z0f, z1f = zf[:m], zf[m:]
    # ---------- exact UPPER bound at a rational point ----------
    zq0 = [Fraction(float(v)).limit_denominator(DEN) for v in z0f]
    zq1 = [Fraction(float(v)).limit_denominator(DEN) for v in z1f]
    ub = Fraction(0)
    for p, h, c in zip(points, hubs, weights):
        ub += c * sqrt_up(sq(sub(p, zq0 if h == 0 else zq1)))
    ub += kappa * sqrt_up(sq(sub(zq0, zq1)))
    # ---------- exact LOWER bound by a dual certificate ----------
    ys = []
    for p, h in zip(P, H):
        v = p - (z0f if h == 0 else z1f)
        n = np.linalg.norm(v)
        ys.append(v / n if n > 1e-7 else np.zeros(m))
    v0 = z0f - z1f
    n0 = np.linalg.norm(v0)
    y0f = v0 / n0 if n0 > 1e-7 else np.zeros(m)
    yq = [[Fraction(float(a)).limit_denominator(DEN) for a in y] for y in ys]
    has = [any(h == k and c > 0 for h, c in zip(hubs, weights)) for k in (0, 1)]
    y0 = [Fraction(float(a)).limit_denominator(DEN) for a in y0f] if (all(has) and kappa > 0) else [Fraction(0)] * m
    # free term per hub absorbs the balance exactly
    for k, sign in ((0, 1), (1, -1)):
        idx = [i for i, (h, c) in enumerate(zip(hubs, weights)) if h == k and c > 0]
        if not idx:
            continue
        zk = z0f if k == 0 else z1f
        near = [i for i in idx if np.linalg.norm(P[i] - zk) < 1e-5]   # terms sitting at the hub: free y
        free = near if near else [max(idx, key=lambda i: weights[i])]
        target = [sign * kappa * a for a in y0]                       # sum_{h=k} c y = target
        rest = [Fraction(0)] * m
        for i in idx:
            if i not in free:
                rest = [r + weights[i] * a for r, a in zip(rest, yq[i])]
        cf = sum((weights[i] for i in free), Fraction(0))
        common = [(t - r) / cf for t, r in zip(target, rest)]
        for i in free:
            yq[i] = list(common)
    allv = [y for y, c in zip(yq, weights) if c > 0] + ([y0] if kappa > 0 else [])
    M = max([sq(y) for y in allv] + [Fraction(0)])
    s = Fraction(1)
    if M > 1:
        s_num = isqrt((S_SQRT * S_SQRT * M.denominator) // M.numerator)
        s = Fraction(s_num, S_SQRT)
        assert s * s * M <= 1
    yq = [[s * a for a in y] for y in yq]
    y0 = [s * a for a in y0]
    # exact checks of the certificate
    for k, sign in ((0, 1), (1, -1)):
        tot = [Fraction(0)] * m
        for y, h, c in zip(yq, hubs, weights):
            if h == k:
                tot = [a + c * b for a, b in zip(tot, y)]
        assert tot == [sign * kappa * a for a in y0], "balance"
    for y, c in zip(yq, weights):
        if c > 0:
            assert sq(y) <= 1
    if kappa > 0:
        assert sq(y0) <= 1
    lb = sum((c * dot(y, p) for y, p, c in zip(yq, points, weights)), Fraction(0))
    assert lb <= ub
    return {"lb": lb, "ub": ub, "opt_float": best[0], "scale": s}
