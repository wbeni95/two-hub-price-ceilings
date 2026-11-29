"""Certificate checks for Remark 9 and Section 6 (Theorem 4) of the note. Uses hubcert.solve.

Configurations
  GRID r x r (OpenAI Thm 4.1 / Lemma 3.2): one orthonormal axis u_j per edge j (oriented a<b); the end of j at a
       sits at +u_j, at b at -u_j. Baseline per end = 1 (distance to the origin; edge length 2 = 1 + 1).
  KNET k (Anthropic Prop. E.10): complete graph on nodes 0..k-1, axes e_0..e_{k-1}; for a<b the end (a,b) of node a
       at +e_a/2, the end (b,a) of node b at -e_a/2. Baseline per end = 1/2 (wire length 1).
gain(z) = sum_ends baseline - [sum over ends of |p - z_side|, split slot: |p - z0| + |p - z1|].
A certified UPPER bound of max_z gain = sum baseline - (certified LOWER bound of the min-cost).
Tests
  T-i   (GRID 3x3): max gain of every balanced cut, no split  -> compare with the exact value 2*g(b) analysis (<= 2).
  T-ii  (GRID 3x3, 4x4): |A_U|^2 = b_U for every balanced U (exact) and the Theorem 3 threshold
        w_min(d) = max_tau log2|L_tau| / (3 tau)  (certified lower end from integer brackets of log2|L_tau|).
  T-iii (split terms): for every slot s and every balanced cut C, certified UB of the max gain of the split-feeding
        construction with slot s split; report per s the max over C (UB <= 0: that construction has no saving for
        terms split at s; other treatments are not covered, see Remark 10).
Usage: hubtests.py <out.txt> [ti|t7_3|t7_4|grid3|knet4|...|knet8] ...
"""
import itertools
import sys
from fractions import Fraction
from math import comb

from hubcert import solve


def grid(r):
    V = [(i, j) for i in range(r) for j in range(r)]
    idx = {v: n for n, v in enumerate(V)}
    E = []
    for i in range(r):
        for j in range(r):
            if j + 1 < r:
                E.append((idx[(i, j)], idx[(i, j + 1)]))
            if i + 1 < r:
                E.append((idx[(i, j)], idx[(i + 1, j)]))
    m = len(E)
    ends = []                                   # (owner slot, point, baseline)
    for k, (a, b) in enumerate(E):
        pa = [Fraction(0)] * m
        pa[k] = Fraction(1)
        pb = [Fraction(0)] * m
        pb[k] = Fraction(-1)
        ends.append((a, pa, Fraction(1)))
        ends.append((b, pb, Fraction(1)))
    return len(V), E, m, ends


def knet(k):
    E = [(a, b) for a in range(k) for b in range(a + 1, k)]
    m = k
    ends = []
    for a, b in E:
        pa = [Fraction(0)] * m
        pa[a] = Fraction(1, 2)
        pb = [Fraction(0)] * m
        pb[a] = Fraction(-1, 2)
        ends.append((a, pa, Fraction(1, 2)))
        ends.append((b, pb, Fraction(1, 2)))
    return k, E, m, ends


def balanced_sets(d, rule):
    out = []
    for size in range(d + 1):
        ok = (3 * size > d and 3 * size <= 2 * d) if rule == "openai" else (3 * size >= d and 3 * size <= 2 * d)
        if ok:
            out += [frozenset(c) for c in itertools.combinations(range(d), size)]
    return out


def gain_ub(ends, side, m, split=None):
    pts, hubs, ws = [], [], []
    base = Fraction(0)
    for owner, p, bl in ends:
        base += bl
        if owner == split:
            pts += [p, p]
            hubs += [0, 1]
            ws += [Fraction(1), Fraction(1)]
        else:
            pts.append(p)
            hubs.append(0 if owner in side else 1)
            ws.append(Fraction(1))
    res = solve(pts, hubs, ws, Fraction(0), m)
    return base - res["lb"], base - res["ub"], res


def test_i(out):
    d, E, m, ends = grid(3)
    best = None
    worst_gap = Fraction(0)
    for U in balanced_sets(d, "openai"):
        ub, lb, _ = gain_ub(ends, U, m)
        worst_gap = max(worst_gap, ub - lb)
        if best is None or ub > best[0]:
            best = (ub, lb, sorted(U))
    out.write(f"T-i GRID 3x3: {len(balanced_sets(d, 'openai'))} balanced cuts; max over cuts of certified "
              f"max-gain UB = {float(best[0]):.9f} (exact {best[0]}) at U={best[2]}; feasible LB there "
              f"{float(best[1]):.9f}; max UB-LB gap {float(worst_gap):.2e}; UB <= 2: {best[0] <= 2}\n")


def boundary(E, U):
    return sum(1 for a, b in E if (a in U) != (b in U))


def test_t7(out, r):
    d, E, m, ends = grid(r)
    deg = [0] * d
    for a, b in E:
        deg[a] += 1
        deg[b] += 1
    Delta = max(deg)
    Bs = sorted(boundary(E, U) for U in balanced_sets(d, "openai"))   # |A_U|^2 = b_U (orthonormal axes)
    # L_tau sizes for tau^2 = b
    vals = sorted(set(Bs))
    cnt = {b: sum(1 for x in Bs if x <= b) for b in vals}
    # contradiction needs |L_tau| < 2^(3 w tau) for every tau  ->  w > log2|L_tau| / (3 tau);
    # exact: smallest w on the grid w = j/1000 with 2^(3 w tau) > |L_tau| for all tau, checked as
    # (3 w tau) > log2 L  <=>  2^(3w tau) > L ; using integers: (3*j*tau/1000) compare via squares is messy,
    # so we certify with tau^2 = b: condition  9 w^2 b > (log2 L)^2  with log2 L bracketed by integers k-1 < log2 L <= k.
    lines = []
    wmin_lo, wmin_hi = Fraction(0), Fraction(0)
    for b in vals:
        L = cnt[b]
        if L < 2:
            continue
        k = (L - 1).bit_length()          # 2^(k-1) < L <= 2^k  (L >= 2)
        lo = Fraction(k - 1)              # log2 L > k-1
        hi = Fraction(k)                  # log2 L <= k
        # w_needed = log2 L / (3 sqrt(b));  bracket with squares:  w^2 = (log2 L)^2 / (9 b)
        wlo2 = lo * lo / (9 * b)
        whi2 = hi * hi / (9 * b)
        lines.append(f"b={b}: |L|={L}, log2|L| in ({k - 1},{k}], w_needed^2 in ({float(wlo2):.4f},{float(whi2):.4f}]")
        wmin_lo = max(wmin_lo, wlo2)
        wmin_hi = max(wmin_hi, whi2)
    out.write(f"T-ii GRID {r}x{r}: d={d}, e={len(E)}, Delta={Delta}, balanced cuts={len(Bs)}, min boundary={vals[0]}\n")
    for ln in lines:
        out.write("   " + ln + "\n")
    out.write(f"   Theorem 3 necessary condition for a contradiction: w^2 > {float(wmin_lo):.4f} (certified lower end; "
              f"upper end {float(wmin_hi):.4f}); analytic Theorem 3 bound d - log2(2d+2) < 3 w Delta d / sqrt(2(d-1))\n")


def test_iii(out, cfg):
    if cfg.startswith("grid"):
        r = int(cfg[4:])
        d, E, m, ends = grid(r)
        rule = "openai"
    else:
        k = int(cfg[4:])
        d, E, m, ends = knet(k)
        rule = "anthropic"
    cuts = balanced_sets(d, rule)
    out.write(f"T-iii {cfg}: d={d}, ends={len(ends)}, balanced cuts={len(cuts)} ({rule} rule)\n")
    for s in range(d):
        worst = None
        for U in cuts:
            ub, lb, _ = gain_ub(ends, U, m, split=s)
            if worst is None or ub > worst[0]:
                worst = (ub, lb, sorted(U))
        out.write(f"   split slot {s}: max over cuts of certified UB = {float(worst[0]):.9f} at U={worst[2]} "
                  f"(feasible value {float(worst[1]):.9f}); dead (UB <= 0): {worst[0] <= 0}\n")
        out.flush()


def main():
    outp = sys.argv[1]
    jobs = sys.argv[2:]
    with open(outp, "a", encoding="utf-8") as out:
        for j in jobs:
            if j == "ti":
                test_i(out)
            elif j.startswith("t7_"):
                test_t7(out, int(j[3:]))
            else:
                test_iii(out, j)
            out.flush()
    print(open(outp, encoding="utf-8").read())


if __name__ == "__main__":
    main()
