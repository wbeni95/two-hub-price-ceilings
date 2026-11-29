"""Exact arithmetic facts used in the note "Quasi-polynomial ceilings of the two-hub Euclidean-price template"
(Theorems 3 and 4). Integers and Fractions only; no floating point decides anything.

1. Orthonormal hub minimum: for k orthonormal unit vectors u_1..u_k and z = (1/k) sum u_j,
   |u_j - z|^2 = 1 - 1/k exactly, so sum_j |u_j - z| = sqrt(k(k-1)); the gradient sum_j (z - u_j)/|u_j - z| is 0
   (checked in coordinates with Fractions for k = 1..12).
2. Theorem 4 constants: for a slot of degree 4 whose four terminals are orthonormal, every split (k0, k1) with k0 + k1 = 4
   has sqrt(k0(k0-1)) + sqrt(k1(k1-1)) > 2 (exact comparison of squares). For degree 3 the split (2, 1) gives
   sqrt(2) < 2, so the analytic argument does not cover degree-3 slots (recorded, not hidden).
3. Binomial bound used in Theorem 3 (Markov step): (d + 1) * C(d, ceil(d/2)) >= 2^d for 1 <= d <= 3000 (exact integers;
   the general proof: C(d, ceil(d/2)) is the largest of the d + 1 binomial coefficients).
4. Inequality used in Theorem 3: phi(t) = 2t + 1 - log2(2t^2 + 4) > 0 for t >= 1. Exact checks: phi(1) > 0 <=> 2^3 > 6;
   phi'(t) >= 2 - 1/(sqrt(2) ln 2) > 0 <=> ln 2 > 1/(2 sqrt 2); certified with the rational lower bound
   ln 2 > sum_{n=1}^{N} 1/(n 2^n) (the series ln 2 = sum 1/(n 2^n) has positive terms) and 1/(2 sqrt 2) < 3536/10000
   (since (3536/10000)^2 * 8 > 1).
Usage: ceiling_arith.py <out.txt>
"""
import math
import sys
from fractions import Fraction


def check_orthonormal(out):
    ok = True
    for k in range(1, 13):
        u = [[Fraction(int(i == j)) for i in range(k)] for j in range(k)]
        z = [Fraction(1, k)] * k
        sq = [sum((a - b) ** 2 for a, b in zip(uj, z)) for uj in u]
        same = all(s == 1 - Fraction(1, k) for s in sq)
        # all distances equal, so the gradient is proportional to sum_j (z - u_j) = k z - sum u_j = 0
        grad = [sum(z[i] - u[j][i] for j in range(k)) for i in range(k)]
        good = same and all(g == 0 for g in grad) and k * k * (1 - Fraction(1, k)) == k * (k - 1)
        ok &= good
        out.write(f"orthonormal k={k}: |u_j - z|^2 = {sq[0]} for all j; sum of distances^2 = (sum)^2 = "
                  f"{k * (k - 1)} (sum = sqrt({k * (k - 1)})); gradient zero: {all(g == 0 for g in grad)}; ok={good}\n")
    return ok


def sum_sqrt_gt(a, b, c):
    """Exact test sqrt(a) + sqrt(b) > c for integers a, b >= 0, c >= 0."""
    # sqrt(a) + sqrt(b) > c  <=>  a + b + 2 sqrt(ab) > c^2
    rhs = c * c - a - b
    if rhs < 0:
        return True
    return 4 * a * b > rhs * rhs


def check_t8(out):
    ok = True
    for deg in (2, 3, 4):
        for k0 in range(deg + 1):
            k1 = deg - k0
            a, b = k0 * (k0 - 1), k1 * (k1 - 1)
            gt = sum_sqrt_gt(a, b, 2)
            out.write(f"Theorem 4, degree {deg}, split ({k0},{k1}): sqrt({a}) + sqrt({b}) > 2: {gt}\n")
            if deg == 4:
                ok &= gt
    out.write(f"Theorem 4: every split of a degree-4 slot exceeds 2: {ok} (minimum sqrt(6), at (3,1)/(1,3))\n")
    return ok


def check_binomial(out):
    bad = [d for d in range(1, 3001) if (d + 1) * math.comb(d, (d + 1) // 2) < 2 ** d]
    out.write(f"binomial: (d+1) C(d, ceil(d/2)) >= 2^d for 1 <= d <= 3000: {not bad}\n")
    return not bad


def check_phi(out):
    c1 = 2 ** 3 > 6
    ln2_lb = sum(Fraction(1, n * 2 ** n) for n in range(1, 30))
    c2 = Fraction(3536, 10000) ** 2 * 8 > 1          # so 1/(2 sqrt 2) < 0.3536
    c3 = ln2_lb > Fraction(3536, 10000)
    out.write(f"phi(1) > 0 (2^3 > 6): {c1}; ln 2 > {float(ln2_lb):.12f} (rational partial sum); "
              f"1/(2 sqrt 2) < 0.3536: {c2}; ln 2 > 0.3536: {c3}; hence phi' > 0 on [1, inf): {c2 and c3}\n")
    return c1 and c2 and c3


def main():
    with open(sys.argv[1], "w", encoding="utf-8") as out:
        res = [check_orthonormal(out), check_t8(out), check_binomial(out), check_phi(out)]
        out.write(f"ALL OK: {all(res)}\n")
    print(open(sys.argv[1], encoding="utf-8").read())


if __name__ == "__main__":
    main()
