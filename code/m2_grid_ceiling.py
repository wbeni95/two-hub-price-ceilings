"""Exact checks for Lemma 3 and Theorem 1 (grids, Section 4) of the note: ceilings of OpenAI's Lemma 3.2 + Lemma 4.2.
Exact integer / rational arithmetic only; floats appear only in printed approximations, never in a decision.

Notation: w = log2 q; r x r grid, d = r^2 vertices; N(d) = number of slot sets U with d/3 < |U| <= 2d/3
(= number of summands Lemma 4.2 produces). Row cut: U = first ceil(r/2) rows, balanced for r >= 2, boundary b = r.
Ceilings (proved in Section 4 of the note for two-supply-site constructions with the sum penalty (3.1)):
  ORTH (Lemma 3.2's placement: terminals +-u_j on orthogonal unit axes):
       a contradiction needs N(d) < 2^w;  provable log2 R is at most X <= w*sqrt(b), b = r for the row cut.
  GEN  (any Euclidean placement):
       a contradiction needs N(d) < 2^(w*b); provable X <= w*b = w*r.
  PAPER (Theorem 4.1 regime): r^2 <= w^(1/3) (i.e. r^6 <= w), X_paper = (w/2)*sqrt(ceil(r/3)).
Checks:
  1. N(d) < 2^d for all d >= 2 (some U is unbalanced) and N(d) >= 2^(d-1) for d >= 25:
     exactly for 2 <= d <= DMAX; for every d >= 25 via sum_{k<=d/3} C(d,k) <= 2^(d*H(1/3)),
     H(1/3) = log2(3) - 2/3 < 1585/1000 - 2/3 (checked: 3^1000 < 2^1585).
  2. Row cut balanced for 2 <= r < 2000.
  3. Maximum-saving formula for ORTH: g(b) = b*(1 - sqrt(1 - 1/b)) <= 1 (exact: sqrt(1-1/b) >= 1-1/b).
  4. Table over w = 2^4 .. 2^30 of the largest admissible r and the ceilings.
Usage: m2_grid_ceiling.py <out.txt>
"""
import math
import sys
from fractions import Fraction

DMAX = 600


def n_balanced(d):
    return sum(math.comb(d, k) for k in range(d + 1) if 3 * k > d and 3 * k <= 2 * d)


def r_max_orth(w):
    """Largest r >= 2 with N(r^2) < 2^w (0 if none). Exact for r^2 <= DMAX, else via the proved bracket
    2^(d-1) <= N(d) < 2^d (d >= 25), which gives exactly: N(d) < 2^w  <=>  d <= w."""
    best = 0
    r = 2
    while r * r <= DMAX:
        if n_balanced(r * r).bit_length() <= w:        # N < 2^w
            best = r
        r += 1
    if best == r - 1:                      # all exact cases admissible: continue with the bracket
        best = max(best, math.isqrt(w))
    return best


def main():
    out = open(sys.argv[1], "w", encoding="utf-8")
    lower_bad = [d for d in range(25, DMAX + 1) if n_balanced(d) < 2 ** (d - 1)]
    upper_bad = [d for d in range(2, DMAX + 1) if not n_balanced(d) < 2 ** d]
    out.write(f"check1a (exact, 2<=d<={DMAX}): N(d) < 2^d always: {not upper_bad}; "
              f"N(d) >= 2^(d-1) for d >= 25: {not lower_bad}\n")
    log3_ok = 3 ** 1000 < 2 ** 1585
    H = Fraction(1585, 1000) - Fraction(2, 3)
    d_thr = math.ceil(2 / (1 - H))
    out.write(f"check1b: 3^1000 < 2^1585: {log3_ok}; H(1/3) < {H} (~{float(H):.5f}); "
              f"2*2^(d*H) <= 2^(d-1) iff d >= {d_thr}; hence N(d) >= 2^(d-1) for every d >= {max(25, d_thr)}\n")
    rows_ok = all(3 * (-(-r // 2)) * r > r * r and 3 * (-(-r // 2)) * r <= 2 * r * r for r in range(2, 2000))
    out.write(f"check2: row cut balanced for 2 <= r < 2000: {rows_ok} (boundary = r edges)\n")
    out.write("check3: g(b) = b(1 - sqrt(1-1/b)) <= 1 since sqrt(1-1/b) >= 1-1/b for b >= 1 (algebraic, no "
              "computation); g(1) = 1, g(b) -> 1/2\n\n")
    out.write("w = log2 q | PAPER r, X/w | ORTH r_max, ceiling X/w <= sqrt(r_max) | GEN r_max, ceiling X <= w*r_max"
              " | X_ORTH vs w^(5/4) | X_GEN vs w^2\n")
    for k in range(4, 31, 2):
        w = 2 ** k
        rp = 1
        while (rp + 1) ** 6 <= w:
            rp += 1
        paper = (f"r={rp}, X/w=sqrt({-(-rp // 3)})/2" if rp >= 2 else "r<2: Thm 4.1 needs r>=2")
        ro = r_max_orth(w)
        # GEN: N(r^2) < 2^(w r): sufficient r^2 <= w r (N < 2^(r^2)); necessary (r^2 >= 25) r^2 - 1 < w r -> r <= w
        rg = w
        x_orth_sq = w * w * ro            # X_ORTH^2 <= w^2 * r
        x_gen = w * rg
        out.write(f"2^{k} | {paper} | r={ro}, X^2 <= w^2*{ro} (X/w <= {math.sqrt(ro):.3f}) "
                  f"| r={rg}, X <= 2^{2 * k} | X_ORTH^4 <= w^4*r^2 <= w^5: {x_orth_sq ** 2 <= w ** 5} "
                  f"| X_GEN = w^2: {x_gen == w * w}\n")
    out.write("\nConclusion of the table: ORTH ceiling X <= w^(5/4), GEN ceiling X <= w^2 (both exact for w >= 25);"
              " paper X = Theta(w * w^(1/12)).\n")
    out.close()
    print(open(sys.argv[1], encoding="utf-8").read())


if __name__ == "__main__":
    main()
