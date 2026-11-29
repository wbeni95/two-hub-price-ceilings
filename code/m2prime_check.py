"""Exact cross-checks for Lemma 6 and Theorem 2 (Section 5 of the note). Fractions/integers only.

1. Sampling identity: for vectors beta_1..beta_d in Z^m with sum 0 and a uniformly random k-subset C,
       E |sum_{v in C} beta_v|^2 = k(d-k)/(d(d-1)) * sum_v |beta_v|^2 .
   Checked exactly by enumerating all k-subsets, for random integer vectors (several d, k, m).
2. Graph instance: beta_v = sum_{e out of v} r_e - sum_{e into v} r_e for an oriented bounded-degree graph with
   integer edge vectors r_e scaled to a common squared length (so |r_e|^2 = L2 for all e; unit vectors after
   division by sqrt(L2)); check min over balanced k=ceil(d/2) cuts of |A_C|^2 <= Delta^2 d^2 / (4(d-1)) * L2.
3. Arithmetic of the final inequalities: for Delta, w in a grid, the largest d with (d-1)^(3/2) < Delta w d
   satisfies d - 1 < 4 Delta^2 w^2, and then w*Delta*d/(2 sqrt(d-1)) < 2 Delta^2 w^2 (checked with squared
   integer forms, no floating point).
Usage: m2prime_check.py <out.txt>
"""
import itertools
import math
import random
import sys
from fractions import Fraction


def sq(v):
    return sum(x * x for x in v)


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def check_identity(rng, out):
    ok = True
    for d, k, m in [(5, 2, 3), (6, 3, 2), (7, 3, 4), (8, 4, 3), (9, 5, 2), (10, 5, 3)]:
        beta = [[rng.randint(-9, 9) for _ in range(m)] for _ in range(d - 1)]
        beta.append([-sum(col) for col in zip(*beta)])
        tot = Fraction(0)
        cnt = 0
        for C in itertools.combinations(range(d), k):
            s = [0] * m
            for v in C:
                s = add(s, beta[v])
            tot += sq(s)
            cnt += 1
        lhs = tot / cnt
        rhs = Fraction(k * (d - k), d * (d - 1)) * sum(sq(b) for b in beta)
        out.write(f"identity d={d} k={k} m={m}: E={lhs} formula={rhs} equal={lhs == rhs}\n")
        ok &= lhs == rhs
    return ok


def check_graph(rng, out):
    # 3-regular-ish multigraph on d vertices: union of 3 random perfect matchings-like pairings (d even)
    ok = True
    for d in (8, 10, 12, 14):
        edges = []
        for _ in range(3):
            p = list(range(d))
            rng.shuffle(p)
            edges += [(p[2 * i], p[2 * i + 1]) for i in range(d // 2)]
        deg = [0] * d
        for a, b in edges:
            deg[a] += 1
            deg[b] += 1
        Delta = max(deg)
        # edge vectors with common squared length L2 = 9*? : use vectors from a fixed list of norm^2 = 9
        pool = [(3, 0, 0), (0, 3, 0), (0, 0, 3), (2, 2, 1), (2, 1, 2), (1, 2, 2), (-2, 2, 1), (2, -1, 2),
                (1, -2, 2), (-1, 2, -2), (2, 2, -1), (-3, 0, 0)]
        L2 = 9
        r = [list(rng.choice(pool)) for _ in edges]
        beta = [[0, 0, 0] for _ in range(d)]
        for (a, b), re in zip(edges, r):
            beta[a] = add(beta[a], re)
            beta[b] = add(beta[b], [-x for x in re])
        k = -(-d // 2)
        best = min(sq(add_all(beta, C)) for C in itertools.combinations(range(d), k))
        bound = Fraction(Delta * Delta * d * d * L2, 4 * (d - 1))
        out.write(f"graph d={d} e={len(edges)} Delta={Delta}: min_C |A_C|^2*L2-scaled={best} "
                  f"bound={bound} (={float(bound):.2f}) ok={best <= bound}\n")
        ok &= best <= bound
    return ok


def add_all(beta, C):
    s = [0, 0, 0]
    for v in C:
        s = add(s, beta[v])
    return s


def check_arith(out):
    ok = True
    for Delta in (2, 3, 4, 8, 16):
        for w in (1, 2, 5, 10, 50, 200):
            # largest d with (d-1)^3 < (Delta w d)^2   [squared form of (d-1)^(3/2) < Delta w d]
            d = 2
            while (d) ** 3 < (Delta * w * (d + 1)) ** 2:
                d += 1
            # now d satisfies (d-1)^3 < (Delta w d)^2 and d+1 does not
            c1 = d - 1 < 4 * Delta * Delta * w * w
            # X^2 bound: (w Delta d / (2 sqrt(d-1)))^2 = w^2 Delta^2 d^2 / (4(d-1)) < (2 Delta^2 w^2)^2
            c2 = Fraction(w * w * Delta * Delta * d * d, 4 * (d - 1)) < (2 * Delta * Delta * w * w) ** 2
            ok &= c1 and c2
        out.write(f"arith Delta={Delta}: d-1 < 4 Delta^2 w^2 and X < 2 Delta^2 w^2 for w in (1,2,5,10,50,200): {ok}\n")
    return ok


def main():
    rng = random.Random(20261128)
    with open(sys.argv[1], "w", encoding="utf-8") as out:
        res = [check_identity(rng, out), check_graph(rng, out), check_arith(out)]
        out.write(f"ALL OK: {all(res)}\n")
    print(open(sys.argv[1], encoding="utf-8").read())


if __name__ == "__main__":
    main()
