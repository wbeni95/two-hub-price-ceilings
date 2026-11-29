"""Exact check of the local-label identity (Lemma 7 of the note):
for polynomials P, Q in slot variables x_{v,i} (v in V, i in [n]),
    A(P*Q) = (tensor_v M_v)(Ptilde (x) Qtilde),
where A(f)[i_1..i_d] = coefficient of x_{1,i_1}...x_{d,i_d} in f (one variable per slot),
Ptilde[j_1..j_d] (j_v in {0 = 'no variable', 1..n}) = coefficient in P of prod_{v: j_v>0} x_{v,j_v}
(monomials with at most one variable per slot, each to power one), and M_v maps (j, j') to i iff
{j, j'} = {i, 0} (exactly one of the two factors supplies slot v's variable).
Random integer polynomials (including monomials that are NOT slot-multilinear, which must be ignored).
Usage: m2pp_identity.py <out.txt>
"""
import itertools
import random
import sys


def rand_poly(rng, d, n, terms, maxdeg):
    poly = {}
    vars_ = [(v, i) for v in range(d) for i in range(1, n + 1)]
    for _ in range(terms):
        k = rng.randint(0, maxdeg)
        mono = {}
        for _ in range(k):
            x = rng.choice(vars_)
            mono[x] = mono.get(x, 0) + 1
        key = tuple(sorted(mono.items()))
        poly[key] = poly.get(key, 0) + rng.randint(-5, 5)
    return {m: c for m, c in poly.items() if c}


def mul(p, q):
    r = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            d = dict(m1)
            for x, e in m2:
                d[x] = d.get(x, 0) + e
            key = tuple(sorted(d.items()))
            r[key] = r.get(key, 0) + c1 * c2
    return {m: c for m, c in r.items() if c}


def A(p, d, n):
    out = {}
    for idx in itertools.product(range(1, n + 1), repeat=d):
        key = tuple(sorted(((v, idx[v]), 1) for v in range(d)))
        out[idx] = p.get(key, 0)
    return out


def tilde(p, d, n):
    out = {}
    for idx in itertools.product(range(0, n + 1), repeat=d):
        key = tuple(sorted(((v, idx[v]), 1) for v in range(d) if idx[v] > 0))
        out[idx] = p.get(key, 0)
    return out


def via_tilde(pt, qt, d, n):
    out = {}
    for idx in itertools.product(range(1, n + 1), repeat=d):
        s = 0
        # each slot: either P supplies idx[v] and Q has 0, or Q supplies and P has 0
        for choice in itertools.product((0, 1), repeat=d):
            jp = tuple(idx[v] if choice[v] == 0 else 0 for v in range(d))
            jq = tuple(0 if choice[v] == 0 else idx[v] for v in range(d))
            s += pt[jp] * qt[jq]
        out[idx] = s
    return out


def main():
    rng = random.Random(20261128)
    ok = True
    with open(sys.argv[1], "w", encoding="utf-8") as out:
        for trial in range(40):
            d, n = rng.randint(2, 4), rng.randint(1, 3)
            p = rand_poly(rng, d, n, rng.randint(1, 12), d + 1)
            q = rand_poly(rng, d, n, rng.randint(1, 12), d + 1)
            lhs = A(mul(p, q), d, n)
            rhs = via_tilde(tilde(p, d, n), tilde(q, d, n), d, n)
            good = lhs == rhs
            ok &= good
            out.write(f"trial {trial}: d={d} n={n} |P|={len(p)} |Q|={len(q)} identity={good}\n")
        out.write(f"ALL OK: {ok}\n")
    print("ALL OK:", ok)


if __name__ == "__main__":
    main()
