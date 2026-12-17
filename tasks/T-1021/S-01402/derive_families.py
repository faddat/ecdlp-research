"""Symbolic derivation of the delete-0 normalized families (GF(2) polynomials in A,B)."""
from collections import Counter


def padd(p, q):
    r = dict(p)
    for m in q:
        r[m] = r.get(m, 0) ^ 1
        if not r[m]:
            del r[m]
    return r


def pmul(p, q):
    r = {}
    for (i, j) in p:
        for (k, l) in q:
            m = (i + k, j + l)
            r[m] = r.get(m, 0) ^ 1
    return {m: 1 for m, c in r.items() if c}


ONE = {(0, 0): 1}
A = {(1, 0): 1}
B = {(0, 1): 1}


def add(x, y):
    return padd(x, y)


def shifted(u, w, v):
    return pmul(padd(u, v), padd(w, v))


def pairs4(xs):
    a, b, c, d = xs
    return [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))]


def pstr(p):
    if not p:
        return "0"
    out = []
    for i, j in sorted(p, key=lambda m: (sum(m), m)):
        if (i, j) == (0, 0):
            out.append("1")
        else:
            out.append("A" * i + ("*" if i and j else "") + "B" * j)
    return "+".join(out)


def subst(p, sa, sb):
    """Substitute A=sa, B=sb (all in GF(2)[A,B])."""
    r = {}
    for (i, j) in p:
        q = ONE
        for _ in range(i):
            q = pmul(q, sa)
        for _ in range(j):
            q = pmul(q, sb)
        r = padd(r, q)
    return r


def orbit(p):
    seens = {pstr(p)}
    frontier = [p]
    while frontier:
        nxt = []
        for q in frontier:
            for sa, sb in [(padd(A, ONE), B), (A, padd(B, ONE)), (B, A)]:
                z = subst(q, sa, sb)
                st = pstr(z)
                if st not in seens:
                    seens.add(st); nxt.append(z)
        frontier = nxt
    return seens


def main():
    S = [ONE, A, padd(A, ONE), B, padd(B, ONE)]
    v1, others = [], []
    for v in S:
        rem = [x for x in S if x != v]
        for (u, w), (r, s) in pairs4(rem):
            e = padd(shifted(u, w, v), shifted(r, s, v))
            (v1 if pstr(v) == "1" else others).append(e)

    assert len(v1) == 3 and len(others) == 12
    v1s = {pstr(x) for x in v1}
    print("v=1 tests:", sorted(v1s))

    reps = {"family_I": padd(ONE, padd(pmul(A, A), padd(B, pmul(B, B)))),
            "family_II": padd(ONE, padd(pmul(A, A), pmul(A, B)))}
    counts = Counter()
    orbits_by_rep = {}
    for E in others:
        o = orbit(E)
        names = [nm for nm, R in reps.items() if pstr(R) in o]
        assert len(names) == 1
        counts[names[0]] += 1
        orbits_by_rep.setdefault(names[0], set()).update(o)
    assert counts == Counter({"family_I": 4, "family_II": 8})
    assert len(orbits_by_rep["family_I"]) == 4 and len(orbits_by_rep["family_II"]) == 8
    assert not (orbits_by_rep["family_I"] & orbits_by_rep["family_II"])

    # substituting B=t^2, A=t^2+t+1 solves family_I; A=t, B=t+1/t solves family_II
    # (checked in the F16 verifier over the actual polynomial roots).
    print("v=1 tests:", [pstr(x) for x in v1])
    print("other 12 tests: two orbits, multiplicities", dict(counts), "orbit support sizes 4 and 8")
    print("representatives:", pstr(reps["family_I"]), ",", pstr(reps["family_II"]))
    print("family_I: B=t^2, A=t^2+t+1")
    print("family_II: A=t, B=t+1/t")


if __name__ == "__main__":
    main()
