"""Direct enumeration check: for every prime-order twist with p < LIMIT, enumerate all affine points and count
x^3-classes and G6-orbits under {(x,y)->(beta^i x, +-y)}; compare with (r-1)/6."""
import census, sys, json
def check(limit):
    s = census.sieve(limit)
    bad = []; n = 0; classes_total = 0
    for p in range(7, limit):
        if not s[p] or p % 3 != 1: continue
        rows = census.one_prime(p)
        if not rows: continue
        g = census.prim_root(p, census.factor(p - 1)); beta = pow(g, (p - 1) // 3, p)
        for r in rows:
            b = pow(g, r["b_class"], p)
            pts = [(x, y) for x in range(p) for y in range(p) if (y * y - x ** 3 - b) % p == 0]
            assert len(pts) + 1 == r["r"], (p, r, len(pts))
            cl = {(min(x * beta ** i % p for i in range(3)), min(y, p - y)) for x, y in pts}
            cubes = {x ** 3 % p for x, y in pts}
            n += 1
            if r["r"] != 3:
                classes_total += len(cl)
                if len(cl) != (r["r"] - 1) // 6 or len(cubes) != (r["r"] - 1) // 6: bad.append((p, r["r"], len(cl), len(cubes)))
    return n, classes_total, bad
if __name__ == "__main__":
    print(check(int(sys.argv[1]) if len(sys.argv) > 1 else 400))
