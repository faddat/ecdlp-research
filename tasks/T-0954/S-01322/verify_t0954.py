import json


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def find_lambda(r):
    for g in range(2, r):
        lam = pow(g, (r - 1) // 3, r)
        if lam != 1:
            assert (lam * lam + lam + 1) % r == 0
            return lam
    raise RuntimeError(f"No cube root of unity mod {r}")


def main():
    primes_checked = 0
    total_orbits_checked = 0
    total_elements_checked = 0
    small_examples = {}

    for r in range(7, 2000):
        if not is_prime(r) or r % 6 != 1:
            continue
        lam = find_lambda(r)
        g = (-lam) % r
        # Exact group G6 = <-lam> of order 6
        G6 = [pow(g, k, r) for k in range(6)]
        assert len(set(G6)) == 6
        assert pow(g, 6, r) == 1
        assert set(G6) == {1, r - 1, lam, (-lam) % r, (lam * lam) % r, (-(lam * lam)) % r}

        # Brute-force partition of ZMod r into G6-orbits
        orbits = set()
        for x in range(r):
            orb = frozenset((u * x) % r for u in G6)
            orbits.add(orb)
            # Check x^6 invariance on the orbit
            x6 = pow(x, 6, r)
            for y in orb:
                assert pow(y, 6, r) == x6

        expected_total = (r - 1) // 6 + 1
        assert len(orbits) == expected_total
        assert frozenset([0]) in orbits
        nonzero_orbits = [o for o in orbits if o != frozenset([0])]
        assert len(nonzero_orbits) == (r - 1) // 6
        assert all(len(o) == 6 for o in nonzero_orbits)
        # Partition check: union covers all of ZMod r and orbits are pairwise disjoint
        assert sum(len(o) for o in orbits) == r
        assert len(set().union(*orbits)) == r

        primes_checked += 1
        total_orbits_checked += len(orbits)
        total_elements_checked += r
        if r in (7, 13, 19, 31, 37):
            small_examples[str(r)] = {
                "lam": lam,
                "total_orbits": len(orbits),
                "nonzero_orbits": len(nonzero_orbits),
                "fixed_orbit": [0],
            }

    out = {
        "ok": True,
        "primes_checked": primes_checked,
        "r_min": 7,
        "r_max": 1999,
        "total_orbits_checked": total_orbits_checked,
        "total_elements_checked": total_elements_checked,
        "r7_orbits": small_examples["7"]["total_orbits"],
        "r13_orbits": small_examples["13"]["total_orbits"],
        "r19_orbits": small_examples["19"]["total_orbits"],
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
