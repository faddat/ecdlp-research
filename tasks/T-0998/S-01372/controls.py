import itertools, json, random
p = 31
def chord(P, Q):
    (s, t), (u, v) = P, Q
    return (t * v % p, -(s * v + t * u) % p, s * u % p)
def det3(A, B, C):
    return (A[0]*(B[1]*C[2]-B[2]*C[1]) - A[1]*(B[0]*C[2]-B[2]*C[0]) + A[2]*(B[0]*C[1]-B[1]*C[0])) % p
def matchings(n=6):
    idx = list(range(n))
    def rec(rest):
        if not rest: yield []; return
        a = rest[0]
        for j in range(1, len(rest)):
            for m in rec(rest[1:j] + rest[j+1:]): yield [(a, rest[j])] + m
    return list(rec(idx))
M = matchings()
assert len(M) == 15
def reps(points, rng):
    out = []
    for z in points:
        s, t = (1, 0) if z == 'inf' else (z, 1)
        l = rng.randrange(1, p)
        out.append((l * s % p, l * t % p))
    return out
def prod_zero(R):
    return any(det3(*[chord(R[i], R[j]) for i, j in m]) == 0 for m in M)
# independent incidence test: enumerate every off-conic center O in P^2(F_p)
def norm(P):
    for x in P:
        if x % p: i = pow(x, -1, p); return tuple(y * i % p for y in P)
OFF = sorted({norm(P) for P in itertools.product(range(p), repeat=3) if any(P)
              if (P[0] * P[2] - P[1] ** 2) % p != 0})
def concurrent(R):
    for O in OFF:
        for m in M:
            if all(sum(a * b for a, b in zip(chord(R[i], R[j]), O)) % p == 0 for i, j in m): return True
    return False
rng = random.Random(7)
conc = [1, 5, 2, 18, 3, 12]            # pairs {x, 5/x}: swapped by the involution x -> 5/x, so concurrent
nonc = [0, 1, 2, 3, 4, 6]
assert prod_zero(reps(conc, rng)) and concurrent(reps(conc, rng))
assert not prod_zero(reps(nonc, rng)) and not concurrent(reps(nonc, rng))
withinf = ['inf', 0, 1, 2, 3, 4]
agree = 0; pos = 0
pts = ['inf'] + list(range(p))
for _ in range(120):
    S = rng.sample(pts, 6)
    R = reps(S, rng)
    a, b = prod_zero(R), concurrent(R)
    assert a == b, S
    agree += 1; pos += a
# fixed-point-free involutions of Fin 6 are exactly the 15 matchings
cnt = sum(1 for sg in itertools.product(range(6), repeat=6)
          if all(sg[sg[i]] == i and sg[i] != i for i in range(6)))
assert cnt == 15
print(json.dumps({"ok": True, "random_agree": agree, "random_concurrent": pos, "involutions": cnt}))
