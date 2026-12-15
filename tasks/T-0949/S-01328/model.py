# abstract edge-arrival model: collisions among M+1 source types arrive as a Poisson process in s = T^2/(2N)
import random, math
def sim(M, trials=4000, seed=1, pw=1.0):
    rg = random.Random(seed); out = []; half = []; first = []
    for _ in range(trials):
        par = list(range(M + 1)); known = [False] * (M + 1)   # node 0 = tame, known from start (value 0 reference)
        # component with tame node is "known"; a wild component becomes known via self-collision (prob pw) or joining a known comp
        known[0] = True
        def f(x):
            while par[x] != x: x = par[x]
            return x
        s = 0.0; nk = 0; fi = None; hf = None
        while True:
            s += rg.expovariate(1.0)
            i = rg.randrange(M + 1); j = rg.randrange(M + 1)
            if i == j:
                if i != 0 and rg.random() < pw: known[f(i)] = True
            else:
                a, b = f(i), f(j)
                if a != b: par[a] = b; known[b] = known[a] or known[b]
            nk = sum(1 for x in range(1, M + 1) if known[f(x)])
            if fi is None and nk >= 1: fi = s
            if hf is None and nk >= (M + 1) // 2: hf = s
            if nk == M: break
        out.append(s); half.append(hf); first.append(fi)
    m = lambda v: sum(v) / len(v)
    return m(out), m(half), m(first)
if __name__ == "__main__":
    for M in (1, 2, 4, 8, 16, 32):
        s, h, f = sim(M, 1500)
        print(M, round(math.sqrt(2 * s / M), 3), round(math.sqrt(2 * h / M), 3), round(math.sqrt(2 * f / M), 3))
