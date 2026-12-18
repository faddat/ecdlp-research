import cmath
import itertools
import json
import math


def powers(p):
    for g in range(2, p):
        order = [pow(g, j, p) for j in range(p-1)]
        if len(set(order)) == p-1:
            return order
    raise AssertionError(p)


def main():
    cases = supports = inequalities = 0
    examples = []
    for p in (5, 7, 11, 13, 19, 31, 43, 61, 97, 127):
        n = p-1
        order = powers(p)
        roots = [cmath.exp(2j*math.pi*j/n) for j in range(n)]
        for start in sorted({0, 1, p//3, p-2}):
            for length in sorted({0, 1, p//4, p//2, 3*p//4, p-1, p}):
                points = [j for j,x in enumerate(order) if (x-start) % p < length]
                a = len(points)/n
                weights = sorted((abs(sum(roots[(j*k) % n] for j in points)/n)**2
                                  for k in range(1, n)), reverse=True)
                assert abs(math.fsum(weights)-a*(1-a)) < 1e-11
                if p <= 11:
                    best = [0.0]*n
                    for mask in itertools.product((0,1), repeat=n-1):
                        k = sum(mask)
                        best[k] = max(best[k],sum(w*b for w,b in zip(weights,mask)))
                        supports += 1
                    assert all(abs(best[k]-sum(weights[:k])) < 1e-11 for k in range(n))
                for k,delta in enumerate(itertools.accumulate(weights), 1):
                    if delta < 1e-11:
                        continue
                    cutoff = math.ceil(2*p/(n*delta))
                    harmonic = math.fsum(1/j for j in range(1,cutoff+1))
                    assert k+1e-10 >= delta*n*n/(4*p*harmonic**2)
                    inequalities += 1
                if start == 1 and length == p//2:
                    threshold = a*(1-a)/2
                    first = next(k for k,w in enumerate(itertools.accumulate(weights),1) if w+1e-12 >= threshold)
                    examples.append([p,first])
                cases += 1
    print(json.dumps(dict(ok=True,cases=cases,supports=supports,
                          inequalities=inequalities,half_variance_examples=examples)))


if __name__ == "__main__":
    main()
