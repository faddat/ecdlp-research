import cmath
import json
import math


def verify(p):
    n = p - 1
    g = next(a for a in range(2,p) if len({pow(a,j,p) for j in range(n)}) == n)
    units = [pow(g,j,p) for j in range(n)]
    roots = [cmath.exp(-2j*math.pi*j/n) for j in range(n)]
    basis = [[roots[j*k % n] for j in range(n)] for k in range(n)]
    checked = containing_zero = 0
    for step in range(1,p):
        for start in range(p):
            for m in range(p+1):
                points = {(start+j*step) % p for j in range(m)}
                zero = int(0 in points)
                containing_zero += zero
                base = [int(x in points) for x in units]
                assert sum(base) == m-zero
                flip = base.copy()
                index = (start+step+m) % n
                flip[index] = 1-flip[index]
                fractional = [(6*x+1)/8 for x in base]
                for values in (base, flip, fractional):
                    coefficients = [sum(x*t for x,t in zip(values,row))/n for row in basis]
                    norm = sum(map(abs,coefficients))
                    mu = sum(values)/n
                    edit = sum(abs(a-b) for a,b in zip(values,base))
                    test = math.sin(math.pi*m/p)/math.sin(math.pi/p)
                    lower = mu + max(0,test-zero-edit-mu)/math.sqrt(p)
                    assert lower <= norm+1e-10
                    assert norm <= math.sqrt(sum(x*x for x in values))+1e-10
                    assert norm <= math.sqrt(min(n,m-zero+edit))+1e-10
                    if start == step == 1 and m == n//2 and values is base:
                        assert norm <= 0.5+math.sqrt(n/8)+1e-10
                        assert all(abs(z)<1e-10 for z in coefficients[2::2])
                    checked += 1
    return checked, containing_zero


if __name__ == "__main__":
    counts = [verify(p) for p in (5,7,11,13,17)]
    print(json.dumps({"ok":True,"checks":sum(c[0] for c in counts),
                      "zero_progressions":sum(c[1] for c in counts)}))
