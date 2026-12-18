"""Exhaustive centered-span tests over split prime reductions of cyclotomic rings."""

import itertools
import json
import math
import cmath


def prime(q):
    return q >= 2 and all(q % k for k in range(2,math.isqrt(q)+1))


def generator(p):
    for g in range(1,p):
        if len({pow(g,i,p) for i in range(p-1)}) == p-1:
            return g
    raise ArithmeticError(p)


def first_split_prime(order):
    q = order+1
    while not prime(q):
        q += order
    return q


def rank(rows, modulus):
    """Row echelon rank with exact modular pivots."""
    pivots = {}
    for incoming in rows:
        row = list(incoming)
        for i in range(len(row)):
            if not row[i]:
                continue
            if i not in pivots:
                inverse = pow(row[i],-1,modulus)
                pivots[i] = [v*inverse % modulus for v in row]
                break
            factor = row[i]
            row = [(v-factor*u) % modulus for v,u in zip(row,pivots[i])]
    return len(pivots)


def columns_as_rows(matrix, columns, rows):
    return ([matrix[j][t] for t in columns] for j in rows)


def check_level(p):
    n = p-1
    ell = first_split_prime(p*n)
    root = generator(ell)
    z = pow(root,(ell-1)//p,ell)
    w = pow(root,(ell-1)//n,ell)
    g = generator(p)
    units = [pow(g,i,p) for i in range(n)]
    inv_n = pow(n,-1,ell)
    # t labels a nonzero additive frequency. Units are ordered as 1,g,...,g^(n-1).
    centered = {t:[(pow(z,t*x,ell)+inv_n) % ell for x in units] for t in range(1,p)}
    chars = [[pow(w,i*j,ell) for i in range(n)] for j in range(n)]
    coeff = [{t:inv_n*sum(value*chars[(-j)%n][i] for i,value in enumerate(vec)) % ell
              for t,vec in centered.items()} for j in range(n)]
    assert all(v==0 for v in coeff[0].values())
    assert rank(chars,ell)==n
    total = equ = additive_checks = reconstructions = 0
    cells = []
    for a in range(1,n):
        if n%a:
            continue
        b = n//a-1
        annihilator = tuple(range(a,n,a))
        subgroup = [pow(g,n//a*j,p) for j in range(a)]
        cosets = {tuple(sorted(t*h % p for h in subgroup)) for t in units}
        masks = [(B, tuple(j for j in range(1,n) if j not in B))
                 for B in itertools.combinations(range(1,n),b)]
        count = equal = 0
        for A in itertools.combinations(range(1,p),a):
            assert rank(columns_as_rows(coeff,A,range(1,n)),ell)==a
            additive_checks += 1
            for B,remaining in masks:
                # The quotient by the selected character span deletes exactly
                # these Fourier coordinates. Rank is found without using cosets.
                dimension = a-rank(columns_as_rows(coeff,A,remaining),ell)
                predicted = (A in cosets and B==annihilator)
                assert dimension==int(predicted), (p,ell,A,B,dimension)
                if dimension:
                    beta = [sum(coeff[j][t] for t in A) % ell for j in range(n)]
                    assert tuple(j for j,v in enumerate(beta) if v) == B
                    for i in range(n):
                        lhs = sum(centered[t][i] for t in A) % ell
                        rhs = sum(beta[j]*chars[j][i] for j in B) % ell
                        assert lhs==rhs
                    reconstructions += 1
                    equal += 1
                count += 1
        assert count==math.comb(n,a)*math.comb(n-1,b)
        assert equal==n//a
        cells.append([a,b,count,equal])
        total+=count
        equ+=equal
    return {"p":p,"split_prime":ell,"pairs":total,"dimension_one":equ,
            "independent_additive_sets":additive_checks,"reconstructed":reconstructions,
            "cells_a_b_pairs_equal":cells}


def coefficient_example():
    p,g,A,B = 7,3,(1,6),(2,4)
    n = p-1
    xs = [pow(g,i,p) for i in range(n)]
    f = [sum(cmath.exp(2j*math.pi*(t*x % p)/p)+1/n for t in A) for x in xs]
    beta = [sum(f[i]*cmath.exp(-2j*math.pi*j*i/n) for i in range(n))/n
            for j in range(n)]
    assert all(abs(beta[j])<1e-12 for j in range(n) if j not in B)
    assert all(abs(beta[j])>1e-3 for j in B)
    for i in range(n):
        value = sum(beta[j]*cmath.exp(2j*math.pi*j*i/n) for j in B)
        assert abs(f[i]-value)<1e-12
    return {"p":p,"generator":g,"A":A,"B":B,"A_coefficients":[1,1],
            "B_coefficients_real_imag":[[round(beta[j].real,10),round(beta[j].imag,10)] for j in B]}


if __name__ == "__main__":
    audit = [check_level(p) for p in (3,5,7,11,13)]
    print(json.dumps({"ok":True,"pairs":sum(row["pairs"] for row in audit),
                      "dimension_one":sum(row["dimension_one"] for row in audit),
                      "levels":audit,"coefficient_sanity":coefficient_example()},sort_keys=True))
