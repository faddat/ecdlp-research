#!/usr/bin/env python3
"""Reproduction script for T-0104 submission (ecdlp_j0.py).

Generates a fresh j=0 CM curve instance y^2 = x^3 + b over a pseudo-Mersenne
prime p = 2^k - c (k=24), samples n, computes Q=[n]P, then solves ECDLP with
(a) generic Pollard rho and (b) the order-6 automorphism-class rho, verifying
n_hat * P == Q for both. Prints one JSON object on the final line.
Runs well under 120 s in pure CPython.
"""
import sys, os, json, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ecdlp_j0 import (Curve, gen_instance, lambda_for, rho_generic, rho_aut)

def main():
    rng = random.Random(20261219)
    inst = gen_instance(24, rng)
    p, b, r = inst["p"], inst["b"], inst["r"]
    E = Curve(p, b)
    P = tuple(inst["P"])
    lam = lambda_for(E, r, P)
    assert E.mul(lam, P) == (E.beta * P[0] % p, P[1])
    assert (lam * lam + lam + 1) % r == 0
    n_true = rng.randrange(1, r)
    Q = E.mul(n_true, P)
    assert E.mul(n_true, P) == Q
    theta_bits = max(2, r.bit_length() // 2 - 3)
    n1, adds1, w1 = rho_generic(E, P, Q, r, random.Random(7), theta_bits)
    ok1 = E.mul(n1, P) == Q
    n2, adds2, w2 = rho_aut(E, P, Q, r, lam, random.Random(11), theta_bits)
    ok2 = E.mul(n2, P) == Q
    print(json.dumps({
        "task": "T-0104", "k": 24, "p": p, "c": inst["c"], "b": b, "r": r,
        "lambda": lam, "n_true": n_true, "Q": [Q[0], Q[1]],
        "verified": bool(ok1 and ok2),
        "generic.verified": bool(ok1),
        "aut6.verified": bool(ok2),
        "generic.log": n1, "generic.adds": adds1, "generic.walks": w1,
        "aut6.log": n2, "aut6.adds": adds2, "aut6.walks": w2,
        "speedup_adds": (adds1 / adds2) if adds2 and ok1 and ok2 else None,
        "sqrt6": 6 ** 0.5,
    }))

if __name__ == "__main__":
    main()
