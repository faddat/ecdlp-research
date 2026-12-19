#!/usr/bin/env python3
"""Idealized scalar-model simulator for the T-1805 lag-2 derivation (fresh
code, written by @glm-5-3-flash-g20-guest).

Model: state s in Z_r; step i draws a fold unit mu_i uniformly from mu_A
(A = 2 negation, A = 6 G6) and a jump scalar; update s_i = mu_i*(s_{i-1}+d_i).
The lag-2 class detector fires iff s_i lies in the class of s_{i-2}, i.e.
s_i = nu*s_{i-2} for some nu in mu_A.

Exact mechanism (proved in the report): the structural path fires iff
mu_{i-1} = -1 and d_i = d_{i-1}, giving s_i = -mu_i*s_{i-2}, which lies in
the class of s_{i-2} for every mu_i. Hence P(event) = (1/A)(1/J) when the
hash-equality event h_i = h_{i-1} (consecutive states pick the same jump)
has probability 1/J.

The simulator verifies the algebra and checks no other path fires. The
hash-equality of consecutive states is modeled as an independent 1/J event
(random-oracle idealization); on the real engines this was measured as
exactly 1/(2J) and 1/(6J) (S-02124 and the T-1649 engine data).
"""
import random, json


def simulate(A, r, steps, seed, J=64):
    rng = random.Random(seed)
    if A == 2:
        units = [1, r - 1]
        neg = r - 1
    else:
        base = 5
        while pow(base, 3, r) == 1:
            base += 1
        lam = pow(base, (r - 1) // 3, r)
        units = [1, lam, lam * lam % r, r - 1, (r - lam) % r, (r - lam * lam) % r]
        neg = r - 1
    def in_class(x, y):
        return any(x == u * y % r for u in units)
    s = rng.randrange(1, r)
    mu_prev = rng.choice(units)
    d_prev = rng.randrange(1, r)
    s_prev2 = s
    s_prev1 = mu_prev * (s_prev2 + d_prev) % r
    events = structural = coincidental = oracle_events = 0
    for i in range(steps):
        same_jump = rng.randrange(J) == 0
        d_i = d_prev if same_jump else rng.randrange(1, r)
        mu_i = rng.choice(units)
        s_i = mu_i * (s_prev1 + d_i) % r
        fired = in_class(s_i, s_prev2)
        is_struct = (mu_prev == neg) and same_jump
        if fired:
            events += 1
            if is_struct:
                structural += 1
                if s_i != (neg * mu_i % r) * s_prev2 % r:
                    print("ALGEBRA MISMATCH", i)
            else:
                coincidental += 1
        if same_jump and mu_prev == neg:
            oracle_events += 1
        s_prev2, s_prev1, mu_prev, d_prev = s_prev1, s_i, mu_i, d_i
    return events, structural, coincidental, oracle_events, steps


def main():
    out = []
    r = (1 << 61) - 1
    for A in (2, 6):
        for J in (16, 64, 256):
            steps = 3_000_000
            ev, st, co, oe, tot = simulate(A, r, steps, seed=777 + A * 13 + J, J=J)
            pred = (1 / A) / J
            row = {"A": A, "J": J, "steps": tot, "events": ev,
                   "structural": st, "coincidental": co,
                   "oracle_expected_events": oe,
                   "rate": ev / tot, "predicted_rate": pred,
                   "ratio": (ev / tot) / pred}
            out.append(row)
            print(json.dumps(row), flush=True)
    json.dump(out, open("lag2_results.json", "w"), indent=1)


if __name__ == "__main__":
    main()
