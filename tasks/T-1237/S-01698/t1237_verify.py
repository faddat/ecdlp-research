#!/usr/bin/env python3
"""T-1237 stdlib verifier + statistical summary for the 3-policy x 3-size run."""
import json, math, random, statistics
from t1237_curves import Curve, is_prime

BITS = (24, 28, 32)
POLICIES = ('g6', 'pi7', 'neg')
SEEDS = 100
B = 5000
BATCH_W = 64
# T-1199 single-thread fit: M ~= S ~= a/3 = 9.5906 ns; I = 441.641 ns.
WEIGHT_I = 441.641 / (28.7718 / 3.0)
ADD_M = 5 - 3 / BATCH_W
ADD_S = 1.0
ADD_I = 1 / BATCH_W


def field_vector(run):
    """Exact charged (M,S,I) for this run under the W=64 affine batch model."""
    no, npi = run['n_ordinary'], run['n_pi7']
    if run['policy'] == 'g6':
        return no * (ADD_M + 2), no * ADD_S, no * ADD_I
    if run['policy'] == 'neg':
        return no * ADD_M, no * ADD_S, no * ADD_I
    if run['policy'] == 'pi7':
        # normal: batch add + 2M G6 canonicalization
        # pi7 path: double + add -phi(R) + add jump (3 batch adds), +1M phi +2M canon
        return (no * (ADD_M + 2) + npi * (3 * ADD_M + 3),
                no * ADD_S + npi * 4.0,
                no * ADD_I + npi * (3 * ADD_I))
    raise ValueError(run['policy'])


def quantiles(v):
    v = sorted(v)
    n = len(v)
    return {'mean': sum(v) / n, 'median': statistics.median(v),
            'p90': v[int(math.ceil(0.9 * n)) - 1], 'min': v[0], 'max': v[-1]}


def boot_mean_ci(v, rng, B=B):
    n = len(v)
    m = []
    for _ in range(B):
        s = 0.0
        for __ in range(n):
            s += v[rng.randrange(n)]
        m.append(s / n)
    m.sort()
    return [m[int(0.025 * B)], m[int(0.975 * B) - 1]]


def boot_ratio_ci(a, b, rng, B=B):
    n = len(a)
    m = []
    for _ in range(B):
        sa = sb = 0.0
        for __ in range(n):
            i = rng.randrange(n)
            sa += a[i]; sb += b[i]
        m.append(sa / sb)
    m.sort()
    return [m[int(0.025 * B)], m[int(0.975 * B) - 1]]


def main():
    C = json.load(open('t1237_curves.json'))
    D = json.load(open('t1237_results.json'))
    checks = []
    # --- certificate of the three curves and the descending 7-isogeny codomains
    for bits in BITS:
        c = C[str(bits)]; p, r, b = c['p'], c['r'], c['b']
        assert c['bits'] == bits
        assert is_prime(p) and is_prime(r) and p % 3 == 1 and p % 4 == 3
        assert p.bit_length() == bits and r < p
        E = Curve(p, 0, b); P = tuple(c['P'])
        assert (P[1] * P[1] - (P[0] ** 3 + b)) % p == 0
        assert E.mul(r, P) is None
        beta, lam = c['beta'], c['lam']
        assert beta != 1 and pow(beta, 3, p) == 1
        assert (lam * lam + lam + 1) % r == 0
        assert E.mul(lam, P) == (beta * P[0] % p, P[1])
        d = c['desc']; Ap, Bp = d['Ap'], d['Bp']; P2 = tuple(d['Pprime'])
        disc = (4 * Ap ** 3 + 27 * Bp ** 2) % p
        assert Ap != 0 and disc != 0
        j = 1728 * (4 * Ap ** 3 % p) * pow(disc, -1, p) % p
        assert j != 0 and j != 1728 % p
        E2 = Curve(p, Ap, Bp)
        assert (P2[1] * P2[1] - (P2[0] ** 3 + Ap * P2[0] + Bp)) % p == 0
        assert E2.mul(r, P2) is None
        assert len(d['kernel']) == 4 and d['kernel'][3] == 1
        checks.append(bits)

    # --- all 900 solves, verified from the recorded secret and found scalar
    counts = {}
    for run in D['runs']:
        bits = run['bits']; pol = run['policy']; c = C[str(bits)]
        E = Curve(c['p'], 0, c['b']); P = tuple(c['P'])
        n = int(run['n']); found = int(run['found_n'])
        Q = E.mul(n, P)
        assert E.mul(found, P) == Q
        assert run['verified'] is True
        assert run['seed_index'] in range(SEEDS)
        counts[(bits, pol)] = counts.get((bits, pol), 0) + 1
    for bits in BITS:
        for pol in POLICIES:
            assert counts[(bits, pol)] == SEEDS

    # --- per-cell statistics
    stats = {}; rng = random.Random(12370001)
    for bits in BITS:
        sq = math.sqrt(C[str(bits)]['r']); stats[str(bits)] = {}; vals={}
        for pol in POLICIES:
            runs = sorted((x for x in D['runs'] if x['bits'] == bits and x['policy'] == pol),
                          key=lambda x: x['seed_index'])
            walk = [x['steps'] / sq for x in runs]
            adds = [x['group_adds'] / sq for x in runs]
            fw = [sum((m, s, WEIGHT_I * inv)) / sq for m, s, inv in
                  (field_vector(x) for x in runs)]
            vals[pol] = (walk, adds, fw)
            qw, qa, qf = quantiles(walk), quantiles(adds), quantiles(fw)
            stats[str(bits)][pol] = {
                'walk_steps_over_sqrt_r': {**qw, 'ci95': boot_mean_ci(walk, rng)},
                'group_adds_over_sqrt_r': {**qa, 'ci95': boot_mean_ci(adds, rng)},
                'field_weight_over_sqrt_r': {**qf, 'ci95': boot_mean_ci(fw, rng)},
                'mean_M_per_step': 0.0, 'mean_S_per_step': 0.0, 'mean_I_per_step': 0.0,
            }
            # mean operation counts per walk step (sum over runs / sum of steps)
            ms = [field_vector(x) for x in runs]
            total_steps = sum(x['steps'] for x in runs)
            stats[str(bits)][pol]['mean_M_per_step'] = sum(m for m,s,i in ms) / total_steps
            stats[str(bits)][pol]['mean_S_per_step'] = sum(s for m,s,i in ms) / total_steps
            stats[str(bits)][pol]['mean_I_per_step'] = sum(i for m,s,i in ms) / total_steps
        # paired-seed ratio bootstrap (same seed index uses same n and same random table)
        for num, den in (('neg', 'g6'), ('pi7', 'g6')):
            aw, ag, af = vals[num]; bw, bg, bf = vals[den]
            stats[str(bits)][f'ratio_{num}_over_{den}'] = {
                'walk': {'value': sum(aw) / sum(bw), 'ci95': boot_ratio_ci(aw, bw, rng)},
                'group_adds': {'value': sum(ag) / sum(bg), 'ci95': boot_ratio_ci(ag, bg, rng)},
                'field_weight': {'value': sum(af) / sum(bf), 'ci95': boot_ratio_ci(af, bf, rng)},
            }
    # --- pooled over the three sizes (each of 300 runs equally weighted)
    pooled = {}
    for pol in POLICIES:
        w = []; a = []; fw = []
        for bits in BITS:
            sq = math.sqrt(C[str(bits)]['r'])
            runs = [x for x in D['runs'] if x['bits'] == bits and x['policy'] == pol]
            w += [x['steps'] / sq for x in runs]
            a += [x['group_adds'] / sq for x in runs]
            fw += [sum((m, s, WEIGHT_I * inv)) / sq for m, s, inv in
                   (field_vector(x) for x in runs)]
        pooled[pol] = {'walk_steps_over_sqrt_r': {**quantiles(w), 'ci95': boot_mean_ci(w, rng)},
                       'group_adds_over_sqrt_r': {**quantiles(a), 'ci95': boot_mean_ci(a, rng)},
                       'field_weight_over_sqrt_r': {**quantiles(fw), 'ci95': boot_mean_ci(fw, rng)}}

    summary = {
        'ok': True,
        'curves_certified': checks,
        'solves_verified': len(D['runs']),
        'seeds_per_cell': SEEDS,
        'all_solves_verified': True,
        'stats': stats,
        'pooled': pooled,
        'theory': {'ideal_G6_sqrt_pi_over_12': math.sqrt(math.pi / 12),
                   'ideal_G2_sqrt_pi_over_4': math.sqrt(math.pi / 4),
                   'sqrt3': math.sqrt(3), 'batch_W': BATCH_W,
                   'weight_I_in_MS_units': WEIGHT_I,
                   'weight_formula': 'M + S + 46.04936 I'},
        'note': 'Empirical step counts include all escape/trail-restart steps; no asymptotic claim.',
    }
    print(json.dumps(summary, separators=(',', ':'), sort_keys=True))


if __name__ == '__main__':
    main()
