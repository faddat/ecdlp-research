#!/usr/bin/env python3
"""T-1237 full controlled run: 50 seeds per (size,policy), 9 cells, 450 solves."""
import json, random, time, math, sys
import t1237_rho as rho

BITS = (24, 28, 32)
POLICIES = ('g6', 'pi7', 'neg')
SEEDS = 100
DP_BITS = {24: 4, 28: 5, 32: 6}


def main():
    C = json.load(open('t1237_curves.json'))
    out = {'bits': list(BITS), 'policies': list(POLICIES), 'seeds': SEEDS,
           'dp_bits': DP_BITS, 'curves': {},
           'runs': []}
    t0 = time.time()
    for bits in BITS:
        c = C[str(bits)]
        out['curves'][str(bits)] = {k: c[k] for k in
            ('bits','p','b','r','P','beta','lam')}
        out['curves'][str(bits)]['desc'] = c['desc']
        ctx = rho.make_ctx(c)
        r = c['r']
        srng = random.Random(12370000 + bits)
        secrets = [1 + srng.randrange(r - 1) for _ in range(SEEDS)]
        for i, n in enumerate(secrets):
            # per-seed random 64-jump table and hash salt (shared by its 3 policies)
            trng = random.Random(0x1237B000 + bits * 1000 + i)
            sc = [trng.randrange(1, r) for _ in range(rho.NS)]
            jumps = [ctx['E'].mul(s, ctx['P']) for s in sc]
            salt = trng.getrandbits(32)
            cctx = dict(ctx); cctx['sc'] = sc; cctx['jumps'] = jumps; cctx['salt'] = salt
            cctx.pop('_jumps2', None)
            for pi, policy in enumerate(POLICIES):
                Q = ctx['E'].mul(n, ctx['P'])
                Qp = ctx['E2'].mul(n, ctx['P2'])
                rng = random.Random(0x1237A000 + bits * 1000 + pi * 100 + i)
                t1 = time.time()
                res = rho.run_one(cctx, Qp if policy == 'neg' else Q,
                                  policy, DP_BITS[bits], rng)
                assert res['ok'] and res['n'] == n, (bits, policy, i, res)
                ver = ctx['E'].mul(res['n'], ctx['P']) == Q
                assert ver
                out['runs'].append({
                    'bits': bits, 'policy': policy, 'seed_index': i,
                    'n': str(n), 'found_n': str(res['n']), 'verified': ver,
                    'steps': res['steps'], 'group_adds': res['group_adds'],
                    'n_ordinary': res['n_ordinary'], 'n_pi7': res['n_pi7'],
                    'escapes': res['escapes'], 'invalid': res['invalid'],
                    'trail_restarts': res['restarts'], 'salt': salt,
                    'seconds': round(time.time() - t1, 4),
                })
            print('finished', bits, policy, 'elapsed', round(time.time() - t0, 1),
                  flush=True)
    out['elapsed_seconds'] = round(time.time() - t0, 2)
    json.dump(out, open('t1237_results.json', 'w'), indent=1)
    print('DONE', len(out['runs']), 'solves', out['elapsed_seconds'], 's')


if __name__ == '__main__':
    main()
