#!/usr/bin/env python3
"""Cross-check: the C engine and the independent Python reference must agree on every
output field of complete small runs, in both escape modes and both class sizes."""
import json, subprocess, sys, os, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import importlib.util
def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m); return m
G = load('g', os.path.join(HERE, 'gen_curves_shim.py'))
R = load('r', os.path.join(HERE, 'ref_nw.py'))

def small_general(bits, seed):
    cs, _ = G.find(bits, 1, 1, seed)
    c = cs[0]
    return dict(A=2, p=c['p'], a=c['a'], b=c['b'], beta=0, r=c['r'], lam=0,
                Px=c['Px'], Py=c['Py'], Qx=c['targets'][0]['Qx'], Qy=c['targets'][0]['Qy'],
                n=c['targets'][0]['n'])

def small_cm(bits, seed):
    rng = random.Random(seed)
    while True:
        p = rng.randrange(1 << (bits-1), 1 << bits) | 1
        if p % 3 != 1 or not G.is_prime(p): continue
        g = 2
        while pow(g, (p-1)//3, p) == 1: g += 1
        beta = pow(g, (p-1)//3, p)
        for _ in range(12):
            b = rng.randrange(1, p)
            P = G.point_on(p, 0, b, rng)
            if P is None: continue
            t = G.trace(p, 0, b, P)
            if t is None: continue
            r = p + 1 - t
            if not G.is_prime(r) or r.bit_length() != bits: continue
            add, mul = G.mk(p, 0, b)
            if mul(r, P) is not None: continue
            phiP = (beta * P[0] % p, P[1])
            lam = None
            for cand in [x for x in range(r) if (x*x + x + 1) % r == 0] if r < 4000 else []:
                if mul(cand, P) == phiP: lam = cand; break
            if lam is None:
                # solve lam^2+lam+1=0 mod r by Tonelli on -3, then pick the root matching phi
                d = G.tonelli((-3) % r, r)
                if d is None: continue
                for cand in (((-1 + d) * pow(2, -1, r)) % r, ((-1 - d) * pow(2, -1, r)) % r):
                    if (cand*cand + cand + 1) % r == 0 and mul(cand, P) == phiP: lam = cand; break
            if lam is None: continue
            k = rng.randrange(1, r); Q = mul(k, P)
            return dict(A=6, p=p, a=0, b=b, beta=beta, r=r, lam=lam,
                        Px=P[0], Py=P[1], Qx=Q[0], Qy=Q[1], n=k)

FIELDS = ['solved','k','adds','dps','escapes','capped','restarts','degen'] + ['lag%d'%g for g in range(2,17)]
def compare(inst, emode, J, DB, capmult, seed, maxadds):
    args = [inst['A'], emode, inst['p'], inst['a'], inst['b'], inst['beta'], inst['r'], inst['lam'],
            inst['Px'], inst['Py'], inst['Qx'], inst['Qy'], J, DB, capmult, seed, maxadds]
    c = subprocess.run([os.path.join(HERE,'nw')] + [str(v) for v in args],
                       capture_output=True, text=True).stdout.split()
    c = [int(v) for v in c]
    py = R.run(*args)
    same = (c == py)
    return same, c, py, dict(zip(FIELDS, c))

if __name__ == '__main__':
    out = {'cases': []}
    bits = 30
    gi = small_general(bits, 991); ci = small_cm(bits, 991)
    for inst, label in ((gi, 'negation A=2'), (ci, 'order-6 A=6')):
        for emode in (0, 1):
            same, c, py, named = compare(inst, emode, 32, 6, 50, 4242, 40000000)
            okk = named['solved'] == 1 and named['k'] == inst['n']
            print('%-12s emode=%d  engine==reference: %s   solved=%d  k==n: %s  adds=%d  escapes=%d  lag2=%d'
                  % (label, emode, same, named['solved'], okk, named['adds'], named['escapes'], named['lag2']))
            if not same:
                print('   C :', c); print('   PY:', py)
            out['cases'].append({'label': label, 'emode': emode, 'match': same,
                                 'solved': named['solved'], 'k_equals_planted': okk,
                                 'fields': named, 'p': inst['p'], 'r': inst['r']})
    out['all_match'] = all(c['match'] for c in out['cases'])
    out['all_solved_correctly'] = all(c['k_equals_planted'] for c in out['cases'])
    json.dump(out, open(os.path.join(HERE,'xcheck_data.json'),'w'), indent=1)
    print('all_match:', out['all_match'], ' all_solved_correctly:', out['all_solved_correctly'])
