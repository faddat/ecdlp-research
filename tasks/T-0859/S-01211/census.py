"""T-0859 R5.2: exact census of degree-2/3 summation relation yield, all p<400.
Integer arithmetic over F_p only. One curve per F_p-isomorphism class (a,b)~(a u^4, b u^6)."""
import json, math, sys, random
from collections import defaultdict

def primes_upto(n):
    s = [True]*(n+1); s[0]=s[1]=False
    for i in range(2,int(n**.5)+1):
        if s[i]:
            for j in range(i*i,n+1,i): s[j]=False
    return [i for i in range(n+1) if s[i]]

def factor_largest(n):
    best, d = 1, 2
    while d*d <= n:
        while n % d == 0: best, n = d, n//d
        d += 1
    return n if n > 1 else best

def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        l = (3*x1*x1+a)*pow(2*y1,-1,p) % p
    else:
        l = (y2-y1)*pow(x2-x1,-1,p) % p
    x3 = (l*l-x1-x2) % p
    return (x3, (l*(x1-x3)-y1) % p)

def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R

def census_curve(p, a, b, rng):
    sq = defaultdict(list)
    for y in range(p): sq[y*y % p].append(y)
    pts = []
    for x in range(p):
        for y in sq.get((x**3+a*x+b) % p, ()): pts.append((x,y))
    N = len(pts)+1
    r = factor_largest(N)
    if r < 11: return None
    h = N//r
    G = None
    for Q in rng.sample(pts, len(pts)):
        G = mul(h, Q, a, p)
        if G is not None: break
    if G is None: return None
    # subgroup table: index k -> point kG
    tab = [None]*r; cur = None
    for k in range(r):
        tab[k] = cur; cur = add(cur, G, a, p)
    assert cur is None  # [r]G = O
    res = {'p':p,'a':a,'b':b,'N':N,'r':r}
    order = sorted(range(1,r), key=lambda k:(tab[k][0], k))
    for m in (2,3):
        f = int(math.ceil(2*r**(1.0/m)))
        f += f % 2
        f = min(f, r-1)
        F = order[:f]
        cnt = [0]*r
        deg = 0
        if m == 2:
            for i in range(f):
                for j in range(i+1,f):
                    cnt[(F[i]+F[j]) % r] += 1
        else:
            for i in range(f):
                for j in range(i+1,f):
                    for l in range(j+1,f):
                        s = (F[i]+F[j]+F[l]) % r
                        cnt[s] += 1
                        if (F[i]+F[j]) % r == 0 or (F[i]+F[l]) % r == 0 or (F[j]+F[l]) % r == 0: deg += 1
        cnt0 = cnt[0]
        c = cnt[1:]
        tot = sum(c); n = r-1
        lam = tot/n
        cov = sum(1 for v in c if v > 0)
        var = sum((v-lam)**2 for v in c)/n
        res[m] = dict(f=f, tot=tot, cov=cov, lam=lam, var=var, deg=deg, zero=cnt0)
    # spot-check index arithmetic against explicit group law on 30 random triples/pairs
    for _ in range(30):
        i,j,l = rng.sample(range(1,r),3)
        assert add(add(tab[i],tab[j],a,p),tab[l],a,p) == tab[(i+j+l) % r]
    return res

def run(pmax=400):
    rng = random.Random(1)
    out = []
    for p in primes_upto(pmax):
        if p <= 3: continue
        seen = bytearray(p*p)
        u4 = [pow(u,4,p) for u in range(1,p)]
        u6 = [pow(u,6,p) for u in range(1,p)]
        for a in range(p):
            for b in range(p):
                if seen[a*p+b]: continue
                for i in range(p-1): seen[(a*u4[i] % p)*p + (b*u6[i] % p)] = 1
                if (4*a**3+27*b*b) % p == 0: continue
                c = census_curve(p,a,b,rng)
                if c: out.append(c)
    return out

def summarize(out):
    groups = {'r<p':[], 'r=p':[], 'r>p':[]}
    for c in out:
        groups['r<p' if c['r']<c['p'] else 'r=p' if c['r']==c['p'] else 'r>p'].append(c)
    summ = {}
    for g, cs in groups.items():
        if not cs: summ[g] = {'curves':0}; continue
        e = {'curves': len(cs)}
        for m in (2,3):
            # ratio of mean yield per target to heuristic f^m/(m! p)
            ratios = []; rr = []; disp = []
            covobs = covexp = 0.0; covvar = 0.0
            for c in cs:
                d = c[m]; heur = d['f']**m/math.factorial(m)/c['p']
                ratios.append(d['lam']/heur); rr.append(d['lam']/(d['f']**m/math.factorial(m)/c['r']))
                n = c['r']-1
                pe = 1-math.exp(-d['lam'])
                covobs += d['cov']; covexp += n*pe; covvar += n*pe*(1-pe)
                if d['lam'] > 0: disp.append(d['var']/d['lam'])
            ratios.sort()
            mean = sum(ratios)/len(ratios)
            sd = (sum((x-mean)**2 for x in ratios)/len(ratios))**.5
            e[str(m)] = dict(ratio_r_mean=round(sum(rr)/len(rr),4), ratio_r_sd=round((sum((x-sum(rr)/len(rr))**2 for x in rr)/len(rr))**.5,4), ratio_r_min=round(min(rr),4), ratio_r_max=round(max(rr),4), ratio_mean=round(mean,4), ratio_sd=round(sd,4), ratio_min=round(ratios[0],4),
                             ratio_max=round(ratios[-1],4), coverage_obs=int(covobs), coverage_poisson=round(covexp,1),
                             coverage_z=round((covobs-covexp)/covvar**.5,2), dispersion_mean=round(sum(disp)/len(disp),4))
        summ[g] = e
    return summ

if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    out = run(pmax)
    s = summarize(out)
    s['curves_total'] = len(out)
    s['ok'] = len(out) > 0
    print(json.dumps(s))
    print(json.dumps({'ok': s['ok'], 'curves_total': len(out)}))
