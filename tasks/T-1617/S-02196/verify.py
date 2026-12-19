#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for T-1617.
Re-certifies every curve, re-checks every recovered scalar, and recomputes every published
mean, ratio, CI and cycle-event rate from the raw per-run records.  Prints JSON."""
import base64, json, math, random, sys, zlib, collections

_MR=(2,3,5,7,11,13,17,19,23,29,31,37)
def is_prime(n):
    if n<2: return False
    for q in _MR:
        if n%q==0: return n==q
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in _MR:
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def isqrt(n):
    x=int(n**0.5)+2
    while x*x>n: x-=1
    while (x+1)*(x+1)<=n: x+=1
    return x
def padd(A,B,p):
    if A is None: return B
    if B is None: return A
    x1,y1=A; x2,y2=B
    if x1==x2:
        if (y1+y2)%p==0: return None
        lam=3*x1*x1%p*pow(2*y1%p,-1,p)%p
    else:
        lam=(y2-y1)%p*pow((x2-x1)%p,-1,p)%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)
def pmul(k,A,p):
    R=None; Q=A; k%= (1<<256)
    while k:
        if k&1: R=padd(R,Q,p)
        Q=padd(Q,Q,p); k>>=1
    return R

def certify(inst):
    seen={}
    for i in inst:
        key=(i['p'],i['b'])
        p,b,r,beta,lam=i['p'],i['b'],i['r'],i['beta'],i['lam']
        P=(i['Px'],i['Py']); Q=(i['Qx'],i['Qy'])
        if key not in seen:
            assert is_prime(p), 'p not prime'
            assert is_prime(r), 'r not prime'
            assert p%3==1, 'p != 1 mod 3'
            assert (27*b*b)%p!=0, 'singular'
            assert (P[1]*P[1]-P[0]**3-b)%p==0, 'P off curve'
            assert pmul(r,P,p) is None, '[r]P != O'
            assert r>4*isqrt(p), 'order not pinned by Hasse'
            assert pow(beta,3,p)==1 and beta!=1, 'beta not a primitive cube root'
            assert (lam*lam+lam+1)%r==0, 'lambda not a primitive cube root mod r'
            assert pmul(lam,P,p)==(beta*P[0]%p,P[1]), 'phi(P) != [lambda]P'
            seen[key]=True
        assert (Q[1]*Q[1]-Q[0]**3-b)%p==0, 'Q off curve'
        assert pmul(i['n'],P,p)==Q, 'Q != [n]P'
    return len(seen)

def load_rows_text(text):
    rows=[]
    for line in text.splitlines():
        if line.startswith('#') or line.startswith('bits'): continue
        f=line.split()
        if len(f)<14: continue
        rows.append(dict(bits=int(f[0]),idx=int(f[1]),curve=int(f[2]),J=int(f[3]),cap=int(f[4]),
            solved=int(f[5]),k=int(f[6]),adds=int(f[7]),dps=int(f[8]),ev2=int(f[9]),ev3=int(f[10]),
            ev4=int(f[11]),capped=int(f[12]),restarts=int(f[13])))
    return rows

def boot_mean(rows,inst,J,cap,B=4000,seed=1618):
    """cluster bootstrap on curves, every target of a resampled curve kept"""
    rng=random.Random(seed); by=collections.defaultdict(list)
    for r in rows:
        if r['J']==J and r['cap']==cap and r['solved']==1:
            by[r['curve']].append(r['adds']/math.sqrt(inst[r['idx']]['r']))
    cs=sorted(by)
    if not cs: return (float('nan'),)*3
    ssum=[sum(by[c]) for c in cs]; scnt=[len(by[c]) for c in cs]
    pt=sum(ssum)/sum(scnt); reps=[]; L=len(cs)
    for _ in range(B):
        s1=0.0; c1=0
        for _ in range(L):
            j=rng.randrange(L); s1+=ssum[j]; c1+=scnt[j]
        reps.append(s1/c1)
    reps.sort()
    return pt,reps[int(0.025*B)],reps[int(0.975*B)-1]

def boot_ratio(rows,inst,J,cap,base,B=4000,seed=1617):
    """paired cluster bootstrap of mean(cap)/mean(base) within one J, solved in both arms"""
    rng=random.Random(seed); num={}; den={}
    for r in rows:
        if r['J']!=J: continue
        v=r['adds']/math.sqrt(inst[r['idx']]['r'])
        if r['cap']==cap and r['solved']==1: num[r['idx']]=v
        if r['cap']==base and r['solved']==1: den[r['idx']]=v
    common=sorted(set(num)&set(den))
    if not common: return (float('nan'),)*3+(0,)
    byc=collections.defaultdict(list)
    for i in common: byc[inst[i]['curve']].append(i)
    cs=sorted(byc)
    nsum=[sum(num[i] for i in byc[c]) for c in cs]
    dsum=[sum(den[i] for i in byc[c]) for c in cs]
    pt=sum(nsum)/sum(dsum); reps=[]; L=len(cs)
    for _ in range(B):
        a=b=0.0
        for _ in range(L):
            j=rng.randrange(L); a+=nsum[j]; b+=dsum[j]
        if b>0: reps.append(a/b)
    reps.sort()
    return pt,reps[int(0.025*len(reps))],reps[int(0.975*len(reps))-1],len(common)


def boot_capfit(rows,inst,J,B=4000,seed=1619):
    """Least-squares fit of mean cost against cap/2^DB over the three caps, cluster bootstrap on curves.
    A trapped trail wastes at most one cap of additions, so a linear cap term is the trapping signature."""
    rng=random.Random(seed)
    caps=(8,32,128)
    by={c:collections.defaultdict(list) for c in caps}
    for r in rows:
        if r['J']!=J or r['solved']!=1: continue
        if r['cap'] in by: by[r['cap']][r['curve']].append(r['adds']/math.sqrt(inst[r['idx']]['r']))
    curves=sorted(set().union(*[set(by[c]) for c in caps]))
    if not curves: return None
    agg={c:([sum(by[c].get(k,[]) ) for k in curves],[len(by[c].get(k,[])) for k in curves]) for c in caps}
    def fit(pick):
        ys=[]
        for c in caps:
            ssum,scnt=agg[c]; s1=sum(ssum[j] for j in pick); n1=sum(scnt[j] for j in pick)
            if n1==0: return None
            ys.append(s1/n1)
        xs=[c for c in caps]
        n=len(xs); sx=sum(xs); sy=sum(ys); sxx=sum(x*x for x in xs); sxy=sum(x*y for x,y in zip(xs,ys))
        den=n*sxx-sx*sx
        a=(n*sxy-sx*sy)/den; b=(sy-a*sx)/n
        return b,a
    base=fit(list(range(len(curves))))
    if base is None: return None
    b0=[];a0=[]
    for _ in range(B):
        pick=[rng.randrange(len(curves)) for _ in curves]
        f=fit(pick)
        if f: b0.append(f[0]); a0.append(f[1])
    b0.sort(); a0.sort()
    return dict(intercept=round(base[0],4), intercept_ci=[round(b0[int(0.025*len(b0))],4), round(b0[int(0.975*len(b0))-1],4)],
                slope=round(base[1],5), slope_ci=[round(a0[int(0.025*len(a0))],5), round(a0[int(0.975*len(a0))-1],5)])


def cross_check(path='xcheck_data.json', refpath='ref_walk.py'):
    """Re-derive complete walk runs with the pure-Python reference and compare with the recorded
    C-engine outputs.  No compiler is needed, so this runs inside the sandbox."""
    import importlib.util, os
    if not os.path.exists(path) or not os.path.exists(refpath): return None
    sp=importlib.util.spec_from_file_location("rf", refpath)
    rf=importlib.util.module_from_spec(sp); sp.loader.exec_module(rf)
    d=json.load(open(path)); agree=0
    for cs in d['cases']:
        P=(cs['Px'],cs['Py']); Q=(cs['Qx'],cs['Qy'])
        got=rf.run(cs['p'],cs['b'],cs['beta'],cs['r'],cs['lam'],P,Q,cs['J'],cs['DB'],
                   cs['capmult'],cs['seed'],cs['maxadds'])
        exp=cs['c_engine']
        assert all(got[k]==exp[k] for k in exp), f"reference disagrees with the engine: {got} vs {exp}"
        assert pmul(got['k'],P,cs['p'])==Q and got['k']==cs['n'], 'cross-check scalar wrong'
        agree+=1
    return agree

def load_blob():
    """Either four explicit paths, or the packed data.b64 artifact."""
    if len(sys.argv)>=5:
        src={}
        for tag,(tsv,ip) in {'44':(sys.argv[1],sys.argv[2]),'48':(sys.argv[3],sys.argv[4])}.items():
            src[tag]={'inst':json.load(open(ip)),'runs':open(tsv).read()}
        return src
    return json.loads(zlib.decompress(base64.b64decode(open('data.b64').read())))


def boot_size_ratio(rows44,inst44,rows48,inst48,J,cap,B=4000,seed=1620):
    """Unpaired ratio of the 48-bit mean to the 44-bit mean for one cell; the two sizes use
    different curves, so each side is resampled independently over its own curves."""
    rng=random.Random(seed)
    def agg(rows,inst):
        by=collections.defaultdict(list)
        for r in rows:
            if r['J']==J and r['cap']==cap and r['solved']==1:
                by[r['curve']].append(r['adds']/math.sqrt(inst[r['idx']]['r']))
        cs=sorted(by)
        return [sum(by[c]) for c in cs],[len(by[c]) for c in cs]
    s4,c4=agg(rows44,inst44); s8,c8=agg(rows48,inst48)
    if not c4 or not c8 or sum(c4)==0 or sum(c8)==0: return None
    pt=(sum(s8)/sum(c8))/(sum(s4)/sum(c4)); reps=[]
    for _ in range(B):
        a=b=0.0; na=nb=0
        for _ in range(len(c8)):
            j=rng.randrange(len(c8)); a+=s8[j]; na+=c8[j]
        for _ in range(len(c4)):
            j=rng.randrange(len(c4)); b+=s4[j]; nb+=c4[j]
        if na and nb and b>0: reps.append((a/na)/(b/nb))
    reps.sort()
    return dict(ratio=round(pt,4), ci=[round(reps[int(0.025*len(reps))],4), round(reps[int(0.975*len(reps))-1],4)])

def main():
    out={}
    xc=cross_check()
    if xc is not None: out['cross_check_runs_reproduced']=xc
    src=load_blob(); keep={}
    for tag in ('44','48'):
        d=src[tag]['inst']; inst=d['instances']; rows=load_rows_text(src[tag]['runs'])
        ncur=certify(inst)
        bad=[r for r in rows if r['solved']==1 and r['k']!=inst[r['idx']]['n']]
        assert not bad, f'{len(bad)} recovered scalars disagree with the planted scalar'
        cells={}
        by=collections.defaultdict(list)
        for r in rows: by[(r['J'],r['cap'])].append(r)
        for (J,cap),rs in sorted(by.items()):
            m,lo,hi=boot_mean(rows,inst,J,cap)
            tot=sum(r['adds'] for r in rs); N=6*J
            cells[f'J{J}_cap{cap}']=dict(n=len(rs),solved=sum(r['solved']==1 for r in rs),
                censored=sum(r['solved']!=1 for r in rs),mean=round(m,4),ci=[round(lo,4),round(hi,4)],
                capped_per_run=round(sum(r['capped'] for r in rs)/len(rs),2),
                ev2=sum(r['ev2'] for r in rs),ev3=sum(r['ev3'] for r in rs),ev4=sum(r['ev4'] for r in rs),
                adds=tot,
                ev2_times_N_over_adds=round(sum(r['ev2'] for r in rs)*N/tot,4),
                ev3_times_N2_over_2adds=round(sum(r['ev3'] for r in rs)*N*N/(2*tot),4),
                ev4_times_N2_over_adds=round(sum(r['ev4'] for r in rs)*N*N/tot,4))
        ratios={}
        for J in (16,256,1024):
            for cap in (32,128):
                pt,lo,hi,n=boot_ratio(rows,inst,J,cap,8)
                ratios[f'J{J}_cap{cap}_over_8']=dict(ratio=round(pt,4),ci=[round(lo,4),round(hi,4)],paired_n=n)
        keep[tag]=(rows,inst)
        capfit={f'J{J}':boot_capfit(rows,inst,J) for J in (16,256,1024)}
        out[tag]=dict(bits=d['bits'],curves_certified=ncur,instances=len(inst),runs=len(rows),
                      scalars_checked=sum(r['solved']==1 for r in rows),cells=cells,ratios=ratios,capfit=capfit)
    out['ok']=True
    for tag in ('44','48'):
        if tag not in out: continue
        d=out[tag]
        out[f'curves_certified_{tag}']=d['curves_certified']
        out[f'runs_{tag}']=d['runs']
        out[f'scalars_checked_{tag}']=d['scalars_checked']
        for J in (16,256,1024):
            c=d['cells'][f'J{J}_cap8']
            out[f'b{tag}_J{J}_cap8_mean']=c['mean']
            out[f'b{tag}_J{J}_cap8_censored']=c['censored']
            out[f'b{tag}_J{J}_lag2_times_N']=c['ev2_times_N_over_adds']
            out[f'b{tag}_J{J}_lag3_times_N2_half']=c['ev3_times_N2_over_2adds']
            out[f'b{tag}_J{J}_lag4_times_N2']=c['ev4_times_N2_over_adds']
            out[f'b{tag}_J{J}_ratio_cap128']=d['ratios'][f'J{J}_cap128_over_8']['ratio']
            out[f'b{tag}_J{J}_ratio_cap32']=d['ratios'][f'J{J}_cap32_over_8']['ratio']
            cf=d['capfit'][f'J{J}']
            if cf:
                out[f'b{tag}_J{J}_cap_slope']=cf['slope']
                out[f'b{tag}_J{J}_cap_intercept']=cf['intercept']
    if '44' in keep and '48' in keep:
        sr={}
        for J in (16,256,1024):
            for cap in (8,32,128):
                v=boot_size_ratio(keep['44'][0],keep['44'][1],keep['48'][0],keep['48'][1],J,cap)
                if v: sr[f'J{J}_cap{cap}']=v
        out['size_ratio_48_over_44']=sr
    print(json.dumps(out,indent=1,sort_keys=True))

if __name__=='__main__':
    main()
