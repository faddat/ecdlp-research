import sys,time,random,json
sys.path.insert(0,'.')
from build import *
from multiprocessing import Pool
BITS=[12,13,14,16,17,18,19,20]
def curve(ci):
    cv = make(BITS[ci], 100+ci); cv['lam'], cv['omega'] = lam_omega(cv); return cv
def random_fb(rnd,p,b,om,m):
    while True:
        fb=set()
        while len(fb)<m: fb.add(valid_x(rnd,p,b))
        fb=sorted(fb)
        if not all((x*om%p in fb) for x in fb): return fb
def job(args):
    ci,m,variant,k = args
    cv=curve(ci); p,b,om=cv['p'],cv['b'],cv['omega']
    rnd=random.Random(ci*100003+m*1009+(7 if variant=='random' else 0)*13+k)
    S=s4_poly(p,b)
    fb = closed_fb(rnd,p,b,om,m) if variant=='closed' else random_fb(rnd,p,b,om,m)
    kind='planted' if k<3 else 'null'
    if kind=='planted': c=plant(rnd,fb,p,b)
    else:
        while True:
            c=valid_x(rnd,p,b)
            if nsol(S,fb,c,om,p)==0: break
    ns=nsol(S,fb,c,om,p)
    alg=Alg(p,fb,pow(c,3,p))
    t=time.time(); r=analyse(alg,S,variant=='closed',p)
    return dict(ci=ci,bits=BITS[ci],m=m,variant=variant,k=k,kind=kind,c=c,fb=fb,nsol=ns,groups=r,sec=round(time.time()-t,1))
if __name__=="__main__":
    jobs=[]
    for ci in range(8):
        for m in (6,9,12):
            for k in range(4): jobs.append((ci,m,'closed',k))
        for m in (6,9):
            for k in range(4): jobs.append((ci,m,'random',k))
    jobs.sort(key=lambda j:-(j[1]))
    out=[]
    with Pool(6) as pool:
        for r in pool.imap_unordered(job,jobs):
            out.append(r); print(r['ci'],r['m'],r['variant'],r['k'],r['nsol'],r['sec'],flush=True)
    out.sort(key=lambda r:(r['ci'],r['variant'],r['m'],r['k']))
    json.dump(dict(bits=BITS,curves=[curve(i) for i in range(8)],systems=out),open('results.json','w'))
    print('done',len(out))
