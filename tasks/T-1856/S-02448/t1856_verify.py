#!/usr/bin/env python3
"""T-1856 independent verifier (stdlib only).
Replicates the engine's splitmix64 RNG to recompute each run's secret k,
recomputes Q = k*P with its own EC code, then checks [krec]P == Q.
Usage: python3 t1856_verify.py  -> prints one JSON line summary (last line = ECDLP_RESULT_JSON)."""
import json, glob

M64=(1<<64)-1
def rnd_stream(seed):
    """yield successive splitmix outputs as in engine: rs starts seed*C+C0"""
    rs=(seed*0x2545F4914F6CDD1D + 0x9E3779B97F4A7C15) & M64
    while True:
        rs=(rs+0x9E3779B97F4A7C15) & M64
        z=rs
        z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64
        z=((z^(z>>27))*0x94D049BB133111EB)&M64
        yield z^(z>>31)

def ecadd(p,b,P,Q):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    if P==Q: l=(3*x1*x1*pow(2*y1,-1,p))%p
    else: l=((y2-y1)*pow(x2-x1,-1,p))%p
    x3=(l*l-x1-x2)%p
    return (x3,(l*(x1-x3)-y1)%p)
def ecmul(p,b,pt,n):
    Rr=None; Q=pt
    while n:
        if n&1: Rr=ecadd(p,b,Rr,Q)
        Q=ecadd(p,b,Q,Q); n>>=1
    return Rr

def main():
    rows=[]
    for f in sorted(glob.glob('/tmp/ecdlp04/work/t1856_out/cell_*.jsonl')):
        for l in open(f):
            l=l.strip()
            if l: rows.append(json.loads(l))
    ok=bad=0; skipped=[]
    for row in rows:
        if not row.get('solved'): skipped.append(row); continue
        seed=row['seed']
        g=rnd_stream(seed)
        for _ in range(256): next(g)          # jump table draws
        r=row['r']
        k=1+next(g)%(r-1)                      # secret draw
        # curve params: find by p,r from row
        import json as _j
        cur=None
        for f in ('/tmp/ecdlp04/work/t1856_pm44.json','/tmp/ecdlp04/work/t1856_pm48.json'):
            for e in _j.load(open(f)):
                if e['p']==row['p'] and e['r']==r: cur=e
        assert cur, row
        P=(cur['P'][0],cur['P'][1])
        Q=ecmul(cur['p'],cur['b'],P,k)
        V=ecmul(cur['p'],cur['b'],P,row['krec'])
        if V==Q: ok+=1
        else: bad+=1
    print("ECDLP_RESULT_JSON:"+json.dumps({"verified":ok,"failed":bad,"unsolved_or_err":len(skipped),"total_rows":len(rows)}))

if __name__=='__main__': main()
