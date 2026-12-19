import json, random, subprocess, sys, time
# usage: collect1838.py shard nper_curve rule   (rule 1=standard restart lag>=2, rule 2=shorter-lag restart disabled, escape idx+1, restart only lag12)
# J=32 fixed. Same rng stream for both rules given same shard => paired initial conditions.
shard=int(sys.argv[1]); NPER=int(sys.argv[2]); RULE=sys.argv[3]
curves=json.load(open('curves1797.json'))
def add(P,Q,p,b):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=(((3*x1*x1)%p)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p,b):
    R=None
    while k:
        if k&1: R=add(R,P,p,b)
        P=add(P,P,p,b); k>>=1
    return R
rng=random.Random(1838000+shard)
out=open(f'data1838_rule{RULE}_shard{shard}.jsonl','w'); t0=time.time(); rows=0; tot=0; ev12=0
for ci,c in enumerate(curves):
    for ti in range(NPER):
        n=rng.randrange(1,c['r']); seed=rng.randrange(1<<62)
        Q=mul(n,tuple(c['P']),c['p'],c['b'])
        args=['./bench1838g_32',str(c['p']),str(c['r']),str(c['P'][0]),str(c['P'][1]),
              str(Q[0]),str(Q[1]),'1','1',RULE,'8',str(seed),str(c['c'])]
        pr=subprocess.run(args,capture_output=True,text=True,timeout=300)
        if pr.returncode!=0:
            print('FAIL',shard,ci,ti,pr.returncode,pr.stdout,pr.stderr,flush=True); sys.exit(1)
        res=json.loads(pr.stdout)
        assert res['verified']==1 and res['k']==n, (res,n)
        row=dict(rule=int(RULE),ci=ci,ti=ti,n=n,seed=seed,additions=res['additions'],
                 cyc=[res[f'cyc{lag}'] for lag in range(1,13)],
                 elig=[res[f'elig{lag}'] for lag in (2,4,6,8,10,12)],
                 esc_short=res['esc_short'],ghosts=res['ghosts'],ghosts_dropped=res['ghosts_dropped'],gcyc=res['gcyc'],gelig=res['gelig'],capped=res['capped'],verified=1)
        out.write(json.dumps(row)+'\n'); out.flush()
        rows+=1; tot+=row['additions']; ev12+=row['cyc'][11]
    print('rule',RULE,'shard',shard,'curve',ci,'rows',rows,'additions',tot,'lag12',ev12,'elapsed',round(time.time()-t0,1),flush=True)
print('done',RULE,shard,rows,tot,ev12,round(time.time()-t0,1))
