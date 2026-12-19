import json, random, subprocess, sys, os, time
curves=json.load(open('curves1666.json'))
orig=[json.loads(l) for l in open('data1666.jsonl')]
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
# regenerate identical sessions as collect1666.py
rng=random.Random(1666001)
sessions={}
for bits in (30,34):
    for ci,c in enumerate(curves[str(bits)]):
        for sess in range(4):
            seed=rng.randrange(1<<62)
            ns=[rng.randrange(1,c['r']) for _ in range(32)]
            sessions[(bits,ci,sess)]=(seed,ns)
# sanity vs orig rows
for r in orig:
    seed,ns=sessions[(r['bits'],r['ci'],r['sess'])]
    assert seed==r['seed'] and ns[:r['m']]==r['ns']
print('sessions regenerated identical',flush=True)
arms=[('db4_m32',4,32,None),('db12_m32',12,32,None),('half_tame_m32',8,32,32),
      ('db4_m1',4,1,None),('db12_m1',12,1,None)]
out=open('data1666_arms.jsonl','w');t0=time.time()
for name,db,m,ntame in arms:
    for bits in (30,34):
        for ci,c in enumerate(curves[str(bits)]):
            for sess in range(4):
                seed,ns=sessions[(bits,ci,sess)]
                Qs=[mul(n,(c['Px'],c['Py']),c['p']) for n in ns[:m]]
                args=['./bench1666',str(c['p']),str(c['r']),str(c['Px']),str(c['Py']),str(db),str(seed),str(m)]
                for i in range(m): args+=[str(Qs[i][0]),str(Qs[i][1])]
                env=dict(os.environ)
                if ntame: env['NTAME']=str(ntame)
                pr=subprocess.run(args,capture_output=True,text=True,timeout=300,env=env)
                assert pr.returncode==0,(name,bits,ci,sess,pr.stdout,pr.stderr)
                res=json.loads(pr.stdout)
                assert res['verified']==1 and res['ks']==ns[:m]
                row=dict(arm=name,bits=bits,ci=ci,sess=sess,m=m,db=db,ntame=ntame,seed=seed,
                         additions=res['additions'],dp_stored=res['dp_stored'],cross=res['cross'],
                         capped=res['capped'],useless=res['useless'],reassign=res['reassign'],
                         escapes=res['escapes'],verified=1)
                out.write(json.dumps(row)+'\n');out.flush()
    print(name,'elapsed',round(time.time()-t0,1),flush=True)
print('done')
