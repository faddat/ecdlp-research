import json, random, subprocess, sys, time
curves=json.load(open('curves1666.json'))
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
rng=random.Random(1666001)
rows=[]; t0=time.time()
out=open('data1768_db2.jsonl','w')
for bits in (30,34):
    for ci,c in enumerate(curves[str(bits)]):
        for sess in range(4):
            seed=rng.randrange(1<<62)
            ns=[rng.randrange(1,c['r']) for _ in range(32)]
            Qs=[mul(n,(c['Px'],c['Py']),c['p']) for n in ns]
            for m in (1,2,4,8,16,32):
                args=['./bench1666',str(c['p']),str(c['r']),str(c['Px']),str(c['Py']),'2',str(seed),str(m)]
                for i in range(m): args+=[str(Qs[i][0]),str(Qs[i][1])]
                pr=subprocess.run(args,capture_output=True,text=True,timeout=300)
                if pr.returncode!=0:
                    print('FAIL',bits,ci,sess,m,pr.returncode,pr.stdout,pr.stderr,flush=True); sys.exit(1)
                res=json.loads(pr.stdout)
                assert res['verified']==1 and res['ks']==ns[:m],(bits,ci,sess,m)
                row=dict(bits=bits,ci=ci,sess=sess,m=m,seed=seed,ns=ns[:m],
                         additions=res['additions'],dp_stored=res['dp_stored'],
                         dp_count=res['dp_count'],cross=res['cross'],useless=res['useless'],
                         capped=res['capped'],reassign=res['reassign'],verified=1,k_ok=1)
                rows.append(row); out.write(json.dumps(row)+'\n'); out.flush()
            print(bits,ci,sess,'elapsed',round(time.time()-t0,1),flush=True)
print('rows',len(rows),'elapsed',round(time.time()-t0,1))
