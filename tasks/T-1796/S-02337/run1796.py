#!/usr/bin/env python3
# T-1796 runner: compiles bench1666.c if needed, runs the DB=2 protocol, then verifies.
import json, math, random, statistics, subprocess, sys, os
if not os.path.exists('./bench1666'):
    subprocess.run(['cc','-O2','-o','bench1666','bench1666.c','-lm'],check=True)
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

# ---- verification part ----
rows=[json.loads(l) for l in open('data1768_db2.jsonl')]
curves=json.load(open('curves1666.json'))
def is_prime(n):
    if n<2: return False
    for pp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%pp==0: return n==pp
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
for bits in ('30','34'):
    for c in curves[bits]:
        assert is_prime(c['p']) and is_prime(c['r'])
summary={}
for bits in ('30','34'):
    rs=[x for x in rows if x['bits']==int(bits)]
    assert len(rs)==120 and all(x['verified']==1 for x in rs)
    cl={}
    for x in rs: cl.setdefault((x['ci'],x['sess']),[]).append(x)
    assert len(cl)==20
    bm={}
    for m in (1,2,4,8,16,32):
        m0=statistics.mean([x['additions']/x['m']/math.sqrt(curves[bits][x['ci']]['r']) for x in rs if x['m']==m])
        rng=random.Random(1796000+int(bits))
        clusters=list(cl.values())
        vals=[]
        for _ in range(2000):
            sm=[]
            for _ in range(len(clusters)):
                cc=clusters[rng.randrange(len(clusters))]
                sm+=[y for y in cc if y['m']==m]
            vv=[y['additions']/y['m']/math.sqrt(curves[bits][y['ci']]['r']) for y in sm]
            vals.append(statistics.mean(vv)/math.sqrt(math.pi/(2*m)))
        vals.sort()
        bm[m]=(m0/math.sqrt(math.pi/(2*m)),vals[49],vals[1949])
    ms=[1,2,4,8,16,32]
    xs=[math.log(m) for m in ms]; ys=[math.log(bm[m][0]) for m in ms]
    xb=sum(xs)/len(xs); yb=sum(ys)/len(ys)
    slope=sum((a-xb)*(b-yb) for a,b in zip(xs,ys))/sum((a-xb)**2 for a in xs)
    summary[bits]={'m32_ratio':round(bm[32][0],4),'m32_ci':[round(bm[32][1],4),round(bm[32][2],4)],
                   'm32_within_115':bm[32][2]<=1.15,'slope':round(slope,4)}
verdict={'supports_bound':all(summary[b]['m32_within_115'] for b in ('30','34')),
         'm32_ratio_30':summary['30']['m32_ratio'],'m32_ci_30':summary['30']['m32_ci'],
         'm32_ratio_34':summary['34']['m32_ratio'],'m32_ci_34':summary['34']['m32_ci'],
         'slopes':{b:summary[b]['slope'] for b in ('30','34')},'rows':len(rows)}
print('ECDLP_RESULT_JSON:'+json.dumps(verdict))
json.dump(verdict,open('verdict1796.json','w'),indent=1)
