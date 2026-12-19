import json, random, subprocess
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
sessions={}
for bits in (30,34):
    for ci,c in enumerate(curves[str(bits)]):
        for sess in range(4):
            seed=rng.randrange(1<<62)
            ns=[rng.randrange(1,c['r']) for _ in range(32)]
            sessions[(bits,ci,sess)]=(seed,ns)
MG=(1,2,4,8,16,32)
out=[]
for bits in (30,34):
    for ci,c in enumerate(curves[str(bits)]):
        for sess in range(4):
            seed,ns=sessions[(bits,ci,sess)]
            for m in MG:
                Qs=[]
                for n in ns[:m]:
                    Q=mul(n,(c['Px'],c['Py']),c['p']); Qs += [Q[0],Q[1]]
                args=['./bench1666',str(c['p']),str(c['r']),str(c['Px']),str(c['Py']),'2',str(seed),str(m)]+[str(q) for q in Qs]
                r=subprocess.run(args,capture_output=True,text=True,timeout=100000)
                row=json.loads(r.stdout.strip())
                row.update(bits=bits,ci=ci,sess=sess,db=2,seed=seed,ns=ns[:m])
                assert row['verified']==1 and row['nsolved']==m, row
                out.append(row)
            print('bits',bits,'curve',ci,'sess',sess,'done',len(out),flush=True)
json.dump(out,open('results_db2.json','w'))
print('total runs',len(out))
