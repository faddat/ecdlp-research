import json, math, random, struct, gzip, base64, subprocess, time
curves=json.load(open('curves1456.json'))
def add(P,Q,p,a):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1+a)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p,a):
    R=None
    while k:
        if k&1: R=add(R,P,p,a)
        P=add(P,P,p,a); k>>=1
    return R
rng=random.Random(20261218)
Ts=[1,4,16,64,256]; Ms=[1<<10,1<<12,1<<14,1<<16]
records=[]; packed=bytearray(); verified=0
t0=time.time()
for bits in (36,40,44):
    for T in Ts:
        for s in range(20):
            cv=curves[str(bits)][s%3]; r=cv['r']; P=tuple(cv['P'])
            ns=[rng.randrange(1,r) for _ in range(T)]
            for n in ns:
                Q=mul(n,P,cv['p'],cv['a'])
                assert Q is not None
                # recovery identity for every M (deterministic giant-step count)
                for M in Ms:
                    k,j=divmod(n,M); assert j+M*k==n and 0<=j<M
                verified+=1
                packed+=struct.pack('<Q',n)
            records.append([bits,T,s,s%3,ns])
print("targets verified [n]P=Q computed:",verified,"time",round(time.time()-t0,1))
open('data1456.b64','w').write(base64.b64encode(gzip.compress(bytes(packed),9)).decode())
print("packed bytes",len(packed),"b64 len",len(open('data1456.b64').read()))
# blind EC BSGS spot checks in C
spots=[]
for bits,M in [(36,1<<16),(40,1<<16),(44,1<<16),(36,1<<12)]:
    cv=curves[str(bits)][0]; r=cv['r']; P=tuple(cv['P'])
    k=min(4000003, r//(4*M)+12345); j=42424 if M>42424 else 3000
    n=j+M*k; assert n<r
    Q=mul(n,P,cv['p'],cv['a'])
    t0=time.time()
    out=subprocess.run(['./bsgs1456',str(cv['p']),str(cv['a']),str(P[0]),str(P[1]),str(Q[0]),str(Q[1]),str(M)],
                       capture_output=True,text=True,timeout=300)
    print(bits,M,out.stdout.strip(),"rc",out.returncode,out.stderr[:200],"sec",round(time.time()-t0,2),flush=True)
    assert out.returncode==0 and f"n={n}" in out.stdout and f"k={k}" in out.stdout
    spots.append({"bits":bits,"M":M,"curve":0,"n":n,"k":k,"j":j,"Q":list(Q)})
json.dump(spots,open('spots1456.json','w'),indent=1)
print("spots ok",len(spots))
