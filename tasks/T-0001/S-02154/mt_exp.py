#!/usr/bin/env python3
"""R52 pilot: additions-per-solve vs number of targets m, Kuhn-Struik law."""
import json,subprocess,sys,hashlib,random,time
sys.path.insert(0,'/tmp/ecdlp04/work')
from gen2 import mul,gen
def isprime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
out=[]
rng=random.Random(4242)
for bits,sessions in ((26,10),(30,6)):
    insts=gen(bits,4,7000+bits)
    for si,s in enumerate(insts):
        p,r=s['p'],s['r']; G=(s['Px'],s['Py'])
        NJ=64
        for m in (1,2,4,8,16,32):
            for sess in range(sessions):
                seed=rng.randrange(1<<40)
                ks=[rng.randrange(1,r) for _ in range(m)]
                Qs=[mul(k,G,p) for k in ks]
                lines=[]
                for j in range(NJ):
                    t=int.from_bytes(hashlib.sha256(f"jtm:{seed}:{j}".encode()).digest()[:8],'big')%r
                    if t==0: t=1
                    T=mul(t,G,p)
                    if T is None: continue
                    lines.append(f"{T[0]} {T[1]} {t}")
                if len(lines)<NJ: continue
                inp=f"{p} {s['b']} {r} {G[0]} {G[1]} {Qs[0][0]} {Qs[0][1]} {NJ} {seed}\n"+"\n".join(lines)+f"\n{m}\n"
                inp+="\n".join(f"{q[0]} {q[1]}" for q in Qs)+"\n"
                r2=subprocess.run(['/tmp/ecdlp04/work/rho_mt'],input=inp,capture_output=True,text=True,timeout=1800,env={"PATH":"/usr/bin:/bin"})
                f=r2.stdout.split()
                if not f or f[0]!='M': 
                    print("FAIL",bits,si,m,sess,r2.returncode,r2.stderr[:100],flush=True); continue
                M=int(f[1]); found=[int(x) for x in f[2:2+M]]
                adds=int(f[f.index('ADDS')+1]); esc=int(f[f.index('ESC')+1]); xcol=int(f[f.index('XCOL')+1])
                ok=all(mul(found[j],G,p)==Qs[j] for j in range(M))
                out.append(dict(bits=bits,inst=si,r=r,m=M,adds=adds,esc=esc,xcol=xcol,ok=ok,secs=float(f[f.index('SEC')+1])))
                if not ok: print("CERT FAIL",bits,si,m,sess,flush=True)
                with open('/tmp/ecdlp04/work/mt_results.json','w') as fh: json.dump(out,fh)
                print(f"bits{bits} inst{si} m{m} sess{sess} adds {adds} per_solve {adds/m:.0f} xcol {xcol} ok {ok}",flush=True)
print("EXPERIMENT DONE",len(out))
