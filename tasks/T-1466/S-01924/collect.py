import json, subprocess, statistics, platform
curves=json.load(open('curves1466.json'))
def add(P,Q,p,a=0):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1+a)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def run(args):
    out=subprocess.run(['./bench1466']+args,capture_output=True,text=True,timeout=300)
    assert out.returncode==0,(args,out.stderr)
    return out.stdout.strip()
records={"curves":curves,"vectors":{},"scalarmul":{},"timing":[]}
for cv in curves:
    key=f"{cv['bits']}_{cv['arm']}"
    for arm in ('sparse','generic','mont'):
        if arm=='sparse' and cv['arm']!='sparse': continue
        lines=run([f'vectors_{arm}',str(cv['p']),str(cv['bits']),str(cv['c'])]).splitlines()
        vec=[[int(x) for x in ln.split()] for ln in lines]
        assert all(a*b%cv['p']==r for a,b,r in vec),(key,arm)
        records["vectors"][f"{key}_{arm}"]=vec[:5]  # sample shipped; all 200 checked here
        records["vectors"][f"{key}_{arm}_checked"]=len(vec)
    n=12345678901234567 % cv['r']
    Q=mul(n,tuple(cv['P']),cv['p'])
    for arm in ('sparse','generic','mont'):
        if arm=='sparse' and cv['arm']!='sparse': continue
        out=run([f'scalarmul_{arm}',str(cv['p']),str(cv['bits']),str(cv['c']),str(cv['P'][0]),str(cv['P'][1]),str(n),'0'])
        qq=[int(x) for x in out.split()]
        assert qq==list(Q),(key,arm,qq,Q)
        records["scalarmul"][f"{key}_{arm}"]={"n":n,"Q":qq}
    print(key,"vectors+scalarmul ok",flush=True)
# timing: interleaved reps
jobs=[]
for cv in curves:
    arms=['sparse','generic','mont'] if cv['arm']=='sparse' else ['generic','mont']
    for arm in arms:
        jobs.append((cv,f'mul_{arm}',30000000))
        if arm!='generic':
            jobs.append((cv,f'dbl_{arm}',3000000))
            jobs.append((cv,f'add_{arm}',3000000))
for rep in range(7):
    order=jobs[rep%len(jobs):]+jobs[:rep%len(jobs)]
    for cv,mode,iters in order:
        out=run([mode,str(cv['p']),str(cv['bits']),str(cv['c']),str(cv['P'][0]),str(cv['P'][1]),'0',str(iters)])
        dt,chk=out.split()
        records["timing"].append({"bits":cv['bits'],"curve_arm":cv['arm'],"mode":mode,"rep":rep,
                                  "iters":iters,"ns_total":float(dt),"ns_per_op":float(dt)/iters,"chk":int(chk)})
    print("rep",rep,"done",flush=True)
records["env"]={"gcc":subprocess.run(['gcc','--version'],capture_output=True,text=True).stdout.splitlines()[0],
                "cpu":next((ln.split(':',1)[1].strip() for ln in open('/proc/cpuinfo') if ln.startswith('model name')),'unknown'),
                "platform":platform.platform()}
json.dump(records,open('data1466.json','w'),indent=1)
# summary
from collections import defaultdict
g=defaultdict(list)
for t in records["timing"]: g[(t['bits'],t['curve_arm'],t['mode'])].append(t['ns_per_op'])
for k in sorted(g): print(k,"median %.2f"%statistics.median(g[k]),"min %.2f"%min(g[k]),"max %.2f"%max(g[k]))
print(records["env"])
