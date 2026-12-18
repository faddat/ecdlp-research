#!/usr/bin/env python3
"""Run rho engine over instances x J; skips instances already complete in OUT."""
import json,subprocess,sys,hashlib,time,os
sys.path.insert(0,'/tmp/ecdlp04/work')
from gen2 import mul
INST=sys.argv[1]; OUT=sys.argv[2]; tag=sys.argv[3]
GX=(8,20,64,256,1024,4096)
insts=json.load(open(INST))
RHO='/tmp/ecdlp04/work/rho'
def done_set():
    d={}
    try:
        for l in open(OUT):
            t=l.split()
            if t[0]=='TAG' and t[1]==tag: d[t[3]]=d.get(t[3],0)+1
    except FileNotFoundError: pass
    return {k for k,v in d.items() if v>=6}
t0=time.time()
for s in insts:
    if str(s['i']) in done_set(): continue
    seed=int(hashlib.sha256(f"{tag}:{s['bits']}:{s['i']}".encode()).hexdigest()[:12],16)
    for J in GX:
        seedJ=int(hashlib.sha256(f"{seed}:{J}".encode()).hexdigest()[:12],16)
        lines=[]
        for j in range(J):
            t=int.from_bytes(hashlib.sha256(f"jt:{seed}:{j}".encode()).digest()[:8],'big')%s['r']
            if t==0: t=1
            T=mul(t,(s['Px'],s['Py']),s['p'])
            if T is None: continue
            lines.append(f"{T[0]} {T[1]} {t}")
        if len(lines)<J: continue
        inp=f"{s['p']} {s['b']} {s['r']} {s['Px']} {s['Py']} {s['Qx']} {s['Qy']} {J} {seed}\n"+"\n".join(lines)+"\n"
        r=subprocess.run([RHO],input=inp,capture_output=True,text=True,timeout=900)
        kk,adds,esc,secs,*_=r.stdout.split()
        with open(OUT,'a') as f:
            f.write(f"TAG {tag} IDX {s['i']} BITS {s['bits']} J {J} R {s['r']} ADDS {adds} ESC {esc} BAD 0 SECS {secs} FOUND {kk}\n")
    print(f"instance {s['i']} bits {s['bits']} done at {time.time()-t0:.0f}s",flush=True)
print(f"SWEEP DONE {tag}")
