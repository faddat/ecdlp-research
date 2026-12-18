# Reproduces the 16- and 18-bit rows of data.json (calibrated half-table analysis) and the planted controls.
import json, math, subprocess, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.environ["HALF"]="1"
import analyze as A
from lib import *
curves=json.load(open("curves.json")); ref={ (d['curve']['bits'],d['curve']['seed']):d for d in json.load(open("data.json"))}
if not os.path.exists("tab"): subprocess.check_call(["cc","-O2","-o","tab","tab.c"])
rng=np.random.default_rng(1); ok=True
for c in curves:
    if c['bits']>18: continue
    assert is_prime(c['p']) and is_prime(c['r']) and count_points(c['p'],c['a'],c['b'])==c['r']
    chk,rows,N=A.run_curve(c,np.random.default_rng(5))
    assert all(chk),chk
    K=len(rows); minp=min(math.exp(r[4]) for r in rows); d=ref[(c['bits'],c['seed'])]
    same=abs(minp-d['min_p'])<1e-9*max(1,d['min_p']) or abs(math.log(minp)-math.log(d['min_p']))<1e-6
    thr=math.log(0.05/K); det=A.mix_ctrl(N,0.05,20,np.random.default_rng(7),thr)
    ok&=same and minp*K>0.05 and det==1.0
    print(c['bits'],c['p'],c['r'],"K",K,"min_p %.3g"%minp,"bonf %.3g"%min(1,minp*K),"matches data.json",same,"planted5%% detect rate",det)
print(json.dumps({"ok":bool(ok)}))
