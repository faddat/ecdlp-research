#!/usr/bin/env python3
"""Cross-check every walker build of g6 against the independent pure-Python reference
on all 40 output fields.  The reference is a separate implementation of the same walk."""
import json, subprocess, os, importlib.util, sys
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('ref', os.path.join(HERE,'ref_g6.py'))
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)
INST = json.load(open(os.path.join(HERE,'inst30.json')))['instances']
CFG = [(128,256,8,4),(128,1024,12,4),(4,256,8,4),(8,256,8,4),(16,256,8,4),(32,256,8,4),(64,256,8,4),
       (4,1024,12,4),(16,1024,12,4),(64,1024,12,4),
       (4,16,6,2),(16,16,6,2),(64,16,6,2),
       (8,64,6,16),(32,64,6,16)]
bad = 0; n = 0
for (W,J,DB,escw) in CFG:
    for ii,d in enumerate(INST[:2]):
        seed = (ii*1000003 + 30*61) & 0xFFFFFFFF
        cmd = [os.path.join(HERE,'g6w%d'%W),'6','0',str(d['p']),'0',str(d['b']),
               str(d['beta']),str(d['r']),str(d['lam']),str(d['Px']),str(d['Py']),
               str(d['Qx']),str(d['Qy']),str(J),str(DB),'8',str(escw),str(seed),'400000000']
        got = subprocess.run(cmd,capture_output=True,text=True).stdout.split()
        exp = ref.run(6,0,d['p'],0,d['b'],d['beta'],d['r'],d['lam'],
                      d['Px'],d['Py'],d['Qx'],d['Qy'],J,DB,8,escw,seed,400000000,
                      walkers=W)
        exp = [str(v) for v in exp]
        n += 1
        if got != exp:
            bad += 1
            print('MISMATCH W=%d J=%d DB=%d escw=%d inst=%d' % (W,J,DB,escw,ii))
            for k,(a,b) in enumerate(zip(got,exp)):
                if a != b: print('   field %d: c=%s ref=%s' % (k,a,b))
        else:
            solved = got[0]=='1' and int(got[1])==d['n']
            if not solved: print('UNSOLVED W=%d J=%d DB=%d inst=%d -> %s' % (W,J,DB,ii,got[:2]))
print('configs compared: %d   MISMATCHES: %d' % (n,bad))
