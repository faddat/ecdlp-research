"""The 64-walker binary must also agree with the reference field for field."""
import subprocess, importlib.util, os, json
H = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('ref_g6', os.path.join(H,'ref_g6.py'))
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)
inst = json.load(open(os.path.join(H,'inst30.json')))['instances']
bad = 0
for d in inst[:2]:
    for binname, W in (('g6',16), ('g6w64',64)):
        args = [6,0,d['p'],0,d['b'],d['beta'],d['r'],d['lam'],d['Px'],d['Py'],d['Qx'],d['Qy'],
                64,6,8,4,31337,40000000]
        c = [int(x) for x in subprocess.run([os.path.join(H,binname)]+[str(x) for x in args],
              capture_output=True, text=True).stdout.split()]
        py = ref.run(*args, walkers=W)
        ok = (c == py); bad += (0 if ok else 1)
        print('%-6s W=%-3d match=%s k_ok=%s adds=%d capped=%d' %
              (binname, W, ok, c[0]==1 and c[1]==d['n'], c[2], c[7]))
        if not ok:
            for i,(x,y) in enumerate(zip(c,py)):
                if x!=y: print('   field',i,'C',x,'py',y)
print('MISMATCHES:', bad)
