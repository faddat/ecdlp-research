"""Exercise the escape-window code path: small J makes lag 3..6 repeats frequent."""
import subprocess, importlib.util, os, json
H = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('ref_g6', os.path.join(H,'ref_g6.py'))
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)
inst = json.load(open(os.path.join(H,'inst30.json')))['instances']
bad = 0
for d in inst[:1]:
    for J, DB, escw in ((8,6,2),(8,6,4),(8,6,16),(16,6,4),(16,6,16)):
        args = [6,0,d['p'],0,d['b'],d['beta'],d['r'],d['lam'],d['Px'],d['Py'],d['Qx'],d['Qy'],
                J,DB,8,escw,99,40000000]
        c = [int(x) for x in subprocess.run([os.path.join(H,'g6')]+[str(x) for x in args],
              capture_output=True, text=True).stdout.split()]
        py = ref.run(*args)
        ok = (c == py); bad += (0 if ok else 1)
        print('J=%-3d escw=%-2d match=%s solved=%d adds=%-9d esc=%-7d capped=%-5d lagc2..6=%s lage2..6=%s'
              % (J, escw, ok, c[0], c[2], c[6], c[7], c[10:15], c[25:30]))
        if not ok:
            for i,(x,y) in enumerate(zip(c,py)):
                if x!=y: print('   field',i,'C',x,'py',y)
print('MISMATCHES:', bad)
