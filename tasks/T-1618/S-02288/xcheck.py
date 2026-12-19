"""Cross-check g6.c against ref_g6.py on small instances: every output field must agree."""
import subprocess, sys, importlib.util, os
H = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('ref_g6', os.path.join(H,'ref_g6.py'))
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)
spec2 = importlib.util.spec_from_file_location('gf', os.path.join(H,'gen_fast.py'))
gf = importlib.util.module_from_spec(spec2); spec2.loader.exec_module(gf)
import json; inst = json.load(open(os.path.join(H,'inst30.json')))['instances']
print('instances', len(inst))
bad = 0
for d in inst[:2]:
    for J, DB, escw in ((64, 6, 4), (256, 8, 4), (64, 6, 16), (64, 6, 2)):
        args = [6, 0, d['p'], 0, d['b'], d['beta'], d['r'], d['lam'],
                d['Px'], d['Py'], d['Qx'], d['Qy'], J, DB, 8, escw, 4242, 20000000]
        c = subprocess.run([os.path.join(H,'g6')] + [str(x) for x in args],
                           capture_output=True, text=True).stdout.split()
        c = [int(x) for x in c]
        py = ref.run(*args)
        same = (c == py)
        kok = (c[0] == 1 and c[1] == d['n'])
        print('J=%-5d DB=%-2d escw=%-2d  match=%s  k_ok=%s  adds=%d' % (J, DB, escw, same, kok, c[2]))
        if not same:
            bad += 1
            for i,(x,y) in enumerate(zip(c,py)):
                if x != y: print('   field', i, 'C', x, 'py', y)
        if not kok: bad += 1
print('MISMATCHES:', bad)
