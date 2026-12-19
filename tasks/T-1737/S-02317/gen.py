import sys, json
from gen_lib import *
bits = int(sys.argv[1]); nc = int(sys.argv[2]); nq = int(sys.argv[3]); base = int(sys.argv[4])
v = make(bits, nc, nq, 1737000 + bits)
with open("inst_%d.txt" % bits, "w") as f:
    for i, d in enumerate(v):
        f.write("%d %d %d %d %d %d %d %d %d %d\n" % (base + i, d['p'], d['a'], d['r'], d['P'][0], d['P'][1], d['Q'][0], d['Q'][1], d['seed'], d['b']))
print(bits, len(v))
