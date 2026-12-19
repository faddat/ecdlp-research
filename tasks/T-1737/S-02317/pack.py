import glob, zlib, base64
inst = {}
for b in (24, 28, 32):
    for l in open("inst_%d.txt" % b):
        t = l.split(); inst[int(t[0])] = t
rows = []; seen = set()
for fn in sorted(glob.glob("out/r_*.txt")):
    for l in open(fn):
        t = l.split(); idx = int(t[0]); key = (idx, t[1], t[2])
        if key in seen: continue
        seen.add(key); it = inst[idx]
        # idx p a r b Px Py Qx Qy | NJL arm DB adds gen capc dps usel badk repeats found
        rows.append(" ".join([it[0], it[1], it[2], it[3], it[9], it[4], it[5], it[6], it[7], t[1], t[2], t[3], t[5], t[6], t[7], t[8], t[9], t[10], t[11], t[13]]))
open("data.b64", "w").write(base64.b64encode(zlib.compress("\n".join(rows).encode(), 9)).decode())
print(len(rows))
