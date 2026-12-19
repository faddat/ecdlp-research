import glob, zlib, base64, os
inst = {}
for l in open("inst44.txt"):
    t = l.split()
    if len(t) == 10 and 250 <= int(t[0]) < 450: inst[int(t[0])] = t
rows = []; seen = set()
for fn in sorted(glob.glob("res/r_*.txt")):
    _, arm, db, first = os.path.basename(fn)[:-4].split("_")
    for l in open(fn):
        t = l.split()
        if len(t) != 40: continue
        idx = int(t[0]); key = (arm, db, idx)
        if key in seen: continue
        seen.add(key); it = inst[idx]
        # arm DB idx p a r b Px Py Qx Qy | adds capc found totev ntr nbrk ncyc
        rows.append(" ".join([arm, db, it[0], it[1], it[2], it[3], it[9], it[4], it[5], it[6], it[7], t[5], t[7], t[11], t[28], t[29], t[30], t[31]]))
open("data.b64", "w").write(base64.b64encode(zlib.compress("\n".join(rows).encode(), 9)).decode())
print(len(rows))
