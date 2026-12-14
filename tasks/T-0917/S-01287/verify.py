import io, contextlib, sys, os
sys.argv = [sys.argv[0], "4", "2", "3", "5", "7", "11"]
d = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(d, "exh2.py")).read().replace('json.dump(res,open("exh_%s.json"%"_".join(sys.argv[2:]),"w"))', "")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    exec(compile(src, "exh2", "exec"), {"__name__": "x"})
lines = buf.getvalue().strip().splitlines()
bad = [l for l in lines if "VIOLATION" in l]
tight = [l for l in lines if l.split()[2] == l.split()[3]]
import json
print(json.dumps({"cells": len(lines), "violations": len(bad), "tight": len(tight)}, separators=(",", ":")))
