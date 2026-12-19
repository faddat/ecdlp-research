#!/usr/bin/env python3
"""T-1723 verifier (stdlib-only, deterministic, <120s): runs the certified sweep at
reduced resolution, the exact 30-degree equality case, and the exact integer check to
r=30000. Prints ECDLP_RESULT_JSON."""
import json, math, subprocess, sys
sys.argv=["t1723_cert.py"]
import importlib.util
spec=importlib.util.spec_from_file_location("c","t1723_cert.py")
m=importlib.util.module_from_spec(spec)
# run certification main at reduced resolution by patching after import is complex;
# instead re-run the key pieces inline
import t1723_cert as T   # module has __main__ guard, safe
f30_exact, f30_cand, scaled = T.exact_f30()
Nint=240; n=61
dth=math.pi/3/Nint
B=0.0
for i in range(Nint*4+1):
    th=math.pi/3*i/(Nint*4)
    d=T.dA_theta(th)
    B=max(B, abs(d[0])+abs(d[1]), abs(d[2])+abs(d[3]))
enc=0.0
for i in range(Nint):
    th=math.pi/3*(i+0.5)/Nint
    gm,move=T.gmax_grid(T.A_theta(th), n)
    enc=max(enc, gm+move+B*dth)
out_int = subprocess.run([sys.executable,"t1723_int.py","30000"],capture_output=True,text=True).stdout
viols = int(out_int.split("violations:")[1].split()[0])
npr = int(out_int.split("primes checked:")[1].split()[0])
out={"rho_M0_exact_numerator":int(f30_exact),
     "f30_equals_1_over_sqrt3": f30_exact==1,
     "certified_enclosure":round(enc,7),
     "one_over_sqrt3":round(1/math.sqrt(3),7),
     "lipschitz_bound":round(B,4),
     "integer_check_rmax":30000,"primes_checked":npr,"violations":viols}
print("ECDLP_RESULT_JSON:"+json.dumps(out,separators=(",",":")))
