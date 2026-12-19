import json, subprocess, sys, os
if not os.path.exists('t1856_rho'):
    subprocess.run(['cc','-O2','-o','t1856_rho','t1856_rho.c','-lm'],check=True)
r=subprocess.run(['./t1856_rho','16775179','2','16771633','6773756','7616281','4','0','5','42'],capture_output=True,text=True,timeout=280)
n=sum(json.loads(l)['solved'] for l in r.stdout.strip().split('\n') if l)
print("ECDLP_RESULT_JSON:"+json.dumps({"solved":n}))
