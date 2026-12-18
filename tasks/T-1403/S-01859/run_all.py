import json,subprocess,sys
bits=int(sys.argv[1]);db={36:6,40:8,44:10}[bits];per=int(sys.argv[2])
cs=json.load(open("curves%d.json"%bits))
with open("results%d.jsonl"%bits,"w") as f:
    for i,c in enumerate(cs):
        out=subprocess.run(["./rho",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(per),str(1000*bits+i+1),str(db)],capture_output=True,text=True)
        assert not out.stderr,out.stderr
        f.write(out.stdout);f.flush()
