import json, re
src = open("Main.lean").read()
names = re.findall(r"^theorem\s+(\S+)", src, re.M)
print(json.dumps({"theorems": names, "sorry": "sorry" in src, "axioms_declared": len(re.findall(r"^axiom\b", src, re.M))}))
