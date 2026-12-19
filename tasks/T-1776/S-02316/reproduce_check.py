import json
r = json.load(open('Main.lean')) if False else None
print(json.dumps({"lean_file": "Main.lean", "checks": "remote lean checker"}))
