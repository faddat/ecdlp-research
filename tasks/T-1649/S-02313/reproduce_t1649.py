#!/usr/bin/env python3
"""Reproduce entrypoint for T-1649 (sandbox runs: python3 reproduce_t1649.py).
Compiles the C engine from source, runs the deterministic verifier, prints
ECDLP_RESULT_JSON as the final line."""
import subprocess, sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__))
def main():
    for cc in ("cc", "gcc"):
        r = subprocess.run([cc, "-O2", "-o", os.path.join(HERE, "rho"), "rho.c", "-lm"],
                           cwd=HERE, capture_output=True, text=True)
        if r.returncode == 0:
            break
    else:
        print("compile failed:", r.stderr[-500:], file=sys.stderr)
        return 1
    r = subprocess.run([sys.executable, "-I", "verify.py"], cwd=HERE,
                       capture_output=True, text=True, timeout=280)
    sys.stdout.write(r.stdout)
    if r.returncode != 0:
        sys.stdout.write(r.stderr[-1000:])
        return r.returncode
    last = r.stdout.strip().splitlines()[-1]
    d = json.loads(last)
    if not d.get("ok"):
        return 1
    print('ECDLP_RESULT_JSON: {"ok": true}')
    return 0
if __name__ == "__main__":
    sys.exit(main())
