#!/usr/bin/env python3
"""Pack sweep rows into data.b64 (gzip+base64 of the row text)."""
import gzip, base64
txt="".join(open(f).read() for f in ("out_J1024.txt","out_J4096.txt","out_J16384.txt"))
open("data.b64","w").write(base64.b64encode(gzip.compress(txt.encode())).decode())
print("rows", len([l for l in txt.split("\n") if l.strip()]))
