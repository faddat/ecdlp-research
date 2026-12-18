#!/usr/bin/env python3
"""Pack events1694.csv into records.b64 under the 256KB artifact limit:
per run (meta order): lag-2 counts per 1000-addition block (varints), then
every non-lag-2 event as delta varint + packed byte
(lag | esc_in_window<<5 | lag2_prev4<<6); zlib + base64.
Also writes exact eligible-addition counts into meta.json.
Full lag-2 per-event records regenerate deterministically from engine.c."""
import base64, collections, csv, json, zlib
meta=json.load(open("meta1694.json"))["runs"]
rows=list(csv.DictReader(open("events1694.csv")))
runs=collections.defaultdict(list)
for r in rows: runs[(r["arm"],r["mode"],int(r["J"]))].append(r)
out=bytearray()
def varint(d):
    while True:
        b=d&0x7f; d>>=7
        if d: out.append(b|0x80)
        else: out.append(b); break
for run in meta:
    ev=sorted(runs[(run["arm"],run["mode"],run["J"])],
              key=lambda r:int(r["add_index"]))
    adds=run["additions"]
    blocks=[0]*((adds+999)//1000)
    for r in ev:
        if int(r["lag"])==2: blocks[(int(r["add_index"])-1)//1000]+=1
    for c in blocks: varint(c)
    prev=0
    for r in ev:
        if int(r["lag"])==2: continue
        d=int(r["add_index"])-prev; prev=int(r["add_index"]); varint(d)
        out.append(int(r["lag"])|(int(r["esc_in_window"])<<5)|(int(r["lag2_prev4"])<<6))
    # exact eligible additions
    if run["mode"]=="restart":
        trails=[]
        if run["arm"]=="free":
            prev=0
            for r in ev:
                step=int(r["add_index"]); trails.append(step-prev); prev=step
            trails.append(adds-prev)
        else:
            rounds=adds//64; byw=collections.defaultdict(list)
            for r in ev:
                ai=int(r["add_index"]); byw[(ai-1)%64].append((ai-1)//64+1)
            for w in range(64):
                prev=0
                for step in byw[w]:
                    trails.append(step-prev); prev=step
                trails.append(rounds-prev)
        for lag in (2,4):
            run[f"eligible_lag{lag}"]=sum(max(0,L-(lag-1)) for L in trails)
    else:
        walkers=1 if run["arm"]=="free" else 64
        for lag in (2,4):
            run[f"eligible_lag{lag}"]=adds-walkers*(lag-1)
open("records.b64","wb").write(base64.b64encode(zlib.compress(bytes(out),9)))
json.dump({"runs":meta},open("meta.json","w"),indent=1)
print("events",len(rows),"packed b64 bytes",len(open("records.b64","rb").read()))
