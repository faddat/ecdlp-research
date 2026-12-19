import json, subprocess, os, sys
BASE='/tmp/ecdlp04/work'
curves={44: json.load(open(BASE+'/t1856_pm44.json')), 48: json.load(open(BASE+'/t1856_pm48.json'))}
cells=[]
for bits in (44,48):
    for db in (8,4,14 if bits==44 else 16):
        for esc in (0,1):
            cells.append((bits,db,esc))
PLAN=[
 (44,8,0,5),(44,8,1,5),(48,8,0,5),(48,8,1,5),
 (44,4,0,5),(44,4,1,5),(48,4,0,5),(48,4,1,5),
 (44,14,0,5),(44,14,1,5),(48,16,0,5),(48,16,1,5),
]
for bits,db,esc,n in PLAN:
    out=f'{BASE}/t1856_out/cell_{bits}_db{db}_e{esc}.jsonl'
    os.makedirs(os.path.dirname(out),exist_ok=True)
    if os.path.exists(out) and sum(1 for _ in open(out))>=n: continue
    rows=[]
    if os.path.exists(out):
        for l in open(out):
            try: rows.append(json.loads(l))
            except: pass
    i=len(rows)
    while i<n:
        e=curves[bits][i%len(curves[bits])]
        seed=1000*bits+17*db+3*esc+i
        cmd=['nice','-n','15',BASE+'/t1856_rho',str(e['p']),str(e['b']),str(e['r']),str(e['P'][0]),str(e['P'][1]),str(db),str(esc),'1',str(seed)]
        try:
            r=subprocess.run(cmd,capture_output=True,text=True,timeout=2400)
            line=r.stdout.strip().split('\n')[-1] if r.stdout.strip() else '{}'
            row=json.loads(line)
        except Exception as ex:
            row={'error':str(ex),'timeout':True}
        row.update({'bits':bits,'db':db,'esc':esc,'seed':seed,'curve':'2^%d-%d'%(bits,2**bits-e['p']),'p':e['p'],'r':e['r']})
        rows.append(row)
        with open(out,'a') as fh: fh.write(json.dumps(row)+'\n')
        i+=1
    print('cell',bits,db,esc,'done',n, flush=True)
open(BASE+'/T1856_PILOT_DONE','w').write('done')
print('PILOT DONE')
