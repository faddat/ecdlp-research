import json, subprocess, math
from concurrent.futures import ThreadPoolExecutor
cs = json.load(open("curves.json")); HS = [2, 3, 4, 6, 8, 12, 16, 20]; NS = 40; CH = 10
def ham(ci, h, ch):
    c = cs[ci]; m = c['bits'] - 1
    o = subprocess.run(['./ham', str(c['p']), str(c['r']), str(c['P'][0]), str(c['P'][1]), str(c['b']), str(m), str(h), str(CH), str(71000 + ci * 1000 + h * 10 + ch)], capture_output=True, text=True).stdout
    rows = [json.loads(l) for l in o.splitlines()]
    for r_ in rows: r_.update(curve=ci, m=m, h=h)
    return rows
def rho(ci, ch):
    c = cs[ci]; db = int(round(math.log2(0.05 * math.sqrt(c['r']))))
    o = subprocess.run(['./kang', str(c['p']), str(c['r']), str(c['P'][0]), str(c['P'][1]), str(c['b']), '2', '0', '64', str(db), '1', str(CH), str(83000 + ci * 100 + ch)], capture_output=True, text=True).stdout
    rows = [json.loads(l) for l in o.splitlines()]
    for r_ in rows: r_.update(curve=ci, m=c['bits'] - 1, h=-1, db=db)
    return rows
jobs = [('r', ci, ch) for ci in range(len(cs)) for ch in range(NS // CH)] + [('h', ci, h, ch) for ci in range(len(cs)) for h in HS for ch in range(NS // CH)]
jobs.sort(key=lambda j: -cs[j[1]]['bits'])
with ThreadPoolExecutor(8) as ex: res = list(ex.map(lambda j: rho(j[1], j[2]) if j[0] == 'r' else ham(j[1], j[2], j[3]), jobs))
json.dump([r_ for rows in res for r_ in rows], open("final.json", "w"), separators=(',', ':')); print("done", sum(len(r_) for r_ in res))
