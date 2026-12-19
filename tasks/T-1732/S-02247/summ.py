import re,collections
d=collections.defaultdict(list)
for l in open('res.txt'):
    if not l.startswith('rule'): continue
    kv=dict(re.findall(r'(\S+?)=(\S+)',l))
    key=(int(kv['J']),int(kv['DB']),int(kv['rule']),int(kv['K']))
    d[key].append((float(kv['spacing/2^DB']),int(kv['caprestarts']),int(kv['trapdp']),int(kv['dps']),float(kv['adds'])))
for k in sorted(d):
    v=d[k]; n=len(v); m=sum(x[0] for x in v)/n
    print(k,n,'spacing %.3f [%.3f..%.3f] cap %d trap %d dps %d'%(m,min(x[0] for x in v),max(x[0] for x in v),sum(x[1] for x in v),sum(x[2] for x in v),sum(x[3] for x in v)))
