import json
from t1009_explore import pat_count
base='dsflash-ed1c55/'
C=json.load(open(base+'t1009_certificates.json'))
allc=[]
def transform(e):
    kind='affine' if e['certificate_type'].startswith('affine') else 'quadratic'
    return {'r':e['r'],'t':e['t'],'k':e['k'],'patterns':e['patterns'],'optimum':e['optimum'],'kind':kind,'labels':e['labels']}
for e in C: allc.append(transform(e))
# k2 at t<=3: copy existing <=k certificates
for r in [5,7,11,13]:
 for t in (1,2):
  e=next(x for x in C if x['k']==0 and x['r']==r and x['t']==t); z=transform(e); z['k']=2; z['copied_from_k']=0; allc.append(z)
 e=next(x for x in C if x['k']==1 and x['r']==r and x['t']==3); z=transform(e); z['k']=2; z['copied_from_k']=1; allc.append(z)
# k2 t4 success certificates r7,r11
K=json.load(open(base+'t1009_k2_certs_r7_r11.json'))
for r in ['7','11']:
 e=K[r]; allc.append({'r':e['r'],'t':e['t'],'k':2,'patterns':e['patterns'],'optimum':'1','kind':'two_product','u':e['u'],'v':e['v'],'label_coeffs':e['label_coeffs']})
# verify all values
def val_aff(c,r): return tuple((c[0]*n+c[1])%r for n in range(r))
def val_quad(c,r): return tuple((c[0]*n*n+c[1]*n+c[2])%r for n in range(r))
def val_two(e,r):
 u=e['u'];v=e['v']; Cc=e['label_coeffs']; L=[]
 for row in Cc:
  L.append(tuple((row[0]+row[1]*n+row[2]*n*n+row[3]*((u[0]*n*n+u[1]*n+u[2])*(v[0]*n*n+v[1]*n+v[2])))%r for n in range(r)))
 return L
for e in allc:
    r=e['r']
    if e['kind']=='affine': L=[val_aff(c,r) for c in e['labels']]
    elif e['kind']=='quadratic': L=[val_quad(c,r) for c in e['labels']]
    else: L=val_two(e,r)
    sc=pat_count(L,r); assert sc==e['patterns'],(e['r'],e['t'],e['k'],sc,e['patterns'])
    assert e['patterns']<=r
    e['values']=[list(x) for x in L]
json.dump(allc,open(base+'t1009_all_certificates.json','w'),indent=1)
print('all certs',len(allc),'max entries',sorted(set((e['r'],e['k'],e['t'],e['patterns']) for e in allc)))
