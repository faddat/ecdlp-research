import json, math
from t1114_random import pct, mann_whitney, gh

data=json.load(open('t1114_lattice_results.json'))
rand=json.load(open('t1114_random_results.json'))
def rho_list(k, fam=None):
    a=[]
    for rec in data:
        if fam and rec['curve']['family']!=fam: continue
        a.append(rec['k'][str(k)]['rho'])
    return a
def rnd_list(k, fam=None):
    return [x['rho'] for x in rand[str(k)] if fam is None or x['family']==fam]

out={}
for k in (4,6,8):
    g=gh(k); th=0.5*g
    for fam in (None,'general','j0'):
        name=('all' if fam is None else fam) + '_k%d'%k
        a=rho_list(k,fam); b=rnd_list(k,fam)
        ma=sum(a)/len(a); mb=sum(b)/len(b)
        meda=pct(a,0.5); medb=pct(b,0.5)
        u=mann_whitney(a,b)
        ta=sum(1 for x in a if x<th); tb=sum(1 for x in b if x<th)
        fa=ta/len(a); fb=tb/len(b)
        rec={'k':k,'family':fam or 'all','n_obs':len(a),'n_rand':len(b),
             'obs_mean':ma,'rand_mean':mb,'obs_median':meda,'rand_median':medb,
             'median_ratio':meda/medb,'median_within_10pct':abs(meda/medb-1)<=0.10,
             'obs_q10':pct(a,0.1),'obs_q90':pct(a,0.9),'rand_q10':pct(b,0.1),'rand_q90':pct(b,0.9),
             'obs_min':min(a),'obs_max':max(a),'rand_min':min(b),'rand_max':max(b),
             'tail_threshold':th,'obs_tail_count':ta,'rand_tail_count':tb,
             'obs_tail_frac':fa,'rand_tail_frac':fb,'tail_ratio':(fa/fb if fb>0 else None),
             'tail_at_most_3x': fa <= 3*fb,
             'MW_U':u['U'],'MW_z':u['z'],'MW_p_smaller':u['p_one_sided_smaller'],'MW_p_two':u['p_two_sided'],
             'no_downward_shift_p_gt_001':u['p_one_sided_smaller']>0.01}
        out[name]=rec
        print(name, 'median %.3f/%.3f ratio %.3f'%(meda,medb,meda/medb), 'MW p %.3g'%u['p_one_sided_smaller'],'tail',ta,tb,'ratio',rec['tail_ratio'])
json.dump(out,open('t1114_stats.json','w'),indent=1)
# overall min and anomalous counts
for k in (4,6,8):
    for fam in ('general','j0'):
        a=rho_list(k,fam); th=0.5*gh(k)
        print('k',k,fam,'n',len(a),'min',min(a),'below halfGH',sum(1 for x in a if x<th))
