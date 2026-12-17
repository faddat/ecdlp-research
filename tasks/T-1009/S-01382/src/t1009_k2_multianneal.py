import random,json,time
from concurrent.futures import ProcessPoolExecutor
from t1009_k2_anneal import anneal,eval_state
import t1009_k2_anneal as A

def one(seed):
 r=13; rng=random.Random(seed)
 u=[rng.randrange(r) for _ in range(3)];v=[rng.randrange(r) for _ in range(3)]
 C=[[rng.randrange(r) for _ in range(4)] for _ in range(4)]
 st=(u,v,C); sc=eval_state(st,r)[0]
 best,bs=anneal(r,st,seconds=120,seed=seed+1000)
 return {'seed':seed,'best':best,'u':bs[0],'v':bs[1],'C':bs[2]}
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as ex:
  res=list(ex.map(one,[20261231,20261232,20261233,20261234]))
 res.sort(key=lambda x:-x['best']); print('BEST',res[0]['best']); print(json.dumps(res[0])[:1000]); json.dump(res,open('t1009_k2_multianneal_results.json','w'))
