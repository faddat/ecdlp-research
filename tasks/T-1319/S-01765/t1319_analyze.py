#!/usr/bin/env python3
"""T-1319: factor r-1,r+1, compute exact optimal Cheon divisors/costs and compare j0 vs general."""
import json,math,random,statistics

def is_prime(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n==q:return True
        if n%q==0:return False
    d,s=n-1,0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a>=n:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True

def pollard(n):
    if n%2==0:return 2
    if n%3==0:return 3
    c=1
    while True:
        x=2;y=2;d=1
        while d==1:
            x=(x*x+c)%n;y=(y*y+c)%n;y=(y*y+c)%n
            d=math.gcd(abs(x-y),n)
        if d!=n:return d
        c+=1

def factor_rec(n,out):
    if n==1:return
    if is_prime(n):out.append(n);return
    d=pollard(n);factor_rec(d,out);factor_rec(n//d,out)

def fac(n):
    a=[];factor_rec(n,a);a.sort()
    f={}
    for p in a:f[p]=f.get(p,0)+1
    assert math.prod(p**e for p,e in f.items())==n
    assert all(is_prime(p) for p in f)
    return f

def divisors(f):
    d=[1]
    for p,e in f.items():
        d=[x*p**i for x in d for i in range(e+1)]
    return sorted(d)

def best(r,f,typ):
    # full: sqrt(r/d)+sqrt(d); 3pt: sqrt(r/d)+d
    ds=divisors(f);bestv=None;bestd=None
    for d in ds:
        v=math.sqrt(r/d)+(math.sqrt(d) if typ=='full' else d)
        if bestv is None or v<bestv:bestv=v;bestd=d
    return bestd,bestv

def basic(rows):
    C=[]
    for z in rows:
        p=z['p'];a=z['a'];b=z['b'];r=z['r'];P=tuple(z['P']);t=z['t']
        assert is_prime(p) and is_prime(r)
        assert (P[1]*P[1]-P[0]**3-a*P[0]-b)%p==0
        assert (4*a*a*a+27*b*b)%p!=0
        if z['kind']=='j0':assert a==0 and (r-1)%6==0
        # P order r requires ec mul: use simple affine add
        def add(P,Q):
            if P is None:return Q
            if Q is None:return P
            x1,y1=P;x2,y2=Q
            if (x1-x2)%p==0:
                if (y1+y2)%p==0:return None
                m=(3*x1*x1+a)*pow(2*y1,-1,p)%p
            else:m=(y2-y1)*pow(x2-x1,-1,p)%p
            x3=(m*m-x1-x2)%p;return x3,(m*(x1-x3)-y1)%p
        R=None;Q=P;k=r
        while k:
            if k&1:R=add(R,Q)
            Q=add(Q,Q);k>>=1
        assert R is None
        fminus=fac(r-1);fplus=fac(r+1)
        assert (r-1)==math.prod(q**e for q,e in fminus.items())
        assert (r+1)==math.prod(q**e for q,e in fplus.items())
        res={'bits':z['bits'],'kind':z['kind'],'p':p,'a':a,'b':b,'r':r,'t':t,'P':z['P'],
             'fminus':{str(q):e for q,e in fminus.items()},'fplus':{str(q):e for q,e in fplus.items()}}
        for side,f in [('m',fminus),('p',fplus)]:
            for typ in ('full','3pt'):
                d,c=best(r,f,typ);res[f'd_{side}_{typ}']=d;res[f'C_{side}_{typ}']=c
        C.append(res)
    return C

def med_ci(v):
    rng=random.Random(1319);n=len(v);bs=[]
    for _ in range(2000):
        x=sorted(rng.choice(v) for _ in range(n));bs.append((x[n//2] if n%2 else (x[n//2-1]+x[n//2])/2))
    bs.sort();return {'median':statistics.median(v),'q1':statistics.quantiles(v,n=4)[0],'q3':statistics.quantiles(v,n=4)[2],'ci95':[bs[50],bs[1949]]}

def main():
    D=json.load(open('t1319_curves.json'));j0=basic(D['j0']);gen=basic(D['general']);allrows=j0+gen
    # summaries for both signs and both cost types
    summ={};
    for side in ('m','p'):
        for typ in ('full','3pt'):
            for grp,arr in [('j0',j0),('general',gen)]:
                vals033=[];vsbs=[]
                for z in arr:
                    c=z[f'C_{side}_{typ}'];rr=z['r']
                    vals033.append(c/rr**(1/3));vsbs.append(c/math.sqrt(math.pi*rr/12))
                summ[f'{side}_{typ}_r033']=summ.get(f'{side}_{typ}_r033',{});summ[f'{side}_{typ}_r033'][grp]=med_ci(vals033)
                summ[f'{side}_{typ}_baseline']=summ.get(f'{side}_{typ}_baseline',{});summ[f'{side}_{typ}_baseline'][grp]=med_ci(vsbs)
    # 95% bootstrap CIs for the j0-minus-general median differences
    for norm in ('r033','baseline'):
        for side in ('m','p'):
            for typ in ('full','3pt'):
                a=[];b=[]
                for z in j0:a.append(z[f'C_{side}_{typ}']/(z['r']**(1/3) if norm=='r033' else math.sqrt(math.pi*z['r']/12)))
                for z in gen:b.append(z[f'C_{side}_{typ}']/(z['r']**(1/3) if norm=='r033' else math.sqrt(math.pi*z['r']/12)))
                rr=random.Random(8831+sum(map(ord,norm+side+typ)))
                ds=[]
                for _ in range(2000):
                    aa=sorted(rr.choice(a) for _ in range(len(a)));bb=sorted(rr.choice(b) for _ in range(len(b)))
                    ma=aa[len(a)//2] if len(a)%2 else (aa[len(a)//2-1]+aa[len(a)//2])/2
                    mb=bb[len(b)//2] if len(b)%2 else (bb[len(b)//2-1]+bb[len(b)//2])/2
                    ds.append(ma-mb)
                ds.sort();summ[f'{side}_{typ}_{norm}']['diff_median']={'value':statistics.median(a)-statistics.median(b),'ci95':[ds[50],ds[1949]]}
    out={'n_j0':len(j0),'n_general':len(gen),'bits_hist':{},'stats':summ,'rows':allrows,
         'summary_fields':['C_m_full','C_m_3pt','C_p_full','C_p_3pt','d_m_full','d_m_3pt','d_p_full','d_p_3pt']}
    from collections import Counter
    out['bits_hist']={'j0':dict(sorted(Counter(z['bits'] for z in j0).items())),'general':dict(sorted(Counter(z['bits'] for z in gen).items()))}
    json.dump(out,open('t1319_results.json','w'),separators=(',',':'))
    print(json.dumps({'n_j0':len(j0),'n_gen':len(gen),'bits_hist':out['bits_hist'],'stats':summ},separators=(',',':')))
if __name__=='__main__':main()
