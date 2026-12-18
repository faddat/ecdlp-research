import json,math,statistics as st,sys
T95={49:2.010,59:2.001}
def tcrit(n):
    df=n-1
    tab={29:2.045,39:2.023,49:2.010,59:2.001,69:1.995,99:1.984}
    return tab.get(df, 1.96 if df>200 else 2.0)
def cells(rows):
    out={}
    for r in rows: out.setdefault((r['ci'],r['L'],r['pat']),[]).append(r)
    return out
def summarize(rs):
    v=[r['ops']/math.sqrt(r['W']) for r in rs]; n=len(v); m=sum(v)/n; sd=st.stdev(v); h=tcrit(n)*sd/math.sqrt(n)
    return dict(n=n,mean=m,ci=h,med=st.median(v),W=st.mean([r['W'] for r in rs]),stored=st.mean([r['stored'] for r in rs]),ok=sum(r['ok'] for r in rs))
if __name__=="__main__":
    raw=json.load(open('raw.json')); C=cells(raw['rows']); names=['1D G2','2D bal G6','2D one G6','2D bal G2','2D one G2']
    for ci in range(4):
        for L in (4,8,12):
            line=[]
            for pat in range(5):
                s=summarize(C[(ci,L,pat)]); line.append("%s %.2f±%.2f (W=2^%.1f, dp %.0f)"%(names[pat],s['mean'],s['ci'],math.log2(s['W']),s['stored']))
            print(ci,L,' | '.join(line))
