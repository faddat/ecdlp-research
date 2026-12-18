// Exact affine-form covering search. Forms f(n)=a+b n over Z_r. Base forms: f0=1 (a=1,b=0), f1=n (a=0,b=1).
// T extra forms. Roots: for each pair i<j with b_i!=b_j, n=(a_j-a_i)/(b_i-b_j). Cover [0,W) with at most G uncovered (G=0 strict, G=1 with free guess).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int r,W,T,G,SHIFT=0; int inv[512]; int fa[16],fb[16]; int nf; long long nodes=0; int found=0;
int cnt[64]; // coverage count per n in [0,W)
int uncovered;
static inline int root(int i,int j){ int db=((fb[i]-fb[j])%r+r)%r; if(!db) return -1; int da=((fa[j]-fa[i])%r+r)%r; return da*inv[db]%r; }
int sa[16],sb[16],snf; int lastidx; int order_a[16],order_b[16];
int dfs(int k,int minform){ // k extra forms placed
  nodes++;
  if(uncovered<=G){ found=1; for(int i=0;i<nf;i++){ sa[i]=fa[i]; sb[i]=fb[i]; } snf=nf; return 1; }
  if(k==T) return 0;
  int pairs_left=0; // pairs creatable by adding remaining (T-k) forms
  for(int m=k;m<T;m++) pairs_left += (nf+ (m-k)); // each new form pairs with all existing
  if(uncovered-G>pairs_left) return 0;
  for(int f=minform; f<r*r; f++){
    int a=f/r,b=f%r;
    if(SHIFT&&b>1) continue;
    fa[nf]=a; fb[nf]=b;
    int rs[16],nr=0;
    for(int i=0;i<nf;i++){ int x=root(i,nf); if(x>=0&&x<W){ rs[nr++]=x; if(cnt[x]++==0) uncovered--; } }
    nf++;
    int ok=dfs(k+1,f+1);
    nf--;
    if(ok) return 1;
    for(int i=0;i<nr;i++){ if(--cnt[rs[i]]==0) uncovered++; }
  }
  return 0;
}
int main(int argc,char**argv){ r=atoi(argv[1]); W=atoi(argv[2]); T=atoi(argv[3]); G=atoi(argv[4]); if(argc>5) SHIFT=1;
  for(int x=1;x<r;x++) for(int y=1;y<r;y++) if(x*y%r==1) inv[x]=y;
  fa[0]=1;fb[0]=0;fa[1]=0;fb[1]=1;nf=2; uncovered=W; memset(cnt,0,sizeof cnt);
  int x=root(0,1); if(x>=0&&x<W){ cnt[x]++; uncovered--; }
  int ok=dfs(0,0);
  printf("{\"r\":%d,\"W\":%d,\"T\":%d,\"G\":%d,\"found\":%d,\"nodes\":%lld,\"forms\":[",r,W,T,G,ok,nodes);
  if(ok) for(int i=2;i<snf;i++) printf("%s[%d,%d]",i>2?",":"",sa[i],sb[i]);
  printf("]}\n"); return 0; }
