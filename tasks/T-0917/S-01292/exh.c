// exact max over ALL adaptive deterministic strategies of the number of secrets solved.
// usage: exh r t sym   (sym=1: first form restricted to (0,0) or (0,1) by value-space affine symmetry)
#include <stdio.h>
#include <stdlib.h>
int r,t; int FA[8],FB[8]; long long nodes;
static int val(int j,int n){return (FA[j]+FB[j]*n)%r;}
static int solve(int S,int d,int sym){
  if(d==t) return S?1:0;
  int best=0;
  int lim=r*r;
  for(int idx=0;idx<lim;idx++){
    int a=idx/r,b=idx%r;
    if(d==0&&sym&&!((a==0&&b==0)||(a==0&&b==1))) continue;
    FA[d]=a;FB[d]=b; nodes++;
    int grp[256]; for(int i=0;i<(1<<d);i++)grp[i]=0;
    for(int n=0;n<r;n++) if(S>>n&1){ int key=0; int v=(a+b*n)%r; for(int j=0;j<d;j++) if(val(j,n)==v) key|=1<<j; grp[key]|=1<<n; }
    int tot=0;
    for(int k=0;k<(1<<d);k++) if(grp[k]) { int g=grp[k]; FA[d]=a;FB[d]=b; tot+=solve(g,d+1,sym); }
    FA[d]=a;FB[d]=b;
    if(tot>best) best=tot;
  }
  return best;
}
int main(int c,char**v){r=atoi(v[1]);t=atoi(v[2]);int sym=atoi(v[3]); int S=(1<<r)-1;
  int res=solve(S,0,sym); printf("%d %d %d %lld\n",r,t,res,nodes); return 0;}
