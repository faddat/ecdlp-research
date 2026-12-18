// exact: min marks m s.t. A subset [0,L], 0 and L in A (WLOG for restricted), A-A covers all 1..L ; DFS with bit masks
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128;
int L,M; int marks[32]; long long nodes; u128 full;
int sol[32];
// state: marks list (ascending order of choice not enforced; we choose by smallest uncovered distance d: need pair (x,x+d) with at least one new mark)
int dfs(int n,u128 cov){
  nodes++;
  if(cov==full){ for(int i=0;i<n;i++) sol[i]=marks[i]; return n; }
  if(n==M) return 0;
  // bound: remaining adds k=M-n marks, each new mark adds at most n+(...) distances
  int rem=M-n; int unc=0; for(int d=1;d<=L;d++) if(!((cov>>d)&1)) unc++;
  int maxnew=0; for(int k=0;k<rem;k++) maxnew+=n+k; if(unc>maxnew) return 0;
  int d=1; while((cov>>d)&1) d++;
  // add a new mark x such that x - mark = +-d for some mark (x in [0,L])
  int cands[64],nc=0;
  for(int i=0;i<n;i++){ int x=marks[i]+d; if(x<=L) cands[nc++]=x; x=marks[i]-d; if(x>=0) cands[nc++]=x; }
  // dedupe
  for(int a=0;a<nc;a++){ int dup=0; for(int b=0;b<a;b++) if(cands[b]==cands[a]) dup=1; for(int i=0;i<n;i++) if(marks[i]==cands[a]) dup=1; if(dup) continue;
    int x=cands[a]; u128 c2=cov; for(int i=0;i<n;i++){ int dd=abs(marks[i]-x); c2|=((u128)1<<dd); }
    marks[n]=x; int r=dfs(n+1,c2); if(r) return r; }
  if(n+2<=M) for(int x=1;x+d<=L-1;x++){ int y=x+d; int dup=0; for(int i=0;i<n;i++) if(marks[i]==x||marks[i]==y) dup=1; if(dup) continue;
    u128 c2=cov; for(int i=0;i<n;i++){ c2|=((u128)1<<abs(marks[i]-x)); c2|=((u128)1<<abs(marks[i]-y)); } c2|=((u128)1<<d);
    marks[n]=x; marks[n+1]=y; int r=dfs(n+2,c2); if(r) return r; }
  return 0; }
int main(int argc,char**argv){ int W=atoi(argv[1]); L=W-1; M=atoi(argv[2]);
  full=0; for(int d=1;d<=L;d++) full|=((u128)1<<d);
  marks[0]=0; marks[1]=L; u128 cov=((u128)1<<L); // endpoints WLOG (restricted ruler of length L)
  int r=dfs(2,cov);
  printf("{\"W\":%d,\"L\":%d,\"marks\":%d,\"found\":%d,\"nodes\":%lld,\"A\":[",W,L,M,r!=0,nodes);
  if(r){ int s[32]; for(int i=0;i<r;i++) s[i]=sol[i]; for(int i=0;i<r;i++) for(int j=i+1;j<r;j++) if(s[j]<s[i]){int t=s[i];s[i]=s[j];s[j]=t;} for(int i=0;i<r;i++) printf("%s%d",i?",":"",s[i]); }
  printf("]}\n"); return 0; }
