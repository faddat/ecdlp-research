// exact DFS: find A,B subset [-R,R], |A|=na,|B|=nb, covering [0,W) by (A-B) [mode 0] or (A-B) u (-A-B) [mode 1].
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int W,R,mode,NA,NB; int A[32],B[32],nA,nB; int cov[512]; int covered; int waste,maxwaste; long long nodes; int fa[32],fb[32],sfound=0,fnA,fnB;
#define OFF 256
static inline int addA(int a){ // add a to A, return waste increase; updates cov
  int wst=0; for(int j=0;j<nB;j++){ int v=a-B[j]; if(v>=0&&v<W){ if(cov[v]++==0) covered++; else wst++; } else wst++;
    if(mode){ v=-a-B[j]; if(v>=0&&v<W){ if(cov[v]++==0) covered++; else wst++; } else wst++; } }
  A[nA++]=a; return wst; }
static inline void remA(void){ int a=A[--nA]; for(int j=0;j<nB;j++){ int v=a-B[j]; if(v>=0&&v<W){ cov[v]--; if(cov[v]==0) covered--; }
    if(mode){ v=-a-B[j]; if(v>=0&&v<W){ cov[v]--; if(cov[v]==0) covered--; } } } }
static inline int addB(int b){ int wst=0; for(int i=0;i<nA;i++){ int v=A[i]-b; if(v>=0&&v<W){ if(cov[v]++==0) covered++; else wst++; } else wst++;
    if(mode){ v=-A[i]-b; if(v>=0&&v<W){ if(cov[v]++==0) covered++; else wst++; } else wst++; } }
  B[nB++]=b; return wst; }
static inline void remB(void){ int b=B[--nB]; for(int i=0;i<nA;i++){ int v=A[i]-b; if(v>=0&&v<W){ cov[v]--; if(cov[v]==0) covered--; }
    if(mode){ v=-A[i]-b; if(v>=0&&v<W){ cov[v]--; if(cov[v]==0) covered--; } } } }
int dfs(void){
  nodes++;
  if(covered==W){ memcpy(fa,A,sizeof A); memcpy(fb,B,sizeof B); fnA=nA; fnB=nB; sfound=1; return 1; }
  if(nA==NA&&nB==NB) return 0;
  // total pairs bound: waste allowed so far
  if(waste>maxwaste) return 0;
  int w=0; while(cov[w]) w++;
  // options: existing a, new b
  if(nB<NB) for(int i=0;i<nA;i++){ for(int s=0;s<=mode;s++){ int b= s? -A[i]-w : A[i]-w; if(b<-R||b>R) continue; int dup=0; for(int j=0;j<nB;j++) if(B[j]==b) dup=1; if(dup) continue;
      int wst=addB(b); waste+=wst; if(dfs()) return 1; waste-=wst; remB(); } }
  // existing b, new a
  if(nA<NA) for(int j=0;j<nB;j++){ for(int s=0;s<=mode;s++){ int a= s? -w-B[j] : w+B[j]; if(a<-R||a>R) continue; int dup=0; for(int i=0;i<nA;i++) if(A[i]==a) dup=1; if(dup) continue;
      int wst=addA(a); waste+=wst; if(dfs()) return 1; waste-=wst; remA(); } }
  // both new (only if budget >=1 each)
  if(nA<NA&&nB<NB) for(int a=-R;a<=R;a++){ int dupa=0; for(int i=0;i<nA;i++) if(A[i]==a) dupa=1; if(dupa) continue;
    for(int s=0;s<=mode;s++){ int b= s? -a-w : a-w; if(b<-R||b>R) continue; int dupb=0; for(int j=0;j<nB;j++) if(B[j]==b) dupb=1; if(dupb) continue;
      int wa=addA(a); int wb=addB(b); waste+=wa+wb; if(dfs()) return 1; waste-=wa+wb; remB(); remA(); } }
  return 0; }
int main(int argc,char**argv){ W=atoi(argv[1]); R=atoi(argv[2]); mode=atoi(argv[3]); NA=atoi(argv[4]); NB=atoi(argv[5]);
  maxwaste=(mode?2:1)*NA*NB-W; if(maxwaste<0){ printf("{\"W\":%d,\"NA\":%d,\"NB\":%d,\"found\":0,\"nodes\":0,\"note\":\"counting\"}\n",W,NA,NB); return 0; }
  // note: waste counted only for pairs once both sets nonempty; final waste bound is exact as total pairs = (1+mode)*NA*NB
  int ok=dfs();
  printf("{\"W\":%d,\"R\":%d,\"mode\":%d,\"NA\":%d,\"NB\":%d,\"found\":%d,\"nodes\":%lld,\"A\":[",W,R,mode,NA,NB,ok,nodes);
  if(ok){ for(int i=0;i<fnA;i++) printf("%s%d",i?",":"",fa[i]); printf("],\"B\":["); for(int j=0;j<fnB;j++) printf("%s%d",j?",":"",fb[j]); } else printf("],\"B\":[");
  printf("]}\n"); return 0; }
