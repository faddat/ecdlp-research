// sp.c: exact A(t) = max number of the h points (x_i, g_i) on which some polynomial with at most t nonzero coefficients
// (exponents 0..p-2, since x^(p-1)=1 for x != 0) agrees with g, by exhausting all supports of size t and all t-row subsets
// with invertible Vandermonde-type system.  usage: sp p h tmax < data (h lines "x g")
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int p,h,E; int X[64],G[64]; int PW[64][64]; int INV[64];
int best_t[16], bestS[16][16], bestC[16][16];
static long long tested;
int main(int argc,char**argv){
  p=atoi(argv[1]); h=atoi(argv[2]); int tmax=atoi(argv[3]); E=p-1;
  for(int i=0;i<h;i++) if(scanf("%d %d",&X[i],&G[i])!=2) return 1;
  for(int a=1;a<p;a++) for(int b=1;b<p;b++) if(a*b%p==1) INV[a]=b;
  for(int i=0;i<h;i++){ PW[i][0]=1; for(int e=1;e<E;e++) PW[i][e]=PW[i][e-1]*X[i]%p; }
  int prev=0;
  for(int t=1;t<=tmax;t++){
    int S[16]; int Rr[16]; int best=0; int bS[16],bC[16];
    for(int i=0;i<t;i++) S[i]=i;
    for(;;){
      for(int i=0;i<t;i++) Rr[i]=i;
      for(;;){
        int M[16][17];
        for(int a=0;a<t;a++){ for(int b=0;b<t;b++) M[a][b]=PW[Rr[a]][S[b]]; M[a][t]=G[Rr[a]]; }
        int ok=1;
        for(int c=0;c<t&&ok;c++){
          int piv=-1; for(int r=c;r<t;r++) if(M[r][c]){ piv=r;break; }
          if(piv<0){ ok=0;break; }
          if(piv!=c) for(int k=0;k<=t;k++){ int tmp=M[c][k];M[c][k]=M[piv][k];M[piv][k]=tmp; }
          int iv=INV[M[c][c]]; for(int k=c;k<=t;k++) M[c][k]=M[c][k]*iv%p;
          for(int r=0;r<t;r++) if(r!=c&&M[r][c]){ int f=M[r][c]; for(int k=c;k<=t;k++) M[r][k]=((M[r][k]-f*M[c][k])%p+p)%p; }
        }
        if(ok){
          int ag=0; for(int i=0;i<h;i++){ int v=0; for(int j=0;j<t;j++) v+=M[j][t]*PW[i][S[j]]; if(v%p==G[i]) ag++; }
          if(ag>best){ best=ag; for(int j=0;j<t;j++){ bS[j]=S[j]; bC[j]=M[j][t]; } }
        }
        // next R
        int i=t-1; while(i>=0&&Rr[i]==h-t+i) i--; if(i<0) break; Rr[i]++; for(int j=i+1;j<t;j++) Rr[j]=Rr[j-1]+1;
      }
      int i=t-1; while(i>=0&&S[i]==E-t+i) i--; if(i<0) break; S[i]++; for(int j=i+1;j<t;j++) S[j]=S[j-1]+1;
    }
    if(best<prev){ best=prev; }  // at most t terms includes at most t-1 terms
    else { printf("t=%d A=%d S=",t,best); for(int j=0;j<t;j++) printf("%d:%d%s",bS[j],bC[j],j<t-1?",":""); printf("\n"); prev=best; fflush(stdout); continue; }
    printf("t=%d A=%d (no gain)\n",t,best); fflush(stdout);
    if(best>=h) break;
  }
  return 0;
}
