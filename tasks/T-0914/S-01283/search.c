// exact search: t points (a,b) in (Z/r)^2 containing (1,0),(0,1); pair (i,j) with db!=0 covers n=-da/db.
// need all n in Z/r (mode 0) or all n != 0 (mode 1) covered.  usage: search r t mode [limit_nodes]
#include <stdio.h>
#include <stdlib.h>
int r, t, mode; int inv[128]; int A[64], B[64]; int cov[128]; int unc; long long nodes, limit; int found;
static inline int dirn(int a1,int b1,int a2,int b2){int db=((b1-b2)%r+r)%r; if(!db) return -1; int da=((a1-a2)%r+r)%r; return (r-(int)((long long)da*inv[db]%r))%r;}
static int addpt(int m,int a,int b){int c=0; A[m]=a;B[m]=b; for(int i=0;i<m;i++){int n=dirn(A[i],B[i],a,b); if(n>=0){ if(cov[n]++==0 && !(mode==1&&n==0)) unc--; }} return 0;}
static void rmpt(int m){int a=A[m],b=B[m]; for(int i=0;i<m;i++){int n=dirn(A[i],B[i],a,b); if(n>=0){ if(--cov[n]==0 && !(mode==1&&n==0)) unc++; }}}
int fm;
static void dfs(int m,int start){
  if(found) return; nodes++; if(limit && nodes>limit){found=-1;return;}
  if(unc==0){found=1;fm=m;return;}
  int k=t-m; if(k<=0) return;
  if((long long)k*m+(long long)k*(k-1)/2 < unc) return;
  for(int idx=start; idx<r*r; idx++){
    int a=idx/r,b=idx%r;
    if((a==1&&b==0)||(a==0&&b==1)) continue;
    addpt(m,a,b); dfs(m+1,idx+1); if(found) return; rmpt(m);
  }
}
int main(int argc,char**argv){ r=atoi(argv[1]); t=atoi(argv[2]); mode=atoi(argv[3]); limit=argc>4?atoll(argv[4]):0;
  for(int x=1;x<r;x++) for(int y=1;y<r;y++) if((long long)x*y%r==1) inv[x]=y;
  unc = (mode==0)? r : r-1;
  A[0]=1;B[0]=0; A[1]=0;B[1]=1; cov[1%r]++; if(!(mode==1&&1%r==0)) unc--;
  dfs(2,0);
  printf("r=%d t=%d mode=%d found=%d nodes=%lld\n",r,t,mode,found,nodes);
  if(found==1){for(int i=0;i<fm;i++) printf("(%d,%d) ",A[i],B[i]); printf("\n");}
  return 0; }
