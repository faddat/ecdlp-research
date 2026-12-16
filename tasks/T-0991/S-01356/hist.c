#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
// realizable 6-set: exists ordering (a,b,c,d,e,f)=(e01,e02,e03,e12,e13,e23) with (d-a)(e-c)(f-b)=(e-a)(d-b)(f-c) mod p
static int p; static int perms[720][6]; static int np=0;
static int canon[720][6]; static int nc=0;
static int eidx[4][4];
static void genperm(int *a,int k,int n){ if(k==n){memcpy(perms[np++],a,sizeof(int)*6);return;} for(int i=k;i<n;i++){int t=a[k];a[k]=a[i];a[i]=t;genperm(a,k+1,n);t=a[k];a[k]=a[i];a[i]=t;} }
int main(int argc,char**argv){
  p=atoi(argv[1]); int canonical = argc>2? atoi(argv[2]):1;
  int a0[6]={0,1,2,3,4,5}; genperm(a0,0,6);
  // edges: 0:01 1:02 2:03 3:12 4:13 5:23
  int ev[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
  for(int i=0;i<4;i++)for(int j=0;j<4;j++)eidx[i][j]=-1;
  for(int e=0;e<6;e++){eidx[ev[e][0]][ev[e][1]]=e;eidx[ev[e][1]][ev[e][0]]=e;}
  // vertex perms
  int vp[24][4];int nv=0; for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){ if(a==b||a==c||a==d||b==c||b==d||c==d)continue; vp[nv][0]=a;vp[nv][1]=b;vp[nv][2]=c;vp[nv][3]=d;nv++;}
  int eperm[24][6]; for(int v=0;v<24;v++)for(int e=0;e<6;e++)eperm[v][e]=eidx[vp[v][ev[e][0]]][vp[v][ev[e][1]]];
  // canonical orderings: class under assignment x -> x∘eperm
  static char seen[720]; memset(seen,0,sizeof seen);
  // encode perm as index lookup by linear search (720 small)
  for(int i=0;i<720;i++){ if(seen[i])continue; memcpy(canon[nc++],perms[i],sizeof(int)*6);
    for(int v=0;v<24;v++){ int q[6]; for(int e=0;e<6;e++) q[eperm[v][e]]=perms[i][e];
      for(int j=0;j<720;j++) if(!memcmp(perms[j],q,sizeof q)){seen[j]=1;break;} } }
  fprintf(stderr,"p=%d canonical orderings=%d\n",p,nc);
  // binomials
  static long long C[64][8]; for(int n=0;n<64;n++){C[n][0]=1;for(int k=1;k<8;k++)C[n][k]=(n==0)?0:C[n-1][k-1]+C[n-1][k];}
  long long N6=C[p][6]; uint8_t *R=calloc(N6,1);
  int s[6]; 
  // enumerate 6-subsets in colex order, rank = sum C[s_i][i+1] with s sorted ascending
  for(s[0]=0;s[0]<p;s[0]++)for(s[1]=s[0]+1;s[1]<p;s[1]++)for(s[2]=s[1]+1;s[2]<p;s[2]++)for(s[3]=s[2]+1;s[3]<p;s[3]++)for(s[4]=s[3]+1;s[4]<p;s[4]++)for(s[5]=s[4]+1;s[5]<p;s[5]++){
    long long rk=0; for(int i=0;i<6;i++) rk+=C[s[i]][i+1];
    int lim= canonical? nc:720; int ok=0;
    for(int t=0;t<lim&&!ok;t++){ const int *o= canonical? canon[t]:perms[t];
      long a=s[o[0]],b=s[o[1]],c=s[o[2]],d=s[o[3]],e=s[o[4]],f=s[o[5]];
      long L=(((d-a+p)%p)*((e-c+p)%p)%p)*((f-b+p)%p)%p; long Rr=(((e-a+p)%p)*((d-b+p)%p)%p)*((f-c+p)%p)%p;
      if(L==Rr) ok=1; }
    R[rk]=ok; }
  long long hist[8]={0}; long long total=0; int shown=0;
  int t7[7];
  for(t7[0]=0;t7[0]<p;t7[0]++)for(t7[1]=t7[0]+1;t7[1]<p;t7[1]++)for(t7[2]=t7[1]+1;t7[2]<p;t7[2]++)for(t7[3]=t7[2]+1;t7[3]<p;t7[3]++)for(t7[4]=t7[3]+1;t7[4]<p;t7[4]++)for(t7[5]=t7[4]+1;t7[5]<p;t7[5]++)for(t7[6]=t7[5]+1;t7[6]<p;t7[6]++){
    int cnt=0; int bits[7];
    for(int del=0;del<7;del++){ int k=0; long long rk=0; for(int i=0;i<7;i++){ if(i==del)continue; rk+=C[t7[i]][k+1]; k++; } bits[del]=R[rk]; cnt+=R[rk]; }
    hist[cnt]++; total++;
    if(cnt==6 && shown<5){ shown++; printf("COUNTEREXAMPLE p=%d S=",p); for(int i=0;i<7;i++)printf("%d ",t7[i]); printf(" bits="); for(int i=0;i<7;i++)printf("%d",bits[i]); printf("\n"); }
  }
  printf("p=%d total7=%lld hist:",p,total); for(int i=0;i<8;i++)printf(" %d:%lld",i,hist[i]); printf("\n");
  return 0; }
