// local search for a t-point set (containing (1,0),(0,1)) covering all n in Z/r (mode0). usage: anneal r t seed iters
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int r,t,inv[128],A[64],B[64],cov[128];
static inline int dirn(int a1,int b1,int a2,int b2){int db=((b1-b2)%r+r)%r; if(!db) return -1; int da=((a1-a2)%r+r)%r; return (r-(int)((long long)da*inv[db]%r))%r;}
int uncov(){int u=0;for(int n=0;n<r;n++) if(!cov[n]) u++; return u;}
void addp(int m,int sgn){ for(int i=0;i<t;i++) if(i!=m){int n=dirn(A[i],B[i],A[m],B[m]); if(n>=0) cov[n]+=sgn;} }
int main(int c,char**v){r=atoi(v[1]);t=atoi(v[2]);srand(atoi(v[3]));long it=atol(v[4]);
 for(int x=1;x<r;x++)for(int y=1;y<r;y++)if((long long)x*y%r==1)inv[x]=y;
 A[0]=1;B[0]=0;A[1]=0;B[1]=1;
 for(int restart=0;restart<1000000;restart++){
  for(int i=0;i<128;i++)cov[i]=0;
  for(int i=2;i<t;i++){A[i]=rand()%r;B[i]=rand()%r;}
  for(int i=0;i<t;i++)for(int j=i+1;j<t;j++){int n=dirn(A[i],B[i],A[j],B[j]); if(n>=0)cov[n]++;}
  int u=uncov(); double T=1.0;
  for(long k=0;k<it&&u>0;k++){
    int m=2+rand()%(t-2); int oa=A[m],ob=B[m]; addp(m,-1); A[m]=rand()%r;B[m]=rand()%r; addp(m,1);
    int nu=uncov(); T=0.6*(1.0-(double)k/it)+0.05;
    if(nu<=u||exp((u-nu)/T)>(double)rand()/RAND_MAX){u=nu;} else {addp(m,-1);A[m]=oa;B[m]=ob;addp(m,1);}
  }
  if(u==0){printf("r=%d t=%d found: ",r,t);for(int i=0;i<t;i++)printf("(%d,%d) ",A[i],B[i]);printf("\n");return 0;}
 }}
