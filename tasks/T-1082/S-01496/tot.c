// Total concurrent-matching count over all 7 deletions for 7-subsets of P^1(F_q), via frame normalisation {0,1,inf,a,b,c,d}.
// usage: tot p k   (q=p^k)   -> histogram of totals (frame-set counts) and canonical orbit lines for total>=THR
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static int q,p,k; static int *ADD,*MUL,*NEG,*INV;
#define A(x,y) ADD[(x)*q+(y)]
#define Mu(x,y) MUL[(x)*q+(y)]
static int digs(int x,int*d){for(int i=0;i<k;i++){d[i]=x%p;x/=p;}return 0;}
static int undig(int*d){int x=0;for(int i=k-1;i>=0;i--)x=x*p+d[i];return x;}
static int build(){ // find monic irreducible f of degree k s.t. mult table has no zero divisors
  ADD=malloc(sizeof(int)*q*q);MUL=malloc(sizeof(int)*q*q);NEG=malloc(sizeof(int)*q);INV=malloc(sizeof(int)*q);
  for(int x=0;x<q;x++){int dx[8];digs(x,dx);int dn[8];for(int i=0;i<k;i++)dn[i]=(p-dx[i])%p;NEG[x]=undig(dn);
    for(int y=0;y<q;y++){int dy[8],ds[8];digs(y,dy);for(int i=0;i<k;i++)ds[i]=(dx[i]+dy[i])%p;A(x,y)=undig(ds);}}
  if(k==1){for(int x=0;x<q;x++)for(int y=0;y<q;y++)Mu(x,y)=x*y%p;}
  else{ int fc=0; int total=1;for(int i=0;i<k;i++)total*=p;
    for(fc=0;fc<total;fc++){ int f[9];{int t=fc;for(int i=0;i<k;i++){f[i]=t%p;t/=p;}} f[k]=1;
      for(int x=0;x<q;x++){int dx[8];digs(x,dx);for(int y=0;y<q;y++){int dy[8];digs(y,dy);int pr[17]={0};
        for(int i=0;i<k;i++)for(int j=0;j<k;j++)pr[i+j]=(pr[i+j]+dx[i]*dy[j])%p;
        for(int d=2*k-2;d>=k;d--){int c=pr[d];if(c){for(int i=0;i<=k;i++)pr[d-k+i]=((pr[d-k+i]-c*f[i])%p+p)%p;}}
        Mu(x,y)=undig(pr);}}
      int ok=1;for(int x=1;x<q&&ok;x++){int has=0;for(int y=1;y<q;y++){if(Mu(x,y)==1){has=1;INV[x]=y;break;}} if(!has)ok=0;}
      if(ok)break; }
    if(fc==total){fprintf(stderr,"no irreducible\n");return 1;}}
  if(k==1){for(int x=1;x<q;x++)for(int y=1;y<q;y++)if(Mu(x,y)==1)INV[x]=y;}
  INV[0]=0; return 0; }
static int mt[105][7];
// homogeneous point (X,Z): idx q = infinity as (1,0)
static void hom(int x,int*X,int*Z){ if(x==q){*X=1;*Z=0;} else {*X=x;*Z=1;} }
static int br(int*a,int*b){ return A(Mu(a[0],b[1]),NEG[Mu(a[1],b[0])]); }
static int cmpi(const void*a,const void*b){return *(int*)a-*(int*)b;}
static int cross(int x,int u,int v,int w){ int X[2],U[2],V[2],W[2];hom(x,&X[0],&X[1]);hom(u,&U[0],&U[1]);hom(v,&V[0],&V[1]);hom(w,&W[0],&W[1]);
  int num=Mu(br(X,U),br(V,W)),den=Mu(br(X,W),br(V,U)); if(den==0)return q; return Mu(num,INV[den]); }
int main(int argc,char**argv){
  p=atoi(argv[1]);k=atoi(argv[2]);int THR=argc>3?atoi(argv[3]):9; q=1;for(int i=0;i<k;i++)q*=p;
  if(build())return 1; int nm=0;
  for(int o=0;o<7;o++){int r[6],kk=0;for(int i=0;i<7;i++)if(i!=o)r[kk++]=i;
    for(int j=1;j<6;j++){int rest[4],m=0;for(int i=1;i<6;i++)if(i!=j)rest[m++]=r[i];
      for(int qq=1;qq<4;qq++){int s[2],t=0;for(int i=1;i<4;i++)if(i!=qq)s[t++]=rest[i];
        mt[nm][0]=o;mt[nm][1]=r[0];mt[nm][2]=r[j];mt[nm][3]=rest[0];mt[nm][4]=rest[qq];mt[nm][5]=s[0];mt[nm][6]=s[1];nm++;}}}
  ll hist[106]={0}; ll histR[106]={0}; ll histD[106]={0}; ll histDR[106]={0}; // R: realizable (every deletion has >=1)
  int x[7];x[0]=0;x[1]=1;x[2]=q; // q = infinity
  for(int a=2;a<q;a++)for(int b=a+1;b<q;b++)for(int c=b+1;c<q;c++)for(int d=c+1;d<q;d++){
    x[3]=a;x[4]=b;x[5]=c;x[6]=d; int V[7][7][3];
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){int*v=V[i][j];
      if(x[i]==q){v[0]=0;v[1]=1;v[2]=NEG[x[j]];}
      else if(x[j]==q){v[0]=0;v[1]=1;v[2]=NEG[x[i]];}
      else{v[0]=1;v[1]=NEG[A(x[i],x[j])];v[2]=Mu(x[i],x[j]);}}
    int tot=0;int per[7]={0}; int cen[105][3]; int nc=0;
    for(int m=0;m<105;m++){int*Aa=V[mt[m][1]][mt[m][2]],*B=V[mt[m][3]][mt[m][4]],*C=V[mt[m][5]][mt[m][6]];
      int t1=A(Mu(B[1],C[2]),NEG[Mu(B[2],C[1])]), t2=A(Mu(B[0],C[2]),NEG[Mu(B[2],C[0])]), t3=A(Mu(B[0],C[1]),NEG[Mu(B[1],C[0])]);
      int det=A(A(Mu(Aa[0],t1),NEG[Mu(Aa[1],t2)]),Mu(Aa[2],t3)); if(det==0){tot++;per[mt[m][0]]++;
        int c0=A(Mu(Aa[1],B[2]),NEG[Mu(Aa[2],B[1])]), c1=A(Mu(Aa[2],B[0]),NEG[Mu(Aa[0],B[2])]), c2=A(Mu(Aa[0],B[1]),NEG[Mu(Aa[1],B[0])]);
        int lead=c0?c0:(c1?c1:c2); int iv=INV[lead]; c0=Mu(c0,iv);c1=Mu(c1,iv);c2=Mu(c2,iv);
        int dup=0;for(int z=0;z<nc;z++)if(cen[z][0]==c0&&cen[z][1]==c1&&cen[z][2]==c2){dup=1;break;} if(!dup){cen[nc][0]=c0;cen[nc][1]=c1;cen[nc][2]=c2;nc++;} }}
    hist[tot]++; histD[nc]++; int real=1;for(int i=0;i<7;i++)if(!per[i])real=0; if(real){histR[tot]++;histDR[nc]++;}
    if(tot>=THR){ // canonical orbit signature
      int best[4]={1<<30,0,0,0};int nd=0; int sigs[210][4];
      for(int u=0;u<7;u++)for(int v=0;v<7;v++)if(v!=u)for(int w=0;w<7;w++)if(w!=u&&w!=v){int s[4],n=0;for(int z=0;z<7;z++)if(z!=u&&z!=v&&z!=w)s[n++]=cross(x[z],x[u],x[v],x[w]);
        qsort(s,4,sizeof(int),cmpi);memcpy(sigs[nd++],s,sizeof(s));}
      int mn=0;for(int i=1;i<210;i++)if(memcmp(sigs[i],sigs[mn],0)==0||1){ if(sigs[i][0]<sigs[mn][0]||(sigs[i][0]==sigs[mn][0]&&(sigs[i][1]<sigs[mn][1]||(sigs[i][1]==sigs[mn][1]&&(sigs[i][2]<sigs[mn][2]||(sigs[i][2]==sigs[mn][2]&&sigs[i][3]<sigs[mn][3]))))))mn=i;}
      int distinct=0;for(int i=0;i<210;i++){int dup=0;for(int j=0;j<i;j++)if(!memcmp(sigs[i],sigs[j],16)){dup=1;break;}if(!dup)distinct++;}
      printf("O %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d\n",q,tot,nc,sigs[mn][0],sigs[mn][1],sigs[mn][2],sigs[mn][3],distinct,per[0],per[1],per[2],per[3],per[4],per[5],per[6]);
    }}
  printf("H %d",q);for(int i=0;i<106;i++)printf(" %lld",hist[i]);printf("\n");
  printf("R %d",q);for(int i=0;i<106;i++)printf(" %lld",histR[i]);printf("\n");printf("D %d",q);for(int i=0;i<106;i++)printf(" %lld",histD[i]);printf("\n");printf("E %d",q);for(int i=0;i<106;i++)printf(" %lld",histDR[i]);printf("\n"); return 0; }
