// T-1820: exact enumeration of the G6 class functional graph on a certified j=0 curve y^2=x^3+b (p=1 mod 3, prime order r).
// Node = canonical scalar k in [1,r-1] (point kP, representative: min plain x over {x,bx,b^2x}, y in lower half).
// f(k) = canon(k + s_j), j = (x^3 mod p * C) >> (64-logJ); DP iff (x^3 mod p) & (2^DB-1) == 0.
// usage: g6enum p b r Px Py beta lam seed outprefix
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <sys/resource.h>
typedef unsigned long long u64; typedef long long i64; typedef unsigned int u32; typedef unsigned __int128 u128;
static u64 p,r,bt,lm1,lm2,bt2,RM; static u32*X; static unsigned char*YL;
static u64 sm_s;static u64 splitmix(void){u64 z=(sm_s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline u64 mp(u64 a,u64 b){return a*b%p;}
static u64 ipw(u64 a,u64 e){u64 r_=1;a%=p;while(e){if(e&1)r_=mp(r_,a);a=mp(a,a);e>>=1;}return r_;}
static inline u64 mr(u64 a,u64 b){return (u64)((u128)a*b%r);}
static inline u64 ukey(u64 k){u64 x=X[k];return mp(mp(x,x),x);}
static inline int ylow(u64 k){return (YL[k>>3]>>(k&7))&1;}
// canonical scalar of any scalar k in [1,r-1]
static inline u64 canon(u64 k){
  u64 x0=X[k],x1=mp(x0,bt),x2=mp(x1,bt);int i=0;u64 bx=x0;
  if(x1<bx){bx=x1;i=1;} if(x2<bx){bx=x2;i=2;}
  u64 t=i==0?k:(i==1?mr(k,lm1):mr(k,lm2));
  return ylow(k)?t:r-t;   // y(lam^i k P)=y(kP); negation flips y
}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
static long rss_mb(void){struct rusage u;getrusage(RUSAGE_SELF,&u);return u.ru_maxrss/1048576;}   // bytes on macOS
static int32_t*F,*par;static unsigned char*col,*trv;static u32*stk;
static int fnd(int32_t x){while(par[x]>=0){int32_t g=par[par[x]];if(g>=0)par[x]=g;x=par[x]>=0?par[x]:x; if(par[x]<0)break;}return x;}
static int find(int32_t x){int32_t a=x;while(par[a]>=0)a=par[a];while(par[x]>=0){int32_t n=par[x];par[x]=a;x=n;}return a;}
static void uni(int32_t a,int32_t b){a=find(a);b=find(b);if(a==b)return;if(par[a]>par[b]){int32_t t=a;a=b;b=t;}par[a]+=par[b];par[b]=a;}
int main(int argc,char**argv){
  p=strtoull(argv[1],0,10);u64 b=strtoull(argv[2],0,10);r=strtoull(argv[3],0,10);u64 Px=strtoull(argv[4],0,10),Py=strtoull(argv[5],0,10);bt=strtoull(argv[6],0,10);u64 lam=strtoull(argv[7],0,10);u64 seed=strtoull(argv[8],0,10);char*pre=argv[9];
  lm1=lam%r;lm2=mr(lm1,lm1);bt2=mp(bt,bt);RM=(u64)((((u128)1)<<64)%p);
  double t0=now();
  X=malloc((r+1)*4);YL=calloc(r/8+2,1);
  // enumerate kP for k=1..r-1 with Jacobian mixed addition, batch-normalised
  { const int B=2048;u64*bx=malloc(B*8),*by=malloc(B*8),*bz=malloc(B*8),*pf=malloc(B*8);
    u64 X1=Px,Y1=Py,Z1=1;u64 k=1;
    // k=1 affine
    X[1]=Px;if(2*mp(Py,RM)<p)YL[0]|=2;
    // k=2 by doubling (affine, a=0)
    { u64 l=mp(mp(3,mp(Px,Px)),ipw(mp(2,Py),p-2));u64 x3=(mp(l,l)+2*(p-Px))%p;u64 y3=(mp(l,(Px+p-x3)%p)+p-Py)%p;X1=x3;Y1=y3;Z1=1;k=2; X[2]=x3; if(2*mp(y3,RM)<p)YL[0]|=4; }
    while(k<r-1){
      int n=0;
      while(n<B&&k<r-1){
        // (X1,Y1,Z1)=kP ; compute (k+1)P = kP + P
        u64 Z1Z1=mp(Z1,Z1),U2=mp(Px,Z1Z1),S2=mp(Py,mp(Z1,Z1Z1)),H=(U2+p-X1)%p;
        if(H==0){fprintf(stderr,"H=0 at k=%llu\n",k);return 3;}
        u64 HH=mp(H,H),I=4*HH%p,J=mp(H,I),rr=2*((S2+p-Y1)%p)%p,V=mp(X1,I);
        u64 X3=((mp(rr,rr)+2*p-J-2*V%p)%p+p)%p;X3=(mp(rr,rr)+p-J+2*p-2*V%p)%p;
        u64 Y3=(mp(rr,(V+p-X3)%p)+p-2*mp(Y1,J)%p)%p;
        u64 Z3=(mp((Z1+H)%p,(Z1+H)%p)+2*p-Z1Z1-HH)%p;
        X1=X3;Y1=Y3;Z1=Z3;k++;bx[n]=X1;by[n]=Y1;bz[n]=Z1;n++;
      }
      // batch invert z's
      u64 acc=1;for(int i=0;i<n;i++){pf[i]=acc;acc=mp(acc,bz[i]);}
      u64 inv=ipw(acc,p-2);
      for(int i=n-1;i>=0;i--){u64 zi=mp(inv,pf[i]);inv=mp(inv,bz[i]);u64 z2=mp(zi,zi);u64 x=mp(bx[i],z2),y=mp(by[i],mp(z2,zi));u64 kk=k-n+1+i;X[kk]=x;if(2*mp(y,RM)<p)YL[kk>>3]|=1<<(kk&7);}
      // re-sync running Jacobian state stays valid
    }
    free(bx);free(by);free(bz);free(pf);
  }
  // consistency: X[lam]==beta*X[1]
  if(X[lm1]!=mp(bt,X[1])){fprintf(stderr,"beta/lam mismatch\n");return 4;}
  // check [r-1]P = -P : x equal
  if(X[r-1]!=X[1]){fprintf(stderr,"order mismatch\n");return 5;}
  double t_enum=now()-t0;long rss_enum=rss_mb();
  // jump scalars
  sm_s=seed*0xD1B54A32D192ED03ULL+777;u64 sj[256];for(int j=0;j<256;j++)sj[j]=1+splitmix()%(r-1);
  {char fn[300];sprintf(fn,"%s_jumps.txt",pre);FILE*f=fopen(fn,"w");for(int j=0;j<256;j++)fprintf(f,"%llu\n",sj[j]);fclose(f);}
  F=malloc((r+1)*4);par=malloc((r+1)*4);col=malloc(r+1);trv=malloc(r+1);
  // canonical flags & count
  u64 N=0;for(u64 k=1;k<r;k++)if(canon(k)==k)N++;
  stk=malloc((N+1)*4);
  printf("{\"kind\":\"setup\",\"r\":%llu,\"p\":%llu,\"N\":%llu,\"N_over_r\":%.5f,\"t_enum\":%.2f,\"rss_enum_mb\":%ld}\n",r,p,N,(double)N/r,t_enum,rss_enum);fflush(stdout);
  const u64 C=0x9E3779B97F4A7C15ULL;
  int Js[3]={16,64,256},DBs[3]={6,8,10};
  for(int ji=0;ji<3;ji++){int J=Js[ji];int LOGJ=0;while((1<<LOGJ)<J)LOGJ++;
    double t1=now();u64 nterm=0,nself=0;
    for(u64 k=1;k<r;k++){F[k]=-2;}
    for(u64 k=1;k<r;k++){if(canon(k)!=k)continue;u64 j=(ukey(k)*C)>>(64-LOGJ);u64 t=k+sj[j];if(t>=r)t-=r;if(t==0){F[k]=-1;nterm++;}else{F[k]=(int32_t)canon(t);if((u64)F[k]==k)nself++;}}
    double t_f=now()-t1;
    for(int di=0;di<3;di++){int DB=DBs[di];u64 mask=(1ULL<<DB)-1;double t2=now();
      memset(col,0,r+1);memset(trv,0,r+1);
      u64 ncyc=0,ndpfree=0,Ndp=0,trapped=0,cycnodes=0,cyc2=0,cyc3=0,maxcyc=0,dpfree_nodes=0;int32_t d0=-1;
      u64 cap=1<<20;u32*red=malloc(cap*4);u64 nred=0;
      for(u64 k=1;k<r;k++){if(canon(k)!=k)continue;if((ukey(k)&mask)==0){Ndp++;if(d0<0)d0=(int32_t)k;}}
      for(u64 k=1;k<r;k++){ if(col[k]||canon(k)!=k)continue;
        int32_t n=(int32_t)k;u64 sp=0;
        while(n>=0&&col[n]==0){col[n]=1;stk[sp++]=n;n=F[n];}
        unsigned char nxt=0;u64 q=sp;
        if(n<0){nxt=0;}
        else if(col[n]==1){ q=sp;while(stk[q-1]!=(u32)n)q--;q--;   // stk[q]==n
          u64 len=sp-q;int hasdp=0;for(u64 i=q;i<sp;i++)if((ukey(stk[i])&mask)==0){hasdp=1;break;}
          ncyc++;cycnodes+=len;if(len==2)cyc2++;if(len==3)cyc3++;if(len>maxcyc)maxcyc=len;
          if(!hasdp){ndpfree++;dpfree_nodes+=len;if(nred==cap){cap*=2;red=realloc(red,cap*4);}red[nred++]=stk[q];}
          for(u64 i=q;i<sp;i++){col[stk[i]]=2;trv[stk[i]]=!hasdp;}
          nxt=!hasdp;sp=q;}
        else{nxt=trv[n];}
        for(i64 i=(i64)sp-1;i>=0;i--){unsigned char v=(!((ukey(stk[i])&mask)==0))&&nxt;trv[stk[i]]=v;col[stk[i]]=2;nxt=v;}
      }
      for(u64 k=1;k<r;k++)if(trv[k])trapped++;
      // giant component before
      for(u64 k=1;k<r;k++)par[k]=-1;
      for(u64 k=1;k<r;k++){if(canon(k)!=k||F[k]<0)continue;uni((int32_t)k,F[k]);}
      u64 big=0,ncomp=0;for(u64 k=1;k<r;k++)if(canon(k)==k&&par[k]<0){ncomp++;if((u64)(-par[k])>big)big=-par[k];}
      // redirect one node per DP-free cycle to d0 (a DP node)
      int32_t*saved=malloc((nred+1)*4);for(u64 i=0;i<nred;i++){saved[i]=F[red[i]];F[red[i]]=d0;}
      for(u64 k=1;k<r;k++)par[k]=-1;
      for(u64 k=1;k<r;k++){if(canon(k)!=k||F[k]<0)continue;uni((int32_t)k,F[k]);}
      u64 big2=0,ncomp2=0;for(u64 k=1;k<r;k++)if(canon(k)==k&&par[k]<0){ncomp2++;if((u64)(-par[k])>big2)big2=-par[k];}
      // recount DP-free cycles after redirect
      memset(col,0,r+1);u64 ndpfree2=0;
      for(u64 k=1;k<r;k++){ if(col[k]||canon(k)!=k)continue;int32_t n=(int32_t)k;u64 sp=0;while(n>=0&&col[n]==0){col[n]=1;stk[sp++]=n;n=F[n];}
        if(n>=0&&col[n]==1){u64 q=sp;while(stk[q-1]!=(u32)n)q--;q--;int hasdp=0;for(u64 i=q;i<sp;i++)if((ukey(stk[i])&mask)==0){hasdp=1;break;}if(!hasdp)ndpfree2++;}
        for(u64 i=0;i<sp;i++)col[stk[i]]=2;}
      for(u64 i=0;i<nred;i++)F[red[i]]=saved[i];
      double t_a=now()-t2;
      printf("{\"kind\":\"cell\",\"J\":%d,\"DB\":%d,\"N\":%llu,\"nterm\":%llu,\"nself\":%llu,\"Ndp\":%llu,\"ncyc\":%llu,\"cyc2\":%llu,\"cyc3\":%llu,\"maxcyc\":%llu,\"cycnodes\":%llu,\"ndpfree\":%llu,\"dpfree_nodes\":%llu,\"trapped\":%llu,\"ncomp\":%llu,\"giant\":%llu,\"ncomp_after\":%llu,\"giant_after\":%llu,\"ndpfree_after\":%llu,\"t_f\":%.2f,\"t_analyse\":%.2f,\"rss_mb\":%ld}\n",J,DB,N,nterm,nself,Ndp,ncyc,cyc2,cyc3,maxcyc,cycnodes,ndpfree,dpfree_nodes,trapped,ncomp,big,ncomp2,big2,ndpfree2,t_f,t_a,rss_mb());fflush(stdout);
      // trap key file: x^3 of the redirected node for each DP-free cycle
      {char fn[300];sprintf(fn,"%s_trap_J%d_DB%d.txt",pre,J,DB);FILE*f=fopen(fn,"w");for(u64 i=0;i<nred;i++)fprintf(f,"%llu\n",ukey(red[i]));fclose(f);}
      free(red);free(saved);
    }
  }
  return 0;}
