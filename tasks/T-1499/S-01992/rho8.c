// T-1498: parallel DP rho on a g x g mesh (p = g*g cells, one walker per cell, one addition per cell per step); every DP is routed
// to its hashed collector cell over unit-bandwidth directed edges (XY routing, FIFO queue per directed edge, one hop per step).
// Control: free instantaneous communication, evaluated on the same run (collision detected when the second DP is generated).
// usage: rho8 p a b r Px Py trials seed g dpbits cap   -> JSON line per solve
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef long long i64;
static u64 p,A_,B_,r,pinv,R2,ONE;
static inline u64 mm(u64 a,u64 b){u128 t=(u128)a*b;u64 m=(u64)t*pinv;u128 u=(t+(u128)m*p)>>64;u64 v=(u64)u;return v>=p?v-p:v;}
static inline u64 ad(u64 a,u64 b){u64 c=a+b;return c>=p?c-p:c;}
static inline u64 sb(u64 a,u64 b){return a>=b?a-b:a+p-b;}
static u64 tomont(u64 a){return mm(a%p,R2);}
static u64 inv_plain(u64 a,u64 m){i64 t=0,nt=1;i64 rr=(i64)m,nr=(i64)(a%m);while(nr){i64 q=rr/nr;i64 tmp=t-q*nt;t=nt;nt=tmp;tmp=rr-q*nr;rr=nr;nr=tmp;}if(t<0)t+=m;return (u64)t;}
static u64 minv(u64 a){return tomont(inv_plain(mm(a,1),p));}
static u64 mulr(u64 a,u64 c){return (u64)((u128)a*c%r);}
typedef struct{u64 x,y;int inf;} pt;
static pt INF={0,0,1};
static pt padd(pt A,pt C){
  if(A.inf)return C; if(C.inf)return A;
  u64 l;
  if(A.x==C.x){ if(ad(A.y,C.y)==0)return INF; u64 x2=mm(A.x,A.x);u64 n=ad(ad(ad(x2,x2),x2),A_); l=mm(n,minv(ad(A.y,A.y))); }
  else l=mm(sb(C.y,A.y),minv(sb(C.x,A.x)));
  u64 x3=sb(sb(mm(l,l),A.x),C.x); u64 y3=sb(mm(l,sb(A.x,x3)),A.y);
  pt R={x3,y3,0};return R;
}
static pt pmul(u64 k,pt P){pt R=INF;while(k){if(k&1)R=padd(R,P);P=padd(P,P);k>>=1;}return R;}

static u64 rng_s;
static u64 rnd(void){rng_s^=rng_s<<13;rng_s^=rng_s>>7;rng_s^=rng_s<<17;return rng_s;}
#define TS 32
static pt M[TS];static u64 Ma[TS],Mb[TS];
static inline unsigned hidx(u64 x){return (unsigned)((x*0x9E3779B97F4A7C15ULL)>>59);}
static pt combP[6][256],combQ[6][256];
static void build_comb(pt (*cb)[256],pt base){pt bs=base;for(int i=0;i<6;i++){cb[i][0]=INF;for(int d=1;d<256;d++)cb[i][d]=padd(cb[i][d-1],bs);for(int k=0;k<8;k++)bs=padd(bs,bs);}}
static pt comb_mul(pt (*cb)[256],u64 a){pt R=INF;for(int i=0;i<6;i++){int d=(a>>(8*i))&255;if(d)R=padd(R,cb[i][d]);}return R;}
static u64 sm_s;static u64 splitmix(void){u64 z=(sm_s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline u64 canon_y(u64 y,int*flip){u64 ny=y?p-y:0;if(ny<y){*flip=1;return ny;}*flip=0;return y;}

typedef struct{u64 x,y,a,b;int dst;int next;int hops;}msg;
typedef struct{u64 x,y,a,b;int used;}ent;
static ent *ftab,*ctab; static u64 tmask;
// returns 1 if inserted new, 2 if matched (fills a,b of earlier)
static int tab_put(ent*t,u64 x,u64 y,u64 a,u64 b,u64*oa,u64*ob){
  u64 h=(x*0x9E3779B97F4A7C15ULL>>30)&tmask;
  while(t[h].used){if(t[h].x==x&&t[h].y==y){*oa=t[h].a;*ob=t[h].b;return 2;}h=(h+1)&tmask;}
  t[h].x=x;t[h].y=y;t[h].a=a;t[h].b=b;t[h].used=1;return 1;
}
int main(int argc,char**argv){
  if(argc<12){fprintf(stderr,"usage\n");return 1;}
  p=strtoull(argv[1],0,10);u64 a_=strtoull(argv[2],0,10);r=strtoull(argv[4],0,10);
  u64 Px=strtoull(argv[5],0,10),Py=strtoull(argv[6],0,10);int trials=atoi(argv[7]);u64 seed=strtoull(argv[8],0,10);
  int g=atoi(argv[9]);int dpbits=atoi(argv[10]);double capf=atof(argv[11]);int Wn=g*g;
  u64 pi=1;for(int i=0;i<6;i++)pi*=2-p*pi;pinv=-pi;u128 R1=((u128)1<<64)%p;ONE=(u64)R1;R2=(u64)(((u128)R1*R1)%p);
  A_=tomont(a_);pt P={tomont(Px),tomont(Py),0};u64 dpm=(1ULL<<dpbits)-1;
  build_comb(combP,P);
  u64 tsz=1<<22;tmask=tsz-1;ftab=calloc(tsz,sizeof(ent));ctab=calloc(tsz,sizeof(ent));
  double sq=sqrt((double)r);
  int E=Wn*4; int *qh=malloc(E*sizeof(int)),*qt=malloc(E*sizeof(int)),*ql=malloc(E*sizeof(int));
  size_t mcap=1<<20;msg*ms=malloc(mcap*sizeof(msg));int*fl=malloc((1<<20)*sizeof(int));size_t flcap=1<<20,nfl=0;
  pt*X=malloc(Wn*sizeof(pt));u64*Aa=malloc(Wn*8),*Bs=malloc(Wn*8),*steps=malloc(Wn*8),*num=malloc(Wn*8),*prefix=malloc((Wn+1)*8);
  unsigned*j=malloc(Wn*sizeof(unsigned));int*need=malloc(Wn*sizeof(int));
  int*moved=malloc(Wn*4*sizeof(int)),*movedfrom=malloc(Wn*4*sizeof(int));
  for(int t=0;t<trials;t++){
    sm_s=seed*0xD1B54A32D192ED03ULL^((u64)(t+1)*0x9E3779B97F4A7C15ULL);   // instance stream (n and jump table): identical for every p and dpbits
    u64 n=1+splitmix()%(r-1);pt Q=pmul(n,P);build_comb(combQ,Q);
    for(int jj=0;jj<TS;jj++){Ma[jj]=1+splitmix()%(r-1);Mb[jj]=1+splitmix()%(r-1);M[jj]=padd(pmul(Ma[jj],P),pmul(Mb[jj],Q));}
    rng_s=(seed*7919ULL+(u64)(t+1)*104729ULL+(u64)Wn*31ULL)*0x9E3779B97F4A7C15ULL+12345;for(int i=0;i<10;i++)rnd();
    memset(ftab,0,tsz*sizeof(ent));memset(ctab,0,tsz*sizeof(ent));
    for(int e=0;e<E;e++){qh[e]=qt[e]=-1;ql[e]=0;}
    size_t nm=0;nfl=0;u64 hopsTot=0,nmsg=0,delivered=0,uselessM=0,uselessF=0;int maxq=0;
    u64 T=0,Tfree=0;int solved=0,freeDone=0;u64 nfound=0;u64 maxlen=20ULL<<dpbits;
    struct timespec t0,t1;clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t0);
    #define RESTART(i) { Aa[i]=1+rnd()%(r-1);Bs[i]=1+rnd()%(r-1);X[i]=padd(comb_mul(combP,Aa[i]),comb_mul(combQ,Bs[i]));steps[i]=0; }
    for(int i=0;i<Wn;i++)RESTART(i);
    int Lsh=59;
    u64 capT=(u64)(capf*sq/Wn)+64;
    while(!solved&&T<capT){
      T++;
      prefix[0]=ONE;
      for(int i=0;i<Wn;i++){j[i]=hidx(X[i].x);u64 dx=sb(M[j[i]].x,X[i].x);if(dx==0||X[i].inf){need[i]=0;num[i]=ONE;}else{need[i]=1;num[i]=dx;}prefix[i+1]=mm(prefix[i],num[i]);}
      u64 invall=minv(prefix[Wn]);
      for(int i=Wn-1;i>=0;i--){
        u64 invdx=mm(invall,prefix[i]);invall=mm(invall,num[i]);
        if(!need[i]){RESTART(i);continue;}
        u64 l=mm(sb(M[j[i]].y,X[i].y),invdx);u64 x3=sb(sb(mm(l,l),X[i].x),M[j[i]].x);u64 y3=sb(mm(l,sb(X[i].x,x3)),X[i].y);
        u64 a3=Aa[i]+Ma[j[i]];if(a3>=r)a3-=r;u64 b3=Bs[i]+Mb[j[i]];if(b3>=r)b3-=r;
        X[i].x=x3;X[i].y=y3;Aa[i]=a3;Bs[i]=b3;steps[i]++;
        if((x3&dpm)==0){
          nmsg++;
          // free-communication control: collision found at generation
          u64 oa,ob;
          if(!freeDone){
            int rr=tab_put(ftab,x3,y3,a3,b3,&oa,&ob);
            if(rr==2){u64 da=(oa+r-a3)%r,db=(b3+r-ob)%r;
              if(db!=0){u64 cand=mulr(da,inv_plain(db,r));pt chk=pmul(cand,P);if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){freeDone=1;Tfree=T;}else uselessF++;}else uselessF++;}
          }
          int dst=(int)(((x3*0xD6E8FEB86659FD93ULL)>>33)%(u64)Wn);
          int id; if(nfl>0)id=fl[--nfl]; else {if(nm>=mcap){mcap*=2;ms=realloc(ms,mcap*sizeof(msg));if(!ms){fprintf(stderr,"oom\n");return 2;}} id=(int)nm++;}
          msg*mm_=&ms[id];mm_->x=x3;mm_->y=y3;mm_->a=a3;mm_->b=b3;mm_->dst=dst;mm_->hops=0;mm_->next=-1;
          if(dst==i){ // delivered locally, no hop
            delivered++;
            int rr=tab_put(ctab,x3,y3,a3,b3,&oa,&ob);
            if(rr==2){u64 da=(oa+r-a3)%r,db=(b3+r-ob)%r;
              if(db!=0){u64 cand=mulr(da,inv_plain(db,r));pt chk=pmul(cand,P);if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){solved=1;nfound=cand;}else uselessM++;}else uselessM++;}
            if(nfl>=flcap){flcap*=2;fl=realloc(fl,flcap*sizeof(int));}fl[nfl++]=id;
          } else {
            int cr=i/g,cc=i%g,dr=dst/g,dc=dst%g,dir;
            if(dc>cc)dir=0;else if(dc<cc)dir=1;else if(dr>cr)dir=2;else dir=3;
            int e=i*4+dir;ms[id].next=-1;if(qt[e]<0){qh[e]=qt[e]=id;}else{ms[qt[e]].next=id;qt[e]=id;}ql[e]++;if(ql[e]>maxq)maxq=ql[e];
          }
          RESTART(i);
        } else if(steps[i]>maxlen){RESTART(i);}
      }
      if(solved)break;
      // one mesh hop per directed edge
      int nmv=0;
      for(int e=0;e<E;e++){if(qh[e]>=0){int id=qh[e];qh[e]=ms[id].next;if(qh[e]<0)qt[e]=-1;ql[e]--;moved[nmv]=id;movedfrom[nmv]=e;nmv++;}}
      for(int k=0;k<nmv;k++){
        int id=moved[k],e=movedfrom[k];int cell=e>>2,dir=e&3;int cr=cell/g,cc=cell%g;
        if(dir==0)cc++;else if(dir==1)cc--;else if(dir==2)cr++;else cr--;
        int ncell=cr*g+cc;ms[id].hops++;hopsTot++;
        if(ncell==ms[id].dst){
          delivered++;u64 oa,ob;
          int rr=tab_put(ctab,ms[id].x,ms[id].y,ms[id].a,ms[id].b,&oa,&ob);
          if(rr==2){u64 da=(oa+r-ms[id].a)%r,db=(ms[id].b+r-ob)%r;
            if(db!=0){u64 cand=mulr(da,inv_plain(db,r));pt chk=pmul(cand,P);if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){solved=1;nfound=cand;}else uselessM++;}else uselessM++;}
          if(nfl>=flcap){flcap*=2;fl=realloc(fl,flcap*sizeof(int));}fl[nfl++]=id;
        } else {
          int dr=ms[id].dst/g,dc=ms[id].dst%g,nd;
          if(dc>cc)nd=0;else if(dc<cc)nd=1;else if(dr>cr)nd=2;else nd=3;
          int e2=ncell*4+nd;ms[id].next=-1;if(qt[e2]<0){qh[e2]=qt[e2]=id;}else{ms[qt[e2]].next=id;qt[e2]=id;}ql[e2]++;if(ql[e2]>maxq)maxq=ql[e2];
        }
      }
    }
    clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t1);double ns=(t1.tv_sec-t0.tv_sec)*1e9+(t1.tv_nsec-t0.tv_nsec);
    pt chk=pmul(nfound,P);int ok=solved&&!chk.inf&&nfound==n;
    int inflight=0;for(int e=0;e<E;e++)inflight+=ql[e];
    printf("{\"n\":%llu,\"found\":%llu,\"ok\":%d,\"T\":%llu,\"Tfree\":%llu,\"hops\":%llu,\"maxq\":%d,\"nmsg\":%llu,\"delivered\":%llu,\"inflight\":%d,\"useless_m\":%llu,\"useless_f\":%llu,\"ns\":%.0f}\n",n,nfound,ok,T,Tfree,hopsTot,maxq,nmsg,delivered,inflight,uselessM,uselessF,ns);fflush(stdout);
  }
  return 0;
}
