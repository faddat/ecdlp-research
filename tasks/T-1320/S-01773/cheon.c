// T-1320: strictly blind real-EC Cheon two-stage solver on j=0 curves y^2=x^3+b over F_p, group <P> of prime order r.
// solve() receives only public data (p,b,r,P,d,Q1=[n]P,Qd=[n^d]P); n is used only by the harness.
// Build: gcc -O2 -o cheon cheon.c ; run: ./cheon curves_line trials seed  (see run_all.sh)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64; typedef long long i64; typedef unsigned __int128 u128;
static u64 p,B,r; static u64 adds;
typedef struct{u64 x,y;int inf;} pt;
static inline u64 mulp(u64 a,u64 c){return (u64)((u128)a*c%p);}
static inline u64 mulr(u64 a,u64 c){return (u64)((u128)a*c%r);}
static u64 powr(u64 a,u64 e){u64 x=1;a%=r;while(e){if(e&1)x=mulr(x,a);a=mulr(a,a);e>>=1;}return x;}
static u64 invmod(u64 a,u64 m){i64 t=0,nt=1;i64 rr=(i64)m,nr=(i64)(a%m);while(nr){i64 q=rr/nr;i64 tmp=t-q*nt;t=nt;nt=tmp;tmp=rr-q*nr;rr=nr;nr=tmp;}if(t<0)t+=m;return (u64)t;}
static pt INF={0,0,1};
static pt padd(pt A,pt C){
  if(A.inf)return C; if(C.inf)return A;
  u64 l;
  if(A.x==C.x){ if((A.y+C.y)%p==0)return INF; l=mulp(mulp(3,mulp(A.x,A.x)),invmod(mulp(2,A.y),p)); }
  else { u64 dy=(C.y+p-A.y)%p, dx=(C.x+p-A.x)%p; l=mulp(dy,invmod(dx,p)); }
  adds++;
  u64 x3=(mulp(l,l)+2*p-A.x-C.x)%p; u64 y3=(mulp(l,(A.x+p-x3)%p)+p-A.y)%p;
  pt R={x3,y3,0}; return R;
}
static pt pmul(u64 k,pt P){pt R=INF;while(k){if(k&1)R=padd(R,P);P=padd(P,P);k>>=1;}return R;}
typedef struct{int w,nw;pt*t;} ftab;   // fixed-base table
static ftab ftab_build(pt base,int w){
  ftab T;T.w=w;int bits=0;{u64 x=r;while(x){bits++;x>>=1;}}T.nw=(bits+w-1)/w;
  int W=1<<w;T.t=(pt*)calloc((size_t)T.nw*W,sizeof(pt));pt b=base;
  for(int i=0;i<T.nw;i++){
    T.t[(size_t)i*W]=INF;T.t[(size_t)i*W+1]=b;
    for(int v=2;v<W;v++)T.t[(size_t)i*W+v]=padd(T.t[(size_t)i*W+v-1],b);
    b=padd(T.t[(size_t)i*W+W-1],b);
  }
  return T;
}
static pt feval(ftab*T,u64 s){pt R=INF;int W=1<<T->w;for(int i=0;i<T->nw;i++){int dgt=(int)(s&(W-1));s>>=T->w;if(dgt)R=padd(R,T->t[(size_t)i*W+dgt]);}return R;}
// hash: key (x,y) -> index
typedef struct{u64*kx,*ky;i64*val;u64 mask;} htab;
static htab h_new(u64 n){u64 sz=1;while(sz<2*n+2)sz<<=1;htab h;h.mask=sz-1;h.kx=(u64*)malloc(sz*8);h.ky=(u64*)malloc(sz*8);h.val=(i64*)malloc(sz*8);for(u64 i=0;i<sz;i++)h.val[i]=-1;return h;}
static void h_put(htab*h,pt q,i64 v){u64 i=(q.x*0x9E3779B97F4A7C15ULL>>7)&h->mask;while(h->val[i]>=0){if(h->kx[i]==q.x&&h->ky[i]==q.y)return;i=(i+1)&h->mask;}h->kx[i]=q.x;h->ky[i]=q.y;h->val[i]=v;}
static i64 h_get(htab*h,pt q){u64 i=(q.x*0x9E3779B97F4A7C15ULL>>7)&h->mask;while(h->val[i]>=0){if(h->kx[i]==q.x&&h->ky[i]==q.y)return h->val[i];i=(i+1)&h->mask;}return -1;}
static void h_free(htab*h){free(h->kx);free(h->ky);free(h->val);}
static u64 eta_prim(void){ // primitive root mod r from public r
  u64 n=r-1;u64 f[16];int nf=0;for(u64 q=2;q*q<=n;q+=(q==2?1:2)){if(n%q==0){f[nf++]=q;while(n%q==0)n/=q;}}if(n>1)f[nf++]=n;
  for(u64 g=2;;g++){int ok=1;for(int i=0;i<nf;i++)if(powr(g,(r-1)/f[i])==1){ok=0;break;}if(ok)return g;}
}
typedef struct{u64 n;u64 add_total,add_stage1,add_stage2,add_build,add_check;u64 mem;int ok;int w;} result;
// ---- blind solver: only public inputs ----
static result solve(pt P,u64 d,pt Q1,pt Qd,int w1){
  result res;memset(&res,0,sizeof res);adds=0;
  u64 eta=eta_prim(),e=(r-1)/d;
  u64 m=(u64)ceil(sqrt((double)e));if(m*m<e)m++;
  u64 a0=adds;
  ftab TP=ftab_build(P,w1),TD=ftab_build(Qd,w1);res.add_build=adds-a0;
  u64 etad=powr(eta,d); // eta^d
  // stage 1: baby [eta^{d j}]P, giant [eta^{-d m i}]Qd
  u64 s1=adds;htab H=h_new(m);u64 s=1;
  for(u64 j=0;j<m;j++){pt q=feval(&TP,s);h_put(&H,q,(i64)j);s=mulr(s,etad);}
  u64 cinv=invmod(powr(etad,m),r),si=1;i64 hit=-1;u64 k0=0;
  for(u64 i=0;i<m;i++){pt q=feval(&TD,si);i64 j=h_get(&H,q);if(j>=0){k0=((u128)i*m+(u64)j)%e;hit=1;break;}si=mulr(si,cinv);}
  h_free(&H);free(TP.t);free(TD.t);
  res.add_stage1=adds-s1;
  if(hit<0){res.ok=0;return res;}
  // stage 2: Q1' = [eta^{-k0}]Q1 = [eta^{e k1}]P, BSGS in orbit of g=eta^e (order d)
  u64 s2=adds;u64 g=powr(eta,e);u64 m2=(u64)ceil(sqrt((double)d));if(m2*m2<d)m2++;
  pt Q1p=pmul(invmod(powr(eta,k0),r),Q1);
  ftab TP2=ftab_build(P,4),TQ=ftab_build(Q1p,4);
  htab H2=h_new(m2);s=1;for(u64 j=0;j<m2;j++){pt q=feval(&TP2,s);h_put(&H2,q,(i64)j);s=mulr(s,g);}
  u64 gm_inv=invmod(powr(g,m2),r);si=1;u64 k1=0;int hit2=0;
  for(u64 i=0;i<m2;i++){pt q=feval(&TQ,si);i64 j=h_get(&H2,q);if(j>=0){k1=((u128)i*m2+(u64)j)%d;hit2=1;break;}si=mulr(si,gm_inv);}
  h_free(&H2);free(TQ.t);
  res.add_stage2=adds-s2;
  if(!hit2){free(TP2.t);res.ok=0;return res;}
  u64 n=powr(eta,(k0+(u128)e*k1)%(r-1));
  // check against the inputs: [n]P == Q1
  u64 c0=adds;pt chk=feval(&TP2,n);res.add_check=adds-c0;free(TP2.t);
  res.n=n;res.ok=(!chk.inf&&chk.x==Q1.x&&chk.y==Q1.y);res.add_total=adds;res.mem=m+m2;res.w=w1;return res;
}
static u64 rng_s;
static u64 rnd(void){rng_s^=rng_s<<13;rng_s^=rng_s>>7;rng_s^=rng_s<<17;return rng_s;}
int main(int argc,char**argv){
  if(argc<10){fprintf(stderr,"usage: p b r Px Py d trials seed w\n");return 1;}
  p=strtoull(argv[1],0,10);B=strtoull(argv[2],0,10);r=strtoull(argv[3],0,10);
  pt P={strtoull(argv[4],0,10),strtoull(argv[5],0,10),0};u64 d=strtoull(argv[6],0,10);int trials=atoi(argv[7]);
  rng_s=strtoull(argv[8],0,10)*0x9E3779B97F4A7C15ULL+1;int w=atoi(argv[9]);
  for(int t=0;t<trials;t++){
    u64 n=1+rnd()%(r-1);pt Q1=pmul(n,P);pt Qd=pmul(powr(n,d),P);   // harness only
    result R=solve(P,d,Q1,Qd,w);
    printf("{\"d\":%llu,\"trial\":%d,\"n\":%llu,\"found\":%llu,\"ok\":%d,\"adds\":%llu,\"adds_stage1\":%llu,\"adds_stage2\":%llu,\"adds_build\":%llu,\"adds_check\":%llu,\"mem\":%llu,\"w\":%d}\n",
      d,t,n,R.n,(R.ok&&R.n==n)?1:0,R.add_total,R.add_stage1,R.add_stage2,R.add_build,R.add_check,R.mem,w);
  }
  return 0;
}
