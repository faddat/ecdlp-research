// T-1436: shared-DP-table multi-target Pollard rho, theta sweep. Fresh code (Montgomery arithmetic, batch-affine, 128 lockstep walkers).
// usage: mt2 p a b r Px Py T ninst seed dpbits
// Sources 0..T: 0 = P (k_0 = 0), i = target Q_i = [k_i]P. Trail from source s with random a: point = [a]P + Q_s. Relations via weighted DSU.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef long long i64;
static u64 p,A_,r,pinv,R2,ONE;
static inline u64 mm(u64 a,u64 b){u128 t=(u128)a*b;u64 m=(u64)t*pinv;u128 u=(t+(u128)m*p)>>64;u64 v=(u64)u;return v>=p?v-p:v;}
static inline u64 ad(u64 a,u64 b){u64 c=a+b;return c>=p?c-p:c;}
static inline u64 sb(u64 a,u64 b){return a>=b?a-b:a+p-b;}
static u64 tomont(u64 a){return mm(a%p,R2);}
static u64 inv_plain(u64 a,u64 m){i64 t=0,nt=1;i64 rr=(i64)m,nr=(i64)(a%m);while(nr){i64 q=rr/nr;i64 tmp=t-q*nt;t=nt;nt=tmp;tmp=rr-q*nr;rr=nr;nr=tmp;}if(t<0)t+=m;return (u64)t;}
static u64 minv(u64 a){return tomont(inv_plain(mm(a,1),p));}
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
static u64 sm_s;
static u64 splitmix(void){u64 z=(sm_s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static u64 rnd(void){rng_s^=rng_s<<13;rng_s^=rng_s>>7;rng_s^=rng_s<<17;return rng_s;}
#define W 128
#define NJ 32
#define MAXT 256
static pt comb[6][256];
static int par[MAXT+1],sg[MAXT+1];static u64 cc[MAXT+1];
static int find(int i,int*s,u64*c){ if(par[i]==i){*s=1;*c=0;return i;} int ps;u64 pc;int ro=find(par[i],&ps,&pc);
  *s=sg[i]*ps; u64 t= sg[i]>0? (cc[i]+pc)%r : (cc[i]+r-pc)%r; *c=t; par[i]=ro;sg[i]=*s;cc[i]=t;return ro;}
typedef struct{u64 x,a;unsigned src;unsigned fl;} ent;
static pt jp[NJ];static u64 js[NJ];
static inline unsigned hj(u64 x){return (unsigned)((x*0x9E3779B97F4A7C15ULL)>>59);}
int main(int argc,char**argv){
  p=strtoull(argv[1],0,10);u64 a_=strtoull(argv[2],0,10);r=strtoull(argv[4],0,10);
  pt Pm;u64 Px=strtoull(argv[5],0,10),Py=strtoull(argv[6],0,10);int T=atoi(argv[7]),ninst=atoi(argv[8]);u64 seedarg=strtoull(argv[9],0,10);rng_s=strtoull(argv[9],0,10)*0x9E3779B97F4A7C15ULL+12345;int dpb=atoi(argv[10]);
  for(int i=0;i<20;i++)rnd();
  u64 pi=1;for(int i=0;i<6;i++)pi*=2-p*pi;pinv=-pi;u128 R1=((u128)1<<64)%p;ONE=(u64)R1;R2=(u64)(((u128)R1*R1)%p);
  A_=tomont(a_);Pm.x=tomont(Px);Pm.y=tomont(Py);Pm.inf=0;u64 dpm=(1ULL<<dpb)-1;u64 cap=40ULL<<dpb;
  {pt base=Pm;for(int i=0;i<6;i++){comb[i][0]=INF;for(int d=1;d<256;d++)comb[i][d]=padd(comb[i][d-1],base);for(int k=0;k<8;k++)base=padd(base,base);}}
  for(int j=0;j<NJ;j++){js[j]=1+rnd()%(r-1);jp[j]=pmul(js[j],Pm);}
  size_t tcap=(size_t)1<<(dpb>=6?21:(21+6-dpb));ent*tab=malloc(tcap*sizeof(ent));
  for(int inst=0;inst<ninst;inst++){
    u64 ks[MAXT];pt Q[MAXT+1];Q[0]=INF;sm_s=(seedarg*0x9E3779B97F4A7C15ULL)^((u64)(inst+1)*0xD1B54A32D192ED03ULL);
    for(int i=0;i<T;i++){ks[i]=1+splitmix()%(r-1);Q[i+1]=pmul(ks[i],Pm);}
    for(int i=0;i<=T;i++){par[i]=i;sg[i]=1;cc[i]=0;}
    int comps=T+1;memset(tab,0,tcap*sizeof(ent));
    pt X[W];u64 Aa[W];unsigned src[W];u64 len[W];u64 sc=0,adds=0,seedadds=0,trails=0,dps=0,colls=0,useful=0,aborted=0;
    #define SEED(i) { int s_=(int)(sc++%(T+1)); for(;;){ u64 a=rnd()%r; pt R=INF;for(int q=0;q<6;q++){int d=(a>>(8*q))&255;if(d){R=padd(R,comb[q][d]);seedadds++;}} if(s_){R=padd(R,Q[s_]);seedadds++;} if(R.inf)continue; X[i]=R;Aa[i]=a;src[i]=s_;len[i]=0;trails++;break;} }
    for(int i=0;i<W;i++)SEED(i);
    u64 num[W],prefix[W+1];unsigned j[W];int need[W];
    while(comps>1){
      prefix[0]=ONE;
      for(int i=0;i<W;i++){j[i]=hj(X[i].x);u64 dx=sb(jp[j[i]].x,X[i].x);if(dx==0){need[i]=0;num[i]=ONE;}else{need[i]=1;num[i]=dx;}prefix[i+1]=mm(prefix[i],num[i]);}
      u64 invall=minv(prefix[W]);
      for(int i=W-1;i>=0;i--){
        u64 invdx=mm(invall,prefix[i]);invall=mm(invall,num[i]);
        if(!need[i]){ // x equal to jump point: rare; restart trail (counted as abort)
          aborted++;SEED(i);continue;}
        u64 l=mm(sb(jp[j[i]].y,X[i].y),invdx);u64 x3=sb(sb(mm(l,l),X[i].x),jp[j[i]].x);u64 y3=sb(mm(l,sb(X[i].x,x3)),X[i].y);
        X[i].x=x3;X[i].y=y3;Aa[i]+=js[j[i]];if(Aa[i]>=r)Aa[i]-=r;len[i]++;
        if((x3&dpm)==0){
          dps++;size_t h=(x3*0x9E3779B97F4A7C15ULL>>20)&(tcap-1);int hit=0;
          while(tab[h].x){if(tab[h].x==x3){hit=1;break;}h=(h+1)&(tcap-1);}
          if(hit){ colls++;
            int sgn=((y3&1)==tab[h].fl)?1:-1; // y equal -> same point; else negated
            u64 d= sgn>0? (tab[h].a+r-Aa[i])%r : (2*r-tab[h].a-Aa[i])%r;
            int u=src[i],v=tab[h].src;int su,sv;u64 cu,cv;int ru=find(u,&su,&cu),rv=find(v,&sv,&cv);
            if(ru!=rv){int s2=su*sgn*sv;u64 t=(d+(sgn>0?cv:r-cv))%r;t=(t+r-cu)%r;if(su<0)t=(r-t)%r;par[ru]=rv;sg[ru]=s2;cc[ru]=t;comps--;useful++;}
          } else { if(dps>tcap*6/10){fprintf(stderr,"table full\n");return 3;} tab[h].x=x3;tab[h].a=Aa[i];tab[h].src=src[i];tab[h].fl=(unsigned)(y3&1); }
          SEED(i);
        } else if(len[i]>cap){aborted++;SEED(i);}
      }
      adds+=W;
    }
    u64 dig=0;const u64 MM=(1ULL<<61)-1;int s0;u64 c0;find(0,&s0,&c0);u64 K=(s0>0)?(r-c0)%r:c0;int ok=1;
    for(int i=1;i<=T;i++){int s;u64 c;find(i,&s,&c);u64 k=(s>0)?(K+c)%r:(c+r-K)%r;dig=(u64)(((u128)dig+(u128)(k%MM)*(u64)i)%MM);if(k!=ks[i-1])ok=0;else{pt chk=pmul(k,Pm);if(chk.x!=Q[i].x||chk.y!=Q[i].y)ok=0;}}
    printf("{\"adds\":%llu,\"seed\":%llu,\"trails\":%llu,\"dps\":%llu,\"colls\":%llu,\"useful\":%llu,\"aborted\":%llu,\"ok\":%d,\"dig\":%llu}\n",adds,seedadds,trails,dps,colls,useful,aborted,ok,dig);fflush(stdout);
  }
  return 0;
}
