#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64; typedef __int128 u128;
static _Thread_local u64 Pmod,Rord;
static inline u64 mm(u64 a,u64 b){return (u64)((u128)a*b%Pmod);}
static inline u64 madd(u64 a,u64 b){u64 s=a+b; if(s>=Pmod)s-=Pmod; return s;}
static inline u64 msub(u64 a,u64 b){return a>=b?a-b:a+Pmod-b;}
static u64 minv(u64 a){ // Fermat, Pmod prime
  u64 e=Pmod-2,res=1,base=a;
  while(e){ if(e&1)res=mm(res,base); base=mm(base,base); e>>=1;} return res;}
typedef struct{u64 x,y;int inf;} Pt;
// Jacobian
typedef struct{u64 X,Y,Z;} Jac;
static Jac jdouble(Jac a){
  if(a.Z==0||a.Y==0) return (Jac){0,1,0};
  u64 XX=mm(a.X,a.X),YY=mm(a.Y,a.Y),YYYY=mm(YY,YY),ZZ=mm(a.Z,a.Z);
  u64 S=mm(2,mm(a.X,YY)); // 2*X*YY ; need 4*X*YY below via doubling S
  S=madd(S,S);
  u64 M=mm(3,XX); // a=0
  u64 T=msub(mm(M,M),madd(S,S));
  u64 Y3=msub(mm(M,msub(S,T)),mm(8,YYYY));
  u64 Z3=mm(madd(a.Y,a.Y),a.Z);
  (void)ZZ;
  return (Jac){T,Y3,Z3};
}
static Jac jadd(Jac a,Jac b){
  if(a.Z==0)return b; if(b.Z==0)return a;
  u64 Z1Z1=mm(a.Z,a.Z),Z2Z2=mm(b.Z,b.Z);
  u64 U1=mm(a.X,Z2Z2),U2=mm(b.X,Z1Z1);
  u64 S1=mm(a.Y,mm(b.Z,Z2Z2)),S2=mm(b.Y,mm(a.Z,Z1Z1));
  if(U1==U2){ if(S1!=S2) return (Jac){0,1,0}; return jdouble(a);}
  u64 H=msub(U2,U1),I=mm(madd(H,H),madd(H,H)),J=mm(H,I);
  u64 rr=mm(2,msub(S2,S1)),V=mm(U1,I);
  u64 X3=msub(msub(mm(rr,rr),J),madd(V,V));
  u64 Y3=msub(mm(rr,msub(V,X3)),mm(2,mm(S1,J)));
  u64 Z3=mm(msub(msub(mm(madd(a.Z,b.Z),madd(a.Z,b.Z)),Z1Z1),Z2Z2),H);
  return (Jac){X3,Y3,Z3};
}
static Pt j2a(Jac a){
  if(a.Z==0) return (Pt){0,0,1};
  u64 zi=minv(a.Z),zi2=mm(zi,zi),zi3=mm(zi2,zi);
  return (Pt){mm(a.X,zi2),mm(a.Y,zi3),0};
}
static Pt scalarmul(u64 k,Pt p){
  Jac r={0,1,0},base={p.x,p.y,1};
  while(k){ if(k&1)r=jadd(r,base); base=jdouble(base); k>>=1;}
  return j2a(r);
}
static Pt lincomb(u64 a,Pt P,u64 b,Pt Q){
  Jac r={0,1,0},bp={P.x,P.y,1},bq={Q.x,Q.y,1};
  // simple double-and-add both
  Jac rp={0,1,0},rq={0,1,0};
  u64 aa=a,bb=b;
  while(aa){ if(aa&1)rp=jadd(rp,bp); bp=jdouble(bp); aa>>=1;}
  while(bb){ if(bb&1)rq=jadd(rq,bq); bq=jdouble(bq); bb>>=1;}
  r=jadd(rp,rq); return j2a(r);
}
static inline Pt padd(Pt a,Pt b){
  if(a.inf)return b; if(b.inf)return a;
  if(a.x==b.x && madd(a.y,b.y)==0) return (Pt){0,0,1};
  u64 lam;
  if(a.x==b.x&&a.y==b.y) lam=mm(mm(3,mm(a.x,a.x)),minv(madd(a.y,a.y)));
  else lam=mm(msub(b.y,a.y),minv(msub(b.x,a.x)));
  u64 x3=msub(msub(mm(lam,lam),a.x),b.x);
  u64 y3=msub(mm(lam,msub(a.x,x3)),a.y);
  return (Pt){x3,y3,0};
}
// rng splitmix64
typedef struct{u64 s;} Rng;
static u64 rnd(Rng*g){u64 z=(g->s+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
static u64 rndmod(Rng*g,u64 m){return rnd(g)%m;}
static u64 modinv_r(u64 a){ // r prime <2^32, Fermat with 128
  u64 e=Rord-2,res=1,base=a%Rord;
  while(e){ if(e&1)res=(u64)((u128)res*base%Rord); base=(u64)((u128)base*base%Rord); e>>=1;} return res;}

#define LPAR 32
#define TSIZE (1<<17)
typedef struct{u64 x,a,b;int worker,used;} Slot;

typedef struct{
  int bits,P,D; u64 seed,n,Qx,Qy,additions,messages,remote,rounds,walks,fruitless;
  u64 wadd[8]; u64 shard[8]; int verified;
} Rec;

static Rec solve_one(int bits,u64 p,u64 r,Pt P,int Pw,int D,u64 seed){
  Pmod=p;Rord=r;
  Rng g={seed};
  u64 n=1+rndmod(&g,r-1);
  Pt Q=scalarmul(n,P);
  // partition points
  Pt part[LPAR]; u64 pu[LPAR],pv[LPAR];
  for(int i=0;i<LPAR;i++){pu[i]=rndmod(&g,r);pv[i]=rndmod(&g,r);part[i]=lincomb(pu[i],P,pv[i],Q);}
  Slot*tab=calloc(TSIZE,sizeof(Slot));
  Rec rec; memset(&rec,0,sizeof rec);
  rec.bits=bits;rec.P=Pw;rec.D=D;rec.seed=seed;rec.n=n;rec.Qx=Q.x;rec.Qy=Q.y;
  // workers
  Pt cur[8]; u64 ca[8],cb[8];
  for(int w=0;w<Pw;w++){ca[w]=rndmod(&g,r);cb[w]=rndmod(&g,r);cur[w]=lincomb(ca[w],P,cb[w],Q);rec.walks++;}
  int done=0; u64 steps=0;
  while(!done){
    rec.rounds++;
    for(int w=0;w<Pw&&!done;w++){
      int idx=cur[w].x%LPAR;
      cur[w]=padd(cur[w],part[idx]);
      ca[w]=(ca[w]+pu[idx])%r; cb[w]=(cb[w]+pv[idx])%r;
      rec.additions++; rec.wadd[w]++; steps++;
      if(cur[w].inf || cur[w].x%D==0){
        rec.messages++;
        int shard=(int)((cur[w].x*2654435761ULL>>32)%Pw);
        rec.shard[shard]++;
        if(shard!=w)rec.remote++;
        if(!cur[w].inf){
          u64 h=(cur[w].x*11400714819323198485ULL)>>(64-17);
          while(tab[h].used && tab[h].x!=cur[w].x) h=(h+1)&(TSIZE-1);
          if(tab[h].used){
            u64 a1=tab[h].a,b1=tab[h].b,a2=ca[w],b2=cb[w];
            u64 db=(b1+Rord-b2)%Rord;
            if(db==0){rec.fruitless++;}
            else{
              u64 nn=(u64)((u128)((a2+Rord-a1)%Rord)*modinv_r(db)%Rord);
              Pt chk=scalarmul(nn,P);
              if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){rec.verified=(nn==n);done=1;break;}
              else rec.fruitless++;
            }
          }else{
            tab[h].used=1;tab[h].x=cur[w].x;tab[h].a=ca[w];tab[h].b=cb[w];tab[h].worker=w;
          }
        }
        if(!done){ca[w]=rndmod(&g,r);cb[w]=rndmod(&g,r);cur[w]=lincomb(ca[w],P,cb[w],Q);rec.walks++;}
      }
      if(steps>20000000ULL){fprintf(stderr,"runaway bits=%d P=%d D=%d seed=%llu\n",bits,Pw,D,(unsigned long long)seed);exit(1);}
    }
  }
  free(tab);
  return rec;
}
int main(int argc,char**argv){
  // curves hardcoded from curves.json
  struct{int bits;u64 p,r,px,py;} curves[3]={
    {24,97078361ULL,16179727ULL,26494138ULL,41299130ULL},
    {28,924032201ULL,154005367ULL,496422436ULL,863522937ULL},
    {32,23148611021ULL,3858101837ULL,15993200238ULL,19887332165ULL}};
  int Ps[3]={2,4,8}; int Ds[3]={16,64,256};
  int per=40; if(argc>1)per=atoi(argv[1]);
  int total=3*3*3*per;
  Rec*recs=malloc(sizeof(Rec)*total);
  #pragma omp parallel for schedule(dynamic)
  for(int i=0;i<total;i++){
    int rep=i%per; int cell=i/per;
    int ci=cell/9, pi=(cell/3)%3, di=cell%3;
    u64 seed=0xEC0100000000ULL + (u64)cell*1000003ULL + rep*7919ULL + 12345;
    Pt P={curves[ci].px,curves[ci].py,0};
    recs[i]=solve_one(curves[ci].bits,curves[ci].p,curves[ci].r,P,Ps[pi],Ds[di],seed);
    if(!recs[i].verified){fprintf(stderr,"UNVERIFIED i=%d\n",i);exit(1);}
  }
  printf("[\n");
  for(int i=0;i<total;i++){
    Rec*r=&recs[i];
    printf("{\"bits\":%d,\"P\":%d,\"D\":%d,\"seed\":%llu,\"n\":%llu,\"Qx\":%llu,\"Qy\":%llu,\"additions\":%llu,\"messages\":%llu,\"remote\":%llu,\"rounds\":%llu,\"walks\":%llu,\"fruitless\":%llu,\"wadd\":[",
      r->bits,r->P,r->D,(unsigned long long)r->seed,(unsigned long long)r->n,(unsigned long long)r->Qx,(unsigned long long)r->Qy,
      (unsigned long long)r->additions,(unsigned long long)r->messages,(unsigned long long)r->remote,(unsigned long long)r->rounds,
      (unsigned long long)r->walks,(unsigned long long)r->fruitless);
    for(int w=0;w<r->P;w++)printf("%s%llu",w?",":"",(unsigned long long)r->wadd[w]);
    printf("],\"shard\":[");
    for(int w=0;w<r->P;w++)printf("%s%llu",w?",":"",(unsigned long long)r->shard[w]);
    printf("]}%s\n",i+1<total?",":"");
  }
  printf("]\n");
  return 0;
}
