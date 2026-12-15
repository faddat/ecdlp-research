// Interval DLP on y^2=x^3+b (prime order r, generator P). Variants:
//  0 kangaroo: K/2 tame (start at exponent w+delta) and K/2 wild (Q+delta*P) kangaroos moving right with jumps 2^i, i<s; DPs logged, kangaroos never restart
//  1 symmetric interval n in [-w/2,w/2), negation class walk (canonical y<=p-y), memoryless confluent escape of cycles up to 6, same jump set; tame c in [-w/2,w/2), wild X=(n+c)P
//  2 plain rho on the whole group (r-adding walk with random jump multiples, trails restart at DPs)
// usage: kang p r Px Py b variant logw s DB K nsolves seed
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128;
static u64 p, r; static u64 rs[2];
static u64 rng(){ u64 s0=rs[0], s1=rs[1]; u64 res=s0+s1; s1^=s0; rs[0]=((s0<<55)|(s0>>9))^s1^(s1<<14); rs[1]=(s1<<36)|(s1>>28); return res; }
static inline u64 mm(u64 a,u64 b){return (u64)((u128)a*b%p);}
static inline u64 mr(u64 a,u64 b){return (u64)((u128)a*b%r);}
static u64 invm(u64 a,u64 m){ __int128 t=0,nt=1; __int128 rr=m,nr=a; while(nr){ __int128 q=rr/nr; __int128 x=t-q*nt; t=nt; nt=x; x=rr-q*nr; rr=nr; nr=x;} if(t<0)t+=m; return (u64)t; }
typedef struct { u64 x,y; int inf; } Pt;
static Pt padd(Pt P, Pt Q){ Pt R; R.inf=0; if(P.inf) return Q; if(Q.inf) return P; u64 l;
  if(P.x==Q.x){ if((P.y+Q.y)%p==0){ R.inf=1;R.x=R.y=0; return R;} l=mm(3*mm(P.x,P.x)%p, invm(2*P.y%p,p)); }
  else l=mm((Q.y+p-P.y)%p, invm((Q.x+p-P.x)%p,p));
  u64 x3=(mm(l,l)+2*p-P.x-Q.x)%p; u64 y3=(mm(l,(P.x+p-x3)%p)+p-P.y)%p; R.x=x3;R.y=y3; return R; }
static Pt pmul(u64 k, Pt B){ Pt R; R.inf=1;R.x=R.y=0; while(k){ if(k&1) R=padd(R,B); B=padd(B,B); k>>=1;} return R; }
static Pt pneg(Pt P){ if(!P.inf) P.y=(p-P.y)%p; return P; }
static Pt PP, QQ; static int V, S, DB, K; static Pt J[64]; static u64 Ju[64];
static const u64 K1=0x9E3779B97F4A7C15ULL, K2=0xD6E8FEB86659FD93ULL;
static inline int hidx(u64 x){ return (int)(((x*K1)>>40)%S); }
static inline int isdp(u64 x){ return ((x*K2)>>(64-DB))==0; }
static u64 nlook=0, nesc=0;
// symmetric class walk helpers
static Pt canon(Pt P,int *flip){ if(P.y > p-P.y){ P.y=p-P.y; *flip=1; } else *flip=0; return P; }
static int choose_index(Pt X){ int j=hidx(X.x); Pt Y=X; u64 maxo=0; int jj=j;
  for(int k=1;k<=6;k++){ Y=padd(Y,J[jj]); nlook++; if(Y.inf) return j; int f; Y=canon(Y,&f);
    if(Y.x==X.x){ if(X.x>maxo){ nesc++; return (j+1)%S; } return j; }
    if(Y.x>maxo) maxo=Y.x; jj=hidx(Y.x); }
  return j; }
typedef struct { u64 key; i64 c; int type, alpha; u64 a, b; } Rec;
static Rec *H; static u64 HS=1<<20, ndp;
static long hfind(u64 x){ u64 h=((x*K1)>>22)&(HS-1); while(H[h].key){ if(H[h].key==x+1) return (long)h; h=(h+1)&(HS-1);} return -(long)h-1; }
static int found; static u64 rec_n; static u64 st_coll, st_bad;
static u64 wmod(i64 v){ i64 m=(i64)(r); i64 t=v%m; if(t<0) t+=m; return (u64)t; }
static int verify(u64 n){ Pt C=pmul(n,PP); return (!C.inf&&C.x==QQ.x&&C.y==QQ.y); }
// kangaroo DP processing. type 0 tame (c exponent), type 1 wild (X=(alpha n + c)P)
static void kdp(u64 x,int type,int alpha,i64 c){ long f=hfind(x);
  if(f<0){ u64 h=(u64)(-f-1); H[h].key=x+1; H[h].c=c; H[h].type=type; H[h].alpha=alpha; ndp++; return; }
  Rec *o=&H[f]; st_coll++; u64 n=0; int have=0;
  if(o->type!=type){ i64 ct = type==0? c : o->c, cw = type==0? o->c : c; int al = type==0? o->alpha : alpha; n = wmod(al*(ct-cw)); have=1; }
  else if(type==1 && o->alpha!=alpha){ i64 da=o->alpha-alpha; i64 dc=c-o->c; u64 num=wmod(dc); u64 den=wmod(da); n=mr(num,invm(den,r)); have=1; }
  if(!have) return;
  if(verify(n)){ found=1; rec_n=n; } else st_bad++; }
typedef struct { Pt X; i64 c; int type, alpha; } Kg;
static u64 rho_hits;
// rho DP store uses a,b
static void rdp(u64 x,u64 a,u64 b){ long f=hfind(x);
  if(f<0){ u64 h=(u64)(-f-1); H[h].key=x+1; H[h].a=a; H[h].b=b; ndp++; return; }
  Rec *o=&H[f]; st_coll++; if(o->b==b) return; u64 db=(o->b+r-b)%r, da=(a+r-o->a)%r; u64 n=mr(da,invm(db,r)); if(verify(n)){ found=1; rec_n=n; } else st_bad++; }
int main(int argc,char**argv){
  p=strtoull(argv[1],0,10); r=strtoull(argv[2],0,10); PP.x=strtoull(argv[3],0,10); PP.y=strtoull(argv[4],0,10); PP.inf=0;
  V=atoi(argv[6]); int logw=atoi(argv[7]); S=atoi(argv[8]); DB=atoi(argv[9]); K=atoi(argv[10]); int ns=atoi(argv[11]); u64 seed=strtoull(argv[12],0,10);
  rs[0]=seed*0x9E3779B97F4A7C15ULL+1; rs[1]=seed^0xD1B54A32D192ED03ULL; for(int i=0;i<20;i++)rng();
  u64 w=1ULL<<logw; H=malloc(sizeof(Rec)*HS);
  for(int sv=0;sv<ns;sv++){
    memset(H,0,sizeof(Rec)*HS); ndp=0; nlook=0; nesc=0; found=0; st_coll=st_bad=0;
    u64 n; i64 nsigned;
    if(V==0){ n=rng()%w; nsigned=(i64)n; } else if(V==1){ nsigned=(i64)(rng()%w)-(i64)(w/2); n=wmod(nsigned); } else { n=1+rng()%(r-1); nsigned=(i64)n; }
    QQ=pmul(n,PP);
    u64 ops=0, starts=0, capops; int cens=0;
    if(V<=1){
      capops=(u64)(80.0*sqrt((double)w)+20000);
      u64 m=((1ULL<<S)-1)/S+1; int S0=S;
      if(V==0){ Pt cur=PP; for(int i=0;i<S;i++){ J[i]=cur; Ju[i]=1ULL<<i; cur=padd(cur,cur); } }
      else { S=64; for(int i=0;i<S;i++){ Ju[i]=1+rng()%(2*m); J[i]=pmul(Ju[i],PP); } }
      if(V==0){
      Kg *kg=malloc(sizeof(Kg)*K);
      for(int i=0;i<K;i++){ kg[i].type=i&1; kg[i].alpha=1; starts++;
        i64 d=(i64)(rng()%(4*m)); if(kg[i].type==0){ kg[i].c=(i64)w+d; kg[i].X=pmul((u64)kg[i].c,PP); } else { kg[i].c=d; kg[i].X=padd(QQ,pmul((u64)d,PP)); } }
      while(!found){
        for(int i=0;i<K&&!found;i++){ Kg *g=&kg[i];
          int j=hidx(g->X.x); Pt Y=padd(g->X,J[j]); ops++; g->c+=(i64)Ju[j];
          if(Y.inf){ continue; }
          g->X=Y; if(isdp(Y.x)) kdp(Y.x,g->type,g->alpha,g->c);
        }
        if(ops>capops){ cens=1; break; } if(ndp>HS/2){ cens=2; break; } }
      free(kg);
      } else { // symmetric interval, negation class walk, Gaudry-Schost style: random start in T or W, walk to a DP, store, restart
      u64 lim=20ULL<<DB; u64 trails=0;
      while(!found){ Kg g; g.type=trails&1; g.alpha=1; trails++; starts++;
        i64 d=(i64)(rng()%w)-(i64)(w/2); g.c=d; Pt D= d>=0? pmul((u64)d,PP):pneg(pmul((u64)(-d),PP)); g.X= g.type==0? D : padd(QQ,D);
        if(g.X.inf) continue; { int f; g.X=canon(g.X,&f); if(f){ g.c=-g.c; g.alpha=-g.alpha; } }
        u64 st=0;
        for(;;){ if(isdp(g.X.x)){ kdp(g.X.x,g.type,g.alpha,g.c); break; } if(st>=lim) break;
          int j=choose_index(g.X); Pt Y=padd(g.X,J[j]); ops++; st++; g.c+=(i64)Ju[j]; if(Y.inf) break;
          int f; Y=canon(Y,&f); if(f){ g.c=-g.c; g.alpha=-g.alpha; } g.X=Y; if(found) break; }
        if(ops>capops){ cens=1; break; } if(ndp>HS/2){ cens=2; break; } }
      }

      S=S0;
    } else {
      capops=(u64)(300.0*sqrt((double)r)+20000); double Nn=(double)r; (void)Nn;
      for(int i=0;i<S;i++){ Ju[i]=1+rng()%(r-1); J[i]=pmul(Ju[i],PP); }
      u64 lim=20ULL<<DB;
      while(!found){ u64 a=1+rng()%(r-1), b=1+rng()%(r-1); starts++; Pt X=padd(pmul(a,PP),pmul(b,QQ)); if(X.inf) continue; u64 st=0;
        for(;;){ if(isdp(X.x)){ rdp(X.x,a,b); break; } if(st>=lim) break; int j=hidx(X.x); X=padd(X,J[j]); st++; ops++; if(X.inf) break; a=(a+Ju[j])%r; }
        if(ops>capops){ cens=1; break; } if(ndp>HS/2){ cens=2; break; } }
    }
    int ver= found && verify(rec_n);
    printf("{\"n\":%lld,\"rec\":%llu,\"ver\":%d,\"cens\":%d,\"ops\":%llu,\"look\":%llu,\"esc\":%llu,\"dps\":%llu,\"starts\":%llu,\"coll\":%llu,\"bad\":%llu}\n",
      (long long)nsigned,(unsigned long long)(found?rec_n:0),ver,cens,(unsigned long long)ops,(unsigned long long)nlook,(unsigned long long)nesc,(unsigned long long)ndp,(unsigned long long)starts,(unsigned long long)st_coll,(unsigned long long)st_bad);
    fflush(stdout); }
  return 0; }
