// negation-map r-adding walk with confluent 2-cycle escape. modes: spec (cycle-entry spectrum), solve (DP rho, T trails)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128;
static u64 p, A, r; static u64 rs[2];
static u64 rng(){ u64 s0=rs[0], s1=rs[1]; u64 res=s0+s1; s1^=s0; rs[0]=((s0<<55)|(s0>>9))^s1^(s1<<14); rs[1]=(s1<<36)|(s1>>28); return res; }
static inline u64 mm(u64 a,u64 b){return (u64)((u128)a*b%p);}
static u64 inv(u64 a){ i64 t=0,nt=1; i64 rr=p,nr=a; while(nr){ i64 q=rr/nr; i64 x=t-q*nt; t=nt; nt=x; x=rr-q*nr; rr=nr; nr=x;} if(t<0)t+=p; return t; }
typedef struct { u64 x,y,a,b; int inf; } Pt;
static long long ops=0;
static inline u64 addm(u64 a,u64 b,u64 m){u64 c=a+b; return c>=m?c-m:c;}
static Pt padd(Pt P, Pt Q){ // generic affine add with coefficients
  Pt R; R.inf=0; R.a=addm(P.a,Q.a,r); R.b=addm(P.b,Q.b,r);
  if(P.inf) return Q; if(Q.inf) return P;
  u64 l;
  if(P.x==Q.x){ if((P.y+Q.y)%p==0){ R.inf=1; R.x=R.y=0; return R;} l=mm((3*mm(P.x,P.x)+A)%p, inv(2*P.y%p)); }
  else l=mm((Q.y+p-P.y)%p, inv((Q.x+p-P.x)%p));
  u64 x3=(mm(l,l)+2*p-P.x-Q.x)%p; u64 y3=(mm(l,(P.x+p-x3)%p)+p-P.y)%p; R.x=x3; R.y=y3; return R; }
static Pt canon(Pt P){ if(!P.inf && P.y>p-P.y){ P.y=p-P.y; P.a=(r-P.a)%r; P.b=(r-P.b)%r; } return P; }
static Pt pmul(u64 k, Pt B){ Pt R; R.inf=1;R.x=R.y=R.a=R.b=0; while(k){ if(k&1) R=padd(R,B); B=padd(B,B); k>>=1;} return R; }
static int S; static Pt TB[256]; static u64 K1=0x9E3779B97F4A7C15ULL, K2=0xC2B2AE3D27D4EB4FULL;
static inline int hidx(u64 x){ return (int)(((x*K1)>>40)%S); }
static Pt plain(Pt X){ ops++; return canon(padd(X,TB[hidx(X.x)])); }
typedef struct { Pt X; Pt pl; int has; } St; // current point and cached plain(X)
static void advance(St *s){
  Pt X=s->X; Pt Y = s->has? s->pl : plain(X);
  Pt Y2=plain(Y);
  if(!Y.inf && !Y2.inf && Y2.x==X.x){
    if(X.x>Y.x){ ops++; Pt Z=canon(padd(X,TB[(hidx(X.x)+1)%S])); s->X=Z; s->has=0; return; }
  }
  s->X=Y; s->pl=Y2; s->has=1;
}
static void build_table(Pt P, Pt Q){ for(int j=0;j<S;j++){ u64 u=1+rng()%(r-1), v=rng()%r; Pt a=pmul(u,P); a.a=0;a.b=0; (void)a;
    Pt U=pmul(u,P); Pt V=pmul(v,Q); // coefficient tracking: set explicitly
    Pt T=padd(U,V); T.a=u; T.b=v; TB[j]=T; } }
static Pt basePt(u64 x,u64 y,u64 a,u64 b){ Pt P; P.x=x;P.y=y;P.a=a;P.b=b;P.inf=0; return P; }
int main(int argc,char**argv){
  const char*mode=argv[1]; p=strtoull(argv[2],0,10); A=strtoull(argv[3],0,10); r=strtoull(argv[4],0,10);
  u64 px=strtoull(argv[5],0,10), py=strtoull(argv[6],0,10); S=atoi(argv[7]); u64 seed=strtoull(argv[9],0,10);
  rs[0]=seed*0x9E3779B97F4A7C15ULL+1; rs[1]=seed^0xD1B54A32D192ED03ULL; for(int i=0;i<20;i++)rng();
  Pt P=basePt(px,py,1,0);
  if(!strcmp(mode,"spec")){ long long steps=atoll(argv[8]); long long hist[40]; memset(hist,0,sizeof hist);
    long long done=0, entries=0, lastb=0; build_table(P,P); // fresh step table every 50000 steps
    u64 ring[64]; 
    while(done<steps){ // new trail from random point
      if(done-lastb>=50000){ build_table(P,P); lastb=done; }
      u64 k=1+rng()%(r-1); Pt X=canon(pmul(k,P)); St s; s.X=X; s.has=0; int n=0; memset(ring,0,sizeof ring); ring[0]=X.x; n=1;
      for(;;){ advance(&s); done++; int L=0; for(int l=1;l<=32&&l<=n;l++){ if(ring[(n-l)&63]==s.X.x){L=l;break;} }
        if(L){ hist[L]++; entries++; break; }
        ring[n&63]=s.X.x; n++; if(done>=steps || done-lastb>=50000) break; if(n>200000000) break; }
    }
    printf("{\"steps\":%lld,\"entries\":%lld,\"hist\":[",done,entries); for(int l=1;l<=32;l++) printf("%lld%s",hist[l],l<32?",":""); printf("]}\n"); return 0; }
  // solve mode: Q = nP given as argv[10]=Qx argv[11]=Qy ; nsolves argv[8]
  int nsolves=atoi(argv[8]); u64 qx=strtoull(argv[10],0,10), qy=strtoull(argv[11],0,10); u64 nsecret=strtoull(argv[12],0,10); (void)nsecret;
  Pt Q=basePt(qx,qy,0,1); int T=16; double sq=sqrt((double)r); int d=(int)floor(log2(sq))-7; if(d<1)d=1; u64 W=20ULL<<d;
  size_t HS=1<<22; u64 *hk=malloc(HS*8); u64 *ha=malloc(HS*8); u64 *hb=malloc(HS*8);
  for(int sv=0; sv<nsolves; sv++){
    build_table(P,Q); memset(hk,0,HS*8); ops=0; // key 0 = empty; store x+1
    Pt R0=pmul(1+rng()%(r-1),P); R0.a=0; { u64 u=1+rng()%(r-1),v=rng()%r; Pt U=pmul(u,P),V=pmul(v,Q); Pt Rs=padd(U,V); Rs.a=u; Rs.b=v; R0=Rs; }
    Pt sp; { u64 a=rng()%r,b=rng()%r; Pt U=pmul(a,P),V=pmul(b,Q); sp=padd(U,V); sp.a=a; sp.b=b; }
    St tr[64]; u64 age[64]; for(int i=0;i<T;i++){ sp=padd(sp,R0); tr[i].X=canon(sp); tr[i].has=0; age[i]=0; }
    long long cap=(long long)(400*sq); int ok=0; u64 nn=0; long long dps=0, restarts=0;
    while(!ok && ops<cap){
      for(int i=0;i<T&&!ok;i++){
        advance(&tr[i]); age[i]++; Pt X=tr[i].X;
        if(X.inf){ sp=padd(sp,R0);ops++; tr[i].X=canon(sp); tr[i].has=0; age[i]=0; continue; }
        if(((X.x*K2)>>(64-d))==0){ dps++;
          u64 h=(X.x*K1)>>42; h&=HS-1; while(hk[h] && hk[h]!=X.x+1) h=(h+1)&(HS-1);
          if(hk[h]==X.x+1){ if(ha[h]!=X.a || hb[h]!=X.b){ u64 db=(X.b+r-hb[h])%r; if(db){ u64 da=(X.a+r-ha[h])%r; // a1+b1 n = a2+b2 n -> n=(a1-a2)/(b2-b1)
                  // modular inverse mod r
                  i64 t=0,nt=1; i64 rr=r,nr=db; while(nr){ i64 q=rr/nr; i64 x=t-q*nt; t=nt; nt=x; x=rr-q*nr; rr=nr; nr=x;} if(t<0)t+=r; nn=(u64)((u128)((ha[h]+r-X.a)%r)*t%r); (void)da; ok=1; } } }
          else { hk[h]=X.x+1; ha[h]=X.a; hb[h]=X.b; }
          if(!ok){ sp=padd(sp,R0);ops++; tr[i].X=canon(sp); tr[i].has=0; age[i]=0; restarts++; }
        } else if(age[i]>=W){ sp=padd(sp,R0);ops++; tr[i].X=canon(sp); tr[i].has=0; age[i]=0; restarts++; }
      }
    }
    int ver=0; if(ok){ Pt C=pmul(nn,P); Pt Qc=basePt(qx,qy,0,0); ver=(!C.inf && C.x==Qc.x && C.y==Qc.y); }
    printf("{\"ok\":%d,\"ver\":%d,\"n\":%llu,\"ops\":%lld,\"dps\":%lld,\"restarts\":%lld,\"d\":%d}\n",ok,ver,(unsigned long long)nn,ops,dps,restarts,d);
  }
  return 0; }
