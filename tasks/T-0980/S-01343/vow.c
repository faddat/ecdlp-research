// van Oorschot-Wiener style parallel DP rho: m lockstep walkers, shared DP store, r-adding walk (32 jumps).
// usage: vow p a b r Px Py m s nsolves seed capmult
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static u64 p, A, B, r;
static inline u64 mm(u64 x, u64 y){ return (u64)((u128)x*y % p); }
static inline u64 sm(u64 x, u64 y){ u64 z=x+y; return z>=p? z-p: z; }
static inline u64 sb(u64 x, u64 y){ return x>=y? x-y: x+p-y; }
static u64 pw(u64 x, u64 e){ u64 z=1; while(e){ if(e&1) z=mm(z,x); x=mm(x,x); e>>=1;} return z; }
static inline u64 inv(u64 x){ return pw(x,p-2); }
static u64 sx_state;
static u64 splitmix(u64 *s){ u64 z=(*s+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31); }
static u64 hx(u64 x){ u64 s=x; return splitmix(&s); }
typedef struct { u64 x,y; int inf; } Pt;
static Pt padd(Pt P, Pt Q){
  if(P.inf) return Q; if(Q.inf) return P; u64 l;
  if(P.x==Q.x){ if(sm(P.y,Q.y)==0){ Pt o={0,0,1}; return o;} l=mm(sm(mm(3,mm(P.x,P.x)),A), inv(sm(P.y,P.y))); }
  else l=mm(sb(Q.y,P.y), inv(sb(Q.x,P.x)));
  u64 x=sb(sb(mm(l,l),P.x),Q.x); Pt R={x, sb(mm(l,sb(P.x,x)),P.y),0}; return R; }
static Pt pmul(u64 k, Pt P){ Pt R={0,0,1}; while(k){ if(k&1) R=padd(R,P); P=padd(P,P); k>>=1;} return R; }
static u64 mulr(u64 x,u64 y){ return (u64)((u128)x*y % r); }
static u64 addr(u64 x,u64 y){ u64 z=x+y; return z>=r? z-r: z; }
static u64 invr(u64 x){ u64 t=0,nt=1,rr=r,nr=x; while(nr){ u64 q=rr/nr, tmp; tmp=t-q*nt; t=nt; nt=tmp; tmp=rr-q*nr; rr=nr; nr=tmp; } return t; /* may be negative as u64 */ }
#ifndef NJ
#define NJ 32
#endif
typedef struct { u64 x,y,a,b,len,x0,y0,a0,b0; } W;
typedef struct { u64 key; u64 a,b,len,x0,y0,a0,b0; int used; } Ent;
static Pt JP[NJ]; static u64 JU[NJ], JV[NJ];
static Pt Pg, Qg;
static u64 thr; static u64 cap_len;
static u64 rnd(u64 *s){ return splitmix(s); }
static void start(W *w, u64 *rs){ w->a=rnd(rs)%r; w->b=rnd(rs)%r; Pt X=padd(pmul(w->a,Pg),pmul(w->b,Qg)); if(X.inf){ X.x=0; } w->x=X.x; w->y=X.y; w->len=0; w->x0=w->x; w->y0=w->y; w->a0=w->a; w->b0=w->b; }
int main(int argc,char**argv){
  p=strtoull(argv[1],0,10); A=strtoull(argv[2],0,10); B=strtoull(argv[3],0,10); r=strtoull(argv[4],0,10);
  Pg.x=strtoull(argv[5],0,10); Pg.y=strtoull(argv[6],0,10); Pg.inf=0;
  int m=atoi(argv[7]); double s=atof(argv[8]); int ns=atoi(argv[9]); u64 seed=strtoull(argv[10],0,10); double capm=atof(argv[11]);
  double sr=sqrt((double)r); double theta=s*sqrt((double)m)/sr; if(theta>1) theta=1;
  thr=(u64)(theta*18446744073709551615.0); cap_len=(u64)(20.0/theta)+1;
  u64 capW=(u64)(capm*sr);
  size_t tsz=1; while(tsz < (size_t)(8.0*(capW*theta+m+64)) && tsz<(1ULL<<27)) tsz<<=1;
  Ent *T=malloc(tsz*sizeof(Ent)); W *ws=malloc(m*sizeof(W)); u64 *den=malloc(m*sizeof(u64)), *pre=malloc(m*sizeof(u64)); int *ji=malloc(m*sizeof(int));
  u64 *buf1=malloc((cap_len+2)*sizeof(u64)), *buf2=malloc((cap_len+2)*sizeof(u64));
  for(int sv=0;sv<ns;sv++){
    u64 ss=seed*1000003ULL+sv*7919ULL+12345; u64 n=rnd(&ss)%(r-1)+1; Qg=pmul(n,Pg);
    for(int i=0;i<NJ;i++){ JU[i]=rnd(&ss)%r; JV[i]=rnd(&ss)%r; JP[i]=padd(pmul(JU[i],Pg),pmul(JV[i],Qg)); }
    memset(T,0,tsz*sizeof(Ent)); u64 D=0, starts=0, useless=0, rounds=0, wasteA=0,wasteB=0; int ok=0, cens=0; u64 nfound=0;
    for(int i=0;i<m;i++){ start(&ws[i],&ss); starts++; }
    while(!ok){
      if(rounds*(u64)m > capW){ cens=1; break; }
      // batch inversion of denominators
      for(int i=0;i<m;i++){ u64 h=hx(ws[i].x); ji[i]=(h>>3)&(NJ-1); Pt*J=&JP[ji[i]]; u64 d = (ws[i].x==J->x)? sm(ws[i].y,ws[i].y) : sb(J->x,ws[i].x); if(d==0) d=1; den[i]=d; pre[i]=(i? mm(pre[i-1],d): d); }
      u64 iv=inv(pre[m-1]);
      for(int i=m-1;i>=0;i--){ u64 di = i? mm(iv,pre[i-1]) : iv; iv=mm(iv,den[i]);
        W*w=&ws[i]; Pt*J=&JP[ji[i]]; u64 l;
        if(w->x==J->x){ if(sm(w->y,J->y)==0){ start(w,&ss); starts++; continue; } l=mm(sm(mm(3,mm(w->x,w->x)),A),di); }
        else l=mm(sb(J->y,w->y),di);
        u64 x=sb(sb(mm(l,l),w->x),J->x); w->y=sb(mm(l,sb(w->x,x)),w->y); w->x=x; w->a=addr(w->a,JU[ji[i]]); w->b=addr(w->b,JV[ji[i]]); w->len++; }
      rounds++;
      for(int i=0;i<m&&!ok;i++){ W*w=&ws[i]; u64 h=hx(w->x);
        if(h<thr){ // DP
          size_t k=(size_t)(h*0x9E3779B97F4A7C15ULL)&(tsz-1); int found=0;
          while(T[k].used){ if(T[k].key==w->x){ found=1; break;} k=(k+1)&(tsz-1); }
          if(found){ Ent*e=&T[k]; u64 db=(w->b+r-e->b)%r;
            if(db!=0 && !(e->a==w->a)){ // solve a+bn = a'+b'n
              u64 da=(e->a+r-w->a)%r; u64 iv2=invr(db); long long ivs=(long long)iv2; u64 ivr = ivs<0? (u64)((ivs%(long long)r)+(long long)r)%r : iv2%r; nfound=mulr(da,ivr);
              Pt chk=pmul(nfound,Pg); if(!chk.inf && chk.x==Qg.x && chk.y==Qg.y && nfound==n) ok=1; else if(!chk.inf && chk.x==Qg.x && chk.y==Qg.y) ok=1; else useless++;
              if(ok){ // merge-point waste: rewalk both trails and align from the end
                Pt X1={e->x0,e->y0,0}; u64 L1=e->len; for(u64 t=0;t<=L1&&t<=cap_len;t++){ buf1[t]=X1.x; if(t==L1)break; Pt*J=&JP[(hx(X1.x)>>3)&(NJ-1)]; X1=padd(X1,*J); }
                Pt X2={w->x0,w->y0,0}; u64 L2=w->len; for(u64 t=0;t<=L2&&t<=cap_len;t++){ buf2[t]=X2.x; if(t==L2)break; Pt*J=&JP[(hx(X2.x)>>3)&(NJ-1)]; X2=padd(X2,*J); }
                u64 k2=0; while(k2<=L1 && k2<=L2 && buf1[L1-k2]==buf2[L2-k2]) k2++;
                // k2 = number of equal points counted from the end; post-merge steps = k2-1
                wasteA = k2? k2-1:0; wasteB = wasteA; }
            } else useless++;
            if(!ok){ start(w,&ss); starts++; }
          } else { Ent*e=&T[k]; e->used=1; e->key=w->x; e->a=w->a; e->b=w->b; e->len=w->len; e->x0=w->x0; e->y0=w->y0; e->a0=w->a0; e->b0=w->b0; D++; start(w,&ss); starts++; }
        } else if(w->len>=cap_len){ start(w,&ss); starts++; }
      }
    }
    printf("%d %llu %llu %llu %llu %llu %llu %llu %llu %llu %d\n", sv,(unsigned long long)n,(unsigned long long)(ok?nfound:0),(unsigned long long)(rounds*(u64)m),(unsigned long long)rounds,(unsigned long long)D,(unsigned long long)wasteA,(unsigned long long)starts,(unsigned long long)useless,(unsigned long long)0,ok?(cens?2:1):0);
    fflush(stdout);
  }
  return 0; }
