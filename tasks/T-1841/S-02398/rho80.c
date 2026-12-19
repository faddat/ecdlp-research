// rho.c: r-adding distinguished-point rho on y^2=x^3+b over F_p (p<2^62, p=7 mod 12),
//   variant 0: plain walk;  variant 1: order-6 class walk (canonical rep of {(b^k x, +-y)}), scalar tracking,
//   cycle escape for lags 2,3,4.  Montgomery arithmetic, W walkers per thread with Montgomery batch inversion.
// usage: rho instances.txt first last variant(0|1|2=both) [W] [out file appended]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef int64_t i64;
static u64 P_, PINV, R2, R1;      // modulus, -p^-1 mod 2^64, R^2 mod p, R mod p (mont one)
static inline u64 redc(u128 T){ u64 m=(u64)T*PINV; u128 t=(T+(u128)m*P_)>>64; u64 r=(u64)t; return r>=P_?r-P_:r; }
static inline u64 mm(u64 a,u64 b){ return redc((u128)a*b); }
static inline u64 ad(u64 a,u64 b){ u64 s=a+b; return s>=P_?s-P_:s; }
static inline u64 sb(u64 a,u64 b){ return a>=b?a-b:a+P_-b; }
static inline u64 tom(u64 a){ return mm(a,R2); }
static inline u64 fromm(u64 a){ return redc(a); }
static u64 mpow(u64 a,u64 e){ u64 r=R1; while(e){ if(e&1) r=mm(r,a); a=mm(a,a); e>>=1;} return r; }
static inline u64 minv(u64 a){ return mpow(a,P_-2); }
static u64 R_;   // group order
static inline u64 addr(u64 a,u64 b){ u64 s=a+b; return s>=R_?s-R_:s; }
static inline u64 mulr(u64 a,u64 b){ return (u64)((u128)a*b%R_); }
static u64 powr(u64 a,u64 e){ u64 r=1; while(e){ if(e&1) r=mulr(r,a); a=mulr(a,a); e>>=1;} return r; }
static u64 invr(u64 a){ return powr(a,R_-2); }
// rng
static u64 rs[4];
static inline u64 rotl(u64 x,int k){ return (x<<k)|(x>>(64-k)); }
static u64 rnd(void){ u64 r=rotl(rs[1]*5,7)*9, t=rs[1]<<17; rs[2]^=rs[0]; rs[3]^=rs[1]; rs[1]^=rs[2]; rs[0]^=rs[3]; rs[2]^=t; rs[3]=rotl(rs[3],45); return r; }
static void seedr(u64 s){ for(int i=0;i<4;i++){ s+=0x9E3779B97F4A7C15ULL; u64 z=s; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; rs[i]=z^(z>>31);} }
static u64 rndr(void){ return rnd()%R_; }
typedef struct { u64 x,y; int inf; } Pt;   // Montgomery coords
static u64 BM;  // unused (curve b only in point on-curve checks); a=0
static Pt padd(Pt A,Pt B){
  if(A.inf) return B; if(B.inf) return A;
  u64 l;
  if(A.x==B.x){
    if(ad(A.y,B.y)==0){ Pt O={0,0,1}; return O; }
    u64 x2=mm(A.x,A.x); u64 num=ad(ad(x2,x2),x2); l=mm(num,minv(ad(A.y,A.y)));
  } else l=mm(sb(B.y,A.y),minv(sb(B.x,A.x)));
  Pt C; C.inf=0; C.x=sb(sb(mm(l,l),A.x),B.x); C.y=sb(mm(l,sb(A.x,C.x)),A.y); return C;
}
static Pt pmul(u64 k,Pt P){ Pt R={0,0,1}; while(k){ if(k&1) R=padd(R,P); P=padd(P,P); k>>=1;} return R; }
static int NJL=12, NJ, ESC=1, LWIN=4; static u64 evlag[16]; static u64 dh[18];
static Pt *S; static u64 *SA,*SB;
static u64 BETA_M, LAMr; static u64 UT[3][2];   // u[k][eps]: scalar factor for candidate k with sign eps
static u64 W=64; static int DB; static int CLASS;
typedef struct { u64 x,y,a,b; int used; } Ent;
static Ent *tab; static u64 tmask;
typedef struct { Pt R; u64 a,b; u64 h[16]; u64 steps; int esc; int mi; int se; u64 cx; } Wk;
static int UNITAG=0;   // 1 = unit-agnostic steps: the walker keeps the actual point (no per-step canonical rescaling); the class representative cx is used for jump index, cycle window and DP test only
static u64 UNIT[6]; static int CI[3][2]; static u64 *JA=0,*JB=0;   // JA[mi*NJ+j] = (-lambda)^(-mi) * SA[j]
static Pt PP,QQ; static u64 adds,escapes,reseeds,dpcount,badcoll;
static int NEGONLY=0;
static inline int jidx(u64 x){ return (int)((((x*0x9E3779B97F4A7C15ULL)>>32)*(u64)NJ)>>32); }   // any J (multiplicative range reduction)
static inline void canon(Wk*w){
  Pt*R=&w->R; u64 x=R->x,y=R->y; int bk=0; u64 bx=x;
  u64 x1=mm(BETA_M,x), x2=mm(BETA_M,x1);
  if(!NEGONLY){ if(x1<bx){bx=x1;bk=1;} if(x2<bx){bx=x2;bk=2;} }
  u64 ny=P_-y; int eps=0; if(ny<y){ y=ny; eps=1; }
  R->x=bx; R->y=y;
  int i=CI[bk][eps]; if(i){ w->mi+=i; if(w->mi>=6) w->mi-=6; }
}
static inline u64 classx(Wk*w){ u64 x=w->R.x,bx=x; if(!NEGONLY){ u64 x1=mm(BETA_M,x),x2=mm(BETA_M,x1); if(x1<bx) bx=x1; if(x2<bx) bx=x2; } return bx; }
static void reseed(Wk*w){
  for(;;){
    u64 a=rndr(),b=rndr(); Pt A=pmul(a,PP),B=pmul(b,QQ); Pt R=padd(A,B); if(R.inf) continue;
    w->R=R; w->a=a; w->b=b; w->mi=0; w->steps=0; w->esc=0; w->se=1000; for(int i=0;i<16;i++) w->h[i]=~0ULL;
    if(UNITAG) w->cx=classx(w); else { if(CLASS) canon(w); w->cx=w->R.x; }
    w->h[0]=w->cx; return;
  }
}
static int verify_k(u64 k){ Pt X=pmul(k,PP); return !X.inf && X.x==QQ.x && X.y==QQ.y; }
static i64 tryk(u64 a1,u64 b1,u64 a2,u64 b2){   // a1+b1 k = a2+b2 k
  u64 db=(b1+R_-b2)%R_, da=(a2+R_-a1)%R_; if(db==0) return -1;
  u64 k=mulr(da,invr(db)); if(verify_k(k)) return (i64)k; return -2;
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int first=atoi(argv[2]),last=atoi(argv[3]); int variant=atoi(argv[4]);
  NJ=atoi(argv[5]); NJL=NJ; ESC=atoi(argv[6]); S=malloc(sizeof(Pt)*NJ); SA=malloc(8*NJ); SB=malloc(8*NJ);
  if(argc>7) W=atoi(argv[7]); if(getenv("LWIN")) LWIN=atoi(getenv("LWIN"));
  FILE*out=stdout; if(argc>8) out=fopen(argv[8],"a");
  char line[512];
  while(fgets(line,sizeof line,f)){
    long idx; u64 p,b,r,px,py,qx,qy,beta,lam,seed;
    if(sscanf(line,"%ld %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu",&idx,&p,&b,&r,&px,&py,&qx,&qy,&beta,&lam,&seed)!=11) continue;
    if(idx<first||idx>=last) continue;
    for(int var=0;var<3;var++){
      if(var!=variant) continue;
      P_=p; R_=r; u64 inv=1; for(int i=0;i<7;i++) inv*=2-P_*inv; PINV=-inv;   // -p^-1 mod 2^64
      R1=(u64)(((u128)1<<64)%P_); R2=(u64)(((u128)R1*R1)%P_);
      (void)b; CLASS=(var>0); UNITAG=getenv("UNITAG")?atoi(getenv("UNITAG")):0; NEGONLY=(var==2); seedr(seed*7+12345);
      PP=(Pt){tom(px),tom(py),0}; QQ=(Pt){tom(qx),tom(qy),0};
      BETA_M=tom(beta); LAMr=lam;
      u64 l1=lam,l2=mulr(lam,lam); u64 lk[3]={1,l1,l2};
      (void)lk; { u64 ml=(R_-lam)%R_; UNIT[0]=1; for(int i=1;i<6;i++) UNIT[i]=mulr(UNIT[i-1],ml);
        for(int k=0;k<3;k++) for(int e=0;e<2;e++){ int fnd=-1; for(int i=0;i<6;i++) if(i%3==k && i%2==e) fnd=i; CI[k][e]=fnd;
          u64 want=mulr(lk[k],e?(R_-1):1); if(UNIT[fnd]!=want){ fprintf(stderr,"unit mismatch\n"); exit(1);} } }
      int bits=64-__builtin_clzll(p); double sq=sqrt((double)r);
      // DP bits: plain: ~ log2(sqrt(r)/3200); class: one less
      DB=(int)floor(log2(sq/3200.0)+0.5); if(CLASS) DB-=1; if(DB<2) DB=2; if(getenv("DBO")) DB=atoi(getenv("DBO"));
      u64 mask=((u64)1<<DB)-1; u64 cap=40*((u64)1<<DB);
      size_t tsz=1<<20; tab=calloc(tsz,sizeof(Ent)); tmask=tsz-1;
      // jump table
      for(int j=0;j<NJ;j++){ for(;;){ SA[j]=rndr(); SB[j]=rndr(); Pt X=padd(pmul(SA[j],PP),pmul(SB[j],QQ)); if(!X.inf){ S[j]=X; break; } } }
            if(!JA){ JA=malloc(8*6*NJ); JB=malloc(8*6*NJ); }
      for(int mi=0;mi<6;mi++) for(int j=0;j<NJ;j++){ u64 uinv=UNIT[(6-mi)%6]; JA[mi*NJ+j]=mulr(uinv,SA[j]); JB[mi*NJ+j]=mulr(uinv,SB[j]); }
      Wk*ws=malloc(sizeof(Wk)*W); u64*den=malloc(8*W),*pre=malloc(8*W),*iv=malloc(8*W); int*jj=malloc(sizeof(int)*W); int*spec=malloc(sizeof(int)*W);
      adds=escapes=reseeds=dpcount=badcoll=0; memset(evlag,0,sizeof evlag); memset(dh,0,sizeof dh);
      struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
      for(u64 i=0;i<W;i++) reseed(&ws[i]);
      i64 found=-1; int done=0; u64 nrounds=0; double capx=getenv("CAPX")?atof(getenv("CAPX")):1e18; u64 capadds=(u64)(capx*sq);
      while(!done){
        nrounds++;
        for(u64 i=0;i<W;i++){
          Wk*w=&ws[i]; int j=jidx(w->cx);
          if(w->esc){ if(ESC==2) j=(j+1)%NJ; else j=(j+1+(int)(rnd()%(NJ-1)))%NJ; w->esc=0; }
          jj[i]=j; u64 d=sb(w->R.x,S[j].x); spec[i]=(d==0); if(d==0) d=R1;
          den[i]=d;
        }
        u64 acc=R1; for(u64 i=0;i<W;i++){ pre[i]=acc; acc=mm(acc,den[i]); }
        u64 ia=minv(acc);
        for(i64 ii=W-1;ii>=0;ii--){ iv[ii]=mm(ia,pre[ii]); ia=mm(ia,den[ii]); }
        for(u64 i=0;i<W&&!done;i++){
          Wk*w=&ws[i]; int j=jj[i]; adds++; if(adds>capadds){ found=-3; done=1; break; }
          if(spec[i]){ Pt X=padd(w->R,S[j]); if(X.inf){ reseed(w); reseeds++; continue; } w->R=X; }
          else {
            u64 l=mm(sb(w->R.y,S[j].y),iv[i]);
            u64 x3=sb(sb(mm(l,l),w->R.x),S[j].x); u64 y3=sb(mm(l,sb(w->R.x,x3)),w->R.y);
            w->R.x=x3; w->R.y=y3;
          }
          w->a=addr(w->a,JA[w->mi*NJ+j]); w->b=addr(w->b,JB[w->mi*NJ+j]); w->steps++;
          if(CLASS){
            if(UNITAG) w->cx=classx(w); else { canon(w); w->cx=w->R.x; }
            u64 xn=w->cx; if(w->se<1000) w->se++;
            if(LWIN>0){ for(int g=2;g<=LWIN;g++) if(xn==w->h[g-1]){ evlag[g]++; if(g==2){ int d=w->se>16?17:w->se; dh[d]++; } if(ESC) w->esc=1; escapes++; w->se=0; break; } }   // cycle of period g (lag g), smallest g first
            for(int q=LWIN>0?LWIN:1;q>=1;q--) w->h[q]=w->h[q-1]; w->h[0]=xn;
          }
          if(!CLASS) w->cx=w->R.x;
          if((w->cx & mask)==0){
            dpcount++; w->steps=0;
            u64 ta=w->a,tb=w->b; if(w->mi){ ta=mulr(ta,UNIT[w->mi]); tb=mulr(tb,UNIT[w->mi]); }
            u64 ky=UNITAG?0:w->R.y;
            u64 hsh=(w->cx*0xD6E8FEB86659FD93ULL)>>44; size_t s=hsh&tmask;
            while(tab[s].used && !(tab[s].x==w->cx&&tab[s].y==ky)) s=(s+1)&tmask;
            if(tab[s].used){
              if(!(tab[s].a==ta&&tab[s].b==tb)){
                i64 k=-2;
                if(UNITAG){ for(int ui=0;ui<6&&k<0;ui++){ if(NEGONLY && ui!=0 && ui!=3) continue; i64 kk=tryk(tab[s].a,tab[s].b,mulr(ta,UNIT[ui]),mulr(tb,UNIT[ui])); if(kk>=0) k=kk; } }
                else k=tryk(tab[s].a,tab[s].b,ta,tb);
                if(k>=0){ found=k; done=1; break; }
                else badcoll++;
              }
            } else { tab[s]=(Ent){w->cx,ky,ta,tb,1}; }
          } else if(w->steps>cap){ reseed(w); reseeds++; }
        }
      }
      clock_gettime(CLOCK_MONOTONIC,&t1);
      double secs=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
      fprintf(out,"%ld %d %d %d %d %lu %lu %lu %lu %lu %lu %.6f %ld",idx,var,NJL,ESC,DB,(unsigned long)r,(unsigned long)adds,(unsigned long)escapes,(unsigned long)reseeds,(unsigned long)dpcount,(unsigned long)badcoll,secs,(long)found); for(int g=2;g<=12;g++) fprintf(out," %lu",(unsigned long)evlag[g]); for(int d=1;d<=17;d++) fprintf(out," %lu",(unsigned long)dh[d]); fprintf(out,"\n");
      fflush(out);
      free(tab); free(ws); free(den); free(pre); free(iv); free(jj); free(spec);
    }
  }
  return 0;
}
