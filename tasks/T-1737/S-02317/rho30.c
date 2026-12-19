// rho30.c: blind r-adding DP rho (plain walk) on y^2=x^3+ax+b over F_p (p<2^62), prime-order curves.
// Jump-table arms: 0 random [a]P+[b]Q (uniform coefficients); 1 structured [k]P, k uniform in [1,4096]; 2 structured [k]P, k=1+floor(Exp(mean 64)) capped at 4096.
// Index of the jump = (x >> DB) & (J-1) on the true x (low bits above the DP bits); DP = x mod 2^DB == 0.
// usage: rho30 instances.txt first last NJL arm W outfile
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef int64_t i64;
static u64 P_, PINV, R2, R1, A_M;
static inline u64 redc(u128 T){ u64 m=(u64)T*PINV; u128 t=(T+(u128)m*P_)>>64; u64 r=(u64)t; return r>=P_?r-P_:r; }
static inline u64 mm(u64 a,u64 b){ return redc((u128)a*b); }
static inline u64 ad(u64 a,u64 b){ u64 s=a+b; return s>=P_?s-P_:s; }
static inline u64 sb(u64 a,u64 b){ return a>=b?a-b:a+P_-b; }
static inline u64 tom(u64 a){ return mm(a,R2); }
static u64 mpow(u64 a,u64 e){ u64 r=R1; while(e){ if(e&1) r=mm(r,a); a=mm(a,a); e>>=1;} return r; }
static inline u64 minv(u64 a){ return mpow(a,P_-2); }
static u64 R_;
static inline u64 addr(u64 a,u64 b){ u64 s=a+b; return s>=R_?s-R_:s; }
static inline u64 mulr(u64 a,u64 b){ return (u64)((u128)a*b%R_); }
static u64 powr(u64 a,u64 e){ u64 r=1; while(e){ if(e&1) r=mulr(r,a); a=mulr(a,a); e>>=1;} return r; }
static inline u64 invr(u64 a){ return powr(a,R_-2); }
static u64 rs[4];
static inline u64 rotl(u64 x,int k){ return (x<<k)|(x>>(64-k)); }
static u64 rnd(void){ u64 r=rotl(rs[1]*5,7)*9, t=rs[1]<<17; rs[2]^=rs[0]; rs[3]^=rs[1]; rs[1]^=rs[2]; rs[0]^=rs[3]; rs[2]^=t; rs[3]=rotl(rs[3],45); return r; }
static void seedr(u64 s){ for(int i=0;i<4;i++){ s+=0x9E3779B97F4A7C15ULL; u64 z=s; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; rs[i]=z^(z>>31);} }
static u64 rndr(void){ return rnd()%R_; }
static double rndu(void){ return ((rnd()>>11)+0.5)/9007199254740992.0; }
typedef struct { u64 x,y; int inf; } Pt;
static u64 nadd;   // counts every padd call (group additions and doublings) outside the main loop
static Pt padd(Pt A,Pt B){
  nadd++;
  if(A.inf) return B; if(B.inf) return A;
  u64 l;
  if(A.x==B.x){
    if(ad(A.y,B.y)==0){ Pt O={0,0,1}; return O; }
    u64 x2=mm(A.x,A.x); u64 num=ad(ad(ad(x2,x2),x2),A_M); l=mm(num,minv(ad(A.y,A.y)));
  } else l=mm(sb(B.y,A.y),minv(sb(B.x,A.x)));
  Pt C; C.inf=0; C.x=sb(sb(mm(l,l),A.x),B.x); C.y=sb(mm(l,sb(A.x,C.x)),A.y); return C;
}
static Pt pmul(u64 k,Pt P){ Pt R={0,0,1}; while(k){ if(k&1) R=padd(R,P); P=padd(P,P); k>>=1;} return R; }
static int NJL, NJ, DB, ARM; static Pt *S; static u64 *SA,*SB;
static u64 W=16;
typedef struct { u64 x,y,a,b; int used; } Ent;
static Ent *tab; static u64 tmask;
typedef struct { Pt R; u64 a,b; u64 steps; } Wk;
static Pt PP,QQ; static u64 adds,reseeds,dpcount,capc,usel,badk,repeats;
static inline u64 truex(u64 xm){ return redc((u128)xm); }
static void reseed(Wk*w){
  for(;;){
    u64 a=rndr(),b=rndr(); Pt R=padd(padd(pmul(a,PP),pmul(b,QQ)),(Pt){0,0,1}); if(R.inf) continue;
    w->R=R; w->a=a; w->b=b; w->steps=0; return;
  }
}
static int verify_k(u64 k){ Pt X=pmul(k,PP); return !X.inf && X.x==QQ.x && X.y==QQ.y; }
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int first=atoi(argv[2]),last=atoi(argv[3]); NJL=atoi(argv[4]); ARM=atoi(argv[5]); W=atoi(argv[6]);
  FILE*out=fopen(argv[7],"a"); NJ=1<<NJL; S=malloc(sizeof(Pt)*NJ); SA=malloc(8*NJ); SB=malloc(8*NJ);
  char line[512];
  while(fgets(line,sizeof line,f)){
    long idx; u64 p,a,r,px,py,qx,qy,seed,b;
    if(sscanf(line,"%ld %llu %llu %llu %llu %llu %llu %llu %llu %llu",&idx,&p,&a,&r,&px,&py,&qx,&qy,&seed,&b)!=10) continue;
    if(idx<first||idx>=last) continue;
    P_=p; R_=r; u64 inv=1; for(int i=0;i<7;i++) inv*=2-P_*inv; PINV=-inv;
    R1=(u64)(((u128)1<<64)%P_); R2=(u64)(((u128)R1*R1)%P_);
    seedr(seed*4+ARM*7+NJL*1000003ULL+99);
    A_M=tom(a%p); PP=(Pt){tom(px),tom(py),0}; QQ=(Pt){tom(qx),tom(qy),0};
    double sq=sqrt((double)r);
    DB=(int)floor(log2(sq))-6; if(DB<2) DB=2;
    u64 mask=((u64)1<<DB)-1; u64 cap=20*((u64)1<<DB);
    size_t tsz=1<<20; tab=calloc(tsz,sizeof(Ent)); tmask=tsz-1;
    nadd=0;
    for(int j=0;j<NJ;j++){
      for(;;){
        Pt X;
        if(ARM==0){ SA[j]=rndr(); SB[j]=rndr(); X=padd(pmul(SA[j],PP),pmul(SB[j],QQ)); }
        else { u64 k; if(ARM==1) k=1+rnd()%4096; else if(ARM==3) k=1+rnd()%65536; else if(ARM==4) k=1+rnd()%16777216ULL; else { k=1+(u64)floor(-log(rndu())*64.0); if(k>4096) k=4096; } SA[j]=k; SB[j]=0; X=pmul(k,PP); }
        if(!X.inf){ S[j]=X; break; }
      }
    }
    u64 genadds=nadd;
    Wk*ws=malloc(sizeof(Wk)*W); u64*den=malloc(8*W),*pre=malloc(8*W),*iv=malloc(8*W); int*jj=malloc(sizeof(int)*W); int*spec=malloc(sizeof(int)*W);
    adds=reseeds=dpcount=capc=usel=badk=repeats=0;
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    for(u64 i=0;i<W;i++) reseed(&ws[i]);
    i64 found=-1; int done=0; u64 capadds=(u64)(30.0*sq);
    while(!done){
      for(u64 i=0;i<W;i++){
        Wk*w=&ws[i]; int j=(int)((truex(w->R.x)>>DB)&(NJ-1));
        jj[i]=j; u64 d=sb(w->R.x,S[j].x); spec[i]=(d==0); if(d==0) d=R1; den[i]=d;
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
        w->a=addr(w->a,SA[j]); w->b=addr(w->b,SB[j]); w->steps++;
        u64 xt=truex(w->R.x);
        if((xt & mask)==0){
          dpcount++; w->steps=0;
          u64 hsh=(w->R.x*0xD6E8FEB86659FD93ULL)>>44; size_t s=hsh&tmask;
          while(tab[s].used && !(tab[s].x==w->R.x&&tab[s].y==w->R.y)) s=(s+1)&tmask;
          if(tab[s].used){
            if(tab[s].a==w->a&&tab[s].b==w->b){ repeats++; }
            else {
              u64 db_=(tab[s].b+R_-w->b)%R_, da=(w->a+R_-tab[s].a)%R_;
              if(db_==0){ usel++; }
              else { u64 k=mulr(da,invr(db_)); if(verify_k(k)){ found=(i64)k; done=1; break; } else badk++; }
            }
          } else { tab[s]=(Ent){w->R.x,w->R.y,w->a,w->b,1}; }
        } else if(w->steps>cap){ reseed(w); reseeds++; capc++; }
      }
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double secs=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    fprintf(out,"%ld %d %d %d %lu %lu %lu %lu %lu %lu %lu %lu %.4f %ld\n",idx,NJL,ARM,DB,(unsigned long)r,(unsigned long)adds,(unsigned long)genadds,(unsigned long)capc,(unsigned long)dpcount,(unsigned long)usel,(unsigned long)badk,(unsigned long)repeats,secs,(long)found);
    fflush(out);
    free(tab); free(ws); free(den); free(pre); free(iv); free(jj); free(spec);
  }
  return 0;
}
