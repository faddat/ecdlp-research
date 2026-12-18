// rho2.c: r-adding DP rho on y^2=x^3+ax+b over F_p (p<2^62), general prime-order curves.
//   variant 0: plain walk; variant 1: negation-map walk (canonical y <= p/2, sign tracked lazily), optional 2-4 cycle escape.
// usage: rho2 instances.txt first last variant(0|1|2=both) njl esc(0|1) [W] [outfile]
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
static u64 invr(u64 a){ return powr(a,R_-2); }

static u64 rs[4];
static inline u64 rotl(u64 x,int k){ return (x<<k)|(x>>(64-k)); }
static u64 rnd(void){ u64 r=rotl(rs[1]*5,7)*9, t=rs[1]<<17; rs[2]^=rs[0]; rs[3]^=rs[1]; rs[1]^=rs[2]; rs[0]^=rs[3]; rs[2]^=t; rs[3]=rotl(rs[3],45); return r; }
static void seedr(u64 s){ for(int i=0;i<4;i++){ s+=0x9E3779B97F4A7C15ULL; u64 z=s; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; rs[i]=z^(z>>31);} }
static u64 rndr(void){ return rnd()%R_; }
typedef struct { u64 x,y; int inf; } Pt;
static Pt padd(Pt A,Pt B){
  if(A.inf) return B; if(B.inf) return A;
  u64 l;
  if(A.x==B.x){
    if(ad(A.y,B.y)==0){ Pt O={0,0,1}; return O; }
    u64 x2=mm(A.x,A.x); u64 num=ad(ad(ad(x2,x2),x2),A_M); l=mm(num,minv(ad(A.y,A.y)));
  } else l=mm(sb(B.y,A.y),minv(sb(B.x,A.x)));
  Pt C; C.inf=0; C.x=sb(sb(mm(l,l),A.x),B.x); C.y=sb(mm(l,sb(A.x,C.x)),A.y); return C;
}
static Pt pmul(u64 k,Pt P){ Pt R={0,0,1}; while(k){ if(k&1) R=padd(R,P); P=padd(P,P); k>>=1;} return R; }
#define MAXM 128
static int NJL=8, NJ, M, DB;
static Pt *S; static u64 *SA;
typedef struct { u64 x,y,a,b; int tgt; int used; } Ent;
static Ent *tab; static u64 tmask;
typedef struct { Pt R; u64 a,b; int tgt; u64 steps; } Wk;
static Pt PP, QQ[MAXM];
// affine forest: k_i = al[i]*k_par[i] + be[i]
static int par[MAXM]; static u64 al[MAXM], be[MAXM], val[MAXM]; static int solved[MAXM];
static void findr(int i,int*root,u64*A,u64*B){
  if(par[i]==i){ *root=i; *A=1; *B=0; return; }
  int rp; u64 Ap,Bp; findr(par[i],&rp,&Ap,&Bp);
  u64 nA=mulr(al[i],Ap), nB=addr(mulr(al[i],Bp),be[i]);
  par[i]=rp; al[i]=nA; be[i]=nB; *root=rp; *A=nA; *B=nB;
}
static inline u64 subr(u64 a,u64 b){ return a>=b?a-b:a+R_-b; }
static inline int jidx(u64 x){ return (int)((x*0x9E3779B97F4A7C15ULL)>>(64-NJL)); }
static void reseed(Wk*w){
  for(;;){
    int t=(int)(rnd()%M); u64 a=rndr(), b=1+rnd()%(R_-1);
    Pt R=padd(pmul(a,PP),pmul(b,QQ[t])); if(R.inf) continue;
    w->R=R; w->a=a; w->b=b; w->tgt=t; w->steps=0; return;
  }
}
int main(int argc,char**argv){
  // usage: rho17 sessions.txt first last m [W] [outfile]
  FILE*f=fopen(argv[1],"r"); int first=atoi(argv[2]),last=atoi(argv[3]); M=atoi(argv[4]); u64 W=64; if(argc>5) W=atoi(argv[5]);
  FILE*out=stdout; if(argc>6) out=fopen(argv[6],"a");
  NJ=1<<NJL; S=malloc(sizeof(Pt)*NJ); SA=malloc(8*NJ);
  static char line[1<<16];
  while(fgets(line,sizeof line,f)){
    long sid; u64 p,a,b,r,px,py,seed; int mmax;
    char*q=line; int n;
    if(sscanf(q,"%ld %llu %llu %llu %llu %llu %llu %llu %d%n",&sid,&p,&a,&b,&r,&px,&py,&seed,&mmax,&n)!=9) continue;
    q+=n;
    if(sid<first||sid>=last) continue;
    u64 qx[MAXM],qy[MAXM];
    for(int i=0;i<mmax;i++){ int n2; if(sscanf(q,"%llu %llu%n",&qx[i],&qy[i],&n2)!=2){ fprintf(stderr,"bad line\n"); return 1; } q+=n2; }
    P_=p; R_=r; u64 inv=1; for(int i=0;i<7;i++) inv*=2-P_*inv; PINV=-inv;
    R1=(u64)(((u128)1<<64)%P_); R2=(u64)(((u128)R1*R1)%P_);
    seedr(seed*7+M+12345);
    A_M=tom(a%p); PP=(Pt){tom(px),tom(py),0};
    for(int i=0;i<M;i++) QQ[i]=(Pt){tom(qx[i]),tom(qy[i]),0};
    double sq=sqrt((double)r);
    DB=(int)floor(log2(sq/3200.0)+0.5); if(DB<2) DB=2; if(getenv("DBO")) DB=atoi(getenv("DBO"));
    u64 mask=((u64)1<<DB)-1; u64 cap=40*((u64)1<<DB);
    size_t tsz=1<<22; tab=calloc(tsz,sizeof(Ent)); tmask=tsz-1;
    for(int j=0;j<NJ;j++){ for(;;){ SA[j]=rndr(); Pt X=pmul(SA[j],PP); if(!X.inf){ S[j]=X; break; } } }
    for(int i=0;i<M;i++){ par[i]=i; al[i]=1; be[i]=0; solved[i]=0; val[i]=0; }
    int unsolved=M;
    u64 adds=0,dpcount=0,entries=0,useless=0,wasted=0,p_within=0,p_merge=0,p_xsolve=0,restarts=0,wasted_solved=0,wasted_samecomp=0;
    Wk*ws=malloc(sizeof(Wk)*W); u64*den=malloc(8*W),*pre=malloc(8*W),*iv=malloc(8*W); int*jj=malloc(sizeof(int)*W); int*spec=malloc(sizeof(int)*W);
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    for(u64 i=0;i<W;i++) reseed(&ws[i]);
    int done=0; double capx=getenv("CAPX")?atof(getenv("CAPX")):1e18; u64 capadds=(u64)(capx*sq);
    // time-line of productive collisions (additions at which each happened)
    u64 prod_at[MAXM]; int nprod=0;
    while(!done){
      for(u64 i=0;i<W;i++){ Wk*w=&ws[i]; int j=jidx(w->R.x); jj[i]=j; u64 d=sb(w->R.x,S[j].x); spec[i]=(d==0); if(d==0) d=R1; den[i]=d; }
      u64 acc=R1; for(u64 i=0;i<W;i++){ pre[i]=acc; acc=mm(acc,den[i]); }
      u64 ia=minv(acc);
      for(i64 ii=W-1;ii>=0;ii--){ iv[ii]=mm(ia,pre[ii]); ia=mm(ia,den[ii]); }
      for(u64 i=0;i<W&&!done;i++){
        Wk*w=&ws[i]; int j=jj[i]; adds++; if(adds>capadds){ done=2; break; }
        if(spec[i]){ Pt X=padd(w->R,S[j]); if(X.inf){ reseed(w); restarts++; continue; } w->R=X; }
        else {
          u64 l=mm(sb(w->R.y,S[j].y),iv[i]);
          u64 x3=sb(sb(mm(l,l),w->R.x),S[j].x); u64 y3=sb(mm(l,sb(w->R.x,x3)),w->R.y);
          w->R.x=x3; w->R.y=y3;
        }
        w->a=addr(w->a,SA[j]); w->steps++;
        if((w->R.x & mask)==0){
          dpcount++; w->steps=0;
          u64 hsh=(w->R.x*0xD6E8FEB86659FD93ULL)>>40; size_t s=hsh&tmask;
          while(tab[s].used && !(tab[s].x==w->R.x&&tab[s].y==w->R.y)) s=(s+1)&tmask;
          if(!tab[s].used){ tab[s]=(Ent){w->R.x,w->R.y,w->a,w->b,w->tgt,1}; entries++; }
          else {
            Ent*e=&tab[s];
            if(e->a==w->a&&e->b==w->b&&e->tgt==w->tgt){ useless++; wasted++; }
            else {
              int r1,r2; u64 A1,B1,A2,B2; findr(e->tgt,&r1,&A1,&B1); findr(w->tgt,&r2,&A2,&B2);
              u64 u=mulr(e->b,A1), v=mulr(w->b,A2);
              u64 wv=addr(subr(w->a,e->a), subr(mulr(w->b,B2),mulr(e->b,B1)));
              int prod=0,kind=0;
              if(r1==r2){
                u64 c=subr(u,v);
                if(c==0){ wasted++; wasted_samecomp++; }
                else if(solved[r1]){ wasted++; wasted_solved++; }
                else { val[r1]=mulr(wv,invr(c)); solved[r1]=1; unsolved--; prod=1; kind=(e->tgt==w->tgt)?0:2; }
              } else {
                if(solved[r1]&&solved[r2]){ wasted++; wasted_solved++; }
                else if(solved[r1]){ u64 t=subr(mulr(u,val[r1]),wv); val[r2]=mulr(t,invr(v)); solved[r2]=1; unsolved--; prod=1; kind=2; }
                else if(solved[r2]){ u64 t=addr(wv,mulr(v,val[r2])); val[r1]=mulr(t,invr(u)); solved[r1]=1; unsolved--; prod=1; kind=2; }
                else { u64 iu=invr(u); par[r1]=r2; al[r1]=mulr(v,iu); be[r1]=mulr(wv,iu); unsolved--; prod=1; kind=1; }
              }
              if(prod){ if(kind==0) p_within++; else if(kind==1) p_merge++; else p_xsolve++; prod_at[nprod++]=adds; if(unsolved==0){ done=1; break; } }
            }
          }
          reseed(w); restarts++;   // standard multi-target rho: restart at a fresh random start (random target) after every DP
        } else if(w->steps>cap){ reseed(w); restarts++; }
      }
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double secs=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    int verified=0; u64 ks[MAXM];
    if(done==1){ for(int i=0;i<M;i++){ int rt; u64 A,B; findr(i,&rt,&A,&B); u64 k=addr(mulr(A,val[rt]),B); ks[i]=k; Pt X=pmul(k,PP); if(!X.inf&&X.x==QQ[i].x&&X.y==QQ[i].y) verified++; } }
    fprintf(out,"%ld %d %lu %d %d %lu %lu %lu %lu %lu %lu %lu %lu %lu %lu %lu %lu %.6f",sid,M,(unsigned long)r,DB,verified,(unsigned long)adds,(unsigned long)dpcount,(unsigned long)entries,(unsigned long)useless,(unsigned long)wasted,(unsigned long)p_within,(unsigned long)p_merge,(unsigned long)p_xsolve,(unsigned long)restarts,(unsigned long)wasted_solved,(unsigned long)wasted_samecomp,(unsigned long)(done==1),secs);
    // half-time marks: additions at which 1st, 25%,50%,75% productive collisions happened
    if(done==1){ fprintf(out," %lu %lu %lu",(unsigned long)prod_at[0],(unsigned long)prod_at[(M-1)/2],(unsigned long)prod_at[M-1]); for(int i=0;i<M;i++) fprintf(out," %lu",(unsigned long)ks[i]); }
    fprintf(out,"\n"); fflush(out);
    free(tab); free(ws); free(den); free(pre); free(iv); free(jj); free(spec);
  }
  return 0;
}
