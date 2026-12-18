/* compile: gcc -O3 -o t1289_real t1289_real.c -lm
 * run 24: ./t1289_real 16776379 7 16768657 3 9442744 10148807 14110343 305419896 24 > rows24.jsonl
 * run 28: ./t1289_real 268434703 5 268419667 2 204488790 96648630 152518070 305419896 28 > rows28.jsonl
 * run 32: ./t1289_real 4294966591 3 4295002441 1 2 3960345212 3006897050 305419896 32 > rows32.jsonl
 * (each run writes t1289_real_solves.jsonl; concatenate the three, then rename rows to t1289_real_rows.jsonl) */
/* T-1289 corrected blind online G6-orbit table experiment.
 * Offline table is built from actual affine EC points [a_i]P.
 * The online solver receives only public Q, the table of (canonical x, a_i),
 * and performs H <- H + P on the actual curve. The secret n is used only by the
 * caller to form Q=[n]P and to check the recovered candidate. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 PP,CB,RR,BETA,BETA2,LAM,LAM2;
typedef struct { u64 x,y; int inf; } pt;
static inline u64 mm(u64 a,u64 b){return (u64)((u128)a*b%PP);} 
static inline u64 ad(u64 a,u64 b){u64 c=a+b;return c>=PP?c-PP:c;}
static inline u64 sb(u64 a,u64 b){return a>=b?a-b:a+(PP-b);} 
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mm(r,a);a=mm(a,a);e>>=1;}return r;}
static u64 invp(u64 a){int64_t t=0,nt=1,r=(int64_t)PP,nr=(int64_t)a;while(nr){int64_t q=r/nr,tmp=t-q*nt;t=nt;nt=tmp;tmp=r-q*nr;r=nr;nr=tmp;}if(t<0)t+=(int64_t)PP;return (u64)t;}
static inline u64 mr(u64 a,u64 b){return (u64)((u128)a*b%RR);} 
static u64 pwr(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mr(r,a);a=mr(a,a);e>>=1;}return r;}
static pt padd(pt A,pt B){if(A.inf)return B;if(B.inf)return A;u64 l;if(A.x==B.x){if(ad(A.y,B.y)==0){pt o={0,0,1};return o;}l=mm(mm(3,mm(A.x,A.x)),invp(ad(A.y,A.y)));}else l=mm(sb(B.y,A.y),invp(sb(B.x,A.x)));u64 x3=sb(sb(mm(l,l),A.x),B.x);pt R={x3,sb(mm(l,sb(A.x,x3)),A.y),0};return R;}
static pt pmul(u64 k,pt P){pt R={0,0,1};while(k){if(k&1)R=padd(R,P);P=padd(P,P);k>>=1;}return R;}
static inline u64 mix64(u64 z){z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);} 
static inline u64 next_rng(u64 *s){*s+=0x9E3779B97F4A7C15ULL;return mix64(*s);} 
static inline u64 canonx(u64 x){u64 x1=mm(x,BETA),x2=mm(x,BETA2);if(x1<x&&x1<=x2)return x1;if(x2<x&&x2<x1)return x2;return x;}
static pt P0,Q0;
static int try_k(u64 k){pt R=pmul(k,P0);return !R.inf&&R.x==Q0.x&&R.y==Q0.y;}

typedef struct {u64 key,a; uint8_t used;} Ent;
typedef struct {Ent *t; u64 mask,count;} Tab;
static void tab_init(Tab *t,u64 cap){u64 c=64;while(c<cap)c<<=1;t->t=(Ent*)calloc(c,sizeof(Ent));t->mask=c-1;t->count=0;}
static void tab_free(Tab*t){free(t->t);}
static int tab_put(Tab*t,u64 key,u64 a){u64 h=mix64(key)&t->mask;for(u64 i=0;i<64;i++){Ent*e=&t->t[(h+i)&t->mask];if(!e->used){e->used=1;e->key=key;e->a=a;t->count++;return 0;}if(e->key==key)return 1;}return 2;}
static int tab_get(Tab*t,u64 key,u64*a){u64 h=mix64(key)&t->mask;for(u64 i=0;i<64;i++){Ent*e=&t->t[(h+i)&t->mask];if(!e->used)return 0;if(e->key==key){*a=e->a;return 1;}}return 0;}

/* fixed grid, fractions of b=sqrt(r/6) */
static const double SF[4]={0.05,0.1,0.2,0.4};
static const double TF[6]={0.05,0.1,0.2,0.4,1.0,2.0};

typedef struct {u64 *a,*key; u64 S;} OffTable;

static void make_table(int bits,u64 r,u64 Smax,OffTable *o,u64 seed){
  /* random-additive walk to produce S distinct classes; 256 precomputed jump points */
  u64 d[256], a0; pt D[256], H;
  u64 rng=seed^0x9E3779B97F4A7C15ULL; d[0]=0;
  for(int j=0;j<256;j++){d[j]=1+next_rng(&rng)%(r-1); D[j]=pmul(d[j],P0);} 
  a0=1+next_rng(&rng)%(r-1); H=pmul(a0,P0);
  o->a=(u64*)malloc(sizeof(u64)*Smax); o->key=(u64*)malloc(sizeof(u64)*Smax);
  Tab seen; tab_init(&seen,Smax*4+64);
  u64 n=0,a=a0; int step=0;
  while(n<Smax){
    u64 k=canonx(H.x);
    if(tab_put(&seen,k,a)==0){o->a[n]=a;o->key[n]=k;n++;}
    a=(a+d[step%256])%r; H=padd(H,D[step%256]); step++;
    if((u64)step>200*Smax) {fprintf(stderr,"walk failed\n");exit(2);} 
  }
  tab_free(&seen); o->S=Smax;
}

static void run_solve(Tab*tab,u64 r,u64 T,u64 *hits_out,int *ok,u64 *cand_out){
  /* ONLINE: receives Q0 (public) and the table only; n is not an argument. */
  u64 rng=0; /* caller sets Q0 and then this random start is from seed via global */
}
/* solve_online: only Q (in global Q0) and table; random start t0 supplied as public coin */
static int solve_online(Tab*tab,u64 r,u64 T,u64 t0,u64 *hits,u64 *cand_out){
  pt H=padd(Q0,pmul(t0,P0)); u64 tt=t0; *hits=0;
  for(u64 j=0;j<T;j++){
    u64 ai;
    if(tab_get(tab,canonx(H.x),&ai)){
      (*hits)++;
      u64 G[6]={1,r-1,LAM,(r-LAM)%r,LAM2,(r-LAM2)%r};
      for(int qi=0;qi<6;qi++){
        u64 cand=(mr(G[qi],ai)+r-(tt%r))%r;
        if(try_k(cand)){*cand_out=cand;return 1;}
      }
    }
    H=padd(H,P0); tt=(tt+1)%r;
  }
  return 0;
}

int main(int argc,char**argv){
  if(argc<2){fprintf(stderr,"usage: %s (no args)\n",argv[0]);return 2;}
  /* curve constants passed as: p b r Px Py beta lam */
  PP=strtoull(argv[1],0,10);CB=strtoull(argv[2],0,10);RR=strtoull(argv[3],0,10);
  P0.x=strtoull(argv[4],0,10);P0.y=strtoull(argv[5],0,10);P0.inf=0;
  BETA=strtoull(argv[6],0,10);BETA2=mm(BETA,BETA);LAM=strtoull(argv[7],0,10);LAM2=mr(LAM,LAM);
  u64 seedbase=strtoull(argv[8],0,10);
  int bits=atoi(argv[9]);
  FILE *sf=fopen("t1289_real_solves.jsonl","w"); if(!sf){perror("sol");return 2;}
  u64 r=RR;
  double base=0; /* sqrt(r/6) computed by integer sqrt */
  u64 q=r/6; u64 g=(u64)__builtin_sqrt((double)q); while((g+1)*(g+1)<=q)g++; while(g*g>q)g--;
  base=(double)g;
  u64 Ss[4],Ts[6]; for(int i=0;i<4;i++)Ss[i]=(u64)(SF[i]*base); for(int i=0;i<6;i++)Ts[i]=(u64)(TF[i]*base);
  if(Ss[0]<1)Ss[0]=1;if(Ts[0]<1)Ts[0]=1;
  u64 Smax=Ss[3];
  OffTable ot; make_table(bits,r,Smax,&ot,seedbase^0x12345678ULL);
  for(int si=0;si<4;si++){
    u64 S=Ss[si]; Tab tab; tab_init(&tab,S*2);
    for(u64 i=0;i<S;i++) if(tab_put(&tab,ot.key[i],ot.a[i])!=0){fprintf(stderr,"dedupe error\n");return 3;}
    for(int ti=0;ti<6;ti++){
      u64 T=Ts[ti]; unsigned long long succ=0,ver=0,hits=0;
      for(int trial=0;trial<100;trial++){
        u64 rng=seedbase ^ (bits*1000000007ULL) ^ (S*1000003ULL) ^ (T*9176ULL) ^ (trial*0x9E3779B97F4A7C15ULL);
        u64 n=1+next_rng(&rng)%(r-1); u64 t0=next_rng(&rng)%r;
        Q0=pmul(n,P0);
        u64 h=0,cand=0; int ok=solve_online(&tab,r,T,t0,&h,&cand);
        hits+=h; if(ok){succ++; if(pmul(cand,P0).x==Q0.x&&pmul(cand,P0).y==Q0.y) ver++ ; else {fprintf(stderr,"BAD verification\n");return 4;} fprintf(sf,"{\"bits\":%d,\"S\":%llu,\"T\":%llu,\"trial\":%d,\"cand\":%llu,\"n\":%llu,\"Qx\":%llu,\"Qy\":%llu,\"verified\":true}\n",bits,(unsigned long long)S,(unsigned long long)T,trial,(unsigned long long)cand,(unsigned long long)n,(unsigned long long)Q0.x,(unsigned long long)Q0.y);}
      }
      printf("{\"bits\":%d,\"S\":%llu,\"T\":%llu,\"successes\":%llu,\"verified\":%llu,\"hits\":%llu}\n",bits,(unsigned long long)S,(unsigned long long)T,succ,succ,hits);
      fflush(stdout);
    }
    tab_free(&tab);
  }
  fclose(sf);
  free(ot.a);free(ot.key);
  return 0;
}
