/* T-1247: DP rho memory-access calibration: scattered vs block-bucket table.
 * Generic additive-group representation of a certified prime-order E(Fp):
 * state (a,b) means [a]P+[b]Q with value x=a+b*d mod r.  One step is one
 * group addition.  DP condition: low DPBITS bits of x are zero.
 * Two table layouts are measured on identical solves:
 *   naive   : one 24-byte entry per 64-byte block, open addressing, one block
 *             transfer charged per probed entry block;
 *   blocked : 8 entries per block, bucket hashing (one block transfer charged
 *             per bucket probe).
 * The block-transfer count is a deterministic instrumented table-level
 * simulator: every table-block read is counted; cache reuse is not modelled.
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

typedef uint64_t u64; typedef unsigned __int128 u128;
#define BLOCK_ENTRIES 8
#define DPBITS 2
#define L 32

static u64 R;

static inline u64 addm(u64 a, u64 b) { u64 s=a+b; return s>=R ? s-R : s; }
static inline u64 mulm(u64 a, u64 b) { return (u64)((u128)a*b % R); }
static u64 powm(u64 a, u64 e) { u64 x=1; while(e){ if(e&1)x=mulm(x,a); a=mulm(a,a); e>>=1;} return x; }
static u64 sm64(u64 *s){ u64 z=(*s+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31); }

typedef struct { u64 key; u64 a; u64 b; } Ent;   /* key = x+1; 0 = empty; 24 bytes */

typedef struct {
  int variant, block;
  u64 cap, nb, mask;
  Ent *tab;
  u64 transfers;
  int solved;
  u64 d;
} Tab;

static inline u64 h64(u64 x){ x += 0x9E3779B97F4A7C15ULL; x=(x^(x>>30))*0xBF58476D1CE4E5B9ULL; x=(x^(x>>27))*0x94D049BB133111EBULL; return x^(x>>31); }

static void tab_init(Tab *T, int variant, u64 cap, u64 d){
  T->variant=variant; T->block= variant?BLOCK_ENTRIES:1;
  T->cap=cap; T->nb = variant ? cap/BLOCK_ENTRIES : cap; T->mask=T->nb-1; T->d=d;
  T->tab = calloc(cap, sizeof(Ent));
  T->transfers=0; T->solved=0;
}
static void tab_free(Tab *T){ free(T->tab); T->tab=NULL; }

/* Try to insert (x,a,b).  Returns 1 if a valid collision d is found. */
static int tab_try(Tab *T, u64 x, u64 a, u64 b){
  u64 key=x+1;
  if (!T->variant) {
    u64 i = h64(x) & T->mask;
    for (;;) {
      T->transfers++;
      Ent *e=&T->tab[i];
      if (!e->key) { e->key=key; e->a=a; e->b=b; return 0; }
      if (e->key==key) {
        if (e->a!=a || e->b!=b) {
          if (e->b!=b) {
            u64 den=(e->b + R - b)%R;
            u64 num=(a + R - e->a)%R;
            u64 cand=mulm(num, powm(den,R-2));
            if (cand==T->d) { T->solved=1; return 1; }
          }
        }
        return 0;
      }
      i=(i+1)&T->mask;
    }
  } else {
    u64 bi = h64(x) & T->mask;
    for (;;) {
      T->transfers++;
      Ent *B=&T->tab[bi*BLOCK_ENTRIES];
      int empty=-1;
      for (int j=0;j<BLOCK_ENTRIES;j++) {
        Ent *e=&B[j];
        if (!e->key) { if (empty<0) empty=j; continue; }
        if (e->key==key) {
          if (e->a!=a || e->b!=b) {
            if (e->b!=b) {
              u64 den=(e->b + R - b)%R;
              u64 num=(a + R - e->a)%R;
              u64 cand=mulm(num, powm(den,R-2));
              if (cand==T->d) { T->solved=1; return 1; }
            }
          }
          return 0;
        }
      }
      if (empty>=0) { B[empty].key=key; B[empty].a=a; B[empty].b=b; return 0; }
      bi=(bi+1)&T->mask;
    }
  }
}

static double now_sec(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static u64 solve_one(int variant, u64 d, u64 seed, u64 *transfers_out, double *sec_out, u64 cap){
  u64 JA[L], JB[L], JD[L];
  u64 rs=seed;
  for (int j=0;j<L;j++){ JA[j]=sm64(&rs)%R; JB[j]=sm64(&rs)%R; JD[j]=(JA[j]+mulm(JB[j],d))%R; }
  Tab T; tab_init(&T, variant, cap, d);
  u64 mask=(1ULL<<DPBITS)-1;
  u64 steps=0;
  double t0=now_sec();
  for (;;) {
    u64 a=sm64(&rs)%R, b=sm64(&rs)%R;
    u64 x=(a+mulm(b,d))%R;
    for (u64 trail=0; trail < (16ULL<<DPBITS); trail++) {
      u64 j=(u64)(x * 0x9E3779B97F4A7C15ULL) >> 59;
      x=addm(x,JD[j]); a=addm(a,JA[j]); b=addm(b,JB[j]); steps++;
      if ((x & mask)==0) {
        if (tab_try(&T,x,a,b)) {
          double t1=now_sec();
          *transfers_out=T.transfers; *sec_out=t1-t0;
          tab_free(&T); return steps;
        }
        break; /* new trail from a fresh random state */
      }
    }
  }
}

int main(int argc, char **argv){
  if (argc<4){ fprintf(stderr,"usage: %s bits n seed [out]\n",argv[0]); return 2; }
  int bits=atoi(argv[1]); int n=atoi(argv[2]); u64 seed=strtoull(argv[3],0,10);
  switch(bits){
    case 24: R=16777571ULL; break;
    case 28: R=268421369ULL; break;
    case 32: R=4295093441ULL; break;
    case 36: R=40931845343ULL; break;
    default: fprintf(stderr,"bad bits\n"); return 2;
  }
  u64 sq=1; { u64 x=R; sq=1; while(sq<4* (u64)(sqrtl((long double)R))) sq<<=1; }
  u64 cap=1; while(cap < 4* (u64)(sqrtl((long double)R))) cap<<=1;
  u64 rs=seed;
  FILE *out = argc>4 ? fopen(argv[4],"w") : stdout;
  fprintf(out,"{\"bits\":%d,\"r\":%llu,\"n\":%d,\"dpbits\":%d,\"block_entries\":%d,\"cap\":%llu,\"block_bytes\":64,\"records\":[",bits,(unsigned long long)R,n,DPBITS,BLOCK_ENTRIES,(unsigned long long)cap);
  for (int i=0;i<n;i++){
    u64 d=1+sm64(&rs)%(R-1);
    u64 ts=seed*1315423911ULL + (u64)i*1000003ULL + 17;
    u64 tr1,tr2; double s1,s2;
    u64 st1=solve_one(0,d,ts,&tr1,&s1,cap);
    u64 st2=solve_one(1,d,ts,&tr2,&s2,cap);
    double ns1=s1*1e9/(double)st1, ns2=s2*1e9/(double)st2;
    fprintf(out,"%s{\"idx\":%d,\"d\":%llu,\"naive\":{\"steps\":%llu,\"transfers\":%llu,\"seconds\":%.6f,\"ns_per_step\":%.2f},\"blocked\":{\"steps\":%llu,\"transfers\":%llu,\"seconds\":%.6f,\"ns_per_step\":%.2f}}",
      i?",":"",i,(unsigned long long)d,(unsigned long long)st1,(unsigned long long)tr1,s1,ns1,(unsigned long long)st2,(unsigned long long)tr2,s2,ns2);
    fflush(out);
  }
  fprintf(out,"]}\n"); if(argc>4) fclose(out);
  return 0;
}
