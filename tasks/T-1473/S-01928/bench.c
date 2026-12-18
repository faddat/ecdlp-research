#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static uint64_t sm64(uint64_t *s){ uint64_t z=(*s+=0x9e3779b97f4a7c15ULL); z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; return z^(z>>31); }
static double now_ns(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec*1e9+ts.tv_nsec; }
typedef struct{ uint64_t key,val; } Entry;
static Entry *tab; static uint64_t SLOTS, MASK;
static inline uint64_t hash64(uint64_t x){ x^=x>>33; x*=0xff51afd7ed558ccdULL; x^=x>>33; x*=0xc4ceb9fe1a85ec53ULL; x^=x>>33; return x; }
static inline void insert(uint64_t key,uint64_t val){
  uint64_t h=hash64(key)&MASK;
  while(tab[h].key) h=(h+1)&MASK;
  tab[h].key=key; tab[h].val=val;
}
static inline uint64_t lookup(uint64_t key){
  uint64_t h=hash64(key)&MASK;
  while(1){ uint64_t k=tab[h].key; if(k==key) return tab[h].val; if(!k) return 0; h=(h+1)&MASK; }
}
int main(int argc,char**argv){
  int lg=atoi(argv[1]); SLOTS=1ULL<<lg; MASK=SLOTS-1;
  uint64_t nent=SLOTS/2;
  tab=calloc(SLOTS,sizeof(Entry));
  uint64_t *keys=malloc(nent*8);
  uint64_t seed=0x123456789abcdefULL;
  for(uint64_t i=0;i<nent;i++){ uint64_t k; do{ k=sm64(&seed); }while(!k); keys[i]=k; }
  // insertion timing (values: deterministic function of key, for sample verification)
  double t0=now_ns();
  for(uint64_t i=0;i<nent;i++) insert(keys[i], hash64(keys[i]^0xabcdef1234567ULL));
  double ins_ns=now_ns()-t0;
  if(!strcmp(argv[2],"sample")){
    for(int i=0;i<100;i++){ uint64_t k=keys[(uint64_t)i*nent/100]; printf("%llu %llu\n",(unsigned long long)k,(unsigned long long)lookup(k)); }
    return 0;
  }
  // rewire values into a random chain over existing keys for dependent lookups
  for(uint64_t i=0;i<nent;i++){
    uint64_t h=hash64(keys[i])&MASK; while(tab[h].key!=keys[i]) h=(h+1)&MASK;
    tab[h].val=keys[sm64(&seed)%nent];
  }
  uint64_t iters=strtoull(argv[3],0,10);
  if(!strcmp(argv[2],"dep")){
    uint64_t key=keys[0]; t0=now_ns();
    for(uint64_t i=0;i<iters;i++) key=lookup(key);
    printf("%.1f %llu %.2f\n",now_ns()-t0,(unsigned long long)key,ins_ns/nent);
  } else if(!strcmp(argv[2],"hit")||!strcmp(argv[2],"miss")){
    int miss=!strcmp(argv[2],"miss");
    uint64_t nq=1<<20; uint64_t *q=malloc(nq*8);
    for(uint64_t i=0;i<nq;i++) q[i]= miss? (sm64(&seed)|1ULL) : keys[sm64(&seed)%nent];
    uint64_t sum=0; t0=now_ns();
    for(uint64_t i=0;i<iters;i++) sum+=lookup(q[i&(nq-1)]);
    printf("%.1f %llu %.2f\n",now_ns()-t0,(unsigned long long)sum,ins_ns/nent);
  }
  return 0;
}
