// Fast iid step-sequence model, same semantics/output as seq1838.c.
// Rolling 64-bit hash per lag window (sum sign*R[idx]); hash==0 candidates
// are verified exactly from the ring buffer, so counts are exact.
// Both arms share one pass over the same stream (arm A restart, arm B never).
// Usage: seq1838_fast steps seed
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#ifndef J
#define J 32
#endif
static uint64_t rng_state;
static inline uint64_t rnd(void){
    uint64_t x=rng_state; x^=x>>12; x^=x<<25; x^=x>>27; rng_state=x;
    return x*0x2545F4914F6CDD1DULL;
}
static uint64_t R[J];
static int ridx[12], rsign[12];
// exact check: window of lag steps ending at t (current step already in ring)
static int exact_zero(uint64_t t,int lag){
    int s[J]; memset(s,0,sizeof s);
    for(int i=0;i<lag;i++){
        uint64_t pos=(t-(uint64_t)i)%12;
        s[ridx[pos]]+=rsign[pos];
    }
    for(int i=0;i<J;i++) if(s[i]) return 0;
    return 1;
}
int main(int argc,char**argv){
    uint64_t steps=strtoull(argv[1],0,10);
    uint64_t seed=strtoull(argv[2],0,10);
    uint64_t rs=0x9E3779B97F4A7C15ULL;
    for(int i=0;i<J;i++){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; R[i]=rs; }
    rng_state=seed|1;
    uint64_t hA[7]={0}, hB[7]={0};
    uint64_t cycA[7]={0}, eligA[7]={0}, restarts=0;
    uint64_t rawB[7]={0}, cleanB[7]={0}, eligB=0;
    int64_t lastrep[7]; for(int k=0;k<7;k++)lastrep[k]=-1000000;
    int depth=0;
    for(uint64_t t=0;t<steps;t++){
        uint64_t r=rnd(); int idx=r&(J-1); int sign=(r>>6)&1?1:-1;
        uint64_t term=sign>0?R[idx]:-R[idx];
        int leave12_idx=ridx[t%12], leave12_sign=rsign[t%12]; // t-12 shares slot
        ridx[t%12]=idx; rsign[t%12]=sign;
        int repA[7]={0}, repB[7]={0};
        for(int k=1;k<=6;k++){
            int lag=2*k;
            // arm B window
            hB[k]+=term;
            if(t>=(uint64_t)lag){
                if(lag==12) hB[k]-= leave12_sign>0?R[leave12_idx]:-R[leave12_idx];
                else { int pos=(int)((t-lag)%12);
                hB[k]-= rsign[pos]>0?R[ridx[pos]]:-R[ridx[pos]]; }
            }
            if(t>=(uint64_t)(lag-1)&&hB[k]==0&&exact_zero(t,lag))repB[k]=1;
            // arm A window (since restart)
            hA[k]+=term;
            if(depth>=lag){
                if(lag==12) hA[k]-= leave12_sign>0?R[leave12_idx]:-R[leave12_idx];
                else { int pos=(int)((t-lag)%12);
                hA[k]-= rsign[pos]>0?R[ridx[pos]]:-R[ridx[pos]]; }
            }
            if(depth>=lag-1){
                eligA[k]++;
                if(hA[k]==0&&exact_zero(t,lag))repA[k]=1;
            }
        }
        if(t>=12)eligB++;
        int any=0;
        for(int k=1;k<=6;k++)if(repA[k]){cycA[k]++;any=1;}
        for(int k=1;k<=6;k++)if(repB[k]){
            int lag=2*k;
            if(t>=12){
                rawB[k]++;
                int clean=1;
                for(int kk=1;kk<k;kk++)
                    if(repB[kk]||lastrep[kk]>(int64_t)t-lag)clean=0;
                if(clean)cleanB[k]++;
            }
        }
        for(int k=1;k<=6;k++)if(repB[k])lastrep[k]=(int64_t)t;
        if(any){
            restarts++; depth=0;
            memset(hA,0,sizeof hA);
        }else if(depth<12)depth++;
    }
    printf("{\"steps\":%llu,\"seed\":%llu,\"restarts\":%llu,\"eligB\":%llu,\"cycA\":[%llu,%llu,%llu,%llu,%llu,%llu],\"eligA\":[%llu,%llu,%llu,%llu,%llu,%llu],\"rawB\":[%llu,%llu,%llu,%llu,%llu,%llu],\"cleanB\":[%llu,%llu,%llu,%llu,%llu,%llu]}\n",
      (unsigned long long)steps,(unsigned long long)seed,(unsigned long long)restarts,(unsigned long long)eligB,
      (unsigned long long)cycA[1],(unsigned long long)cycA[2],(unsigned long long)cycA[3],(unsigned long long)cycA[4],(unsigned long long)cycA[5],(unsigned long long)cycA[6],
      (unsigned long long)eligA[1],(unsigned long long)eligA[2],(unsigned long long)eligA[3],(unsigned long long)eligA[4],(unsigned long long)eligA[5],(unsigned long long)eligA[6],
      (unsigned long long)rawB[1],(unsigned long long)rawB[2],(unsigned long long)rawB[3],(unsigned long long)rawB[4],(unsigned long long)rawB[5],(unsigned long long)rawB[6],
      (unsigned long long)cleanB[1],(unsigned long long)cleanB[2],(unsigned long long)cleanB[3],(unsigned long long)cleanB[4],(unsigned long long)cleanB[5],(unsigned long long)cleanB[6]);
    return 0;
}
