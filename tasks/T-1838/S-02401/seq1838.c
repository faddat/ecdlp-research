// IID step-sequence model of the pairing mechanism.
// Each step: jump index uniform in [0,J), sign uniform +-1, independent.
// A lag-L repeat (window of L steps ending now) occurs iff for every index,
// the signed sum over the window is 0 (generic jump values).
// Arm A (standard): count all matching even lags at a step, restart (clear
//   history) if any lag>=2 matches. Eligible for lag L if depth>=L-1.
// Arm B (detection disabled): never restart. Count raw lag-L repeats and
//   "clean" repeats (no shorter even-lag repeat window ending at any time
//   in (t-L, t]); eligible = all steps after warmup.
// Usage: seq1838 steps seed
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define J 32
static uint64_t rng_state;
static inline uint64_t rnd(void){
    uint64_t x=rng_state; x^=x>>12; x^=x<<25; x^=x>>27; rng_state=x;
    return x*0x2545F4914F6CDD1DULL;
}
// window signed sums per lag index k=1..6 (lag=2k), per jump index
static int8_t wsum[7][J];
static int nonzero[7];
static inline void wadd(int k,int idx,int sign){
    int8_t before=wsum[k][idx];
    int8_t after=before+sign;
    wsum[k][idx]=after;
    if(before==0&&after!=0)nonzero[k]++;
    else if(before!=0&&after==0)nonzero[k]--;
}
int main(int argc,char**argv){
    uint64_t steps=strtoull(argv[1],0,10);
    uint64_t seed=strtoull(argv[2],0,10);
    // ---- Arm A standard ----
    rng_state=seed|1;
    memset(wsum,0,sizeof wsum); memset(nonzero,0,sizeof nonzero);
    // ring of last 12 steps: idx, sign
    int ridx[12]={0}, rsign[12]={0};
    uint64_t cycA[7]={0}, eligA[7]={0}, restarts=0;
    int depth=0; // steps since restart, capped at 12
    for(uint64_t t=0;t<steps;t++){
        uint64_t r=rnd(); int idx=r&(J-1); int sign=(r>>5)&1?1:-1;
        for(int k=1;k<=6;k++){
            int lag=2*k;
            if(depth>=lag-1)eligA[k]++;
            wadd(k,idx,sign);
            if(depth>=lag){ // remove step leaving window: step at t-lag
                int pos=(int)((t-lag)%12);
                wadd(k,ridx[pos],-rsign[pos]);
            }
        }
        ridx[t%12]=idx; rsign[t%12]=sign;
        int any=0;
        for(int k=1;k<=6;k++){
            int lag=2*k;
            if(depth>=lag-1&&nonzero[k]==0){cycA[k]++;any=1;}
        }
        if(any){
            restarts++; depth=0;
            memset(wsum,0,sizeof wsum); memset(nonzero,0,sizeof nonzero);
        }else if(depth<12)depth++;
    }
    // ---- Arm B detection disabled ----
    rng_state=seed|1; // same stream as arm A
    memset(wsum,0,sizeof wsum); memset(nonzero,0,sizeof nonzero);
    memset(ridx,0,sizeof ridx); memset(rsign,0,sizeof rsign);
    uint64_t rawB[7]={0}, cleanB[7]={0}, eligB=0;
    // last time (step index) at which a repeat of lag 2k ended, k=1..6
    int64_t lastrep[7]; for(int k=0;k<7;k++)lastrep[k]=-1000000;
    for(uint64_t t=0;t<steps;t++){
        uint64_t r=rnd(); int idx=r&(J-1); int sign=(r>>5)&1?1:-1;
        for(int k=1;k<=6;k++){
            int lag=2*k;
            wadd(k,idx,sign);
            if(t>=(uint64_t)lag){
                int pos=(int)((t-lag)%12);
                wadd(k,ridx[pos],-rsign[pos]);
            }
        }
        ridx[t%12]=idx; rsign[t%12]=sign;
        if(t>=12)eligB++;
        int rep[7]={0};
        for(int k=1;k<=6;k++){
            int lag=2*k;
            if(t>=(uint64_t)(lag-1)&&nonzero[k]==0)rep[k]=1;
        }
        for(int k=1;k<=6;k++)if(rep[k]){
            int lag=2*k;
            if(t>=12){
                rawB[k]++;
                int clean=1;
                for(int kk=1;kk<k;kk++){
                    // shorter repeat ending in (t-lag, t] : lastrep[kk] > t-lag, or rep[kk] now
                    if(rep[kk]||lastrep[kk]>(int64_t)t-lag)clean=0;
                }
                if(clean)cleanB[k]++;
            }
        }
        for(int k=1;k<=6;k++)if(rep[k])lastrep[k]=(int64_t)t;
    }
    printf("{\"steps\":%llu,\"seed\":%llu,\"restarts\":%llu,\"eligB\":%llu,\"cycA\":[%llu,%llu,%llu,%llu,%llu,%llu],\"eligA\":[%llu,%llu,%llu,%llu,%llu,%llu],\"rawB\":[%llu,%llu,%llu,%llu,%llu,%llu],\"cleanB\":[%llu,%llu,%llu,%llu,%llu,%llu]}\n",
      (unsigned long long)steps,(unsigned long long)seed,(unsigned long long)restarts,(unsigned long long)eligB,
      (unsigned long long)cycA[1],(unsigned long long)cycA[2],(unsigned long long)cycA[3],(unsigned long long)cycA[4],(unsigned long long)cycA[5],(unsigned long long)cycA[6],
      (unsigned long long)eligA[1],(unsigned long long)eligA[2],(unsigned long long)eligA[3],(unsigned long long)eligA[4],(unsigned long long)eligA[5],(unsigned long long)eligA[6],
      (unsigned long long)rawB[1],(unsigned long long)rawB[2],(unsigned long long)rawB[3],(unsigned long long)rawB[4],(unsigned long long)rawB[5],(unsigned long long)rawB[6],
      (unsigned long long)cleanB[1],(unsigned long long)cleanB[2],(unsigned long long)cleanB[3],(unsigned long long)cleanB[4],(unsigned long long)cleanB[5],(unsigned long long)cleanB[6]);
    return 0;
}
