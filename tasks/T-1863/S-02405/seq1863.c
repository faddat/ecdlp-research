// T-1863: iid sequence model, clean lag-2k repeats stratified by
// distinct jump-index count d in the window. J=32, arm B (never restart).
// Rolling hash repeat detection + exact verification from ring buffer.
// Usage: seq1863 steps seed
// Output JSON: elig[k][d], clean[k][d], raw[k][d] for k=1..6, d=0..12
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
static uint64_t R[J];
static int ridx[12], rsign[12];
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
    uint64_t h[7]={0};
    static int8_t cnt[7][J];
    int distinct[7]={0};
    static uint64_t elig[7][13], clean[7][13], raw[7][13];
    int64_t lastrep[7]; for(int k=0;k<7;k++)lastrep[k]=-1000000;
    for(uint64_t t=0;t<steps;t++){
        uint64_t r=rnd(); int idx=r&(J-1); int sign=(r>>5)&1?1:-1;
        uint64_t term=sign>0?R[idx]:-R[idx];
        int leave12_idx=ridx[t%12], leave12_sign=rsign[t%12];
        ridx[t%12]=idx; rsign[t%12]=sign;
        int rep[7]={0}; int dist[7]={0};
        for(int k=1;k<=6;k++){
            int lag=2*k;
            h[k]+=term;
            if(cnt[k][idx]==0)distinct[k]++;
            cnt[k][idx]++;
            if(t>=(uint64_t)lag){
                int li,ls;
                if(lag==12){li=leave12_idx;ls=leave12_sign;}
                else{int pos=(int)((t-lag)%12);li=ridx[pos];ls=rsign[pos];}
                h[k]-= ls>0?R[li]:-R[li];
                cnt[k][li]--;
                if(cnt[k][li]==0)distinct[k]--;
            }
            dist[k]=distinct[k];
            if(t>=(uint64_t)(lag-1)&&h[k]==0&&exact_zero(t,lag))rep[k]=1;
        }
        if(t>=12){
            for(int k=1;k<=6;k++){
                elig[k][dist[k]]++;
                if(rep[k]){
                    raw[k][dist[k]]++;
                    int cl=1;
                    for(int kk=1;kk<k;kk++)
                        if(rep[kk]||lastrep[kk]>(int64_t)t-2*k)cl=0;
                    if(cl)clean[k][dist[k]]++;
                }
            }
        }
        for(int k=1;k<=6;k++)if(rep[k])lastrep[k]=(int64_t)t;
    }
    printf("{\"steps\":%llu,\"seed\":%llu,\"elig\":[",(unsigned long long)steps,(unsigned long long)seed);
    for(int k=1;k<=6;k++){printf("%s[",k>1?",":"");
        for(int d=0;d<13;d++)printf("%s%llu",d?",":"",(unsigned long long)elig[k][d]);
        printf("]");}
    printf("],\"clean\":[");
    for(int k=1;k<=6;k++){printf("%s[",k>1?",":"");
        for(int d=0;d<13;d++)printf("%s%llu",d?",":"",(unsigned long long)clean[k][d]);
        printf("]");}
    printf("],\"raw\":[");
    for(int k=1;k<=6;k++){printf("%s[",k>1?",":"");
        for(int d=0;d<13;d++)printf("%s%llu",d?",":"",(unsigned long long)raw[k][d]);
        printf("]");}
    printf("]}\n");
    return 0;
}
