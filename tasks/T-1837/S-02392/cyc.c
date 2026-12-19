// T-1837: negation-class walk on the abstract group Z_N (N = 2^61-1), classes {x,-x}, canonical rep min(x,N-x),
// jump index = uniform hash of the canonical rep, x' = canon(x + a_i). Restart (random point, history cleared) on any repeat at lag 1..10.
// Counts events by shortest lag and eligible steps per lag. usage: cyc J steps seed
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static const u64 N=(1ULL<<61)-1;
static u64 s0;
static inline u64 sm(u64*s){u64 z=(*s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline u64 mix(u64 x){x^=x>>32;x*=0xD6E8FEB86659FD93ULL;x^=x>>32;x*=0xD6E8FEB86659FD93ULL;x^=x>>32;return x;}
static inline u64 canon(u64 x){u64 m=x>N/2?N-x:x;u64 b=mix(m^0x5DEECE66DABCDEF1ULL)&1;return b?m:(m?N-m:0);}
int main(int argc,char**argv){
  int J=atoi(argv[1]);u64 steps=strtoull(argv[2],0,10);u64 seed=strtoull(argv[3],0,10);
  u64 st=seed*0x9E3779B97F4A7C15ULL+1;u64 a[256];for(int i=0;i<J;i++)a[i]=1+sm(&st)%(N-1);
  u64 capn=0;u64 ev[12]={0},el[12]={0};u64 hist[12];u64 x=canon(sm(&st)%N);int age=0;u64 segn=0;
  hist[0]=x;
  // ring buffer: h[k] = x_{n-k}
  u64 h[11];for(int k=0;k<=10;k++)h[k]=~0ULL;h[0]=x;
  for(u64 t=0;t<steps;t++){
    int i=(int)(((u128)mix(x)*(u64)J)>>64);
    u64 y=x+a[i];if(y>=N)y-=N;y=canon(y);
    // shift
    for(int k=10;k>=1;k--)h[k]=h[k-1];h[0]=y;x=y;segn++;
    int dp=((mix(y^0xC0FFEE1234567ULL)&4095)==0);int lag=0;for(int k=1;k<=10;k++)if(h[k]==y&&(u64)k<=segn){lag=k;break;}
    int cap=(segn>=163840);if(cap)capn++;if(lag||dp||cap){if(lag)ev[lag]++;for(int l=1;l<=10;l++)if(segn>=(u64)l)el[l]+=segn-l+1;
      x=canon(sm(&st)%N);for(int k=0;k<=10;k++)h[k]=~0ULL;h[0]=x;segn=0;}
  }
  for(int l=1;l<=10;l++)if(segn>=(u64)l)el[l]+=segn-l+1;
  printf("{\"cap\":%llu,\"J\":%d,\"steps\":%llu,\"seed\":%llu,\"ev\":[",capn,J,steps,seed);for(int l=1;l<=10;l++)printf("%llu%s",ev[l],l<10?",":"");printf("],\"el\":[");for(int l=1;l<=10;l++)printf("%llu%s",el[l],l<10?",":"");printf("]}\n");return 0;}
