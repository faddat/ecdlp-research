// abstract negation walk on Z_N (class m=min(v,N-v), element chosen by hash bit). Rules: 0 random escape (history lags 2..4), 1 index+1 (history lags 2..4),
// 2 class-function lookahead rule LA(K): g(c) = f(c) unless f^i(c)=c (class) for some even i<=K, then step with index idx(c)+1 (function of the class only)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
static u64 s0=88172645463325252ULL;
static inline u64 mix(u64 z){ z+=0x9E3779B97F4A7C15ULL; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31); }
static u64 rnd(void){ s0^=s0<<13; s0^=s0>>7; s0^=s0<<17; return s0; }
static const u64 N=17592186044399ULL; static int NJL,NJ; static u64 *M;
typedef struct{u64 e,m;}cl;   // element and class id
static inline cl mk(u64 v){ u64 m=v<N-v?v:N-v; cl c; c.m=m; c.e=(mix(m^0x5555)>>63)?m:N-m; return c; }
static inline int idx(u64 m){ return (int)(mix(m)>>(64-NJL)); }
static inline cl stepj(cl c,int j){ u64 v=c.e+M[j]; if(v>=N)v-=N; return mk(v); }
static int KK; static u64 opc=0;
static cl stepc(cl c,int j){ opc++; return stepj(c,j); }
static cl fp(cl c,int d){ int j0=idx(c.m); for(int t=0;t<NJ;t++){ int j=(j0+t)%NJ; cl z=stepc(c,j); cl w=z; int ok=1; for(int i=1;i<KK;i++){ if(w.m==c.m){ok=0;break;} w=(d>0)?fp(w,d-1):stepc(w,idx(w.m)); } if(ok&&w.m==c.m)ok=0; if(ok)return z; } return stepc(c,j0); }
int main(int argc,char**argv){
  NJL=atoi(argv[1]); int DB=atoi(argv[2]); int rule=atoi(argv[3]); int K=atoi(argv[4]); double steps=atof(argv[5]); int capf=atoi(argv[6]); s0^=(u64)atoi(argv[7])*0x9E3779B97F4A7C15ULL; for(int i=0;i<10;i++)rnd();
  NJ=1<<NJL; M=malloc(8*NJ); for(int j=0;j<NJ;j++)M[j]=1+rnd()%(N-1);
  u64 mask=(1ULL<<DB)-1, cap=(u64)capf<<DB; u64 adds=0, dps=0, capr=0, esc=0, since=0, restarts=0;
  KK=K; cl c=mk(1+rnd()%(N-1)); u64 hist[9]; int hn=0; u64 tdp[16]; int tn=0; u64 trapdp=0; int ovr=-1; double total=steps;
  while(adds<total){
    int j=idx(c.m);
    if(rule>=5){ int d=rule-5; cl y2=fp(c,d); adds+=0; /* ops counted in opc */ c=y2; adds++; since++; goto dpcheck; }
    if(rule>=2){
      cl z=c; int bad=0; u64 mn=c.m; int ln=0;
      for(int i=1;i<=K;i++){ z=stepj(z,idx(z.m)); if(z.m==c.m){ bad=1; ln=i; break; } if(rule==3&&z.m<mn)mn=z.m; }
      if(rule<4 && bad && (rule==2 || mn==c.m)){ j=(j+1)%NJ; adds+=K; esc++; }
      if(rule==4){ j=idx(c.m); int tries=0; for(;;){ cl z=stepj(c,j); int b=0; for(int i=1;i<K;i++){ if(z.m==c.m){b=1;break;} z=stepj(z,idx(z.m)); } if(z.m==c.m&&!b)b=1; if(!b||tries>=NJ)break; j=(j+1)%NJ; tries++; adds+=K; } if(tries)esc++; }
    } else if(ovr>=0){ j=ovr; ovr=-1; }
    cl y=stepj(c,j); adds++; since++;
    if(rule<2){ int hit=0; for(int g=2;g<=4;g++){ if(g-1<=hn && hist[g-2]==y.m){hit=g;break;} } memmove(hist+1,hist,7*8); hist[0]=c.m; if(hn<8)hn++;
      if(hit){ esc++; hn=0; ovr=(rule==0)?(j+1+(int)(rnd()%(NJ-1)))%NJ:(j+1)%NJ; if(rule==1){} } }
    c=y;
    dpcheck:
    if((mix(c.m^0xABCD)&mask)==0){ int rep=0; for(int q=0;q<tn&&q<16;q++) if(tdp[q]==c.m) rep=1; if(rep){ trapdp++; since=0; c=mk(1+rnd()%(N-1)); hn=0; ovr=-1; adds+=11; tn=0; } else { dps++; tdp[tn&15]=c.m; tn++; since=0; if(rule<2)hn=0; } }
    else if(since>cap){ capr++; tn=0; since=0; c=mk(1+rnd()%(N-1)); hn=0; ovr=-1; adds+=11; restarts++; }
  }
  printf("rule=%d K=%d J=%d DB=%d x=%.3f capf=%d adds=%.3g dps=%llu spacing/2^DB=%.4f caprestarts=%llu trapdp=%llu per_dp=%.4f esc_per_1e5=%.1f opsper=%.2f\n",rule,K,NJ,DB,(double)(1<<DB)/(2.0*NJ),capf,(double)adds,(unsigned long long)dps,(double)adds/(double)dps/(double)(1<<DB),(unsigned long long)capr,(unsigned long long)trapdp,(double)capr/(double)dps,1e5*esc/(double)adds,(double)opc/(double)(adds));
  return 0;
}
