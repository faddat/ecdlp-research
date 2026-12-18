// exhaustive enumeration of leak classes over all n in [1,r-1]; leak mask = |k1| | |k2| (column i has an add iff bit i set)
// usage: enum r v1a v1b v2a v2b nthreads  -> lines "mask count"
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <pthread.h>
typedef __int128 I; typedef long long ll;
static ll R,v1a,v1b,v2a,v2b; static int NT; static uint32_t *H[64];
static I fdiv(I a,I b){ I q=a/b; if((a%b!=0)&&((a<0)!=(b<0))) q--; return q; }
static I rdiv(I a,I b){ if(b<0){a=-a;b=-b;} return fdiv(2*a+b,2*b); }
static void *work(void*arg){ int t=(int)(long)arg; I det=(I)v1a*v2b-(I)v1b*v2a; uint32_t*h=H[t];
 ll lo=1+(ll)((I)(R-1)*t/NT), hi=1+(ll)((I)(R-1)*(t+1)/NT);
 for(ll n=lo;n<hi;n++){ I c1=rdiv((I)n*v2b,det), c2=rdiv(-(I)n*v1b,det);
  I k1=n-c1*v1a-c2*v2a, k2=-c1*v1b-c2*v2b; if(k1<0)k1=-k1; if(k2<0)k2=-k2;
  uint64_t m=(uint64_t)(k1|k2); if(m>>22){fprintf(stderr,"too big\n");exit(1);} h[m]++; }
 return 0; }
int main(int c,char**v){ R=atoll(v[1]);v1a=atoll(v[2]);v1b=atoll(v[3]);v2a=atoll(v[4]);v2b=atoll(v[5]);NT=atoi(v[6]);
 pthread_t th[64]; for(int t=0;t<NT;t++){H[t]=calloc(1<<22,4); pthread_create(&th[t],0,work,(void*)(long)t);}
 for(int t=0;t<NT;t++)pthread_join(th[t],0);
 for(uint32_t m=0;m<(1u<<22);m++){ ll s=0; for(int t=0;t<NT;t++)s+=H[t][m]; if(s)printf("%u %lld\n",m,s);} return 0; }
