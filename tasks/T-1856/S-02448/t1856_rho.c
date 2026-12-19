/* T-1856 wall-clock DP-rho timing on j=0 curves (fresh code, agent g04).
   Point: zero flag z, affine (x,y), sign s=+1/-1 meaning actual y = s>0 ? y : P-y.
   Canonical form: x < P/2 with sign absorbed. Walk R = a*P + b*Q.
   DP: canonical x mod 2^DB == 0. J=256 classes: cls = x mod J on canonical point.
   Fruitless cycle: canonical point equals one of last 4 -> escape det (cls+1)%J or random.
   Hash table keeps first (a,b) per DP; collision -> k=(a1-a2)/(b2-b1) mod r; verify k*P==Q.
   argv: p b r Px Py DB escape n_runs seed  -> one JSON line per run. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

static uint64_t P, R;
static inline uint64_t mmul(uint64_t a, uint64_t b){ return (uint64_t)(((__uint128_t)a*b) % P); }
static uint64_t inv(uint64_t a){
    __int128 t=0,nt=1, rr=(__int128)P, nr=(__int128)a;
    while(nr){ __int128 q=rr/nr, tmp; tmp=t-q*nt; t=nt; nt=tmp; tmp=rr-q*nr; rr=nr; nr=tmp; }
    if(t<0) t+=(__int128)P;
    return (uint64_t)t;
}
static inline uint64_t psub(uint64_t a, uint64_t b){ return a>=b? a-b : a+(P-b); }
static uint64_t Rinv(uint64_t a){
    __int128 t=0,nt=1, rr=(__int128)R, nr=(__int128)a;
    while(nr){ __int128 q=rr/nr, tmp; tmp=t-q*nt; t=nt; nt=tmp; tmp=rr-q*nr; rr=nr; nr=tmp; }
    if(t<0) t+=(__int128)R;
    return (uint64_t)t;
}
static inline uint64_t Rmul(uint64_t a, uint64_t b){ return (uint64_t)(((__uint128_t)a*b) % R); }

typedef struct { uint64_t x, y; int s; int z; } cpt; /* actual point (x, s*y) with s=-1 meaning P-y */
static cpt mkzero(void){ cpt c; c.x=0;c.y=0;c.s=1;c.z=1; return c; }
static int padd(cpt A, cpt B, cpt *Rp){
    if(A.z){ *Rp=B; return 0; }
    if(B.z){ *Rp=A; return 0; }
    uint64_t ya = A.s>0? A.y : P-A.y;
    uint64_t yb = B.s>0? B.y : P-B.y;
    if(A.x==B.x){
        if((ya+yb)%P==0){ *Rp=mkzero(); return 0; }
        uint64_t l = mmul(mmul(3,mmul(A.x,A.x)), inv(mmul(2,ya)));
        uint64_t x3 = psub(psub(mmul(l,l),A.x),B.x);
        uint64_t y3 = psub(mmul(l,psub(A.x,x3)), ya);
        Rp->x=x3;
        Rp->y=y3; Rp->s=1; Rp->z=0;
        if(Rp->y==0){ Rp->y=0; Rp->s=1; }
        return 0;
    }
    uint64_t l = mmul(psub(yb,ya), inv(psub(B.x,A.x)));
    uint64_t x3 = psub(psub(mmul(l,l),A.x),B.x);
    uint64_t y3 = psub(mmul(l,psub(A.x,x3)), ya);
    Rp->x=x3; Rp->y=y3; Rp->s=1; Rp->z=0;
    if(Rp->y==0){ Rp->y=0; Rp->s=1; }
    return 0;
}
static void cneg(cpt *A){ if(A->z) return; if(A->y==0) return; A->s = -A->s; }
static int is_zero(cpt A){ return A.z; }

static uint64_t rs;
static inline uint64_t rnd(void){
    rs += 0x9E3779B97F4A7C15ULL;
    uint64_t z=rs;
    z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;
    z=(z^(z>>27))*0x94D049BB133111EBULL;
    return z^(z>>31);
}

#define J 256
static uint64_t js[J];
static cpt jp[J];

static double now_s(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void mulP(cpt Q, uint64_t n, cpt *Rp){
    cpt Rr=mkzero(), S=Q;
    while(n){ if(n&1){ cpt T; padd(Rr,S,&T); Rr=T; } cpt T; padd(S,S,&T); S=T; n>>=1; }
    *Rp=Rr;
}

static uint64_t *hx,*ha,*hb; static uint32_t *hw; static uint8_t *hu; static uint64_t cap;
static inline uint64_t hh(uint64_t x){ return (x*0x9E3779B97F4A7C15ULL)>>16; }

int main(int argc, char **argv){
    if(argc<10){ fprintf(stderr,"args\n"); return 1; }
    P = strtoull(argv[1],0,10);
    strtoull(argv[2],0,10);
    R = strtoull(argv[3],0,10);
    uint64_t Px = strtoull(argv[4],0,10), Py = strtoull(argv[5],0,10);
    int DB = atoi(argv[6]);
    int esc = atoi(argv[7]);
    int nrun = atoi(argv[8]);
    uint64_t seed = strtoull(argv[9],0,10);
    cpt Pv = { Px, Py, 1, 0 };
    rs = seed*0x2545F4914F6CDD1DULL + 12345;
    for(int i=0;i<J;i++){
        js[i] = 1 + rnd() % 1024;
        mulP(Pv, js[i], &jp[i]);
    }
    uint64_t dpmask = (1ULL<<DB)-1;
    uint64_t trail_cap = 40ULL<<DB;
    uint64_t cap_add = (uint64_t)(30.0 * sqrt((double)R));
    uint64_t walk_cap = (uint64_t)(2.5 * sqrt((double)R));
    cap = 1024; while(cap < (uint64_t)(4.0*sqrt((double)R)/(double)(1ULL<<DB))) cap <<= 1;
    if(cap > (1ULL<<26)) cap = (1ULL<<26);
    hx=calloc(cap,8); ha=calloc(cap,8); hb=calloc(cap,8); hw=calloc(cap,4); hu=calloc(cap,1);
    for(int run=0; run<nrun; run++){
        memset(hu,0,(size_t)cap);
        uint64_t k = 1 + rnd() % (R-1);
        cpt Q; mulP(Pv, k, &Q);
        double t0 = now_s(); double tdp = 0;
        uint64_t adds=0, dps=0, walks=0, ent=0;
        int solved=0, capped=0; uint64_t krec=0;
        while(!solved && !capped){
            uint32_t wid = (uint32_t)walks;
            uint64_t a = rnd() % R, b = rnd() % R;
            if(a==0) a=1;
            if(b==0) b=1;
            cpt S,T,cur; mulP(Pv, a, &S); mulP(Q, b, &T);
            padd(S,T,&cur);
            walks++;
            uint64_t since=0, walk_adds=0;
            int cls = (int)(cur.x % J);
            while(!solved){
                if(is_zero(cur)) break;
                since++;
                if(since >= trail_cap) break;
                cpt U; padd(cur, jp[cls], &U);
                a = (a + js[cls]) % R;
                cur = U;
                cls = (int)(cur.x % J);
                adds++; walk_adds++;
                if(is_zero(cur)) break;
                if((cur.x & dpmask)==0){
                    double d0=now_s(); dps++;
                    uint64_t h = hh(cur.x)&(cap-1);
                    int own_hit=0;
                    for(uint64_t pr=0; pr<cap; pr++){
                        uint64_t sl=(h+pr)&(cap-1);
                        if(!hu[sl]) break;
                        if(hx[sl]==cur.x){
                            uint64_t a1=ha[sl], b1=hb[sl];
                            uint64_t den[2], num[2];
                            den[0] = b>=b1? b-b1 : R-(b1-b);
                            den[1] = (2*R - ((b+b1)%R))%R;
                            num[0] = a>=a1? a-a1 : R-(a1-a);
                            num[1] = (a+a1)%R;
                            for(int ci=0; ci<2 && !solved; ci++){
                                if(den[ci]==0 || num[ci]==0) continue;
                                uint64_t kk = Rmul(num[ci], Rinv(den[ci]));
                                if(kk==0 || kk>=R) continue;
                                cpt V; mulP(Pv, kk, &V);
                                if(!V.z && !Q.z && V.x==Q.x && (V.s>0? V.y : P-V.y)==(Q.s>0? Q.y : P-Q.y)){ solved=1; krec=kk; }
                            }
                            if(hw[sl]==wid && !solved) own_hit=1; /* cycle, no valid relation */
                            break;
                        }
                    }
                    if(own_hit){
                        /* escape: deterministic (cls+1)%J or random class jump */
                        int e = esc ? (int)(rnd()%J) : ((cls+1)%J);
                        cpt U2; padd(cur, jp[e], &U2);
                        a = (a + js[e]) % R;
                        cur = U2;
                        cls = (int)(cur.x % J);
                        adds++; walk_adds++;
                        since = 0;
                        tdp += now_s()-d0;
                    } else {
                        for(uint64_t pr=0; pr<cap; pr++){
                            uint64_t sl=(h+pr)&(cap-1);
                            if(!hu[sl]){ hu[sl]=1; hx[sl]=cur.x; ha[sl]=a; hb[sl]=b; hw[sl]=wid; ent++; break; }
                            if(hx[sl]==cur.x) break;
                        }
                        tdp += now_s()-d0;
                        since=0;
                    }
                }
                if(walk_adds >= walk_cap){ break; }
                if(adds >= cap_add){ capped=1; break; }
            }
            if(adds >= cap_add) capped=1;
        }
        double t1 = now_s()-t0;
        printf("{\"run\":%d,\"k\":%llu,\"krec\":%llu,\"solved\":%d,\"capped\":%d,\"additions\":%llu,\"dps\":%llu,\"walks\":%llu,\"entries\":%llu,\"t_s\":%.4f,\"t_dp_s\":%.4f}\n",
            run,(unsigned long long)k,(unsigned long long)krec,solved,capped,
            (unsigned long long)adds,(unsigned long long)dps,(unsigned long long)walks,(unsigned long long)ent,t1,tdp);
        fflush(stdout);
    }
    return 0;
}
