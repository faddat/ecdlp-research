/* negwalk.c - negation-map DP walk experiment for T-1608 (clean rewrite).
 * Own implementation (glm-5-3-flash-g07-guest). stdlib only.
 * Montgomery arithmetic (R = 2^64), affine EC additions with batch
 * inversion over 64 lockstep walkers; Jacobian scalar mults for setup
 * and reseeds (verified against a Python reference).
 * Walk: jump index = canonical x mod J; negation map keeps the canonical
 * representative (Montgomery y <= p/2, scalar pair sign-flipped).
 * DP: canonical x mod 2^DB == 0. Cycle window: new canonical x compared
 * with the last L-1 canonical x (lags 2..L); hit => next jump is a random
 * different jump. L = 0: no detection. Trail cap 40*2^DB steps since the
 * walker's last DP => reseed. Solve cap 30*sqrt(r) additions (censored).
 * Solve: DP collision with different (a,b); k = (a1-a2)/(b2-b1) mod r,
 * verified by [k]P == Q (hard abort otherwise).
 * Usage: negwalk inst.txt out.csv nthreads
 * In:  bits curveidx p a b r c Px Py Qx Qy ktrue(ignored)
 * Out: inst,J,L,additions,cap_restarts,ev2..ev16,censored,k
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <pthread.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
#define INF UINT64_MAX

static u64 powmod(u64 x, u64 e, u64 m){
    u64 r=1; x%=m;
    while(e){ if(e&1) r=(u128)r*x%m; x=(u128)x*x%m; e>>=1; }
    return r;
}
static u64 inv_mod(u64 a, u64 m){ return powmod(a%m, m-2, m); }

typedef struct { u64 p, nprime, r2; } Mont;
static void mont_init(Mont *M, u64 p){
    M->p = p;
    u64 inv = p;
    for(int i=0;i<6;i++) inv *= 2u - p*inv;
    M->nprime = (u64)0 - inv;
    u64 r = (u64)(((u128)1<<64) % p);
    M->r2 = (u64)((u128)r * r % p);      /* R^2 mod p */
}
static inline u64 m_mul(const Mont*M, u64 a, u64 b){
    u128 t = (u128)a*b;
    u64 m = (u64)t * M->nprime;
    u64 r = (u64)((t + (u128)m*M->p) >> 64);
    if(r >= M->p) r -= M->p;
    return r;
}
static inline u64 m_from(const Mont*M, u64 a){ return m_mul(M, a, M->r2); }
static inline u64 m_to(const Mont*M, u64 a){ return m_mul(M, a, 1); }
static inline u64 m_add(const Mont*M, u64 a, u64 b){ u64 s=a+b; if(s>=M->p||s<a) s-=M->p; return s; }
static inline u64 m_sub(const Mont*M, u64 a, u64 b){ u64 s=a-b; if(a<b) s+=M->p; return s; }
static inline u64 m_one(const Mont*M){ return m_from(M, 1); }

static inline u64 rnd64(uint64_t *s){
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z>>30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z>>27)) * 0x94D049BB133111EBULL;
    return z ^ (z>>31);
}

typedef struct { u64 X, Y, Z; } Jac;   /* Z == 0 : infinity */

static Jac jac_dbl_curve(const Mont*M, u64 aM, Jac P){
    if(P.Z==0) return P;
    u64 X2 = m_mul(M,P.X,P.X);
    u64 Z2 = m_mul(M,P.Z,P.Z);
    u64 aZ4 = m_mul(M,aM, m_mul(M,Z2,Z2));
    u64 M3 = m_add(M, m_mul(M,m_from(M,3),X2), aZ4);
    u64 Y2 = m_mul(M,P.Y,P.Y);
    u64 S  = m_mul(M,m_from(M,4), m_mul(M,P.X,Y2));
    u64 X3 = m_sub(M, m_mul(M,M3,M3), m_add(M,S,S));
    u64 Y4 = m_mul(M,Y2,Y2);
    u64 Y3 = m_sub(M, m_mul(M,M3, m_sub(M,S,X3)), m_mul(M,m_from(M,8),Y4));
    u64 Z3 = m_mul(M,m_from(M,2), m_mul(M,P.Y,P.Z));
    Jac R = {X3,Y3,Z3};
    return R;
}
static Jac jac_add(const Mont*M, Jac P, Jac Q){
    if(P.Z==0) return Q;
    if(Q.Z==0) return P;
    u64 Z1Z1 = m_mul(M,P.Z,P.Z), Z2Z2 = m_mul(M,Q.Z,Q.Z);
    u64 U1 = m_mul(M,P.X,Z2Z2), U2 = m_mul(M,Q.X,Z1Z1);
    u64 S1 = m_mul(M,P.Y, m_mul(M,Z2Z2,Q.Z));
    u64 S2 = m_mul(M,Q.Y, m_mul(M,Z1Z1,P.Z));
    if(U1==U2){
        if(S1==S2) return P; /* cannot happen in our use */
        return (Jac){0,0,0};
    }
    u64 H = m_sub(M,U2,U1), HH = m_mul(M,H,H), HHH = m_mul(M,H,HH);
    u64 rr = m_sub(M,S2,S1);
    u64 V = m_mul(M,U1,HH);
    u64 X3 = m_sub(M, m_sub(M,m_mul(M,rr,rr),HHH), m_mul(M,m_from(M,2),V));
    u64 Y3 = m_sub(M, m_mul(M,rr,m_sub(M,V,X3)), m_mul(M,S1,HHH));
    u64 Z3 = m_mul(M,m_mul(M,P.Z,Q.Z),H);
    Jac R = {X3,Y3,Z3};
    return R;
}
static Jac jac_mul(const Mont*M, u64 aM, u64 k, u64 Px, u64 Py){
    Jac R = {0,0,0}, A = {Px,Py,m_one(M)};
    while(k){
        if(k&1) R = (R.Z==0)? A : jac_add(M,R,A);
        A = jac_dbl_curve(M,aM,A);
        k >>= 1;
    }
    return R;
}
static void mul2(const Mont*M, u64 aM, u64 k, u64 Px, u64 Py, u64 l, u64 Qx, u64 Qy, u64 *rx, u64 *ry){
    Jac R = jac_mul(M,aM,k,Px,Py);
    if(l) R = jac_add(M,R,jac_mul(M,aM,l,Qx,Qy));
    if(R.Z==0){ *rx=INF; *ry=0; return; }
    u64 zi = m_from(M, inv_mod(m_to(M,R.Z), M->p));
    u64 zi2 = m_mul(M,zi,zi);
    *rx = m_mul(M,R.X,zi2);
    *ry = m_mul(M,R.Y,m_mul(M,zi2,zi));
}

#define NW 64
#define NLMAX 16
#define MAXJ 1024

typedef struct {
    int inst, bits;
    u64 p, a, b, r;
    Mont M;
    u64 aM;
    u64 Px, Py, Qx, Qy;
    int J, L, DB;
    u64 dpmask;
    u64 trailcap, solvecap;
    uint64_t jseed, wseed;
    u64 jx[MAXJ], jy[MAXJ], jda[MAXJ], jdb[MAXJ];
    u64 additions, restarts;
    u64 ev[NLMAX+1];
    int censored, solved;
    int agnostic;   /* 0 = canonical-rescaling steps, 1 = unit-agnostic steps */
    u64 k;
} Run;

#define TBITS 21
#define TSIZE (1u<<TBITS)
typedef struct { u64 x, y, a, b; } Tent;

static void reseed_walker(Run *R, u64 *wa, u64 *wb, u64 *wx, u64 *wy, uint64_t *rng){
    for(;;){
        u64 a = rnd64(rng) % R->r, b = rnd64(rng) % R->r;
        u64 x, y;
        mul2(&R->M, R->aM, a, R->Px, R->Py, b, R->Qx, R->Qy, &x, &y);
        if(x==INF) continue;
        if(y > (R->M.p>>1)){ y = m_sub(&R->M,0,y); a = (R->r - a)%R->r; b = (R->r - b)%R->r; }
        *wa=a; *wb=b; *wx=x; *wy=y;
        return;
    }
}

static void run_solve(Run *R){
    const Mont *M = &R->M;
    u64 p = R->p, r = R->r;
    uint64_t js = R->jseed;
    for(int j=0;j<R->J;j++){
        R->jda[j] = rnd64(&js) % r;
        R->jdb[j] = rnd64(&js) % r;
        u64 x,y;
        mul2(M, R->aM, R->jda[j], R->Px, R->Py, R->jdb[j], R->Qx, R->Qy, &x, &y);
        R->jx[j]=x; R->jy[j]=y;
    }
    Tent *tab = calloc(TSIZE, sizeof(Tent));
    if(!tab){ fprintf(stderr,"alloc fail\n"); exit(1); }
    u64 trailcap = R->trailcap, solvecap = R->solvecap;
    u64 wx[NW], wy[NW], wa[NW], wb[NW], steps[NW];
    uint64_t rng[NW];
    int ring_len = (R->L>=2) ? (R->L-1) : 0;
    u64 ring[NW][NLMAX];
    int ringpos[NW];
    u64 nextjump[NW], prevx[NW];
    for(int i=0;i<NW;i++){
        rng[i] = rnd64(&R->wseed);
        steps[i]=0; ringpos[i]=0; nextjump[i]=INF; prevx[i]=INF;
        for(int t=0;t<NLMAX;t++) ring[i][t]=INF;
        u64 a = rnd64(&rng[i]) % r, b = rnd64(&rng[i]) % r;
        u64 x,y;
        mul2(M, R->aM, a, R->Px, R->Py, b, R->Qx, R->Qy, &x, &y);
        while(x==INF){ a = rnd64(&rng[i]) % r; b = rnd64(&rng[i]) % r; mul2(M,R->aM,a,R->Px,R->Py,b,R->Qx,R->Qy,&x,&y); }
        if(y > (p>>1)){ y = m_sub(M,0,y); a=(r-a)%r; b=(r-b)%r; }
        wa[i]=a; wb[i]=b; wx[i]=x; wy[i]=y; prevx[i]=INF;
    }
    R->additions=0; R->restarts=0;
    memset(R->ev, 0, sizeof(R->ev));
    R->censored=0; R->solved=0; R->k=0;

    u64 jused_x[NW], jused_y[NW], jused_da[NW], jused_db[NW];
    while(!R->solved && !R->censored){
        u64 den[NW], num[NW];
        u64 pref[NW+1], invd[NW];
        int live[NW];
        for(int i=0;i<NW;i++){
            live[i]=1;
            u64 ji = (nextjump[i]!=INF) ? nextjump[i] : (wx[i] % (u64)R->J);  /* jump index = canonical x mod J */
            nextjump[i] = INF;
            u64 jx = R->jx[ji], jy = R->jy[ji];
            if(jx==INF || jx==wx[i]){ live[i]=0; den[i]=0; num[i]=0; continue; }
            den[i] = m_sub(M,jx,wx[i]);
            num[i] = m_sub(M,jy,wy[i]);
            jused_x[i]=jx; jused_y[i]=jy; jused_da[i]=R->jda[ji]; jused_db[i]=R->jdb[ji];
        }
        u64 acc = m_one(M);
        pref[0]=acc;
        for(int i=0;i<NW;i++){
            if(!live[i]){ pref[i+1]=acc; invd[i]=0; continue; }
            acc = m_mul(M,acc,den[i]); pref[i+1]=acc;
        }
        u64 s = m_from(M, inv_mod(m_to(M,acc), p));
        for(int i=NW-1;i>=0;i--){
            if(!live[i]) continue;
            invd[i] = m_mul(M, pref[i], s);
            s = m_mul(M, s, den[i]);
        }
        for(int i=0;i<NW;i++){
            if(!live[i]){
                reseed_walker(R,&wa[i],&wb[i],&wx[i],&wy[i],&rng[i]);
                R->restarts++; steps[i]=0;
                for(int t=0;t<NLMAX;t++) ring[i][t]=INF;
                ringpos[i]=0; prevx[i]=INF;
                continue;
            }
            u64 lam = m_mul(M, num[i], invd[i]);
            wa[i] += jused_da[i]; if(wa[i]>=r) wa[i]-=r;
            wb[i] += jused_db[i]; if(wb[i]>=r) wb[i]-=r;
            u64 x3 = m_sub(M, m_mul(M,lam,lam), m_add(M,wx[i],jused_x[i]));
            u64 y3 = m_sub(M, m_mul(M,lam,m_sub(M,wx[i],x3)), wy[i]);
            R->additions++;
            steps[i]++;
            if(!R->agnostic && y3 > (p>>1)){ y3 = m_sub(M,0,y3); wa[i]=(r-wa[i])%r; wb[i]=(r-wb[i])%r; }
            wx[i]=x3; wy[i]=y3;
#ifdef CHECKAB
            { u64 cx,cy; mul2(M,R->aM,wa[i],R->Px,R->Py,wb[i],R->Qx,R->Qy,&cx,&cy);
              if(cx!=wx[i]||cy!=wy[i]){ fprintf(stderr,"AB MISMATCH inst %d i=%d a=%llu b=%llu\n",R->inst,i,(unsigned long long)wa[i],(unsigned long long)wb[i]); exit(3);} }
#endif
            if(ring_len>0){
                /* ring holds x_{t-2}..x_{t-L}; lag = cycle period = distance+1 counted from prev */
                int rp = ringpos[i];
                int hitlag = 0;
                for(int kk=0;kk<ring_len;kk++){
                    int pos = rp-1-kk; if(pos<0) pos += ring_len;
                    if(ring[i][pos]!=INF && ring[i][pos]==x3){ hitlag = kk+2; break; }
                }
                /* shift in the previous canonical x (one-step delay) */
                int wr = rp; /* slot to overwrite is the oldest */
                ring[i][wr]=prevx[i]; ringpos[i]=(rp+1)%ring_len;
                prevx[i]=x3;
                if(hitlag){
                    R->ev[hitlag]++;
                    u64 alt = rnd64(&rng[i]) % (u64)(R->J-1);
                    u64 def = x3 % (u64)R->J;
                    if(alt>=def) alt++;
                    nextjump[i]=alt;
                }
            }
            if((x3 & R->dpmask)==0){
                u64 h = (x3 * 0x9E3779B97F4A7C15ULL) >> (64-TBITS);
                for(;;){
                    if(tab[h].x==0){ tab[h].x=x3; tab[h].y=wy[i]; tab[h].a=wa[i]; tab[h].b=wb[i]; break; }
                    if(tab[h].x==x3){
                        if(tab[h].y!=wy[i]){ break; }  /* +- pair, different points: no solve, keep probing */
                        if(tab[h].a!=wa[i] || tab[h].b!=wb[i]){
                            u64 db = (wb[i] + r - tab[h].b) % r;
                            if(db!=0){
                                u64 da = (wa[i] + r - tab[h].a) % r;
                                u64 k = (u64)((u128)(r - da) * inv_mod(db, r) % r);  /* (a1-a2)P = -(b1-b2)Q => k = -(da/db) */
                                u64 kx, ky;
                                mul2(M, R->aM, k, R->Px, R->Py, 0, 0, 0, &kx, &ky);
                                if(kx != R->Qx || ky != R->Qy){
                                    fprintf(stderr,"FATAL inst %d J %d L %d: k=%llu db=%llu da=%llu tabA=%llu tabB=%llu A=%llu B=%llu x3=%llu p=%llu r=%llu\n",
                                            R->inst, R->J, R->L, (unsigned long long)k, (unsigned long long)db, (unsigned long long)da,
                                            (unsigned long long)tab[h].a,(unsigned long long)tab[h].b,(unsigned long long)wa[i],(unsigned long long)wb[i],
                                            (unsigned long long)m_to(M,x3),(unsigned long long)p,(unsigned long long)r);
                                    exit(2);
                                }
                                R->solved=1; R->k=k;
                            }
                        }
                        break;
                    }
                    h = (h+1) & (TSIZE-1);
                }
                steps[i]=0;
            }
            if(!R->solved){
                if(steps[i] >= trailcap){
                    reseed_walker(R,&wa[i],&wb[i],&wx[i],&wy[i],&rng[i]);
                    R->restarts++; steps[i]=0;
                    for(int t=0;t<NLMAX;t++) ring[i][t]=INF;
                    ringpos[i]=0; prevx[i]=INF;
                } else if(R->additions >= solvecap){
                    R->censored=1; break;
                }
            }
        }
    }
    free(tab);
}

static Run *g_runs; static int g_nruns;
static Run *g_work; static int g_nwork, g_next;
static pthread_mutex_t g_mx = PTHREAD_MUTEX_INITIALIZER;
static FILE *g_out;

static void *worker(void *arg){
    (void)arg;
    Run *R = malloc(sizeof(Run));
    for(;;){
        pthread_mutex_lock(&g_mx);
        int idx = (g_next < g_nwork) ? g_next++ : -1;
        pthread_mutex_unlock(&g_mx);
        if(idx<0) break;
        Run *src = &g_work[idx];
        *R = *src;
        run_solve(R);
        pthread_mutex_lock(&g_mx);
        fprintf(g_out, "%d,%d,%d,%llu,%llu", R->inst, R->J, R->L,
                (unsigned long long)R->additions, (unsigned long long)R->restarts);
        for(int t=2;t<=NLMAX;t++) fprintf(g_out,",%llu",(unsigned long long)R->ev[t]);
        fprintf(g_out,",%d,%llu\n", R->censored, (unsigned long long)R->k);
        fflush(g_out);
        pthread_mutex_unlock(&g_mx);
    }
    free(R);
    return NULL;
}

int main(int argc, char **argv){
    if(argc<4){ fprintf(stderr,"usage: negwalk inst.txt out.csv nthreads\n"); return 1; }
    FILE *f = fopen(argv[1],"r");
    if(!f){ perror("inst"); return 1; }
    int cap=1024; g_nruns=0; g_runs=malloc(cap*sizeof(Run));
    char line[4096];
    while(fgets(line,sizeof line,f)){
        int bits, ci; unsigned long long p,a,b,r,c,px,py,qx,qy,kt;
        if(sscanf(line,"%d %d %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu",
                  &bits,&ci,&p,&a,&b,&r,&c,&px,&py,&qx,&qy,&kt)!=12) continue;
        if(g_nruns==cap){ cap*=2; g_runs=realloc(g_runs,cap*sizeof(Run)); }
        Run *R=&g_runs[g_nruns];
        memset(R,0,sizeof(Run));
        R->inst=g_nruns; R->bits=bits;
        R->p=p; R->a=a; R->b=b; R->r=r;
        mont_init(&R->M,p);
        R->aM = m_from(&R->M,a);
        R->Px = m_from(&R->M,px); R->Py = m_from(&R->M,py);
        R->Qx = m_from(&R->M,qx); R->Qy = m_from(&R->M,qy);
        double sr = sqrt((double)r);
        int DB = (int)lround(log2(sr/3200.0));
        if(DB<1) DB=1; if(DB>20) DB=20;
        R->DB=DB;
        R->dpmask = (1u<<DB)-1u;
        R->trailcap = 40ull<<DB;
        R->solvecap = (u64)(30.0*sr);
        g_nruns++;
    }
    fclose(f);
    fprintf(stderr,"loaded %d instances\n", g_nruns);
    int Jlist[2]={256,1024}, Llist[5]={0,2,4,8,16};
    if(argc>5){ Jlist[0]=atoi(argv[5]); Jlist[1]=atoi(argv[5]); }
    if(argc>6){ Llist[0]=atoi(argv[6]); for(int q=1;q<5;q++) Llist[q]=atoi(argv[6]); }
    g_nwork = g_nruns*2*5;
    g_work = malloc(g_nwork*sizeof(Run));
    int w=0;
    for(int i=0;i<g_nruns;i++)
        for(int jj=0;jj<2;jj++)
            for(int ll=0;ll<5;ll++){
                Run *S=&g_work[w++];
                *S = g_runs[i];
                S->J=Jlist[jj]; S->L=Llist[ll];
                uint64_t s0 = 0x5BF03635D1DC7979ULL ^ ((uint64_t)i*0x100000001B3ULL) ^ ((uint64_t)S->J*0x9E3779B97F4A7C15ULL);
                s0 = rnd64(&s0);
                S->jseed = rnd64(&s0);
                S->wseed = rnd64(&s0);
                S->agnostic = (argc>4)? atoi(argv[4]) : 0;
            }
    g_out = fopen(argv[2],"w");
    fprintf(g_out,"inst,J,L,additions,cap_restarts,ev2,ev3,ev4,ev5,ev6,ev7,ev8,ev9,ev10,ev11,ev12,ev13,ev14,ev15,ev16,censored,k\n");
    int nt = atoi(argv[3]);
    pthread_t th[128];
    if(nt>128) nt=128;
    for(int i=0;i<nt;i++) pthread_create(&th[i],NULL,worker,NULL);
    for(int i=0;i<nt;i++) pthread_join(th[i],NULL);
    fclose(g_out);
    return 0;
}
