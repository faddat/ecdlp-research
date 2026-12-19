/* T-1718 negation / order-6 class walk on y^2 = x^3 + a*x + b over F_p, prime order r.
   A = 2: class = {+-P}, canonical representative y_c = min(y, p-y).
   A = 6: class = orbit under mu6 = {+-1, +-phi, +-phi^2}, phi(x,y) = (beta*x, y) = [lambda].
   Distinguished point: low DB bits of the canonical x are zero.
   Cycle detection: lags 2..16 on the canonical x, first match wins, window 16.
   Escape fires only when the matched lag <= escw (T-1618: escw = 4); longer repeats are
   counted but not escaped.  lagc[L] counts every step whose first match is at lag L;
   lage[L] counts only entries (previous step had no match), i.e. cycle-entry events.
   Escape (next jump replaced by a DIFFERENT one; the two modes differ only in where the
   replacement index comes from):
     emode 0  point-functional : i = splitmix(x_c ^ SALT) % (J-1), shifted past the original
     emode 1  random           : i = rng % (J-1), shifted past the original
     emode 2  deterministic     : i = (i0 + 1) mod J, consuming no randomness
   Trail cap: capmult * 2^DB additions without a DP restarts the walker.
   Montgomery arithmetic for both moduli (p and r).
   Output TSV: solved k adds dps escapes capped restarts degen lag2..lag16
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;
typedef struct { u64 n, ninv, r2, one; } Mont;

static u64 inv64(u64 a){ u64 x=a; for(int i=0;i<6;i++) x *= 2 - a*x; return x; }
static void mont_init(Mont*m, u64 n){
    m->n = n; m->ninv = -inv64(n);
    m->one = (u64)(((u128)1<<64) % n);
    u64 t = m->one;
    for(int i=0;i<64;i++) t = (u64)(((u128)t<<1) % n);
    m->r2 = t;
}
static inline u64 mont_mul(const Mont*m, u64 a, u64 b){
    u128 T = (u128)a*b; u64 mlo = (u64)T * m->ninv;
    u64 res = (u64)((T + (u128)mlo * m->n) >> 64);
    return res >= m->n ? res - m->n : res;
}
static inline u64 mont_in(const Mont*m, u64 a){ return mont_mul(m, a % m->n, m->r2); }
static inline u64 mont_out(const Mont*m, u64 a){ return mont_mul(m, a, 1); }
static inline u64 addm(const Mont*m, u64 a, u64 b){ u64 s=a+b; if(s>=m->n||s<a) s-=m->n; return s; }
static inline u64 subm(const Mont*m, u64 a, u64 b){ return a>=b ? a-b : a + m->n - b; }
static u64 mont_pow(const Mont*m, u64 a, u64 e){
    u64 r = m->one, b = a;
    while(e){ if(e&1) r = mont_mul(m,r,b); b = mont_mul(m,b,b); e >>= 1; }
    return r;
}
static inline u64 mont_inv(const Mont*m, u64 a){ return mont_pow(m, a, m->n - 2); }

static Mont MP, MR;
static u64 Acurve, Beta, Beta2, Half, Rr;
static int Amode;
static u64 lamM, lam2M;

typedef struct { u64 x, y; int inf; } Pt;
static Pt pt_add(Pt A, Pt B){
    Pt R; R.inf=0; R.x=R.y=0;
    if(A.inf) return B;
    if(B.inf) return A;
    u64 lam;
    if(A.x==B.x){
        if(addm(&MP,A.y,B.y)==0){ R.inf=1; return R; }
        u64 num = addm(&MP, mont_mul(&MP, mont_in(&MP,3), mont_mul(&MP,A.x,A.x)), Acurve);
        lam = mont_mul(&MP, num, mont_inv(&MP, addm(&MP,A.y,A.y)));
    } else {
        lam = mont_mul(&MP, subm(&MP,B.y,A.y), mont_inv(&MP, subm(&MP,B.x,A.x)));
    }
    u64 x3 = subm(&MP, subm(&MP, mont_mul(&MP,lam,lam), A.x), B.x);
    R.x = x3; R.y = subm(&MP, mont_mul(&MP, lam, subm(&MP, A.x, x3)), A.y);
    return R;
}
static Pt pt_mul(u64 k, Pt A){
    Pt R; R.inf=1; R.x=R.y=0;
    while(k){ if(k&1) R = pt_add(R,A); A = pt_add(A,A); k >>= 1; }
    return R;
}
static inline u64 splitmix(u64 x){
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x>>30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x>>27)) * 0x94D049BB133111EBULL;
    return x ^ (x>>31);
}
static u64 rngstate;
static inline u64 nextrand(void){ rngstate = rngstate*6364136223846793005ULL + 1442695040888963407ULL; return splitmix(rngstate); }

#define MAXJ 4096
#define JTAB 1024
#ifndef WALKERS
#define WALKERS 16
#endif
#define HIST 16
#define DPBITS 20
#define DPSIZE (1u<<DPBITS)
#define MGRP 16
static Pt jpt[MGRP][MAXJ]; static u64 jc[MGRP][MAXJ], jd[MGRP][MAXJ];
static int mtab = 1;
/* A second random stream, used only to build the jump tables, so that changing the number
   of independent tables does not shift the stream that draws walker starts and random
   escapes.  Walker starts are then identical across every value of mtab. */
static u64 jrngstate;
static inline u64 jrand(void){ jrngstate = jrngstate*6364136223846793005ULL + 1442695040888963407ULL; return splitmix(jrngstate); }
static u64 dp_key[DPSIZE], dp_a[DPSIZE], dp_b[DPSIZE];
static unsigned char dp_used[DPSIZE];
static u64 wx[WALKERS], wy[WALKERS], wa[WALKERS], wb[WALKERS];
static u64 hist[WALKERS][HIST]; static int hn[WALKERS];
static u64 since[WALKERS]; static int esc[WALKERS];
static u64 den[WALKERS], pre[WALKERS], invd[WALKERS];
static u64 lagc[HIST+1], lage[HIST+1];
static int prevhit[WALKERS];

/* canonicalise (x,y) with exponents (ea,eb) in place */
static inline void canon(u64*x, u64*y, u64*ea, u64*eb){
    u64 xc = *x; int a3 = 0;
    if(Amode == 6){
        u64 x1 = mont_mul(&MP,Beta,*x), x2 = mont_mul(&MP,Beta2,*x);
        if(x1 < xc){ xc = x1; a3 = 1; }
        if(x2 < xc){ xc = x2; a3 = 2; }
    }
    u64 yc = *y; int s = 1;
    if(mont_out(&MP,*y) > Half){ yc = subm(&MP,0,*y); s = -1; }
    if(a3){ u64 L = (a3==1)?lamM:lam2M;
        *ea = mont_out(&MR, mont_mul(&MR, mont_in(&MR,*ea), L));
        *eb = mont_out(&MR, mont_mul(&MR, mont_in(&MR,*eb), L)); }
    if(s < 0){ *ea = (Rr - *ea) % Rr; *eb = (Rr - *eb) % Rr; }
    *x = xc; *y = yc;
}
static Pt Pbase, Qbase;
static u64 restarts_g;
static void reseed(int j){
    u64 a = nextrand() % Rr, b = nextrand() % Rr;
    Pt S = pt_add(pt_mul(a,Pbase), pt_mul(b,Qbase));
    u64 x = S.x, y = S.y, ea = a, eb = b;
    canon(&x,&y,&ea,&eb);
    wx[j]=x; wy[j]=y; wa[j]=ea; wb[j]=eb; hn[j]=0; since[j]=0; esc[j]=0; prevhit[j]=0;
    restarts_g++;
}

int main(int argc, char** argv){
    if(argc < 20){ fprintf(stderr,"usage: g6 A emode p a b beta r lam Px Py Qx Qy J DB capmult escw seed maxadds mtab [jseed]\n"); return 2; }
    int ai = 1;
    Amode = atoi(argv[ai++]); int emode = atoi(argv[ai++]);
    u64 p = strtoull(argv[ai++],0,10), ca = strtoull(argv[ai++],0,10), cb = strtoull(argv[ai++],0,10);
    u64 beta = strtoull(argv[ai++],0,10), r = strtoull(argv[ai++],0,10), lam = strtoull(argv[ai++],0,10);
    u64 px = strtoull(argv[ai++],0,10), py = strtoull(argv[ai++],0,10);
    u64 qx = strtoull(argv[ai++],0,10), qy = strtoull(argv[ai++],0,10);
    int J = atoi(argv[ai++]); int DB = atoi(argv[ai++]);
    u64 capmult = strtoull(argv[ai++],0,10);
    int escw = atoi(argv[ai++]);
    u64 seed = strtoull(argv[ai++],0,10), maxadds = strtoull(argv[ai++],0,10);
    mtab = atoi(argv[ai++]);
    if(mtab < 1) mtab = 1; if(mtab > MGRP) mtab = MGRP;
    /* jseed seeds the jump table only; walker starts keep coming from seed, so a table
       may be shared across instances while every instance still starts independently */
    u64 jseed = (argc > ai) ? strtoull(argv[ai++],0,10) : seed;
    if(escw < 0) escw = 0; if(escw > HIST) escw = HIST;

    mont_init(&MP,p); mont_init(&MR,r);
    Rr = r; Acurve = mont_in(&MP,ca); Half = (p-1)/2;
    Beta = beta ? mont_in(&MP,beta) : MP.one; Beta2 = mont_mul(&MP,Beta,Beta);
    lamM = lam ? mont_in(&MR,lam) : MR.one; lam2M = mont_mul(&MR,lamM,lamM);
    rngstate = seed;
    jrngstate = jseed ^ 0x9E3779B97F4A7C15ULL;
    (void)cb;

    Pbase.x = mont_in(&MP,px); Pbase.y = mont_in(&MP,py); Pbase.inf = 0;
    Qbase.x = mont_in(&MP,qx); Qbase.y = mont_in(&MP,qy); Qbase.inf = 0;

    /* build the full JTAB table from the seed and use its first J entries, so that the
       random stream (and hence every reseed) is identical across J within an instance */
    for(int gq=0; gq<mtab; gq++){
        for(int i=0;i<JTAB;i++){
            u64 c = jrand() % r, d = jrand() % r;
            jc[gq][i]=c; jd[gq][i]=d;
            jpt[gq][i] = pt_add(pt_mul(c,Pbase), pt_mul(d,Qbase));
        }
    }
    memset(dp_used,0,sizeof(dp_used));
    memset(lagc,0,sizeof(lagc));
    memset(lage,0,sizeof(lage));
    memset(prevhit,0,sizeof(prevhit));

    u64 cap = capmult << DB, dpmask = (1ULL<<DB)-1;
    u64 adds=0, dps=0, escapes=0, capped=0, degen=0, solved=0, kout=0, entries=0, useless=0;
    restarts_g = 0;
    for(int j=0;j<WALKERS;j++) reseed(j);

    while(adds < maxadds && !solved){
        int idx[WALKERS];
        for(int j=0;j<WALKERS;j++){
            u64 xo = mont_out(&MP, wx[j]);
            int i0 = (int)(splitmix(xo) % (u64)J);
            int i = i0;
            if(esc[j]){
                if(emode == 2){
                    i = (i0 + 1) % J;              /* deterministic escape: the next index */
                } else {
                    u64 h = (emode==0) ? splitmix(xo ^ 0xA5A5A5A5A5A5A5A5ULL) : nextrand();
                    int d2 = (int)(h % (u64)(J-1));
                    i = (d2 >= i0) ? d2 + 1 : d2;  /* uniform over the J-1 other indices */
                }
                esc[j] = 0; escapes++;
            }
            idx[j] = i;
            den[j] = subm(&MP, jpt[j % mtab][i].x, wx[j]);
            if(den[j]==0) den[j] = MP.one;
        }
        pre[0]=den[0];
        for(int j=1;j<WALKERS;j++) pre[j]=mont_mul(&MP,pre[j-1],den[j]);
        u64 acc = mont_inv(&MP, pre[WALKERS-1]);
        for(int j=WALKERS-1;j>0;j--){ invd[j]=mont_mul(&MP,acc,pre[j-1]); acc=mont_mul(&MP,acc,den[j]); }
        invd[0]=acc;

        for(int j=0;j<WALKERS;j++){
            int i=idx[j]; int gq=j % mtab;
            if(wx[j]==jpt[gq][i].x){ degen++; reseed(j); continue; }
            u64 x1=wx[j], y1=wy[j], x2=jpt[gq][i].x, y2=jpt[gq][i].y;
            u64 lamv = mont_mul(&MP, subm(&MP,y2,y1), invd[j]);
            u64 nx = subm(&MP, subm(&MP, mont_mul(&MP,lamv,lamv), x1), x2);
            u64 ny = subm(&MP, mont_mul(&MP, lamv, subm(&MP,x1,nx)), y1);
            adds++;
            u64 ea = wa[j] + jc[gq][i]; if(ea>=r) ea-=r;
            u64 eb = wb[j] + jd[gq][i]; if(eb>=r) eb-=r;
            canon(&nx,&ny,&ea,&eb);
            wx[j]=nx; wy[j]=ny; wa[j]=ea; wb[j]=eb; since[j]++;

            int hit=0;
            for(int L=2; L<=HIST; L++){
                if(hn[j] >= L && hist[j][(hn[j]-L) % HIST] == nx){ hit=L; break; }
            }
            hist[j][hn[j] % HIST] = nx; hn[j]++;
            if(hit){
                lagc[hit]++;
                if(!prevhit[j]) lage[hit]++;
                if(hit <= escw) esc[j] = 1;
            }
            prevhit[j] = hit ? 1 : 0;

            u64 xo2 = mont_out(&MP, nx);
            if((xo2 & dpmask)==0){
                dps++;
                u64 slot = splitmix(xo2 ^ 0x1234567ULL) & (DPSIZE-1), probes=0;
                while(dp_used[slot] && dp_key[slot]!=xo2){
                    slot = (slot+1)&(DPSIZE-1);
                    if(++probes > (DPSIZE>>1)){ fprintf(stderr,"dp table full\n"); return 3; }
                }
                if(dp_used[slot]){
                    if(dp_b[slot]==eb) useless++;
                    else {
                        u64 dbb = (dp_b[slot] + r - eb) % r;
                        u64 daa = (ea + r - dp_a[slot]) % r;
                        kout = mont_out(&MR, mont_mul(&MR, mont_in(&MR,daa), mont_inv(&MR, mont_in(&MR,dbb))));
                        solved=1; break;
                    }
                } else { dp_used[slot]=1; dp_key[slot]=xo2; dp_a[slot]=ea; dp_b[slot]=eb; entries++; }
                since[j]=0;
            }
            if(since[j] > cap){ capped++; reseed(j); }
        }
    }
    printf("%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu",
        (unsigned long long)solved,(unsigned long long)kout,(unsigned long long)adds,
        (unsigned long long)dps,(unsigned long long)entries,(unsigned long long)useless,
        (unsigned long long)escapes,(unsigned long long)capped,
        (unsigned long long)restarts_g,(unsigned long long)degen);
    for(int L=2;L<=HIST;L++) printf("\t%llu",(unsigned long long)lagc[L]);
    for(int L=2;L<=HIST;L++) printf("\t%llu",(unsigned long long)lage[L]);
    printf("\n");
    return 0;
}
