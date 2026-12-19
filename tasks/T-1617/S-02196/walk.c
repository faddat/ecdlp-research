/* G6 class walk on j=0 curves y^2 = x^3 + b over F_p, p = 1 mod 3, prime order r.
   Class = orbit under mu6 = {+-1, +-phi, +-phi^2}, phi(x,y) = (beta*x, y) = [lambda].
   Canonical representative: x_c = min(x, beta*x, beta^2*x), y_c = min(y, p-y).
   Exponents (alpha,beta_e) with W = [alpha]P + [beta_e]Q are carried through the unit action.
   Distinguished point: low DB bits of x_c are zero.  Cycle detection: lags 2..4 on x_c.
   Escape: hash-reseed (a second hash of the point), so the step stays a function of the point.
   Trail cap: capmult * 2^DB additions without a DP restarts the walker.
   Montgomery arithmetic for both moduli (p and r).
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

/* ---------- Montgomery context ---------- */
typedef struct { u64 n, ninv, r2, one; } Mont;

static u64 inv64(u64 a){ u64 x=a; for(int i=0;i<6;i++) x*= 2-a*x; return x; } /* a odd: a*x = 1 mod 2^64 */

static void mont_init(Mont*m, u64 n){
    m->n = n;
    m->ninv = -inv64(n);                       /* -n^{-1} mod 2^64 */
    u128 r = ((u128)1<<64) % n;                /* R mod n */
    m->one = (u64)r;
    u128 rr = ((u128)m->one * m->one);
    /* r2 = R^2 mod n ; computed by shifting */
    u64 t = m->one;
    for(int i=0;i<64;i++){ t = (u64)(((u128)t<<1) % n); }
    m->r2 = t;
    (void)rr;
}
static inline u64 mont_mul(const Mont*m, u64 a, u64 b){
    u128 T = (u128)a*b;
    u64 mlo = (u64)T * m->ninv;
    u128 t = (T + (u128)mlo * m->n) >> 64;
    u64 res = (u64)t;
    if(res >= m->n) res -= m->n;
    return res;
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
static u64 mont_inv(const Mont*m, u64 a){ return mont_pow(m, a, m->n - 2); }

/* ---------- curve ---------- */
static Mont MP, MR;
static u64 Pp, Rr, Bcurve, Beta, Beta2, Half;   /* montgomery domain where noted */

typedef struct { u64 x, y; int inf; } Pt;

static Pt pt_add(Pt A, Pt B){
    Pt R; R.inf=0;
    if(A.inf) return B;
    if(B.inf) return A;
    u64 lam;
    if(A.x==B.x){
        if(addm(&MP,A.y,B.y)==0){ R.inf=1; R.x=R.y=0; return R; }
        u64 num = mont_mul(&MP, mont_in(&MP,3), mont_mul(&MP,A.x,A.x));
        u64 den = addm(&MP,A.y,A.y);
        lam = mont_mul(&MP, num, mont_inv(&MP,den));
    } else {
        lam = mont_mul(&MP, subm(&MP,B.y,A.y), mont_inv(&MP, subm(&MP,B.x,A.x)));
    }
    u64 x3 = subm(&MP, subm(&MP, mont_mul(&MP,lam,lam), A.x), B.x);
    R.x = x3;
    R.y = subm(&MP, mont_mul(&MP, lam, subm(&MP, A.x, x3)), A.y);
    return R;
}
static Pt pt_mul(u64 k, Pt A){
    Pt R; R.inf=1; R.x=R.y=0;
    while(k){ if(k&1) R = pt_add(R,A); A = pt_add(A,A); k >>= 1; }
    return R;
}

/* ---------- hashing ---------- */
static inline u64 splitmix(u64 x){
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x>>30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x>>27)) * 0x94D049BB133111EBULL;
    return x ^ (x>>31);
}
static u64 rngstate;
static inline u64 nextrand(void){ rngstate = rngstate*6364136223846793005ULL + 1442695040888963407ULL; return splitmix(rngstate); }

/* ---------- globals for one run ---------- */
#define MAXJ 4096
static Pt jpt[MAXJ];        /* jump points, montgomery domain */
static u64 jc[MAXJ], jd[MAXJ];   /* jump exponents, plain domain mod r */
static u64 lamM, lam2M;     /* lambda, lambda^2 in montgomery domain mod r */

#define WALKERS 16
#define DPBITS 21
#define DPSIZE (1u<<DPBITS)
static u64 dp_key[DPSIZE];
static u64 dp_a[DPSIZE], dp_b[DPSIZE];
static unsigned char dp_used[DPSIZE];

int main(int argc, char** argv){
    if(argc < 10){ fprintf(stderr,"usage: walk p b beta r lambda Px Py Qx Qy J DB capmult seed maxadds\n"); return 2; }
    u64 p = strtoull(argv[1],0,10), bb = strtoull(argv[2],0,10), beta = strtoull(argv[3],0,10);
    u64 r = strtoull(argv[4],0,10), lam = strtoull(argv[5],0,10);
    u64 px = strtoull(argv[6],0,10), py = strtoull(argv[7],0,10);
    u64 qx = strtoull(argv[8],0,10), qy = strtoull(argv[9],0,10);
    int J = atoi(argv[10]); int DB = atoi(argv[11]); u64 capmult = strtoull(argv[12],0,10);
    u64 seed = strtoull(argv[13],0,10); u64 maxadds = strtoull(argv[14],0,10);

    mont_init(&MP,p); mont_init(&MR,r);
    Pp=p; Rr=r; Bcurve=mont_in(&MP,bb); Beta=mont_in(&MP,beta); Beta2=mont_mul(&MP,Beta,Beta);
    Half = (p-1)/2;
    lamM = mont_in(&MR, lam); lam2M = mont_mul(&MR,lamM,lamM);
    rngstate = seed;

    Pt P, Q; P.x=mont_in(&MP,px); P.y=mont_in(&MP,py); P.inf=0;
    Q.x=mont_in(&MP,qx); Q.y=mont_in(&MP,qy); Q.inf=0;

    for(int i=0;i<J;i++){
        u64 c = nextrand() % r, d = nextrand() % r;
        jc[i]=c; jd[i]=d;
        Pt A = pt_mul(c,P), B = pt_mul(d,Q);
        jpt[i] = pt_add(A,B);
    }
    memset(dp_used,0,sizeof(dp_used));

    u64 cap = capmult << DB;
    u64 dpmask = (1ULL<<DB)-1;
    u64 adds=0, dps=0, capped=0, ev2=0, ev3=0, ev4=0, restarts=0;
    u64 solved=0, kout=0;

    /* walker state */
    static u64 wx[WALKERS], wy[WALKERS], wa[WALKERS], wbb[WALKERS];
    static u64 hist[WALKERS][4]; static int hn[WALKERS];
    static u64 since[WALKERS]; static int esc[WALKERS];
    static u64 den[WALKERS], pre[WALKERS];

    for(int j=0;j<WALKERS;j++){
        u64 a = nextrand()%r, b2 = nextrand()%r;
        Pt S = pt_add(pt_mul(a,P), pt_mul(b2,Q));
        /* canonicalise start */
        u64 x=S.x, y=S.y;
        u64 x1=mont_mul(&MP,Beta,x), x2=mont_mul(&MP,Beta2,x);
        int a3=0; u64 xc=x; if(x1<xc){xc=x1;a3=1;} if(x2<xc){xc=x2;a3=2;}
        u64 yo = mont_out(&MP,y); int s=1; u64 yc=y;
        if(yo>Half){ yc = subm(&MP,0,y); s=-1; }
        u64 ea=a, eb=b2;
        if(a3){ u64 L = (a3==1)?lamM:lam2M; ea = mont_out(&MR, mont_mul(&MR, mont_in(&MR,ea), L)); eb = mont_out(&MR, mont_mul(&MR, mont_in(&MR,eb), L)); }
        if(s<0){ ea = (r-ea)%r; eb = (r-eb)%r; }
        wx[j]=xc; wy[j]=yc; wa[j]=ea; wbb[j]=eb; hn[j]=0; since[j]=0; esc[j]=0;
        restarts++;
    }

    while(adds < maxadds && !solved){
        /* compute denominators */
        int idx[WALKERS];
        for(int j=0;j<WALKERS;j++){
            u64 xo = mont_out(&MP, wx[j]);
            u64 h = esc[j] ? splitmix(xo ^ 0xA5A5A5A5A5A5A5A5ULL) : splitmix(xo);
            int i = (int)(h % (u64)J);
            if(esc[j]){ esc[j]=0; }
            idx[j]=i;
            den[j] = subm(&MP, jpt[i].x, wx[j]);
            if(den[j]==0) den[j] = MP.one;     /* degenerate: handled after */
        }
        /* batch inversion */
        pre[0]=den[0];
        for(int j=1;j<WALKERS;j++) pre[j]=mont_mul(&MP,pre[j-1],den[j]);
        u64 acc = mont_inv(&MP, pre[WALKERS-1]);
        u64 invd[WALKERS];
        for(int j=WALKERS-1;j>0;j--){ invd[j]=mont_mul(&MP,acc,pre[j-1]); acc=mont_mul(&MP,acc,den[j]); }
        invd[0]=acc;

        for(int j=0;j<WALKERS;j++){
            int i=idx[j];
            u64 x1=wx[j], y1=wy[j], x2=jpt[i].x, y2=jpt[i].y;
            u64 nx, ny;
            if(x1==x2){
                /* rare: re-seed this walker */
                u64 a = nextrand()%r, b2 = nextrand()%r;
                Pt S = pt_add(pt_mul(a,P), pt_mul(b2,Q));
                x1=S.x; y1=S.y;
                u64 xa=mont_mul(&MP,Beta,x1), xb=mont_mul(&MP,Beta2,x1);
                int a3=0; u64 xc=x1; if(xa<xc){xc=xa;a3=1;} if(xb<xc){xc=xb;a3=2;}
                u64 yo=mont_out(&MP,y1); int s=1; u64 yc=y1;
                if(yo>Half){ yc=subm(&MP,0,y1); s=-1; }
                u64 ea=a, eb=b2;
                if(a3){ u64 L=(a3==1)?lamM:lam2M; ea=mont_out(&MR,mont_mul(&MR,mont_in(&MR,ea),L)); eb=mont_out(&MR,mont_mul(&MR,mont_in(&MR,eb),L)); }
                if(s<0){ ea=(r-ea)%r; eb=(r-eb)%r; }
                wx[j]=xc; wy[j]=yc; wa[j]=ea; wbb[j]=eb; hn[j]=0; since[j]=0; restarts++;
                continue;
            }
            u64 lamv = mont_mul(&MP, subm(&MP,y2,y1), invd[j]);
            nx = subm(&MP, subm(&MP, mont_mul(&MP,lamv,lamv), x1), x2);
            ny = subm(&MP, mont_mul(&MP, lamv, subm(&MP,x1,nx)), y1);
            adds++;
            /* exponents */
            u64 ea = wa[j] + jc[i]; if(ea>=r) ea-=r;
            u64 eb = wbb[j] + jd[i]; if(eb>=r) eb-=r;
            /* canonicalise */
            u64 xa=mont_mul(&MP,Beta,nx), xb=mont_mul(&MP,Beta2,nx);
            int a3=0; u64 xc=nx; if(xa<xc){xc=xa;a3=1;} if(xb<xc){xc=xb;a3=2;}
            u64 yo=mont_out(&MP,ny); int s=1; u64 yc=ny;
            if(yo>Half){ yc=subm(&MP,0,ny); s=-1; }
            if(a3){ u64 L=(a3==1)?lamM:lam2M;
                ea=mont_out(&MR,mont_mul(&MR,mont_in(&MR,ea),L));
                eb=mont_out(&MR,mont_mul(&MR,mont_in(&MR,eb),L)); }
            if(s<0){ ea=(r-ea)%r; eb=(r-eb)%r; }
            wx[j]=xc; wy[j]=yc; wa[j]=ea; wbb[j]=eb;
            since[j]++;

            /* cycle detection on lags 2..4 */
            int hit=0;
            for(int L=2; L<=4; L++){
                if(hn[j] >= L && hist[j][(4 + (hn[j]-L)) % 4] == xc){ hit=L; break; }
            }
            hist[j][hn[j] % 4] = xc; hn[j]++;
            if(hit){ if(hit==2) ev2++; else if(hit==3) ev3++; else ev4++; esc[j]=1; }

            u64 xo2 = mont_out(&MP, xc);
            if((xo2 & dpmask)==0){
                dps++;
                u64 h = splitmix(xo2 ^ 0x1234567ULL);
                u64 slot = h & (DPSIZE-1);
                u64 probes = 0;
                while(dp_used[slot] && dp_key[slot]!=xo2){ slot = (slot+1)&(DPSIZE-1); if(++probes > (DPSIZE>>1)){ fprintf(stderr,"dp table full\n"); return 3; } }
                if(dp_used[slot]){
                    if(dp_b[slot]!=eb){
                        u64 dbb = (dp_b[slot] + r - eb) % r;
                        u64 daa = (ea + r - dp_a[slot]) % r;
                        u64 k = mont_out(&MR, mont_mul(&MR, mont_in(&MR,daa), mont_inv(&MR, mont_in(&MR,dbb))));
                        solved=1; kout=k; break;
                    }
                } else {
                    dp_used[slot]=1; dp_key[slot]=xo2; dp_a[slot]=ea; dp_b[slot]=eb;
                }
                since[j]=0;
            }
            if(since[j] > cap){
                capped++;
                u64 a = nextrand()%r, b2 = nextrand()%r;
                Pt S = pt_add(pt_mul(a,P), pt_mul(b2,Q));
                u64 x=S.x, y=S.y;
                u64 x1b=mont_mul(&MP,Beta,x), x2b=mont_mul(&MP,Beta2,x);
                int a4=0; u64 xcc=x; if(x1b<xcc){xcc=x1b;a4=1;} if(x2b<xcc){xcc=x2b;a4=2;}
                u64 yoo=mont_out(&MP,y); int s2=1; u64 ycc=y;
                if(yoo>Half){ ycc=subm(&MP,0,y); s2=-1; }
                u64 ea2=a, eb2=b2;
                if(a4){ u64 L=(a4==1)?lamM:lam2M; ea2=mont_out(&MR,mont_mul(&MR,mont_in(&MR,ea2),L)); eb2=mont_out(&MR,mont_mul(&MR,mont_in(&MR,eb2),L)); }
                if(s2<0){ ea2=(r-ea2)%r; eb2=(r-eb2)%r; }
                wx[j]=xcc; wy[j]=ycc; wa[j]=ea2; wbb[j]=eb2; hn[j]=0; since[j]=0; restarts++;
            }
        }
    }
    printf("%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\n",
        (unsigned long long)solved,(unsigned long long)kout,(unsigned long long)adds,
        (unsigned long long)dps,(unsigned long long)ev2,(unsigned long long)ev3,
        (unsigned long long)ev4,(unsigned long long)capped,(unsigned long long)restarts);
    return 0;
}
