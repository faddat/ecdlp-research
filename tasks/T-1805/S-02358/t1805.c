/* t1805.c — paired negation-walk (A=2) vs order-6 class-walk (A=6) DP Pollard rho
 * on certified prime-order j=0 curves, 44 bits, deterministic escape "index+1",
 * cycle detection window L=12, lags 2..12 counted by shortest lag.
 *
 * Walk dynamics:
 *   negation walk (walk=0): class rep = (x, min(y, p-y)); step R' = canon(R + M_h).
 *   G6 class walk (walk=1): class rep under mu_6 = <-1, phi>, phi(x,y)=(beta*x,y),
 *     canon: x* = min(x, beta*x, beta^2*x) -> j*, then y* = min(y, p-y);
 *     coefficient multiplier m = s * lambda^{j*} mod r.
 *   Jump index h = high bits of mix64(x*, y*) — a function of the class only.
 *   DP: top DB bits of (x* * K2) zero. DB = round(log2(sqrt(r)/3200)).
 *   Trail cap 20*2^DB steps; spawn: new start = canon(old start + S0), one addition.
 *   Detection: current class key equal to any of last 12 class keys -> event at
 *   shortest lag l in 2..12, escape = use jump index (h+1) mod J for this step.
 *   Per-instance solve cap 30*sqrt(r) additions (censored if exceeded).
 *   Every recovered k checked by [k]P == Q and against the planted k.
 * All point additions counted (walk steps, escape steps, spawn/restart, setup D&A).
 *
 * Build: cc -O2 -o rho rho.c -lm
 * Usage: rho p b r lambda beta Px Py walk J ninst seed0
 * Output: one JSON object per line.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef unsigned __int128 u128;

static uint64_t P, R_ORD, LAM, BETA, BETA2, LAM2;

static inline uint64_t addm(uint64_t a, uint64_t b){ a += b; if (a >= P) a -= P; return a; }
static inline uint64_t subm(uint64_t a, uint64_t b){ return a >= b ? a - b : a + P - b; }
static inline uint64_t add_r(uint64_t a, uint64_t b){ a += b; if (a >= R_ORD) a -= R_ORD; return a; }
static inline uint64_t sub_r(uint64_t a, uint64_t b){ return a >= b ? a - b : a + R_ORD - b; }

/* Montgomery: moduli < 2^63, R = 2^64 */
static uint64_t PINV, R2P, RINV_R, R2R;
static inline uint64_t montp(uint64_t a, uint64_t b){
    u128 t = (u128)a * b;
    uint64_t m = (uint64_t)t * PINV;
    u128 u = (t + (u128)m * P) >> 64;
    return (u >= P) ? (uint64_t)(u - P) : (uint64_t)u;
}
static inline uint64_t montr(uint64_t a, uint64_t b){
    u128 t = (u128)a * b;
    uint64_t m = (uint64_t)t * RINV_R;
    u128 u = (t + (u128)m * R_ORD) >> 64;
    return (u >= R_ORD) ? (uint64_t)(u - R_ORD) : (uint64_t)u;
}
static inline uint64_t mulm_ref(uint64_t a, uint64_t b){ return (uint64_t)(((u128)a * b) % P); }
static inline uint64_t mulm(uint64_t a, uint64_t b){ return montp(montp(a, R2P), b); }
static inline uint64_t mul_r(uint64_t a, uint64_t b){ return montr(montr(a, R2R), b); }

static uint64_t invm(uint64_t a){
    uint64_t u = a % P, v = P, x1 = 1, x2 = 0;
    while (u != 1 && v != 1) {
        while (!(u & 1)) { u >>= 1; x1 = (x1 & 1) ? (x1 + P) >> 1 : x1 >> 1; }
        while (!(v & 1)) { v >>= 1; x2 = (x2 & 1) ? (x2 + P) >> 1 : x2 >> 1; }
        if (u >= v) { u -= v; x1 = (x1 >= x2) ? x1 - x2 : x1 + P - x2; }
        else        { v -= u; x2 = (x2 >= x1) ? x2 - x1 : x2 + P - x1; }
    }
    return u == 1 ? x1 : x2;
}

static uint64_t inv_r(uint64_t a){
    uint64_t u = a % R_ORD, v = R_ORD, x1 = 1, x2 = 0;
    while (u != 1 && v != 1) {
        while (!(u & 1)) { u >>= 1; x1 = (x1 & 1) ? (x1 + R_ORD) >> 1 : x1 >> 1; }
        while (!(v & 1)) { v >>= 1; x2 = (x2 & 1) ? (x2 + R_ORD) >> 1 : x2 >> 1; }
        if (u >= v) { u -= v; x1 = (x1 >= x2) ? x1 - x2 : x1 + R_ORD - x2; }
        else        { v -= u; x2 = (x2 >= x1) ? x2 - x1 : x2 + R_ORD - x1; }
    }
    return u == 1 ? x1 : x2;
}

typedef struct { uint64_t x, y; } Pt; /* O = (0,0) */

static inline int isO(Pt a){ return a.x == 0 && a.y == 0; }

static uint64_t ECADDS = 0;

static Pt ecadd(Pt A, Pt Bp){
    ECADDS++;
    if (isO(A)) return Bp;
    if (isO(Bp)) return A;
    if (A.x == Bp.x) {
        if (addm(A.y, Bp.y) == 0) { Pt o = {0,0}; return o; }
        uint64_t x2 = mulm(A.x, A.x);
        uint64_t n = addm(addm(x2, x2), x2);          /* 3x^2 */
        uint64_t lam = mulm(n, invm(addm(A.y, A.y))); /* 2y */
        uint64_t x3 = subm(mulm(lam, lam), addm(A.x, A.x));
        uint64_t y3 = subm(mulm(lam, subm(A.x, x3)), A.y);
        Pt r = {x3, y3}; return r;
    }
    uint64_t dy = subm(Bp.y, A.y);
    uint64_t dx = subm(Bp.x, A.x);
    uint64_t lam = mulm(dy, invm(dx));
    uint64_t x3 = subm(subm(mulm(lam, lam), A.x), Bp.x);
    uint64_t y3 = subm(mulm(lam, subm(A.x, x3)), A.y);
    Pt r = {x3, y3}; return r;
}

static Pt ecmul(Pt G, uint64_t k){
    Pt res = {0,0}, base = G;
    while (k) {
        if (k & 1) res = ecadd(res, base);
        base = ecadd(base, base);
        k >>= 1;
    }
    return res;
}

/* walk state: R = a*Pp + b*Q */
typedef struct { Pt p; uint64_t a, b; int inf; } St;

static int WALK; /* 0 negation, 1 G6 */

static void canon(St *s){
    if (s->inf) return;
    if (WALK == 0) {
        uint64_t ny = P - s->p.y;
        if (s->p.y > ny) {
            s->p.y = ny;
            s->a = sub_r(0, s->a);
            s->b = sub_r(0, s->b);
        }
    } else {
        uint64_t x0 = s->p.x;
        uint64_t x1 = mulm(x0, BETA), x2 = mulm(x0, BETA2);
        int j = 0; uint64_t xm = x0;
        if (x1 < xm) { xm = x1; j = 1; }
        if (x2 < xm) { xm = x2; j = 2; }
        int neg = (s->p.y > P - s->p.y);
        uint64_t m = (j == 1) ? LAM : (j == 2) ? LAM2 : 1;
        if (neg) m = sub_r(0, m);
        s->a = mul_r(s->a, m);
        s->b = mul_r(s->b, m);
        s->p.x = xm;
        s->p.y = neg ? P - s->p.y : s->p.y;
    }
}

static inline uint64_t mix64(uint64_t z){
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline uint64_t keyof(uint64_t x, uint64_t y){ return mix64(x ^ mix64(y)); }

static inline uint64_t rnd64(uint64_t *s){
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

#define MAXJ 4096
static Pt JM[MAXJ]; static uint64_t JC[MAXJ], JD[MAXJ];
static Pt S0P; static uint64_t S0A, S0B;

static Pt Pp, Qg;

int main(int argc, char **argv){
    if (argc < 12) { fprintf(stderr, "args: p b r lambda beta Px Py walk J ninst seed0 [DB]\n"); return 1; }
    P = strtoull(argv[1], NULL, 10);
    uint64_t Bc = strtoull(argv[2], NULL, 10);
    R_ORD = strtoull(argv[3], NULL, 10);
    LAM = strtoull(argv[4], NULL, 10);
    BETA = strtoull(argv[5], NULL, 10);
    {
        /* Montgomery constants: PINV = -P^{-1} mod 2^64, R2 = R^2 mod modulus */
        uint64_t inv = 1;
        for (int i = 0; i < 63; i++) { inv *= 2 - P * inv; }   /* P^{-1} mod 2^64 (Newton) */
        PINV = (uint64_t)(0 - inv);
        uint64_t r1 = (uint64_t)((((u128)1) << 64) % P);
        R2P = (uint64_t)(((u128)r1 * r1) % P);
        uint64_t invr = 1;
        for (int i = 0; i < 63; i++) { invr *= 2 - R_ORD * invr; }
        RINV_R = (uint64_t)(0 - invr);
        uint64_t rr1 = (uint64_t)((((u128)1) << 64) % R_ORD);
        R2R = (uint64_t)(((u128)rr1 * rr1) % R_ORD);
        /* sanity */
        if (montp(montp(P - 1, R2P), P - 1) != 1) { fprintf(stderr, "mont P sanity fail P=%llu PINV=%llu R2P=%llu mid=%llu\n", (unsigned long long)P, (unsigned long long)PINV, (unsigned long long)R2P, (unsigned long long)montp(P - 1, R2P)); return 1; }
        if (montr(montr(R_ORD - 1, R2R), R_ORD - 1) != 1) { fprintf(stderr, "mont r sanity fail\n"); return 1; }
        { uint64_t x = 123456789 % P, y = (P - 7) % P;
          if (mulm(x, y) != mulm_ref(x, y) || mulm(x, y) != mulm_ref(x, y)) { fprintf(stderr, "mulm mismatch\n"); return 1; } }
    }
    BETA2 = mulm(BETA, BETA);
    LAM2 = mul_r(LAM, LAM);
    Pp.x = strtoull(argv[6], NULL, 10); Pp.y = strtoull(argv[7], NULL, 10);
    WALK = atoi(argv[8]);
    uint64_t J = strtoull(argv[9], NULL, 10);
    uint64_t ninst = strtoull(argv[10], NULL, 10);
    uint64_t seed0 = strtoull(argv[11], NULL, 10);
    (void)Bc;
    int LB = 0; while ((1ULL << LB) < J) LB++;
    if ((1ULL << LB) != J) { fprintf(stderr, "J must be a power of 2\n"); return 1; }
    if (J > MAXJ) { fprintf(stderr, "J too large\n"); return 1; }

    double sr = sqrt((double)R_ORD);
    int DB = (argc > 12) ? atoi(argv[12]) : (int)lround(log2(sr / 3200.0));
    if (DB < 1) DB = 1; if (DB > 40) DB = 40;
    uint64_t capTrail = 20ULL << DB;
    uint64_t capSolve = (uint64_t)(30.0 * sr);
    uint64_t K2 = 0xD1B54A32D192ED03ULL;
    int DBSH = 64 - DB;

    for (uint64_t inst = 0; inst < ninst; inst++) {
        uint64_t sd = seed0 + inst;
        uint64_t rng = mix64(sd ^ 0xABCD1234ULL);
        uint64_t k = 1 + rnd64(&rng) % (R_ORD - 1);
        Qg = ecmul(Pp, k);
        /* jump table */
        for (uint64_t i = 0; i < J; i++) {
            uint64_t c = 1 + rnd64(&rng) % (R_ORD - 1);
            uint64_t d = 1 + rnd64(&rng) % (R_ORD - 1);
            JM[i] = ecadd(ecmul(Pp, c), ecmul(Qg, d));
            JC[i] = c; JD[i] = d;
        }
        /* spawn point S0 */
        {
            uint64_t c = 1 + rnd64(&rng) % (R_ORD - 1);
            uint64_t d = 1 + rnd64(&rng) % (R_ORD - 1);
            S0P = ecadd(ecmul(Pp, c), ecmul(Qg, d));
            S0A = c; S0B = d;
        }

        /* DP store */
        enum { DPCAP = 1 << 17 };
        static uint64_t dk[DPCAP], dx[DPCAP], dyv[DPCAP], da[DPCAP], db[DPCAP];
        memset(dk, 0, sizeof(dk)); /* key 0 = empty (mix64 never 0 for distinct? assume; store x=0 guard) */
        uint64_t adds0 = ECADDS, adds = 0, restarts = 0, escapes = 0, lag2 = 0, lag2_fresh = 0;
        /* T-1805 buckets: fresh lag-2 events and eligible steps by trail state.
           bucket = 0: post-restart (ssr<=2), 1: early (3<=ssr<=10), 2: deep (ssr>10, no prior escape),
           3: deep after an escape (ssr>10, escaped since spawn). */
        uint64_t fbuck[4] = {0,0,0,0}, ebuck[4] = {0,0,0,0};
        /* T-1805b: fresh lag-2 events and eligible steps by steps since last
           escape: e = 1,2,3,4,5+ -> index 0..4 (esince==0 means previous step
           was a detection: those are chained, never fresh). */
        uint64_t ffine[5] = {0,0,0,0,0}, efine[5] = {0,0,0,0,0};
        uint64_t escAt = 1000; int escSinceSpawn = 0;
        uint64_t ssr = 0;
        int vfail = 0;
        uint64_t ev[13]; memset(ev, 0, sizeof(ev));
        int censored = 0, solved = 0;
        uint64_t kfound = 0;


        uint64_t a1 = 1 + rnd64(&rng) % (R_ORD - 1);
        uint64_t b1 = 1 + rnd64(&rng) % (R_ORD - 1);
        St start; start.p = ecadd(ecmul(Pp, a1), ecmul(Qg, b1)); start.a = a1; start.b = b1; start.inf = 0;
        canon(&start);

        static uint64_t ring[24];
        int rc = 0; /* ring count */
        int lastDetect = 0;

        for (int tr = 0; !solved && !censored && !vfail; tr++) {
            St cur = start;
            rc = 0; lastDetect = 0;
            uint64_t steps = 0;
            for (;;) {
                /* DP check on arrival */
                if (!cur.inf) {
                    uint64_t key = keyof(cur.p.x, cur.p.y);
                    uint64_t dpv = mix64(cur.p.x) >> DBSH;
                    if (dpv == 0) {
                        uint64_t hsh = key | 1;
                        uint64_t slot = hsh % DPCAP;
                        while (dk[slot] != 0 && dk[slot] != hsh) slot = (slot + 1) % DPCAP;
                        if (dk[slot] == 0) {
                            dk[slot] = hsh; dx[slot] = cur.p.x; dyv[slot] = cur.p.y;
                            da[slot] = cur.a; db[slot] = cur.b;
                        } else if (dx[slot] == cur.p.x && dyv[slot] == cur.p.y) {
                            if (db[slot] != cur.b) {
                                uint64_t num = sub_r(da[slot], cur.a);
                                uint64_t den = sub_r(cur.b, db[slot]);
                                if (den != 0) {
                                    kfound = mul_r(num, inv_r(den));
                                    Pt chk = ecmul(Pp, kfound);
                                    if (!isO(chk) && chk.x == Qg.x && chk.y == Qg.y && kfound == k) solved = 1;
                                    else vfail = 1; /* should never happen */
                                } else vfail = 1;
                            }
                        }
                        if (solved || censored) break;
                        /* trail ends at DP: spawn a new start = canon(cur + S0 + M_j), j random */
                        { uint64_t jj = rnd64(&rng) % J;
                          St ns; ns.p = ecadd(ecadd(cur.p, S0P), JM[jj]);
                          ns.a = add_r(add_r(cur.a, S0A), JC[jj]); ns.b = add_r(add_r(cur.b, S0B), JD[jj]); ns.inf = 0;
                          canon(&ns); start = ns; restarts++; ssr = 0; escSinceSpawn = 0; escAt = 0; }
                        break;
                    }
                    if (rc >= 2) {   /* lag-2 detectable steps only */
                      int bk = (ssr <= 2) ? 0 : (ssr <= 10) ? 1 : (escSinceSpawn ? 3 : 2);
                      ebuck[bk]++;
                      if (!lastDetect && escSinceSpawn) {
                        uint64_t e = ssr - escAt;
                        efine[e >= 5 ? 4 : e]++;
                      }
                    }
                    /* cycle detection window: compare key to last min(rc,12) keys */
                    int lim = rc < 12 ? rc : 12;
                    int lag = 0;
                    for (int i = 1; i <= lim; i++) {
                        if (ring[(rc - i + 24) % 24] == key) { lag = i; break; }
                    }
                    if (lag >= 2) {
                        ev[lag >= 12 ? 12 : lag]++;
                        if (lag == 2) {
                            lag2++;
                            if (!lastDetect) {
                                lag2_fresh++;
                                int bk = (ssr <= 2) ? 0 : (ssr <= 10) ? 1 : (escSinceSpawn ? 3 : 2);
                                if (rc >= 2) {
                                    fbuck[bk]++;
                                    if (escSinceSpawn) {
                                        uint64_t e = ssr - escAt;
                                        ffine[e >= 5 ? 4 : e]++;
                                    }
                                }
                            }
                        }
                        escapes++; lastDetect = 1; escSinceSpawn = 1; escAt = ssr;
                    } else lastDetect = 0;
                    ring[rc % 24] = key; rc++;
                }
                steps++; ssr++;
                if (steps > capTrail) {
                    { uint64_t jj = rnd64(&rng) % J;
                      St ns; ns.p = ecadd(ecadd(cur.p, S0P), JM[jj]);
                      ns.a = add_r(add_r(cur.a, S0A), JC[jj]); ns.b = add_r(add_r(cur.b, S0B), JD[jj]); ns.inf = 0;
                      canon(&ns); start = ns; restarts++; ssr = 0; escSinceSpawn = 0; escAt = 0; }
                    break;
                }
                if (ECADDS - adds0 > capSolve) { censored = 1; break; }
                /* one walk step */
                uint64_t h = keyof(cur.p.x, cur.p.y) >> (64 - LB);
                if (lastDetect) h = (h + 1) % J;   /* deterministic escape index+1 */
                St nx; nx.p = ecadd(cur.p, JM[h]); nx.a = add_r(cur.a, JC[h]); nx.b = add_r(cur.b, JD[h]); nx.inf = 0;
                canon(&nx);
                cur = nx;
            }
        }
        adds = ECADDS - adds0;
        printf("{\"inst\":%llu,\"seed\":%llu,\"walk\":%d,\"J\":%llu,\"k\":%llu,\"kfound\":%llu,\"solved\":%d,\"adds\":%llu,\"lag2\":%llu,\"lag2_fresh\":%llu,\"escapes\":%llu,\"restarts\":%llu,\"censored\":%d,\"vfail\":%d,\"lag\":[%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu],\"DB\":%d,\"fbuck\":[%llu,%llu,%llu,%llu],\"ebuck\":[%llu,%llu,%llu,%llu],\"ffine\":[%llu,%llu,%llu,%llu,%llu],\"efine\":[%llu,%llu,%llu,%llu,%llu]}\n",
            (unsigned long long)inst, (unsigned long long)(seed0 + inst), WALK, (unsigned long long)J,
            (unsigned long long)k, (unsigned long long)kfound, solved, (unsigned long long)adds,
            (unsigned long long)lag2, (unsigned long long)lag2_fresh, (unsigned long long)escapes,
            (unsigned long long)restarts, censored, (unsigned)vfail,
            (unsigned long long)ev[2], (unsigned long long)ev[3], (unsigned long long)ev[4], (unsigned long long)ev[5],
            (unsigned long long)ev[6], (unsigned long long)ev[7], (unsigned long long)ev[8], (unsigned long long)ev[9],
            (unsigned long long)ev[10], (unsigned long long)ev[11], (unsigned long long)ev[12], DB,
            (unsigned long long)fbuck[0], (unsigned long long)fbuck[1], (unsigned long long)fbuck[2], (unsigned long long)fbuck[3],
            (unsigned long long)ebuck[0], (unsigned long long)ebuck[1], (unsigned long long)ebuck[2], (unsigned long long)ebuck[3],
            (unsigned long long)ffine[0], (unsigned long long)ffine[1], (unsigned long long)ffine[2],
            (unsigned long long)ffine[3], (unsigned long long)ffine[4],
            (unsigned long long)efine[0], (unsigned long long)efine[1], (unsigned long long)efine[2],
            (unsigned long long)efine[3], (unsigned long long)efine[4]);
        if (vfail) printf("WARN vfail inst %llu\n", (unsigned long long)inst);
        fflush(stdout);
    }
    return 0;
}
