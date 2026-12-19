/* t1797.c — lag-2k cycle-event measurement for the negation walk, k up to 5,
 * following the S-02209 (T-1714) conventions:
 *   - canonical representative: (x, min(y, p-y)); fold sign eps = -1 when the
 *     raw sum has y in the upper half (fold sign tracked in the scalar coeffs);
 *   - jump index h = high bits of mix64(x,y), a function of the class only;
 *   - on ANY detected repeat at shortest lag l in 2..10 the event is recorded
 *     at lag l and the walker is restarted with cleared history (fresh start
 *     point canon(cur + S0 + M_j), j uniform random);
 *   - odd lags predicted exactly 0;
 *   - eligible-step denominators: elig[l] counts steps at which the walker has
 *     at least l history steps since the last restart (only such steps can
 *     produce a lag-l detection);
 *   - DP-based Pollard solve for k with density 2^-DB; every recovered k
 *     checked by [k]P == Q against the planted scalar.
 * Scalar walk: u_{t+1} = eps * (u_t + c_h) with jump coefficients c_h mod r,
 * mirrored on the point side (a,b) for the DP solve.
 * rate(lag 2k) = ev[2k] / elig[2k];  c_k = rate * 2 * J^k.
 *
 * Usage: t1797 p b r Px Py J ninst seed0 [DB] [steps_per_inst_cap]
 * Output: one JSON object per instance.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef unsigned __int128 u128;

static uint64_t P, R_ORD;

static inline uint64_t addm(uint64_t a, uint64_t b){ a += b; if (a >= P) a -= P; return a; }
static inline uint64_t subm(uint64_t a, uint64_t b){ return a >= b ? a - b : a + P - b; }
static inline uint64_t add_r(uint64_t a, uint64_t b){ a += b; if (a >= R_ORD) a -= R_ORD; return a; }
static inline uint64_t sub_r(uint64_t a, uint64_t b){ return a >= b ? a - b : a + R_ORD - b; }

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
        uint64_t n = addm(addm(x2, x2), x2);
        uint64_t lam = mulm(n, invm(addm(A.y, A.y)));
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
    Pt res = {0,0};
    while (k) {
        if (k & 1) res = ecadd(res, G);
        G = ecadd(G, G);
        k >>= 1;
    }
    return res;
}

typedef struct { Pt p; uint64_t a, b; int inf; } St;

static void canon(St *s){
    if (s->inf) return;
    uint64_t ny = P - s->p.y;
    if (s->p.y > ny) {
        s->p.y = ny;
        s->a = sub_r(0, s->a);
        s->b = sub_r(0, s->b);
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
#define MAXLAG 10
static Pt JM[MAXJ]; static uint64_t JC[MAXJ], JD[MAXJ];
static Pt S0P; static uint64_t S0A, S0B;
static Pt Pp, Qg;

int main(int argc, char **argv){
    if (argc < 10) { fprintf(stderr, "args: p b r Px Py J ninst seed0 [DB] [addcap_per_inst]\n"); return 1; }
    P = strtoull(argv[1], NULL, 10);
    uint64_t Bc = strtoull(argv[2], NULL, 10);
    R_ORD = strtoull(argv[3], NULL, 10);
    (void)Bc;
    {
        uint64_t inv = 1;
        for (int i = 0; i < 63; i++) { inv *= 2 - P * inv; }
        PINV = (uint64_t)(0 - inv);
        uint64_t r1 = (uint64_t)((((u128)1) << 64) % P);
        R2P = (uint64_t)(((u128)r1 * r1) % P);
        uint64_t invr = 1;
        for (int i = 0; i < 63; i++) { invr *= 2 - R_ORD * invr; }
        RINV_R = (uint64_t)(0 - invr);
        uint64_t rr1 = (uint64_t)((((u128)1) << 64) % R_ORD);
        R2R = (uint64_t)(((u128)rr1 * rr1) % R_ORD);
        if (mulm(P - 1, P - 1) != 1) { fprintf(stderr, "mont P sanity fail\n"); return 1; }
        if (mul_r(R_ORD - 1, R_ORD - 1) != 1) { fprintf(stderr, "mont r sanity fail\n"); return 1; }
    }
    Pp.x = strtoull(argv[4], NULL, 10); Pp.y = strtoull(argv[5], NULL, 10);
    uint64_t J = strtoull(argv[6], NULL, 10);
    uint64_t ninst = strtoull(argv[7], NULL, 10);
    uint64_t seed0 = strtoull(argv[8], NULL, 10);
    int LB = 0; while ((1ULL << LB) < J) LB++;
    if ((1ULL << LB) != J) { fprintf(stderr, "J must be a power of 2\n"); return 1; }
    if (J > MAXJ) { fprintf(stderr, "J too large\n"); return 1; }

    double sr = sqrt((double)R_ORD);
    int DB = (argc > 9) ? atoi(argv[9]) : (int)lround(log2(sr / 3200.0));
    if (DB < 1) DB = 1; if (DB > 40) DB = 40;
    uint64_t capAdds = (argc > 10) ? strtoull(argv[10], NULL, 10)
                                   : (uint64_t)(30.0 * sr);
    uint64_t K2 = 0xD1B54A32D192ED03ULL;
    int DBSH = 64 - DB;

    for (uint64_t inst = 0; inst < ninst; inst++) {
        uint64_t rng = mix64((seed0 + inst) ^ 0x1797DEADULL);
        uint64_t k = 1 + rnd64(&rng) % (R_ORD - 1);
        Qg = ecmul(Pp, k);
        for (uint64_t i = 0; i < J; i++) {
            uint64_t c = 1 + rnd64(&rng) % (R_ORD - 1);
            uint64_t d = 1 + rnd64(&rng) % (R_ORD - 1);
            JM[i] = ecadd(ecmul(Pp, c), ecmul(Qg, d));
            JC[i] = c; JD[i] = d;
        }
        {
            uint64_t c = 1 + rnd64(&rng) % (R_ORD - 1);
            uint64_t d = 1 + rnd64(&rng) % (R_ORD - 1);
            S0P = ecadd(ecmul(Pp, c), ecmul(Qg, d)); S0A = c; S0B = d;
        }

        enum { DPCAP = 1 << 16 };
        static uint64_t dky[DPCAP], dx[DPCAP], dyv[DPCAP], da[DPCAP], db[DPCAP];
        memset(dky, 0, sizeof(dky));
        uint64_t adds0 = ECADDS;
        uint64_t ev[MAXLAG + 1]; memset(ev, 0, sizeof(ev));
        uint64_t elig[MAXLAG + 1]; memset(elig, 0, sizeof(elig));
        uint64_t steps = 0, restarts = 0, detEvents = 0;
        int vfail = 0, censored = 0, solved = 0;
        uint64_t kfound = 0;

        uint64_t a1 = 1 + rnd64(&rng) % (R_ORD - 1);
        uint64_t b1 = 1 + rnd64(&rng) % (R_ORD - 1);
        St cur; cur.p = ecadd(ecmul(Pp, a1), ecmul(Qg, b1));
        cur.a = a1; cur.b = b1; cur.inf = 0;
        canon(&cur);
        /* jump points are multiples of P only */
        static uint64_t ring[MAXLAG + 2];
        int rc = 0;
        uint64_t ssr = 0; /* steps since restart */
        const uint64_t TRAILCAP = 600; /* restart if no detection for this many steps:
            undetected long cycles would otherwise trap the walker forever */

        for (;;) {
            if (solved || censored || vfail) break;
            uint64_t key = keyof(cur.p.x, cur.p.y);
            /* eligible steps for lag l: rc >= l */
            for (int l = 2; l <= MAXLAG; l++) if (rc >= l) elig[l]++;
            /* DP check */
            uint64_t dpv = mix64(cur.p.x) >> DBSH;
            if (dpv == 0) {
                uint64_t hsh = key | 1;
                uint64_t slot = hsh % DPCAP;
                while (dky[slot] != 0 && dky[slot] != hsh) slot = (slot + 1) % DPCAP;
                if (dky[slot] == 0) {
                    dky[slot] = hsh; dx[slot] = cur.p.x; dyv[slot] = cur.p.y;
                    da[slot] = cur.a; db[slot] = cur.b;
                } else if (dx[slot] == cur.p.x && dyv[slot] == cur.p.y && db[slot] != cur.b) {
                    uint64_t num = sub_r(da[slot], cur.a);
                    uint64_t den = sub_r(cur.b, db[slot]);
                    if (den != 0) {
                        kfound = mul_r(num, inv_r(den));
                        Pt chk = ecmul(Pp, kfound);
                        if (!isO(chk) && chk.x == Qg.x && chk.y == Qg.y && kfound == k) solved = 1;
                        else vfail = 1;
                    }
                }
                if (solved || vfail) break;
            }
            /* cycle detection: shortest lag in 2..MAXLAG */
            int lag = 0;
            int lim = rc < MAXLAG ? rc : MAXLAG;
            for (int i = 1; i <= lim; i++) {
                if (ring[(rc - i + MAXLAG + 2) % (MAXLAG + 2)] == key) { lag = i; break; }
            }
            steps++; ssr++;
            if (lag >= 2 && lag <= MAXLAG) { ev[lag]++; detEvents++; }
            if (lag >= 1 || ssr > TRAILCAP) {
                /* restart with cleared history: canon(cur + S0 + M_j) */
                uint64_t jj = rnd64(&rng) % J;
                St ns;
                ns.p = ecadd(ecadd(cur.p, S0P), JM[jj]);
                ns.a = add_r(add_r(cur.a, S0A), JC[jj]);
                ns.b = add_r(add_r(cur.b, S0B), JD[jj]); ns.inf = 0;
                canon(&ns);
                cur = ns; restarts++; rc = 0; ssr = 0;
            } else {
                ring[rc % (MAXLAG + 2)] = key; rc++;
                /* normal walk step */
                uint64_t h = key >> (64 - LB);
                St nx;
                nx.p = ecadd(cur.p, JM[h]);
                nx.a = add_r(cur.a, JC[h]); nx.b = add_r(cur.b, JD[h]); nx.inf = 0;
                canon(&nx);
                cur = nx;
            }
            if (ECADDS - adds0 > capAdds) { censored = 1; break; }
        }
        printf("{\"inst\":%llu,\"seed\":%llu,\"J\":%llu,\"k\":%llu,\"kfound\":%llu,\"solved\":%d,\"vfail\":%d,\"censored\":%d,\"adds\":%llu,\"steps\":%llu,\"restarts\":%llu,\"ev\":[%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu],\"elig\":[%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu]}\n",
            (unsigned long long)inst, (unsigned long long)(seed0 + inst), (unsigned long long)J,
            (unsigned long long)k, (unsigned long long)kfound, solved, vfail, censored,
            (unsigned long long)(ECADDS - adds0), (unsigned long long)steps,
            (unsigned long long)restarts,
            (unsigned long long)ev[2], (unsigned long long)ev[3], (unsigned long long)ev[4],
            (unsigned long long)ev[5], (unsigned long long)ev[6], (unsigned long long)ev[7],
            (unsigned long long)ev[8], (unsigned long long)ev[9], (unsigned long long)ev[10],
            (unsigned long long)elig[2], (unsigned long long)elig[3], (unsigned long long)elig[4],
            (unsigned long long)elig[5], (unsigned long long)elig[6], (unsigned long long)elig[7],
            (unsigned long long)elig[8], (unsigned long long)elig[9], (unsigned long long)elig[10]);
        fflush(stdout);
    }
    return 0;
}
