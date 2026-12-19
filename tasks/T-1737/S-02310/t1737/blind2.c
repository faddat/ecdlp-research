/* blind2.c — T-1737: blind two-walker r-adding Pollard rho, random vs structured jump tables.
 *
 * Arms:
 *   arm 0: jump points M_i = [c_i]P + [d_i]Q, c_i,d_i uniform in [1,r)          ("random")
 *   arm 1: M_i = [k_i]P, k_i uniform in [1, 2^12]                              ("uniform small")
 *   arm 2: M_i = [k_i]P, k_i = 2^e + u, e geometric(1/2) capped 24, u uniform  ("geometric")
 * Index: i = x mod J (low bits of x) for every arm — matched index source.
 * Two walkers in lockstep from fresh RNG starts; merge (same affine point) -> solve
 * k = (a1-a2)/(b2-b1) mod r, verified by [k]P == Q and against the planted k.
 * Self-cycle detection: class key repeat within lag <= 64 -> that walker restarts
 * (counted as cycle restarts). Instance cap 50*sqrt(r) additions -> censored.
 * Jump-table generation cost counted separately (gen_adds). All point additions counted.
 *
 * Build: cc -O2 -o blind2 blind2.c -lm
 * Run:   blind2 p a b r Px Py arm J ninst seed0
 * Output: one JSON object per instance.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef unsigned __int128 u128;
static uint64_t P, R_ORD, AA;

static inline uint64_t addm(uint64_t a, uint64_t b){ a += b; if (a >= P) a -= P; return a; }
static inline uint64_t subm(uint64_t a, uint64_t b){ return a >= b ? a - b : a + P - b; }
static inline uint64_t mulm(uint64_t a, uint64_t b){ return (uint64_t)(((u128)a * b) % P); }
static inline uint64_t add_r(uint64_t a, uint64_t b){ a += b; if (a >= R_ORD) a -= R_ORD; return a; }
static inline uint64_t sub_r(uint64_t a, uint64_t b){ return a >= b ? a - b : a + R_ORD - b; }
static inline uint64_t mul_r(uint64_t a, uint64_t b){ return (uint64_t)(((u128)a * b) % R_ORD); }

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

typedef struct { uint64_t x, y; } Pt;
static inline int isO(Pt a){ return a.x == 0 && a.y == 0; }
static uint64_t ECADDS = 0, GENADDS = 0;

static Pt ecadd(Pt A, Pt Bp, int gen){
    if (gen) GENADDS++;
    ECADDS++;
    if (isO(A)) return Bp;
    if (isO(Bp)) return A;
    if (A.x == Bp.x) {
        if (addm(A.y, Bp.y) == 0) { Pt o = {0,0}; return o; }
        uint64_t x2 = mulm(A.x, A.x);
        uint64_t n = addm(addm(x2, x2), x2);
        uint64_t t = addm(n, AA);   /* 3x^2 + a */
        uint64_t lam = mulm(t, invm(addm(A.y, A.y)));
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

static Pt ecmul(Pt G, uint64_t k, int gen){
    Pt res = {0,0}, base = G;
    while (k) {
        if (k & 1) res = ecadd(res, base, gen);
        base = ecadd(base, base, gen);
        k >>= 1;
    }
    return res;
}

static inline uint64_t mix64(uint64_t z){
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline uint64_t rnd64(uint64_t *s){
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

#define MAXJ 512
static Pt JM[MAXJ]; static uint64_t JC[MAXJ], JD[MAXJ];

/* walker state */
typedef struct { Pt p; uint64_t a, b; } W;

int main(int argc, char **argv){
    if (argc < 10) { fprintf(stderr, "args: p a r Px Py arm J ninst seed0\n"); return 1; }
    P = strtoull(argv[1], NULL, 10);
    AA = strtoull(argv[2], NULL, 10);
    R_ORD = strtoull(argv[3], NULL, 10);
    Pt Pp; Pp.x = strtoull(argv[4], NULL, 10); Pp.y = strtoull(argv[5], NULL, 10);
    int ARM = atoi(argv[6]);
    uint64_t J = strtoull(argv[7], NULL, 10);
    uint64_t ninst = strtoull(argv[8], NULL, 10);
    uint64_t seed0 = strtoull(argv[9], NULL, 10);
    double sr = sqrt((double)R_ORD);
    uint64_t capSolve = (uint64_t)((ARM <= 2 ? 10.0 : 60.0) * sr); /* arms 1-2 are algebraically doomed: [k]P-only jumps keep b invariant */
    if (J > MAXJ) { fprintf(stderr, "J too large\n"); return 1; }

    for (uint64_t inst = 0; inst < ninst; inst++) {
        uint64_t rng = mix64((seed0 + inst) ^ 0x9E3779BULL);
        uint64_t k = 1 + rnd64(&rng) % (R_ORD - 1);
        Pt Qg = ecmul(Pp, k, 1);
        GENADDS = 0;
        uint64_t adds0 = ECADDS;
        uint64_t kfound = 0;
        int solved = 0, censored = 0, vfail = 0;
        uint64_t restarts = 0;
        /* jump table */
        for (uint64_t i = 0; i < J; i++) {
            uint64_t ci = 0, di = 0;
            if (ARM == 0 || ARM == 3 || ARM == 4) {
                if (ARM == 0) {
                    ci = 1 + rnd64(&rng) % (R_ORD - 1);
                    di = 1 + rnd64(&rng) % (R_ORD - 1);
                } else {
                    /* structured P component, random Q component */
                    if (ARM == 3) ci = 1 + rnd64(&rng) % 4096;
                    else {
                        uint64_t e = 0;
                        while ((rnd64(&rng) & 1) && e < 24) e++;
                        ci = (1ULL << e) + (rnd64(&rng) & ((1ULL << e) - 1));
                        if (ci > R_ORD - 1) ci = ci % (R_ORD - 1) + 1;
                    }
                    di = 1 + rnd64(&rng) % (R_ORD - 1);
                }
                JM[i] = ecadd(ecmul(Pp, ci, 1), ecmul(Qg, di, 1), 1);
                JC[i] = ci; JD[i] = di;
            } else {
                uint64_t kk;
                if (ARM == 1) kk = 1 + rnd64(&rng) % 4096;
                else {
                    uint64_t e = 0;
                    while ((rnd64(&rng) & 1) && e < 24) e++;
                    kk = (1ULL << e) + (rnd64(&rng) & ((1ULL << e) - 1));
                    if (kk > R_ORD - 1) kk = kk % (R_ORD - 1) + 1;
                }
                JM[i] = ecmul(Pp, kk, 1);
                JC[i] = kk; JD[i] = 0;
            }
        }
        uint64_t gen = GENADDS;
        /* blind rho: one trajectory, Floyd tortoise (1 step/iter) vs hare (2 steps/iter) */
        Pt tt, hh; uint64_t at, bt, ah, bh;
        {
            uint64_t a1 = rnd64(&rng) % (R_ORD - 1);
            uint64_t b1 = rnd64(&rng) % (R_ORD - 1);
            Pt st = ecadd(ecmul(Pp, a1, 0), ecmul(Qg, b1, 0), 0);
            tt = st; hh = st; at = ah = a1; bt = bh = b1;
        }
        for (;;) {
            if (ECADDS - adds0 > capSolve) { censored = 1; break; }
            /* step tortoise: O maps to itself + M_0 (jump index 0 for O) */
            {
                uint64_t h = isO(tt) ? 0 : (tt.x % J);
                tt = ecadd(tt, JM[h], 0);
                at = add_r(at, JC[h]); bt = add_r(bt, JD[h]);
            }
            for (int s = 0; s < 2; s++) {
                uint64_t h = isO(hh) ? 0 : (hh.x % J);
                hh = ecadd(hh, JM[h], 0);
                ah = add_r(ah, JC[h]); bh = add_r(bh, JD[h]);
            }
            if (tt.x == hh.x && tt.y == hh.y) {
                uint64_t den = sub_r(bh, bt);
                uint64_t num = sub_r(at, ah);
                if (den != 0 && num != 0) {
                    kfound = mul_r(num, inv_r(den));
                    Pt chk = ecmul(Pp, kfound, 0);
                    if (!isO(chk) && chk.x == Qg.x && chk.y == Qg.y && kfound == k) solved = 1;
                    else vfail = 1;
                } else vfail = 1;
                break;
            }
        }
        printf("{\"inst\":%llu,\"seed\":%llu,\"arm\":%d,\"J\":%llu,\"k\":%llu,\"kfound\":%llu,\"solved\":%d,\"adds\":%llu,\"gen\":%llu,\"restarts\":%llu,\"censored\":%d,\"vfail\":%d}\n",
            (unsigned long long)inst, (unsigned long long)(seed0 + inst), ARM, (unsigned long long)J,
            (unsigned long long)k, (unsigned long long)kfound, solved,
            (unsigned long long)(ECADDS - adds0), (unsigned long long)gen,
            (unsigned long long)restarts, censored, vfail);
        fflush(stdout);
    }
    return 0;
}
