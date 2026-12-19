/* neg_escape.c — fresh engine for T-1660 (written by this agent).
 * Negation-map DP rho on j=0 prime-field curves (T-1596 curve set).
 * Canonical {W,-W} representation, sign tracked in scalars (a,b) with
 * point = [a]Q + [b]P. Multiply-high jump index into J=256 precomputed
 * full-size jump points. DP test on low DB bits of canonical x.
 * Trail cap 40*2^DB steps since last DP (reset at each DP); run cap
 * 30*sqrt(r) additions. Fruitless-cycle detection: jump index repeats at
 * lag 2/3/4; escape index = (j+1) mod J (escape=0) or uniform random
 * (escape=1).
 *
 * stdin: lines "p b r Px Py" (one per curve).
 * argv: DB escape base_seed n_targets out_path
 * stdout file: one JSON line per instance.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef __int128 i128;

static u64 P, ninv, R2;

static void set_mod(u64 p) {
    P = p;
    ninv = 1;
    for (int i = 0; i < 63; i++) ninv *= 2 - p * ninv; /* p^{-1} mod 2^64 */
    ninv = (u64)0 - ninv;                              /* -p^{-1} mod 2^64 (REDC needs the negative) */
    u128 t = (u128)1 << 64;
    u64 r2 = (u64)(t % P);      /* R = 2^64 mod p */
    R2 = (u64)(((u128)r2 * r2) % P); /* R^2 mod p, plain value */
}
static inline u64 mont(u64 a, u64 b) {
    u128 t = (u128)a * b;
    u64 m = (u64)t * ninv;
    u128 u = (t + (u128)m * P) >> 64;
    if (u >= P) u -= P;
    return (u64)u;
}
static inline u64 to_mont(u64 x) { return mont(x, R2); }
static inline u64 from_mont(u64 xm) {
    u128 t = (u128)xm;
    u64 m = (u64)t * ninv;
    return (u64)((t + (u128)m * P) >> 64);
}

static u64 rng_state;
static inline u64 splitmix(void) {
    rng_state += 0x9E3779B97F4A7C15ULL;
    u64 z = rng_state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline u64 mix64(u64 x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

static u64 inv_mod(u64 a, u64 mod) { /* normal-domain modular inverse */
    if (a >= mod) a %= mod;
    int64_t t = 0, nt = 1;
    u64 r0 = mod, nr = a;
    while (nr) {
        u64 q = r0 / nr;
        int64_t tmp = t - (int64_t)q * nt; t = nt; nt = tmp;
        u64 tr = r0 - q * nr; r0 = nr; nr = tr;
    }
    if (t < 0) t += (int64_t)mod;
    return (u64)t;
}

/* normal-domain point ops (only used at init/verify) */
typedef struct { u64 x, y; } Pt; /* infinity: x==y==0 */
static inline u64 nm(u64 a) { return a >= P ? a % P : a; }
static inline u64 mulmod(u64 a, u64 b) { return (u64)(((u128)a * b) % P); }
static Pt padd(Pt A, Pt B) {
    if (A.x == 0 && A.y == 0) return B;
    if (B.x == 0 && B.y == 0) return A;
    u64 lam;
    if (A.x == B.x) {
        if ((A.y + B.y) % P == 0) { Pt o = {0, 0}; return o; }
        lam = mulmod(mulmod(3 * A.x % P, A.x), inv_mod((2 * A.y) % P, P));
    } else {
        lam = mulmod((B.y + P - A.y) % P, inv_mod((B.x + P - A.x) % P, P));
    }
    Pt C;
    C.x = nm(((u128)lam * lam + 2 * P - A.x - B.x) % P);
    C.y = nm(((u128)lam * ((A.x + P - C.x) % P) + P - A.y) % P);
    return C;
}
static Pt pmul(u64 k, Pt A) {
    Pt R = {0, 0};
    A.x = nm(A.x); A.y = nm(A.y);
    while (k) { if (k & 1) R = padd(R, A); A = padd(A, A); k >>= 1; }
    return R;
}

#ifndef J
#define J 256
#endif
#define W 16
#define TB 22
#define TSIZE (1u << TB)

static u64 jm[J], jw[J], jc[J], jd[J];
static u64 hash_mul;
static inline u64 jump_index(u64 x) {
    u64 hi = (u64)(((u128)x * hash_mul) >> 64);
    return hi % J;
}

static u64 *tx, *ty, *ta, *tbv;
static void treset(void) { memset(tx, 0, TSIZE * sizeof(u64)); }
static inline u64 thash(u64 x) { return (u64)((((u128)x * 0x9E3779B97F4A7C15ULL) >> 46) & (TSIZE - 1)); }
static int tinsert(u64 x, u64 y, u64 a, u64 b, u64 r, u64 *kout) {
    u64 i = thash(x);
    while (tx[i]) {
        if (tx[i] == x && ty[i] == y) {
            u64 db = (b + r - tbv[i]) % r; /* b2 - b1 */
            u64 da = (ta[i] + r - a) % r;  /* a1 - a2 */
            if (da == 0) return -1;
            *kout = (u64)(((u128)db * inv_mod(da, r)) % r);
            return 1;
        }
        i = (i + 1) & (TSIZE - 1);
    }
    tx[i] = x; ty[i] = y; ta[i] = a; tbv[i] = b;
    return 0;
}

static void restart_walker(int w, u64 seed, u64 r, Pt Qt, Pt Pbase,
                           u64 *wx, u64 *wy, u64 *wa, u64 *wb) {
    u64 a0 = seed % r, b0 = (seed >> 32) % r;
    Pt st = padd(pmul(a0, Qt), pmul(b0, Pbase));
    if (st.y > P - st.y) { st.y = P - st.y; a0 = (r - a0) % r; b0 = (r - b0) % r; }
    wx[w] = to_mont(st.x); wy[w] = to_mont(st.y);
    wa[w] = a0; wb[w] = b0;
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: DB escape base_seed n_targets out_path < curves\n"); return 2; }
    int DB = atoi(argv[1]);
    int escape = atoi(argv[2]);
    u64 base_seed = strtoull(argv[3], 0, 10);
    int ntargets = atoi(argv[4]);
    const char *outpath = argv[5];

    static u64 cp[256], cbv[256], cr[256], cpx[256], cpy[256];
    int ncurves = 0;
    while (ncurves < 256 && scanf("%llu %llu %llu %llu %llu",
        (unsigned long long *)&cp[ncurves], (unsigned long long *)&cbv[ncurves],
        (unsigned long long *)&cr[ncurves], (unsigned long long *)&cpx[ncurves],
        (unsigned long long *)&cpy[ncurves]) == 5) ncurves++;

    int COFF = 0;
    { const char *e = getenv("COFF"); if (e) COFF = atoi(e); }
    FILE *out = fopen(outpath, "w");
    tx = malloc(TSIZE * sizeof(u64));
    ty = malloc(TSIZE * sizeof(u64));
    ta = malloc(TSIZE * sizeof(u64));
    tbv = malloc(TSIZE * sizeof(u64));
    if (!tx || !ty || !ta || !tbv) return 3;

    u64 dp_mask = (1ULL << DB) - 1;
    u64 trail_cap = 40ULL << DB;
    hash_mul = mix64(base_seed + 0xC0FFEE);

    for (int ci = 0; ci < ncurves; ci++) {
        set_mod(cp[ci]);
        u64 r = cr[ci];
        Pt Pbase = {cpx[ci], cpy[ci]};
        u64 sr = (u64)sqrtl((long double)r);
        while (sr * sr > r) sr--;
        while ((sr + 1) * (sr + 1) <= r) sr++;
        u64 run_cap = 30ULL * sr;

        for (int ti = 0; ti < ntargets; ti++) {
            u64 iseed = mix64(base_seed ^ mix64((u64)(ci + COFF) * 7919 + (u64)ti + 13));
            u64 n = (iseed % (r - 2)) + 1;
            Pt Qt = pmul(n, Pbase);

            /* jump coefficients — same per instance across variants */
            rng_state = iseed ^ 0xA5A5A5A5DEADBEEFULL;
            for (int j = 0; j < J; j++) {
                jc[j] = splitmix() % r;
                jd[j] = splitmix() % r;
                Pt jp = padd(pmul(jc[j], Qt), pmul(jd[j], Pbase));
                jm[j] = to_mont(jp.x); jw[j] = to_mont(jp.y);
            }

            u64 wx[W], wy[W], wa[W], wb[W], hist[W][10], since_dp[W], since_restart[W]; /* hist = last canonical x values */
            long long add_total = 0, dp_restarts = 0, cap_restarts = 0;
            long long lag2e = 0, lag3e = 0, lag4e = 0, lag6e = 0, lag8e = 0, lag10e = 0;
            long long lag_restarts = 0;
            long long elig[5] = {0, 0, 0, 0, 0};
            int solved = 0, censored = 0;
            u64 kfound = 0;

            for (int w = 0; w < W; w++) {
                restart_walker(w, mix64(iseed ^ (0x777 + (u64)w)), r, Qt, Pbase, wx, wy, wa, wb);
                for (int q = 0; q < 10; q++) hist[w][q] = 0xFFFFFFFFULL;
                since_dp[w] = 0; since_restart[w] = 0;
            }
            treset();

            long long guard_max = (long long)run_cap + 8;
            while (!solved && !censored) {
                u64 dx[W], dy[W], ji[W], xnprev[W];
                int ok[W];
                for (int w = 0; w < W; w++) ok[w] = 1;
                for (int w = 0; w < W; w++) {
                    u64 xn = from_mont(wx[w]);
                    xnprev[w] = xn;
                    u64 j = jump_index(xn);
                    int laghit = 0;
                    u64 xn_hist = xnprev[w];
                    /* hist[0] = current position (pushed last round); lag-k repeat = match at hist[k-1] */
                    if (xn_hist == hist[w][1]) laghit = 2;
                    else if (xn_hist == hist[w][2]) laghit = 3;
                    else if (xn_hist == hist[w][3]) laghit = 4;
                    if (laghit) {
                        if (laghit == 2) lag2e++;
                        else if (laghit == 3) lag3e++;
                        else lag4e++;
                        if (escape == 0) j = (j + 1) % J;
                        else j = splitmix() % J;
                    }
                    ji[w] = j;
                    (void)xn_hist;
                    dx[w] = (jm[j] + P - wx[w]) % P;
                    dy[w] = (jw[j] + P - wy[w]) % P;
                    if (dx[w] == 0) { ok[w] = 0; dx[w] = to_mont(1); dy[w] = 0; }
                }
                /* batch inversion (Montgomery) */
                u64 pref[W + 1], suf[W + 1];
                pref[0] = to_mont(1);
                for (int w = 0; w < W; w++) pref[w + 1] = mont(pref[w], dx[w]);
                u64 total = pref[W];
                /* total_inv = mont(total^{-1}) via square-and-multiply with exponent p-2 */
                u64 total_inv;
                { u64 res = to_mont(1), base = total; u64 e = P - 2;
                  while (e) { if (e & 1) res = mont(res, base); base = mont(base, base); e >>= 1; }
                  total_inv = res; }
                suf[W] = to_mont(1);
                for (int w = W - 1; w >= 0; w--) suf[w] = mont(suf[w + 1], dx[w]);

                for (int w = 0; w < W; w++) {
                    if (!ok[w]) {
                        /* degenerate step: restart walker */
                        restart_walker(w, mix64(iseed ^ (0xF0000 + (u64)(++dp_restarts))), r, Qt, Pbase, wx, wy, wa, wb);
                        since_dp[w] = 0;
                        for (int q = 0; q < 10; q++) hist[w][q] = 0xFFFFFFFFULL;
                        since_restart[w] = 0;
                        continue;
                    }
                    u64 dminv = mont(mont(pref[w], suf[w + 1]), total_inv);
                    u64 lam = mont(dy[w], dminv);
                    u64 lam2 = mont(lam, lam);
                    u64 x3 = lam2 + 2 * P - wx[w] - jm[ji[w]];
                    x3 %= P;
                    u64 y3 = mont(lam, (wx[w] + P - x3) % P) + P - wy[w];
                    y3 %= P;
                    wx[w] = x3; wy[w] = y3;
                    wa[w] += jc[ji[w]]; if (wa[w] >= r) wa[w] -= r;
                    wb[w] += jd[ji[w]]; if (wb[w] >= r) wb[w] -= r;
                    add_total++;
                    since_dp[w]++;
                    u64 xn = from_mont(wx[w]);
                    u64 yn = from_mont(wy[w]);
                    if (yn > P - yn) {
                        wy[w] = to_mont(P - yn);
                        wa[w] = (r - wa[w]) % r;
                        wb[w] = (r - wb[w]) % r;
                        yn = P - yn;
                    }
                    since_restart[w]++;
                    /* lag-k point repeat: xn equals position k steps back */
                    int laghit = 0;
                    for (int q = 0; q < 10; q++) {
                        if (xn == hist[w][q]) { laghit = q + 1; break; }
                    }
                    if (laghit) {
                        if (laghit == 2) lag2e++;
                        else if (laghit == 3) lag3e++;
                        else if (laghit == 4) lag4e++;
                        else if (laghit == 6) lag6e++;
                        else if (laghit == 8) lag8e++;
                        else if (laghit == 10) lag10e++;
                        /* restart walker: fresh start, clear history */
                        restart_walker(w, mix64(iseed ^ (0xD0000 + (u64)(++lag_restarts))), r, Qt, Pbase, wx, wy, wa, wb);
                        since_restart[w] = 0;
                        for (int q = 0; q < 10; q++) hist[w][q] = 0xFFFFFFFFULL;
                        if (add_total >= (long long)run_cap) censored = 1;
                        continue;
                    }
                    hist[w][9] = hist[w][8]; hist[w][8] = hist[w][7]; hist[w][7] = hist[w][6];
                    hist[w][6] = hist[w][5]; hist[w][5] = hist[w][4]; hist[w][4] = hist[w][3];
                    hist[w][3] = hist[w][2]; hist[w][2] = hist[w][1]; hist[w][1] = hist[w][0]; hist[w][0] = xn;
                    for (int L = 2; L <= 10; L += 2) if (since_restart[w] >= L) elig[L/2-1]++;
                    if ((xn & dp_mask) == 0) {
                        dp_restarts++;
                        u64 k;
                        int st = tinsert(xn, yn, wa[w], wb[w], r, &k);
                        if (st == 1) {
                            Pt V = pmul(k, Pbase);
                            if (V.x == Qt.x && V.y == Qt.y) { solved = 1; kfound = k; }
                            else { treset(); }
                        }
                        if (!solved) {
                            restart_walker(w, mix64(iseed ^ (0xB0000 + (u64)dp_restarts)), r, Qt, Pbase, wx, wy, wa, wb);
                            since_dp[w] = 0;
                            for (int q = 0; q < 10; q++) hist[w][q] = 0xFFFFFFFFULL;
                            since_restart[w] = 0;
                        }
                    } else if (since_dp[w] >= trail_cap) {
                        cap_restarts++;
                        restart_walker(w, mix64(iseed ^ (0xC0000 + (u64)cap_restarts)), r, Qt, Pbase, wx, wy, wa, wb);
                        since_dp[w] = 0;
                        for (int q = 0; q < 10; q++) hist[w][q] = 0xFFFFFFFFULL;
                        since_restart[w] = 0;
                    }
                    if (add_total >= (long long)run_cap) censored = 1;
                    if (add_total > guard_max) censored = 1;
                }
            }
            fprintf(out, "{\"curve\":%d,\"target\":%d,\"solved\":%d,\"censored\":%d,\"k\":%llu,\"add\":%lld,\"dp\":%lld,\"cap\":%lld,\"lag2\":%lld,\"lag3\":%lld,\"lag4\":%lld,\"lag6\":%lld,\"lag8\":%lld,\"lag10\":%lld,\"el2\":%lld,\"el4\":%lld,\"el6\":%lld,\"el8\":%lld,\"el10\":%lld,\"sqrtr\":%llu}\n",
                ci + COFF, ti, solved, censored, (unsigned long long)kfound, add_total,
                dp_restarts, cap_restarts, lag2e, lag3e, lag4e, lag6e, lag8e, lag10e, elig[0], elig[1], elig[2], elig[3], elig[4], (unsigned long long)sr);
            fflush(out);
        }
    }
    fclose(out);
    return 0;
}
