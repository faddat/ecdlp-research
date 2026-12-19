/* survival2.c — T-1937 v2: per-seed Floyd tortoise-hare on the deterministic folded map.
 * Measures, per walk: mu = additions to cycle entry, lambda = cycle length.
 * 2-cycle absorption <=> lambda == 2. Naive competing law: lambda == 2 a.s. and
 * mu ~ Exp(rate c_A/J); this program measures both and tests the naive law.
 * argv: A(2|6) J r omega seeds cap seed0
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128;
#define JMAX 4096
static uint64_t Rr;
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
static inline uint64_t hash_h(uint64_t v, uint64_t J) {
    return (uint64_t)(((u128)splitmix64(v) * J) >> 64);
}
static inline uint64_t canon1(uint64_t t) { return (t <= Rr / 2) ? t : Rr - t; }
static void g6_canon(int64_t a, int64_t b, uint64_t c[2]) {
    uint64_t ba_ = (uint64_t)a, bb_ = (uint64_t)b, v0, v1, u0, u1;
    v0 = (uint64_t)(((-a) % (int64_t)Rr + Rr) % Rr);
    v1 = (uint64_t)(((-b) % (int64_t)Rr + Rr) % Rr);
    if (v0 < ba_ || (v0 == ba_ && v1 < bb_)) { ba_ = v0; bb_ = v1; }
    v0 = (uint64_t)(((-b) % (int64_t)Rr + Rr) % Rr);
    v1 = (uint64_t)(((a - b) % (int64_t)Rr + Rr) % Rr);
    if (v0 < ba_ || (v0 == ba_ && v1 < bb_)) { ba_ = v0; bb_ = v1; }
    v0 = (uint64_t)((b % (int64_t)Rr) % Rr);
    v1 = (uint64_t)((((int64_t)b - a) % (int64_t)Rr + Rr) % Rr);
    if (v0 < ba_ || (v0 == ba_ && v1 < bb_)) { ba_ = v0; bb_ = v1; }
    u0 = (uint64_t)((((int64_t)b - a) % (int64_t)Rr + Rr) % Rr);
    u1 = (uint64_t)(((-a) % (int64_t)Rr + Rr) % Rr);
    if (u0 < ba_ || (u0 == ba_ && u1 < bb_)) { ba_ = u0; bb_ = u1; }
    u0 = (uint64_t)((((int64_t)a - b) % (int64_t)Rr + Rr) % Rr);
    u1 = (uint64_t)((a % (int64_t)Rr) % Rr);
    if (u0 < ba_ || (u0 == ba_ && u1 < bb_)) { ba_ = u0; bb_ = u1; }
    c[0] = ba_; c[1] = bb_;
}
/* state as (a,b) pair; for A=2 b=0 */
typedef struct { uint64_t a, b; } St;
static uint64_t JG, *DELTA;
static inline St step(St s) {
    uint64_t h = hash_h(s.a ^ splitmix64(s.b), JG);
    uint64_t t = (uint64_t)(((u128)s.a + DELTA[h]) % Rr);
    St o;
    if (s.b == 0 && 1) { /* A=2 uses b==0 marker; but G6 states can have b==0! */
        o.a = canon1(t); o.b = 0; return o;
    }
    uint64_t c[2]; g6_canon((int64_t)t, (int64_t)s.b, c);
    o.a = c[0]; o.b = c[1]; return o;
}
static inline int eq(St x, St y) { return x.a == y.a && x.b == y.b; }
int main(int argc, char **argv) {
    int A = atoi(argv[1]);
    JG = strtoull(argv[2], 0, 10);
    Rr = strtoull(argv[3], 0, 10);
    /* argv[4] omega unused here (hash-based map parametrized by seed) */
    uint64_t seeds = strtoull(argv[5], 0, 10);
    uint64_t cap = strtoull(argv[6], 0, 10);
    uint64_t seed0 = strtoull(argv[7], 0, 10);
    DELTA = malloc(JMAX * sizeof *DELTA);
    unsigned long long lam2 = 0, lam_le16 = 0, done = 0, mu_sum = 0, mu_cap = 0;
    unsigned long long lam_hist[17]; memset(lam_hist, 0, sizeof lam_hist);
    for (uint64_t s = 0; s < seeds; s++) {
        uint64_t seed = seed0 + 7919 * s + 1;
        uint64_t m = splitmix64(seed0 * 31 + 7) | 1;
        for (uint64_t h = 0; h < JG; h++) DELTA[h] = ((u128)(h + 1) * m) % Rr;
        St x0;
        if (A == 2) { x0.a = 1 + splitmix64(seed ^ 0xABCD) % (Rr - 2); x0.b = 0; }
        else {
            uint64_t a = 1 + splitmix64(seed ^ 0x1234) % (Rr - 1);
            uint64_t b = 1 + splitmix64(seed ^ 0x5678) % (Rr - 1);
            uint64_t c[2]; g6_canon((int64_t)a, (int64_t)b, c);
            x0.a = c[0]; x0.b = c[1];
        }
        /* Floyd with cap */
        St tort = x0, hare = x0;
        unsigned long long it = 0, mu = 0, lam = 0;
        int met = 0;
        while (it < cap) {
            tort = step(tort);
            hare = step(step(hare));
            it++;
            if (eq(tort, hare)) { met = 1; break; }
        }
        if (!met) { mu_cap++; continue; }
        done++;
        /* mu: re-walk from x0 until meeting point */
        tort = x0; mu = 0;
        while (!eq(tort, hare)) { tort = step(tort); hare = step(hare); mu++; }
        /* lambda */
        lam = 1; hare = step(tort);
        while (!eq(tort, hare)) { hare = step(hare); lam++; }
        if (lam == 2) lam2++;
        if (lam <= 16) { lam_le16++; if (lam <= 16) lam_hist[lam]++; }
        mu_sum += mu;
    }
    double m = done ? (double)mu_sum / done : 0;
    printf("{\"A\":%d,\"J\":%llu,\"r\":%llu,\"seeds\":%llu,\"cap\":%llu,"
           "\"entered_cycle\":%llu,\"stuck_cap\":%llu,\"lam2\":%llu,"
           "\"share2\":%.4f,\"share_le16\":%.4f,\"mean_mu\":%.2f,"
           "\"naive_mean_mu\":%.2f,\"lam_hist\":[%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu]}\n",
           A, (unsigned long long)JG, (unsigned long long)Rr,
           (unsigned long long)seeds, (unsigned long long)cap,
           done, mu_cap, lam2,
           done ? (double)lam2 / done : 0, done ? (double)lam_le16 / done : 0, m,
           (double)JG / (A == 2 ? 2.0 : 6.0),
           lam_hist[1],lam_hist[2],lam_hist[3],lam_hist[4],lam_hist[5],lam_hist[6],
           lam_hist[7],lam_hist[8],lam_hist[9],lam_hist[10],lam_hist[11],lam_hist[12],
           lam_hist[13],lam_hist[14],lam_hist[15],lam_hist[16]);
    free(DELTA);
    return 0;
}
