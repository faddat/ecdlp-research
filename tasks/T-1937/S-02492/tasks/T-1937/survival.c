/* survival.c — T-1937: absorbing-2-cycle survival law for canonical-folded walks, no escape.
 * Negation walk (A=2): state k in Z_r canonical min(k, r-k); k' = canon(k + delta_h), h = H(k).
 * G6 walk (A=6): state (a,b) in Z_r[w]/(w^2+w+1), canonical lex-min of 6 associates;
 *   jumps on the a-axis: delta_h = ((h+1)*m, 0).
 * No escape: the walk runs until it enters a 2-cycle (lag-2 canonical equality),
 * then stays absorbed (the map is deterministic; we detect first entry).
 * Output: per-seed time-to-first-2-cycle; aggregate survival curve S(n) and mean.
 * argv: A(2|6) J r omega seeds steps_cap seed0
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

int main(int argc, char **argv) {
    int A = atoi(argv[1]);
    uint64_t J = strtoull(argv[2], 0, 10);
    Rr = strtoull(argv[3], 0, 10);
    uint64_t omega = strtoull(argv[4], 0, 10); /* cube root of unity mod r (A=6) */
    uint64_t seeds = strtoull(argv[5], 0, 10);
    uint64_t cap = strtoull(argv[6], 0, 10);
    uint64_t seed0 = strtoull(argv[7], 0, 10);

    uint64_t m = splitmix64(seed0 * 31 + 7) | 1;
    uint64_t delta[JMAX];
    for (uint64_t h = 0; h < J; h++) delta[h] = ((u128)(h + 1) * m) % Rr;

    unsigned long long *T = calloc(seeds, sizeof *T);
    unsigned long long absorbed = 0, exposure = 0;
    for (uint64_t s = 0; s < seeds; s++) {
        uint64_t seed = seed0 + 7919 * s + 1;
        uint64_t k2, k1, k0, h1;
        if (A == 2) {
            k2 = 1 + splitmix64(seed ^ 0xABCD) % (Rr - 2);
            k1 = canon1((uint64_t)(((u128)k2 + delta[hash_h(k2, J)]) % Rr));
        } else {
            uint64_t a2 = 1 + splitmix64(seed ^ 0x1234) % (Rr - 1);
            uint64_t b2 = 1 + splitmix64(seed ^ 0x5678) % (Rr - 1);
            uint64_t c[2]; g6_canon((int64_t)a2, (int64_t)b2, c);
            k2 = c[0];
            /* store b in k1 temporarily via paired arrays below */
            /* Use two-lag pairs of (a,b) */
            uint64_t A2 = c[0], B2 = c[1];
            uint64_t T1 = (uint64_t)(((u128)A2 + delta[hash_h(A2 ^ splitmix64(B2), J)]) % Rr);
            uint64_t c1[2]; g6_canon((int64_t)T1, (int64_t)B2, c1);
            /* advance */
            uint64_t A1 = c1[0], B1 = c1[1];
            uint64_t t2 = 0;
            for (uint64_t i = 0; i < cap; i++) {
                uint64_t h = hash_h(A1 ^ splitmix64(B1), J);
                uint64_t Tn = (uint64_t)(((u128)A1 + delta[h]) % Rr);
                uint64_t c0[2]; g6_canon((int64_t)Tn, (int64_t)B1, c0);
                if (c0[0] == A2 && c0[1] == B2) { t2 = i + 1; break; }
                A2 = A1; B2 = B1; A1 = c0[0]; B1 = c0[1];
            }
            T[s] = t2 ? t2 : 0;
            exposure += t2 ? t2 : cap;
            if (t2) absorbed++;
            continue;
        }
        h1 = hash_h(k1, J);
        uint64_t t = 0;
        for (uint64_t i = 0; i < cap; i++) {
            uint64_t h = hash_h(k1, J);
            k0 = canon1((uint64_t)(((u128)k1 + delta[h]) % Rr));
            if (k0 == k2) { t = i + 1; break; }
            k2 = k1; k1 = k0;
        }
        T[s] = t;
        exposure += t ? t : cap;
        if (t) absorbed++;
    }
    /* survival curve at geometric grid + mean estimate */
    double mean_abs = 0; unsigned long long na = 0;
    for (uint64_t s = 0; s < seeds; s++) if (T[s]) { mean_abs += T[s]; na++; }
    if (na) mean_abs /= na;
    /* c_A estimate: mean of exponential = J/c_A  =>  c_A = J/mean  (cap-corrected roughly) */
    double c_est = na ? (double)J / mean_abs : 0;
    /* survival at n = J/4, J/2, J, 2J, 4J */
    double surv[5]; double ns[5] = {0.25, 0.5, 1, 2, 4};
    for (int q = 0; q < 5; q++) {
        double n = ns[q] * J; unsigned long long alive = 0;
        for (uint64_t s = 0; s < seeds; s++) if (T[s] == 0 || (double)T[s] > n) alive++;
        surv[q] = (double)alive / seeds;
    }
    printf("{\"A\":%d,\"J\":%llu,\"r\":%llu,\"seeds\":%llu,\"cap\":%llu,\"absorbed\":%llu,"
           "\"mean_absorption\":%.4f,\"c_A_est\":%.6f,\"c_A_poisson\":%.6f,\"naive_c\":%.6f,"
           "\"surv\":[%.4f,%.4f,%.4f,%.4f,%.4f],\"surv_n\":[%.1f,%.1f,%.1f,%.1f,%.1f]}\n",
           A, (unsigned long long)J, (unsigned long long)Rr,
           (unsigned long long)seeds, (unsigned long long)cap,
           absorbed, mean_abs, c_est, (double)absorbed / exposure, 1.0 / A,
           surv[0], surv[1], surv[2], surv[3], surv[4],
           ns[0]*J, ns[1]*J, ns[2]*J, ns[3]*J, ns[4]*J);
    free(T);
    return 0;
}
