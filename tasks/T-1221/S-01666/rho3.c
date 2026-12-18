// DP r-adding rho on j=0 curves (a=0): variant plain (no automorphisms) or class (order-6 group {+-1, phi, phi^2}, cycle escape lags 2,3,4).
// Usage: rho3 p b r Px Py Qx Qy beta lambda variant(0 plain,1 class) dpbits seed W
// Output JSON: k, verified, steps (additions), dps, escapes, ns_per_step, seconds
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 PP, CB, RR, BETA, BETA2, LAM, LAM2;
static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % PP); }
static inline u64 ad(u64 a, u64 b) { u64 c = a + b; return c >= PP ? c - PP : c; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + (PP - b); }
static u64 pw(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mm(r, a); a = mm(a, a); e >>= 1; } return r; }
static inline u64 inv(u64 a) { return pw(a, PP - 2); }
static inline u64 mr(u64 a, u64 b) { return (u64)((u128)a * b % RR); }
static u64 pwr(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mr(r, a); a = mr(a, a); e >>= 1; } return r; }
typedef struct { u64 x, y, inf; } pt;
static pt padd(pt A, pt B) {
    if (A.inf) return B; if (B.inf) return A;
    u64 l;
    if (A.x == B.x) {
        if (ad(A.y, B.y) == 0) { pt o = {0, 0, 1}; return o; }
        l = mm(mm(3, mm(A.x, A.x)), inv(ad(A.y, A.y)));
    } else l = mm(sb(B.y, A.y), inv(sb(B.x, A.x)));
    u64 x3 = sb(sb(mm(l, l), A.x), B.x);
    pt R = {x3, sb(mm(l, sb(A.x, x3)), A.y), 0}; return R;
}
static pt pmul(u64 k, pt P) { pt R = {0, 0, 1}; while (k) { if (k & 1) R = padd(R, P); P = padd(P, P); k >>= 1; } return R; }
static u64 rs; static u64 rnd(void) { u64 x = rs; x ^= x << 13; x ^= x >> 7; x ^= x << 17; rs = x; return x; }
static pt P0, Q0; static u64 sa[32], sbb[32]; static pt S[32];
#define TB 18
typedef struct { u64 x, y, a, b; int used; } ent; static ent *tab;
static int try_k(u64 k) { pt R = pmul(k, P0); return !R.inf && R.x == Q0.x && R.y == Q0.y; }
static int CLASS;
// canonicalize (x,y) with scalars (a,b): R -> u*R, u in {+-1, +-lam, +-lam^2}
static inline void canon(u64 *x, u64 *y, u64 *a, u64 *b) {
    if (!CLASS) return;
    u64 u = 1;
    if (CLASS) {
        u64 bx = mm(BETA, *x), b2x = mm(BETA2, *x);
        if (bx < *x && bx <= b2x) { *x = bx; u = LAM; }
        else if (b2x < *x && b2x < bx) { *x = b2x; u = LAM2; }
    }
    if (*y > PP - *y) { *y = PP - *y; u = (RR - u) % RR; }
    if (u != 1) { *a = mr(*a, u); *b = mr(*b, u); }
}
static void start(u64 *x, u64 *y, u64 *a, u64 *b) {
    for (;;) { u64 a0 = rnd() % RR, b0 = rnd() % RR; pt R = padd(pmul(a0, P0), pmul(b0, Q0)); if (R.inf) continue; *x = R.x; *y = R.y; *a = a0; *b = b0; canon(x, y, a, b); return; }
}
int main(int argc, char **argv) {
    if (argc < 14) return 2;
    PP = strtoull(argv[1], 0, 10); CB = strtoull(argv[2], 0, 10); RR = strtoull(argv[3], 0, 10);
    P0.x = strtoull(argv[4], 0, 10); P0.y = strtoull(argv[5], 0, 10); Q0.x = strtoull(argv[6], 0, 10); Q0.y = strtoull(argv[7], 0, 10);
    BETA = strtoull(argv[8], 0, 10); BETA2 = mm(BETA, BETA); LAM = strtoull(argv[9], 0, 10); LAM2 = mr(LAM, LAM);
    CLASS = atoi(argv[10]); int dpb = atoi(argv[11]); rs = strtoull(argv[12], 0, 10) * 0x9E3779B97F4A7C15ULL + 1; int W = atoi(argv[13]);
    for (int i = 0; i < 20; i++) rnd();
    for (int i = 0; i < 32; i++) { sa[i] = rnd() % RR; sbb[i] = rnd() % RR; S[i] = padd(pmul(sa[i], P0), pmul(sbb[i], Q0)); }
    tab = calloc(1ULL << TB, sizeof(ent));
    u64 mask = (1ULL << dpb) - 1, maxlen = 20ULL << dpb;
    static u64 X[256], Y[256], A[256], B[256], L[256], D[256], PR[256], HX[256][4], HY[256][4]; static int J[256], Z[256], HN[256];
    u64 steps = 0, dps = 0, esc = 0, k = 0; int done = 0;
    struct timespec t0, t1;
    for (int i = 0; i < W; i++) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; HN[i] = 0; }
    clock_gettime(CLOCK_MONOTONIC, &t0);
    while (!done) {
        u64 acc = 1;
        for (int i = 0; i < W; i++) {
            J[i] = (int)((X[i] * 0x9E3779B97F4A7C15ULL) >> 59);
            u64 dx = sb(S[J[i]].x, X[i]); Z[i] = (dx == 0); if (Z[i]) dx = 1;
            D[i] = dx; PR[i] = acc; acc = mm(acc, dx);
        }
        u64 iv = inv(acc);
        for (int i = W - 1; i >= 0 && !done; i--) {
            u64 ii = mm(iv, PR[i]); iv = mm(iv, D[i]);
            if (Z[i]) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; HN[i] = 0; continue; }
            int j = J[i];
            u64 l = mm(sb(S[j].y, Y[i]), ii);
            u64 x3 = sb(sb(mm(l, l), X[i]), S[j].x);
            u64 y3 = sb(mm(l, sb(X[i], x3)), Y[i]);
            u64 a3 = (A[i] + sa[j]) % RR, b3 = (B[i] + sbb[j]) % RR;
            steps++;
            canon(&x3, &y3, &a3, &b3);
            if (CLASS) {
                int hit = 0;
                for (int lg = 2; lg <= 4 && !hit; lg++)
                    if (HN[i] >= lg - 1 && HX[i][(HN[i] - (lg - 1)) & 3] == x3 && HY[i][(HN[i] - (lg - 1)) & 3] == y3) hit = 1;
                if (hit) {  // escape: alternate step j+1 (one extra addition)
                    int j2 = (j + 1) & 31; pt C = {X[i], Y[i], 0}; pt R = padd(C, S[j2]); steps++; esc++;
                    if (R.inf) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; HN[i] = 0; continue; }
                    x3 = R.x; y3 = R.y; a3 = (A[i] + sa[j2]) % RR; b3 = (B[i] + sbb[j2]) % RR; canon(&x3, &y3, &a3, &b3);
                }
                HX[i][HN[i] & 3] = X[i]; HY[i][HN[i] & 3] = Y[i]; HN[i]++;
            }
            X[i] = x3; Y[i] = y3; A[i] = a3; B[i] = b3; L[i]++;
            if ((((X[i] * 0xD6E8FEB86659FD93ULL) >> 20) & mask) == 0) {
                dps++;
                u64 h = (X[i] * 0x9E3779B97F4A7C15ULL) >> (64 - TB);
                for (;;) {
                    ent *e = &tab[h];
                    if (!e->used) { e->used = 1; e->x = X[i]; e->y = Y[i]; e->a = A[i]; e->b = B[i]; break; }
                    if (e->x == X[i]) {
                        if (!(e->a == A[i] && e->b == B[i])) {
                            u64 db = (e->b + RR - B[i]) % RR, c;
                            if (db) { c = mr((A[i] + RR - e->a) % RR, pwr(db, RR - 2)); if (try_k(c)) { k = c; done = 1; } }
                            if (!done && !CLASS) { u64 sv = (e->b + B[i]) % RR; if (sv) { c = mr((RR - (e->a + A[i]) % RR) % RR, pwr(sv, RR - 2)); if (try_k(c)) { k = c; done = 1; } } }
                        }
                        break;
                    }
                    h = (h + 1) & ((1ULL << TB) - 1);
                }
                if (done) break;
                L[i] = 0; continue;   /* keep walking from the distinguished point (no restart cost) */
            }
            if (L[i] > maxlen) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; HN[i] = 0; }
        }
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double el = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
    printf("{\"k\":\"%llu\",\"verified\":%d,\"steps\":%llu,\"dps\":%llu,\"escapes\":%llu,\"seconds\":%.4f,\"ns_per_step\":%.1f}\n", (unsigned long long)k, try_k(k), (unsigned long long)steps, (unsigned long long)dps, (unsigned long long)esc, el, el * 1e9 / (double)steps);
    return 0;
}
