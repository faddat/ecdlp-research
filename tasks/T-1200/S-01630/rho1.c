// Single-instance DP r-adding rho (one thread) for random toy curves up to 62-bit p.
// Usage: rho1 p a b r Px Py Qx Qy dpbits seed [walkers]
// Prints one JSON line: {"k":..,"verified":0/1,"steps":T,"dps":..,"trails":..}
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 PP, CA, CB, RR;
static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % PP); }
static inline u64 ad(u64 a, u64 b) { u64 c = a + b; return c >= PP ? c - PP : c; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + (PP - b); }
static u64 pw(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mm(r, a); a = mm(a, a); e >>= 1; } return r; }
static inline u64 inv(u64 a) { return pw(a, PP - 2); }
static inline u64 mr(u64 a, u64 b) { return (u64)((u128)a * b % RR); }
static u64 pwr(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mr(r, a); a = mr(a, a); e >>= 1; } return r; }
typedef struct { u64 x, y; int inf; } pt;
static pt padd(pt A, pt B) {
    if (A.inf) return B; if (B.inf) return A;
    u64 l;
    if (A.x == B.x) {
        if (ad(A.y, B.y) == 0) { pt o = {0, 0, 1}; return o; }
        l = mm(ad(mm(3, mm(A.x, A.x)), CA), inv(ad(A.y, A.y)));
    } else l = mm(sb(B.y, A.y), inv(sb(B.x, A.x)));
    u64 x3 = sb(sb(mm(l, l), A.x), B.x);
    pt R = {x3, sb(mm(l, sb(A.x, x3)), A.y), 0}; return R;
}
static pt pmul(u64 k, pt P) { pt R = {0, 0, 1}; while (k) { if (k & 1) R = padd(R, P); P = padd(P, P); k >>= 1; } return R; }
static u64 rs;
static u64 rnd(void) { u64 x = rs; x ^= x << 13; x ^= x >> 7; x ^= x << 17; rs = x; return x; }
static pt P0, Q0; static u64 sa[32], sbb[32]; static pt S[32];
#define TB 18
typedef struct { u64 x, a, b; int used; } ent;
static ent *tab;
static int try_k(u64 k) { pt R = pmul(k, P0); return !R.inf && R.x == Q0.x && R.y == Q0.y; }
static void start(u64 *x, u64 *y, u64 *a, u64 *b) {
    for (;;) { u64 a0 = rnd() % RR, b0 = rnd() % RR; pt R = padd(pmul(a0, P0), pmul(b0, Q0)); if (R.inf) continue; *x = R.x; *y = R.y; *a = a0; *b = b0; return; }
}
int main(int argc, char **argv) {
    if (argc < 11) return 2;
    PP = strtoull(argv[1], 0, 10); CA = strtoull(argv[2], 0, 10); CB = strtoull(argv[3], 0, 10); RR = strtoull(argv[4], 0, 10);
    P0.x = strtoull(argv[5], 0, 10); P0.y = strtoull(argv[6], 0, 10); Q0.x = strtoull(argv[7], 0, 10); Q0.y = strtoull(argv[8], 0, 10);
    int dpb = atoi(argv[9]); rs = strtoull(argv[10], 0, 10) * 0x9E3779B97F4A7C15ULL + 1;
    int W = argc > 11 ? atoi(argv[11]) : 16; if (W > 256) W = 256;
    for (int i = 0; i < 20; i++) rnd();
    for (int i = 0; i < 32; i++) { sa[i] = rnd() % RR; sbb[i] = rnd() % RR; S[i] = padd(pmul(sa[i], P0), pmul(sbb[i], Q0)); }
    tab = calloc(1ULL << TB, sizeof(ent));
    u64 mask = (1ULL << dpb) - 1, maxlen = 20ULL << dpb;
    u64 X[256], Y[256], A[256], B[256], L[256], D[256], PR[256]; int J[256], Z[256];
    u64 steps = 0, dps = 0, trails = 0;
    for (int i = 0; i < W; i++) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; trails++; }
    for (;;) {
        u64 acc = 1;
        for (int i = 0; i < W; i++) {
            J[i] = (int)((X[i] * 0x9E3779B97F4A7C15ULL) >> 59);
            u64 dx = sb(S[J[i]].x, X[i]); Z[i] = (dx == 0); if (Z[i]) dx = 1;
            D[i] = dx; PR[i] = acc; acc = mm(acc, dx);
        }
        u64 iv = inv(acc);
        for (int i = W - 1; i >= 0; i--) {
            u64 ii = mm(iv, PR[i]); iv = mm(iv, D[i]);
            if (Z[i]) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; trails++; continue; }
            int j = J[i];
            u64 l = mm(sb(S[j].y, Y[i]), ii);
            u64 x3 = sb(sb(mm(l, l), X[i]), S[j].x);
            Y[i] = sb(mm(l, sb(X[i], x3)), Y[i]); X[i] = x3;
            A[i] = (A[i] + sa[j]) % RR; B[i] = (B[i] + sbb[j]) % RR; L[i]++; steps++;
            if ((((X[i] * 0xD6E8FEB86659FD93ULL) >> 20) & mask) == 0) {
                dps++;
                u64 h = (X[i] * 0x9E3779B97F4A7C15ULL) >> (64 - TB);
                for (;;) {
                    ent *e = &tab[h];
                    if (!e->used) { e->used = 1; e->x = X[i]; e->a = A[i]; e->b = B[i]; break; }
                    if (e->x == X[i]) {
                        if (!(e->a == A[i] && e->b == B[i])) {
                            u64 db = (e->b + RR - B[i]) % RR, k;
                            if (db) { k = mr((A[i] + RR - e->a) % RR, pwr(db, RR - 2)); if (try_k(k)) { printf("{\"k\":\"%llu\",\"verified\":1,\"steps\":%llu,\"dps\":%llu,\"trails\":%llu}\n", (unsigned long long)k, (unsigned long long)steps, (unsigned long long)dps, (unsigned long long)trails); return 0; } }
                            u64 sbv = (e->b + B[i]) % RR;
                            if (sbv) { k = mr((RR - (e->a + A[i]) % RR) % RR, pwr(sbv, RR - 2)); if (try_k(k)) { printf("{\"k\":\"%llu\",\"verified\":1,\"steps\":%llu,\"dps\":%llu,\"trails\":%llu}\n", (unsigned long long)k, (unsigned long long)steps, (unsigned long long)dps, (unsigned long long)trails); return 0; } }
                        }
                        break;
                    }
                    h = (h + 1) & ((1ULL << TB) - 1);
                }
                start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; trails++; continue;
            }
            if (L[i] > maxlen) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; trails++; }
        }
    }
}
