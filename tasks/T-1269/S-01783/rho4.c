// DP r-adding rho with a prescribed step table on one prime-order curve, many runs.
// Usage: rho4 tablefile nruns seed dpbits walkers
// tablefile: line1: p a b r Px Py Qx Qy s ; line2: sa[0..s-1] ; line3: sb[0..s-1]   (S_j = sa_j P + sb_j Q)
// Prints one JSON line per run: {"steps":T,"k":K,"ok":0/1}. steps = number of point additions done by walkers (start points not counted).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef __int128 i128;
static u64 PP, CA, CB, RR;
static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % PP); }
static inline u64 ad(u64 a, u64 b) { u64 c = a + b; return c >= PP ? c - PP : c; }
static inline u64 sb_(u64 a, u64 b) { return a >= b ? a - b : a + (PP - b); }
static u64 inv(u64 a) { i128 t = 0, nt = 1, r = PP, nr = a; while (nr) { i128 q = r / nr, tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; } if (t < 0) t += PP; return (u64)t; }
static inline u64 mr(u64 a, u64 b) { return (u64)((u128)a * b % RR); }
static u64 pwr(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mr(r, a); a = mr(a, a); e >>= 1; } return r; }
typedef struct { u64 x, y; int inf; } pt;
static pt padd(pt A, pt B) {
    if (A.inf) return B; if (B.inf) return A;
    u64 l;
    if (A.x == B.x) { if (ad(A.y, B.y) == 0) { pt o = {0, 0, 1}; return o; } l = mm(ad(mm(3, mm(A.x, A.x)), CA), inv(ad(A.y, A.y))); }
    else l = mm(sb_(B.y, A.y), inv(sb_(B.x, A.x)));
    u64 x3 = sb_(sb_(mm(l, l), A.x), B.x);
    pt R = {x3, sb_(mm(l, sb_(A.x, x3)), A.y), 0}; return R;
}
static pt pmul(u64 k, pt P) { pt R = {0, 0, 1}; while (k) { if (k & 1) R = padd(R, P); P = padd(P, P); k >>= 1; } return R; }
static u64 rs;
static u64 rnd(void) { u64 z = (rs += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
static pt P0, Q0; static int s, lg; static u64 sa[64], sbb[64]; static pt S[64];
#define TB 18
typedef struct { u64 x, a, b; int used; } ent;
static ent *tab;
static int try_k(u64 k) { pt R = pmul(k, P0); return !R.inf && R.x == Q0.x && R.y == Q0.y; }
static void start(u64 *x, u64 *y, u64 *a, u64 *b) {
    for (;;) { u64 a0 = rnd() % RR, b0 = rnd() % RR; pt R = padd(pmul(a0, P0), pmul(b0, Q0)); if (R.inf) continue; *x = R.x; *y = R.y; *a = a0; *b = b0; return; }
}
int main(int argc, char **argv) {
    if (argc < 6) return 2;
    FILE *f = fopen(argv[1], "r"); if (!f) return 3;
    unsigned long long v[9];
    for (int i = 0; i < 9; i++) if (fscanf(f, "%llu", &v[i]) != 1) return 4;
    PP = v[0]; CA = v[1]; CB = v[2]; RR = v[3]; P0.x = v[4]; P0.y = v[5]; Q0.x = v[6]; Q0.y = v[7]; s = (int)v[8];
    for (int i = 0; i < s; i++) { unsigned long long t; if (fscanf(f, "%llu", &t) != 1) return 5; sa[i] = t; }
    for (int i = 0; i < s; i++) { unsigned long long t; if (fscanf(f, "%llu", &t) != 1) return 6; sbb[i] = t; }
    fclose(f);
    int nruns = atoi(argv[2]); u64 seed = strtoull(argv[3], 0, 10); int dpb = atoi(argv[4]); int W = atoi(argv[5]); if (W > 64) W = 64;
    lg = 0; while ((1 << lg) < s) lg++;
    for (int i = 0; i < s; i++) S[i] = padd(pmul(sa[i], P0), pmul(sbb[i], Q0));
    tab = malloc(sizeof(ent) << TB);
    u64 mask = (1ULL << dpb) - 1, maxlen = 20ULL << dpb;
    for (int run = 0; run < nruns; run++) {
        rs = seed * 0x9E3779B97F4A7C15ULL + (u64)run * 1000003ULL + 1; for (int i = 0; i < 10; i++) rnd();
        memset(tab, 0, sizeof(ent) << TB);
        u64 X[64], Y[64], A[64], B[64], L[64]; u64 steps = 0;
        for (int i = 0; i < W; i++) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; }
        int done = 0; u64 kfound = 0, ok = 0;
        while (!done) {
            for (int i = 0; i < W && !done; i++) {
                int j = (int)((X[i] * 0x9E3779B97F4A7C15ULL) >> (64 - lg)); if (lg == 0) j = 0;
                pt R = {X[i], Y[i], 0};
                if (X[i] == S[j].x) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; continue; }
                pt N = padd(R, S[j]); steps++;
                X[i] = N.x; Y[i] = N.y; A[i] = (A[i] + sa[j]) % RR; B[i] = (B[i] + sbb[j]) % RR; L[i]++;
                if ((((X[i] * 0xD6E8FEB86659FD93ULL) >> 20) & mask) == 0) {
                    u64 h = (X[i] * 0x9E3779B97F4A7C15ULL) >> (64 - TB);
                    for (;;) {
                        ent *e = &tab[h];
                        if (!e->used) { e->used = 1; e->x = X[i]; e->a = A[i]; e->b = B[i]; break; }
                        if (e->x == X[i]) {
                            if (!(e->a == A[i] && e->b == B[i])) {
                                u64 db = (e->b + RR - B[i]) % RR;
                                if (db) { u64 k = mr((A[i] + RR - e->a) % RR, pwr(db, RR - 2)); if (try_k(k)) { kfound = k; ok = 1; done = 1; } }
                            }
                            break;
                        }
                        h = (h + 1) & ((1ULL << TB) - 1);
                    }
                    if (!done) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; }
                } else if (L[i] > maxlen) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; }
            }
        }
        printf("{\"steps\":%llu,\"k\":%llu,\"ok\":%llu}\n", (unsigned long long)steps, (unsigned long long)kfound, (unsigned long long)ok);
        fflush(stdout);
    }
    return 0;
}
