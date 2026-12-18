// Restart/stopping policies for generic r-adding rho on one toy curve (one thread).
// Usage: rho2 p a b r Px Py Qx Qy mode W dpbits krestart seed
//   mode 0: DP rho, W walkers, no restart      mode 1: DP rho, W walkers, table cleared and walkers restarted after krestart*sqrt(r) steps
//   mode 2: Floyd cycle finding (single trail, 3 additions per iteration), restart on trivial/false collisions
// Output one JSON line: steps, restarts, false_candidates, trivial_collisions, verified.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 PP, CA, CB, RR;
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
static u64 false_cand = 0, trivial = 0;
static int try_k(u64 k) { pt R = pmul(k, P0); return !R.inf && R.x == Q0.x && R.y == Q0.y; }
// resolve collision (a1,b1) vs (a2,b2); returns 1 and sets *k if a verified solution found
static int resolve(u64 a1, u64 b1, u64 a2, u64 b2, u64 *k) {
    int tried = 0;
    u64 db = (b1 + RR - b2) % RR;
    if (db) { u64 c = mr((a2 + RR - a1) % RR, pwr(db, RR - 2)); tried = 1; if (try_k(c)) { *k = c; return 1; } false_cand++; }
    u64 sv = (b1 + b2) % RR;
    if (sv) { u64 c = mr((RR - (a1 + a2) % RR) % RR, pwr(sv, RR - 2)); tried = 1; if (try_k(c)) { *k = c; return 1; } false_cand++; }
    if (!tried) trivial++;
    return 0;
}
static void start(u64 *x, u64 *y, u64 *a, u64 *b) {
    for (;;) { u64 a0 = rnd() % RR, b0 = rnd() % RR; pt R = padd(pmul(a0, P0), pmul(b0, Q0)); if (R.inf) continue; *x = R.x; *y = R.y; *a = a0; *b = b0; return; }
}
static inline void fstep(u64 *x, u64 *y, u64 *a, u64 *b) {
    int j = (int)((*x * 0x9E3779B97F4A7C15ULL) >> 59);
    pt A = {*x, *y, 0}; pt R = padd(A, S[j]);
    if (R.inf) { start(x, y, a, b); return; }
    *x = R.x; *y = R.y; *a = (*a + sa[j]) % RR; *b = (*b + sbb[j]) % RR;
}
int main(int argc, char **argv) {
    if (argc < 14) return 2;
    PP = strtoull(argv[1], 0, 10); CA = strtoull(argv[2], 0, 10); CB = strtoull(argv[3], 0, 10); RR = strtoull(argv[4], 0, 10);
    P0.x = strtoull(argv[5], 0, 10); P0.y = strtoull(argv[6], 0, 10); P0.inf = 0; Q0.x = strtoull(argv[7], 0, 10); Q0.y = strtoull(argv[8], 0, 10); Q0.inf = 0;
    int mode = atoi(argv[9]); int W = atoi(argv[10]); int dpb = atoi(argv[11]); double krs = atof(argv[12]);
    rs = strtoull(argv[13], 0, 10) * 0x9E3779B97F4A7C15ULL + 1; if (W > 256) W = 256;
    for (int i = 0; i < 20; i++) rnd();
    // the step table depends only on the instance (argv[14] = instance seed), not on the policy seed
    u64 saved = rs; rs = (argc > 14 ? strtoull(argv[14], 0, 10) : 1) * 0xD1B54A32D192ED03ULL + 7; for (int i = 0; i < 10; i++) rnd();
    for (int i = 0; i < 32; i++) { sa[i] = rnd() % RR; sbb[i] = rnd() % RR; S[i] = padd(pmul(sa[i], P0), pmul(sbb[i], Q0)); }
    rs = saved;
    double sq = sqrt((double)RR);
    u64 steps = 0, restarts = 0, k = 0;
    if (mode == 2) {
        for (;;) {
            u64 tx, ty, ta, tb, hx, hy, ha, hb; start(&tx, &ty, &ta, &tb); hx = tx; hy = ty; ha = ta; hb = tb;
            for (;;) {
                fstep(&tx, &ty, &ta, &tb); fstep(&hx, &hy, &ha, &hb); fstep(&hx, &hy, &ha, &hb); steps += 3;
                if (tx == hx && ty == hy) break;
            }
            if (ta == ha && tb == hb) { trivial++; restarts++; continue; }  // same pair: tail-only collision
            if (resolve(ta, tb, ha, hb, &k)) break;
            restarts++;
        }
    } else {
        tab = calloc(1ULL << TB, sizeof(ent));
        u64 mask = (1ULL << dpb) - 1, maxlen = 20ULL << dpb, since = 0;
        u64 X[256], Y[256], A[256], B[256], L[256], D[256], PR[256]; int J[256], Z[256];
        for (int i = 0; i < W; i++) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; }
        int done = 0;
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
                if (Z[i]) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; continue; }
                int j = J[i];
                u64 l = mm(sb(S[j].y, Y[i]), ii);
                u64 x3 = sb(sb(mm(l, l), X[i]), S[j].x);
                Y[i] = sb(mm(l, sb(X[i], x3)), Y[i]); X[i] = x3;
                A[i] = (A[i] + sa[j]) % RR; B[i] = (B[i] + sbb[j]) % RR; L[i]++; steps++; since++;
                if ((((X[i] * 0xD6E8FEB86659FD93ULL) >> 20) & mask) == 0) {
                    u64 h = (X[i] * 0x9E3779B97F4A7C15ULL) >> (64 - TB);
                    for (;;) {
                        ent *e = &tab[h];
                        if (!e->used) { e->used = 1; e->x = X[i]; e->a = A[i]; e->b = B[i]; break; }
                        if (e->x == X[i]) { if (!(e->a == A[i] && e->b == B[i])) { if (resolve(e->a, e->b, A[i], B[i], &k)) done = 1; } break; }
                        h = (h + 1) & ((1ULL << TB) - 1);
                    }
                    start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; continue;
                }
                if (L[i] > maxlen) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; }
            }
            if (!done && mode == 1 && (double)since > krs * sq) {  // global restart: clear table, new starts
                memset(tab, 0, (1ULL << TB) * sizeof(ent)); since = 0; restarts++;
                for (int i = 0; i < W; i++) { start(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; }
            }
        }
    }
    printf("{\"k\":\"%llu\",\"verified\":%d,\"steps\":%llu,\"restarts\":%llu,\"false_cand\":%llu,\"trivial\":%llu}\n", (unsigned long long)k, try_k(k), (unsigned long long)steps, (unsigned long long)restarts, (unsigned long long)false_cand, (unsigned long long)trivial);
    return 0;
}
