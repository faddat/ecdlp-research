// Blind real-EC calibration: leaked-scalar-bit kangaroo (Gaudry-Schost style tame/wild class walk) on j=0 curves.
// pattern: 0 = 1D contiguous leakage of n, class group G2 = {+-1}
//          1 = 2D GLV balanced leakage (L/2,L/2) of canonical (k1,k2), class group G6
//          2 = 2D GLV one-sided leakage (L,0), G6
//          3 = 2D balanced, G2 only (control)       4 = 2D one-sided, G2 only (control)
// n = k1 + k2*lambda (mod r), (k1,k2) = Voronoi/Babai-reduced pair w.r.t. the Eisenstein-norm reduced basis of {(a,b): a+b*lambda = 0 mod r}.
// Cost unit: one affine point addition (walk steps, escape steps, walker start additions). Tables, jump points, the final [n]P check are not counted.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128; typedef __int128 i128;
static u64 PP, BB, RR, OM, LAM;
static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % PP); }
static inline u64 ad(u64 a, u64 b) { u64 c = a + b; return c >= PP ? c - PP : c; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + (PP - b); }
static u64 invm(u64 a, u64 m) { i128 t = 0, nt = 1, r = m, nr = a % m; while (nr) { i128 q = r / nr, tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; } if (t < 0) t += m; return (u64)t; }
static inline u64 inv(u64 a) { return invm(a, PP); }
typedef struct { u64 x, y; int inf; } pt;
static u64 nadds = 0;
static pt padd0(pt A, pt B) {
    if (A.inf) return B; if (B.inf) return A;
    u64 l;
    if (A.x == B.x) {
        if (ad(A.y, B.y) == 0) { pt o = {0, 0, 1}; return o; }
        l = mm(mm(3, mm(A.x, A.x)), inv(ad(A.y, A.y)));
    } else l = mm(sb(B.y, A.y), inv(sb(B.x, A.x)));
    u64 x3 = sb(sb(mm(l, l), A.x), B.x);
    pt R = {x3, sb(mm(l, sb(A.x, x3)), A.y), 0}; return R;
}
static inline pt padd(pt A, pt B) { nadds++; return padd0(A, B); }
static pt pneg(pt A) { if (!A.inf) A.y = A.y ? PP - A.y : 0; return A; }
static pt pmul(u64 k, pt P) { pt R = {0, 0, 1}; while (k) { if (k & 1) R = padd0(R, P); P = padd0(P, P); k >>= 1; } return R; }
static pt pmuls(i64 k, pt P) { return k >= 0 ? pmul((u64)k, P) : pneg(pmul((u64)(-k), P)); }
static pt phi(pt A) { if (!A.inf) A.x = mm(A.x, OM); return A; }
static u64 rs;
static u64 rnd(void) { u64 z = (rs += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
typedef struct { i64 a, b; } vec;
// Eisenstein: v = a + b*w, w^2 = -1 - w.  w*v = (-b, a-b); zeta = -w (order 6): zeta*v = (b, b-a)
static inline vec zmul(vec v) { vec r = {v.b, v.b - v.a}; return r; }
static inline vec zpow(vec v, int m) { while (m--) v = zmul(v); return v; }
static i128 fdiv(i128 a, i128 b) { i128 q = a / b; if ((a % b != 0) && ((a < 0) != (b < 0))) q--; return q; }
static u64 rmod(i128 v) { i128 m = (i128)RR; v %= m; if (v < 0) v += m; return (u64)v; }
static u64 ev(vec v) { return rmod((i128)v.a + (i128)v.b * (i128)LAM); }
static u64 evz[6];
static int D, NU;       // dimension (1 or 2), number of class units (2 or 6)
static pt P0, Q0, Qp, G[2];
#define NJ 32
static vec sj[NJ]; static pt SJ[NJ];
typedef struct { u64 x, y; int used; int type, u; vec v; } ent;
#define TBITS 20
static ent *tab; static u64 *usedlist; static u64 nused;
typedef struct { pt R; int type, u; vec v; int id; u64 len; u64 hx[8], hy[8]; int hu[8]; vec hv[8]; int nh; } walker;
static i64 e0[2], Bn[2], Kn[2]; static pt *TA[2], *TB[2];
static void build_tables(i64 tau[2]) {
    for (int d = 0; d < D; d++) {
        i64 S = 2 * tau[d]; if (S < 2) S = 2;
        Bn[d] = (i64)ceil(sqrt((double)S)); Kn[d] = (S + Bn[d] - 1) / Bn[d]; e0[d] = -tau[d];
        TA[d] = malloc(sizeof(pt) * Kn[d]); TB[d] = malloc(sizeof(pt) * Bn[d]);
        pt base = pmuls(e0[d], G[d]), step = pmul((u64)Bn[d], G[d]);
        TA[d][0] = base; for (i64 i = 1; i < Kn[d]; i++) TA[d][i] = padd0(TA[d][i - 1], step);
        pt cur = {0, 0, 1}; for (i64 j = 0; j < Bn[d]; j++) { TB[d][j] = cur; cur = padd0(cur, G[d]); }
    }
}
static void free_tables(void) { for (int d = 0; d < D; d++) { free(TA[d]); free(TB[d]); } }
static inline int better(u64 x1, u64 y1, u64 x2, u64 y2) { return x1 < x2 || (x1 == x2 && y1 < y2); }
// canonical representative in the class under the unit group; updates unit exponent (wild) and exponent vector
static void canon(walker *w) {
    u64 x = w->R.x, y = w->R.y, bx = x, by = y; int bm = 0;
    u64 cx = x, cy = y;
    if (NU == 2) { u64 ny = y ? PP - y : 0; if (better(x, ny, bx, by)) { by = ny; bm = 3; } }
    else {
        u64 om2 = mm(OM, OM); (void)om2;
        for (int m = 1; m < 6; m++) {          // zeta * (x,y) = (om x, -y)
            cx = mm(cx, OM); cy = cy ? PP - cy : 0;
            if (better(cx, cy, bx, by)) { bx = cx; by = cy; bm = m; }
        }
    }
    if (bm) { w->R.x = bx; w->R.y = by; w->v = zpow(w->v, bm); if (w->type) w->u = (w->u + bm) % 6; }
}
static void start_walker(walker *w) {
    i64 i1 = rnd() % Kn[0], j1 = rnd() % Bn[0];
    pt R = padd(TA[0][i1], TB[0][j1]); vec v = {e0[0] + i1 * Bn[0] + j1, 0};
    if (D == 2) {
        i64 i2 = rnd() % Kn[1], j2 = rnd() % Bn[1];
        pt R2 = padd(TA[1][i2], TB[1][j2]); R = padd(R, R2); v.b = e0[1] + i2 * Bn[1] + j2;
    }
    if (w->type) R = padd(Qp, R);
    w->R = R; w->v = v; w->u = 0; w->len = 0; w->nh = 0;
    canon(w);
}
static void cyc_free(void) {}
int main(int argc, char **argv) {
    if (argc < 20) { fprintf(stderr, "args\n"); return 2; }
    PP = strtoull(argv[1], 0, 10); BB = strtoull(argv[2], 0, 10); RR = strtoull(argv[3], 0, 10);
    P0.x = strtoull(argv[4], 0, 10); P0.y = strtoull(argv[5], 0, 10); P0.inf = 0;
    OM = strtoull(argv[6], 0, 10); LAM = strtoull(argv[7], 0, 10);
    int pattern = atoi(argv[8]), L = atoi(argv[9]), ns = atoi(argv[10]); u64 seed = strtoull(argv[11], 0, 10);
    double mr = atof(argv[12]); int dpb = atoi(argv[13]), nwalk = atoi(argv[14]);
    double ft = atof(argv[15]), fw = atof(argv[16]); int escape = atoi(argv[17]);
    double lenf = atof(argv[18]); int gamma_mode = atoi(argv[19]);
    D = pattern == 0 ? 1 : 2; NU = (pattern == 0 || pattern == 3 || pattern == 4) ? 2 : 6;
    G[0] = P0; G[1] = phi(P0);
    { pt chk = pmul(LAM, P0); if (chk.inf || chk.x != G[1].x || chk.y != G[1].y) { fprintf(stderr, "lambda/omega mismatch\n"); return 3; } }
    { vec u1 = {1, 0}; for (int m = 0; m < 6; m++) { evz[m] = ev(zpow(u1, m)); } }
    // reduced basis in Eisenstein norm
    i128 a1 = RR, b1 = 0, a2 = -(i128)LAM, b2 = 1;
#define NRM(a,b) ((a)*(a)-(a)*(b)+(b)*(b))
#define IP2(a,b,c,d) (2*(a)*(c)-(a)*(d)-(c)*(b)+2*(b)*(d))
    for (;;) {
        if (NRM(a1, b1) > NRM(a2, b2)) { i128 t = a1; a1 = a2; a2 = t; t = b1; b1 = b2; b2 = t; }
        i128 ip = IP2(a1, b1, a2, b2), nn = 2 * NRM(a1, b1);   // <v1,v2>/N(v1) = ip/nn *... (ip = 2<,>, nn = 2N)
        i128 mu = ip >= 0 ? (ip + nn / 2) / nn : -((-ip + nn / 2) / nn);
        if (mu == 0) break;
        a2 -= mu * a1; b2 -= mu * b1;
        if (NRM(a2, b2) >= NRM(a1, b1)) break;
    }
    // ensure v2 reduced vs v1 and v1 shortest
    if (NRM(a1, b1) > NRM(a2, b2)) { i128 t = a1; a1 = a2; a2 = t; t = b1; b1 = b2; b2 = t; }
    i128 Dt = a1 * b2 - a2 * b1; if (Dt < 0) { a2 = -a2; b2 = -b2; Dt = -Dt; }   // Dt = +-r
    i64 H1 = (i64)((llabs((long long)a1) + llabs((long long)a2) + 1) / 2), H2 = (i64)((llabs((long long)b1) + llabs((long long)b2) + 1) / 2);
    double sw;
    tab = calloc((size_t)1 << TBITS, sizeof(ent)); usedlist = malloc(sizeof(u64) << TBITS);
    for (int s = 0; s < ns; s++) {
        rs = seed * 1000003ULL + (u64)s * 7919ULL + 17;
        for (int i = 0; i < 10; i++) rnd();
        u64 n = rnd() % RR;
        // canonical GLV pair
        i128 Dd = a1 * b2 - a2 * b1;            // = r after sign normalisation
        // (n,0) = x v1 + y v2 : x = n b2 / D, y = -n b1 / D
        i128 numx = (i128)n * b2, numy = -(i128)n * b1;
        i128 X = fdiv(2 * numx + Dd, 2 * Dd), Y = fdiv(2 * numy + Dd, 2 * Dd);
        i64 k[2]; k[0] = (i64)((i128)n - X * a1 - Y * a2); k[1] = (i64)(-X * b1 - Y * b2);
        { vec kv = {k[0], k[1]}; if (ev(kv) != n) { fprintf(stderr, "bad GLV decomposition\n"); return 4; } }
        i64 lo[2] = {0, 0}, wd[2] = {1, 1}; int Lb[2] = {0, 0};
        if (pattern == 0) {
            i128 W0 = ((i128)RR + ((i128)1 << L) - 1) >> L; wd[0] = (i64)W0 + 1;
            i128 idx = ((i128)n << L) / (i128)RR; lo[0] = (i64)(((i128)idx * RR) >> L);
            if ((i128)n < lo[0] || (i128)n >= lo[0] + wd[0]) { fprintf(stderr, "box1d\n"); return 5; }
        } else {
            if (pattern == 1 || pattern == 3) { Lb[0] = L / 2; Lb[1] = L - L / 2; } else { Lb[0] = L; Lb[1] = 0; }
            i64 Hd[2] = {H1, H2};
            for (int d = 0; d < 2; d++) {
                i128 R_ = 2 * Hd[d] + 1;
                i128 idx = ((i128)(k[d] + Hd[d]) << Lb[d]) / R_;
                lo[d] = -Hd[d] + (i64)((idx * R_) >> Lb[d]);
                wd[d] = (i64)((R_ + ((i128)1 << Lb[d]) - 1) >> Lb[d]) + 1;
                if (k[d] < lo[d] || k[d] >= lo[d] + wd[d]) { fprintf(stderr, "box2d %d\n", d); return 5; }
            }
        }
        double Wrem = (double)wd[0] * (D == 2 ? (double)wd[1] : 1.0); sw = sqrt(Wrem);
        i64 c[2] = {lo[0] + wd[0] / 2, D == 2 ? lo[1] + wd[1] / 2 : 0};
        // target
        Q0 = pmul(n, P0);
        { pt cc = D == 1 ? pmuls(c[0], P0) : padd0(pmuls(c[0], P0), pmuls(c[1], G[1])); Qp = padd0(Q0, pneg(cc)); }
        if (Qp.inf) { s--; continue; }
        // jumps
        i64 mj[2];
        for (int d = 0; d < D; d++) {
            double base = gamma_mode == 0 ? (double)wd[d] / pow(Wrem, 1.0 / (2.0 * D)) : sw;
            mj[d] = (i64)(mr * base); if (mj[d] < 1) mj[d] = 1;
        }
        for (int i = 0; i < NJ; i++) {
            if (D == 1) { sj[i].a = 1 + (i64)(rnd() % (u64)(2 * mj[0])); sj[i].b = 0; }
            else do { sj[i].a = (i64)(rnd() % (u64)(2 * mj[0] + 1)) - mj[0]; sj[i].b = (i64)(rnd() % (u64)(2 * mj[1] + 1)) - mj[1]; } while (sj[i].a == 0 && sj[i].b == 0);
            SJ[i] = padd0(pmuls(sj[i].a, G[0]), pmuls(sj[i].b, G[1]));
        }
        int dpbits = dpb > 0 ? dpb : (int)floor(0.14 * log2(Wrem) + 0.5); if (dpbits < 2) dpbits = 2; if (dpbits > 10) dpbits = 10;
        u64 mask = (1ULL << dpbits) - 1;
        i64 tau[2], del[2];
        for (int d = 0; d < D; d++) { tau[d] = (i64)ceil(ft * wd[d] / 2.0); del[d] = (i64)ceil(fw * wd[d] / 2.0); if (tau[d] < 1) tau[d] = 1; if (del[d] < 1) del[d] = 1; }
        // tame table over tau, wild offsets over del: use one table of extent max(tau,del) -> keep it simple: tame and wild share extents tau (fw ignored unless gamma separate)
        (void)del;
        build_tables(tau);
        nadds = 0; nused = 0;
        walker wk[256]; int nw = nwalk;
        for (int i = 0; i < nw; i++) { wk[i].id = i; wk[i].type = i & 1; start_walker(&wk[i]); }
        u64 limit = (u64)(80.0 * sw) + 20000;
        u64 maxlen = (u64)(lenf * (double)(1ULL << dpbits));
        u64 dps = 0, useless = 0, restarts = 0, escapes = 0, fruit = 0;
        int found = 0, fail = 0; u64 nfound = 0;
        while (!found) {
            for (int i = 0; i < nw && !found; i++) {
                walker *w = &wk[i];
                if (nadds > limit) { fail = 1; found = 1; break; }
                int jn = -1; pt Rn;
                if (escape) {
                    for (int q = 7; q > 0; q--) { w->hx[q] = w->hx[q - 1]; w->hy[q] = w->hy[q - 1]; w->hu[q] = w->hu[q - 1]; w->hv[q] = w->hv[q - 1]; }
                    w->hx[0] = w->R.x; w->hy[0] = w->R.y; w->hu[0] = w->u; w->hv[0] = w->v; if (w->nh < 8) w->nh++;
                    int hit = 0;
                    for (int q = 1; q < w->nh; q++) if (w->hx[q] == w->R.x && w->hy[q] == w->R.y) { hit = q; break; }
                    if (hit) {
                        int bi = 0; for (int q = 1; q < hit; q++) if (w->hx[q] < w->hx[bi]) bi = q;
                        w->R.x = w->hx[bi]; w->R.y = w->hy[bi]; w->u = w->hu[bi]; w->v = w->hv[bi];
                        jn = (int)(((w->R.x * 0x9E3779B97F4A7C15ULL) >> 59) + 1) & (NJ - 1);
                        escapes++; w->nh = 0;
                    }
                }
                if (jn < 0) jn = (int)((w->R.x * 0x9E3779B97F4A7C15ULL) >> 59);
                if (w->R.x == SJ[jn].x) { restarts++; start_walker(w); continue; }
                Rn = padd(w->R, SJ[jn]);
                w->v.a += sj[jn].a; w->v.b += sj[jn].b; w->R = Rn; w->len++;
                canon(w);
                if ((((w->R.x * 0xD6E8FEB86659FD93ULL) >> 20) & mask) == 0) {
                    dps++;
                    u64 h = (w->R.x * 0x9E3779B97F4A7C15ULL) >> (64 - TBITS);
                    for (;;) {
                        ent *e = &tab[h];
                        if (!e->used) { e->used = 1; e->x = w->R.x; e->y = w->R.y; e->type = w->type; e->u = w->u; e->v = w->v; usedlist[nused++] = h; break; }
                        if (e->x == w->R.x && e->y == w->R.y) {
                            u64 al1 = e->type ? evz[e->u] : 0, al2 = w->type ? evz[w->u] : 0;
                            u64 be1 = ev(e->v), be2 = ev(w->v);
                            if (al1 != al2) {
                                u64 num = (be2 + RR - be1) % RR, den = (al1 + RR - al2) % RR;
                                u64 sc = (u64)((u128)num * invm(den, RR) % RR);
                                u64 nn = rmod((i128)ev((vec){c[0], D == 2 ? c[1] : 0}) + sc);
                                pt Z = pmul(nn, P0);
                                if (!Z.inf && Z.x == Q0.x && Z.y == Q0.y) { found = 1; nfound = nn; break; }
                                fruit++;
                            }
                            useless++;
                            break;
                        }
                        h = (h + 1) & ((1ULL << TBITS) - 1);
                    }
                    if (found) break;
                    restarts++; start_walker(w);
                } else if (w->len > maxlen) { restarts++; start_walker(w); }
            }
        }
        printf("{\"pat\":%d,\"L\":%d,\"seed\":%llu,\"s\":%d,\"n\":%llu,\"k1\":%lld,\"k2\":%lld,\"lo1\":%lld,\"w1\":%lld,\"lo2\":%lld,\"w2\":%lld,\"W\":%.0f,\"found\":%llu,\"ok\":%d,\"ops\":%llu,\"dps\":%llu,\"stored\":%llu,\"useless\":%llu,\"restarts\":%llu,\"escapes\":%llu,\"fruit\":%llu,\"dpb\":%d}\n",
               pattern, L, (unsigned long long)seed, s, (unsigned long long)n, (long long)(D == 2 ? k[0] : (i64)n), (long long)(D == 2 ? k[1] : 0), (long long)lo[0], (long long)wd[0], (long long)(D == 2 ? lo[1] : 0), (long long)(D == 2 ? wd[1] : 1), Wrem,
               (unsigned long long)nfound, (!fail && nfound == n) ? 1 : 0, (unsigned long long)nadds, (unsigned long long)dps, (unsigned long long)nused, (unsigned long long)useless, (unsigned long long)restarts, (unsigned long long)escapes, (unsigned long long)fruit, dpbits);
        fflush(stdout);
        for (u64 i = 0; i < nused; i++) tab[usedlist[i]].used = 0;
        free_tables();
    }
    (void)BB; (void)cyc_free;
    return 0;
}
