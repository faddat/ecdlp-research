// Interval ECDLP kangaroo benchmark: variants 0 = Pollard lambda (1 tame + 1 wild),
// 1 = four kangaroos (2 tame + 2 wild, wild at Q' and -Q'), 2 = negation-class walk (Galbraith-Ruprai style, many walkers, cycle escape).
// Usage: kang var p a b r Px Py Wlog2 mratio dpb seed nsolves A_frac tameHalf wildHalf nwalk
// Interval: n in [0,W), centred n' = n - W/2 in [-W/2,W/2), Q' = Q - (W/2)P. Cost unit = one point addition (start points included).
// Prints one JSON line per solve.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128; typedef __int128 i128;
static u64 PP, CA, CB, RR;
static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % PP); }
static inline u64 ad(u64 a, u64 b) { u64 c = a + b; return c >= PP ? c - PP : c; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + (PP - b); }
static u64 inv(u64 a) { // extended Euclid, a != 0
    i128 t = 0, nt = 1; i128 r = PP, nr = a;
    while (nr) { i128 q = r / nr; i128 tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; }
    if (t < 0) t += PP; return (u64)t;
}
typedef struct { u64 x, y; int inf; } pt;
static u64 nadds = 0;
static pt padd0(pt A, pt B) {
    if (A.inf) return B; if (B.inf) return A;
    u64 l;
    if (A.x == B.x) {
        if (ad(A.y, B.y) == 0) { pt o = {0, 0, 1}; return o; }
        l = mm(ad(mm(3, mm(A.x, A.x)), CA), inv(ad(A.y, A.y)));
    } else l = mm(sb(B.y, A.y), inv(sb(B.x, A.x)));
    u64 x3 = sb(sb(mm(l, l), A.x), B.x);
    pt R = {x3, sb(mm(l, sb(A.x, x3)), A.y), 0}; return R;
}
static inline pt padd(pt A, pt B) { nadds++; return padd0(A, B); }
static pt pneg(pt A) { if (!A.inf) A.y = A.y ? PP - A.y : 0; return A; }
static pt pmul(u64 k, pt P) { pt R = {0, 0, 1}; while (k) { if (k & 1) R = padd0(R, P); P = padd0(P, P); k >>= 1; } return R; }
static pt pmuls(i64 k, pt P) { return k >= 0 ? pmul((u64)k, P) : pneg(pmul((u64)(-k), P)); }
static u64 rs;
static u64 rnd(void) { u64 z = (rs += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
static pt P0, Q0;
#define NJ 32
static i64 sj[NJ]; static pt SJ[NJ];
static i64 W, Wh;
typedef struct { u64 x, y; i64 a, b; int id; int used; } ent;
#define TBITS 19
static ent *tab;
typedef struct { pt R; int al; i64 be; int id; int type; u64 len; u64 hx[8], hy[8]; i64 ha[8], hb[8]; int nh; } walker;
// start tables
static pt *TA, *TB; static i64 Kn, Bn;
static i64 e0;
static pt Qp;
static void build_tables(i64 half) { // tame/wild start offset e = e0 + i*Bn + j  uniform over [-half, half)
    i64 S = 2 * half; Bn = (i64)ceil(sqrt((double)S)); if (Bn < 1) Bn = 1; Kn = (S + Bn - 1) / Bn; e0 = -half;
    TA = malloc(sizeof(pt) * Kn); TB = malloc(sizeof(pt) * Bn);
    pt base = pmuls(e0, P0), step = pmul((u64)Bn, P0);
    u64 save = nadds; TA[0] = base; for (i64 i = 1; i < Kn; i++) TA[i] = padd0(TA[i - 1], step);
    TB[0].inf = 1; pt cur = {0, 0, 1}; for (i64 j = 0; j < Bn; j++) { TB[j] = cur; cur = padd0(cur, P0); }
    nadds = save;
}
static int tablesz_ok;
static void start_walker(walker *w, i64 half_unused) {
    (void)half_unused;
    i64 i = rnd() % Kn, j = rnd() % Bn; i64 e = e0 + i * Bn + j;
    pt R = padd(TA[i], TB[j]);   // 1 add (TB[0] is infinity -> padd0 returns TA[i])
    if (w->type == 0) { w->R = R; w->al = 0; w->be = e; }
    else { w->R = padd(Qp, R); w->al = 1; w->be = e; }
    w->len = 0; w->nh = 0;
}
int main(int argc, char **argv) {
    if (argc < 18) { fprintf(stderr, "args\n"); return 2; }
    int var = atoi(argv[1]);
    PP = strtoull(argv[2], 0, 10); CA = strtoull(argv[3], 0, 10); CB = strtoull(argv[4], 0, 10); RR = strtoull(argv[5], 0, 10);
    P0.x = strtoull(argv[6], 0, 10); P0.y = strtoull(argv[7], 0, 10); P0.inf = 0;
    int wl = atoi(argv[8]); W = (i64)1 << wl; Wh = W / 2;
    double mratio = atof(argv[9]); int dpb = atoi(argv[10]); u64 seed = strtoull(argv[11], 0, 10); int ns = atoi(argv[12]);
    double Afrac = atof(argv[13]), tameHalfF = atof(argv[14]), wildHalfF = atof(argv[15]); int nwalk = atoi(argv[16]);
    int escape = atoi(argv[17]);
    double sw = sqrt((double)W);
    u64 mask = (1ULL << dpb) - 1;
    tab = malloc(sizeof(ent) << TBITS);
    u64 limit = (u64)(80.0 * sw);
    i64 m = (i64)(mratio * sw); if (m < 1) m = 1;
    for (int s = 0; s < ns; s++) {
        rs = seed * 1000003ULL + (u64)s * 7919ULL + 17;
        for (int i = 0; i < 10; i++) rnd();
        i64 n = (i64)(rnd() % (u64)W);
        Q0 = pmul((u64)n, P0);
        // centred target: Qp = Q - Wh*P, n' = n - Wh
        Qp = padd0(Q0, pneg(pmul((u64)Wh, P0)));
        if (Qp.inf) { s--; continue; }
        for (int i = 0; i < NJ; i++) { sj[i] = 1 + (i64)(rnd() % (u64)(2 * m)); SJ[i] = pmul((u64)sj[i], P0); }
        memset(tab, 0, sizeof(ent) << TBITS);
        nadds = 0;
        int nw; walker wk[256];
        if (var == 0) {
            nw = 2;
            wk[0].R = pmul(1, P0); wk[0].al = 0; wk[0].be = 1; wk[0].id = 0; wk[0].type = 0;
            wk[1].R = Qp; wk[1].al = 1; wk[1].be = 0; wk[1].id = 1; wk[1].type = 1;
        } else if (var == 1) {
            nw = 4; i64 A = (i64)(Afrac * (double)W); if (A < 1) A = 1;
            wk[0].R = pmul((u64)A, P0); wk[0].al = 0; wk[0].be = A; wk[0].id = 0; wk[0].type = 0;
            wk[1].R = pneg(pmul((u64)A, P0)); wk[1].al = 0; wk[1].be = -A; wk[1].id = 1; wk[1].type = 0;
            wk[2].R = Qp; wk[2].al = 1; wk[2].be = 0; wk[2].id = 2; wk[2].type = 1;
            wk[3].R = pneg(Qp); wk[3].al = -1; wk[3].be = 0; wk[3].id = 3; wk[3].type = 1;
        } else {
            nw = nwalk; // half tame, half wild
            // table for tame and wild: use one table over [-tameHalf,tameHalf) for tame; for wild shifted offsets use separate: simply use same table with wildHalf param (offset interval)
            i64 half = (i64)(tameHalfF * (double)W); build_tables(half);
            for (int i = 0; i < nw; i++) { wk[i].id = i; wk[i].type = i & 1; start_walker(&wk[i], 0); }
        }
        for (int i = 0; i < nw; i++) { wk[i].len = 0; wk[i].nh = 0; }
        u64 dps = 0, useful = 0, useless = 0, restarts = 0, escapes = 0, tt = 0, ww = 0, tw = 0;
        int found = 0; i64 nfound = 0; int fail = 0;
        u64 maxlen = 40ULL << dpb;
        while (!found) {
            for (int i = 0; i < nw && !found; i++) {
                walker *w = &wk[i];
                if (nadds > limit) { fail = 1; found = 1; break; }
                u64 x = w->R.x, y = w->R.y;
                pt Rn; int jn;
                if (var == 2) {
                    // history & cycle escape
                    for (int q = 7; q > 0; q--) { w->hx[q] = w->hx[q - 1]; w->hy[q] = w->hy[q - 1]; w->ha[q] = w->ha[q - 1]; w->hb[q] = w->hb[q - 1]; }
                    w->hx[0] = x; w->hy[0] = y; w->ha[0] = w->al; w->hb[0] = w->be; if (w->nh < 8) w->nh++;
                    int hit = 0;
                    if (escape) for (int L = 2; L <= 6; L += 2) if (w->nh > L && w->hx[L] == x && w->hy[L] == y) { hit = L; break; }
                    if (hit) { // pick min-x in the cycle and jump with a different jump
                        int bi = 0; for (int q = 1; q < hit; q++) if (w->hx[q] < w->hx[bi]) bi = q;
                        pt Rc = {w->hx[bi], w->hy[bi], 0}; int ac = (int)w->ha[bi]; i64 bc = w->hb[bi];
                        int jc = (int)(((Rc.x * 0x9E3779B97F4A7C15ULL) >> 59) + 1) & (NJ - 1);
                        Rn = padd(Rc, SJ[jc]); w->al = ac; w->be = bc + sj[jc]; escapes++; w->nh = 0;
                        if (Rn.inf) { restarts++; start_walker(w, 0); continue; }
                        if (Rn.y > (PP - 1) / 2) { Rn.y = PP - Rn.y; w->al = -w->al; w->be = -w->be; }
                        w->R = Rn; w->len++; goto after_step;
                    }
                }
                jn = (int)((x * 0x9E3779B97F4A7C15ULL) >> 59);
                if (w->R.x == SJ[jn].x) { restarts++; if (var == 2) start_walker(w, 0); else { fail = 1; found = 1; } continue; }
                Rn = padd(w->R, SJ[jn]);
                w->be += sj[jn];
                if (var == 2 && Rn.y > (PP - 1) / 2) { Rn.y = PP - Rn.y; w->al = -w->al; w->be = -w->be; }
                w->R = Rn; w->len++;
            after_step:;
                if ((((w->R.x * 0xD6E8FEB86659FD93ULL) >> 20) & mask) == 0) {
                    dps++;
                    u64 h = (w->R.x * 0x9E3779B97F4A7C15ULL) >> (64 - TBITS);
                    for (;;) {
                        ent *e = &tab[h];
                        if (!e->used) { e->used = 1; e->x = w->R.x; e->y = w->R.y; e->a = w->al; e->b = w->be; e->id = w->id; break; }
                        if (e->x == w->R.x && e->y == w->R.y) {
                            int ida = e->id, idb = w->id; int ta = (var == 2) ? (ida & 1) : (var == 0 ? ida : (ida >> 1)), tb = (var == 2) ? (idb & 1) : (var == 0 ? idb : (idb >> 1));
                            if (e->a != w->al) {
                                // alpha1*n + beta1 = alpha2*n + beta2
                                i64 da = e->a - w->al, db = w->be - e->b;
                                if (db % da == 0) {
                                    i64 npr = db / da; i64 nn = npr + Wh;
                                    if (nn >= 0 && nn < W) { pt Z = pmul((u64)nn, P0); if (!Z.inf && Z.x == Q0.x && Z.y == Q0.y) { found = 1; nfound = nn; useful++; break; } }
                                }
                                useless++;
                            } else { useless++; if (ta == 0 && tb == 0) tt++; else if (ta == 1 && tb == 1) ww++; else tw++; }
                            break;
                        }
                        h = (h + 1) & ((1ULL << TBITS) - 1);
                    }
                    if (found) break;
                    if (var == 2) { restarts++; start_walker(w, 0); }
                } else if (var == 2 && w->len > maxlen) { restarts++; start_walker(w, 0); }
            }
        }
        printf("{\"var\":%d,\"wl\":%d,\"seed\":%llu,\"s\":%d,\"n\":%lld,\"found\":%lld,\"ok\":%d,\"ops\":%llu,\"dps\":%llu,\"useless\":%llu,\"tt\":%llu,\"ww\":%llu,\"restarts\":%llu,\"escapes\":%llu}\n",
               var, wl, (unsigned long long)seed, s, (long long)n, (long long)nfound, (!fail && nfound == n) ? 1 : 0, (unsigned long long)nadds, (unsigned long long)dps, (unsigned long long)useless, (unsigned long long)tt, (unsigned long long)ww, (unsigned long long)restarts, (unsigned long long)escapes);
        fflush(stdout);
        if (var == 2) { free(TA); free(TB); }
    }
    return 0;
}
