/* T-1821 engine: G6 class walk on j=0 curves, fresh-entry lag-2 window law.
 * Adapted (from scratch) from the T-1618 G6 class-walk engine with:
 *  - escape modes: 0 = random-different jump on cycle detect, 1 = index+1
 *  - cycle detection window: shortest lag in 2..12 on canonical x
 *  - per lag-2 event: distance (in walk steps) to the previous escape on the
 *    same walker, histogrammed in 1..40 (bucket 0 = no previous escape yet)
 *  - escapes counted for every detection lag 2..12
 * usage: engine1821 p b r Px Py beta lam trials seed dpbits J escmode
 * Output: one JSON object per instance (paired across arms by seed/trial).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64;
typedef unsigned __int128 u128;
typedef long long i64;

static u64 p, r, betam, lam1, lam2;

static inline u64 ad(u64 x, u64 y) { u64 z = x + y; return z >= p ? z - p : z; }
static inline u64 sb(u64 x, u64 y) { return x >= y ? x - y : x + p - y; }
static inline u64 mm(u64 x, u64 y) { return (u64)((u128)x * y % p); }
static inline u64 mr(u64 x, u64 y) { return (u64)((u128)x * y % r); }

static u64 inv64(u64 a) {
    i64 t = 0, nt = 1, rr = (i64)p, nr = (i64)(a % p), tmp, q;
    while (nr) { q = rr / nr; tmp = t - q * nt; t = nt; nt = tmp;
                 tmp = rr - q * nr; rr = nr; nr = tmp; }
    if (t < 0) t += (i64)p;
    return (u64)t;
}
static u64 invr(u64 a) {
    i64 t = 0, nt = 1, rr = (i64)r, nr = (i64)(a % r), tmp, q;
    while (nr) { q = rr / nr; tmp = t - q * nt; t = nt; nt = tmp;
                 tmp = rr - q * nr; rr = nr; nr = tmp; }
    if (t < 0) t += (i64)r;
    return (u64)t;
}

typedef struct { u64 x, y; int inf; } pt;
static const pt PINF = {0, 0, 1};

static pt padd(pt A, pt C) {
    if (A.inf) return C;
    if (C.inf) return A;
    pt R;
    if (A.x == C.x) {
        if (ad(A.y, C.y) == 0) { return PINF; }
        u64 x2 = mm(A.x, A.x);
        u64 l = mm(ad(ad(x2, x2), x2), inv64(ad(A.y, A.y)));
        R.x = sb(sb(mm(l, l), A.x), C.x);
        R.y = sb(mm(l, sb(A.x, R.x)), A.y);
        R.inf = 0;
        return R;
    }
    u64 l = mm(sb(C.y, A.y), inv64(sb(C.x, A.x)));
    R.x = sb(sb(mm(l, l), A.x), C.x);
    R.y = sb(mm(l, sb(A.x, R.x)), A.y);
    R.inf = 0;
    return R;
}
static pt pmul(u64 k, pt P) {
    pt R = PINF;
    while (k) {
        if (k & 1) R = padd(R, P);
        P = padd(P, P);
        k >>= 1;
    }
    return R;
}

static void canonpt(u64 *x, u64 *y, u64 *a, u64 *b) {
    u64 x1 = mm(*x, betam), x2 = mm(x1, betam);
    u64 bx = *x; int i = 0;
    if (x1 < bx) { bx = x1; i = 1; }
    if (x2 < bx) { bx = x2; i = 2; }
    u64 u = (i == 0) ? 1 : (i == 1 ? lam1 : lam2);
    u64 ny = *y ? p - *y : 0;
    int f = 0;
    if (ny < *y) { *y = ny; f = 1; }
    if (f) u = (r - u) % r;
    *x = bx;
    *a = mr(*a, u);
    *b = mr(*b, u);
}

static u64 sm_s;
static u64 splitmix(void) {
    u64 z = (sm_s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static u64 mix64(u64 x) {
    x ^= x >> 33; x *= 0xFF51AFD7ED558D5DULL; x ^= x >> 33;
    x *= 0xC4CEB9FE1A85EC53ULL; x ^= x >> 33;
    return x ^ (x >> 33);
}

#define WALK 16      /* per-walker window for distances and lag detection */
#define MAXLAG 12
#define DH 41        /* distance histogram: 0 = no prior escape, 1..40, cap */

typedef struct { u64 x, y, a, b; } ent;


/* ---- T-1907 probe extension (additive; main solve loop untouched, private RNG only) ----
   Single-walker replica of the escmode-1 walk used to measure, cheaply, whether
   the instance's jump table (and target) carries an early signature of the
   index+1 escape degradation: detection counts by lag in successive windows. */
static void probe_run(int NJ, u64 r, pt P, pt Q, const u64 *ca, const u64 *cb,
                      const pt *Jp, pt Xw, u64 Aw, u64 Bw, u64 nsteps,
                      u64 *o_steps, u64 *o_esc, u64 *o_l2, u64 *o_l4,
                      u64 *e1, u64 *e2, u64 *e3) {
    u64 hist[MAXLAG]; int hlen = 0;
    int forced = -1;
    u64 steps = 0, esc = 0, l2 = 0, l4 = 0;
    u64 w1 = nsteps / 4, w2 = nsteps / 2, w3 = (nsteps * 3) / 4;
    while (steps < nsteps) {
        if (steps == w1) *e1 = esc;
        if (steps == w2) *e2 = esc;
        if (steps == w3) *e3 = esc;
        int j = forced >= 0 ? forced : (int)(mix64(Xw.x) % NJ);
        forced = -1;
        u64 dx = sb(Jp[j].x, Xw.x);
        if (Xw.inf || dx == 0) {
            u64 na = 1 + mix64(Xw.x ^ 0xA5A5A5A5ULL) % (u64)(r - 1);
            u64 nb = 1 + mix64(Xw.x ^ 0x5A5A5A5AULL) % (u64)(r - 1);
            pt R = padd(pmul(na, P), pmul(nb, Q));
            if (!R.inf) canonpt(&R.x, &R.y, &na, &nb);
            Xw = R; Aw = na; Bw = nb; hlen = 0;
            steps++; continue;
        }
        u64 l = mm(sb(Jp[j].y, Xw.y), inv64(dx));
        u64 x3 = sb(sb(mm(l, l), Xw.x), Jp[j].x);
        u64 y3 = sb(mm(l, sb(Xw.x, x3)), Xw.y);
        u64 na = (Aw + ca[j]) % r, nb = (Bw + cb[j]) % r;
        canonpt(&x3, &y3, &na, &nb);
        for (int q = MAXLAG - 1; q >= 1; q--) hist[q] = hist[q - 1];
        if (hlen < MAXLAG) hlen++;
        hist[0] = Xw.x;
        Xw.x = x3; Xw.y = y3; Xw.inf = 0; Aw = na; Bw = nb;
        steps++;
        int k = 0;
        for (int kk = 2; kk <= MAXLAG; kk++)
            if (kk <= hlen && hist[kk - 1] == x3) { k = kk; break; }
        if (k) {
            esc++;
            if (k == 2) l2++;
            if (k == 4) l4++;
            forced = (int)((j + 1) % NJ);
            hlen = 0;
        }
    }
    *o_steps = steps; *o_esc = esc; *o_l2 = l2; *o_l4 = l4;
}

int main(int argc, char **argv) {
    if (argc < 13) { fprintf(stderr, "usage: p b r Px Py beta lam trials seed dpbits J escmode\n"); return 1; }
    p = strtoull(argv[1], 0, 10);
    u64 bcur = strtoull(argv[2], 0, 10);
    r = strtoull(argv[3], 0, 10);
    u64 Px = strtoull(argv[4], 0, 10), Py = strtoull(argv[5], 0, 10);
    u64 beta = strtoull(argv[6], 0, 10), lam = strtoull(argv[7], 0, 10);
    int trials = atoi(argv[8]);
    u64 seed = strtoull(argv[9], 0, 10);
    int dpbits = atoi(argv[10]);
    u64 NJ = strtoull(argv[11], 0, 10);
    int escmode = atoi(argv[12]);
    u64 probe_steps = (argc >= 15) ? strtoull(argv[14], 0, 10) : 65536ULL;
    (void)bcur;
    if (NJ > WALK * 64) { fprintf(stderr, "J too large\n"); return 1; }
    betam = beta;
    lam1 = lam % r; lam2 = mr(lam1, lam1);
    const int W = 16;
    u64 dpm = ((u64)1 << dpbits) - 1;
    double sq = sqrt((double)r / 6.0);
    u64 cap = (u64)(30.0 * sq) + 4096;
    u64 maxlen = 8ULL << dpbits;
    u64 tab_cap = 1ULL << 22;

    pt P = {Px, Py, 0}, Q;
    u64 *ca = malloc(NJ * sizeof(u64)), *cb = malloc(NJ * sizeof(u64));
    pt *Jp = malloc(NJ * sizeof(pt));
    pt X[16]; u64 Aa[16], Bs[16], steps[16], cres[16], sincEsc[16];
    u64 hist[16][WALK]; int hn[16]; int ovr[16];
    ent *tab = malloc(tab_cap * sizeof(ent));
    unsigned char *used = malloc(tab_cap);

    for (int t = 0; t < trials; t++) {
        sm_s = (seed ^ (0xD1B54A32D192ED03ULL * (u64)(t + 1))) + 0x9E3779B97F4A7C15ULL;
        u64 n = 1 + splitmix() % (r - 1);
        Q = pmul(n, P);
        for (u64 j = 0; j < NJ; j++) {
            ca[j] = 1 + splitmix() % (r - 1);
            cb[j] = 1 + splitmix() % (r - 1);
            Jp[j] = padd(pmul(ca[j], P), pmul(cb[j], Q));
        }
        u64 rng_s = (seed * 1000003ULL + (u64)t + 1) * 0x9E3779B97F4A7C15ULL + 12345;
        #define XRND() (rng_s ^= rng_s << 13, rng_s ^= rng_s >> 7, rng_s ^= rng_s << 17)
        u64 additions = 0, restarts = 0;
        u64 lag2 = 0, esc = 0, lag3 = 0, lag4 = 0, lag5 = 0, lag6 = 0;
        u64 dh[DH]; memset(dh, 0, sizeof(dh));
        static const int WS[8] = {1,2,3,4,6,8,12,16};
        u64 elig[8]; memset(elig, 0, sizeof(elig));
        u64 solved = 0, nfound = 0, tabsize = 0;
        memset(used, 0, tab_cap);
        for (int i = 0; i < W; i++) {
            Aa[i] = 1 + XRND() % (r - 1); Bs[i] = 1 + XRND() % (r - 1);
            pt R = padd(pmul(Aa[i], P), pmul(Bs[i], Q));
            if (!R.inf) canonpt(&R.x, &R.y, &Aa[i], &Bs[i]);
            X[i] = R; steps[i] = 0; sincEsc[i] = (u64)-1;
            hn[i] = 0; ovr[i] = -1; cres[i] = 0;
        }
        u64 num[16], prefix[17], jsel[16];
        int skip[16];
        /* T-1907 multi-start probe: 8 starts on the instance target, 2 starts on a
           fresh target (same table); 65536 steps each. Predictors: pooled escape
           counts in the first 2^15 steps (l2/l4), last-quarter acceleration,
           entered-probe count. Private RNG only; main loop untouched. */
        u64 pA15_l2 = 0, pA15_l4 = 0, pA15_esc = 0, pAF_l2 = 0, pAF_l4 = 0, pAF_esc = 0;
        u64 pA_enter = 0, pA_maxq = 0;
        u64 pB15_l2 = 0, pB15_l4 = 0, pB15_esc = 0, pBF_l2 = 0, pBF_l4 = 0, pBF_esc = 0;
        u64 pB_enter = 0, pB_maxq = 0;
        u64 adj_eq = 0;
        if (probe_steps) {
            const u64 NSTEP = 65536, Q1 = NSTEP / 4, Q3 = NSTEP - NSTEP / 4, H = NSTEP / 2;
            u64 pr_s = mix64(seed ^ 0x19071907ULL * (u64)(t + 1)) | 1;
            #define PRND() (pr_s ^= pr_s << 13, pr_s ^= pr_s >> 7, pr_s ^= pr_s << 17)
            for (int s = 0; s < 8; s++) {
                u64 A0 = 1 + (PRND() % (r - 1)), B0 = 1 + (PRND() % (r - 1));
                pt X0 = padd(pmul(A0, P), pmul(B0, Q));
                if (!X0.inf) canonpt(&X0.x, &X0.y, &A0, &B0);
                u64 stp, esc, l2, l4, e1, e2, e3;
                probe_run((int)NJ, r, P, Q, (const u64 *)ca, (const u64 *)cb,
                          (const pt *)Jp, X0, A0, B0, NSTEP,
                          &stp, &esc, &l2, &l4, &e1, &e2, &e3);
                pA15_esc += e2; pA15_l2 += 0; (void)e1; (void)e3;
                pAF_esc += esc; pAF_l2 += l2; pAF_l4 += l4;
                u64 lq = esc - e3, fq = e1;
                if (lq >= 24 && lq * 2 > fq * 1) pA_enter++;
                if (lq > pA_maxq) pA_maxq = lq;
            }
            for (int s = 0; s < 2; s++) {
                u64 s2 = mix64(pr_s ^ 0xB17B17ULL), c2 = mix64(s2 ^ 0xC2C2C2ULL);
                pt Q2 = padd(pmul(s2 % (r - 1), P), pmul(c2 % (r - 1), Q));
                u64 A0 = 1 + (PRND() % (r - 1)), B0 = 1 + (PRND() % (r - 1));
                pt X0 = padd(pmul(A0, P), pmul(B0, Q2));
                if (!X0.inf) canonpt(&X0.x, &X0.y, &A0, &B0);
                u64 stp, esc, l2, l4, e1, e2, e3;
                probe_run((int)NJ, r, P, Q2, (const u64 *)ca, (const u64 *)cb,
                          (const pt *)Jp, X0, A0, B0, NSTEP,
                          &stp, &esc, &l2, &l4, &e1, &e2, &e3);
                pB15_esc += e2;
                pBF_esc += esc; pBF_l2 += l2; pBF_l4 += l4;
                u64 lq = esc - e3, fq = e1;
                if (lq >= 24 && lq * 2 > fq * 1) pB_enter++;
                if (lq > pB_maxq) pB_maxq = lq;
            }
            for (u64 jj = 0; jj < NJ; jj++) {
                pt q1 = Jp[jj], q2 = Jp[(jj + 1) % NJ];
                if (!q1.inf && !q2.inf && q1.x == q2.x && q1.y == q2.y) adj_eq++;
            }
        }
        while (!solved && additions < cap) {
            prefix[0] = 1;
            for (int i = 0; i < W; i++) {
                u64 j = ovr[i] >= 0 ? (u64)ovr[i] : (u64)(mix64(X[i].x) % NJ);
                ovr[i] = -1;
                jsel[i] = j;
                skip[i] = 0;
                u64 dx = sb(Jp[j].x, X[i].x);
                if (X[i].inf || dx == 0) {
                    cres[i]++;
                    Aa[i] = 1 + XRND() % (r - 1); Bs[i] = 1 + XRND() % (r - 1);
                    pt R = padd(pmul(Aa[i], P), pmul(Bs[i], Q));
                    if (!R.inf) canonpt(&R.x, &R.y, &Aa[i], &Bs[i]);
                    X[i] = R; steps[i] = 0; hn[i] = 0; sincEsc[i] = (u64)-1;
                    restarts++;
                    skip[i] = 1;
                    num[i] = 1;
                    prefix[i + 1] = prefix[i];
                    additions++;
                    continue;
                }
                num[i] = dx;
                prefix[i + 1] = mm(prefix[i], dx);
                additions++;
            }
            u64 invall = inv64(prefix[W]);
            for (int i = W - 1; i >= 0; i--) {
                if (skip[i]) continue;
                u64 invdx = mm(invall, prefix[i]);
                invall = mm(invall, num[i]);
                u64 j = jsel[i];
                u64 l = mm(sb(Jp[j].y, X[i].y), invdx);
                u64 x3 = sb(sb(mm(l, l), X[i].x), Jp[j].x);
                u64 y3 = sb(mm(l, sb(X[i].x, x3)), X[i].y);
                u64 na = (Aa[i] + ca[j]) % r;
                u64 nb = (Bs[i] + cb[j]) % r;
                canonpt(&x3, &y3, &na, &nb);
                for (int q = WALK - 1; q >= 1; q--) hist[i][q] = hist[i][q - 1];
                if (hn[i] < WALK) hn[i]++;
                hist[i][0] = X[i].x;
                X[i].x = x3; X[i].y = y3; X[i].inf = 0;
                Aa[i] = na; Bs[i] = nb; steps[i]++;
                if (sincEsc[i] != (u64)-1) sincEsc[i]++;
                for (int q = 0; q < 8; q++)
                    if (sincEsc[i] == (u64)-1 || sincEsc[i] > (u64)WS[q]) elig[q]++;
                if ((x3 & dpm) == 0) {
                    u64 h = (u64)(mix64(x3) & (tab_cap - 1));
                    int found = 0;
                    while (used[h]) {
                        if (tab[h].x == x3 && tab[h].y == y3) { found = 1; break; }
                        h = (h + 1) & (tab_cap - 1);
                    }
                    if (found) {
                        u64 da = (tab[h].a + r - na) % r;
                        u64 db = (nb + r - tab[h].b) % r;
                        if (db != 0) {
                            u64 cand = mr(da, invr(db));
                            pt chk = pmul(cand, P);
                            if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
                                solved = 1; nfound = cand; break;
                            }
                        }
                        cres[i]++;
                        Aa[i] = 1 + XRND() % (r - 1); Bs[i] = 1 + XRND() % (r - 1);
                        pt R = padd(pmul(Aa[i], P), pmul(Bs[i], Q));
                        if (!R.inf) canonpt(&R.x, &R.y, &Aa[i], &Bs[i]);
                        X[i] = R; steps[i] = 0; hn[i] = 0; sincEsc[i] = (u64)-1;
                        restarts++;
                        continue;
                    }
                    tab[h].x = x3; tab[h].y = y3; tab[h].a = na; tab[h].b = nb;
                    used[h] = 1; tabsize++;
                    steps[i] = 0; hn[i] = 0;
                } else {
                    int k = 0;
                    for (int kk = 2; kk <= MAXLAG; kk++) {
                        if (kk <= hn[i] && hist[i][kk - 1] == x3) { k = kk; break; }
                    }
                    if (k) {
                        if (k == 2) {
                            lag2++;
                            u64 d = sincEsc[i];
                            dh[d == (u64)-1 ? 0 : (d > 40 ? 40 : d)]++;
                            /* d = steps since previous escape, counting the
                               detecting step: escape at step t, event at t+1
                               gives d = 1 (immediately after the escape). */
                        }
                        else if (k == 3) lag3++;
                        else if (k == 4) lag4++;
                        else if (k == 5) lag5++;
                        else if (k == 6) lag6++;
                        esc++;
                        sincEsc[i] = 0;
                        if (escmode == 0) {
                            u64 j2 = mix64(x3 ^ (rng_s += 0x9E3779B97F4A7C15ULL)) % (NJ - 1);
                            if (j2 >= j) j2++;
                            ovr[i] = (int)j2;
                        } else {
                            ovr[i] = (int)((j + 1) % NJ);
                        }
                        hn[i] = 0; steps[i] = 0;
                    } else if (steps[i] > maxlen) {
                        cres[i]++;
                        Aa[i] = 1 + XRND() % (r - 1); Bs[i] = 1 + XRND() % (r - 1);
                        pt R = padd(pmul(Aa[i], P), pmul(Bs[i], Q));
                        if (!R.inf) canonpt(&R.x, &R.y, &Aa[i], &Bs[i]);
                        X[i] = R; steps[i] = 0; hn[i] = 0; sincEsc[i] = (u64)-1;
                        restarts++;
                    }
                }
            }
        }
        pt chk = pmul(nfound, P);
        int ok = solved && !chk.inf && nfound == n && chk.x == Q.x && chk.y == Q.y;
        printf("{\"i\":%d,\"n\":%llu,\"found\":%llu,\"ok\":%d,\"adds\":%llu,\"restarts\":%llu,"
               "\"lag2\":%llu,\"lag3\":%llu,\"lag4\":%llu,\"lag5\":%llu,\"lag6\":%llu,\"esc\":%llu,"
               "\"elig\":[%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu],\"dh\":[",
               t, n, nfound, ok, additions, restarts, lag2, lag3, lag4, lag5, lag6, esc,
               elig[0],elig[1],elig[2],elig[3],elig[4],elig[5],elig[6],elig[7]);
        for (int q = 0; q < DH; q++) printf("%llu%s", dh[q], q + 1 < DH ? "," : "");
        printf("],\"PROBE\":{\"pA15_esc\":%llu,\"pA15_l2\":%llu,\"pA15_l4\":%llu,\"pAF_esc\":%llu,\"pAF_l2\":%llu,\"pAF_l4\":%llu,\"pA_enter\":%llu,\"pA_maxq\":%llu,\"pB15_esc\":%llu,\"pBF_esc\":%llu,\"pBF_l2\":%llu,\"pBF_l4\":%llu,\"pB_enter\":%llu,\"pB_maxq\":%llu,\"adjEq\":%llu}}\n",
               pA15_esc, pA15_l2, pA15_l4, pAF_esc, pAF_l2, pAF_l4, pA_enter, pA_maxq,
               pB15_esc, pBF_esc, pBF_l2, pBF_l4, pB_enter, pB_maxq, adj_eq);
        fflush(stdout);
    }
    free(ca); free(cb); free(Jp); free(tab); free(used);
    return 0;
}
