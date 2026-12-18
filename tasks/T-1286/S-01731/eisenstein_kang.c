/*
 * eisenstein_kang.c -- Strictly blind real-EC bounded-keyspace kangaroo benchmark
 * on j = 0 CM curves (y^2 = x^3 + b over F_p, p = 1 mod 3, phi(x,y) = (beta*x, y)):
 *
 *   variant 0: 1D G_2 negation-quotient kangaroo on I_W = [-W/2, W/2)
 *   variant 1: 2D plain (non-quotient) kangaroo on Eisenstein ball B_R (|B_R| ~ W)
 *   variant 2: 2D G_6-quotient kangaroo on Eisenstein ball B_R (|B_R| ~ W)
 *
 * Strictly blind: receives ONLY public (p, b, r, Px, Py, Qx, Qy, beta, lam, ...).
 * Secret scalar (or (k1, k2)) is NEVER passed to this program; every recovered
 * candidate is checked against [n]P == Q in affine F_p EC arithmetic before exiting.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
typedef int64_t i64;
typedef unsigned __int128 u128;
typedef __int128 i128;

static u64 PP, CB, RR, BETA, BETA2, LAM, LAM2;
static u64 nadds = 0;

static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % PP); }
static inline u64 ad(u64 a, u64 b) { u64 c = a + b; return c >= PP ? c - PP : c; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + (PP - b); }

static inline u64 invp(u64 a) {
    i128 t = 0, nt = 1, r = (i128)PP, nr = (i128)a;
    while (nr != 0) {
        i128 q = r / nr;
        i128 tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    if (t < 0) t += (i128)PP;
    return (u64)t;
}

typedef struct { u64 x, y; int inf; } pt;

static pt padd0(pt A, pt B) {
    if (A.inf) return B;
    if (B.inf) return A;
    u64 l;
    if (A.x == B.x) {
        if (ad(A.y, B.y) == 0) { pt o = {0, 0, 1}; return o; }
        l = mm(mm(3, mm(A.x, A.x)), invp(ad(A.y, A.y)));
    } else {
        l = mm(sb(B.y, A.y), invp(sb(B.x, A.x)));
    }
    u64 x3 = sb(sb(mm(l, l), A.x), B.x);
    pt R = {x3, sb(mm(l, sb(A.x, x3)), A.y), 0};
    return R;
}
static inline pt padd(pt A, pt B) { nadds++; return padd0(A, B); }
static inline pt pneg(pt A) { if (!A.inf && A.y) A.y = PP - A.y; return A; }
static inline pt pphi(pt A) { if (!A.inf) A.x = mm(A.x, BETA); return A; }

static pt pmul0(u64 k, pt P) {
    pt R = {0, 0, 1};
    while (k) { if (k & 1) R = padd0(R, P); P = padd0(P, P); k >>= 1; }
    return R;
}
static pt pmuls0(i64 k, pt P) {
    return (k >= 0) ? pmul0((u64)k, P) : pneg(pmul0((u64)(-k), P));
}
static pt pmul_count(u64 k, pt P) {
    pt R = {0, 0, 1};
    while (k) { if (k & 1) R = padd(R, P); P = padd(P, P); k >>= 1; }
    return R;
}
static pt pmuls_count(i64 k, pt P) {
    return (k >= 0) ? pmul_count((u64)k, P) : pneg(pmul_count((u64)(-k), P));
}

static inline u64 mix64(u64 z) {
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline u64 next_rng(u64 *s) {
    *s += 0x9E3779B97F4A7C15ULL;
    return mix64(*s);
}

/* Eisenstein unit encoding:
 *   u == -1: 0 (tame walker, no Q term)
 *   u in 0..5: (+1, +w, +w^2, -1, -w, -w^2) where w^2 + w + 1 = 0
 * Coordinates of u = u0 + u1*w:
 */
static const i64 U0[6] = { 1,  0, -1, -1,  0,  1 };
static const i64 U1[6] = { 0,  1, -1,  0, -1,  1 };

static inline int unit_mul_w(int u) {
    if (u < 0) return -1;
    int sgn = u / 3, rot = u % 3;
    return sgn * 3 + ((rot + 1) % 3);
}
static inline int unit_mul_w2(int u) {
    if (u < 0) return -1;
    int sgn = u / 3, rot = u % 3;
    return sgn * 3 + ((rot + 2) % 3);
}
static inline int unit_neg(int u) {
    if (u < 0) return -1;
    return (u < 3) ? (u + 3) : (u - 3);
}

/* Multiply Eisenstein offset (a + b*w) by w: (-b) + (a - b)*w */
static inline void mul_w(i64 *a, i64 *b) {
    i64 na = -(*b);
    i64 nb = (*a) - (*b);
    *a = na; *b = nb;
}
/* Multiply by w^2: (b - a) + (-a)*w */
static inline void mul_w2(i64 *a, i64 *b) {
    i64 na = (*b) - (*a);
    i64 nb = -(*a);
    *a = na; *b = nb;
}

static inline void canon_g2(pt *R, int *u, i64 *a, i64 *b) {
    if (!R->inf && R->y > PP - R->y) {
        R->y = PP - R->y;
        *u = unit_neg(*u);
        *a = -(*a);
        *b = -(*b);
    }
}

static inline void canon_g6(pt *R, int *u, i64 *a, i64 *b) {
    if (R->inf) return;
    u64 x0 = R->x, x1 = mm(x0, BETA), x2 = mm(x0, BETA2);
    if (x1 < x0 && x1 <= x2) {
        R->x = x1;
        *u = unit_mul_w(*u);
        mul_w(a, b);
    } else if (x2 < x0 && x2 < x1) {
        R->x = x2;
        *u = unit_mul_w2(*u);
        mul_w2(a, b);
    }
    if (R->y > PP - R->y) {
        R->y = PP - R->y;
        *u = unit_neg(*u);
        *a = -(*a);
        *b = -(*b);
    }
}

/* Sample uniform integer pair (a, b) in Eisenstein ball a^2 - a*b + b^2 <= R^2 */
static void sample_ball(u64 *rng, i64 R_rad, i64 *a_out, i64 *b_out) {
    i64 bmax = (i64)ceil(2.0 * (double)R_rad / sqrt(3.0));
    u64 span = (u64)(2 * bmax + 1);
    i128 R2 = (i128)R_rad * (i128)R_rad;
    for (;;) {
        i64 a = (i64)(next_rng(rng) % span) - bmax;
        i64 b = (i64)(next_rng(rng) % span) - bmax;
        i128 nrm = (i128)a * a - (i128)a * b + (i128)b * b;
        if (nrm <= R2) { *a_out = a; *b_out = b; return; }
    }
}

/* Global instance points */
static pt P0, PhiP0, Q0;

static u64 eis_to_mod_r(i64 k1, i64 k2) {
    i128 v = (i128)k1 + (i128)k2 * (i128)LAM;
    v %= (i128)RR;
    if (v < 0) v += (i128)RR;
    return (u64)v;
}

static int verify_cand(u64 n_mod_r) {
    pt Z = pmul0(n_mod_r, P0);
    return !Z.inf && Z.x == Q0.x && Z.y == Q0.y;
}

/* Try solving (u1 - u2) * (k1 + k2*w) = (a2 - a1) + (b2 - b1)*w in Z[w].
 * Returns 1 if verified [k1 + k2*lam]P == Q0 (writes k1, k2, n_mod_r). */
static int try_solve(int u1, i64 a1, i64 b1, int u2, i64 a2, i64 b2,
                     i64 *k1_out, i64 *k2_out, u64 *n_out) {
    if (u1 == u2) return 0;
    i64 c0 = (u1 >= 0 ? U0[u1] : 0) - (u2 >= 0 ? U0[u2] : 0);
    i64 c1 = (u1 >= 0 ? U1[u1] : 0) - (u2 >= 0 ? U1[u2] : 0);
    i64 d0 = a2 - a1;
    i64 d1 = b2 - b1;
    i64 norm = c0 * c0 - c0 * c1 + c1 * c1;
    if (norm == 0) return 0;
    /* Multiply (d0 + d1*w) by conjugate ((c0 - c1) - c1*w):
     *   real = d0*(c0 - c1) + d1*c1
     *   w    = d1*(c0 - c1) - d0*c1 + d1*c1 = d1*c0 - d0*c1
     * Check: (c0+c1*w)((c0-c1)-c1*w) = c0(c0-c1) - c1^2*(-1-w) + (c1(c0-c1)-c0*c1)*w
     *   = (c0^2 - c0*c1 + c1^2) + 0*w = norm!
     * Product (d0 + d1*w)(e0 + e1*w) = (d0*e0 - d1*e1) + (d0*e1 + d1*e0 - d1*e1)*w
     * with e0 = c0 - c1, e1 = -c1:
     *   num0 = d0*(c0 - c1) + d1*c1
     *   num1 = -d0*c1 + d1*(c0 - c1) + d1*c1 = d1*c0 - d0*c1
     */
    i128 num0 = (i128)d0 * (c0 - c1) + (i128)d1 * c1;
    i128 num1 = (i128)d1 * c0 - (i128)d0 * c1;
    if (num0 % norm != 0 || num1 % norm != 0) return 0;
    i64 k1 = (i64)(num0 / norm);
    i64 k2 = (i64)(num1 / norm);
    u64 nm = eis_to_mod_r(k1, k2);
    if (verify_cand(nm)) {
        *k1_out = k1;
        *k2_out = k2;
        *n_out = nm;
        return 1;
    }
    return 0;
}

#define NJUMPS 64
static i64 ja[NJUMPS], jb[NJUMPS];
static pt JS[NJUMPS];

typedef struct {
    u64 x, y;
    int u;
    i64 a, b;
    uint8_t used;
} dp_ent;

#define TBITS 18
static dp_ent *tab;

typedef struct {
    pt R;
    int u;      /* -1 for tame, 0..5 for wild */
    int is_wild;
    i64 a, b;
    u64 since_dp;
    /* 8-step history for confluent min-x 2/3/4/6-cycle escape */
    pt hR[8];
    int hu[8];
    i64 ha[8], hb[8];
    int nh;
} walker;

static void start_walker(walker *w, int var, i64 W_half, i64 R_rad, u64 *rng, int count_ops) {
    if (var == 0) {
        /* 1D G_2: uniform e in [-W/2, W/2) */
        i64 e = (i64)(next_rng(rng) % (u64)(2 * W_half)) - W_half;
        pt ep = count_ops ? pmuls_count(e, P0) : pmuls0(e, P0);
        if (w->is_wild) {
            w->R = count_ops ? padd(Q0, ep) : padd0(Q0, ep);
            w->u = 0; w->a = e; w->b = 0;
        } else {
            w->R = ep;
            w->u = -1; w->a = e; w->b = 0;
        }
        canon_g2(&w->R, &w->u, &w->a, &w->b);
    } else {
        i64 a0, b0;
        sample_ball(rng, R_rad, &a0, &b0);
        pt p1 = count_ops ? pmuls_count(a0, P0) : pmuls0(a0, P0);
        pt p2 = count_ops ? pmuls_count(b0, PhiP0) : pmuls0(b0, PhiP0);
        pt base = count_ops ? padd(p1, p2) : padd0(p1, p2);
        if (w->is_wild) {
            w->R = count_ops ? padd(Q0, base) : padd0(Q0, base);
            w->u = 0; w->a = a0; w->b = b0;
        } else {
            w->R = base;
            w->u = -1; w->a = a0; w->b = b0;
        }
        if (var == 2) canon_g6(&w->R, &w->u, &w->a, &w->b);
    }
    w->since_dp = 0;
    w->nh = 0;
}

static int run_one(int argc, char **argv) {
    /* argv: run p b r Px Py Qx Qy beta lam var Wlog2 dpb nwalk jscale escape seed */
    if (argc < 18) {
        fprintf(stderr, "args: run p b r Px Py Qx Qy beta lam var Wlog2 dpb nwalk jscale escape seed\n");
        return 2;
    }
    PP = strtoull(argv[2], 0, 10);
    CB = strtoull(argv[3], 0, 10);
    RR = strtoull(argv[4], 0, 10);
    P0.x = strtoull(argv[5], 0, 10); P0.y = strtoull(argv[6], 0, 10); P0.inf = 0;
    Q0.x = strtoull(argv[7], 0, 10); Q0.y = strtoull(argv[8], 0, 10); Q0.inf = 0;
    BETA = strtoull(argv[9], 0, 10); BETA2 = mm(BETA, BETA);
    LAM = strtoull(argv[10], 0, 10); LAM2 = (u64)((u128)LAM * LAM % RR);
    PhiP0 = pphi(P0);

    int var = atoi(argv[11]);     /* 0=1d_g2, 1=2d_plain, 2=2d_g6 */
    int wl = atoi(argv[12]);
    int dpb = atoi(argv[13]);
    int nw = atoi(argv[14]);
    double jscale = atof(argv[15]);
    int use_escape = atoi(argv[16]);
    u64 seed = strtoull(argv[17], 0, 10);

    u64 W = 1ULL << wl;
    i64 W_half = (i64)(W >> 1);
    double sw = sqrt((double)W);
    /* Matched Eisenstein ball radius R so |B_R| ~ (2*pi/sqrt(3)) * R^2 ~ W */
    i64 R_rad = (i64)llround(sqrt(sqrt(3.0) * (double)W / (2.0 * M_PI)));
    if (R_rad < 2) R_rad = 2;

    u64 rng = mix64(seed * 0x9E3779B97F4A7C15ULL + (u64)(var + 1) * 0xBF58476D1CE4E5B9ULL);
    /* Build 64 public jumps */
    if (var == 0) {
        i64 m = (i64)llround(jscale * sw);
        if (m < 2) m = 2;
        for (int i = 0; i < NJUMPS; i++) {
            /* Signed or positive jumps for G_2 */
            i64 s = 1 + (i64)(next_rng(&rng) % (u64)(2 * m));
            ja[i] = s; jb[i] = 0;
            JS[i] = pmuls0(s, P0);
        }
    } else if (var == 1) {
        /* 2D plain Gaudry-Schost: strictly positive a-jumps (zero self-loops!) + zero-mean b-jumps */
        i64 ma = (i64)llround(jscale * 0.5 * (double)R_rad / (double)(2 * nw > 0 ? 1 : 1));
        /* Scale mean jump smoothly with sqrt(R_rad): ma ~ jscale * 0.08 * sqrt(R), mb ~ jscale * 0.8 * sqrt(R) */
        ma = (i64)llround(jscale * 0.12 * sqrt((double)R_rad));
        i64 mb = (i64)llround(jscale * 0.60 * sqrt((double)R_rad));
        if (ma < 2) ma = 2;
        if (mb < 2) mb = 2;
        for (int i = 0; i < NJUMPS; i++) {
            i64 a0 = 1 + (i64)(next_rng(&rng) % (u64)(2 * ma));
            i64 b0 = (i64)(next_rng(&rng) % (u64)(2 * mb + 1)) - mb;
            ja[i] = a0; jb[i] = b0;
            JS[i] = padd0(pmuls0(a0, P0), pmuls0(b0, PhiP0));
        }
    } else {
        i64 rj = (i64)llround(jscale * sqrt((double)R_rad));
        if (rj < 2) rj = 2;
        for (int i = 0; i < NJUMPS; i++) {
            i64 a0, b0;
            do { sample_ball(&rng, rj, &a0, &b0); } while (a0 == 0 && b0 == 0);
            ja[i] = a0; jb[i] = b0;
            JS[i] = padd0(pmuls0(a0, P0), pmuls0(b0, PhiP0));
        }
    }

    if (!tab) tab = (dp_ent *)malloc((1ULL << TBITS) * sizeof(dp_ent));
    memset(tab, 0, (1ULL << TBITS) * sizeof(dp_ent));

    nadds = 0;
    walker wk[64];
    if (nw > 64) nw = 64;
    for (int i = 0; i < nw; i++) {
        wk[i].is_wild = (i & 1);
        /* Count start points? Keep initial setup (<= nw starts) separate like T-1205,
         * and count ALL walk steps + restarts during the solve! */
        start_walker(&wk[i], var, W_half, R_rad, &rng, 0);
    }

    u64 dp_mask = (dpb == 0) ? 0ULL : ((1ULL << dpb) - 1ULL);
    u64 max_since = (dpb <= 20) ? (30ULL << dpb) : (1ULL << 24);
    if (max_since < 256) max_since = 256;
    u64 limit = (u64)(40.0 * sw) + 50000ULL;

    u64 dps = 0, entries = 0, useless = 0, restarts = 0, escapes = 0;
    int solved = 0;
    i64 fk1 = 0, fk2 = 0;
    u64 fn = 0;

    while (!solved && nadds < limit) {
        for (int i = 0; i < nw && !solved; i++) {
            walker *w = &wk[i];
            if (nadds >= limit) break;

            /* Confluent min-x cycle escape on 2/3/4/6-cycles (for quotient walks) */
            int did_esc = 0;
            if (use_escape && var != 1) {
                for (int q = 7; q > 0; q--) {
                    w->hR[q] = w->hR[q - 1]; w->hu[q] = w->hu[q - 1];
                    w->ha[q] = w->ha[q - 1]; w->hb[q] = w->hb[q - 1];
                }
                w->hR[0] = w->R; w->hu[0] = w->u; w->ha[0] = w->a; w->hb[0] = w->b;
                if (w->nh < 8) w->nh++;
                int hitL = 0;
                for (int L = 2; L <= 6; L++) {
                    if (w->nh > L && !w->hR[L].inf && w->hR[L].x == w->R.x && w->hR[L].y == w->R.y) {
                        hitL = L; break;
                    }
                }
                if (hitL) {
                    int bi = 0;
                    for (int q = 1; q < hitL; q++) {
                        if (w->hR[q].x < w->hR[bi].x) bi = q;
                    }
                    pt Rc = w->hR[bi];
                    int uc = w->hu[bi]; i64 ac = w->ha[bi], bc = w->hb[bi];
                    int jc = (int)((mix64(Rc.x) + 1) & (NJUMPS - 1));
                    pt Rn = padd(Rc, JS[jc]);
                    escapes++;
                    w->nh = 0;
                    if (Rn.inf) {
                        restarts++;
                        start_walker(w, var, W_half, R_rad, &rng, 1);
                        continue;
                    }
                    w->R = Rn; w->u = uc; w->a = ac + ja[jc]; w->b = bc + jb[jc];
                    if (var == 0) canon_g2(&w->R, &w->u, &w->a, &w->b);
                    else canon_g6(&w->R, &w->u, &w->a, &w->b);
                    w->since_dp++;
                    did_esc = 1;
                }
            }

            if (!did_esc) {
                int j = (int)(mix64(w->R.x) & (NJUMPS - 1));
                pt Rn = padd(w->R, JS[j]);
                if (Rn.inf) {
                    restarts++;
                    start_walker(w, var, W_half, R_rad, &rng, 1);
                    continue;
                }
                w->R = Rn;
                w->a += ja[j];
                w->b += jb[j];
                if (var == 0) canon_g2(&w->R, &w->u, &w->a, &w->b);
                else if (var == 2) canon_g6(&w->R, &w->u, &w->a, &w->b);
                w->since_dp++;
            }

            u64 dh = mix64(w->R.x ^ 0x517CC1B727220A95ULL);
            if ((dh & dp_mask) == 0) {
                dps++;
                w->since_dp = 0;
                u64 h = mix64(w->R.x ^ (w->R.y * 0x9E3779B97F4A7C15ULL)) & ((1ULL << TBITS) - 1);
                for (u64 p = 0; p < 128; p++) {
                    dp_ent *e = &tab[(h + p) & ((1ULL << TBITS) - 1)];
                    if (!e->used) {
                        e->used = 1; e->x = w->R.x; e->y = w->R.y;
                        e->u = w->u; e->a = w->a; e->b = w->b;
                        entries++;
                        break;
                    }
                    if (e->x == w->R.x && e->y == w->R.y) {
                        if (try_solve(e->u, e->a, e->b, w->u, w->a, w->b, &fk1, &fk2, &fn)) {
                            solved = 1;
                        } else {
                            useless++;
                            /* Break merged trail on useless collision by restarting this walker */
                            restarts++;
                            start_walker(w, var, W_half, R_rad, &rng, 1);
                        }
                        break;
                    }
                }
            } else if (w->since_dp > max_since) {
                restarts++;
                start_walker(w, var, W_half, R_rad, &rng, 1);
            }
        }
    }

    printf("{\"ok\":%d,\"var\":%d,\"wl\":%d,\"R\":%lld,\"seed\":%llu,\"k1\":%lld,\"k2\":%lld,"
           "\"n_mod_r\":%llu,\"ops\":%llu,\"dps\":%llu,\"entries\":%llu,\"useless\":%llu,"
           "\"restarts\":%llu,\"escapes\":%llu}\n",
           solved, var, wl, (long long)R_rad, (unsigned long long)seed,
           (long long)fk1, (long long)fk2, (unsigned long long)fn,
           (unsigned long long)nadds, (unsigned long long)dps, (unsigned long long)entries,
           (unsigned long long)useless, (unsigned long long)restarts, (unsigned long long)escapes);
    return solved ? 0 : 1;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s run|batch ...\n", argv[0]); return 2; }
    if (strcmp(argv[1], "run") == 0) return run_one(argc, argv);
    if (strcmp(argv[1], "batch") == 0) {
        char line[1024];
        while (fgets(line, sizeof(line), stdin)) {
            char *toks[32]; int nt = 1; toks[0] = argv[0];
            char *p = strtok(line, " \t\r\n");
            while (p && nt < 32) { toks[nt++] = p; p = strtok(NULL, " \t\r\n"); }
            if (nt < 2) continue;
            if (strcmp(toks[1], "run") == 0) run_one(nt, toks);
            fflush(stdout);
        }
        return 0;
    }
    return 2;
}
