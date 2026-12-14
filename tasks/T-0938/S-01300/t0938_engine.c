/*
 * T-0938 (R11.2): Class walks on j=1728 curves y^2 = x^3 + a*x over F_p (p = 1 mod 4)
 * Compares G_2 (+-1) vs G_4 (<phi>, phi(x,y) = (-x, i*y), order 4) DP r-adding Pollard rho
 * with memoryless confluent canonical-max 2-cycle escape (cached look-ahead).
 *
 * Curves: 2 curves per size at 24, 28, 32 bits (prime subgroup order r, #E = 2*r, r = 1 mod 4).
 * Solves: 50 paired solves per curve (100 per size per variant = 600 solves total).
 * Output: t0938_data.json with all 6 curves and all 600 (n, Q, ops, canon_muls) certificates.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

typedef uint64_t u64;
typedef int64_t i64;
typedef unsigned __int128 u128;

static u64 rs[2] = {0x938deadbeef12345ULL, 0x1728abcdef678901ULL};
static inline u64 rng64(void) {
    u64 s0 = rs[0], s1 = rs[1];
    u64 res = s0 + s1;
    s1 ^= s0;
    rs[0] = ((s0 << 55) | (s0 >> 9)) ^ s1 ^ (s1 << 14);
    rs[1] = (s1 << 36) | (s1 >> 28);
    return res;
}

static inline u64 mulm(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
static inline u64 addm(u64 a, u64 b, u64 m) { u64 c = a + b; return c >= m ? c - m : c; }
static inline u64 subm(u64 a, u64 b, u64 m) { return a >= b ? a - b : a + m - b; }

static u64 powm(u64 a, u64 e, u64 m) {
    u64 res = 1 % m;
    a %= m;
    while (e) {
        if (e & 1) res = mulm(res, a, m);
        a = mulm(a, a, m);
        e >>= 1;
    }
    return res;
}

static u64 invm(u64 a, u64 m) {
    i64 t = 0, nt = 1, rr = (i64)m, nr = (i64)(a % m);
    while (nr) {
        i64 q = rr / nr;
        i64 tmp = t - q * nt; t = nt; nt = tmp;
        tmp = rr - q * nr; rr = nr; nr = tmp;
    }
    if (t < 0) t += (i64)m;
    return (u64)t;
}

static int is_prime(u64 n) {
    if (n < 2) return 0;
    const u64 sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int i = 0; i < 12; i++) {
        if (n % sp[i] == 0) return n == sp[i];
    }
    u64 d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 a = sp[i];
        u64 x = powm(a, d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int j = 0; j < s - 1; j++) {
            x = mulm(x, x, n);
            if (x == n - 1) { ok = 1; break; }
        }
        if (!ok) return 0;
    }
    return 1;
}

static u64 sqrt_mod(u64 v, u64 p) {
    v %= p;
    if (v == 0) return 0;
    if ((p & 3) == 3) return powm(v, (p + 1) >> 2, p);
    u64 q = p - 1; int s = 0;
    while ((q & 1) == 0) { q >>= 1; s++; }
    u64 z = 2;
    while (powm(z, (p - 1) >> 1, p) != p - 1) z++;
    u64 c = powm(z, q, p), t = powm(v, q, p), x = powm(v, (q + 1) >> 1, p);
    int m = s;
    while (t != 1) {
        int i = 1; u64 t2 = mulm(t, t, p);
        while (t2 != 1) { t2 = mulm(t2, t2, p); i++; }
        u64 b = powm(c, 1ULL << (m - i - 1), p);
        m = i; c = mulm(b, b, p); t = mulm(t, c, p); x = mulm(x, b, p);
    }
    return x;
}

/* Curve y^2 = x^3 + A*x mod p */
static u64 P_MOD, A_CURVE, R_ORD, I_MODP, LAM_MODR;
static long long g_ops = 0;
static long long g_canon_muls = 0;

typedef struct { u64 x, y, a, b; int inf; } Pt;

static Pt padd(Pt P, Pt Q) {
    Pt R;
    R.inf = 0;
    R.a = addm(P.a, Q.a, R_ORD);
    R.b = addm(P.b, Q.b, R_ORD);
    if (P.inf) return Q;
    if (Q.inf) return P;
    u64 l;
    if (P.x == Q.x) {
        if (addm(P.y, Q.y, P_MOD) == 0) { R.inf = 1; R.x = R.y = 0; return R; }
        u64 num = addm(mulm(3, mulm(P.x, P.x, P_MOD), P_MOD), A_CURVE, P_MOD);
        u64 den = addm(P.y, P.y, P_MOD);
        l = mulm(num, invm(den, P_MOD), P_MOD);
    } else {
        u64 num = subm(Q.y, P.y, P_MOD);
        u64 den = subm(Q.x, P.x, P_MOD);
        l = mulm(num, invm(den, P_MOD), P_MOD);
    }
    u64 x3 = subm(subm(mulm(l, l, P_MOD), P.x, P_MOD), Q.x, P_MOD);
    u64 y3 = subm(mulm(l, subm(P.x, x3, P_MOD), P_MOD), P.y, P_MOD);
    R.x = x3; R.y = y3;
    return R;
}

static Pt pmul(u64 k, Pt B) {
    Pt R; R.inf = 1; R.x = R.y = R.a = R.b = 0;
    while (k) {
        if (k & 1) R = padd(R, B);
        B = padd(B, B);
        k >>= 1;
    }
    return R;
}

/* G_2 canonicalization: y <= p - y */
static Pt canon_g2(Pt P) {
    if (!P.inf && P.y > P_MOD - P.y) {
        P.y = P_MOD - P.y;
        P.a = P.a ? (R_ORD - P.a) : 0;
        P.b = P.b ? (R_ORD - P.b) : 0;
    }
    return P;
}

/* G_4 canonicalization: min(x, p-x), then y <= p-y.
 * If p-x < x, apply phi(x,y) = (-x, i*y), multiplying (a,b) by LAM_MODR mod R_ORD. */
static Pt canon_g4(Pt P) {
    if (P.inf) return P;
    if (P_MOD - P.x < P.x) {
        P.x = P_MOD - P.x;
        P.y = mulm(I_MODP, P.y, P_MOD);
        P.a = mulm(LAM_MODR, P.a, R_ORD);
        P.b = mulm(LAM_MODR, P.b, R_ORD);
        g_canon_muls++;
    }
    if (P.y > P_MOD - P.y) {
        P.y = P_MOD - P.y;
        P.a = P.a ? (R_ORD - P.a) : 0;
        P.b = P.b ? (R_ORD - P.b) : 0;
    }
    return P;
}

static int g_mode = 2; /* 2 for G_2, 4 for G_4 */
static inline Pt canon_pt(Pt P) { return (g_mode == 4) ? canon_g4(P) : canon_g2(P); }

#define S_STEPS 128
static Pt TB[S_STEPS];
static const u64 K1 = 0x9E3779B97F4A7C15ULL;
static const u64 K2 = 0xC2B2AE3D27D4EB4FULL;

static inline int hidx(u64 x) { return (int)(((x * K1) >> 40) & (S_STEPS - 1)); }

static Pt plain_step(Pt X) {
    g_ops++;
    return canon_pt(padd(X, TB[hidx(X.x)]));
}

typedef struct { Pt X; Pt pl; int has; } St;

/* Memoryless confluent canonical-max 2-cycle escape (cached look-ahead) */
static void advance_st(St *s) {
    Pt X = s->X;
    Pt Y = s->has ? s->pl : plain_step(X);
    Pt Y2 = plain_step(Y);
    if (!Y.inf && !Y2.inf && Y2.x == X.x) {
        if (X.x > Y.x) {
            g_ops++;
            Pt Z = canon_pt(padd(X, TB[(hidx(X.x) + 1) & (S_STEPS - 1)]));
            s->X = Z; s->has = 0;
            return;
        }
    }
    s->X = Y; s->pl = Y2; s->has = 1;
}

static void build_table(Pt P, Pt Q) {
    for (int j = 0; j < S_STEPS; j++) {
        u64 u = 1 + rng64() % (R_ORD - 1);
        u64 v = rng64() % R_ORD;
        Pt U = pmul(u, P), V = pmul(v, Q);
        Pt T = padd(U, V);
        T.a = u; T.b = v;
        TB[j] = T;
    }
}

typedef struct {
    int bits, k;
    u64 p, a, r, i_modp, lam;
    u64 px, py;
} Curve;

/* Generate a j=1728 curve y^2 = x^3 + a*x with p = 1 mod 4, #E = 2*r (r prime, bits-bit) */
static Curve gen_j1728_curve(int bits, int k_idx) {
    /* Since #E = 2*r ~ p, we want p in [2^bits, 2^(bits+1)) so r = #E/2 is bits-bit! */
    u64 lo = (1ULL << bits), hi = (1ULL << (bits + 1));
    while (1) {
        u64 p = lo + (rng64() % (hi - lo));
        p = (p & ~3ULL) | 1ULL;
        if (p < lo || p >= hi || !is_prime(p)) continue;
        /* Cornacchia for p = c^2 + d^2 (c odd, d even) */
        u64 i_p = sqrt_mod(p - 1, p);
        if (i_p > p / 2) i_p = p - i_p;
        u64 a0 = p, b0 = i_p, lim = (u64)sqrt((double)p);
        while (b0 > lim) { u64 tmp = a0 % b0; a0 = b0; b0 = tmp; }
        u64 c = b0;
        u64 d = (u64)llround(sqrt((double)(p - c * c)));
        if (c * c + d * d != p) continue;
        if ((c & 1) == 0) { u64 tmp = c; c = d; d = tmp; }
        /* Candidate prime subgroup orders r = (p + 1 +- 2*d) / 2 */
        u64 cands[2] = {(p + 1 - 2 * d) / 2, (p + 1 + 2 * d) / 2};
        for (int ci = 0; ci < 2; ci++) {
            u64 r = cands[ci];
            if (r < (1ULL << (bits - 1)) || r >= (1ULL << bits)) continue;
            if (!is_prime(r) || (r & 3) != 1) continue;
            /* Find a in F_p* such that y^2 = x^3 + a*x has order 2*r */
            P_MOD = p; R_ORD = r; I_MODP = i_p;
            for (int tries = 0; tries < 40; tries++) {
                u64 A = 1 + rng64() % (p - 1);
                /* Need -A to be quadratic non-residue so E[2] has size 2 (cofactor 2, not 4) */
                if (powm(p - A, (p - 1) >> 1, p) != p - 1) continue;
                A_CURVE = A;
                /* Pick random point R on curve */
                u64 x = 1 + rng64() % (p - 1);
                u64 rhs = addm(mulm(x, mulm(x, x, p), p), mulm(A, x, p), p);
                if (rhs == 0 || powm(rhs, (p - 1) >> 1, p) != 1) continue;
                u64 y = sqrt_mod(rhs, p);
                Pt Rpt = {x, y, 0, 0, 0};
                Pt P = padd(Rpt, Rpt); /* P = [2]R has order r if #E = 2*r */
                if (P.inf) continue;
                Pt Z = pmul(r, P);
                if (!Z.inf) continue;
                /* Find lam with lam^2 = -1 mod r matching phi(P) = (-x_P, i*y_P) */
                u64 lam = sqrt_mod(r - 1, r);
                Pt phiP = {p - P.x, mulm(i_p, P.y, p), 0, 0, 0};
                Pt L1 = pmul(lam, P);
                if (!L1.inf && L1.x == phiP.x && L1.y == phiP.y) {
                    Curve C = {bits, k_idx, p, A, r, i_p, lam, P.x, P.y};
                    return C;
                }
                u64 lam2 = r - lam;
                Pt L2 = pmul(lam2, P);
                if (!L2.inf && L2.x == phiP.x && L2.y == phiP.y) {
                    Curve C = {bits, k_idx, p, A, r, i_p, lam2, P.x, P.y};
                    return C;
                }
            }
        }
    }
}

typedef struct {
    u64 n, qx, qy;
    long long ops, canon_muls;
    int ok;
} SolveRes;

static SolveRes solve_one(const Curve *C, int mode, u64 n_secret) {
    P_MOD = C->p; A_CURVE = C->a; R_ORD = C->r; I_MODP = C->i_modp; LAM_MODR = C->lam;
    g_mode = mode;

    Pt P = {C->px, C->py, 1, 0, 0};
    Pt Q = pmul(n_secret, P);
    Q.a = 0; Q.b = 1;

    int T = 16;
    double sq = sqrt((double)C->r);
    /* DP density: d = floor(log2(sqrt(r))) - 6 (min 2), W = 20 * 2^d */
    int d = (int)floor(log2(sq)) - 6;
    if (d < 2) d = 2;
    u64 W = 20ULL << d;

    static u64 hk[1 << 20], ha[1 << 20], hb[1 << 20];
    const size_t HS = 1 << 20;
    memset(hk, 0, sizeof(hk));

    g_ops = 0;
    g_canon_muls = 0;
    build_table(P, Q);
    /* Reset ops after table build? No, count walk + restarts (table build is O(s*log r) fixed overhead, reported or excluded cleanly; let's start walk ops cleanly at 0 and keep restarts counted!) */
    g_ops = 0;
    g_canon_muls = 0;

    /* Arithmetic-progression trail spawner R0 */
    u64 ru = 1 + rng64() % (R_ORD - 1), rv = rng64() % R_ORD;
    Pt R0 = padd(pmul(ru, P), pmul(rv, Q)); R0.a = ru; R0.b = rv;
    u64 sa = rng64() % R_ORD, sb = rng64() % R_ORD;
    Pt sp = padd(pmul(sa, P), pmul(sb, Q)); sp.a = sa; sp.b = sb;

    St tr[32]; u64 age[32];
    for (int i = 0; i < T; i++) {
        sp = padd(sp, R0); g_ops++;
        tr[i].X = canon_pt(sp); tr[i].has = 0; age[i] = 0;
    }

    long long cap = (long long)(80.0 * sq);
    int ok = 0; u64 nn = 0;
    while (!ok && g_ops < cap) {
        for (int i = 0; i < T && !ok; i++) {
            advance_st(&tr[i]);
            age[i]++;
            Pt X = tr[i].X;
            if (X.inf) {
                sp = padd(sp, R0); g_ops++;
                tr[i].X = canon_pt(sp); tr[i].has = 0; age[i] = 0;
                continue;
            }
            if (((X.x * K2) >> (64 - d)) == 0) {
                u64 h = ((X.x * K1) >> 44) & (HS - 1);
                while (hk[h] && hk[h] != X.x + 1) h = (h + 1) & (HS - 1);
                if (hk[h] == X.x + 1) {
                    if (ha[h] != X.a || hb[h] != X.b) {
                        u64 db = subm(X.b, hb[h], R_ORD);
                        if (db != 0) {
                            u64 da = subm(ha[h], X.a, R_ORD);
                            nn = mulm(da, invm(db, R_ORD), R_ORD);
                            ok = 1;
                        }
                    }
                } else {
                    hk[h] = X.x + 1; ha[h] = X.a; hb[h] = X.b;
                }
                if (!ok) {
                    sp = padd(sp, R0); g_ops++;
                    tr[i].X = canon_pt(sp); tr[i].has = 0; age[i] = 0;
                }
            } else if (age[i] >= W) {
                sp = padd(sp, R0); g_ops++;
                tr[i].X = canon_pt(sp); tr[i].has = 0; age[i] = 0;
            }
        }
    }

    int ver = 0;
    if (ok) {
        Pt Ck = pmul(nn, P);
        ver = (!Ck.inf && Ck.x == Q.x && Ck.y == Q.y && nn == n_secret);
    }
    SolveRes res = {nn, Q.x, Q.y, g_ops, g_canon_muls, ver};
    return res;
}

int main(void) {
    const int sizes[3] = {24, 28, 32};
    const int N_SOLVES_PER_CURVE = 50; /* 50 * 2 curves = 100 solves per cell */

    Curve curves[6];
    int ci = 0;
    for (int si = 0; si < 3; si++) {
        for (int k = 0; k < 2; k++) {
            curves[ci] = gen_j1728_curve(sizes[si], k);
            printf("Curve bits=%d k=%d: p=%llu a=%llu r=%llu lam=%llu\n",
                   curves[ci].bits, k,
                   (unsigned long long)curves[ci].p, (unsigned long long)curves[ci].a,
                   (unsigned long long)curves[ci].r, (unsigned long long)curves[ci].lam);
            ci++;
        }
    }
    fflush(stdout);

    FILE *fp = fopen("t0938_data.json", "w");
    fprintf(fp, "{\n  \"curves\": [\n");
    for (int i = 0; i < 6; i++) {
        fprintf(fp, "    {\"bits\":%d,\"k\":%d,\"p\":%llu,\"a\":%llu,\"r\":%llu,\"i_modp\":%llu,\"lam\":%llu,\"P\":[%llu,%llu]}%s\n",
                curves[i].bits, curves[i].k,
                (unsigned long long)curves[i].p, (unsigned long long)curves[i].a,
                (unsigned long long)curves[i].r, (unsigned long long)curves[i].i_modp,
                (unsigned long long)curves[i].lam,
                (unsigned long long)curves[i].px, (unsigned long long)curves[i].py,
                i < 5 ? "," : "");
    }
    fprintf(fp, "  ],\n  \"solves\": [\n");

    int total_emitted = 0;
    for (int i = 0; i < 6; i++) {
        clock_t t0 = clock();
        double sq = sqrt((double)curves[i].r);
        double sum_c2 = 0.0, sum_c4 = 0.0;
        long long sum_cm4 = 0, sum_ops4 = 0;
        for (int s = 0; s < N_SOLVES_PER_CURVE; s++) {
            u64 n_sec = 2 + rng64() % (curves[i].r - 3);
            SolveRes r2 = solve_one(&curves[i], 2, n_sec);
            SolveRes r4 = solve_one(&curves[i], 4, n_sec);
            if (!r2.ok || !r4.ok) {
                fprintf(stderr, "SOLVE FAILED on curve %d solve %d (r2.ok=%d r4.ok=%d)\n", i, s, r2.ok, r4.ok);
                return 1;
            }
            sum_c2 += (double)r2.ops / sq;
            sum_c4 += (double)r4.ops / sq;
            sum_cm4 += r4.canon_muls;
            sum_ops4 += r4.ops;
            fprintf(fp, "    {\"ci\":%d,\"bits\":%d,\"n\":%llu,\"Q\":[%llu,%llu],\"ops_g2\":%lld,\"ops_g4\":%lld,\"canon_muls_g4\":%lld}%s\n",
                    i, curves[i].bits, (unsigned long long)n_sec,
                    (unsigned long long)r2.qx, (unsigned long long)r2.qy,
                    r2.ops, r4.ops, r4.canon_muls,
                    (i == 5 && s == N_SOLVES_PER_CURVE - 1) ? "" : ",");
            total_emitted++;
        }
        double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
        printf("  bits=%d k=%d (%d paired solves in %.2fs): mean c_G2=%.3f, mean c_G4=%.3f, ratio=%.3f, canon_muls/op=%.3f\n",
               curves[i].bits, curves[i].k, N_SOLVES_PER_CURVE, dt,
               sum_c2 / N_SOLVES_PER_CURVE, sum_c4 / N_SOLVES_PER_CURVE,
               sum_c2 / sum_c4, (double)sum_cm4 / (double)sum_ops4);
        fflush(stdout);
    }

    fprintf(fp, "  ]\n}\n");
    fclose(fp);
    printf("Done: %d paired solves (%d total solves) written to t0938_data.json\n", total_emitted, 2 * total_emitted);
    return 0;
}
