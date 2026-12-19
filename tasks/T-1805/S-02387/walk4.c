/* G6 class walk engine for the J sweep on j=0 CM curves (T-1627).
 * Fresh implementation. Deterministic. Prints JSON lines, one per instance.
 * Build: cc -O3 -o walk walk.c
 * Usage: ./walk <curves_file> <J> <DB> <out_file> [budget_sqrt_factor]
 *
 * Protocol: single continuous trail per instance, W = a*P + b*Q.
 * Canonical representative = lexicographic min of the 6-point orbit under
 * phi(x,y)=(omega*x,y) and negation; u in {1,-1,lam,-lam,lam2,-lam2} with W=u*W0.
 * DP: canonical x low DB bits zero; store (x0,a,b,u).
 * Repeated DP with ubar = u_c/u_o != 1: k=(a_c-ubar*a_o)*(ubar*b_o-b_c)^-1 mod r,
 * accepted only if [k]P == Q. Exact loops / degenerate denominators / wrong k:
 * hash-reseed escape. Cap: 8*2^DB additions since last DP -> reseed escape.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef unsigned long long u64;
typedef unsigned __int128 u128;

/* ---------- curve params (current curve) ---------- */
static u64 P, R, LAM, LAM2, OM, OM2, DBITS, DPMASK, CAPSTEPS;
static int NUNITS = 6;      /* 6 = order-6 class walk, 2 = negation walk */
static int HASHDP = 0;      /* 1 = unbiased hash-based DP test */

/* ---------- Montgomery domain (R = 2^64) ---------- */
static u64 INVP_NEG, R2M;

static u64 mm(u64 a, u64 b) {           /* Montgomery mul: a,b in [0,P) */
    u128 t = (u128)a * b;
    u64 m = (u64)t * INVP_NEG;
    u128 v = (t + (u128)m * P) >> 64;
    return v >= P ? (u64)(v - P) : (u64)v;
}
static u64 to_m(u64 x) { return mm(x % P, R2M); }
static u64 from_m(u64 x) { return mm(x, 1); }
static u64 addm(u64 a, u64 b) { u64 s = a + b; return s >= P ? s - P : s; }
static u64 subm(u64 a, u64 b) { return a >= b ? a - b : a + P - b; }

/* plain arithmetic mod R (mod r of the group order) */
static u64 pm(u64 a, u64 b) { return (u64)(((u128)(a % R) * (b % R)) % R); }
static u64 padd(u64 a, u64 b) { u64 s = (a % R) + (b % R); return s >= R ? s - R : s; }
static u64 psub(u64 a, u64 b) { a %= R; b %= R; return a >= b ? a - b : a + R - b; }

static u64 inv64(u64 a) { /* inverse of odd a mod 2^64 */
    u64 x = a;
    for (int i = 0; i < 6; i++) x *= 2 - a * x;
    return x;
}
static u64 inv_mod(u64 a, u64 m) {
    __int128 t = 0, nt = 1; u64 r = m, nr = a % m;
    while (nr) {
        u64 q = r / nr;
        __int128 tmp = t - (__int128)q * nt; t = nt; nt = tmp;
        u64 tr = r - q * nr; r = nr; nr = tr;
    }
    if (t < 0) t += (__int128)m;
    return (u64)t;
}
static u64 inv_m(u64 a) { return mm(R2M, inv_mod(from_m(a), P)); } /* a is a Montgomery value */

/* ---------- EC affine, Montgomery domain ---------- */
typedef struct { u64 x, y; int inf; } PT;

static PT ec_add(PT A, PT B) {
    if (A.inf) return B;
    if (B.inf) return A;
    u64 l, x3, y3;
    if (A.x == B.x) {
        u64 s = addm(A.y, B.y);
        if (s == 0 || A.y == 0) { PT o = {0,0,1}; return o; }
        u64 x2 = mm(A.x, A.x);
        u64 num = addm(addm(x2, x2), x2);
        l = mm(num, inv_m(addm(A.y, A.y)));
    } else {
        l = mm(subm(B.y, A.y), inv_m(subm(B.x, A.x)));
    }
    x3 = subm(mm(l, l), addm(A.x, B.x));
    y3 = subm(mm(l, subm(A.x, x3)), A.y);
    { PT r = {x3, y3, 0}; return r; }
}
static PT ec_mul(u64 k, PT A) {
    PT r = {0,0,1};
    while (k) {
        if (k & 1) r = ec_add(r, A);
        A = ec_add(A, A);
        k >>= 1;
    }
    return r;
}

/* ---------- PRNG / hash ---------- */
static u64 rng_state;
static u64 rng_next(void) {
    u64 z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static u64 hash64(u64 x) {
    u64 z = x + 0x243F6A8885A308D3ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/* ---------- jump table ---------- */
#define JMAX 16384
static u64 JT[JMAX];
static PT JPT[JMAX];
static u64 J;

/* ---------- DP hash table ---------- */
typedef struct { u64 key, a, b, u, ypar, stamp; } ENT;
static ENT *TAB;
static u64 TSZ, TCOUNT, STAMP;

static void tab_init(u64 sz) { TAB = calloc(sz, sizeof(ENT)); TSZ = sz; TCOUNT = 0; STAMP = 0; }
static void tab_free(void) { free(TAB); TAB = NULL; }
static void tab_reset(void) { TCOUNT = 0; STAMP++; }
static void tab_grow(void) {
    u64 nsz = TSZ * 2;
    ENT *nt = calloc(nsz, sizeof(ENT));
    for (u64 i = 0; i < TSZ; i++) {
        if (TAB[i].stamp == STAMP && TAB[i].key) {
            u64 j = TAB[i].key & (nsz - 1);
            while (nt[j].key) j = (j + 1) & (nsz - 1);
            nt[j] = TAB[i];
        }
    }
    free(TAB); TAB = nt; TSZ = nsz;
}
static ENT *tab_find(u64 key) {
    u64 j = key & (TSZ - 1);
    while (TAB[j].stamp == STAMP && TAB[j].key) {
        if (TAB[j].key == key) return &TAB[j];
        j = (j + 1) & (TSZ - 1);
    }
    return NULL;
}
static void tab_insert(u64 key, u64 a, u64 b, u64 u, u64 ypar) {
    if ((TCOUNT + 1) * 2 >= TSZ) tab_grow();
    u64 j = key & (TSZ - 1);
    while (TAB[j].stamp == STAMP && TAB[j].key) j = (j + 1) & (TSZ - 1);
    TAB[j].key = key; TAB[j].a = a; TAB[j].b = b; TAB[j].u = u; TAB[j].ypar = ypar;
    TAB[j].stamp = STAMP; TCOUNT++;
}

/* ---------- canonical x and unit slot ----------
   slot: 0:(x,y)=1 1:(x,-y)=-1 2:(wx,y)=lam 3:(wx,-y)=-lam 4:(w2x,y)=lam2 5:(w2x,-y)=-lam2 */
static u64 UINV6[6];
static u64 unit_scalar(int slot) {
    if (NUNITS == 2) return slot == 0 ? 1 : (R - 1) % R;
    static const int sgn[6] = {1,-1,1,-1,1,-1};
    u64 v = (slot == 4 || slot == 5) ? LAM2 : (slot >= 2 ? LAM : 1);
    return sgn[slot] > 0 ? v : (R - v) % R;
}
static u64 OM_M, OM2_M;
static u64 canon_x(u64 Xm) {
    u64 xp = from_m(Xm);
    u64 xw = from_m(mm(Xm, OM_M));
    u64 xw2 = from_m(mm(Xm, OM2_M));
    u64 m = xp;
    if (xw < m) m = xw;
    if (xw2 < m) m = xw2;
    return m;
}
static int canon_slot(u64 Xm, u64 Ym) {
    u64 xp = from_m(Xm);
    u64 xw = from_m(mm(Xm, OM_M));
    u64 xw2 = from_m(mm(Xm, OM2_M));
    int idx = 0; u64 mn = xp;
    if (xw < mn) { mn = xw; idx = 2; }
    if (xw2 < mn) { mn = xw2; idx = 4; }
    /* sign: candidate (x,y) has same y as W; (x,-y) is negated */
    /* We need y of W only to distinguish slot idx vs idx+1: but both candidates
       with the same x differ in y; W's own y decides: W is one of the two, and
       the canonical one is the lexicographically smaller (x,y). For equal x this
       is a measure-zero tie; resolve by y comparison. */
    u64 ycand = from_m(Ym); /* y of W */
    /* For idx 0/2/4 the candidate y equals W's y (phi keeps y). The orbit point
       with same x and -y has y' = P - y. Choose + if ycand <= P - ycand else -. */
    int plus = (ycand <= P - ycand);
    return idx + (plus ? 0 : 1);
}

/* ---------- walk one instance (NLANE interleaved trails, batched inversion) ---------- */
#define NLANE 32
static FILE *g_out;
static u64 budget_factor = 24; /* additions budget = factor * sqrt(r) */
static u64 g_adds = 0;

static u64 canon_x_full(u64 Xm) {
    if (NUNITS == 2) return from_m(Xm);
    u64 xp = from_m(Xm);
    u64 xw = from_m(mm(Xm, OM_M));
    u64 xw2 = from_m(mm(Xm, OM2_M));
    u64 m = xp;
    if (xw < m) m = xw;
    if (xw2 < m) m = xw2;
    return m;
}
static int canon_ypar; /* y-flip flag of the last canon_full call */
static void canon_full(u64 Xm, u64 Ym, u64 *xc0, u64 *yc0) {
    u64 xp = from_m(Xm), yp = from_m(Ym);
    u64 xw, xw2;
    if (NUNITS == 2) { canon_ypar = 0; *xc0 = to_m(xp); *yc0 = to_m((yp <= P - yp) ? yp : P - yp); return; }
    xw = from_m(mm(Xm, OM_M));
    xw2 = from_m(mm(Xm, OM2_M));
    u64 mn = xp; int idx = 0;
    if (xw < mn) { mn = xw; idx = 2; }
    if (xw2 < mn) { mn = xw2; idx = 4; }
    int plus = (yp <= P - yp);
    canon_ypar = plus ? 0 : 1;
    u64 yc = plus ? yp : P - yp;
    u64 xc = (idx == 0) ? xp : ((idx == 2) ? xw : xw2);
    *xc0 = to_m(xc); *yc0 = to_m(yc);
}

static int canon_slot_of(u64 Xm, u64 yplain) {
    if (NUNITS == 2) return (yplain <= P - yplain) ? 0 : 1;
    u64 xp = from_m(Xm);
    u64 xw = from_m(mm(Xm, OM_M));
    u64 xw2 = from_m(mm(Xm, OM2_M));
    int idx = 0; u64 mn = xp;
    if (xw < mn) { mn = xw; idx = 2; }
    if (xw2 < mn) { mn = xw2; idx = 4; }
    int plus = (yplain <= P - yplain);
    return idx + (plus ? 0 : 1);
}

/* PT G and Qs[] are curve-global for the current run */
static PT cG;
static PT cQ[NLANE + 1];

static void run_instance(int ci, u64 inst, u64 seed, PT Gin, PT Q) {
    (void)Gin;
    rng_state = hash64(seed * 1000003ULL + inst * 31ULL + J) ^ 0x5DEECE66DULL;
    u64 adds0 = g_adds;
    u64 Xl[NLANE], Yl[NLANE], al[NLANE], bl[NLANE], sdp[NLANE];
    int act[NLANE];
    u64 ring[NLANE][4]; int ringn[NLANE];
    u64 lag2 = 0;
    for (int t = 0; t < NLANE; t++) {
        u64 a = rng_next() % R;
        u64 b = 1 + rng_next() % (R - 1);
        PT W = ec_add(ec_mul(a, cG), ec_mul(b, Q));
        Xl[t] = W.x; Yl[t] = W.y; al[t] = a; bl[t] = b;
        sdp[t] = 0; act[t] = 1; ringn[t] = 0;
    }
    u64 sqrt_r = 1; while ((sqrt_r + 1) * (sqrt_r + 1) <= R) sqrt_r++;
    u64 budget = budget_factor * sqrt_r;
    u64 found = 0; int solved = 0;
    u64 cyc = 0, cyc2 = 0, cap = 0, badk = 0, esc = 0;
    tab_reset();

    while (g_adds - adds0 < budget && !solved) {
        /* collect lanes needing a general addition */
        int idx[NLANE], ji[NLANE]; u64 num[NLANE], den[NLANE]; int n = 0;
        for (int t = 0; t < NLANE; t++) {
            if (!act[t]) continue;
            if (sdp[t] >= CAPSTEPS) {
                /* forced reseed escape happens as a normal (random-jump) step below */
                cap++;
            }
            int force_rand = (sdp[t] >= CAPSTEPS);
            u64 x0 = canon_x_full(Xl[t]);
            {
                int rn = ringn[t];
                u64 m0 = rn >= 1 ? ring[t][(rn+4-1)%4] : 0;
                u64 m1 = rn >= 2 ? ring[t][(rn+4-2)%4] : 0;
                u64 m2 = rn >= 3 ? ring[t][(rn+4-3)%4] : 0;
                int was = (rn >= 3 && m0 == m2);   /* x0_{n-1} == x0_{n-3} */
                int now = (rn >= 2 && x0 == m1);   /* x0_n == x0_{n-2} */
                if (now && !was) lag2++;
                ring[t][rn % 4] = x0; ringn[t] = rn + 1;
            }
            int jr;
            int isdp = HASHDP ? ((hash64(x0) & DPMASK) == 0) : ((x0 & DPMASK) == 0);
            if (isdp) {
                int slot = canon_slot_of(Xl[t], from_m(Yl[t]));
                u64 uc = unit_scalar(slot);
                /* canonical-step: next point starts from the canonical representative */
                u64 xc0, yc0; canon_full(Xl[t], Yl[t], &xc0, &yc0);
                Xl[t] = xc0; Yl[t] = yc0;
                u64 ui = (NUNITS == 2) ? ((slot == 0) ? 1 : (R - 1)) : UINV6[slot];
                al[t] = pm(ui, al[t]); bl[t] = pm(ui, bl[t]);
                ENT *e = tab_find(x0);
                if (!e) {
                    tab_insert(x0, al[t], bl[t], uc, (u64)canon_ypar);
                    jr = (int)(rng_next() % J); /* restart: reseed jump, fresh trajectory */
                    esc++; sdp[t] = 0;
                } else {
                    int ypar_c = canon_ypar;
                    u64 num2, den2;
                    if (ypar_c == (int)e->ypar) {
                        /* same canonical point: c2 - c1 in kernel */
                        num2 = psub(e->a, al[t]);
                        den2 = psub(bl[t], e->b);
                    } else {
                        /* negated canonical point: c2 + c1 in kernel */
                        num2 = padd(al[t], e->a);
                        den2 = padd(bl[t], e->b);
                        num2 = num2 ? R - num2 : 0;
                    }
                    cyc2++;
                    int accept = 0; u64 k = 0;
                    if (den2 != 0) {
                        k = pm(num2, inv_mod(den2, R));
                        PT KP = ec_mul(k, cG);
                        if (KP.x == Q.x && KP.y == Q.y) accept = 1;
                    }
                    if (accept) { found = k; solved = 1; break; }
                    badk++;
                    jr = (int)(rng_next() % J);
                    esc++; sdp[t] = 0;
                }
            } else {
                jr = force_rand ? (int)(rng_next() % J) : (int)(hash64(x0) % J);
                if (force_rand) sdp[t] = 0;
                int slot = canon_slot_of(Xl[t], from_m(Yl[t]));
                u64 xc0, yc0; canon_full(Xl[t], Yl[t], &xc0, &yc0);
                Xl[t] = xc0; Yl[t] = yc0;
                u64 ui = (NUNITS == 2) ? ((slot == 0) ? 1 : (R - 1)) : UINV6[slot];
                al[t] = pm(ui, al[t]); bl[t] = pm(ui, bl[t]);
            }
            u64 dx = subm(Xl[t], JPT[jr].x);
            u64 dy = subm(Yl[t], JPT[jr].y);
            if (dx == 0) {
                /* extremely rare: handle inline */
                PT A = {Xl[t], Yl[t], 0}, B2 = JPT[jr];
                PT W2 = ec_add(A, B2);
                if (!W2.inf) { Xl[t] = W2.x; Yl[t] = W2.y; al[t] = padd(al[t], JT[jr]); g_adds++; sdp[t]++; }
                else { act[t] = 0; }
                continue;
            }
            idx[n] = t; ji[n] = jr; num[n] = dy; den[n] = dx; n++;
        }
        /* batch inversion of den[0..n-1] */
        static u64 pref[NLANE], invd[NLANE];
        u64 run = R2M; /* montgomery 1 */
        for (int i = 0; i < n; i++) {
            pref[i] = run;
            run = mm(run, den[i]);
        }
        u64 runinv = inv_m(run);
        for (int i = n - 1; i >= 0; i--) {
            invd[i] = mm(runinv, pref[i]);
            runinv = mm(runinv, den[i]);
        }
        for (int i = 0; i < n; i++) {
            int t = idx[i], jr = ji[i];
            u64 l = mm(num[i], invd[i]);
            u64 x3 = subm(mm(l, l), addm(Xl[t], JPT[jr].x));
            u64 y3 = subm(mm(l, subm(Xl[t], x3)), Yl[t]);
            Xl[t] = x3; Yl[t] = y3;
            al[t] = padd(al[t], JT[jr]);
            sdp[t]++; g_adds++;
        }
        /* restart lanes whose last step landed on a DP insert: handled above by
           continuing the same walk after insert (insert-and-continue is replaced
           by restart-at-DP below via sdp reset only); lanes always stay active. */
    }
    u64 adds = g_adds - adds0;
    if (solved)
        fprintf(g_out, "{\"curve\":%d,\"inst\":%llu,\"adds\":%llu,\"k\":%llu,"
                       "\"cyc\":%llu,\"cyc2\":%llu,\"cap\":%llu,\"badk\":%llu,\"esc\":%llu,\"lag2\":%llu}\n",
                ci, inst, adds, found, cyc, cyc2, cap, badk, esc, lag2);
    else
        fprintf(g_out, "{\"curve\":%d,\"inst\":%llu,\"adds\":%llu,\"fail\":true,"
                       "\"cyc\":%llu,\"cyc2\":%llu,\"cap\":%llu,\"badk\":%llu,\"esc\":%llu,\"lag2\":%llu}\n",
                ci, inst, adds, cyc, cyc2, cap, badk, esc, lag2);
    fflush(g_out);
}


static void run_curve(int ci, u64 p_, u64 b_, u64 r_, u64 px, u64 py,
                      u64 lam, u64 lam2, u64 om, u64 ninst, u64 seed,
                      u64 *qx, u64 *qy) {
    (void)b_;
    P = p_; R = r_; LAM = lam; LAM2 = lam2; OM = om;
    OM2 = (u64)(((u128)om * om) % p_);
    INVP_NEG = 0ULL - inv64(P);
    R2M = (u64)(((u128)1 << 127) % P);
    R2M = (R2M * 2) % P;
    OM_M = to_m(OM); OM2_M = to_m(OM2);
    u64 chk = from_m(to_m(12345));
    if (chk != 12345 % P) { fprintf(stderr, "montgomery broken\n"); exit(3); }
    cG = (PT){ to_m(px), to_m(py), 0 };
    if (!ec_mul(R, cG).inf) { fprintf(stderr, "curve %d: [r]G != O\n", ci); exit(3); }
    PT phiG = { mm(cG.x, OM_M), cG.y, 0 };
    PT lamG = ec_mul(lam, cG);
    if (phiG.x != lamG.x || phiG.y != lamG.y) { fprintf(stderr, "curve %d: phi!=lam\n", ci); exit(3); }
    PT phi2G = { mm(cG.x, OM2_M), cG.y, 0 };
    PT lam2G = ec_mul(lam2, cG);
    if (phi2G.x != lam2G.x || phi2G.y != lam2G.y) { fprintf(stderr, "curve %d: phi2!=lam2\n", ci); exit(3); }

    /* deterministic jump table per (curve, J), closed under mu_6 = {+-1,+-lam,+-lam2}:
       draw ceil(J/6) base scalars, emit the six unit images, truncate to J. */
    rng_state = seed ^ (0xD1B54A32D192ED03ULL + J * 0x9E3779B97F4A7C15ULL);
    u64 lim = (1ULL << 63) - ((1ULL << 63) % R);
    {
        u64 nb = (J + 5) / 6;
        u64 base[4096];
        for (u64 i = 0; i < nb; i++) {
            u64 v;
            do { v = rng_next(); } while (v >= lim);
            base[i] = v % R;
        }
        static const int sgn6[6] = {1,-1,1,-1,1,-1};
        static const int pw6[6] = {0,0,1,1,2,2};
        u64 idx = 0;
        for (u64 i = 0; i < nb && idx < J; i++) {
            for (int s = 0; s < 6 && idx < J; s++) {
                u64 v = pw6[s] == 0 ? base[i] : (pw6[s] == 1 ? LAM : LAM2);
                JT[idx] = sgn6[s] > 0 ? v : (R - v) % R;
                idx++;
            }
        }
        for (u64 i = 0; i < J; i++) JPT[i] = ec_mul(JT[i], cG);
    }
    tab_init(1ULL << 12);

    u64 nq = ninst < 4096 ? ninst : 4096;
    for (u64 i = 0; i < nq; i++) { cQ[i].x = to_m(qx[i]); cQ[i].y = to_m(qy[i]); cQ[i].inf = 0; }
    for (u64 i = 0; i < ninst; i++) run_instance(ci, i, seed, cG, cQ[i]);
    tab_free();
}

static void init_uinv(void) {
    for (int i = 0; i < 6; i++) UINV6[i] = inv_mod(unit_scalar(i), R);
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: walk curves J DB out [budget_factor]\n"); return 2; }
    J = strtoull(argv[2], 0, 10);
    DBITS = strtoull(argv[3], 0, 10);
    DPMASK = (1ULL << DBITS) - 1;
    CAPSTEPS = 8ULL << DBITS;
    if (argc >= 6) budget_factor = strtoull(argv[5], 0, 10);
    long firstc = argc >= 7 ? strtol(argv[6], 0, 10) : 0;
    long lastc  = argc >= 8 ? strtol(argv[7], 0, 10) : 1L << 30;
    if (argc >= 9) NUNITS = atoi(argv[8]);
    if (argc >= 10) HASHDP = atoi(argv[9]);
    if (J > JMAX) { fprintf(stderr, "J too large\n"); return 2; }

    FILE *f = fopen(argv[1], "r");
    if (!f) { perror("curves"); return 2; }
    init_uinv();
    g_out = fopen(argv[4], "w");
    if (!g_out) { perror("out"); return 2; }

    char line[4096];
    u64 qx[4096], qy[4096];
    int have_curve = 0, ci = -1, qi = 0;
    u64 ninst = 0;
    u64 cp, cb, cr, cpx, cpy, clam, clam2, com, cseed;
    while (fgets(line, sizeof line, f)) {
        if (line[0] == 'C') {
            if (have_curve && ci >= firstc && ci < lastc)
                run_curve(ci, cp, cb, cr, cpx, cpy, clam, clam2, com, ninst, cseed, qx, qy);
            sscanf(line, "C %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu",
                   &cp, &cb, &cr, &cpx, &cpy, &clam, &clam2, &com, &ninst, &cseed);
            ci++; qi = 0; have_curve = 1;
        } else if (line[0] == 'Q') {
            sscanf(line, "Q %llu %llu", &qx[qi], &qy[qi]);
            qi++;
        }
    }
    if (have_curve && ci >= firstc && ci < lastc)
        run_curve(ci, cp, cb, cr, cpx, cpy, clam, clam2, com, ninst, cseed, qx, qy);
    fclose(f);
    fclose(g_out);
    return 0;
}
