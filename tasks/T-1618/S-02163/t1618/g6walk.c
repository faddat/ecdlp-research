/* T-1618: G6 class walk DP density x jump-table-size interaction. Fresh stdlib C implementation.
 * Curve E: y^2 = x^3 + b over F_p, p = 1 mod 3, subgroup <P> of prime order r, r = 1 mod 6.
 * alpha: (x,y) -> (w x, -y), w^3 = 1 mod p, w != 1; alpha^3 = -1; alpha acts on E[r] as
 * multiplication by lambda (primitive 6th root mod r).
 * Canonical orbit rep: min over x, w x, w^2 x; tie in x broken by min y; sigma in 0..5 is the
 * exponent with canonical point = alpha^sigma Q; scalar coefficient c (point = [c]P) updates
 * c <- lambda^sigma c.
 * Phase A: trail from Q (c = n_true), DPs stored, stops at self-collision or length cap.
 * Phase B: trails from random starts; on DP hit in table, invariant cc = lambda^k n, k unknown
 * in 0..5: test 6 candidates with [n]P == Q. Phase-B trail cap 8*2^DB -> censored, restart B.
 * Jump index: hash(x) mod J; hash-reseed escape on lag-window (L=4) DP repeat; trail2 censored
 * trails and restarts counted; additions count every walk step of both phases.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;

static u64 res_n_dbg = 0;
typedef struct {
    u64 p, b, r, w, lam, J;
    u64 Px, Py, Qx, Qy;
    u64 *jx, *jy, *ju, *jv;
} ctx;

static u64 modinv(u64 a, u64 r) {
    if (!a) return 0;
    int64_t t = 0, nt = 1, rr = (int64_t)r, nr = (int64_t)(a % r);
    while (nr) {
        int64_t q = rr / nr, tmp;
        tmp = t - q * nt; t = nt; nt = tmp;
        tmp = rr - q * nr; rr = nr; nr = tmp;
    }
    if (rr != 1) return 0;
    if (t < 0) t += (int64_t)r;
    return (u64)t;
}
#define MULMOD(a, b, p) ((u64)(((u128)(a) * (b)) % (p)))
static inline u64 fadd(u64 x, u64 p) { x += p; if (x >= p) x -= p; return x; }

#define fsub(x, y, p) ((y) < (x) ? (x) - (y) : (x) + (p) - (y))
static inline u64 fsub2(u64 x, u64 y, u64 p) { return y < x ? x - y : x + p - y; }
static inline u64 fsub3(u64 x, u64 p) { return x < p ? x + p - p : x - p; }

static int ec_add(const ctx *c, u64 x1, u64 y1, u64 x2, u64 y2, u64 *x3, u64 *y3) {
    u64 p = c->p;
    if (x1 == x2 && y1 != y2 && ((y1 + p - y2) % p) == 0) return 0;
    u64 l;
    if (x1 == x2 && y1 == y2)
        l = MULMOD(MULMOD(3, MULMOD(x1, x1, p), p), modinv((2 * y1) % p, p), p);
    else
        l = MULMOD(fsub(y2, y1, p), modinv(fsub(x2, x1, p), p), p);
    u64 xr = fsub(fsub(MULMOD(l, l, p), x1, p), x2, p);
    u64 yr = fsub(MULMOD(l, fsub(x1, xr, p), p), y1, p);
    *x3 = xr; *y3 = yr; return 1;
}

static void ec_mul(const ctx *c, u64 k, u64 x, u64 y, u64 *ox, u64 *oy, int *oinf) {
    u64 rx = 0, ry = 0; int rinf = 1;
    u64 bx = x, by = y;
    while (k) {
        if (k & 1) {
            if (rinf) { rx = bx; ry = by; rinf = 0; }
            else if (!ec_add(c, rx, ry, bx, by, &rx, &ry)) rinf = 1;
        }
        k >>= 1;
        if (k && !ec_add(c, bx, by, bx, by, &bx, &by)) break;
    }
    *ox = rx; *oy = ry; *oinf = rinf;
}
static int ec_eq(const ctx *c, u64 x1, u64 y1, u64 x2, u64 y2) {
    return x1 == x2 && y1 == y2;
}

static inline u64 h64(u64 x) {
    u64 z = x + 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

typedef struct { u64 *key, *va, *vb; unsigned char *used; int bits; u64 mask, count; } table;
static void t_init(table *T, int bits) {
    T->bits = bits; T->mask = (1ULL << bits) - 1; T->count = 0;
    T->key = calloc(1ULL << bits, 8); T->va = calloc(1ULL << bits, 8); T->vb = calloc(1ULL << bits, 8);
    T->used = calloc(1ULL << bits, 1);
    if (!T->key || !T->va || !T->used) { fprintf(stderr, "oom\n"); exit(1); }
}
static void t_reset(table *T) { memset(T->used, 0, 1ULL << T->bits); T->count = 0; }
static void t_free(table *T) { free(T->key); free(T->va); free(T->vb); free(T->used); }
static void t_put(table *T, u64 k, u64 a, u64 b) {
    u64 i = h64(k) & T->mask;
    while (T->used[i]) { if (T->key[i] == k) return; i = (i + 1) & T->mask; }
    T->used[i] = 1; T->key[i] = k; T->va[i] = a; T->vb[i] = b; T->count++;
}
static int t_get(table *T, u64 k, u64 *a, u64 *b) {
    u64 i = h64(k) & T->mask;
    while (T->used[i]) { if (T->key[i] == k) { *a = T->va[i]; *b = T->vb[i]; return 1; } i = (i + 1) & T->mask; }
    return 0;
}

static u64 sigma_of(const ctx *c, u64 x, u64 y) {
    u64 p = c->p;
    u64 x1 = MULMOD(c->w, x, p), x2 = MULMOD(c->w, x1, p);
    u64 best = x; int bi = 0;
    if (x1 < best) { best = x1; bi = 1; }
    if (x2 < best) { best = x2; bi = 2; }
    u64 yA = (bi & 1) ? (p - y) % p : y;
    u64 yB = (p - yA) % p;
    return (yA <= yB) ? (u64)bi : (u64)(bi + 3);
}

typedef struct {
    int solved, censored;
    u64 additions, dp_seen, esc_total, esc_lag[5], restarts, table_max, found, ok, hits, recover_fail;
} result;

/* canonicalize (qx,qy,cc) in place; returns number of steps (=1 walk step including the jump) */
static u64 g_dbg = 0;
static void canon2(const ctx *c, u64 *qx, u64 *qy, u64 *ca, u64 *cb) {
    u64 s = sigma_of(c, *qx, *qy);
    if (g_dbg < 12 || (g_dbg >= 1000 && g_dbg < 1024)) { fprintf(stderr, "canon in x=%llu y=%llu -> s=%llu out=%llu\n", (unsigned long long)*qx, (unsigned long long)*qy, (unsigned long long)s, (unsigned long long)((s&1)?(c->p-*qy)%c->p:*qy)); g_dbg++; }
    u64 xc = *qx;
    for (u64 i = 0; i < (s % 3); i++) xc = MULMOD(c->w, xc, c->p);
    *qy = (s & 1) ? (c->p - *qy) % c->p : *qy;
    *qx = xc;
    for (u64 i = 0; i < s; i++) { *ca = MULMOD(*ca, c->lam, c->r); *cb = MULMOD(*cb, c->lam, c->r); }
}

static int try_recover(const ctx *c, u64 a1, u64 b1, u64 a2, u64 b2, u64 *out) {
    u64 den = (b1 + c->r - b2) % c->r;
    if (den == 0) return 0;
    u64 num = (a2 + c->r - a1) % c->r;
    u64 k = MULMOD(num, modinv(den, c->r), c->r);
    u64 vx, vy; int vinf;
    ec_mul(c, k, c->Px, c->Py, &vx, &vy, &vinf);
    if (!vinf && ec_eq(c, vx, vy, c->Qx, c->Qy)) { *out = k; return 1; }
    if (getenv("G6DBG")) {
        u64 lhs = (a1 + MULMOD(b1, res_n_dbg, c->r)) % c->r;
        u64 rhs = (a2 + MULMOD(b2, res_n_dbg, c->r)) % c->r;
        fprintf(stderr, "REFAIL a1=%llu b1=%llu a2=%llu b2=%llu lhs-rhs=%llu n=%llu\n",
                (unsigned long long)a1, (unsigned long long)b1, (unsigned long long)a2, (unsigned long long)b2,
                (unsigned long long)((lhs + c->r - rhs) % c->r), (unsigned long long)res_n_dbg);
    }
    return 0;
}

static void solve(const ctx *c, u64 n_true, int DB, result *res, u64 seed) {
    res_n_dbg = n_true;
    memset(res, 0, sizeof(*res));
    u64 expected = (u64)(3.0 * sqrt((double)c->r) / (double)(1ULL << DB)) + 128;
    int tb = 10; while ((1ULL << tb) < 2 * expected) tb++;
    if (tb > 22) tb = 22;
    table T; t_init(&T, tb);
    u64 trail_cap = 8ULL << DB;
    u64 lag[16] = {0}; int lag_n = 0;
    u64 inv_lam = modinv(c->lam, c->r);
    (void)inv_lam;

    fprintf(stderr, "SOLVE enter seed=%llu DB=%d j0=%llu,%llu j1=%llu,%llu\n", (unsigned long long)seed, DB,
        c->jx[0], c->jy[0], c->jx[1], c->jy[1]);
    { u64 sx, sy; int si = ec_add(c, c->Qx, c->Qy, c->jx[0], c->jy[0], &sx, &sy);
      fprintf(stderr, "TESTADD inf=%d nx=%llu ny=%llu oncurve=%d\n", si, (unsigned long long)sx, (unsigned long long)sy,
        (int)(MULMOD(sy, sy, c->p) == ((MULMOD(sx, MULMOD(sx, sx, c->p), c->p) + c->b) % c->p))); }
    /* ---- phase A: Q-trail (with lag-window cycle escape) ---- */
    u64 qx = c->Qx, qy = c->Qy, ca = 0, cb = 1;
    u64 steps = 0;
    u64 alag[16] = {0}; int alag_n = 0; u64 aesc = 0; int aesc_pending = 0;
    u64 acap = 8 * (u64)sqrt((double)c->r) + 4096;
    int frozen_printed = 0;
    for (;;) {
        canon2(c, &qx, &qy, &ca, &cb);
        res->additions++; steps++;
        { int ad = 0;
          int alim = alag_n < 16 ? alag_n : 16;
          for (int i = 0; i < alim; i++) if (alag[(alag_n - 1 - i) & 15] == qx) { ad = i + 1; break; }
          if (ad) { aesc_pending = 1; aesc++; res->esc_total++; res->esc_lag[ad > 4 ? 4 : ad]++;
            if (getenv("G6DBG") && aesc < 10) fprintf(stderr, "A-ESC step=%llu ad=%d qx=%llu\n", (unsigned long long)steps, ad, qx); }
          alag[alag_n++ & 15] = qx;
          if (!ad && (qx & ((1ULL << DB) - 1)) == 0) {
            u64 a1, b1t;
            if (t_get(&T, qx, &a1, &b1t)) { break; }       /* self-collision: A done */
            t_put(&T, qx, ca, cb);
            res->dp_seen++;
          } }
        if (getenv("G6DBG2") && steps <= 3000) fprintf(stderr, "A %llu qx=%llu\n", (unsigned long long)steps, qx);
        if (getenv("G6DBG") && (steps & 0xFFFFF) == 0) fprintf(stderr, "A step=%llu qx=%llu table=%llu dp=%llu\n", (unsigned long long)steps, qx, (unsigned long long)T.count, (unsigned long long)res->dp_seen);
        if (steps > acap) break;
        u64 idx = aesc_pending ? h64(qx ^ (++aesc * 0xA24BAED4963EE407ULL)) % c->J : h64(qx) % c->J;
        aesc_pending = 0;
        ca = (ca + c->ju[idx]) % c->r; cb = (cb + c->jv[idx]) % c->r;
        u64 nx, ny;
        if (!ec_add(c, qx, qy, c->jx[idx], c->jy[idx], &nx, &ny)) break;
        if (getenv("G6DBG") && MULMOD(ny, ny, c->p) != fsub2(MULMOD(nx, MULMOD(nx, nx, c->p), c->p), c->b, c->p) && !frozen_printed) {
            fprintf(stderr, "OFF CURVE at step=%llu nx=%llu ny=%llu\n", (unsigned long long)steps, nx, ny);
            frozen_printed = 2;
        }
        u64 prevx = qx;
        qx = nx; qy = ny;
        if (getenv("G6DBG") && qx == prevx && !frozen_printed) { fprintf(stderr, "FREEZE at step=%llu qx=%llu qy=%llu idx=%llu jx=%llu jy=%llu\n", (unsigned long long)steps, prevx, qy, (unsigned long long)idx, c->jx[idx], c->jy[idx]); frozen_printed = 1; }
    }
    if (T.count > res->table_max) res->table_max = T.count;
    fprintf(stderr, "PA done additions=%llu table=%llu\n", (unsigned long long)res->additions, (unsigned long long)T.count);

    /* ---- phase B ---- */
    u64 esc_ctr = 0;
    u64 bx, by; int binf;
    for (;;) {
        u64 c0 = h64(seed * 0x2545F4914F6CDD1DULL + res->restarts * 0x9E3779B97F4A7C15ULL + 12345) % c->r;
        u64 d0 = h64(seed * 517 + res->restarts * 9176 + 55) % c->r;
        res->restarts++;
        if (!c0) c0 = 1;
        { /* start point [c0]P + [d0]Q */
          u64 ex, ey, fx, fy; int einf, finf2, binf2;
          ec_mul(c, c0, c->Px, c->Py, &ex, &ey, &einf);
          ec_mul(c, d0, c->Qx, c->Qy, &fx, &fy, &finf2);
          if (einf) { bx = fx; by = fy; binf2 = finf2; }
          else if (finf2) { bx = ex; by = ey; binf2 = einf; }
          else binf2 = !ec_add(c, ex, ey, fx, fy, &bx, &by);
          if (binf2) continue;
        }
        ca = c0; cb = d0; steps = 0; lag_n = 0; memset(lag, 0, sizeof(lag)); (void)lag_n; if (getenv("G6DBG") && res->restarts <= 2) g_dbg = 1000;
        int esc_pending = 0;
        int done = 0;
        while (!done) {
            canon2(c, &bx, &by, &ca, &cb);
            if (getenv("G6DBG") && res->restarts <= 2 && steps < 12) fprintf(stderr, "step %llu bx=%llu DP=%d lag_n=%d\n", (unsigned long long)steps, bx, (int)((bx & ((1ULL << DB) - 1)) == 0), lag_n);
            res->additions++;
            { int lagdist = 0;
              int llim = lag_n < 16 ? lag_n : 16;
              for (int i = 0; i < llim; i++) if (lag[(lag_n - 1 - i) & 15] == bx) { lagdist = i + 1; break; }
              if (lagdist) {
                    res->esc_total++; res->esc_lag[lagdist > 4 ? 4 : lagdist]++;
                    esc_pending = 1; esc_ctr++;
              }
              lag[lag_n++ & 15] = bx;
              if (!lagdist && (bx & ((1ULL << DB) - 1)) == 0) {
                    u64 a1, b1t;
                    if (t_get(&T, bx, &a1, &b1t)) {
                        res->hits++;
                        if (try_recover(c, a1, b1t, ca, cb, &res->found)) { res->solved = 1; res->ok = 1; done = 1; }
                        else res->recover_fail++;
                    } else {
                        t_put(&T, bx, ca, cb);
                    }
                    res->dp_seen++;
              } }
            if (done) break;
            if (++steps > trail_cap) { res->censored++; break; }
            u64 idx = esc_pending ? h64(bx ^ (esc_ctr * 0xD1B54A32D192ED03ULL)) % c->J
                                  : h64(bx) % c->J;
            esc_pending = 0;
            ca = (ca + c->ju[idx]) % c->r; cb = (cb + c->jv[idx]) % c->r;
            u64 nx, ny;
            if (!ec_add(c, bx, by, c->jx[idx], c->jy[idx], &nx, &ny)) { res->censored++; break; }
            bx = nx; by = ny;
        }
        if (res->solved) break;
        /* safety: give up after too many restarts */
        if (res->restarts > 4000) break;
    }
    fprintf(stderr, "SOLVE exit hits=%llu recfail=%llu restarts=%llu\n", (unsigned long long)res->hits, (unsigned long long)res->recover_fail, (unsigned long long)res->restarts);
    t_free(&T);
}

static void build_jumps(ctx *c, u64 seed) {
    c->jx = malloc(c->J * 8); c->jy = malloc(c->J * 8); c->ju = malloc(c->J * 8); c->jv = malloc(c->J * 8);
    for (u64 i = 0; i < c->J; i++) {
        u64 u = h64(seed * 31 + i * 0x9E3779B97F4A7C15ULL + 7) % c->r;
        if (!u) u = 1;
        int inf;
        ec_mul(c, u, c->Px, c->Py, &c->jx[i], &c->jy[i], &inf);
        while (inf) { u = h64(u + i + 99) % c->r; if (!u) u = 1;
            ec_mul(c, u, c->Px, c->Py, &c->jx[i], &c->jy[i], &inf); }
        u64 v = h64(seed * 77 + i * 0xD1B54A32D192ED03ULL + 91) % c->r; if (!v) v = 1;
        c->ju[i] = u; c->jv[i] = v;
        { u64 ex, ey, fx, fy; int e1, f1;
          ec_mul(c, v, c->Qx, c->Qy, &fx, &fy, &f1);
          if (!f1) { if (!ec_add(c, c->jx[i], c->jy[i], fx, fy, &c->jx[i], &c->jy[i])) { /* O: reseed */ u = h64(u*3+i+5) % c->r; if(!u) u=1; ec_mul(c, u, c->Px, c->Py, &c->jx[i], &c->jy[i], &e1); c->jv[i] = 0; } }
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: %s instfile first last J DB outcsv\n", argv[0]); return 1; }
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror("instfile"); return 1; }
    int first = atoi(argv[2]), last = atoi(argv[3]);
    u64 J = strtoull(argv[4], 0, 10);
    int DB = atoi(argv[5]);
    FILE *out = fopen(argv[6], "w");
    fprintf(out, "id,J,DB,additions,dp_seen,table_max,esc_total,esc1,esc2,esc3,esc4,restarts,found,n_true,solved,censored\n");
    char line[4096]; int idx = -1;
    ctx c; memset(&c, 0, sizeof(c));
    u64 n_true = 0; char id[64] = "";
    c.J = J;
    while (fgets(line, sizeof(line), f)) {
        if (strncmp(line, "#I", 2) == 0) {
            if (idx >= first && idx < last && c.p) {
                result res;
                build_jumps(&c, (u64)(idx * 7919 + (int)J));
                solve(&c, n_true, DB, &res, (u64)(idx * 7919 + DB * 131 + (int)J * 17));
                fprintf(out, "%s,%llu,%d,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%d,%d\n",
                        id, (unsigned long long)J, DB,
                        (unsigned long long)res.additions, (unsigned long long)res.dp_seen,
                        (unsigned long long)res.table_max, (unsigned long long)res.esc_total,
                        (unsigned long long)res.esc_lag[1], (unsigned long long)res.esc_lag[2],
                        (unsigned long long)res.esc_lag[3], (unsigned long long)res.esc_lag[4],
                        (unsigned long long)res.restarts, (unsigned long long)res.found,
                        (unsigned long long)n_true, res.solved, res.censored);
                fflush(out);
                free(c.jx); free(c.jy);
            }
            idx++;
            if (idx >= last) break;
            {
                u64 wtmp;
                if (sscanf(line, "#I %63s %llu %llu %llu %llu %llu %llu %llu %llu %llu",
                           id, &c.p, &c.b, &c.r, &wtmp, &c.lam, &c.Px, &c.Py, &c.Qx, &c.Qy) != 10) {
                    fprintf(stderr, "bad instance line %d\n", idx); return 1;
                }
                c.w = wtmp;
            }
            n_true = 0;
            continue;
        }
        if (strncmp(line, "#n", 2) == 0) { n_true = strtoull(line + 2, 0, 10); continue; }
    }
    fclose(f); fclose(out);
    return 0;
}
