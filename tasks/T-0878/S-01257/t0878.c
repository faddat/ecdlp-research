// DP r-adding rho: plain / negation-map / x-only Vieta branch rule, with and without 2-cycle escape.
// usage: t0878 curves.txt solves nthreads seed > out.txt   (curves line: bits p a b N Px Py)
// Output lines: "S bits ci variant solved ops adds n Qx Qy_parity" and "T bits ci twistfrac_control census_onE"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef unsigned long u64; typedef long i64; typedef unsigned __int128 u128;
typedef struct { int bits; u64 p, a, b, N, Px, Py; } Curve; static Curve C[32]; static int nC;
static inline u64 mulm(u64 x, u64 y, u64 m) { return (u64)((u128)x * y % m); }
static u64 inv(u64 a, u64 m) { i64 t = 0, nt = 1, r = m, nr = a % m; while (nr) { i64 q = r / nr, tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; } if (t < 0) t += m; return (u64)t; }
typedef struct { u64 x, y; int inf; } Pt;
static Pt padd(const Curve *c, Pt P, Pt Q) {
  if (P.inf) return Q; if (Q.inf) return P; u64 p = c->p, l;
  if (P.x == Q.x) { if ((P.y + Q.y) % p == 0) { Pt O = {0, 0, 1}; return O; } l = mulm((3 * mulm(P.x, P.x, p) + c->a) % p, inv(2 * P.y % p, p), p); }
  else l = mulm((Q.y + p - P.y) % p, inv((Q.x + p - P.x) % p, p), p);
  u64 x3 = (mulm(l, l, p) + 2 * p - P.x - Q.x) % p, y3 = (mulm(l, (P.x + p - x3) % p, p) + p - P.y) % p; Pt R = {x3, y3, 0}; return R; }
static Pt pmul(const Curve *c, u64 k, Pt P) { Pt R = {0, 0, 1}; while (k) { if (k & 1) R = padd(c, R, P); P = padd(c, P, P); k >>= 1; } return R; }
static inline u64 rnd(u64 *s) { u64 x = *s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; *s = x; return x * 0x2545F4914F6CDD1DULL; }
#define L 32
#define NT 16
enum { PLAIN, NEG_RAW, NEG_ESC, XON_RAW, XON_ESC, NV };
static const char *VN[NV] = {"plain", "neg_raw", "neg_esc", "xonly_raw", "xonly_esc"};
typedef struct { u64 x, y, a, b; } St;
typedef struct { const Curve *c; Pt T[L]; u64 s[L]; int var; u64 adds; } Ctx;
static inline int jx(u64 x) { return (int)((x * 0x9E3779B97F4A7C15ULL) >> 59); }  // 5 bits = 32 jumps
// one step from state R; returns 0 if hit infinity (caller restarts trail)
static int step(Ctx *cx, St *R) {
  const Curve *c = cx->c; u64 N = c->N, p = c->p; int j = jx(R->x); Pt P = {R->x, R->y, 0};
  if (cx->var == XON_RAW || cx->var == XON_ESC) {
    Pt S1 = padd(c, P, cx->T[j]); Pt Tn = cx->T[j]; Tn.y = (p - Tn.y) % p; Pt S2 = padd(c, P, Tn); cx->adds += 2;
    if (S1.inf || S2.inf) return 0;
    if (S2.x < S1.x) { R->x = S2.x; R->y = S2.y; R->a = (R->a + N - cx->s[j]) % N; } else { R->x = S1.x; R->y = S1.y; R->a = (R->a + cx->s[j]) % N; }
    return 1; }
  Pt S = padd(c, P, cx->T[j]); cx->adds++; if (S.inf) return 0;
  R->x = S.x; R->y = S.y; R->a = (R->a + cx->s[j]) % N;
  if (cx->var != PLAIN && R->y > (p - 1) / 2) { R->y = p - R->y; R->a = (N - R->a) % N; R->b = (N - R->b) % N; }
  return 1; }
typedef struct { u64 *x, *a, *b, *y; u64 mask; } Tab;
typedef struct { int bits, ci, var; u64 seed; } Job;
typedef struct { int solved; u64 ops, adds, n, qx, qy; } Res;
static void run(const Job *jb, Res *out) {
  const Curve *c = &C[jb->ci]; u64 N = c->N, p = c->p, rs = jb->seed | 1; for (int i = 0; i < 5; i++) rnd(&rs);
  Ctx cx; cx.c = c; cx.var = jb->var; cx.adds = 0; Pt P = {c->Px, c->Py, 0};
  for (int j = 0; j < L; j++) { cx.s[j] = 1 + rnd(&rs) % (N - 1); cx.T[j] = pmul(c, cx.s[j], P); }
  u64 n = 1 + rnd(&rs) % (N - 1); Pt Q = pmul(c, n, P);
  double sq = sqrt((double)N); int d = (int)(log2(sq)) - 4 - 3; if (d < 1) d = 1;   // DP prob 2^-d
  u64 cap = (u64)(60 * sq), maxwalk = (u64)(20.0 * pow(2.0, d));
  u64 tsz = 1 << 20, tmask = tsz - 1; u64 *tx = calloc(tsz, 8), *ta = malloc(tsz * 8), *tb = malloc(tsz * 8), *ty = malloc(tsz * 8);
  St tr[NT], pv1[NT]; u64 len[NT]; int hist[NT];
  #define START(k) do { u64 a0 = rnd(&rs) % N, b0 = 1 + rnd(&rs) % (N - 1); Pt S = padd(c, pmul(c, a0, P), pmul(c, b0, Q)); if (S.inf) { a0 = 1; b0 = 1; S = padd(c, P, Q); } \
    tr[k].x = S.x; tr[k].y = S.y; tr[k].a = a0; tr[k].b = b0; if (cx.var != PLAIN && cx.var != XON_RAW && cx.var != XON_ESC && tr[k].y > (p-1)/2) { tr[k].y = p - tr[k].y; tr[k].a = (N - a0) % N; tr[k].b = (N - b0) % N; } len[k] = 0; hist[k] = 0; } while (0)
  for (int k = 0; k < NT; k++) START(k);
  u64 ops = 0; out->solved = 0;
  while (ops < cap && !out->solved) {
    for (int k = 0; k < NT && !out->solved; k++) {
      St R = tr[k]; St prev = tr[k];
      if (!step(&cx, &R)) { START(k); ops++; continue; }
      ops++; len[k]++;
      if ((cx.var == NEG_ESC || cx.var == XON_ESC) && hist[k] >= 1 && R.x == pv1[k].x) {   // 2-cycle (same x two steps ago)
        St m = (R.x < prev.x) ? R : prev; int j2 = (jx(m.x) + 1) % L; Pt Pm = {m.x, m.y, 0}; Pt S = padd(c, Pm, cx.T[j2]); cx.adds++;
        if (S.inf) { START(k); continue; }
        m.x = S.x; m.y = S.y; m.a = (m.a + cx.s[j2]) % N;
        if (cx.var == NEG_ESC && m.y > (p - 1) / 2) { m.y = p - m.y; m.a = (N - m.a) % N; m.b = (N - m.b) % N; }
        R = m; hist[k] = 0; }
      else { pv1[k] = tr[k]; hist[k] = 1; }
      tr[k] = R;
      if (((R.x * 0x9E3779B97F4A7C15ULL) >> (64 - d)) == 0) {   // distinguished point
        u64 h = (R.x * 0xD6E8FEB86659FD93ULL >> 20) & tmask;
        while (tx[h] && tx[h] != R.x + 1) h = (h + 1) & tmask;
        if (!tx[h]) { tx[h] = R.x + 1; ta[h] = R.a; tb[h] = R.b; ty[h] = R.y; }
        else if (!(ta[h] == R.a && tb[h] == R.b)) {
          u64 cand[2]; int nc = 0; u64 db = (R.b + N - tb[h]) % N, sb = (R.b + tb[h]) % N;
          if (db) cand[nc++] = mulm((ta[h] + N - R.a) % N, inv(db, N), N);
          if (sb) cand[nc++] = mulm((N - (ta[h] + R.a) % N) % N, inv(sb, N), N);
          for (int q = 0; q < nc; q++) { Pt V = pmul(c, cand[q], P); if (!V.inf && V.x == Q.x && V.y == Q.y) { out->solved = 1; out->n = cand[q]; break; } }
        }
        START(k);
      } else if (len[k] > maxwalk) START(k);
    }
  }
  out->ops = ops; out->adds = cx.adds; out->qx = Q.x; out->qy = Q.y & 1; free(tx); free(ta); free(tb); free(ty);
  if (out->solved && out->n != n) { Pt V = pmul(c, out->n, P); if (V.x != Q.x) out->solved = 0; }
}
static Job *jobs; static Res *res; static int nj, nxt; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static void *worker(void *a) { for (;;) { pthread_mutex_lock(&mu); int i = nxt++; pthread_mutex_unlock(&mu); if (i >= nj) return 0; run(&jobs[i], &res[i]); } }
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r"); int solves = atoi(argv[2]), nth = atoi(argv[3]); u64 seed = strtoull(argv[4], 0, 10); Curve c;
  while (fscanf(f, "%d %lu %lu %lu %lu %lu %lu", &c.bits, &c.p, &c.a, &c.b, &c.N, &c.Px, &c.Py) == 7) C[nC++] = c;
  jobs = malloc(sizeof(Job) * nC * NV * solves); res = calloc(nC * NV * solves, sizeof(Res)); u64 s = seed;
  for (int ci = 0; ci < nC; ci++) for (int v = 0; v < NV; v++) for (int i = 0; i < solves; i++) { s = s * 6364136223846793005ULL + 1442695040888963407ULL; Job j = {C[ci].bits, ci, v, s}; jobs[nj++] = j; }
  pthread_t th[64]; for (int i = 0; i < nth; i++) pthread_create(&th[i], 0, worker, 0); for (int i = 0; i < nth; i++) pthread_join(th[i], 0);
  for (int i = 0; i < nj; i++) printf("S %d %d %d %d %lu %lu %lu %lu %lu\n", jobs[i].bits, jobs[i].ci, jobs[i].var, res[i].solved, res[i].ops, res[i].adds, res[i].n, res[i].qx, res[i].qy);
  // twist census and naive x-line control walk (random x-line map, not group-compatible)
  for (int ci = 0; ci < nC; ci++) { Curve *cc = &C[ci]; u64 p = cc->p, rs = seed + ci * 77 + 1; u64 tw = 0, tot = 200000, x = rnd(&rs) % p; u64 ons = 0;
    for (u64 t = 0; t < tot; t++) { u64 rhs = (mulm(mulm(x, x, p), x, p) + mulm(cc->a, x, p) + cc->b) % p;
      u64 e = 1, bb = rhs, ex = (p - 1) / 2; while (ex) { if (ex & 1) e = mulm(e, bb, p); bb = mulm(bb, bb, p); ex >>= 1; }
      if (rhs != 0 && e != 1) tw++; else ons++;
      x = (mulm(x, x, p) + 1 + (rnd(&rs) % 31)) % p; }
    printf("T %d %d %lu %lu %lu\n", cc->bits, ci, tw, tot, (cc->N - 1) / 2); }
  return 0; }
