// Class-walk shared-table experiment on toy prime-order curves (G_2: +-1 ; G_6: +-1, phi).
// usage: walk curves.txt batches nthreads seed > out.txt
// curves.txt line: bits fam(0 gen,1 cm) p a b N Px Py beta lam
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef unsigned long u64; typedef long i64; typedef uint32_t u32;

typedef struct { int bits, fam; u64 p, a, b, N, Px, Py, beta, lam; } Curve;
static Curve C[64]; static int nC;

static inline u64 mulm(u64 x, u64 y, u64 m) { return (x * y) % m; }
static u64 inv(u64 a, u64 m) { i64 t = 0, nt = 1, r = m, nr = a % m; while (nr) { i64 q = r / nr, tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; } if (t < 0) t += m; return (u64)t; }

typedef struct { u64 x, y; int inf; } Pt;
static inline Pt padd(const Curve *c, Pt P, Pt Q) {
  if (P.inf) return Q; if (Q.inf) return P;
  u64 p = c->p, l;
  if (P.x == Q.x) {
    if ((P.y + Q.y) % p == 0) { Pt O = {0, 0, 1}; return O; }
    l = mulm((3 * mulm(P.x, P.x, p) + c->a) % p, inv(2 * P.y % p, p), p);
  } else {
    l = mulm((Q.y + p - P.y) % p, inv((Q.x + p - P.x) % p, p), p);
  }
  u64 x3 = (mulm(l, l, p) + 2 * p - P.x - Q.x) % p;
  u64 y3 = (mulm(l, (P.x + p - x3) % p, p) + p - P.y) % p;
  Pt R = {x3, y3, 0}; return R;
}
static Pt pmul(const Curve *c, u64 k, Pt P) { Pt R = {0, 0, 1}; while (k) { if (k & 1) R = padd(c, R, P); P = padd(c, P, P); k >>= 1; } return R; }

static inline u64 rng_next(u64 *s) { u64 x = *s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; *s = x; return x * 0x2545F4914F6CDD1DULL; }

// canonical representative of class of R=(x,y) with scalars (a,b): min packed key over images
typedef struct { u64 x, y, key, a, b; } Rep;
static inline Rep canon(const Curve *c, u64 x, u64 y, u64 a, u64 b) {
  u64 p = c->p, N = c->N;
  Rep best; best.key = ~0ULL; best.x = 0; best.y = 0; best.a = best.b = 0;
  int K = c->fam ? 3 : 1; u64 lk = 1, xk = x;
  for (int k = 0; k < K; k++) {
    for (int s = 0; s < 2; s++) {
      u64 yy = s ? (p - y) % p : y;
      u64 key = (xk << 32) | yy;
      if (key < best.key) {
        u64 m = s ? (N - lk) % N : lk;
        best.key = key; best.x = xk; best.y = yy; best.a = mulm(a, m, N); best.b = mulm(b, m, N);
      }
    }
    if (c->fam) { xk = mulm(xk, c->beta, p); lk = mulm(lk, c->lam, N); }
  }
  return best;
}

#define L 64
typedef struct { const Curve *c; Pt T[L]; u64 s[L]; int regime; u64 adds; } Ctx; // regime 0 none, 1 esc2, 2 esc_full

static inline int jidx(u64 x) { return (int)(((u32)x * 2654435761u) >> 26); }

typedef struct { Rep h[8]; int n; } Hist;
static inline Rep fwd(Ctx *cx, Rep R, int j) {   // plain class step with explicit jump index
  const Curve *c = cx->c; u64 N = c->N; Pt P = {R.x, R.y, 0};
  Pt S = padd(c, P, cx->T[j]); cx->adds++;
  if (S.inf) { j = (j + 1) % L; S = padd(c, P, cx->T[j]); cx->adds++; }
  return canon(c, S.x, S.y, (R.a + cx->s[j]) % N, R.b);
}
// regime 3: strictly memoryless confluent canonical-max lookahead escape of 2/3/4-cycles.
// From class R look ahead up to 4 plain steps; if the walk returns to R after k in {2,3,4} steps and R has the
// maximum key on that cycle, take branch (j+1) mod L instead. Depends on the current class only.
static inline Rep step3(Ctx *cx, Rep R) {
  int j = jidx(R.x); Rep path[5]; path[0] = R;
  for (int i = 1; i <= 4; i++) path[i] = fwd(cx, path[i - 1], jidx(path[i - 1].x));
  for (int k = 2; k <= 4; k++) {
    if (path[k].key == R.key) {
      int isMax = 1; for (int i = 1; i < k; i++) if (path[i].key > R.key) isMax = 0;
      if (isMax) return fwd(cx, R, (j + 1) % L);
      break;
    }
  }
  return path[1];
}

// advance one step; returns new rep. handles cycle escape.
static inline Rep step(Ctx *cx, Rep R, Hist *H) {
  if (cx->regime == 3) return step3(cx, R);
  const Curve *c = cx->c; u64 N = c->N;
  Pt P = {R.x, R.y, 0};
  int j = jidx(R.x);
  Pt S = padd(c, P, cx->T[j]);
  if (S.inf) { S = padd(c, P, cx->T[(j + 1) % L]); j = (j + 1) % L; Rep Z = canon(c, S.x, S.y, (R.a + cx->s[j]) % N, R.b); return Z; }
  Rep Z = canon(c, S.x, S.y, (R.a + cx->s[j]) % N, R.b);
  if (cx->regime) {
    if (H->n >= 8) { memmove(H->h, H->h + 1, 7 * sizeof(Rep)); H->n = 7; }
    H->h[H->n++] = Z;
    int kmax = cx->regime == 1 ? 2 : 4, kmin = 2;
    for (int k = kmin; k <= kmax; k++) {
      if (H->n > k && H->h[H->n - 1 - k].key == Z.key) {
        // cycle of length k detected: take min-key element, escape with a different jump
        Rep m = Z;
        for (int i = 1; i < k; i++) if (H->h[H->n - 1 - i].key < m.key) m = H->h[H->n - 1 - i];
        int j2 = (jidx(m.x) + 1) % L;
        Pt Pm = {m.x, m.y, 0};
        Pt S2 = padd(c, Pm, cx->T[j2]);
        if (S2.inf) break;
        Rep Z2 = canon(c, S2.x, S2.y, (m.a + cx->s[j2]) % N, m.b);
        H->n = 0; H->h[H->n++] = Z2;
        return Z2;
      }
    }
  }
  return Z;
}

// hash table
typedef struct { u64 *key; u32 *a; u64 mask; } Tab;
static void tab_init(Tab *t, u64 cap) { u64 sz = 1; while (sz < 2 * cap + 16) sz <<= 1; t->key = calloc(sz, 8); t->a = malloc(sz * 4); t->mask = sz - 1; }
static void tab_free(Tab *t) { free(t->key); free(t->a); }
static inline void tab_put(Tab *t, u64 key, u32 a) { u64 i = (key * 0x9E3779B97F4A7C15ULL >> 20) & t->mask; while (t->key[i] && t->key[i] != key) i = (i + 1) & t->mask; if (!t->key[i]) { t->key[i] = key; t->a[i] = a; } }
static inline int tab_get(Tab *t, u64 key, u32 *a) { u64 i = (key * 0x9E3779B97F4A7C15ULL >> 20) & t->mask; while (t->key[i]) { if (t->key[i] == key) { *a = t->a[i]; return 1; } i = (i + 1) & t->mask; } return 0; }

typedef struct { int ci, regime, M, rhoi, batch; u64 seed; } Job;
static const double RHO[6] = {0.25, 0.5, 1, 2, 4, 8};
static const int MS[3] = {1, 4, 16};
typedef struct { int solved, hit1, M; u64 D, steps, adds; int ok; u64 nrec[16], Qx[16], Qy[16]; } Res;

static void run_job(const Job *jb, Res *out) {
  const Curve *c = &C[jb->ci]; u64 N = c->N, p = c->p; u64 rs = jb->seed | 1;
  for (int i = 0; i < 5; i++) rng_next(&rs);
  Ctx cx; cx.c = c; cx.regime = jb->regime; cx.adds = 0;
  Pt P = {c->Px, c->Py, 0};
  for (int j = 0; j < L; j++) { cx.s[j] = 1 + rng_next(&rs) % (N - 1); cx.T[j] = pmul(c, cx.s[j], P); }
  int M = jb->M; double rho = RHO[jb->rhoi];
  u64 W = (u64)ceil(sqrt((double)N));
  u64 D = (u64)ceil(rho * sqrt((double)M * (double)N));
  Tab tab; tab_init(&tab, D);
  u64 steps = 0, built = 0;
  while (built < D) {
    u64 a0 = 1 + rng_next(&rs) % (N - 1); Pt S = pmul(c, a0, P);
    Rep R = canon(c, S.x, S.y, a0, 0); Hist H; H.n = 0;
    u64 len = 0;
    while (built < D && len < W) { tab_put(&tab, R.key, (u32)R.a); built++; len++; R = step(&cx, R, &H); }
  }
  steps = D;
  out->M = M; out->D = D; out->solved = 0; out->hit1 = 0; out->ok = 1;
  u64 cap_total = 60 * W;
  for (int t = 0; t < M; t++) {
    u64 n = 1 + rng_next(&rs) % (N - 1); Pt Q = pmul(c, n, P);
    u64 used = 0; int first = 1, solved = 0;
    while (used < cap_total && !solved) {
      u64 a0 = rng_next(&rs) % N, b0 = 1 + rng_next(&rs) % (N - 1);
      Pt S = padd(c, pmul(c, a0, P), pmul(c, b0, Q)); if (S.inf) continue;
      Rep R = canon(c, S.x, S.y, a0, b0); Hist H; H.n = 0;
      for (u64 len = 0; len < W; len++) {
        u32 a1;
        if (tab_get(&tab, R.key, &a1) && R.b % N) {
          u64 nn = mulm((a1 + N - R.a % N) % N, inv(R.b, N), N);
          Pt V = pmul(c, nn, P);
          if (!V.inf && V.x == Q.x && V.y == Q.y) { solved = 1; used += len; break; }
          else out->ok = 0;  // false collision / failed verification counted as error
        }
        R = step(&cx, R, &H);
        if (len + 1 == W) used += W;
      }
      if (solved) { if (first) out->hit1++; }
      first = 0;
      if (solved) { int k = out->solved++; out->nrec[k] = n; out->Qx[k] = Q.x; out->Qy[k] = Q.y; }
    }
    steps += used;
  }
  out->steps = steps; out->adds = cx.adds; tab_free(&tab); (void)p;
}

static Job *jobs; static Res *res; static int njobs, next_job; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static void *worker(void *arg) { (void)arg; for (;;) { pthread_mutex_lock(&mu); int i = next_job++; pthread_mutex_unlock(&mu); if (i >= njobs) return NULL; run_job(&jobs[i], &res[i]); } }

int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r"); int batches = atoi(argv[2]), nth = atoi(argv[3]); u64 seed = strtoull(argv[4], 0, 10);
  int only_bits = argc > 5 ? atoi(argv[5]) : 0; int only_reg = argc > 6 ? atoi(argv[6]) : 3;
  Curve c;
  while (fscanf(f, "%d %d %lu %lu %lu %lu %lu %lu %lu %lu", &c.bits, &c.fam, &c.p, &c.a, &c.b, &c.N, &c.Px, &c.Py, &c.beta, &c.lam) == 10) C[nC++] = c;
  // curves are ordered bits-major, fam, idx(3): group = (bits,fam), 3 curves each
  int cap = nC / 3 * 3 * 6 * 3 * batches * 3;
  jobs = malloc(sizeof(Job) * cap); res = calloc(cap, sizeof(Res));
  u64 s = seed;
  for (int g = 0; g < nC / 3; g++) {
    if (only_bits && C[3 * g].bits != only_bits) continue;
    for (int reg = only_reg; reg <= only_reg; reg++) for (int mi = 0; mi < 3; mi++) for (int ri = 0; ri < 6; ri++) for (int b = 0; b < batches; b++) {
      Job j = {3 * g + (b % 3), reg, MS[mi], ri, b, s = s * 6364136223846793005ULL + 1442695040888963407ULL}; jobs[njobs++] = j;
    }
  }
  pthread_t th[64]; for (int i = 0; i < nth; i++) pthread_create(&th[i], 0, worker, 0);
  for (int i = 0; i < nth; i++) pthread_join(th[i], 0);
  for (int i = 0; i < njobs; i++) {
    Job *j = &jobs[i]; Res *r = &res[i]; Curve *cc = &C[j->ci];
    printf("B %d %d %d %d %d %d %d %d %lu %lu %d", cc->bits, cc->fam, j->ci, j->regime, j->M, j->rhoi, j->batch, r->hit1, r->D, r->steps, r->solved);
    printf(" %d %lu\n", r->ok, r->adds);
    for (int k = 0; k < r->solved; k++) printf("C %d %lu %lu %lu\n", j->ci, r->Qx[k], r->Qy[k], r->nrec[k]);
  }
  return 0;
}
