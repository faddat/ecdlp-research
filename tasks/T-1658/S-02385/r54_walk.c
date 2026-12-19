/* T-1658 (R54): order-6 class-walk Pollard rho with deterministic index+1 escape.
 * Self-written engine (glm-5-3-flash-g09-guest), no third-party code.
 *
 * stdin:  p b Px Py Qx Qy r DB W J capfactor censor seed n_inst
 * stdout: one line per instance:
 *   SOLVE inst k adds cap_events cyc2 cyc3 cyc4 escapes
 *   FAIL  inst 0 adds cap_events cyc2 cyc3 cyc4 escapes
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;

static u64 P, R;
static u64 BETA, LAM, LAM2;

static u64 addm(u64 a, u64 b){ u64 s = a + b; if (s < a || s >= P) s -= P; return s; }
static u64 subm(u64 a, u64 b){ return a >= b ? a - b : a + P - b; }
static u64 mulm(u64 a, u64 b){ return (u64)(((u128)a * b) % P); }
static u64 powm(u64 a, u64 e){ u64 r = 1; while (e){ if (e & 1) r = mulm(r, a); a = mulm(a, a); e >>= 1; } return r; }
static u64 invm(u64 a){ return powm(a, P - 2); }
static u64 rmulm(u64 a, u64 b){ return (u64)(((u128)a * b) % R); }
static u64 raddm(u64 a, u64 b){ u64 s = a + b; if (s < a || s >= R) s -= R; return s; }
static u64 rsubm(u64 a, u64 b){ return a >= b ? a - b : a + R - b; }
static u64 rpowm(u64 a, u64 e){ u64 r = 1; a %= R; while (e){ if (e & 1) r = rmulm(r, a); a = rmulm(a, a); e >>= 1; } return r; }
static u64 rinv(u64 a){ return rpowm(a, R - 2); }

static u64 S[4];
static inline u64 rotl(u64 x, int k){ return (x << k) | (x >> (64 - k)); }
static u64 rnd(void){
    u64 r = rotl(S[1] * 5, 7) * 9;
    u64 t = S[1] << 17;
    S[2] ^= S[0]; S[3] ^= S[1]; S[1] ^= S[2]; S[0] ^= S[3];
    S[2] ^= t; S[3] = rotl(S[3], 45);
    return r;
}

#define INF 0xFFFFFFFFFFFFFFFFULL
typedef struct { u64 x, y; } Pt;
static int is_inf(Pt p){ return p.y == INF; }

static Pt padd(Pt A, Pt B){
    if (is_inf(A)) return B;
    if (is_inf(B)) return A;
    if (A.x == B.x){
        if (addm(A.y, B.y) == 0){ Pt r = {0, INF}; return r; }
        u64 l = mulm(3, mulm(A.x, A.x)); l = mulm(l, invm(addm(A.y, A.y)));
        u64 x3 = subm(subm(mulm(l, l), A.x), A.x);
        u64 y3 = subm(mulm(l, subm(A.x, x3)), A.y);
        Pt r = { x3, y3 }; return r;
    }
    u64 l = mulm(subm(B.y, A.y), invm(subm(B.x, A.x)));
    u64 x3 = subm(subm(mulm(l, l), A.x), B.x);
    u64 y3 = subm(mulm(l, subm(A.x, x3)), A.y);
    Pt r = { x3, y3 }; return r;
}

static Pt pmul(u64 k, Pt A){
    Pt Rr = {0, INF};
    while (k){
        if (k & 1) Rr = padd(Rr, A);
        A = padd(A, A);
        k >>= 1;
    }
    return Rr;
}

static void canon(Pt *X, u64 *a, u64 *b){
    u64 x = X->x;
    u64 x1 = mulm(x, BETA), x2 = mulm(x1, BETA);
    int bi = 0; u64 bx = x;
    if (x1 < bx){ bx = x1; bi = 1; }
    if (x2 < bx){ bx = x2; bi = 2; }
    int neg = (X->y > P / 2);
    u64 a1 = *a, b1 = *b;
    if (neg){
        a1 = rsubm(0, a1); b1 = rsubm(0, b1);
        X->y = P - X->y; /* sign-normalized representative */
    }
    if (bi == 1){ a1 = rmulm(a1, LAM); b1 = rmulm(b1, LAM); }
    else if (bi == 2){ a1 = rmulm(a1, LAM2); b1 = rmulm(b1, LAM2); }
    X->x = bx;
    *a = a1; *b = b1;
}

typedef struct { Pt R; u64 k, l; } Jump;
typedef struct {
    Pt pt; u64 a, b; u64 trail; int esc;
    u64 hx[5]; int hn;
} Walker;

/* relation-preserving cheap reseed: start from a random jump point and apply
 * two more random jumps; costs 3 additions, coefficients tracked exactly. */
static u64 EQ_ADDS;
static void reseed(Walker *w, Jump *jmp, u64 J){
    u64 j0 = rnd() % J;
    Pt pt = jmp[j0].R; u64 a = jmp[j0].k, b = jmp[j0].l;
    for (int t = 0; t < 2; t++){
        u64 j1 = rnd() % J;
        pt = padd(pt, jmp[j1].R);
        a = raddm(a, jmp[j1].k); b = raddm(b, jmp[j1].l);
    }
    w->pt = pt; w->a = a; w->b = b; w->trail = 0; w->esc = 0; w->hn = 0;
    EQ_ADDS += 3;
}


int main(void){
    u64 b, px, py, qx, qy, DB, W, J, capf, censor, seed, n_inst;
    if (scanf("%llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu",
        (unsigned long long*)&P, (unsigned long long*)&b, (unsigned long long*)&px,
        (unsigned long long*)&py, (unsigned long long*)&qx, (unsigned long long*)&qy,
        (unsigned long long*)&R, (unsigned long long*)&DB, (unsigned long long*)&W,
        (unsigned long long*)&J, (unsigned long long*)&capf, (unsigned long long*)&censor,
        (unsigned long long*)&seed, (unsigned long long*)&n_inst) != 14){
        fprintf(stderr, "bad input\n"); return 1;
    }
    Pt Pp = { px, py }, Q = { qx, qy };
    u64 beta = 1;
    for (u64 g = 2; g < 100000; g++){
        u64 t = powm(g, (P - 1) / 3);
        if (t != 1 && mulm(t, t) != 1){ beta = t; break; }
    }
    BETA = beta;
    /* lambda: roots of x^2 + x + 1 = 0 mod R via sqrt(-3) */
    u64 m3 = R - 3; /* -3 mod R */
    u64 h;
    /* sqrt via Tonelli-Shanks */
    {
        u64 q = R - 1; int s = 0;
        while (!(q & 1)){ q >>= 1; s++; }
        u64 z = 2;
        while (rpowm(z, (R - 1) / 2) != R - 1) z++;
        u64 m = s, c = rpowm(z, q), t = rpowm(m3 % R, q), y = rpowm(m3 % R, (q + 1) / 2);
        while (t != 1){
            int i = 1; u64 t2 = rmulm(t, t);
            while (t2 != 1){ t2 = rmulm(t2, t2); i++; }
            u64 bb = rpowm(c, (u64)1 << (m - i - 1));
            m = i; c = rmulm(bb, bb); t = rmulm(t, c); y = rmulm(y, bb);
        }
        h = y;
    }
    if (rmulm(h, h) != m3){ fprintf(stderr, "sqrt fail\n"); return 1; }
    /* lambda = (-1 + h)/2 mod R */
    LAM = rmulm(raddm(rsubm(0, 1 % R), h), rinv(2));
    if (((u128)LAM * LAM + LAM + 1) % R != 0){
        LAM = rsubm(0, raddm(LAM, 1));
        if (((u128)LAM * LAM + LAM + 1) % R != 0){ fprintf(stderr, "lambda fail\n"); return 1; }
    }
    LAM2 = rmulm(LAM, LAM);
    /* verify phi(P) = [lambda]P; try the other lambda root if mismatched */
    {
        Pt phiP = { mulm(Pp.x, BETA), Pp.y };
        Pt lamP = pmul(LAM, Pp);
        int ok = (phiP.x == lamP.x && phiP.y == lamP.y);
        if (!ok){
            LAM = rsubm(0, raddm(LAM, 1));
            LAM2 = rmulm(LAM, LAM);
            lamP = pmul(LAM, Pp);
            ok = (phiP.x == lamP.x && phiP.y == lamP.y);
        }
        if (!ok){ fprintf(stderr, "phi mismatch\n"); return 1; }
    }
    u64 pbits = 0; { u64 t = P; while (t){ pbits++; t >>= 1; } }
    u64 dp_shift = pbits - DB;
    u64 cap = capf ? capf * ((u64)1 << DB) : ((u64)8 << DB);

    Jump *jmp = malloc(sizeof(Jump) * J);
    Walker *ws = malloc(sizeof(Walker) * W);
    u64 tsize = 1ULL << 22;
    Pt *tkey = malloc(sizeof(Pt) * tsize);
    u64 *ta = malloc(sizeof(u64) * tsize), *tb = malloc(sizeof(u64) * tsize);
    char *tused = calloc(tsize, 1);

    for (u64 inst = 0; inst < n_inst; inst++){
        S[0] = seed ^ (0x9E3779B97F4A7C15ULL * (inst + 1));
        S[1] = seed ^ 0xBF58476D1CE4E5B9ULL + inst * 0x94D049BB133111EBULL;
        S[2] = 0x94D049BB133111EBULL ^ (seed >> 1);
        S[3] = rotl(seed, 31) ^ inst;
        for (int i = 0; i < 20; i++) rnd();
        for (u64 j = 0; j < J; j++){
            jmp[j].k = 1 + rnd() % (R - 1);
            jmp[j].l = 1 + rnd() % (R - 1);
            Pt Rr = padd(pmul(jmp[j].k, Pp), pmul(jmp[j].l, Q));
            u64 a = jmp[j].k, bb = jmp[j].l;
            canon(&Rr, &a, &bb);
            jmp[j].R = Rr; jmp[j].k = a; jmp[j].l = bb;
        }
        for (u64 i = 0; i < W; i++) reseed(&ws[i], jmp, J);
        u64 adds = 0, cap_ev = 0, esc_ev = 0;
        u64 cyc[3] = {0, 0, 0};
        int solved = 0, censored = 0;
        u64 sol = 0;
        /* per-walker pre-step data for batched inversion:
           each walker's next addition: A = w.pt, B = jump point (affine known!).
           Jump points are affine and FIXED -> adding a known affine point needs
           one inversion per addition. Batch: compute numerators/denominators for
           the 16 walkers, batch-invert, finalize. */
        u64 *dx = malloc(sizeof(u64) * W);   /* B.x - A.x */
        u64 *dy = malloc(sizeof(u64) * W);   /* B.y - A.y */
        u64 *num = malloc(sizeof(u64) * W);  /* lambda numerator */
        u64 *den = malloc(sizeof(u64) * W);  /* lambda denominator */
        u64 *rx = malloc(sizeof(u64) * W), *ry = malloc(sizeof(u64) * W);
        u64 *idxs = malloc(sizeof(u64) * W);
        int *isdbl = malloc(sizeof(int) * W);
        int *dorestart = malloc(sizeof(int) * W);
        while (adds < censor && !solved && !censored){
            /* phase 1: choose jumps, compute numerators/denominators */
            int alive = 0;
            for (u64 i = 0; i < W; i++){
                Walker *w = &ws[i];
                dorestart[i] = 0;
                u64 idx = w->pt.x % J;
                if (w->esc){ idx = (idx + 1) % J; w->esc = 0; esc_ev++; }
                idxs[i] = idx;
                Jump *jp = &jmp[idx];
                if (jp->R.x == w->pt.x){
                    /* doubling or identity: handle separately (rare) */
                    isdbl[i] = 1;
                } else {
                    isdbl[i] = 0;
                    dx[i] = subm(jp->R.x, w->pt.x);
                    dy[i] = subm(jp->R.y, w->pt.y);
                    num[i] = dy[i];
                    den[i] = dx[i];
                }
                alive++;
            }
            /* Montgomery batch inversion of den[] */
            {
                /* correct numerator: lambda = (B.y - A.y)/(B.x - A.x)
                   but x3 = lam^2 - A.x - B.x uses B; we store canonicalized after */
                u64 *pre = malloc(sizeof(u64) * alive);
                u64 acc = 1;
                int cnt = 0;
                for (u64 i = 0; i < W; i++){
                    if (isdbl[i]){ pre[i] = 1; continue; }
                    pre[i] = acc;
                    acc = mulm(acc, den[i]);
                    cnt++;
                }
                u64 inv_acc = invm(acc);
                for (int i = (int)W - 1; i >= 0; i--){
                    if (isdbl[i]) continue;
                    u64 inv_den = mulm(inv_acc, pre[i]);
                    inv_acc = mulm(inv_acc, den[i]);
                    u64 lam = mulm(num[i], inv_den);
                    Walker *w = &ws[i];
                    Jump *jp = &jmp[idxs[i]];
                    u64 x3 = subm(subm(mulm(lam, lam), w->pt.x), jp->R.x);
                    u64 y3 = subm(mulm(lam, subm(w->pt.x, x3)), w->pt.y);
                    rx[i] = x3; ry[i] = y3;
                }
                free(pre);
            }
            /* phase 2: finalize walkers */
            for (u64 i = 0; i < W && !solved; i++){
                Walker *w = &ws[i];
                Jump *jp = &jmp[idxs[i]];
                u64 a = raddm(w->a, jp->k), b2 = raddm(w->b, jp->l);
                adds++;
                if (isdbl[i]){
                    /* rare: recompute this one affinely */
                    Pt cur = w->pt;
                    u64 l = mulm(3, mulm(cur.x, cur.x)); l = mulm(l, invm(addm(cur.y, cur.y)));
                    u64 x3 = subm(subm(mulm(l, l), cur.x), cur.x);
                    u64 y3 = subm(mulm(l, subm(cur.x, x3)), cur.y);
                    rx[i] = x3; ry[i] = y3;
                }
                Pt raw = { rx[i], ry[i] };
                canon(&raw, &a, &b2);
                if (is_inf(raw)){ dorestart[i] = 1; }
                w->pt = raw; w->a = a; w->b = b2;
                w->hx[w->hn % 5] = raw.x; w->hn++;
                if (w->hn >= 2){
                    for (int lag = 2; lag <= 4; lag++){
                        if ((int)w->hn - lag >= 0 && w->hx[(w->hn - lag) % 5] == raw.x){
                            cyc[lag - 2]++; w->esc = 1; break;
                        }
                    }
                }
                if ((raw.x >> dp_shift) == 0){
                    u64 hsh = (raw.x * 0x9E3779B97F4A7C15ULL) >> 42;
                    while (tused[hsh] && !(tkey[hsh].x == raw.x && tkey[hsh].y == raw.y))
                        hsh = (hsh + 1) & (tsize - 1);
                    if (tused[hsh]){
                        u64 a0 = ta[hsh], b0 = tb[hsh];
                        if (b0 != w->b){
                            u64 den2 = rsubm(w->b, b0);
                            u64 kk = rmulm(rsubm(a0, w->a), rinv(den2));
                            Pt chk = pmul(kk, Pp);
                            if (chk.x == Q.x && chk.y == Q.y){
                                sol = kk; solved = 1;
                            } else {
                                fprintf(stderr, "engine verification failed\n"); return 1;
                            }
                        }
                    } else {
                        tused[hsh] = 1; tkey[hsh] = raw; ta[hsh] = w->a; tb[hsh] = w->b;
                    }
                    if (!solved) dorestart[i] = 1;
                }
                if (!solved && w->trail + 1 > cap){ cap_ev++; dorestart[i] = 1; }
            }
            /* phase 3: apply restarts */
            for (u64 i = 0; i < W; i++){
                if (dorestart[i]){
                    reseed(&ws[i], jmp, J);
                } else if (!solved) {
                    ws[i].trail++;
                }
            }
            if (!solved && adds >= censor) censored = 1;
        }
        free(dx); free(dy); free(num); free(den); free(rx); free(ry); free(idxs); free(isdbl); free(dorestart);
        if (solved)
            printf("SOLVE %llu %llu %llu %llu %llu %llu %llu %llu\n",
                (unsigned long long)inst, (unsigned long long)sol,
                (unsigned long long)adds, (unsigned long long)cap_ev,
                (unsigned long long)cyc[0], (unsigned long long)cyc[1],
                (unsigned long long)cyc[2], (unsigned long long)esc_ev);
        else
            printf("FAIL %llu 0 %llu %llu %llu %llu %llu %llu\n",
                (unsigned long long)inst, (unsigned long long)adds,
                (unsigned long long)cap_ev, (unsigned long long)cyc[0],
                (unsigned long long)cyc[1], (unsigned long long)cyc[2],
                (unsigned long long)esc_ev);
        fflush(stdout);
    }
    return 0;
}
