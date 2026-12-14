/*
 * T-0915: Explicit and searched non-adaptive generic covering families F_r over Z/rZ
 * Methods:
 *   1. BSGS: (i, 0) for 0 <= i < m, (-j*m mod r, 1) for 0 <= j < ceil(r/m)
 *   2. Greedy slope-distinct parabola: (x^2 mod r, x), greedily picking x maximizing new sums -(x+y) mod r
 *   3. General 2D greedy slope-distinct: (a, b) with distinct b, greedily picking best candidate from pool
 *   4. Algebraic parabola (explicit cyclic block-tiling): best of M=7 (p=2,k=3, asym sqrt(7/2)=1.8708)
 *      and M=15 (p=3,k=4, asym sqrt(10/3)=1.8257)
 *   5. Local search from Greedy output (pruning + destroy-and-repair 1-swap)
 *   6. Local search from Algebraic parabola (pruning + destroy-and-repair 1-swap)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

static uint64_t rng_state = 0x915deadbeef12345ULL;
static inline uint64_t xorshift64(void) {
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    rng_state = x;
    return x;
}
static inline int rand_int(int n) { return (int)(xorshift64() % (uint64_t)n); }

static int mod_inv(int a, int r) {
    int t = 0, newt = 1;
    int rem = r, newrem = a % r;
    if (newrem < 0) newrem += r;
    while (newrem != 0) {
        int q = rem / newrem;
        int tmp = t - q * newt; t = newt; newt = tmp;
        tmp = rem - q * newrem; rem = newrem; newrem = tmp;
    }
    if (t < 0) t += r;
    return t;
}

typedef struct {
    int a, b;
} Form;

static int verify_forms(int r, const Form *F, int t, const int *inv) {
    unsigned char *cov = (unsigned char *)calloc(r, 1);
    int cnt = 0;
    for (int i = 0; i < t; i++) {
        int ai = F[i].a, bi = F[i].b;
        for (int j = i + 1; j < t; j++) {
            int db = bi - F[j].b;
            if (db < 0) db += r;
            if (db == 0) continue;
            int da = F[j].a - ai;
            if (da < 0) da += r;
            int n = (int)(((int64_t)da * inv[db]) % r);
            if (!cov[n]) { cov[n] = 1; cnt++; }
        }
    }
    free(cov);
    return cnt == r;
}

static int verify_parabola(int r, const int *S, int t) {
    unsigned char *cov = (unsigned char *)calloc(r, 1);
    int cnt = 0;
    for (int i = 0; i < t; i++) {
        int xi = S[i];
        for (int j = i + 1; j < t; j++) {
            int s = xi + S[j];
            if (s >= r) s -= r;
            if (!cov[s]) { cov[s] = 1; cnt++; }
        }
    }
    free(cov);
    return cnt == r;
}

/* Method 1: Optimal BSGS */
static int build_bsgs(int r, Form *out) {
    int m0 = (int)sqrt((double)r);
    int best_t = 1000000000, best_m = m0;
    for (int m = (m0 > 2 ? m0 - 2 : 1); m <= m0 + 2; m++) {
        int k = (r + m - 1) / m;
        if (m + k < best_t) { best_t = m + k; best_m = m; }
    }
    int m = best_m;
    int k = (r + m - 1) / m;
    int idx = 0;
    for (int i = 0; i < m; i++) { out[idx].a = i; out[idx].b = 0; idx++; }
    for (int j = 0; j < k; j++) {
        int a = (int)((r - ((int64_t)j * m) % r) % r);
        out[idx].a = a; out[idx].b = 1; idx++;
    }
    return idx;
}

/* Method 2: Exact Greedy Parabola (x^2 mod r, x) */
static int build_greedy_parabola(int r, int *S_out) {
    unsigned char *cov = (unsigned char *)calloc(r, 1);
    unsigned char *in_S = (unsigned char *)calloc(r, 1);
    int *gain = (int *)calloc(r, sizeof(int));
    int *newly = (int *)malloc(r * sizeof(int));
    int t = 0, uncov = r;

    /* Seed with 0, 1 */
    S_out[t++] = 0; in_S[0] = 1;
    S_out[t++] = 1; in_S[1] = 1;
    cov[1] = 1; uncov--;

    for (int x = 0; x < r; x++) {
        if (in_S[x]) { gain[x] = -1; continue; }
        int g = 0;
        if (!cov[x]) g++;
        int s1 = x + 1; if (s1 >= r) s1 -= r;
        if (!cov[s1]) g++;
        gain[x] = g;
    }

    while (uncov > 0) {
        int best_g = -1, best_x = -1;
        for (int x = 0; x < r; x++) {
            if (!in_S[x] && gain[x] > best_g) {
                best_g = gain[x];
                best_x = x;
            }
        }
        int x = best_x;
        int n_new = 0;
        for (int i = 0; i < t; i++) {
            int s = x + S_out[i];
            if (s >= r) s -= r;
            if (!cov[s]) {
                cov[s] = 1;
                uncov--;
                newly[n_new++] = s;
            }
        }
        /* Decrement gain for each (s in newly, y in old S) */
        for (int k = 0; k < n_new; k++) {
            int s = newly[k];
            for (int i = 0; i < t; i++) {
                int z = s - S_out[i];
                if (z < 0) z += r;
                if (!in_S[z]) gain[z]--;
            }
        }
        S_out[t++] = x;
        in_S[x] = 1;
        gain[x] = -1;
        /* Increment gain for z not in S where (z + x) mod r is still uncovered */
        for (int z = 0; z < r; z++) {
            if (!in_S[z]) {
                int s = z + x; if (s >= r) s -= r;
                if (!cov[s]) gain[z]++;
            }
        }
    }
    free(cov); free(in_S); free(gain); free(newly);
    return t;
}

/* Method 3: General 2D Greedy Slope-Distinct (sampled pool of fresh (a, b) with distinct b) */
static int build_greedy_2d(int r, Form *F_out, const int *inv, int pool_size) {
    unsigned char *cov = (unsigned char *)calloc(r, 1);
    unsigned char *used_b = (unsigned char *)calloc(r, 1);
    int *uncov_list = (int *)malloc(r * sizeof(int));
    int t = 0, uncov = r;

    /* Seed with (0, 0) and (0, 1) -> covers n = 0 */
    F_out[t].a = 0; F_out[t].b = 0; used_b[0] = 1; t++;
    F_out[t].a = 0; F_out[t].b = 1; used_b[1] = 1; t++;
    cov[0] = 1; uncov--;

    unsigned char *seen_cand = (unsigned char *)calloc(r, 1);
    int *touched = (int *)malloc(r * sizeof(int));

    while (uncov > 0) {
        int best_g = -1, best_a = 0, best_b = 0;
        /* If few uncovered remain, build uncov_list and target them directly! */
        int n_u = 0;
        if (uncov <= t * 2) {
            for (int u = 0; u < r; u++) if (!cov[u]) uncov_list[n_u++] = u;
        }
        for (int p = 0; p < pool_size; p++) {
            int b;
            do { b = rand_int(r); } while (used_b[b]);
            int a;
            if (n_u > 0) {
                /* Pick an uncovered secret u and an existing form i, force coincidence at u! */
                int u = uncov_list[rand_int(n_u)];
                int idx = rand_int(t);
                /* (a - a_i) / (b_i - b) = u  =>  a = a_i + u * (b_i - b) mod r */
                int db = F_out[idx].b - b; if (db < 0) db += r;
                a = (int)((F_out[idx].a + (int64_t)u * db) % r);
            } else {
                a = rand_int(r);
            }
            int g = 0, n_touch = 0;
            for (int i = 0; i < t; i++) {
                int db = F_out[i].b - b; if (db < 0) db += r;
                int da = a - F_out[i].a; if (da < 0) da += r;
                int n = (int)(((int64_t)da * inv[db]) % r);
                if (!cov[n] && !seen_cand[n]) {
                    seen_cand[n] = 1;
                    touched[n_touch++] = n;
                    g++;
                }
            }
            for (int k = 0; k < n_touch; k++) seen_cand[touched[k]] = 0;
            if (g > best_g) {
                best_g = g; best_a = a; best_b = b;
                if (best_g == uncov || best_g == t) break;
            }
        }
        for (int i = 0; i < t; i++) {
            int db = F_out[i].b - best_b; if (db < 0) db += r;
            int da = best_a - F_out[i].a; if (da < 0) da += r;
            int n = (int)(((int64_t)da * inv[db]) % r);
            if (!cov[n]) { cov[n] = 1; uncov--; }
        }
        F_out[t].a = best_a; F_out[t].b = best_b; used_b[best_b] = 1; t++;
    }
    free(cov); free(used_b); free(uncov_list); free(seen_cand); free(touched);
    return t;
}

/* Method 4: Explicit Algebraic Parabola (cyclic block tiling: M=7 Mrose & M=15 3-prog) */
static int build_alg_parabola_schedule(int r, int p_prog, int k_int, int M,
                                       const int *alpha, const int *beta, int *S_best) {
    int B_len = (r + M - 1) / M;
    int d0_est = (int)sqrt((double)B_len / 2.0);
    if (d0_est < 3) d0_est = 3;
    int best_t = 1000000000;

    unsigned char *in_S = (unsigned char *)malloc(r);
    unsigned char *cov = (unsigned char *)malloc(r);
    int *S = (int *)malloc(r * sizeof(int));
    int *uncov = (int *)malloc(r * sizeof(int));

    for (int d0 = (d0_est > 4 ? d0_est - 4 : 1); d0 <= d0_est + 5; d0++) {
        if (p_prog == 3 && (d0 % 2 == 0)) continue; /* need gcd(d0, d0+2) = 1 */
        int d_int = d0 + p_prog - 1;
        int m1 = (B_len + d0 - 1) / d0;
        int m2 = (B_len / d0) / 2 + d0 + 1;
        int m_min = m1 > m2 ? m1 : m2;
        for (int m = (m_min > 3 ? m_min - 3 : 2); m <= m_min + 4; m++) {
            int shift = d0 * (d0 + 1);
            memset(in_S, 0, r);
            int t = 0;
            for (int i = 0; i < k_int; i++) {
                int base = (int)(((int64_t)alpha[i] * B_len + shift) % r);
                for (int u = 0; u < d_int; u++) {
                    int x = base + u; if (x >= r) x -= r;
                    if (!in_S[x]) { in_S[x] = 1; S[t++] = x; }
                }
            }
            for (int j = 0; j < p_prog; j++) {
                int st = d0 + j;
                int base = (int)(((int64_t)beta[j] * B_len) % r);
                for (int v = 0; v < m; v++) {
                    int x = (int)((base + (int64_t)v * st) % r);
                    if (!in_S[x]) { in_S[x] = 1; S[t++] = x; }
                }
            }
            if (t >= best_t) continue;
            memset(cov, 0, r);
            int cnt = 0;
            for (int i = 0; i < t; i++) {
                int xi = S[i];
                for (int j = i + 1; j < t; j++) {
                    int s = xi + S[j]; if (s >= r) s -= r;
                    if (!cov[s]) { cov[s] = 1; cnt++; }
                }
            }
            int rem = r - cnt;
            if (rem > 25) continue;
            /* Patch any tiny boundary gaps deterministically */
            while (rem > 0 && t < best_t) {
                int nu = 0;
                for (int u = 0; u < r; u++) if (!cov[u]) uncov[nu++] = u;
                int u0 = uncov[0];
                int best_x = -1, best_h = -1;
                int lim = t < 200 ? t : 200;
                for (int i = 0; i < lim; i++) {
                    int cand = u0 - S[i]; if (cand < 0) cand += r;
                    if (in_S[cand]) continue;
                    int h = 0;
                    for (int k = 0; k < nu; k++) {
                        int need = uncov[k] - cand; if (need < 0) need += r;
                        if (in_S[need]) h++;
                    }
                    if (h > best_h) { best_h = h; best_x = cand; }
                }
                if (best_x < 0) break;
                for (int i = 0; i < t; i++) {
                    int s = best_x + S[i]; if (s >= r) s -= r;
                    if (!cov[s]) { cov[s] = 1; rem--; }
                }
                in_S[best_x] = 1;
                S[t++] = best_x;
            }
            if (rem == 0 && t < best_t) {
                best_t = t;
                memcpy(S_best, S, t * sizeof(int));
            }
        }
    }
    free(in_S); free(cov); free(S); free(uncov);
    return best_t;
}

static int build_alg_parabola(int r, int *S_out, int *which_M) {
    int alpha7[3] = {2, 4, 6}, beta7[2] = {0, 1};
    int alpha12[3] = {1, 2, 3}, beta12[3] = {0, 4, 8};
    int alpha15[4] = {4, 7, 10, 13}, beta15[3] = {0, 1, 2};
    int *S7 = (int *)malloc(r * sizeof(int));
    int *S12 = (int *)malloc(r * sizeof(int));
    int *S15 = (int *)malloc(r * sizeof(int));
    int t7 = build_alg_parabola_schedule(r, 2, 3, 7, alpha7, beta7, S7);
    int t12 = build_alg_parabola_schedule(r, 3, 3, 12, alpha12, beta12, S12);
    int t15 = build_alg_parabola_schedule(r, 3, 4, 15, alpha15, beta15, S15);
    int best_t = t7;
    memcpy(S_out, S7, t7 * sizeof(int));
    *which_M = 7;
    if (t12 < best_t) {
        best_t = t12; memcpy(S_out, S12, t12 * sizeof(int)); *which_M = 12;
    }
    if (t15 < best_t) {
        best_t = t15; memcpy(S_out, S15, t15 * sizeof(int)); *which_M = 15;
    }
    free(S7); free(S12); free(S15);
    return best_t;
}

/* Method 5 & 6: Fast C99 Local Search (prune + destroy-and-repair 1-swap) on Parabola */
static int local_search_parabola(int r, const int *S_init, int t_init, int *S_best, int max_steps_per_shrink) {
    int *S = (int *)malloc(r * sizeof(int));
    unsigned char *in_S = (unsigned char *)calloc(r, 1);
    int *cnt = (int *)calloc(r, sizeof(int));
    int *uncov_list = (int *)malloc(r * sizeof(int));
    int *uncov_pos = (int *)malloc(r * sizeof(int));
    for (int i = 0; i < r; i++) uncov_pos[i] = -1;

    int t = t_init;
    memcpy(S, S_init, t * sizeof(int));
    for (int i = 0; i < t; i++) in_S[S[i]] = 1;

    int uncov = r;
    for (int i = 0; i < t; i++) {
        int xi = S[i];
        for (int j = i + 1; j < t; j++) {
            int s = xi + S[j]; if (s >= r) s -= r;
            if (cnt[s] == 0) uncov--;
            cnt[s]++;
        }
    }

    /* Helper: remove S[idx] */
    #define ADD_UNCOV(u) do { uncov_pos[u] = uncov; uncov_list[uncov++] = (u); } while(0)
    #define REM_UNCOV(u) do { \
        int pos = uncov_pos[u]; \
        int last = uncov_list[--uncov]; \
        uncov_list[pos] = last; \
        uncov_pos[last] = pos; \
        uncov_pos[u] = -1; \
    } while(0)

    /* Initialize uncov_list (should be 0) */
    uncov = 0;
    for (int u = 0; u < r; u++) if (cnt[u] == 0) ADD_UNCOV(u);

    /* Prune redundant elements */
    int changed = 1;
    while (changed) {
        changed = 0;
        for (int idx = t - 1; idx >= 0; idx--) {
            int x = S[idx];
            int can_rem = 1;
            for (int j = 0; j < t; j++) {
                if (j == idx) continue;
                int s = x + S[j]; if (s >= r) s -= r;
                if (cnt[s] == 1) { can_rem = 0; break; }
            }
            if (can_rem) {
                for (int j = 0; j < t; j++) {
                    if (j == idx) continue;
                    int s = x + S[j]; if (s >= r) s -= r;
                    cnt[s]--;
                }
                in_S[x] = 0;
                S[idx] = S[--t];
                changed = 1;
            }
        }
    }

    int best_t = t;
    memcpy(S_best, S, t * sizeof(int));

    int fails = 0;
    while (fails < 4 && t > 3) {
        /* Pick element with fewest unique sums (with slight randomization among near-min) */
        int best_idx = 0, best_u = 1000000000;
        for (int i = 0; i < t; i++) {
            int x = S[i], u = 0;
            for (int j = 0; j < t; j++) {
                if (j == i) continue;
                int s = x + S[j]; if (s >= r) s -= r;
                if (cnt[s] == 1) u++;
            }
            if (u < best_u || (u == best_u && (rand_int(3) == 0))) {
                best_u = u; best_idx = i;
            }
        }
        int x_rem = S[best_idx];
        in_S[x_rem] = 0;
        S[best_idx] = S[--t];
        for (int j = 0; j < t; j++) {
            int s = x_rem + S[j]; if (s >= r) s -= r;
            if (--cnt[s] == 0) ADD_UNCOV(s);
        }

        int success = 0;
        int sample_k = t < 64 ? t : 64;
        for (int step = 0; step < max_steps_per_shrink; step++) {
            if (uncov == 0) { success = 1; break; }

            /* Mix uniform random (for escape) and 2-tournament (for speed) */
            int out_idx = rand_int(t);
            int out_loss = 0;
            {
                int cx = S[out_idx];
                for (int j = 0; j < t; j++) {
                    if (j == out_idx) continue;
                    int s = cx + S[j]; if (s >= r) s -= r;
                    if (cnt[s] == 1) out_loss++;
                }
            }
            if (step & 1) {
                int ci = rand_int(t);
                int cx = S[ci], loss = 0;
                for (int j = 0; j < t; j++) {
                    if (j == ci) continue;
                    int s = cx + S[j]; if (s >= r) s -= r;
                    if (cnt[s] == 1) loss++;
                }
                if (loss < out_loss) { out_loss = loss; out_idx = ci; }
            }
            int x_out = S[out_idx];
            /* Temporarily remove x_out */
            in_S[x_out] = 0;
            S[out_idx] = S[t - 1];
            int t1 = t - 1;
            for (int j = 0; j < t1; j++) {
                int s = x_out + S[j]; if (s >= r) s -= r;
                if (--cnt[s] == 0) ADD_UNCOV(s);
            }

            /* Pick a random uncovered residue u0, test candidates cand = (u0 - S[j]) % r */
            int u0 = uncov_list[rand_int(uncov)];
            int best_in = x_out, best_gain = out_loss;
            for (int q = 0; q < sample_k; q++) {
                int y = S[rand_int(t1)];
                int cand = u0 - y; if (cand < 0) cand += r;
                if (in_S[cand] || cand == x_out) continue;
                int g = 0;
                /* Count how many currently uncovered residues cand covers! */
                if (uncov < t1) {
                    for (int k = 0; k < uncov; k++) {
                        int need = uncov_list[k] - cand; if (need < 0) need += r;
                        if (in_S[need]) g++;
                    }
                } else {
                    for (int j = 0; j < t1; j++) {
                        int s = cand + S[j]; if (s >= r) s -= r;
                        if (cnt[s] == 0) g++;
                    }
                }
                if (g > best_gain || (g == best_gain && (rand_int(4) == 0))) {
                    best_gain = g;
                    best_in = cand;
                }
            }
            /* Apply best_in (either accepted swap or revert to x_out) */
            S[t1] = best_in;
            in_S[best_in] = 1;
            for (int j = 0; j < t1; j++) {
                int s = best_in + S[j]; if (s >= r) s -= r;
                if (cnt[s]++ == 0) REM_UNCOV(s);
            }
        }

        if (success) {
            /* Prune again */
            changed = 1;
            while (changed) {
                changed = 0;
                for (int idx = t - 1; idx >= 0; idx--) {
                    int x = S[idx];
                    int can_rem = 1;
                    for (int j = 0; j < t; j++) {
                        if (j == idx) continue;
                        int s = x + S[j]; if (s >= r) s -= r;
                        if (cnt[s] == 1) { can_rem = 0; break; }
                    }
                    if (can_rem) {
                        for (int j = 0; j < t; j++) {
                            if (j == idx) continue;
                            int s = x + S[j]; if (s >= r) s -= r;
                            cnt[s]--;
                        }
                        in_S[x] = 0;
                        S[idx] = S[--t];
                        changed = 1;
                    }
                }
            }
            best_t = t;
            memcpy(S_best, S, t * sizeof(int));
            fails = 0;
        } else {
            /* Restore best_S and increment fails */
            fails++;
            memset(in_S, 0, r);
            memset(cnt, 0, r * sizeof(int));
            for (int i = 0; i < r; i++) uncov_pos[i] = -1;
            uncov = 0;
            t = best_t;
            memcpy(S, S_best, t * sizeof(int));
            for (int i = 0; i < t; i++) in_S[S[i]] = 1;
            for (int i = 0; i < t; i++) {
                int xi = S[i];
                for (int j = i + 1; j < t; j++) {
                    int s = xi + S[j]; if (s >= r) s -= r;
                    cnt[s]++;
                }
            }
        }
    }

    #undef ADD_UNCOV
    #undef REM_UNCOV
    free(S); free(in_S); free(cnt); free(uncov_list); free(uncov_pos);
    return best_t;
}

int main(void) {
    int primes[] = {101, 251, 503, 1009, 2003, 4001, 6007, 10007, 16001, 25013, 40009, 60013, 80021, 100003};
    int n_primes = (int)(sizeof(primes) / sizeof(primes[0]));

    FILE *fp = fopen("t0915_covers.json", "w");
    fprintf(fp, "{\n  \"primes\": [\n");

    printf("%6s | %11s | %11s | %11s | %12s | %11s | %11s | %6s\n",
           "r", "BSGS", "GreedyPara", "Greedy2D", "AlgPara(M)", "LS(Greedy)", "LS(Alg)", "time");
    printf("-------+-------------+-------------+-------------+--------------+-------------+-------------+-------\n");

    for (int pi = 0; pi < n_primes; pi++) {
        int r = primes[pi];
        clock_t t0 = clock();
        double sq = sqrt((double)r);

        int *inv = (int *)malloc(r * sizeof(int));
        inv[0] = 0; inv[1] = 1;
        for (int x = 2; x < r; x++) inv[x] = r - (int)(((int64_t)(r / x) * inv[r % x]) % r);

        Form *F_bsgs = (Form *)malloc((size_t)(4 * sq + 50) * sizeof(Form));
        int t_bsgs = build_bsgs(r, F_bsgs);

        int *S_gp = (int *)malloc(r * sizeof(int));
        int t_gp = build_greedy_parabola(r, S_gp);

        Form *F_g2d = (Form *)malloc((size_t)(8 * sq + 200) * sizeof(Form));
        int pool = (r <= 10007) ? 200 : 120;
        int t_g2d = build_greedy_2d(r, F_g2d, inv, pool);

        int *S_alg = (int *)malloc(r * sizeof(int));
        int which_M = 0;
        int t_alg = build_alg_parabola(r, S_alg, &which_M);

        int *S_ls_gp = (int *)malloc(r * sizeof(int));
        int steps_gp = (r <= 4001) ? 15000 : (r <= 25013 ? 8000 : 4000);
        int t_ls_gp = local_search_parabola(r, S_gp, t_gp, S_ls_gp, steps_gp);

        int *S_ls_alg = (int *)malloc(r * sizeof(int));
        int steps_alg = (r <= 4001) ? 20000 : (r <= 25013 ? 12000 : 6000);
        int t_ls_alg = local_search_parabola(r, S_alg, t_alg, S_ls_alg, steps_alg);

        /* Verify all 6 covers */
        if (!verify_forms(r, F_bsgs, t_bsgs, inv) ||
            !verify_parabola(r, S_gp, t_gp) ||
            !verify_forms(r, F_g2d, t_g2d, inv) ||
            !verify_parabola(r, S_alg, t_alg) ||
            !verify_parabola(r, S_ls_gp, t_ls_gp) ||
            !verify_parabola(r, S_ls_alg, t_ls_alg)) {
            fprintf(stderr, "VERIFICATION FAILED for r=%d!\n", r);
            return 1;
        }

        double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
        printf("%6d | %3d (%.4f) | %3d (%.4f) | %3d (%.4f) | %3d (%.4f,%2d) | %3d (%.4f) | %3d (%.4f) | %5.2fs\n",
               r, t_bsgs, t_bsgs/sq, t_gp, t_gp/sq, t_g2d, t_g2d/sq,
               t_alg, t_alg/sq, which_M, t_ls_gp, t_ls_gp/sq, t_ls_alg, t_ls_alg/sq, dt);
        fflush(stdout);

        /* Write JSON entry */
        fprintf(fp, "    {\n      \"r\": %d,\n      \"alg_M\": %d,\n", r, which_M);
        fprintf(fp, "      \"bsgs\": [");
        for (int i = 0; i < t_bsgs; i++) fprintf(fp, "%s[%d,%d]", i?",":"", F_bsgs[i].a, F_bsgs[i].b);
        fprintf(fp, "],\n      \"greedy_parabola_x\": [");
        for (int i = 0; i < t_gp; i++) fprintf(fp, "%s%d", i?",":"", S_gp[i]);
        fprintf(fp, "],\n      \"greedy_2d\": [");
        for (int i = 0; i < t_g2d; i++) fprintf(fp, "%s[%d,%d]", i?",":"", F_g2d[i].a, F_g2d[i].b);
        fprintf(fp, "],\n      \"alg_parabola_x\": [");
        for (int i = 0; i < t_alg; i++) fprintf(fp, "%s%d", i?",":"", S_alg[i]);
        fprintf(fp, "],\n      \"ls_from_greedy_x\": [");
        for (int i = 0; i < t_ls_gp; i++) fprintf(fp, "%s%d", i?",":"", S_ls_gp[i]);
        fprintf(fp, "],\n      \"ls_from_alg_x\": [");
        for (int i = 0; i < t_ls_alg; i++) fprintf(fp, "%s%d", i?",":"", S_ls_alg[i]);
        fprintf(fp, "]\n    }%s\n", (pi + 1 < n_primes) ? "," : "");

        free(inv); free(F_bsgs); free(S_gp); free(F_g2d); free(S_alg); free(S_ls_gp); free(S_ls_alg);
    }

    fprintf(fp, "  ]\n}\n");
    fclose(fp);
    return 0;
}
