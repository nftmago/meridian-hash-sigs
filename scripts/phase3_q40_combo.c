/*
 * Phase 3 Sweep A: BGS-2P uniform u-tree guards and BGS-1 tilted inner codes
 *                  for Bitcoin Q=2^40 Strict Report Bounds (exact ht_sg = 1,603,526)!
 *
 * Uses:
 *  - Exact upstream `three_bits` (top 3 SET bits, matching scripts/bgs_cc_search.py:186!)
 *  - Centered binomial thinning qa in [450..1750] for K=2
 *  - Integer code sizes and floating-point local coverage estimates
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define Q_BMAX 140
#define M_CUT 32

static const int uniform_guard_weights[8] = {1, 1, 1, 1, 1, 1, 1, 1};

static uint64_t three_bits_upstream(uint64_t d) {
    uint64_t kept = 0;
    for (int i = 0; i < 3 && d > 0; i++) {
        int bit = 63 - __builtin_clzll(d);
        uint64_t top = 1ULL << bit;
        kept |= top;
        d ^= top;
    }
    return kept;
}

static long double log_choose_big(double n, int k) {
    long double s = 0.0L;
    for (int i = 0; i < k; i++) s += logl((long double)(n - i));
    return s - lgammal((long double)(k + 1));
}

static __int128 code_weight_128(int k, const int *c, int E, const int *w) {
    __int128 dp[64];
    memset(dp, 0, sizeof(dp));
    dp[0] = 1;
    int maxs = 0;
    for (int j = 0; j < k; j++) {
        if (c[j] < 0) return 0;
        __int128 nxt[64];
        memset(nxt, 0, sizeof(nxt));
        __int128 pw = 1;
        for (int x = 0; x <= c[j]; x++) {
            for (int s = 0; s <= maxs && s + x <= E; s++) {
                if (dp[s]) nxt[s + x] += dp[s] * pw;
            }
            pw *= w[j];
        }
        maxs += c[j];
        if (maxs > E) maxs = E;
        memcpy(dp, nxt, sizeof(dp));
    }
    return dp[E];
}

static void compute_local_f(int L, const int *c, int E, const int *w, int m_cut,
                            double f[M_CUT + 1][M_CUT + 1], __int128 *W_out) {
    int k = L + 1;
    memset(f, 0, sizeof(double) * (M_CUT + 1) * (M_CUT + 1));
    if (E == 0) {
        *W_out = 1;
        for (int m = 1; m <= m_cut; m++)
            for (int v = 1; v <= m; v++) f[m][v] = 1.0;
        return;
    }
    __int128 W = code_weight_128(k, c, E, w);
    *W_out = W;
    if (W == 0) return;

    int words[4096][8];
    int nw = 0;
    int cur[8] = {0};
    int st_j[16], st_x[16], st_rem[16], sp = 0;
    st_j[0] = 0; st_x[0] = 0; st_rem[0] = E; sp = 1;
    while (sp > 0) {
        int j = st_j[sp - 1], x = st_x[sp - 1], rem = st_rem[sp - 1];
        if (j == k) {
            if (rem == 0 && nw < 4096) {
                for (int i = 0; i < k; i++) words[nw][i] = cur[i];
                nw++;
            }
            sp--;
            continue;
        }
        int lim = c[j] < rem ? c[j] : rem;
        if (x > lim) { sp--; continue; }
        cur[j] = x;
        st_x[sp - 1] = x + 1;
        st_j[sp] = j + 1; st_x[sp] = 0; st_rem[sp] = rem - x; sp++;
    }

    int nS = 1 << k;
    long double Wld = (long double)W;
    long double t1 = (long double)((1 << L) - 1);
    long double acc[M_CUT + 1][M_CUT + 1];
    memset(acc, 0, sizeof(acc));

    long double we[4096];
    for (int i = 0; i < nw; i++) {
        __int128 wi = 1;
        for (int j = 0; j < k; j++)
            for (int t = 0; t < words[i][j]; t++) wi *= w[j];
        we[i] = (long double)wi / Wld;
    }

    long double sos[256];
    for (int i = 0; i < nw; i++) {
        memset(sos, 0, sizeof(long double) * (size_t)nS);
        for (int r = 0; r < nw; r++) {
            int mask = 0;
            for (int j = 0; j < k; j++)
                if (words[r][j] < words[i][j]) mask |= (1 << j);
            sos[mask] += we[r];
        }
        for (int j = 0; j < k; j++) {
            int bit = 1 << j;
            for (int base = 0; base < nS; base += (bit << 1))
                for (int off = 0; off < bit; off++)
                    sos[base + off] += sos[base + bit + off];
        }
        for (int S = 0; S < nS; S++) {
            long double a = sos[S];
            long double d = 0.0L;
            for (int j = 0; j < L; j++) {
                if (!(S & (1 << j))) {
                    d += (long double)(1 << (L - 1 - j)) * sos[S & ((1 << j) - 1)];
                }
            }
            d /= t1;
            long double sgn = (__builtin_popcount((unsigned)S) & 1) ? -we[i] : we[i];
            long double ap[M_CUT + 1], dp[M_CUT + 1];
            ap[0] = 1.0L; dp[0] = 1.0L;
            for (int p = 1; p <= m_cut; p++) {
                ap[p] = ap[p - 1] * a;
                dp[p] = dp[p - 1] * d;
            }
            for (int m = 1; m <= m_cut; m++)
                for (int v = 1; v <= m; v++)
                    acc[m][v] += sgn * ap[v] * dp[m - v];
        }
    }
    for (int m = 1; m <= m_cut; m++)
        for (int v = 1; v <= m; v++) {
            double val = (double)acc[m][v];
            if (val < 0.0) val = 0.0;
            if (val > 1.0) val = 1.0;
            f[m][v] = val;
        }
}

static void make_binom(int nmax, double p, double rows[Q_BMAX + 1][Q_BMAX + 1]) {
    memset(rows, 0, sizeof(double) * (Q_BMAX + 1) * (Q_BMAX + 1));
    rows[0][0] = 1.0;
    for (int n = 1; n <= nmax; n++) {
        rows[n][0] = rows[n - 1][0] * (1.0 - p);
        for (int j = 1; j <= n; j++)
            rows[n][j] = rows[n - 1][j] * (1.0 - p) + rows[n - 1][j - 1] * p;
    }
}

/* Binomial(2^40, 2^-(30+b)) tail above the bucket cutoff. Ratios of
 * successive masses decrease. Sum the geometric majorant from the first
 * omitted mass; K times this value covers omitted buckets in any instance. */
static double omitted_bucket_tail(int b, int cutoff) {
    const long double n = (long double)(1ULL << 40);
    const long double p = ldexpl(1.0L, -(30 + b));
    const int k = cutoff + 1;
    long double log_first = log_choose_big(n, k) + k * logl(p) + (n-k) * log1pl(-p);
    long double ratio = (n - k) * p / ((k + 1) * (1.0L - p));
    return (double)(expl(log_first) / (1.0L - ratio));
}
static double bucket_tail[7];

static double qa_pmf[1751];
static double b6_pmf[1751][Q_BMAX + 1];
static double b5_pmf[1751][Q_BMAX + 1];
static double qa_tail_val = 0.0;

static void init_qa_tables(void) {
    double q_s = (double)(1ULL << 40);
    long double lp_a = -30.0L * logl(2.0L);
    long double l1p_a = log1pl(-powl(2.0L, -30.0L));
    for (int qa = 450; qa <= 1750; qa++) {
        long double lp = log_choose_big(q_s, qa) + qa * lp_a + (q_s - qa) * l1p_a;
        qa_pmf[qa] = (double)expl(lp);
        long double lg_a = lgammal((long double)(qa + 1));
        long double l64 = -6.0L * logl(2.0L), l63 = log1pl(-1.0L / 64.0L);
        long double l32 = -5.0L * logl(2.0L), l31 = log1pl(-1.0L / 32.0L);
        for (int qb = 1; qb <= Q_BMAX && qb <= qa; qb++) {
            long double lc = lg_a - lgammal((long double)(qb + 1)) - lgammal((long double)(qa - qb + 1));
            b6_pmf[qa][qb] = (double)expl(lc + qb * l64 + (qa - qb) * l63);
            b5_pmf[qa][qb] = (double)expl(lc + qb * l32 + (qa - qb) * l31);
        }
    }
    qa_tail_val = 1e-80; /* Padding exceeds the omitted address mass. */
    bucket_tail[5] = omitted_bucket_tail(5, 140);
    bucket_tail[6] = omitted_bucket_tail(6, 120);
}

static double in_own16[Q_BMAX + 1][Q_BMAX + 1];
static double in_u[8][Q_BMAX + 1][Q_BMAX + 1];

static double closest_smaller_bits;
static int closest_smaller_bytes;

static int eval_k2_combo(const char *tag, int r, int b, int u,
                          const int c[5], int E, const int wt[5],
                          const int *cu, int Eu,
                          double f_bot[M_CUT + 1][M_CUT + 1], __int128 W_bot,
                          double g_u[M_CUT + 1][M_CUT + 1], __int128 W_u,
                          int *best_sz_global) {
    int L = 4, K = 2, h = 30;
    int t = 16, B = 1 << b, O = 1 << u;
    int size = 2044 + 4 + 16 * K * (b + u + r * 5);
    if (size > 4096) return 0;

    int own = t * (c[4] + 3) + 2*c[0] + 4*c[1] + 8*c[2] + 16*c[3] - 1;
    int u_gr = 0, u_sv = 0;
    if (Eu > 0) {
        for (int d = 0; d < u; d++) { u_gr += (1 << (d + 1)) * cu[d]; u_sv += cu[d]; }
        u_sv += Eu;
    }
    long long gr = (long long)K * B * (((long long)O + (r - 1) * t) * own + u_gr + O) - 1;
    long long ht_sg = 1603526LL; /* Exact Blockstream model.py hypertree_metrics(30, 3, 16, 240)['sg'] */
    if (ht_sg + gr > 4436400LL) return 0;

    long double log2_W = (long double)K * ((long double)r * log2l((long double)W_bot) + log2l((long double)W_u));
    int eb = (int)ceill(log2_W - 1e-12L);
    if (eb < 1) eb = 1;
    double eta = (double)powl(2.0L, log2_W - (long double)eb);
    int blk = (32 + h + K * (b + u + r * L) + eb + 127) / 128;
    int sv = 784 + blk + K * (b + u + u_sv + r * (E + c[0] + c[1] + c[2] + c[3] + 5)) + K - 1;
    double rho = (double)sv / (double)size;
    if (sv > 1754 || rho > 2193.0 / 7856.0) return 0;

    int qmax = (b == 6) ? 120 : 140;
    double cover_b[Q_BMAX + 1];
    cover_b[0] = 0.0;
    for (int qb = 1; qb <= qmax; qb++) {
        double step[Q_BMAX + 1][Q_BMAX + 1];
        for (int j = 1; j <= qb; j++) {
            memset(step[j], 0, sizeof(double) * (size_t)(qb + 1));
            for (int v = 1; v <= j; v++) {
                double fv = (j <= M_CUT) ? f_bot[j][v] : 1.0;
                double a = in_own16[j][v] * fv;
                if (a > 0.0) {
                    int rem = qb - j;
                    for (int ex = 0; ex <= rem; ex++)
                        step[j][v + ex] += a * in_own16[rem][ex];
                }
            }
        }
        double vec[Q_BMAX + 1], nxt[Q_BMAX + 1];
        vec[0] = 0.0;
        for (int j = 1; j <= qb; j++) vec[j] = 1.0;
        for (int lay = 0; lay < r; lay++) {
            nxt[0] = 0.0;
            for (int j = 1; j <= qb; j++) {
                double s = 0.0;
                for (int j2 = 1; j2 <= qb; j2++) s += step[j][j2] * vec[j2];
                nxt[j] = s;
            }
            memcpy(vec, nxt, sizeof(double) * (size_t)(qb + 1));
        }
        double cb_val = 0.0;
        for (int j = 1; j <= qb; j++) {
            double gu = (Eu > 0 && qb <= M_CUT) ? g_u[qb][j] : 1.0;
            cb_val += in_u[u][qb][j] * gu * vec[j];
        }
        cover_b[qb] = cb_val;
    }

    double tot = qa_tail_val + K * bucket_tail[b];
    for (int qa = 450; qa <= 1750; qa++) {
        double pqa = qa_pmf[qa];
        if (pqa == 0.0) continue;
        double p1 = 0.0;
        int lim = qa < qmax ? qa : qmax;
        if (b == 6) {
            for (int qb = 1; qb <= lim; qb++) p1 += b6_pmf[qa][qb] * cover_b[qb];
        } else {
            for (int qb = 1; qb <= lim; qb++) p1 += b5_pmf[qa][qb] * cover_b[qb];
        }
        tot += pqa * p1 * p1;
    }
    if (tot <= 0.0) return 0;

    const long long search_budget = 4436400LL - ht_sg - gr;
    if (size < 4096 && search_budget > 0) {
        double relaxed_bits = -log2(tot) + log2((double)search_budget);
        if (relaxed_bits > closest_smaller_bits) {
            closest_smaller_bits = relaxed_bits;
            closest_smaller_bytes = size;
        }
    }
    double cs = 4294967296.0;
    double d_raw = floor(cs * pow(2.0, -128.002) / (tot * eta));
    if (d_raw < 1.0) return 0;
    if (d_raw > cs) d_raw = cs;
    uint64_t d3 = three_bits_upstream((uint64_t)d_raw);
    if (d3 == 0) return 0;
    double acc = ((double)d3 / cs) * eta;
    double bits = -log2(acc * tot);
    double cnt = -(40.0 + cs * log1p(acc < 0.5 ? -acc : -0.5) / log(2.0));
    long long sr = (long long)ceill((1.0L / (long double)acc) + (long double)(blk - 1) / (long double)eta);
    long long sg = ht_sg + gr + sr;
    if (bits >= 128.002 && cnt >= 64.0 && sg <= 4436400LL) {
        if (*best_sz_global == 0 || size < *best_sz_global) *best_sz_global = size;
        printf("  *** PASS %4d B | %s | r=%2d b=%d u=%d c=[%d,%d,%d,%d,%d] E=%d wt=[%d,%d,%d,%d,%d] Eu=%d | raw=%.3f bits=%.4f d3=%llu sg=%lld (gr=%lld sr=%lld) sv=%d rho=%.4f ***\n",
               size, tag, r, b, u, c[0], c[1], c[2], c[3], c[4], E,
               wt[0], wt[1], wt[2], wt[3], wt[4], Eu, -log2(tot), bits,
               (unsigned long long)d3, sg, gr, sr, sv, rho);
        fflush(stdout);
        return 1;
    }
    return 0;
}

int main(void) {
    init_qa_tables();
    make_binom(Q_BMAX, 1.0 / 16.0, in_own16);
    for (int u = 1; u <= 7; u++) make_binom(Q_BMAX, 1.0 / (double)(1 << u), in_u[u]);

    printf("=== PHASE 3 SWEEP A: COMBINED BGS-2P (u-guard) + BGS-1 (tilt) FOR K=2 Q=2^40 (EXACT ht_sg=1,603,526) ===\n");
    int best_sz = 0, tested = 0, passed = 0;

    int codes[][6] = {
        {0,1,1,1,2, 2}, {0,1,1,2,2, 2}, {0,1,1,2,2, 3}, {0,1,2,1,2, 3},
        {0,1,2,2,2, 3}, {1,1,1,1,2, 3}, {1,1,2,1,2, 3}, {1,2,2,1,2, 3},
        {1,1,2,2,2, 3}, {1,1,2,2,2, 4}, {1,2,2,1,2, 4}, {0,1,1,1,3, 3},
        {0,1,2,1,3, 3}, {1,1,1,2,2, 3}, {1,1,1,2,3, 3}, {0,2,2,1,2, 3},
    };
    int n_codes = (int)(sizeof(codes) / sizeof(codes[0]));

    int wts[][5] = {
        {1,1,1,1,1}, {1,2,4,4,4}, {1,3,4,4,4},
        {2,3,4,4,4}, {1,2,3,4,4}, {1,2,3,4,6},
    };
    int n_wts = (int)(sizeof(wts) / sizeof(wts[0]));

    typedef struct { int u; int cu[8]; int Eu; const char *name; } UGuard;
    UGuard ugs[] = {
        {2, {0,0,0}, 0, "no-ug"},
        {2, {1,2,0}, 1, "u2[1,2]E1"},
        {2, {2,2,0}, 2, "u2[2,2]E2"},
        {2, {2,3,0}, 2, "u2[2,3]E2"},
        {3, {0,0,0,0}, 0, "no-ug"},
        {3, {0,1,2,0}, 1, "u3[0,1,2]E1"},
        {3, {1,2,2,0}, 2, "u3[1,2,2]E2"},
        {3, {1,2,3,0}, 3, "u3[1,2,3]E3"},
        {3, {2,2,2,0}, 3, "u3[2,2,2]E3"},
        {3, {2,3,3,0}, 4, "u3[2,3,3]E4"},
        {4, {0,0,0,0,0}, 0, "no-ug"},
        {4, {0,1,1,2,0}, 2, "u4[0,1,1,2]E2"},
        {4, {0,1,2,2,0}, 2, "u4[0,1,2,2]E2"},
        {4, {0,1,2,2,0}, 3, "u4[0,1,2,2]E3"},
        {4, {1,1,2,2,0}, 3, "u4[1,1,2,2]E3"},
        {4, {1,2,2,3,0}, 4, "u4[1,2,2,3]E4"},
        {4, {2,2,2,2,0}, 4, "u4[2,2,2,2]E4"},
        {5, {0,0,0,0,0,0}, 0, "no-ug"},
        {5, {0,0,1,1,2,0}, 2, "u5[0,0,1,1,2]E2"},
        {5, {0,0,1,2,2,0}, 3, "u5[0,0,1,2,2]E3"},
        {5, {0,1,1,2,2,0}, 3, "u5[0,1,1,2,2]E3"},
        {5, {0,1,2,2,2,0}, 4, "u5[0,1,2,2,2]E4"},
        {5, {1,1,2,2,2,0}, 4, "u5[1,1,2,2,2]E4"},
        {5, {1,1,2,2,3,0}, 5, "u5[1,1,2,2,3]E5"},
        {6, {0,0,0,0,0,0,0}, 0, "no-ug"},
        {6, {0,0,0,1,2,2,0}, 3, "u6[0,0,0,1,2,2]E3"},
        {6, {0,0,1,1,2,2,0}, 3, "u6[0,0,1,1,2,2]E3"},
        {6, {0,0,1,2,2,2,0}, 4, "u6[0,0,1,2,2,2]E4"},
        {6, {0,1,1,2,2,2,0}, 4, "u6[0,1,1,2,2,2]E4"},
    };
    int n_ugs = (int)(sizeof(ugs) / sizeof(ugs[0]));

    static double gu_tabs[32][M_CUT + 1][M_CUT + 1];
    static __int128 Wu_tabs[32];
    for (int g = 0; g < n_ugs; g++) {
        compute_local_f(ugs[g].u, ugs[g].cu, ugs[g].Eu, uniform_guard_weights, M_CUT, gu_tabs[g], &Wu_tabs[g]);
    }

    int geoms[][3] = {
        {10, 6, 4}, {10, 5, 5},
        {10, 6, 5}, {10, 5, 6},
        {10, 6, 6}, {11, 5, 2},
        {11, 6, 2}, {11, 5, 3},
        {11, 6, 3}, {11, 5, 4},
    };
    int n_geoms = (int)(sizeof(geoms) / sizeof(geoms[0]));

    for (int ci = 0; ci < n_codes; ci++) {
        int c[5] = {codes[ci][0], codes[ci][1], codes[ci][2], codes[ci][3], codes[ci][4]};
        int E = codes[ci][5];
        for (int wi = 0; wi < n_wts; wi++) {
            double f_bot[M_CUT + 1][M_CUT + 1];
            __int128 W_bot = 0;
            compute_local_f(4, c, E, wts[wi], M_CUT, f_bot, &W_bot);
            for (int gi = 0; gi < n_geoms; gi++) {
                int r = geoms[gi][0], b = geoms[gi][1], u = geoms[gi][2];
                for (int ug = 0; ug < n_ugs; ug++) {
                    if (ugs[ug].u != u) continue;
                    tested++;
                    passed += eval_k2_combo(ugs[ug].name, r, b, u, c, E, wts[wi],
                                  ugs[ug].cu, ugs[ug].Eu,
                                  f_bot, W_bot, gu_tabs[ug], Wu_tabs[ug], &best_sz);
                }
            }
        }
    }
    printf("Closest sub-4,096 B relaxed estimate: %.3f bits at %d B.\n",
           closest_smaller_bits, closest_smaller_bytes);
    printf("Grid entries: %d; passing entries: %d.\n", tested, passed);
    if (best_sz == 0) {
        puts("No passing configuration at or below 4,096 B.");
        return 1;
    }
    printf("=== SWEEP A DONE! Best size found: %d B ===\n", best_sz);
    return 0;
}
