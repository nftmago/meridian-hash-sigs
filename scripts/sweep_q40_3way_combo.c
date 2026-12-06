/*
 * Phase 3.5 Simultaneous 3-Way Sweep:
 *   BGS-1 (rational coordinate tilting)
 * + BGS-2P (guarded top u-tree)
 * + BGS-5 (pairwise 2-layer coupling, weighted!)
 * simultaneously at Bitcoin Q=2^40 under strict Report Bounds:
 *   sg <= 4,436,400, sv <= 1,754, rho <= 2193/7856, bits >= 128.002, cnt >= 64.0
 *
 * Fixes the 428-op hypertree undercount from Phase-3 (exact ht_sg = 1,603,526 for h=30, d=3, w=16, swn=240).
 * Uses exact upstream three_bits (top 3 SET bits) and centered binomial thinning qa in [450..1750].
 * Uses integer pair-code weights and floating-point coverage transitions. In the signer,
 * inner coordinates may be tilted, top guards are uniform, and an odd outermost layer is unpaired.
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include "search_alloc.h"
/* These checks validate the numerical model even in optimized release builds. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <assert.h>
#include <limits.h>
#include <pthread.h>

#define Q_BMAX 140
#define M_CUT  32

static const int uniform_guard_weights[8] = {1, 1, 1, 1, 1, 1, 1, 1};
#define HT_SIZE 2044
#define HT_SG   1603526LL   /* Exact Blockstream model.py hypertree_metrics(30, 3, 16, 240)['sg'] */
#define HT_SV   784
#define SG_LIMIT 4436400LL
#define SV_LIMIT 1754
#define RHO_LIMIT (2193.0 / 7856.0)
#define NTHREADS 12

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

static long double log_choose_big(long double n, int k) {
    long double s = 0.0L;
    for (int i = 0; i < k; i++) s += logl(n - (long double)i);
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

/* Exact weighted single-layer local cover table f[m][v] */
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

    int words[4096][8], nw = 0;
    int cur[8] = {0}, st_j[16], st_x[16], st_rem[16], sp = 1;
    st_j[0] = 0; st_x[0] = 0; st_rem[0] = E;
    while (sp > 0) {
        int j = st_j[sp - 1], x = st_x[sp - 1], rem = st_rem[sp - 1];
        if (j == k) {
            if (rem == 0 && nw < 4096) {
                for (int i = 0; i < k; i++) words[nw][i] = cur[i];
                nw++;
            }
            sp--; continue;
        }
        int lim = c[j] < rem ? c[j] : rem;
        if (x > lim) { sp--; continue; }
        cur[j] = x; st_x[sp - 1] = x + 1;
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
            for (int j = 0; j < L; j++)
                if (!(S & (1 << j)))
                    d += (long double)(1 << (L - 1 - j)) * sos[S & ((1 << j) - 1)];
            d /= t1;
            long double sgn = (__builtin_popcount((unsigned)S) & 1) ? -we[i] : we[i];
            long double ap[M_CUT + 1], dp_[M_CUT + 1];
            ap[0] = 1.0L; dp_[0] = 1.0L;
            for (int p = 1; p <= m_cut; p++) {
                ap[p] = ap[p - 1] * a;
                dp_[p] = dp_[p - 1] * d;
            }
            for (int m = 1; m <= m_cut; m++)
                for (int v = 1; v <= m; v++)
                    acc[m][v] += sgn * ap[v] * dp_[m - v];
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

/* Weighted exact 2-layer BGS-1 + BGS-5 Term4 sorted by (n0o, n1o, n0i, n1i) */
typedef struct {
    int64_t n0o, n1o, n0i, n1i;
    double coeff;
} WTerm4;

static int cmp_wt4(const void *a, const void *b) {
    const WTerm4 *x = (const WTerm4 *)a, *y = (const WTerm4 *)b;
    if (x->n0o != y->n0o) return (x->n0o < y->n0o) ? -1 : 1;
    if (x->n1o != y->n1o) return (x->n1o < y->n1o) ? -1 : 1;
    if (x->n0i != y->n0i) return (x->n0i < y->n0i) ? -1 : 1;
    if (x->n1i != y->n1i) return (x->n1i < y->n1i) ? -1 : 1;
    return 0;
}

static int build_weighted_pair_terms(int L, const int *c, int E, const int *wt, int coupled,
                                     WTerm4 **live_out, int64_t *W_pair_out) {
    int k = L + 1;
    int act_idx[8], na = 0;
    for (int j = 0; j < k; j++) if (c[j] > 0) act_idx[na++] = j;
    int K2 = 2 * na;
    assert(K2 <= 10);

    int caps[12], wts2[12];
    for (int i = 0; i < K2; i++) {
        caps[i] = c[act_idx[i % na]];
        wts2[i] = wt[act_idx[i % na]];
    }

    int cap_w = 2048, nw = 0;
    int (*words)[12] = search_require_memory(malloc((size_t)cap_w * sizeof(*words)));
    int64_t *ww = search_require_memory(malloc((size_t)cap_w * sizeof(int64_t)));
    int cur[12] = {0}, st_j[16], st_x[16], st_rem[16], sp = 1;
    st_j[0] = 0; st_x[0] = 0; st_rem[0] = 2 * E;
    int64_t W_tot = 0;

    while (sp > 0) {
        int j = st_j[sp - 1], x = st_x[sp - 1], rem = st_rem[sp - 1];
        if (j == K2) {
            if (rem == 0) {
                int ok = 1;
                if (!coupled) {
                    int s0 = 0;
                    for (int i = 0; i < na; i++) s0 += cur[i];
                    if (s0 != E) ok = 0;
                }
                if (ok) {
                    if (nw == cap_w) {
                        cap_w *= 2;
                        words = search_require_memory(realloc(words, (size_t)cap_w * sizeof(*words)));
                        ww = search_require_memory(realloc(ww, (size_t)cap_w * sizeof(int64_t)));
                    }
                    int64_t wval = 1;
                    for (int i = 0; i < K2; i++)
                        for (int t = 0; t < cur[i]; t++) wval *= wts2[i];
                    memcpy(words[nw], cur, sizeof(cur));
                    ww[nw] = wval;
                    W_tot += wval;
                    nw++;
                }
            }
            sp--; continue;
        }
        int rem_cap = 0;
        for (int ii = j + 1; ii < K2; ii++) rem_cap += caps[ii];
        int xmin = rem - rem_cap; if (xmin < 0) xmin = 0;
        if (x < xmin) x = xmin;
        int xmax = caps[j] < rem ? caps[j] : rem;
        if (x > xmax) { sp--; continue; }
        cur[j] = x; st_x[sp - 1] = x + 1;
        st_j[sp] = j + 1; st_x[sp] = 0; st_rem[sp] = rem - x; sp++;
    }

    int no = L + 1;
    int o_w[8], branch_d[8], o_unc[8] = {0}, o_chk[8] = {0};
    o_w[0] = 1; branch_d[0] = L + 1;
    for (int m = 1; m <= L; m++) { o_w[m] = 1 << (m - 1); branch_d[m] = L - m; }
    for (int o = 0; o < no; o++) {
        for (int i = 0; i < na; i++) {
            if (act_idx[i] == branch_d[o]) o_unc[o] |= (1 << i);
            else if (act_idx[i] < branch_d[o]) o_chk[o] |= (1 << i);
        }
    }

    typedef struct { int unc, chk, w, hn; } PathPair;
    PathPair in_p[64], out_p[64];
    int np = 0;
    for (int a = 0; a < no; a++) {
        for (int b_o = 0; b_o < no; b_o++) {
            int pw = o_w[a] * o_w[b_o];
            int hn = (b_o == 0) ? 1 : 0;
            int u2 = (a == 0) ? (o_unc[b_o] << na) : 0;
            int c2 = (a == 0) ? (o_chk[b_o] << na) : 0;
            in_p[np]  = (PathPair){ o_unc[a] | u2, o_chk[a] | c2, pw, hn };
            out_p[np] = (PathPair){ u2, c2, pw, hn };
            np++;
        }
    }

    int nS = 1 << K2;
    int cap_r = 65536, nraw = 0;
    WTerm4 *raw = search_require_memory(malloc((size_t)cap_r * sizeof(WTerm4)));
    int64_t *sos = search_require_memory(malloc((size_t)nS * sizeof(int64_t)));

    for (int ei = 0; ei < nw; ei++) {
        const int *e = words[ei];
        memset(sos, 0, (size_t)nS * sizeof(int64_t));
        for (int ej = 0; ej < nw; ej++) {
            int m = 0;
            const int *w2 = words[ej];
            for (int j = 0; j < K2; j++) if (w2[j] < e[j]) m |= (1 << j);
            sos[m] += ww[ej];
        }
        for (int j = 0; j < K2; j++) {
            int bit = 1 << j;
            for (int base = 0; base < nS; base += (bit << 1))
                for (int off = 0; off < bit; off++) sos[base + off] += sos[base + bit + off];
        }
        double we = (double)ww[ei];
        for (int S = 0; S < nS; S++) {
            int64_t n0i = 0, n1i = 0, n0o = 0, n1o = 0;
            for (int p = 0; p < np; p++) {
                if (!(S & in_p[p].unc)) {
                    int64_t v = (int64_t)in_p[p].w * sos[S & in_p[p].chk];
                    if (in_p[p].hn) n1i += v; else n0i += v;
                }
                if (!(S & out_p[p].unc)) {
                    int64_t v = (int64_t)out_p[p].w * sos[S & out_p[p].chk];
                    if (out_p[p].hn) n1o += v; else n0o += v;
                }
            }
            if (!n0i && !n1i && !n0o && !n1o) continue;
            if (nraw == cap_r) {
                cap_r *= 2;
                raw = search_require_memory(realloc(raw, (size_t)cap_r * sizeof(WTerm4)));
            }
            double cf = (__builtin_popcount((unsigned)S) & 1) ? -we : we;
            raw[nraw++] = (WTerm4){ n0o, n1o, n0i, n1i, cf };
        }
    }
    free(sos); free(words); free(ww);

    qsort(raw, (size_t)nraw, sizeof(WTerm4), cmp_wt4);
    int nlive = 0;
    for (int i = 0; i < nraw; ) {
        int j = i + 1;
        double cs = raw[i].coeff;
        while (j < nraw && cmp_wt4(&raw[i], &raw[j]) == 0) { cs += raw[j].coeff; j++; }
        if (fabs(cs) > 0.5) raw[nlive++] = (WTerm4){ raw[i].n0o, raw[i].n1o, raw[i].n0i, raw[i].n1i, cs };
        i = j;
    }
    *live_out = raw;
    *W_pair_out = W_tot;
    return nlive;
}

typedef struct {
    double *data;
} Step2Tensor;

static inline double *s2_row(Step2Tensor *st, int q, int jin) {
    return st->data + ((size_t)q * (Q_BMAX + 1) + (size_t)jin) * (Q_BMAX + 1);
}

static int build_step2_tensor(const WTerm4 *live, int nlive, int64_t Wp, int qmax, Step2Tensor *st) {
    memset(st->data, 0, sizeof(double) * (size_t)(qmax + 1) * (Q_BMAX + 1) * (Q_BMAX + 1));
    double inv_d = 1.0 / (256.0 * (double)Wp);
    double inv_W = 1.0 / (double)Wp;

    double (*A_grp)[Q_BMAX + 1] = search_require_memory(malloc((size_t)(Q_BMAX + 1) * sizeof(*A_grp)));
    double (*pout)[Q_BMAX + 1]  = search_require_memory(malloc((size_t)(Q_BMAX + 1) * sizeof(*pout)));
    double pin[Q_BMAX + 1];

    int ngroups = 0;
    for (int i = 0; i < nlive; ) {
        int64_t g0o = live[i].n0o, g1o = live[i].n1o;
        int j_end = i + 1;
        while (j_end < nlive && live[j_end].n0o == g0o && live[j_end].n1o == g1o) j_end++;
        ngroups++;

        memset(A_grp, 0, (size_t)(qmax + 1) * sizeof(*A_grp));
        for (int ti = i; ti < j_end; ti++) {
            double p0i = (double)live[ti].n0i * inv_d;
            double p1i = (double)live[ti].n1i * inv_d;
            pin[0] = live[ti].coeff * inv_W;
            for (int jin = 1; jin <= qmax; jin++) {
                pin[jin] = pin[jin - 1] * p1i;
                for (int z = jin - 1; z >= 1; z--)
                    pin[z] = pin[z] * p0i + pin[z - 1] * p1i;
                pin[0] *= p0i;
                double *ag = A_grp[jin];
                for (int z = 0; z <= jin; z++) ag[z] += pin[z];
            }
        }

        double p0o = (double)g0o * inv_d;
        double p1o = (double)g1o * inv_d;
        pout[0][0] = 1.0;
        for (int rem = 1; rem < qmax; rem++) {
            pout[rem][0] = pout[rem - 1][0] * p0o;
            for (int z = 1; z < rem; z++)
                pout[rem][z] = pout[rem - 1][z] * p0o + pout[rem - 1][z - 1] * p1o;
            pout[rem][rem] = pout[rem - 1][rem - 1] * p1o;
        }

        for (int q = 1; q <= qmax; q++) {
            for (int jin = 1; jin <= q; jin++) {
                const double *ag = A_grp[jin];
                const double *po = pout[q - jin];
                int rem = q - jin;
                double *row = s2_row(st, q, jin);
                for (int z1 = 0; z1 <= jin; z1++) {
                    double v1 = ag[z1];
                    if (v1 == 0.0) continue;
                    double *dst = row + z1;
                    for (int z2 = 0; z2 <= rem; z2++) dst[z2] += v1 * po[z2];
                }
            }
        }
        i = j_end;
    }

    free(A_grp); free(pout);
    return ngroups;
}

static void matvec_step2(const Step2Tensor *st, int q, const double vec[Q_BMAX + 1], double nxt[Q_BMAX + 1]) {
    nxt[0] = 0.0;
    for (int jin = 1; jin <= q; jin++) {
        const double *row = st->data + ((size_t)q * (Q_BMAX + 1) + (size_t)jin) * (Q_BMAX + 1);
        double s = 0.0;
        for (int jout = 1; jout <= q; jout++) s += row[jout] * vec[jout];
        if (s < 0.0) s = 0.0;
        if (s > 1.0) s = 1.0;
        nxt[jin] = s;
    }
}

static double in_own16[Q_BMAX + 1][Q_BMAX + 1];
static double in_u[8][Q_BMAX + 1][Q_BMAX + 1];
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
static double k1_b6_pmf[Q_BMAX + 1];
static double k1_b5_pmf[Q_BMAX + 1];

static void make_binom(int nmax, double p, double rows[Q_BMAX + 1][Q_BMAX + 1]) {
    memset(rows, 0, sizeof(double) * (Q_BMAX + 1) * (Q_BMAX + 1));
    rows[0][0] = 1.0;
    for (int n = 1; n <= nmax; n++) {
        rows[n][0] = rows[n - 1][0] * (1.0 - p);
        for (int j = 1; j <= n; j++)
            rows[n][j] = rows[n - 1][j] * (1.0 - p) + rows[n - 1][j - 1] * p;
    }
}

static void init_tables(void) {
    bucket_tail[5] = omitted_bucket_tail(5, 140);
    bucket_tail[6] = omitted_bucket_tail(6, 120);
    make_binom(Q_BMAX, 1.0 / 16.0, in_own16);
    for (int u = 1; u <= 7; u++) make_binom(Q_BMAX, 1.0 / (double)(1 << u), in_u[u]);

    long double q_s = (long double)(1ULL << 40);
    long double lp_a = -30.0L * logl(2.0L);
    long double l1p_a = log1pl(-powl(2.0L, -30.0L));
    long double l64 = -6.0L * logl(2.0L), l63 = log1pl(-1.0L / 64.0L);
    long double l32 = -5.0L * logl(2.0L), l31 = log1pl(-1.0L / 32.0L);
    for (int qa = 450; qa <= 1750; qa++) {
        long double lp = log_choose_big(q_s, qa) + (long double)qa * lp_a + (q_s - (long double)qa) * l1p_a;
        qa_pmf[qa] = (double)expl(lp);
        long double lg_a = lgammal((long double)(qa + 1));
        for (int qb = 1; qb <= Q_BMAX && qb <= qa; qb++) {
            long double lc = lg_a - lgammal((long double)(qb + 1)) - lgammal((long double)(qa - qb + 1));
            b6_pmf[qa][qb] = (double)expl(lc + (long double)qb * l64 + (long double)(qa - qb) * l63);
            b5_pmf[qa][qb] = (double)expl(lc + (long double)qb * l32 + (long double)(qa - qb) * l31);
        }
    }
    long double l36 = -36.0L * logl(2.0L), l1_36 = log1pl(-powl(2.0L, -36.0L));
    long double l35 = -35.0L * logl(2.0L), l1_35 = log1pl(-powl(2.0L, -35.0L));
    for (int q = 1; q <= Q_BMAX; q++) {
        long double lc = log_choose_big(q_s, q);
        k1_b6_pmf[q] = (double)expl(lc + (long double)q * l36 + (q_s - (long double)q) * l1_36);
        k1_b5_pmf[q] = (double)expl(lc + (long double)q * l35 + (q_s - (long double)q) * l1_35);
    }
}

static void apply_single(int q, const double f_bot[M_CUT + 1][M_CUT + 1],
                         const double vec[Q_BMAX + 1], double nxt[Q_BMAX + 1]) {
    nxt[0] = 0.0;
    for (int j = 1; j <= q; j++) {
        double s = 0.0;
        int rem = q - j;
        for (int v = 1; v <= j; v++) {
            double fv = (j <= M_CUT) ? f_bot[j][v] : 1.0;
            double a = in_own16[j][v] * fv;
            if (a == 0.0) continue;
            double sub = 0.0;
            for (int ex = 0; ex <= rem; ex++) sub += in_own16[rem][ex] * vec[v + ex];
            s += a * sub;
        }
        nxt[j] = s;
    }
}

static void run_self_checks(void) {
    int c1[5] = {1, 2, 2, 1, 2}, wt1[5] = {1, 3, 4, 4, 4};
    double f1[M_CUT + 1][M_CUT + 1];
    __int128 W1 = 0;
    compute_local_f(4, c1, 3, wt1, M_CUT, f1, &W1);

    WTerm4 *live_u = NULL;
    int64_t Wp_u = 0;
    int nl_u = build_weighted_pair_terms(4, c1, 3, wt1, 0, &live_u, &Wp_u);
    assert(Wp_u == (int64_t)(W1 * W1));

    Step2Tensor st;
    st.data = search_require_memory(malloc(sizeof(double) * (size_t)(Q_BMAX + 1) * (Q_BMAX + 1) * (Q_BMAX + 1)));
    int ng = build_step2_tensor(live_u, nl_u, Wp_u, 100, &st);

    double max_err24 = 0.0, max_err32 = 0.0;
    int qs[2] = {24, 32};
    for (int qi = 0; qi < 2; qi++) {
        int qt = qs[qi];
        double v0[Q_BMAX + 1], v1[Q_BMAX + 1], v2_s[Q_BMAX + 1], v2_p[Q_BMAX + 1];
        v0[0] = 0.0; for (int j = 1; j <= qt; j++) v0[j] = 1.0;
        apply_single(qt, f1, v0, v1);
        apply_single(qt, f1, v1, v2_s);
        matvec_step2(&st, qt, v0, v2_p);
        for (int j = 1; j <= qt; j++) {
            double e = fabs(v2_s[j] - v2_p[j]);
            if (qi == 0 && e > max_err24) max_err24 = e;
            if (qi == 1 && e > max_err32) max_err32 = e;
        }
    }
    assert(max_err24 < 1e-11 && max_err32 < 1e-11);
    free(live_u); free(st.data);

    int qmax = 120;
    double cov[Q_BMAX + 1]; cov[0] = 0.0;
    for (int q = 1; q <= qmax; q++) {
        double v[Q_BMAX + 1], nv[Q_BMAX + 1];
        v[0] = 0.0; for (int j = 1; j <= q; j++) v[j] = 1.0;
        for (int lay = 0; lay < 11; lay++) {
            apply_single(q, f1, v, nv);
            memcpy(v, nv, sizeof(double) * (size_t)(q + 1));
        }
        double s = 0.0;
        for (int j = 1; j <= q; j++) s += in_u[3][q][j] * v[j];
        cov[q] = s;
    }
    double tot = 1e-80 + 2 * bucket_tail[6];
    for (int qa = 450; qa <= 1750; qa++) {
        double p1 = 0.0;
        int lim = qa < qmax ? qa : qmax;
        for (int qb = 1; qb <= lim; qb++) p1 += b6_pmf[qa][qb] * cov[qb];
        tot += qa_pmf[qa] * p1 * p1;
    }
    long double log2_W = 2.0L * 11.0L * log2l((long double)W1);
    int eb = (int)ceill(log2_W - 1e-12L);
    double eta = (double)powl(2.0L, log2_W - (long double)eb);
    uint64_t d3 = three_bits_upstream((uint64_t)floor(4294967296.0 * pow(2.0, -128.002) / (tot * eta)));
    double acc = ((double)d3 / 4294967296.0) * eta;
    double bits = -log2(acc * tot);
    int blk = (32 + 30 + 2 * (6 + 3 + 44) + eb + 127) / 128;
    int own = 16 * (2 + 3) + 2*1 + 4*2 + 8*2 + 16*1 - 1;
    long long gr = 2LL * 64LL * ((8LL + 10LL * 16LL) * own + 8LL) - 1;
    long long sr = (long long)ceill((1.0L / (long double)acc) + (long double)(blk - 1) / (long double)eta);
    long long sg = HT_SG + gr + sr;
    int sv = HT_SV + blk + 2 * (6 + 3 + 11 * (3 + 1 + 2 + 2 + 1 + 5)) + 1;
    assert(d3 == 41984ULL && sg == 4317255LL && sv == 1114 && fabs(bits - 128.024669) < 1e-4);

    printf("[SELF-CHECK PASS] Uncoupled weighted step2 (%d grps) err(q=24)=%.2e err(q=32)=%.2e | 4,096 B: d3=%llu sg=%lld sv=%d bits=%.6f\n",
           ng, max_err24, max_err32, (unsigned long long)d3, sg, sv, bits);
    fflush(stdout);
}

static const int CODES[][6] = {
    {0,1,1,1,2, 2}, {0,1,1,2,2, 2}, {0,1,1,2,2, 3}, {0,1,2,1,2, 3},
    {0,1,2,2,2, 3}, {1,1,1,1,2, 3}, {1,1,2,1,2, 3}, {1,2,2,1,2, 3},
    {1,1,2,2,2, 3}, {1,1,2,2,2, 4}, {1,2,2,1,2, 4}, {0,1,1,1,3, 3},
    {0,1,2,1,3, 3}, {1,1,1,2,2, 3}, {1,1,1,2,3, 3}, {0,2,2,1,2, 3},
};
#define N_CODES 16

static const int WTS[][5] = {
    {1,1,1,1,1},
    {1,2,4,4,4},
    {1,3,4,4,4},
    {2,3,4,4,4},
    {1,2,3,4,4},
};
#define N_WTS 5

typedef struct { int u; int cu[8]; int Eu; const char *name; } UGuard;
static const UGuard UGS[] = {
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
#define N_UGS 29

static double gu_tabs[N_UGS][M_CUT + 1][M_CUT + 1];
static __int128 Wu_tabs[N_UGS];

typedef struct { int K, r, b, u; } Geom;
static const Geom GEOMS[] = {
    {2, 10, 6, 4}, {2, 10, 5, 5}, /* 3,968 B */
    {2, 10, 6, 5}, {2, 10, 5, 6}, /* 4,000 B */
    {2, 10, 6, 6}, {2, 11, 5, 2}, /* 4,032 B */
    {2, 11, 6, 2}, {2, 11, 5, 3}, /* 4,064 B */
    {2, 11, 6, 3}, {2, 11, 5, 4}, /* 4,096 B */
    {1, 23, 6, 2},                /* 4,016 B */
    {1, 23, 6, 3}, {1, 23, 5, 4}, /* 4,032 B */
    {1, 23, 6, 4}, {1, 23, 5, 5}, /* 4,048 B */
    {1, 23, 6, 5}, {1, 23, 5, 6}, /* 4,064 B */
    {1, 23, 6, 6}, {1, 24, 5, 2}, /* 4,080 B */
    {1, 24, 6, 2}, {1, 24, 5, 3}, /* 4,096 B */
    {1, 24, 6, 3}, {1, 24, 5, 4}, /* 4,112 B */
};
#define N_GEOMS 23

static pthread_mutex_t g_mtx = PTHREAD_MUTEX_INITIALIZER;
static int g_next_task = 0;
static int g_best_sz = 9999;
static int g_tested = 0;
static int g_all_three = 0;
static int g_passed_le4096 = 0;
static int g_passed_lt4096 = 0;
static int g_passed_4112 = 0;
static double g_best_sub4096_bits = 0.0;
static int g_best_sub4096_index = INT_MAX;
static char g_best_sub4096_desc[256] = "none";
static long long g_best_4096_sg = 999999999LL;
static int g_best_4096_index = INT_MAX;
static char g_best_4096_desc[256] = "none";

static void eval_from_vec(int ci, int wi, int gi, int ug,
                          const double vec_q[Q_BMAX + 1][Q_BMAX + 1],
                          int qmax, __int128 W1, int64_t Wp) {
    const int *c = CODES[ci];
    int E = CODES[ci][5];
    const int *wt = WTS[wi];
    int K = GEOMS[gi].K, r = GEOMS[gi].r, b = GEOMS[gi].b, u = GEOMS[gi].u;

    int size = HT_SIZE + 4 + 16 * K * (b + u + 5 * r);
    int own = 16 * (c[4] + 3) + 2*c[0] + 4*c[1] + 8*c[2] + 16*c[3] - 1;
    int u_gr = 0, u_sv = 0;
    if (UGS[ug].Eu > 0) {
        for (int d = 0; d < u; d++) { u_gr += (1 << (d + 1)) * UGS[ug].cu[d]; u_sv += UGS[ug].cu[d]; }
        u_sv += UGS[ug].Eu;
    }
    long long gr = (long long)K * (1LL << b) * (((1LL << u) + (long long)(r - 1) * 16LL) * own + u_gr + (1LL << u)) - 1;
    if (HT_SG + gr > SG_LIMIT) return;

    int npairs = r / 2, rem1 = r % 2;
    long double log2_W = (long double)K * (
        (long double)npairs * log2l((long double)Wp)
      + (long double)rem1   * log2l((long double)W1)
      + log2l((long double)Wu_tabs[ug])
    );
    int eb = (int)ceill(log2_W - 1e-12L);
    if (eb < 1) eb = 1;
    double eta = (double)powl(2.0L, log2_W - (long double)eb);
    int blk = (32 + 30 + K * (b + u + r * 4) + eb + 127) / 128;
    int sv = HT_SV + blk + K * (b + u + u_sv + r * (E + c[0] + c[1] + c[2] + c[3] + 5)) + K - 1;
    double rho = (double)sv / (double)size;
    if (sv > SV_LIMIT || rho > RHO_LIMIT) return;

    double cover_b[Q_BMAX + 1];
    cover_b[0] = 0.0;
    int use_u = (UGS[ug].Eu > 0);
    for (int q = 1; q <= qmax; q++) {
        double s = 0.0;
        for (int j = 1; j <= q; j++) {
            double gu = (use_u && q <= M_CUT) ? gu_tabs[ug][q][j] : 1.0;
            s += in_u[u][q][j] * gu * vec_q[q][j];
        }
        cover_b[q] = s;
    }

    double tot = 1e-80 + K * bucket_tail[b];
    if (K == 2) {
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
    } else {
        const double *pmf = (b == 6) ? k1_b6_pmf : k1_b5_pmf;
        for (int q = 1; q <= qmax; q++) tot += pmf[q] * cover_b[q];
    }
    if (tot <= 0.0) return;

    double raw_bits = -log2(tot);
    const int index = ((ci * N_WTS + wi) * N_GEOMS + gi) * N_UGS + ug;
    if (size < 4096) {
        long long sr_avail = SG_LIMIT - HT_SG - gr;
        double upper_bits = raw_bits + log2((double)sr_avail);
        pthread_mutex_lock(&g_mtx);
        if (upper_bits > g_best_sub4096_bits ||
            (upper_bits == g_best_sub4096_bits && index < g_best_sub4096_index)) {
            g_best_sub4096_index = index;
            g_best_sub4096_bits = upper_bits;
            snprintf(g_best_sub4096_desc, sizeof(g_best_sub4096_desc),
                     "%d B K=%d r=%d b=%d u=%d c=[%d,%d,%d,%d,%d]E=%d wt=[%d,%d,%d,%d,%d] %s (raw=%.3f, sr_avail=%lld, upper_bits=%.3f, sv=%d)",
                     size, K, r, b, u, c[0], c[1], c[2], c[3], c[4], E,
                     wt[0], wt[1], wt[2], wt[3], wt[4], UGS[ug].name, raw_bits, sr_avail, upper_bits, sv);
        }
        pthread_mutex_unlock(&g_mtx);
    }

    double cs = 4294967296.0;
    double d_raw = floor(cs * pow(2.0, -128.002) / (tot * eta));
    if (d_raw < 1.0) return;
    if (d_raw > cs) d_raw = cs;
    uint64_t d3 = three_bits_upstream((uint64_t)d_raw);
    if (d3 == 0) return;
    double acc = ((double)d3 / cs) * eta;
    double bits = -log2(acc * tot);
    double cnt = -(40.0 + cs * log1p(acc < 0.5 ? -acc : -0.5) / log(2.0));
    long long sr = (long long)ceill((1.0L / (long double)acc) + (long double)(blk - 1) / (long double)eta);
    long long sg = HT_SG + gr + sr;

    if (bits >= 128.002 && cnt >= 64.0 && sg <= SG_LIMIT) {
        pthread_mutex_lock(&g_mtx);
        if (size <= 4096) g_passed_le4096++;
        if (size < 4096) g_passed_lt4096++;
        if (size == 4112) g_passed_4112++;
        if (size < g_best_sz) g_best_sz = size;
        if (size == 4096 && (sg < g_best_4096_sg ||
                             (sg == g_best_4096_sg && index < g_best_4096_index))) {
            g_best_4096_index = index;
            g_best_4096_sg = sg;
            snprintf(g_best_4096_desc, sizeof(g_best_4096_desc),
                     "4096 B K=%d r=%d b=%d u=%d c=[%d,%d,%d,%d,%d]E=%d wt=[%d,%d,%d,%d,%d] %s | raw=%.3f bits=%.4f d3=%llu sg=%lld sv=%d",
                     K, r, b, u, c[0], c[1], c[2], c[3], c[4], E,
                     wt[0], wt[1], wt[2], wt[3], wt[4], UGS[ug].name, raw_bits, bits,
                     (unsigned long long)d3, sg, sv);
        }
        if (size < 4096 || (size == 4096 && sg <= 4317255LL) || (size == 4112 && UGS[ug].Eu == 0)) {
            printf("  *** PAIRWISE PASS %4d B | K=%d r=%2d b=%d u=%d c=[%d,%d,%d,%d,%d] E=%d wt=[%d,%d,%d,%d,%d] %s | raw=%.3f bits=%.4f d3=%llu sg=%lld (gr=%lld sr=%lld) sv=%d rho=%.4f ***\n",
                   size, K, r, b, u, c[0], c[1], c[2], c[3], c[4], E,
                   wt[0], wt[1], wt[2], wt[3], wt[4], UGS[ug].name, raw_bits, bits,
                   (unsigned long long)d3, sg, gr, sr, sv, rho);
            fflush(stdout);
        }
        pthread_mutex_unlock(&g_mtx);
    }
}

static void *worker_fn(void *arg) {
    (void)arg;
    typedef double VecArr[Q_BMAX + 1][Q_BMAX + 1];
    VecArr *vec_r10 = search_require_memory(calloc(1, sizeof(VecArr)));
    VecArr *vec_r11 = search_require_memory(calloc(1, sizeof(VecArr)));
    VecArr *vec_r23 = search_require_memory(calloc(1, sizeof(VecArr)));
    VecArr *vec_r24 = search_require_memory(calloc(1, sizeof(VecArr)));
    Step2Tensor st;
    st.data = search_require_memory(malloc(sizeof(double) * (size_t)(Q_BMAX + 1) * (Q_BMAX + 1) * (Q_BMAX + 1)));

    for (;;) {
        pthread_mutex_lock(&g_mtx);
        int tid = g_next_task++;
        pthread_mutex_unlock(&g_mtx);
        if (tid >= N_CODES * N_WTS) break;

        int ci = tid / N_WTS;
        int wi = tid % N_WTS;
        const int *c = CODES[ci];
        int E = CODES[ci][5];
        const int *wt = WTS[wi];

        int own = 16 * (c[4] + 3) + 2*c[0] + 4*c[1] + 8*c[2] + 16*c[3] - 1;
        int need_b5 = 0, need_any = 0, need_k1 = 0;
        for (int gi = 0; gi < N_GEOMS; gi++) {
            int K = GEOMS[gi].K, r = GEOMS[gi].r, b = GEOMS[gi].b, u = GEOMS[gi].u;
            long long gr0 = (long long)K * (1LL << b) * (((1LL << u) + (long long)(r - 1) * 16LL) * own + (1LL << u)) - 1;
            if (HT_SG + gr0 <= SG_LIMIT) {
                need_any = 1;
                if (b == 5) need_b5 = 1;
                if (K == 1) need_k1 = 1;
            }
        }
        if (!need_any) continue;

        double f_bot[M_CUT + 1][M_CUT + 1];
        __int128 W1 = 0;
        compute_local_f(4, c, E, wt, M_CUT, f_bot, &W1);

        WTerm4 *live = NULL;
        int64_t Wp = 0;
        int nlive = build_weighted_pair_terms(4, c, E, wt, 1, &live, &Wp);
        int qmax_run = need_b5 ? 140 : 120;
        build_step2_tensor(live, nlive, Wp, qmax_run, &st);
        free(live);

        for (int q = 1; q <= qmax_run; q++) {
            double v[Q_BMAX + 1], nv[Q_BMAX + 1];
            v[0] = 0.0; for (int j = 1; j <= q; j++) v[j] = 1.0;
            for (int s = 0; s < 5; s++) { matvec_step2(&st, q, v, nv); memcpy(v, nv, sizeof(double) * (size_t)(q + 1)); }
            memcpy((*vec_r10)[q], v, sizeof(double) * (size_t)(q + 1));
            if (need_k1) {
                for (int s = 0; s < 7; s++) { matvec_step2(&st, q, v, nv); memcpy(v, nv, sizeof(double) * (size_t)(q + 1)); }
                memcpy((*vec_r24)[q], v, sizeof(double) * (size_t)(q + 1));
            }
            /* Backward evaluation: apply the outer singleton after all pair steps. */
            apply_single(q, f_bot, (*vec_r10)[q], (*vec_r11)[q]);
            if (need_k1) {
                memcpy(v, (*vec_r10)[q], sizeof(double) * (size_t)(q + 1));
                for (int s = 0; s < 6; s++) {
                    matvec_step2(&st, q, v, nv);
                    memcpy(v, nv, sizeof(double) * (size_t)(q + 1));
                }
                apply_single(q, f_bot, v, (*vec_r23)[q]);
            }
        }

        int local_tested = 0, all_three = 0;
        const int tilted = memcmp(wt, WTS[0], sizeof(WTS[0])) != 0;
        for (int gi = 0; gi < N_GEOMS; gi++) {
            int K = GEOMS[gi].K, r = GEOMS[gi].r, b = GEOMS[gi].b, u = GEOMS[gi].u;
            if (K == 1 && !need_k1) continue;
            if (b == 5 && !need_b5) continue;
            int qm = (b == 6) ? 120 : 140;
            const VecArr *va = (r == 10) ? vec_r10 : (r == 11) ? vec_r11 : (r == 23) ? vec_r23 : vec_r24;
            for (int ug = 0; ug < N_UGS; ug++) {
                if (UGS[ug].u != u) continue;
                eval_from_vec(ci, wi, gi, ug, *va, qm, W1, Wp);
                local_tested++;
                if (tilted && UGS[ug].Eu > 0) all_three++;
            }
        }
        pthread_mutex_lock(&g_mtx);
        g_tested += local_tested;
        g_all_three += all_three;
        pthread_mutex_unlock(&g_mtx);
    }

    free(st.data);
    free(vec_r10); free(vec_r11); free(vec_r23); free(vec_r24);
    return NULL;
}

int main(void) {
    init_tables();
    for (int g = 0; g < N_UGS; g++) {
        compute_local_f(UGS[g].u, UGS[g].cu, UGS[g].Eu, uniform_guard_weights, M_CUT, gu_tabs[g], &Wu_tabs[g]);
    }
    run_self_checks();

    printf("=== SIGNER-MATCHED SIMULTANEOUS 3-WAY SWEEP (BGS-1 + BGS-2P + BGS-5) AT Q=2^40 (EXACT ht_sg=%lld) ===\n", HT_SG);
    printf("Testing %d codes x %d weights x %d geometries (K=1,2; size <= 4,112 B) x height-compatible uniform top guards or unguarded controls (all pairwise-coupled)...\n",
           N_CODES, N_WTS, N_GEOMS);
    fflush(stdout);

    pthread_t th[NTHREADS];
    int started = 0;
    for (; started < NTHREADS; started++) {
        if (pthread_create(&th[started], NULL, worker_fn, NULL) != 0) {
            worker_fn(NULL);
            break;
        }
    }
    for (int i = 0; i < started; i++) {
        if (pthread_join(th[i], NULL) != 0) {
            fputs("Could not join a parameter search worker.\n", stderr);
            return EXIT_FAILURE;
        }
    }

    printf("=== 3-WAY SWEEP DONE! Tested=%d configs | Passed<4096B=%d | Passed<=4096B=%d | Passed4112B=%d | BestSize=%d B ===\n",
           g_tested, g_passed_lt4096, g_passed_le4096, g_passed_4112, g_best_sz);
    printf("Three enabled mechanisms: %d entries; controls: %d entries.\n",
           g_all_three, g_tested - g_all_three);
    printf("Best 4,096 B (pairwise grid): %s\n", g_best_4096_desc);
    printf("Closest sub-4,096 B relaxed estimate: %s\n", g_best_sub4096_desc);
    /* Independent audit of this fixed grid with the C signer's conventions. */
    if (g_tested != 10640 || g_all_three != 7040 || g_passed_lt4096 != 0 ||
        g_passed_le4096 != 31 || g_passed_4112 != 5 ||
        fabs(g_best_sub4096_bits - 126.464) > 0.0005) {
        fputs("The result differs from the signer-matched grid fixture.\n", stderr);
        return 1;
    }
    return 0;
}
