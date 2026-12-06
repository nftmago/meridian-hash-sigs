/*
 * Phase 3 Sweep E:
 * Six-code comparison of uncoupled, pairwise and experimental three-layer blocks.
 * Every geometry here contains complete blocks at all three widths. The reference
 * signer implements widths 1 and 2. Width 3 is a numerical control for Table 2.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include "search_alloc.h"

typedef struct { int64_t n0i, n1i, n0o, n1o; double coeff; } Term4;

static int cmp_t4(const void *a, const void *b) {
    const Term4 *x = (const Term4 *)a, *y = (const Term4 *)b;
    if (x->n0i != y->n0i) return (x->n0i < y->n0i) ? -1 : 1;
    if (x->n1i != y->n1i) return (x->n1i < y->n1i) ? -1 : 1;
    if (x->n0o != y->n0o) return (x->n0o < y->n0o) ? -1 : 1;
    if (x->n1o != y->n1o) return (x->n1o < y->n1o) ? -1 : 1;
    return 0;
}

static long double lc_big(long double n, int k) {
    long double s = 0.0L;
    for (int i = 0; i < k; i++) s += logl(n - (long double)i);
    return s - lgammal((long double)(k + 1));
}

static int build_kway_terms(int L, const int *c, int E, int k_c, int coupled,
                            Term4 **live_out, int *nw_out) {
    int k = L + 1;
    int act_idx[8], na = 0;
    for (int j = 0; j < k; j++) if (c[j] > 0) act_idx[na++] = j;
    int Ktot = k_c * na;
    if (Ktot > 13) return -1;

    int caps[14];
    for (int i = 0; i < Ktot; i++) caps[i] = c[act_idx[i % na]];

    int cap_w = 4096, nw = 0;
    int (*words)[14] = search_require_memory(malloc((size_t)cap_w * sizeof(*words)));
    int cur[14] = {0}, st_j[20], st_x[20], st_rem[20], sp = 1;
    st_j[0] = 0; st_x[0] = 0; st_rem[0] = k_c * E;
    while (sp > 0) {
        int j = st_j[sp - 1], x = st_x[sp - 1], rem = st_rem[sp - 1];
        if (j == Ktot) {
            if (rem == 0) {
                int ok = 1;
                if (!coupled) {
                    for (int g = 0; g < k_c; g++) {
                        int s = 0;
                        for (int i = 0; i < na; i++) s += cur[g * na + i];
                        if (s != E) { ok = 0; break; }
                    }
                }
                if (ok) {
                    if (nw == cap_w) {
                        cap_w *= 2;
                        words = search_require_memory(realloc(words, (size_t)cap_w * sizeof(*words)));
                    }
                    memcpy(words[nw++], cur, sizeof(cur));
                }
            }
            sp--; continue;
        }
        int rem_cap = 0; for (int ii = j + 1; ii < Ktot; ii++) rem_cap += caps[ii];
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

    int np = 1; for (int g = 0; g < k_c; g++) np *= no;
    typedef struct { int unc, chk, w, hn; } PathTuple;
    PathTuple in_p[256], out_p[256];
    for (int idx = 0; idx < np; idx++) {
        int tmp = idx, oo[3];
        for (int g = k_c - 1; g >= 0; g--) { oo[g] = tmp % no; tmp /= no; }
        int wt = 1; for (int g = 0; g < k_c; g++) wt *= o_w[oo[g]];
        int hn = (oo[k_c - 1] == 0) ? 1 : 0;
        int iu = o_unc[oo[0]], ic = o_chk[oo[0]];
        int ou = 0, oc = 0;
        for (int g = 1; g < k_c; g++) {
            if (oo[g - 1] == 0) {
                iu |= (o_unc[oo[g]] << (g * na));
                ic |= (o_chk[oo[g]] << (g * na));
                ou |= (o_unc[oo[g]] << (g * na));
                oc |= (o_chk[oo[g]] << (g * na));
            }
        }
        in_p[idx]  = (PathTuple){ iu, ic, wt, hn };
        out_p[idx] = (PathTuple){ ou, oc, wt, hn };
    }

    int nS = 1 << Ktot;
    int cap_r = 65536, nraw = 0;
    Term4 *raw = search_require_memory(malloc((size_t)cap_r * sizeof(Term4)));
    int *sos = search_require_memory(malloc((size_t)nS * sizeof(int)));

    for (int ei = 0; ei < nw; ei++) {
        const int *e = words[ei];
        memset(sos, 0, (size_t)nS * sizeof(int));
        for (int ej = 0; ej < nw; ej++) {
            int m = 0; const int *w = words[ej];
            for (int j = 0; j < Ktot; j++) if (w[j] < e[j]) m |= (1 << j);
            sos[m]++;
        }
        for (int j = 0; j < Ktot; j++) {
            int bit = 1 << j;
            for (int base = 0; base < nS; base += (bit << 1))
                for (int off = 0; off < bit; off++) sos[base + off] += sos[base + bit + off];
        }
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
                raw = search_require_memory(realloc(raw, (size_t)cap_r * sizeof(*raw)));
            }
            raw[nraw++] = (Term4){ n0i, n1i, n0o, n1o, (__builtin_popcount((unsigned)S) & 1) ? -1.0 : 1.0 };
        }
    }
    free(sos); free(words);

    qsort(raw, (size_t)nraw, sizeof(Term4), cmp_t4);
    int nlive = 0;
    for (int i = 0; i < nraw; ) {
        int j = i + 1; double cs = raw[i].coeff;
        while (j < nraw && cmp_t4(&raw[i], &raw[j]) == 0) { cs += raw[j].coeff; j++; }
        if (fabs(cs) > 0.5) raw[nlive++] = (Term4){ raw[i].n0i, raw[i].n1i, raw[i].n0o, raw[i].n1o, cs };
        i = j;
    }
    *live_out = raw;
    *nw_out = nw;
    return nlive;
}

static void compute_cover_kway(int L, int r, int u, int k_c, int qmax,
                               const Term4 *live, int nlive, int nw, double *cover_b) {
    int nsteps = r / k_c;
    double tk = pow((double)(1 << L), (double)k_c);
    double inv_d = 1.0 / (tk * (double)nw);
    double inv_nw = 1.0 / (double)nw;

    static double in_u[141][141];
    double pu = 1.0 / (double)(1 << u);
    memset(in_u, 0, sizeof(in_u));
    in_u[0][0] = 1.0;
    for (int n = 1; n <= qmax; n++) {
        in_u[n][0] = in_u[n - 1][0] * (1.0 - pu);
        for (int j = 1; j <= n; j++) in_u[n][j] = in_u[n - 1][j] * (1.0 - pu) + in_u[n - 1][j - 1] * pu;
    }

    cover_b[0] = 0.0;
    for (int q = 1; q <= qmax; q++) {
        long double vec[141], nxt[141];
        static long double Mld[141][141];
        memset(Mld, 0, sizeof(Mld));
        for (int ti = 0; ti < nlive; ti++) {
            long double p0i = (long double)live[ti].n0i * (long double)inv_d;
            long double p1i = (long double)live[ti].n1i * (long double)inv_d;
            long double p0o = (long double)live[ti].n0o * (long double)inv_d;
            long double p1o = (long double)live[ti].n1o * (long double)inv_d;
            long double cf = (long double)live[ti].coeff * (long double)inv_nw;
            long double pin[141][141], pout[141][141];
            pin[0][0] = 1.0L; pout[0][0] = 1.0L;
            for (int kk = 1; kk <= q; kk++) {
                pin[kk][0] = pin[kk - 1][0] * p0i;
                pout[kk][0] = pout[kk - 1][0] * p0o;
                for (int z = 1; z < kk; z++) {
                    pin[kk][z] = pin[kk - 1][z] * p0i + pin[kk - 1][z - 1] * p1i;
                    pout[kk][z] = pout[kk - 1][z] * p0o + pout[kk - 1][z - 1] * p1o;
                }
                pin[kk][kk] = pin[kk - 1][kk - 1] * p1i;
                pout[kk][kk] = pout[kk - 1][kk - 1] * p1o;
            }
            for (int jin = 1; jin <= q; jin++) {
                int rem = q - jin;
                for (int z1 = 0; z1 <= jin; z1++) {
                    long double v1 = cf * pin[jin][z1];
                    if (v1 == 0.0L) continue;
                    for (int z2 = 0; z2 <= rem; z2++)
                        Mld[jin][z1 + z2] += v1 * pout[rem][z2];
                }
            }
        }
        vec[0] = 0.0L;
        for (int j = 1; j <= q; j++) vec[j] = 1.0L;
        for (int st = 0; st < nsteps; st++) {
            nxt[0] = 0.0L;
            for (int j = 1; j <= q; j++) {
                long double s = 0.0L;
                for (int j2 = 1; j2 <= q; j2++) s += Mld[j][j2] * vec[j2];
                nxt[j] = s;
            }
            memcpy(vec, nxt, sizeof(long double) * (size_t)(q + 1));
        }
        long double cv = 0.0L;
        for (int j = 1; j <= q; j++) cv += (long double)in_u[q][j] * vec[j];
        cover_b[q] = (double)cv;
    }
}

static double eval_raw_bits(int q_log2, int h, int K, int b, int qmax, const double *cover_b) {
    long double q_s = powl(2.0L, (long double)q_log2);
    int x = (K == 1) ? (h + b) : h;
    long double lpx = -(long double)x * logl(2.0L), l1px = log1pl(-powl(2.0L, -(long double)x));
    long double tail_lp = lc_big(q_s, qmax + 1) - (long double)x * (qmax + 1) * logl(2.0L);
    long double tot = (tail_lp < 0.0L) ? expl(tail_lp) : 1.0L;
    if (K == 1) {
        for (int q = 1; q <= qmax; q++) {
            long double pq = expl(lc_big(q_s, q) + q * lpx + (q_s - q) * l1px);
            tot += pq * (long double)cover_b[q];
        }
    } else {
        static double in_b[141][141];
        double pb = 1.0 / (double)(1 << b);
        memset(in_b, 0, sizeof(in_b)); in_b[0][0] = 1.0;
        for (int n = 1; n <= qmax; n++) {
            in_b[n][0] = in_b[n - 1][0] * (1.0 - pb);
            for (int j = 1; j <= n; j++) in_b[n][j] = in_b[n - 1][j] * (1.0 - pb) + in_b[n - 1][j - 1] * pb;
        }
        for (int q = 1; q <= qmax; q++) {
            long double pq = expl(lc_big(q_s, q) + q * lpx + (q_s - q) * l1px);
            long double p1 = 0.0L;
            for (int qb = 1; qb <= q; qb++) p1 += (long double)in_b[q][qb] * (long double)cover_b[qb];
            tot += pq * powl(p1, (long double)K);
        }
    }
    return (double)(-log2l(tot));
}

int main(void) {
    printf("=== PHASE 3 SWEEP E: MULTI-CODE 1-WAY vs 2-WAY vs 3-WAY BGS-5 COUPLING STUDY (6 CODES) ===\n");
    struct { const char *name; int L; int c[6]; int E; int qlog; int h; int K; int r; int b; int u; int qmax; } cases[] = {
        {"128f-like L=2 [1,1,2] E=2 (r=6)",       2, {1,1,2},       2, 64, 66, 6,  6, 1, 2, 40},
        {"128f-like L=2 [1,2,2] E=2 (r=6)",       2, {1,2,2},       2, 64, 66, 6,  6, 1, 2, 40},
        {"L=3 small [0,1,1,2] E=2 (r=18)",        3, {0,1,1,2},     2, 40, 30, 1, 18, 6, 3, 116},
        {"L=4 BTC [0,1,1,1,2] E=2 (r=24)",        4, {0,1,1,1,2},   2, 40, 30, 1, 24, 6, 3, 116},
        {"L=4 sparse [0,0,1,1,2] E=2 (r=24)",     4, {0,0,1,1,2},   2, 40, 30, 1, 24, 6, 3, 116},
        {"L=4 balanced [0,1,1,1,1] E=2 (r=24)",   4, {0,1,1,1,1},   2, 40, 30, 1, 24, 6, 3, 116},
    };
    /* Published Table 2 raw coverage scores, rounded to four decimal places. */
    const double expected[][3] = {
        {120.3029, 123.5116, 123.3237}, {126.3585, 128.3086, 128.2069},
        {44.4604, 45.4014, 45.2581}, {108.5952, 109.6225, 109.1668},
        {104.6540, 106.2227, 105.3814}, {103.6635, 103.0360, 102.3813},
    };
    int nc = (int)(sizeof(cases) / sizeof(cases[0]));
    for (int i = 0; i < nc; i++) {
        double raw[4] = {0};
        int nws[4] = {0};
        for (int kc = 1; kc <= 3; kc++) {
            if (cases[i].r % kc != 0) {
                fprintf(stderr, "Table 2 geometry contains a partial width-%d block.\n", kc);
                return 1;
            }
            Term4 *live = NULL; int nw = 0;
            int nlive = build_kway_terms(cases[i].L, cases[i].c, cases[i].E, kc, 1, &live, &nw);
            double cov[141];
            compute_cover_kway(cases[i].L, cases[i].r, cases[i].u, kc, cases[i].qmax, live, nlive, nw, cov);
            raw[kc] = eval_raw_bits(cases[i].qlog, cases[i].h, cases[i].K, cases[i].b, cases[i].qmax, cov);
            nws[kc] = nw;
            free(live);
            if (!isfinite(raw[kc]) || fabs(raw[kc] - expected[i][kc - 1]) > 0.00005) {
                fprintf(stderr, "Table 2 mismatch for %s at width %d: %.8f\n",
                        cases[i].name, kc, raw[kc]);
                return 1;
            }
        }
        printf("  %-36s | k=1 (N=%3d): %8.4f | k=2 (N=%4d): %8.4f (%+7.4f) | k=3 (N=%5d): %8.4f (%+7.4f vs k=2)\n",
               cases[i].name, nws[1], raw[1], nws[2], raw[2], raw[2] - raw[1],
               nws[3], raw[3], raw[3] - raw[2]);
        fflush(stdout);
    }
    return 0;
}
