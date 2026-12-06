/*
 * Phase 3 Sweep C: Heavy BGS-2P Top-Tree Guards (b-tree & u-tree chains up to c_g <= 32,
 *                  still < 0.08% of graph hashes & sv <= 1,600 << 2,193 SLH-DSA)
 * Explores MinSize frontier across Q in {2^20, 2^24, 2^28, 2^40, 2^64} (w=16 and w=256).
 *
 * Uses floating-point local coverage tables and a binomial tail cutoff of 2^-170.
 * Thresholds retain the three highest set bits. The independent Python auditor
 * checks the five reported compact heavy-guard profiles.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define MC 20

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

static __int128 code_size_128(int k, const int *c, int E) {
    __int128 dp[256];
    memset(dp, 0, sizeof(dp));
    dp[0] = 1;
    int maxs = 0;
    for (int j = 0; j < k; j++) {
        if (c[j] < 0) return 0;
        __int128 nxt[256];
        memset(nxt, 0, sizeof(nxt));
        for (int s = 0; s <= maxs; s++) {
            __int128 v = dp[s];
            if (!v) continue;
            int lim = c[j];
            if (s + lim > E) lim = E - s;
            for (int x = 0; x <= lim; x++) nxt[s + x] += v;
        }
        maxs += c[j];
        if (maxs > E) maxs = E;
        memcpy(dp, nxt, sizeof(dp));
    }
    return dp[E];
}

static void local_f_lr(int L, const int *c, int E, double f[MC + 1][MC + 1], double *N_out) {
    int k = L + 1;
    memset(f, 0, sizeof(double) * (MC + 1) * (MC + 1));
    if (E == 0) {
        *N_out = 1.0;
        for (int m = 1; m <= MC; m++)
            for (int v = 1; v <= m; v++) f[m][v] = 1.0;
        return;
    }
    __int128 N128 = code_size_128(k, c, E);
    double N = (double)N128;
    *N_out = N;
    if (N <= 0.0) return;

    int mid = k / 2, kL = mid, kR = k - mid;
    int nL = 1 << kL, nR = 1 << kR, nS = 1 << k;
    double t1 = (double)((1 << L) - 1);
    long double acc[MC + 1][MC + 1];
    memset(acc, 0, sizeof(acc));

    int cur[10], st_j[16], st_x[16], st_rem[16], sp = 1;
    st_j[0] = 0; st_x[0] = 0; st_rem[0] = E;
    double Lpoly[32][164], Rpoly[32][164], A[512];
    int Lok[32], Rok[32];

    while (sp > 0) {
        int j = st_j[sp - 1], x = st_x[sp - 1], rem = st_rem[sp - 1];
        if (j == k) {
            if (rem == 0) {
                for (int sl = 0; sl < nL; sl++) {
                    int ok = 1, bL[5];
                    for (int i = 0; i < kL; i++) {
                        bL[i] = ((sl >> i) & 1) ? (cur[i] - 1) : c[i];
                        if (bL[i] < 0) { ok = 0; break; }
                    }
                    Lok[sl] = ok;
                    if (ok) {
                        double dp[164] = {0}; dp[0] = 1.0; int ms = 0;
                        for (int i = 0; i < kL; i++) {
                            double nxt[164] = {0}; int lim = bL[i];
                            for (int s = 0; s <= ms; s++) {
                                double v = dp[s]; if (v == 0.0) continue;
                                int mx = (s + lim <= E) ? lim : (E - s);
                                for (int xx = 0; xx <= mx; xx++) nxt[s + xx] += v;
                            }
                            ms += lim; if (ms > E) ms = E;
                            memcpy(dp, nxt, sizeof(double) * (size_t)(E + 1));
                        }
                        memcpy(Lpoly[sl], dp, sizeof(double) * (size_t)(E + 1));
                    }
                }
                for (int sr = 0; sr < nR; sr++) {
                    int ok = 1, bR[5];
                    for (int i = 0; i < kR; i++) {
                        bR[i] = ((sr >> i) & 1) ? (cur[mid + i] - 1) : c[mid + i];
                        if (bR[i] < 0) { ok = 0; break; }
                    }
                    Rok[sr] = ok;
                    if (ok) {
                        double dp[164] = {0}; dp[0] = 1.0; int ms = 0;
                        for (int i = 0; i < kR; i++) {
                            double nxt[164] = {0}; int lim = bR[i];
                            for (int s = 0; s <= ms; s++) {
                                double v = dp[s]; if (v == 0.0) continue;
                                int mx = (s + lim <= E) ? lim : (E - s);
                                for (int xx = 0; xx <= mx; xx++) nxt[s + xx] += v;
                            }
                            ms += lim; if (ms > E) ms = E;
                            memcpy(dp, nxt, sizeof(double) * (size_t)(E + 1));
                        }
                        memcpy(Rpoly[sr], dp, sizeof(double) * (size_t)(E + 1));
                    }
                }
                for (int sr = 0; sr < nR; sr++) {
                    int base = sr << kL;
                    if (!Rok[sr]) { for (int sl = 0; sl < nL; sl++) A[base | sl] = 0.0; continue; }
                    for (int sl = 0; sl < nL; sl++) {
                        if (!Lok[sl]) { A[base | sl] = 0.0; continue; }
                        double tot = 0.0;
                        for (int s = 0; s <= E; s++) tot += Lpoly[sl][s] * Rpoly[sr][E - s];
                        A[base | sl] = tot / N;
                    }
                }
                for (int S = 0; S < nS; S++) {
                    long double a = (long double)A[S];
                    long double d = 0.0L;
                    for (int jj = 0; jj < L; jj++)
                        if (!(S & (1 << jj)))
                            d += (long double)(1 << (L - 1 - jj)) * (long double)A[S & ((1 << jj) - 1)];
                    d /= (long double)t1;
                    long double sgn = (__builtin_popcount((unsigned)S) & 1) ? -1.0L : 1.0L;
                    long double ap[MC + 1], dp_[MC + 1];
                    ap[0] = 1.0L; dp_[0] = 1.0L;
                    for (int p = 1; p <= MC; p++) { ap[p] = ap[p - 1] * a; dp_[p] = dp_[p - 1] * d; }
                    for (int m = 1; m <= MC; m++)
                        for (int v = 1; v <= m; v++) acc[m][v] += sgn * ap[v] * dp_[m - v];
                }
            }
            sp--; continue;
        }
        int rem_cap = 0;
        for (int ii = j + 1; ii < k; ii++) rem_cap += c[ii];
        int xmin = rem - rem_cap; if (xmin < 0) xmin = 0;
        if (x < xmin) x = xmin;
        int xmax = c[j] < rem ? c[j] : rem;
        if (x > xmax) { sp--; continue; }
        cur[j] = x; st_x[sp - 1] = x + 1;
        st_j[sp] = j + 1; st_x[sp] = 0; st_rem[sp] = rem - x; sp++;
    }
    for (int m = 1; m <= MC; m++)
        for (int v = 1; v <= m; v++) {
            double val = (double)(acc[m][v] / (long double)N);
            if (val < 0.0) val = 0.0;
            if (val > 1.0) val = 1.0;
            f[m][v] = val;
        }
}

static void make_binom(int qmax, double p, double rows[61][61]) {
    memset(rows, 0, sizeof(double) * 61 * 61);
    rows[0][0] = 1.0;
    for (int n = 1; n <= qmax; n++) {
        rows[n][0] = rows[n - 1][0] * (1.0 - p);
        for (int j = 1; j <= n; j++)
            rows[n][j] = rows[n - 1][j] * (1.0 - p) + rows[n - 1][j - 1] * p;
    }
}

static long double log_choose_big(long double n, int k) {
    long double s = 0.0L;
    for (int i = 0; i < k; i++) s += logl(n - (long double)i);
    return s - lgammal((long double)(k + 1));
}

typedef struct {
    const char *name;
    int h_tree;
    int c[8];
    int E;
    double g[MC + 1][MC + 1];
    double N;
    long long gr;
    int sv;
} TopGuard;

static void init_tg(TopGuard *tg, const char *name, int dh, const int *cg, int Eg) {
    tg->name = name;
    tg->h_tree = dh;
    for (int i = 0; i < dh; i++) tg->c[i] = cg[i];
    tg->c[dh] = 0;
    tg->E = Eg;
    local_f_lr(dh, tg->c, Eg, tg->g, &tg->N);
    tg->gr = 0; tg->sv = Eg;
    for (int i = 0; i < dh; i++) { tg->gr += (1LL << (i + 1)) * cg[i]; tg->sv += cg[i]; }
}

static void eval_cfg(int q_log2, int h, int d, int w, int L, int r,
                     const int *c, int E, double f_bot[MC + 1][MC + 1], double N_bot,
                     const TopGuard *tb, const TopGuard *tu, int *best_sz) {
    int b = tb->h_tree, u = tu->h_tree;
    int hp = h / d;
    int l = (w == 16) ? 32 : 16;
    int thl = (w == 16) ? 9 : 5;
    int swn = (w == 16) ? 240 : 2040;
    long long merkle = (1LL << hp) * (l + l * (w - 1) + thl) + ((1LL << hp) - 1);
    long long wots_search = (w == 16) ? 66 : 749; /* Exact wots_c_attempts(w, swn) */
    long long wots_ver = ((w - 1) * l - swn) + 1 + thl;
    long long ht_sg = 7 + (long long)d * merkle + (long long)d * wots_search - wots_ver - hp;
    int ht_sz = 16 + d * (4 + 16 * (l + hp));
    int ht_sv = 4 + d * (int)wots_ver + h;

    int size = ht_sz + 4 + 16 * (b + u + r * (L + 1));
    if (size > *best_sz) return;

    int t = 1 << L, B = 1 << b, O = 1 << u;
    long long own = (long long)t * (c[L] + 3) - 1;
    for (int j = 0; j < L; j++) own += (1LL << (j + 1)) * c[j];
    long long gr = (long long)B * (((long long)O + (long long)(r - 1) * t) * own + tu->gr + O) + tb->gr - 1;
    if (ht_sg + gr > (1LL << 27)) return;

    long double q_s = powl(2.0L, (long double)q_log2);
    int x = (tb->E > 0) ? h : (h + b);
    int qmax = 8;
    while (qmax < 60) {
        long double lt = log_choose_big(q_s, qmax + 1) - (long double)x * (qmax + 1) * logl(2.0L);
        if (lt <= -170.0L * logl(2.0L)) break;
        qmax++;
    }
    if (qmax >= 60) return;

    double in_own[61][61], in_u[61][61], in_b[61][61];
    make_binom(qmax, 1.0 / (double)t, in_own);
    make_binom(qmax, 1.0 / (double)O, in_u);
    make_binom(qmax, 1.0 / (double)B, in_b);

    double cover_b[61];
    cover_b[0] = 0.0;
    for (int qb = 1; qb <= qmax; qb++) {
        double step[61][61];
        for (int j = 1; j <= qb; j++) {
            memset(step[j], 0, sizeof(double) * (size_t)(qb + 1));
            for (int v = 1; v <= j; v++) {
                double fv = (j <= MC) ? f_bot[j][v] : 1.0;
                double a = in_own[j][v] * fv;
                if (a > 0.0) {
                    int rem = qb - j;
                    for (int ex = 0; ex <= rem; ex++) step[j][v + ex] += a * in_own[rem][ex];
                }
            }
        }
        double vec[61], nxt[61];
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
        double cv = 0.0;
        for (int j = 1; j <= qb; j++)
            cv += in_u[qb][j] * ((tu->E > 0 && qb <= MC) ? tu->g[qb][j] : 1.0) * vec[j];
        cover_b[qb] = cv;
    }

    long double lpx = -(long double)x * logl(2.0L);
    long double l1px = log1pl(-powl(2.0L, -(long double)x));
    long double tail_lp = log_choose_big(q_s, qmax + 1) - (long double)x * (qmax + 1) * logl(2.0L);
    double tot = (tail_lp < 0.0L) ? (double)expl(tail_lp) : 1.0;
    for (int q = 1; q <= qmax; q++) {
        double pq = (double)expl(log_choose_big(q_s, q) + q * lpx + (q_s - (long double)q) * l1px);
        double pi = 0.0;
        if (tb->E > 0) {
            for (int qb = 1; qb <= q; qb++)
                pi += in_b[q][qb] * ((q <= MC) ? tb->g[q][qb] : 1.0) * cover_b[qb];
        } else {
            pi = cover_b[q];
        }
        tot += pq * pi;
    }

    long double log2_W = (long double)r * log2l((long double)N_bot) + log2l((long double)tb->N) + log2l((long double)tu->N);
    int eb = (int)ceill(log2_W - 1e-12L);
    double eta = (double)powl(2.0L, log2_W - (long double)eb);
    int blk = (32 + h + b + u + r * L + eb + 127) / 128;
    int fts_sv = blk + b + tb->sv + u + tu->sv + r * (E + L + 1);
    for (int j = 0; j < L; j++) fts_sv += r * c[j];
    int sv = ht_sv + fts_sv;
    if (w == 16 && sv > 1600) return;

    double cs = 4294967296.0;
    double d_raw = floor(cs * pow(2.0, -128.002) / (tot * eta));
    if (d_raw < 1.0) return;
    if (d_raw > cs) d_raw = cs;
    uint64_t d3 = three_bits_upstream((uint64_t)d_raw);
    if (d3 == 0) return;
    double acc = ((double)d3 / cs) * eta;
    double bits = -log2(acc * tot);
    double cnt = -((double)q_log2 + cs * log1p(acc < 0.5 ? -acc : -0.5) / log(2.0));
    long long sr = (long long)ceill((1.0L / (long double)acc) + (long double)(blk - 1) / (long double)eta);
    long long sg = ht_sg + gr + sr;
    if (bits >= 128.002 && cnt >= 64.0 && sg <= (1LL << 27)) {
        if (size < *best_sz) *best_sz = size;
        printf("  *** RECORD Q=2^%d w=%3d | %4d B (FTS=%3d B) | h=%2d d=%d L=%d r=%d | %s + %s | raw=%.3f bits=%.4f d3=%llu | kg=%lld sg=%lld (gr=%lld sr=%lld) sv=%d ***\n",
               q_log2, w, size, size - ht_sz, h, d, L, r, tb->name, tu->name,
               -log2(tot), bits, (unsigned long long)d3, merkle, sg, gr, sr, sv);
        fflush(stdout);
    }
}

int main(void) {
    printf("=== PHASE 3 SWEEP C: HEAVY BGS-2P TOP GUARDS (b-tree & u-tree up to c_g<=32, sv<=1600) ===\n");

    TopGuard bs[8], us[8];
    int nb = 0, nu = 0;
    int cb3_24[3] = {24,24,24}, cb3_32[3] = {32,32,32};
    int cb4_16[4] = {16,16,16,16}, cb4_24[4] = {24,24,24,24}, cb4_32[4] = {32,32,32,32};
    int cb5_12[5] = {12,12,12,12,12}, cb5_16[5] = {16,16,16,16,16};
    init_tg(&bs[nb++], "b3[24]E36", 3, cb3_24, 36);
    init_tg(&bs[nb++], "b3[32]E48", 3, cb3_32, 48);
    init_tg(&bs[nb++], "b4[16]E32", 4, cb4_16, 32);
    init_tg(&bs[nb++], "b4[24]E48", 4, cb4_24, 48);
    init_tg(&bs[nb++], "b4[32]E64", 4, cb4_32, 64);
    init_tg(&bs[nb++], "b5[12]E30", 5, cb5_12, 30);
    init_tg(&bs[nb++], "b5[16]E40", 5, cb5_16, 40);

    int cu4_16[4] = {16,16,16,16}, cu4_24[4] = {24,24,24,24};
    int cu5_12[5] = {12,12,12,12,12}, cu5_16[5] = {16,16,16,16,16}, cu5_20[5] = {20,20,20,20,20};
    int cu6_10[6] = {10,10,10,10,10,10}, cu6_12[6] = {12,12,12,12,12,12};
    init_tg(&us[nu++], "u4[16]E32", 4, cu4_16, 32);
    init_tg(&us[nu++], "u4[24]E48", 4, cu4_24, 48);
    init_tg(&us[nu++], "u5[12]E30", 5, cu5_12, 30);
    init_tg(&us[nu++], "u5[16]E40", 5, cu5_16, 40);
    init_tg(&us[nu++], "u5[20]E50", 5, cu5_20, 50);
    init_tg(&us[nu++], "u6[10]E30", 6, cu6_10, 30);
    init_tg(&us[nu++], "u6[12]E36", 6, cu6_12, 36);

    for (int i = 0; i < nb; i++) printf("  B-guard %-10s: N=%.0f (%.2f bits) gr=%lld sv=%d\n", bs[i].name, bs[i].N, log2(bs[i].N), bs[i].gr, bs[i].sv);
    for (int i = 0; i < nu; i++) printf("  U-guard %-10s: N=%.0f (%.2f bits) gr=%lld sv=%d\n", us[i].name, us[i].N, log2(us[i].N), us[i].gr, us[i].sv);
    fflush(stdout);

    int c7a[8] = {5,5,6,6,6,7,7,9};
    double f7a[MC + 1][MC + 1], N7a;
    local_f_lr(7, c7a, 17, f7a, &N7a);
    printf("  Inner L=7a [5,5,6,6,6,7,7,9] E=17: N=%.0f (%.2f bits)\n", N7a, log2(N7a));

    int c7b[8] = {6,6,7,7,8,8,9,11};
    double f7b[MC + 1][MC + 1], N7b;
    local_f_lr(7, c7b, 22, f7b, &N7b);
    printf("  Inner L=7b [6,6,7,7,8,8,9,11] E=22: N=%.0f (%.2f bits)\n", N7b, log2(N7b));

    int c8a[9] = {4,4,5,5,5,6,6,7,9};
    double f8a[MC + 1][MC + 1], N8a;
    local_f_lr(8, c8a, 24, f8a, &N8a);
    printf("  Inner L=8a [4,4,5,5,5,6,6,7,9] E=24: N=%.0f (%.2f bits)\n", N8a, log2(N8a));
    fflush(stdout);

    int budgets[] = {20, 24, 28, 40, 64};
    int best_w16[5] = {2060, 2124, 2188, 2492, 3828};
    int best_w256[5] = {1548, 1612, 1692, 2144, 3064};

    for (int bi = 0; bi < 5; bi++) {
        int q = budgets[bi];
        int d_list[3], nd = 0;
        if (q <= 28) { d_list[0] = 2; nd = 1; }
        else if (q == 40) { d_list[0] = 2; d_list[1] = 3; nd = 2; }
        else { d_list[0] = 4; d_list[1] = 5; nd = 2; }

        int h_lo = (q == 20) ? 18 : (q == 24) ? 22 : (q == 28) ? 26 : (q == 40) ? 32 : 56;
        int h_hi = (q == 20) ? 26 : (q == 24) ? 30 : (q == 28) ? 34 : (q == 40) ? 42 : 64;

        for (int di = 0; di < nd; di++) {
            int d = d_list[di];
            for (int h = h_lo; h <= h_hi; h++) {
                if (h % d != 0) continue;
                for (int ib = 0; ib < nb; ib++) {
                    for (int iu = 0; iu < nu; iu++) {
                        for (int r = 3; r <= 4; r++) {
                            eval_cfg(q, h, d, 16,  7, r, c7a, 17, f7a, N7a, &bs[ib], &us[iu], &best_w16[bi]);
                            eval_cfg(q, h, d, 256, 7, r, c7a, 17, f7a, N7a, &bs[ib], &us[iu], &best_w256[bi]);
                            eval_cfg(q, h, d, 16,  7, r, c7b, 22, f7b, N7b, &bs[ib], &us[iu], &best_w16[bi]);
                            eval_cfg(q, h, d, 256, 7, r, c7b, 22, f7b, N7b, &bs[ib], &us[iu], &best_w256[bi]);
                        }
                        eval_cfg(q, h, d, 16,  8, 3, c8a, 24, f8a, N8a, &bs[ib], &us[iu], &best_w16[bi]);
                        eval_cfg(q, h, d, 256, 8, 3, c8a, 24, f8a, N8a, &bs[ib], &us[iu], &best_w256[bi]);
                    }
                }
            }
        }
    }
    printf("\n=== BEST SIZES INCLUDING THE STARTING INCUMBENTS ===\n");
    for (int bi = 0; bi < 5; bi++)
        printf("  Q=2^%d: w=16 -> %d B | w=256 -> %d B\n", budgets[bi], best_w16[bi], best_w256[bi]);
    return 0;
}
