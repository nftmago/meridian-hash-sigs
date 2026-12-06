/*
 * Exploratory q=1 and q=2 comparison of a single sum across all layers with
 * one sum per layer. The reference pairwise construction uses two-layer sums.
 *
 * Computes the exact 3-variable generating function:
 *   F(x, y, z) = init^T * M(x, y, z)^r * [1, 1, 1]^T
 * and extracts [x^{E_tot} y^{E_tot} z^{E_tot}] F(x, y, z) via saddle-point
 * scaled 3D DFT (contour integral at optimal radius rho).
 *
 * Compile & run: clang -O3 global_bgs_q2.c -lm -o global_bgs_q2 && ./global_bgs_q2
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

typedef double complex cpx;

static inline void matmul3(const cpx A[3][3], const cpx B[3][3], cpx C[3][3]) {
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            C[i][j] = A[i][0]*B[0][j] + A[i][1]*B[1][j] + A[i][2]*B[2][j];
}

static inline void matpow3(const cpx M[3][3], int r, cpx out[3][3]) {
    cpx res[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
    cpx base[3][3], tmp[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            base[i][j] = M[i][j];
    int e = r;
    while (e > 0) {
        if (e & 1) {
            matmul3(res, base, tmp);
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) res[i][j] = tmp[i][j];
        }
        e >>= 1;
        if (e > 0) {
            matmul3(base, base, tmp);
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) base[i][j] = tmp[i][j];
        }
    }
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) out[i][j] = res[i][j];
}

typedef struct {
    int L, r, u;
    int c[16];
    int M;
    int E_tot;
} Params;

static inline void eval_layer(
    const Params *P,
    const cpx *px,
    const cpx *sx, const cpx *sy, const cpx *sz,
    cpx *out_Nx, cpx *out_Ny, cpx *out_Nz,
    cpx *out_G11_xy, cpx *out_G11_xz,
    cpx *out_G22, cpx *out_G21_xyz, cpx *out_G21_xzy
) {
    int k = P->L + 1;
    cpx Nx = 1.0, Ny = 1.0, Nz = 1.0;
    cpx G11_xy = 1.0, G11_xz = 1.0, G22 = 1.0;
    cpx both_j[16], free_j[16], aonly_j[16], bonly_j[16];

    for (int j = 0; j < k; j++) {
        int cj = P->c[j];
        cpx nx = sx[cj], ny = sy[cj], nz = sz[cj];
        Nx *= nx; Ny *= ny; Nz *= nz;
        free_j[j] = nx * ny * nz;
        cpx g11_xy = nx * ny, g11_xz = nx * nz, bad_both = 0.0;
        for (int e = 1; e <= cj; e++) {
            cpx xe = px[e];
            g11_xy -= xe * sy[e - 1];
            g11_xz -= xe * sz[e - 1];
            bad_both += xe * sy[e - 1] * sz[e - 1];
        }
        G11_xy *= g11_xy;
        G11_xz *= g11_xz;
        cpx bj = free_j[j] - bad_both;
        both_j[j] = bj;
        G22 *= bj;
        aonly_j[j] = g11_xy * nz;
        bonly_j[j] = g11_xz * ny;
    }

    cpx pref_both[17], suf_a[17], suf_b[17];
    pref_both[0] = 1.0;
    for (int j = 0; j < k; j++) pref_both[j + 1] = pref_both[j] * both_j[j];
    suf_a[k] = suf_b[k] = 1.0;
    for (int j = k - 1; j >= 0; j--) {
        suf_a[j] = suf_a[j + 1] * aonly_j[j];
        suf_b[j] = suf_b[j + 1] * bonly_j[j];
    }

    cpx g21_xyz = 0.0, g21_xzy = 0.0;
    double inv_denom = 1.0 / (double)((1 << P->L) - 1);
    for (int d = 0; d < P->L; d++) {
        double w = (double)(1 << (P->L - d - 1)) * inv_denom;
        cpx common = w * pref_both[d] * free_j[d];
        g21_xyz += common * suf_a[d + 1];
        g21_xzy += common * suf_b[d + 1];
    }

    *out_Nx = Nx; *out_Ny = Ny; *out_Nz = Nz;
    *out_G11_xy = G11_xy; *out_G11_xz = G11_xz;
    *out_G22 = G22;
    *out_G21_xyz = g21_xyz;
    *out_G21_xzy = g21_xzy;
}

static double compute_N_global(const Params *P, int layers, int target) {
    int max_s = layers * P->M;
    double *dp = calloc(max_s + 1, sizeof(double));
    double *nxt = calloc(max_s + 1, sizeof(double));
    dp[0] = 1.0;
    int cur_max = 0;
    for (int lay = 0; lay < layers; lay++) {
        for (int j = 0; j <= P->L; j++) {
            int cj = P->c[j];
            for (int s = 0; s <= cur_max + cj; s++) nxt[s] = 0.0;
            for (int s = 0; s <= cur_max; s++) {
                double v = dp[s];
                if (v == 0.0) continue;
                for (int x = 0; x <= cj; x++) nxt[s + x] += v;
            }
            cur_max += cj;
            double *tmp = dp; dp = nxt; nxt = tmp;
        }
    }
    double ans = (target >= 0 && target <= cur_max) ? dp[target] : 0.0;
    free(dp); free(nxt);
    return ans;
}

static double eval_real_F(const Params *P, double rho) {
    int cmax = 0;
    for (int j = 0; j <= P->L; j++) if (P->c[j] > cmax) cmax = P->c[j];
    cpx p[32], s[32];
    p[0] = s[0] = 1.0;
    for (int m = 1; m <= cmax; m++) { p[m] = p[m-1] * rho; s[m] = s[m-1] + p[m]; }
    cpx Nx, Ny, Nz, G11_xy, G11_xz, G22, G21_xyz, G21_xzy;
    eval_layer(P, p, s, s, s, &Nx, &Ny, &Nz, &G11_xy, &G11_xz, &G22, &G21_xyz, &G21_xzy);

    double t = (double)(1 << P->L), inv_t = 1.0 / t;
    double p_stay = inv_t * (1.0 - inv_t), p_both = inv_t * inv_t;
    cpx M[3][3] = {
        { p_stay * G11_xy * Nz, 0.0,                  p_both * G11_xy * Nz },
        { 0.0,                  p_stay * G11_xz * Ny, p_both * G11_xz * Ny },
        { p_stay * G21_xyz,     p_stay * G21_xzy,     p_both * G22         }
    };
    cpx Mr[3][3];
    matpow3(M, P->r, Mr);
    double O = (double)(1 << P->u), p1 = (1.0 / O) * (1.0 - 1.0 / O), p2 = 1.0 / (O * O);
    cpx init[3] = { p1, p1, p2 }, total = 0.0;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            total += init[i] * Mr[i][j];
    return creal(total);
}

static double compute_P_global_q2(const Params *P, int N_fft, double rho_override) {
    double rho = rho_override;
    if (rho <= 0.0) {
        double lo = 0.05, hi = 2.5;
        for (int it = 0; it < 60; it++) {
            double m1 = lo + (hi - lo) / 3.0, m2 = hi - (hi - lo) / 3.0;
            double f1 = log(eval_real_F(P, m1)) - 3.0 * P->E_tot * log(m1);
            double f2 = log(eval_real_F(P, m2)) - 3.0 * P->E_tot * log(m2);
            if (f1 < f2) hi = m2; else lo = m1;
        }
        rho = 0.5 * (lo + hi);
    }

    int cmax = 0;
    for (int j = 0; j <= P->L; j++) if (P->c[j] > cmax) cmax = P->c[j];
    cpx (*pw)[32] = malloc(N_fft * sizeof(*pw));
    cpx (*sw)[32] = malloc(N_fft * sizeof(*sw));
    cpx *phase = malloc(N_fft * sizeof(cpx));
    double two_pi_over_N = 2.0 * M_PI / (double)N_fft;
    for (int a = 0; a < N_fft; a++) {
        double ang = two_pi_over_N * a;
        cpx z = rho * (cos(ang) + I * sin(ang));
        pw[a][0] = sw[a][0] = 1.0;
        for (int m = 1; m <= cmax; m++) {
            pw[a][m] = pw[a][m - 1] * z;
            sw[a][m] = sw[a][m - 1] + pw[a][m];
        }
        double ang_e = -two_pi_over_N * (double)((long long)a * P->E_tot % N_fft);
        phase[a] = cos(ang_e) + I * sin(ang_e);
    }

    double t = (double)(1 << P->L), inv_t = 1.0 / t;
    double p_stay = inv_t * (1.0 - inv_t), p_both = inv_t * inv_t;
    double O = (double)(1 << P->u), p1 = (1.0 / O) * (1.0 - 1.0 / O), p2 = 1.0 / (O * O);

    double sum_re = 0.0;
    for (int ix = 0; ix < N_fft; ix++) {
        cpx ph_x = phase[ix];
        for (int iy = 0; iy < N_fft; iy++) {
            cpx ph_xy = ph_x * phase[iy];
            for (int iz = iy; iz < N_fft; iz++) {
                cpx Nx, Ny, Nz, G11_xy, G11_xz, G22, G21_xyz, G21_xzy;
                eval_layer(P, pw[ix], sw[ix], sw[iy], sw[iz],
                           &Nx, &Ny, &Nz, &G11_xy, &G11_xz, &G22, &G21_xyz, &G21_xzy);
                cpx M[3][3] = {
                    { p_stay * G11_xy * Nz, 0.0,                  p_both * G11_xy * Nz },
                    { 0.0,                  p_stay * G11_xz * Ny, p_both * G11_xz * Ny },
                    { p_stay * G21_xyz,     p_stay * G21_xzy,     p_both * G22         }
                };
                cpx Mr[3][3];
                matpow3(M, P->r, Mr);
                cpx val = p1 * (Mr[0][0] + Mr[0][1] + Mr[0][2] + Mr[1][0] + Mr[1][1] + Mr[1][2])
                        + p2 * (Mr[2][0] + Mr[2][1] + Mr[2][2]);
                cpx contrib = val * ph_xy * phase[iz];
                sum_re += ((iy == iz) ? 1.0 : 2.0) * creal(contrib);
            }
        }
    }
    free(pw); free(sw); free(phase);
    double N_glob = compute_N_global(P, P->r, P->E_tot);
    double log_coeff = log(sum_re) - 3.0 * log((double)N_fft) - 3.0 * P->E_tot * log(rho);
    return exp(log_coeff - 3.0 * log(N_glob));
}

static double compute_P_local_q2(const Params *P, int E_one) {
    int N_fft = P->M + 2;
    double rho = 0.7;
    int cmax = 0;
    for (int j = 0; j <= P->L; j++) if (P->c[j] > cmax) cmax = P->c[j];
    cpx pw[128][32], sw[128][32], phase[128];
    double tp = 2.0 * M_PI / N_fft;
    for (int a = 0; a < N_fft; a++) {
        cpx z = rho * (cos(tp*a) + I*sin(tp*a));
        pw[a][0] = sw[a][0] = 1;
        for (int m = 1; m <= cmax; m++) { pw[a][m] = pw[a][m-1]*z; sw[a][m] = sw[a][m-1]+pw[a][m]; }
        double ae = -tp * ((a * E_one) % N_fft);
        phase[a] = cos(ae) + I * sin(ae);
    }
    double g22_sum = 0.0, g21_sum = 0.0;
    for (int ix = 0; ix < N_fft; ix++)
        for (int iy = 0; iy < N_fft; iy++)
            for (int iz = 0; iz < N_fft; iz++) {
                cpx Nx, Ny, Nz, G11_xy, G11_xz, G22, G21_xyz, G21_xzy;
                eval_layer(P, pw[ix], sw[ix], sw[iy], sw[iz],
                           &Nx, &Ny, &Nz, &G11_xy, &G11_xz, &G22, &G21_xyz, &G21_xzy);
                cpx ph = phase[ix] * phase[iy] * phase[iz];
                g22_sum += creal(G22 * ph);
                g21_sum += creal(G21_xyz * ph);
            }
    double N1 = compute_N_global(P, 1, E_one);
    double scale = pow(rho, -3.0 * E_one) / ((double)N_fft * N_fft * N_fft);
    double f11 = 1.0 / N1, f21 = (g21_sum * scale) / (N1 * N1 * N1), f22 = (g22_sum * scale) / (N1 * N1 * N1);
    double t = (double)(1 << P->L), inv_t = 1.0 / t;
    double p_stay = inv_t * (1.0 - inv_t), p_both = inv_t * inv_t;
    cpx M[3][3] = {
        { p_stay * f11, 0.0,          p_both * f11 },
        { 0.0,          p_stay * f11, p_both * f11 },
        { p_stay * f21, p_stay * f21, p_both * f22 }
    };
    cpx Mr[3][3];
    matpow3(M, P->r, Mr);
    double O = (double)(1 << P->u), p1 = (1.0 / O) * (1.0 - 1.0 / O), p2 = 1.0 / (O * O);
    return p1 * creal(Mr[0][0]+Mr[0][1]+Mr[0][2]+Mr[1][0]+Mr[1][1]+Mr[1][2])
         + p2 * creal(Mr[2][0]+Mr[2][1]+Mr[2][2]);
}

static void run_case(const char *name, Params P, int E_one) {
    double N_one = compute_N_global(&P, 1, E_one);
    double N_glob = compute_N_global(&P, P.r, P.E_tot);
    int N_fft = P.r * P.M + 1;
    double p_loc = compute_P_local_q2(&P, E_one);
    double p_glob = compute_P_global_q2(&P, N_fft, 0.0);
    double p_glob_chk = compute_P_global_q2(&P, N_fft + 2, 0.0);
    printf("Case: %s\n", name);
    printf("  q=1 entropy gain: %+.4f bits | q=2 gain: %+.4f bits (rel_chk=%.2e)\n\n",
           log2(N_glob) - P.r * log2(N_one), log2(p_loc / p_glob),
           fabs(p_glob - p_glob_chk) / fabs(p_glob));
}

int main(void) {
    Params p0 = { .L=2, .r=2, .u=1, .c={1,1,2}, .M=4, .E_tot=4 };
    run_case("SANITY (r=2, L=2, u=1, c=[1,1,2], E=2)", p0, 2);
    Params p1 = { .L=2, .r=5, .u=2, .c={1,1,2}, .M=4, .E_tot=10 };
    run_case("128f ONE COORD (r=5, L=2, u=2, c=[1,1,2], E=2)", p1, 2);
    Params p2 = { .L=4, .r=4, .u=3, .c={2,2,2,2,2}, .M=10, .E_tot=16 };
    run_case("MEDIUM (r=4, L=4, u=3, c=[2]*5, E=4)", p2, 4);
    Params p3 = { .L=7, .r=5, .u=3, .c={4,4,4,4,4,4,4,4}, .M=32, .E_tot=60 };
    run_case("128-24 (r=5, L=7, u=3, c=[4]*8, E=12, E_tot=60)", p3, 12);
    return 0;
}
