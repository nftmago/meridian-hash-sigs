/*
 * Meridian Track #1 — Complete C99 Reference Implementation
 * Unified BGS-2P (Product-Guarded Top Trees) + BGS-1 (Rational Tilted Antichains)
 *         + BGS-5 (Pairwise Cross-Layer Coupling) + WOTS+C Hypertree
 *
 * Includes:
 *   - 2-lane & 4-lane interleaved SHA-256 scheduling (WOTS+C verify/sign, FTS verify/build,
 *     Merkle tree folding, and block-0 FTS counter search)
 *   - Optional stateless-safe public-node hypertree cache (BgsSignerCache: TOP_ONLY / TOP_MID / LAZY_MID)
 *   - Optional deterministic POSIX multi-threading (-DBGS_ENABLE_PTHREADS -pthread)
 *   - For a fixed hash algorithm, key seed, message, and signing randomness,
 *     lane scheduling, public-node caching, and worker count preserve the wire result.
 */
#include "bgs2p.h"
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#ifdef BGS_ENABLE_PTHREADS
#include <pthread.h>

/* A failed launch still runs its assigned work exactly once. */
static int start_worker(pthread_t *thread, void *(*worker)(void *), void *job) {
    if (pthread_create(thread, NULL, worker, job) == 0) return 1;
    worker(job);
    return 0;
}
#endif

static int g_num_threads = 1;

void bgs_set_num_threads(int nthreads) {
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 32) nthreads = 32;
    __atomic_store_n(&g_num_threads, nthreads, __ATOMIC_RELAXED);
}

int bgs_get_num_threads(void) {
    return __atomic_load_n(&g_num_threads, __ATOMIC_RELAXED);
}

#define BGS_ENCODER_BLOCK_LIMIT 128

int bgs_scheme_init_checked(BgsScheme *sc, const BgsParams *params, BgsHashKind hash_kind) {
    if (!sc) return -1;
    if (!params) {
        memset(sc, 0, sizeof(*sc));
        return -1;
    }
    BgsParams config = *params;
    memset(sc, 0, sizeof(*sc));
    sc->p = config;
    sc->hash_kind = hash_kind;
    const BgsParams *p = &sc->p;
    if ((hash_kind != BGS_HASH_SHA256 && hash_kind != BGS_HASH_KECCAK256) ||
        p->K < 1 || p->K > BGS_MAX_K || p->r < 1 || p->r > BGS_MAX_R ||
        p->L < 0 || p->L > BGS_MAX_L || p->u < 0 || p->u > BGS_MAX_TOP ||
        p->b < 0 || p->b > BGS_MAX_TOP || p->d < 0 || p->d > BGS_MAX_D ||
        p->h < 0 || p->h > BGS_ENCODER_BLOCK_LIMIT * BGS_N * 8 ||
        p->E < 0 || p->E > CODE_MAX_E ||
        (p->use_pairs != 0 && p->use_pairs != 1) ||
        !p->delta || p->delta > (UINT64_C(1) << 32)) goto invalid;
    if (p->d > 0) {
        if (p->h == 0 || p->h > 64 || p->h % p->d != 0 ||
            (p->w != 16 && p->w != 256)) goto invalid;
        int hp = p->h / p->d;
        if (hp > 30 || (UINT64_C(1) << hp) > SIZE_MAX / BGS_N ||
            p->swn < 0 || p->swn > (p->w == 256 ? 16 : 32) * (p->w - 1)) goto invalid;
    }

    int k = p->L + 1;
    uint64_t wt[BGS_MAX_L + 1];
    for (int j = 0; j < k; j++) wt[j] = (p->weights[j] > 0) ? p->weights[j] : 1ULL;
    if (code_dp_init_checked(&sc->dp_single, k, p->c, p->E, wt)) goto invalid;

    if (p->use_pairs && p->r >= 2) {
        if (2 * k > CODE_MAX_LEN || 2 * p->E > CODE_MAX_E) goto invalid;
        int c2[CODE_MAX_LEN];
        uint64_t w2[CODE_MAX_LEN];
        for (int j = 0; j < k; j++) {
            c2[j] = c2[k + j] = p->c[j];
            w2[j] = w2[k + j] = wt[j];
        }
        if (code_dp_init_checked(&sc->dp_pair, 2 * k, c2, 2 * p->E, w2)) goto invalid;
    }

    if (code_dp_init_checked(&sc->dp_b, p->Eb ? p->b : 0, p->cb, p->Eb, NULL) ||
        code_dp_init_checked(&sc->dp_u, p->Eu ? p->u : 0, p->cu, p->Eu, NULL)) goto invalid;

    big_set_u64(&sc->W_total, 1);
    int npairs = p->use_pairs ? (p->r / 2) : 0;
    int nsing  = p->r - 2 * npairs;
    for (int inst = 0; inst < p->K; inst++) {
        if (big_mul_u64_checked(&sc->W_total, sc->dp_b.total_weight) ||
            big_mul_u64_checked(&sc->W_total, sc->dp_u.total_weight)) goto invalid;
        for (int i = 0; i < npairs; i++)
            if (big_mul_u64_checked(&sc->W_total, sc->dp_pair.total_weight)) goto invalid;
        for (int i = 0; i < nsing; i++)
            if (big_mul_u64_checked(&sc->W_total, sc->dp_single.total_weight)) goto invalid;
    }

    BigUInt wm1 = sc->W_total;
    for (int i = 0; i < wm1.n; i++) {
        if (wm1.w[i] > 0) { wm1.w[i]--; break; }
        wm1.w[i] = ~0ULL;
    }
    while (wm1.n > 1 && wm1.w[wm1.n - 1] == 0) wm1.n--;
    sc->e_bits = big_bit_length(&wm1);

    int tot_enc_bits = 32 + p->h + p->K * (p->b + p->u + p->r * p->L) + sc->e_bits;
    sc->blocks = (tot_enc_bits + 127) / 128;
    if (sc->blocks > BGS_ENCODER_BLOCK_LIMIT) goto invalid;

    sc->wots_l = (p->w == 256) ? 16 : 32;
    sc->fts_sig_bytes = 4 + (size_t)BGS_N * (size_t)p->K * (size_t)(p->b + p->u + p->r * (p->L + 1));
    if (p->d > 0) {
        int hp = p->h / p->d;
        sc->ht_sig_bytes = (size_t)p->d * (4 + (size_t)BGS_N * (size_t)(sc->wots_l + hp));
        sc->total_sig_bytes = BGS_N + sc->fts_sig_bytes + sc->ht_sig_bytes;
    } else {
        sc->ht_sig_bytes = 0;
        sc->total_sig_bytes = sc->fts_sig_bytes;
    }
    return 0;

invalid:
    memset(sc, 0, sizeof(*sc));
    return -1;
}

void bgs_scheme_init(BgsScheme *sc, const BgsParams *params, BgsHashKind hash_kind) {
    (void)bgs_scheme_init_checked(sc, params, hash_kind);
}

int bgs_sign_into(const BgsScheme *sc, const BgsSecretKey *sk, BgsSignerCache *cache,
                  const uint8_t *msg, size_t msg_len, const uint8_t opt_rand[BGS_N],
                  uint8_t *sig_out, size_t sig_capacity, size_t *sig_len_out, BgsMetrics *metrics_out) {
    if (!sc || sig_capacity < sc->total_sig_bytes) {
        if (sig_len_out) *sig_len_out = 0;
        if (metrics_out) memset(metrics_out, 0, sizeof(*metrics_out));
        return -1;
    }
    return bgs_sign_cached(sc, sk, cache, msg, msg_len, opt_rand, sig_out, sig_len_out, metrics_out);
}

uint64_t bgs_expected_fts_graph_ops(const BgsScheme *sc) {
    const BgsParams *p = &sc->p;
    uint64_t t = 1ULL << p->L, B = 1ULL << p->b, O = 1ULL << p->u;
    uint64_t owner = t * (uint64_t)(p->c[p->L] + 3) - 1;
    for (int d = 0; d < p->L; d++) owner += (1ULL << (d + 1)) * (uint64_t)p->c[d];
    uint64_t u_gr = 0, b_gr = 0;
    if (p->Eu > 0) for (int d = 0; d < p->u; d++) u_gr += (1ULL << (d + 1)) * (uint64_t)p->cu[d];
    if (p->Eb > 0) for (int d = 0; d < p->b; d++) b_gr += (1ULL << (d + 1)) * (uint64_t)p->cb[d];
    return (uint64_t)p->K * (B * ((O + (uint64_t)(p->r - 1) * t) * owner + u_gr + O) + b_gr) - 1;
}

uint64_t bgs_expected_fts_verify_ops(const BgsScheme *sc) {
    const BgsParams *p = &sc->p;
    uint64_t sum_c = 0, sum_cb = 0, sum_cu = 0;
    for (int d = 0; d < p->L; d++) sum_c += (uint64_t)p->c[d];
    if (p->Eb > 0) for (int d = 0; d < p->b; d++) sum_cb += (uint64_t)p->cb[d];
    if (p->Eu > 0) for (int d = 0; d < p->u; d++) sum_cu += (uint64_t)p->cu[d];
    return (uint64_t)sc->blocks
         + (uint64_t)p->K * ((uint64_t)p->b + (uint64_t)p->Eb + sum_cb
                           + (uint64_t)p->u + (uint64_t)p->Eu + sum_cu
                           + (uint64_t)p->r * ((uint64_t)p->E + sum_c + (uint64_t)p->L + 1))
         + (uint64_t)(p->K - 1);
}

static uint64_t compute_th_ops(int x, BgsHashKind kind) {
    if (kind == BGS_HASH_SHA256) return (uint64_t)((22 * 8 + 128 * x + 65 + 511) / 512);
    return (uint64_t)((16 + 22 + 16 * x + 136) / 136);
}

uint64_t bgs_expected_kg_ops(const BgsScheme *sc) {
    const BgsParams *p = &sc->p;
    if (p->d == 0) return bgs_expected_fts_graph_ops(sc);
    int hp = p->h / p->d;
    uint64_t thl = compute_th_ops(sc->wots_l, sc->hash_kind);
    uint64_t leaf = (uint64_t)sc->wots_l * (1 + (uint64_t)(p->w - 1)) + thl;
    return (1ULL << hp) * leaf + ((1ULL << hp) - 1);
}

uint64_t bgs_expected_ht_verify_ops(const BgsScheme *sc) {
    const BgsParams *p = &sc->p;
    if (p->d == 0) return 0;
    uint64_t thl = compute_th_ops(sc->wots_l, sc->hash_kind);
    uint64_t per_lay = (uint64_t)((p->w - 1) * sc->wots_l - p->swn) + 1 + thl;
    return (uint64_t)p->d * per_lay + (uint64_t)p->h;
}

static uint64_t read_bits_be(const uint8_t *buf, size_t *bit_pos, int nbits) {
    uint64_t v = 0;
    for (int i = 0; i < nbits; i++) {
        size_t pos = (*bit_pos)++;
        v = (v << 1) | ((buf[pos >> 3] >> (7 - (pos & 7))) & 1u);
    }
    return v;
}

typedef struct {
    uint64_t addr;
    int b_idx[BGS_MAX_K];
    int u_idx[BGS_MAX_K];
    int l_idx[BGS_MAX_K][BGS_MAX_R];
    int eb[BGS_MAX_K][BGS_MAX_TOP];
    int eu[BGS_MAX_K][BGS_MAX_TOP];
    int el[BGS_MAX_K][BGS_MAX_R][BGS_MAX_L + 1];
} BgsEncoded;

static int bgs_encode_finish(const BgsScheme *sc, BgsHashCtx *hctx,
                             const uint8_t h_msg[32], uint32_t ctr,
                             const uint8_t blk0[BGS_N], BgsEncoded *out) {
    const BgsParams *p = &sc->p;
    uint8_t stream[BGS_ENCODER_BLOCK_LIMIT * BGS_N];
    assert(sc->blocks <= BGS_ENCODER_BLOCK_LIMIT);
    memcpy(stream, blk0, BGS_N);

    int b = 1;
    for (; b + 3 < sc->blocks; b += 4) {
        uint8_t tmp[4][BGS_N];
        bgs_enc_blocks_x4(hctx, tmp, h_msg, ctr, (uint32_t)b);
        for (int k = 0; k < 4; k++) memcpy(stream + (size_t)(b + k) * BGS_N, tmp[k], BGS_N);
    }
    for (; b < sc->blocks; b++) {
        bgs_enc_block(hctx, stream + (size_t)b * BGS_N, h_msg, ctr, (uint32_t)b);
    }

    size_t bp = 32;
    out->addr = (p->h > 0) ? read_bits_be(stream, &bp, p->h) : 0;
    for (int inst = 0; inst < p->K; inst++) {
        out->b_idx[inst] = (p->b > 0) ? (int)read_bits_be(stream, &bp, p->b) : 0;
        out->u_idx[inst] = (p->u > 0) ? (int)read_bits_be(stream, &bp, p->u) : 0;
        for (int lay = 0; lay < p->r; lay++) {
            out->l_idx[inst][lay] = (int)read_bits_be(stream, &bp, p->L);
        }
    }

    BigUInt z;
    big_from_be_bits(&z, stream, bp, sc->e_bits);
    if (big_cmp(&z, &sc->W_total) >= 0) return 0;

    int k = p->L + 1;
    for (int inst = 0; inst < p->K; inst++) {
        if (p->b > 0 && p->Eb > 0) {
            uint64_t rem = big_divmod_u64(&z, sc->dp_b.total_weight);
            code_dp_unrank(&sc->dp_b, rem, out->eb[inst]);
        } else {
            for (int d = 0; d < p->b; d++) out->eb[inst][d] = 0;
        }
        if (p->u > 0 && p->Eu > 0) {
            uint64_t rem = big_divmod_u64(&z, sc->dp_u.total_weight);
            code_dp_unrank(&sc->dp_u, rem, out->eu[inst]);
        } else {
            for (int d = 0; d < p->u; d++) out->eu[inst][d] = 0;
        }
        int lay = 0;
        if (p->use_pairs) {
            if (p->r % 2 == 1) {
                uint64_t rem = big_divmod_u64(&z, sc->dp_single.total_weight);
                code_dp_unrank(&sc->dp_single, rem, out->el[inst][0]);
                lay = 1;
            }
            while (lay + 1 < p->r) {
                int pair_w[CODE_MAX_LEN];
                uint64_t rem = big_divmod_u64(&z, sc->dp_pair.total_weight);
                code_dp_unrank(&sc->dp_pair, rem, pair_w);
                for (int j = 0; j < k; j++) {
                    out->el[inst][lay][j]     = pair_w[j];
                    out->el[inst][lay + 1][j] = pair_w[k + j];
                }
                lay += 2;
            }
        } else {
            for (lay = 0; lay < p->r; lay++) {
                uint64_t rem = big_divmod_u64(&z, sc->dp_single.total_weight);
                code_dp_unrank(&sc->dp_single, rem, out->el[inst][lay]);
            }
        }
    }
    return 1;
}

static int bgs_encode_try(const BgsScheme *sc, BgsHashCtx *hctx,
                          const uint8_t h_msg[32], uint32_t ctr, BgsEncoded *out) {
    uint8_t blk0[BGS_N];
    bgs_enc_block(hctx, blk0, h_msg, ctr, 0);
    uint32_t v32 = load_be32(blk0);
    if ((uint64_t)v32 >= sc->p.delta) return 0;
    return bgs_encode_finish(sc, hctx, h_msg, ctr, blk0, out);
}

#ifdef BGS_ENABLE_PTHREADS
typedef struct {
    const BgsScheme *sc;
    const uint8_t *pk_seed;
    const uint8_t *h_msg;
    uint64_t start_ctr;
    uint64_t end_ctr;
    uint64_t *global_best;
    int found;
    uint32_t found_ctr;
    BgsEncoded found_enc;
    uint64_t ops_spent;
} EncThreadJob;

/* Only the counter value is shared. Job results are read after pthread_join. */
static void record_min_counter(uint64_t *best, uint64_t candidate) {
    uint64_t current = __atomic_load_n(best, __ATOMIC_RELAXED);
    while (candidate < current &&
           !__atomic_compare_exchange_n(best, &current, candidate, 0,
                                        __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
        /* Compare-exchange refreshed current. */
    }
}

static void *enc_search_worker(void *arg) {
    EncThreadJob *j = (EncThreadJob *)arg;
    BgsHashCtx lctx;
    bgs_hash_init(&lctx, j->sc->hash_kind, j->pk_seed);
    bgs_hash_reset_ops(&lctx);
    j->found = 0;
    uint64_t delta = j->sc->p.delta;
    uint64_t c = j->start_ctr;
    for (; c + 3 < j->end_ctr; c += 4) {
        if ((c & 1023ULL) == 0 && c >= __atomic_load_n(j->global_best, __ATOMIC_RELAXED)) break;
        uint8_t b0[4][BGS_N];
        uint32_t v32[4];
        bgs_enc_block0_x4(&lctx, b0, v32, j->h_msg, (uint32_t)c);
        for (int k = 0; k < 4; k++) {
            if ((uint64_t)v32[k] < delta) {
                uint64_t cand = c + (uint64_t)k;
                if (bgs_encode_finish(j->sc, &lctx, j->h_msg, (uint32_t)cand, b0[k], &j->found_enc)) {
                    j->found = 1;
                    j->found_ctr = (uint32_t)cand;
                    record_min_counter(j->global_best, cand);
                    j->ops_spent = lctx.ops_count;
                    return NULL;
                }
            }
        }
    }
    for (; c < j->end_ctr; c++) {
        if (c >= __atomic_load_n(j->global_best, __ATOMIC_RELAXED)) break;
        if (bgs_encode_try(j->sc, &lctx, j->h_msg, (uint32_t)c, &j->found_enc)) {
            j->found = 1;
            j->found_ctr = (uint32_t)c;
            record_min_counter(j->global_best, c);
            break;
        }
    }
    j->ops_spent = lctx.ops_count;
    return NULL;
}
#endif

static int bgs_find_counter(const BgsScheme *sc, BgsHashCtx *hctx,
                            const uint8_t h_msg[32], uint32_t *ctr_out, BgsEncoded *enc_out) {
#ifdef BGS_ENABLE_PTHREADS
    int nt = bgs_get_num_threads();
    /* Each job contains a full decoded opening. Keep these off caller stacks. */
    EncThreadJob *jobs = NULL;
    if (nt > 1 && sc->p.delta < (1ULL << 20))
        jobs = malloc((size_t)nt * sizeof(*jobs));
    if (jobs) {
        const uint64_t chunk = 65536ULL;
        const uint64_t lim = 1ULL << 32;
        for (uint64_t base = 0; base < lim; base += chunk * (uint64_t)nt) {
            pthread_t th[32];
            int started[32];
            uint64_t global_best = lim;
            int active = 0;
            for (int t = 0; t < nt; t++) {
                uint64_t st = base + (uint64_t)t * chunk;
                if (st >= lim) break;
                uint64_t en = st + chunk;
                if (en > lim) en = lim;
                jobs[t].sc = sc;
                jobs[t].pk_seed = hctx->pk_seed;
                jobs[t].h_msg = h_msg;
                jobs[t].start_ctr = st;
                jobs[t].end_ctr = en;
                jobs[t].global_best = &global_best;
                started[t] = start_worker(&th[t], enc_search_worker, &jobs[t]);
                active++;
            }
            int best_t = -1;
            for (int t = 0; t < active; t++) {
                if (started[t]) pthread_join(th[t], NULL);
                hctx->ops_count += jobs[t].ops_spent;
                if (jobs[t].found && best_t < 0) best_t = t;
            }
            if (best_t >= 0) {
                *ctr_out = jobs[best_t].found_ctr;
                *enc_out = jobs[best_t].found_enc;
                free(jobs);
                return 1;
            }
        }
        free(jobs);
        return 0;
    }
#endif
    const uint64_t lim = 1ULL << 32;
    uint64_t delta = sc->p.delta;
    if (delta >= (1ULL << 28)) {
        for (uint64_t tries = 0; tries < lim; tries++) {
            if (bgs_encode_try(sc, hctx, h_msg, (uint32_t)tries, enc_out)) {
                *ctr_out = (uint32_t)tries;
                return 1;
            }
        }
        return 0;
    }
    uint64_t c = 0;
    for (; c + 3 < lim; c += 4) {
        uint8_t b0[4][BGS_N];
        uint32_t v32[4];
        bgs_enc_block0_x4(hctx, b0, v32, h_msg, (uint32_t)c);
        for (int k = 0; k < 4; k++) {
            if ((uint64_t)v32[k] < delta) {
                uint32_t cand = (uint32_t)(c + (uint64_t)k);
                if (bgs_encode_finish(sc, hctx, h_msg, cand, b0[k], enc_out)) {
                    *ctr_out = cand;
                    return 1;
                }
            }
        }
    }
    for (; c < lim; c++) {
        if (bgs_encode_try(sc, hctx, h_msg, (uint32_t)c, enc_out)) {
            *ctr_out = (uint32_t)c;
            return 1;
        }
    }
    return 0;
}

static void walk_guard_chain(BgsHashCtx *hctx, uint8_t node[BGS_N], const BgsAdrs *base,
                             int start_step, int steps) {
    BgsAdrs a = *base;
    for (int s = start_step; s < start_step + steps; s++) {
        adrs_set_hash(&a, (uint32_t)s);
        bgs_th1(hctx, node, &a, node);
    }
}

/* Finish two chains of length `c_rem` and one third chain of length `e_rem` (0 < e_rem <= c_rem)
   using 2-lane TH1 chains plus at most 1 single-lane step if `e_rem` is odd. */
static void walk_3_chains_2lane(BgsHashCtx *hctx,
                                uint8_t c0[BGS_N], const BgsAdrs *a0, uint32_t s0,
                                uint8_t c1[BGS_N], const BgsAdrs *a1, uint32_t s1,
                                uint8_t sib[BGS_N], const BgsAdrs *as, uint32_t ss,
                                int c_rem, int e_rem) {
    int h1 = e_rem / 2;
    int h2 = e_rem - h1;
    uint8_t pair[2][BGS_N];
    BgsAdrs ap[2];
    uint32_t st[2];

    if (h1 > 0) {
        memcpy(pair[0], c0, BGS_N);  memcpy(pair[1], sib, BGS_N);
        ap[0] = *a0;                 ap[1] = *as;
        st[0] = s0;                  st[1] = ss;
        bgs_th1_chain_x2(hctx, pair, ap, st, h1);
        memcpy(c0, pair[0], BGS_N);  memcpy(sib, pair[1], BGS_N);
        s0 += (uint32_t)h1;          ss += (uint32_t)h1;
    }
    if (h2 > 0) {
        memcpy(pair[0], c1, BGS_N);  memcpy(pair[1], sib, BGS_N);
        ap[0] = *a1;                 ap[1] = *as;
        st[0] = s1;                  st[1] = ss;
        bgs_th1_chain_x2(hctx, pair, ap, st, h2);
        memcpy(c1, pair[0], BGS_N);  memcpy(sib, pair[1], BGS_N);
        s1 += (uint32_t)h2;
    }
    if (c_rem > h2) {
        int both = c_rem - h2;
        memcpy(pair[0], c0, BGS_N);  memcpy(pair[1], c1, BGS_N);
        ap[0] = *a0;                 ap[1] = *a1;
        st[0] = s0;                  st[1] = s1;
        bgs_th1_chain_x2(hctx, pair, ap, st, both);
        memcpy(c0, pair[0], BGS_N);  memcpy(c1, pair[1], BGS_N);
        s0 += (uint32_t)both;
    }
    if (h2 > h1) {
        walk_guard_chain(hctx, c0, a0, (int)s0, 1);
    }
}

static void build_guarded_tree(BgsHashCtx *hctx, uint8_t root_out[BGS_N],
                               uint8_t *buf, int height, const int *cg,
                               const BgsAdrs *tree_adrs_base, uint32_t domain_id,
                               int extract_leaf, const int *e_auth, uint8_t *auth_out) {
    /* Each caller hands over a private leaf array that can be folded in place. */
    if (height == 0) { memcpy(root_out, buf, BGS_N); return; }
    int cur_n = 1 << height;

    BgsAdrs a_chain = *tree_adrs_base; adrs_set_type(&a_chain, ADRS_BGS_CHAIN);
    BgsAdrs a_node  = *tree_adrs_base; adrs_set_type(&a_node,  ADRS_BGS_NODE);

    int target_idx = extract_leaf;
    for (int d = height - 1; d >= 0; d--) {
        int clen = cg ? cg[d] : 0;
        int sib_idx = (target_idx >= 0) ? (target_idx ^ 1) : -1;
        int e_pos = (target_idx >= 0 && e_auth) ? e_auth[d] : 0;
        int reveal_step = clen - e_pos;
        uint32_t ch_prefix = (domain_id << 16) | ((uint32_t)d << 12);

        if (clen > 0) {
            int i = 0;
            for (; i + 3 < cur_n; i += 4) {
                uint8_t nd[4][BGS_N];
                BgsAdrs ab[4];
                for (int k = 0; k < 4; k++) {
                    memcpy(nd[k], buf + (size_t)(i + k) * BGS_N, BGS_N);
                    ab[k] = a_chain;
                    adrs_set_chain(&ab[k], ch_prefix | (uint32_t)(i + k));
                }
                if (sib_idx >= i && sib_idx < i + 4) {
                    int sk = sib_idx - i;
                    for (int s = 0; s < clen; s++) {
                        if (s == reveal_step)
                            memcpy(auth_out + (size_t)(height - 1 - d) * BGS_N, nd[sk], BGS_N);
                        for (int k = 0; k < 4; k++) adrs_set_hash(&ab[k], (uint32_t)s);
                        bgs_th1_x4(hctx, nd, ab, nd);
                    }
                    if (reveal_step == clen)
                        memcpy(auth_out + (size_t)(height - 1 - d) * BGS_N, nd[sk], BGS_N);
                } else {
                    const uint32_t z0[4] = {0, 0, 0, 0};
                    bgs_th1_chain_x4(hctx, nd, ab, z0, clen);
                }
                for (int k = 0; k < 4; k++)
                    memcpy(buf + (size_t)(i + k) * BGS_N, nd[k], BGS_N);
            }
            for (; i + 1 < cur_n; i += 2) {
                uint8_t nd[2][BGS_N];
                BgsAdrs ab[2];
                for (int k = 0; k < 2; k++) {
                    memcpy(nd[k], buf + (size_t)(i + k) * BGS_N, BGS_N);
                    ab[k] = a_chain;
                    adrs_set_chain(&ab[k], ch_prefix | (uint32_t)(i + k));
                }
                if (sib_idx >= i && sib_idx < i + 2) {
                    int sk = sib_idx - i;
                    for (int s = 0; s < clen; s++) {
                        if (s == reveal_step)
                            memcpy(auth_out + (size_t)(height - 1 - d) * BGS_N, nd[sk], BGS_N);
                        adrs_set_hash(&ab[0], (uint32_t)s);
                        adrs_set_hash(&ab[1], (uint32_t)s);
                        bgs_th1_x2(hctx, nd, ab, nd);
                    }
                    if (reveal_step == clen)
                        memcpy(auth_out + (size_t)(height - 1 - d) * BGS_N, nd[sk], BGS_N);
                } else {
                    const uint32_t z0[2] = {0, 0};
                    bgs_th1_chain_x2(hctx, nd, ab, z0, clen);
                }
                memcpy(buf + (size_t)i * BGS_N, nd[0], BGS_N);
                memcpy(buf + (size_t)(i + 1) * BGS_N, nd[1], BGS_N);
            }
        } else if (sib_idx >= 0) {
            memcpy(auth_out + (size_t)(height - 1 - d) * BGS_N, buf + (size_t)sib_idx * BGS_N, BGS_N);
        }

        int next_n = cur_n >> 1;
        adrs_set_chain(&a_node, (domain_id << 16) | (uint32_t)d);
        int i = 0;
        for (; i + 3 < next_n; i += 4) {
            uint8_t lt[4][BGS_N], rt[4][BGS_N], out4[4][BGS_N];
            BgsAdrs an[4];
            for (int k = 0; k < 4; k++) {
                memcpy(lt[k], buf + (size_t)(2 * (i + k)) * BGS_N, BGS_N);
                memcpy(rt[k], buf + (size_t)(2 * (i + k) + 1) * BGS_N, BGS_N);
                an[k] = a_node;
                adrs_set_hash(&an[k], (uint32_t)(i + k));
            }
            bgs_th2_x4(hctx, out4, an, lt, rt);
            for (int k = 0; k < 4; k++)
                memcpy(buf + (size_t)(i + k) * BGS_N, out4[k], BGS_N);
        }
        for (; i + 1 < next_n; i += 2) {
            uint8_t lt[2][BGS_N], rt[2][BGS_N], out2[2][BGS_N];
            BgsAdrs an[2];
            for (int k = 0; k < 2; k++) {
                memcpy(lt[k], buf + (size_t)(2 * (i + k)) * BGS_N, BGS_N);
                memcpy(rt[k], buf + (size_t)(2 * (i + k) + 1) * BGS_N, BGS_N);
                an[k] = a_node;
                adrs_set_hash(&an[k], (uint32_t)(i + k));
            }
            bgs_th2_x2(hctx, out2, an, lt, rt);
            memcpy(buf + (size_t)i * BGS_N, out2[0], BGS_N);
            memcpy(buf + (size_t)(i + 1) * BGS_N, out2[1], BGS_N);
        }
        for (; i < next_n; i++) {
            adrs_set_hash(&a_node, (uint32_t)i);
            bgs_th2(hctx, buf + (size_t)i * BGS_N, &a_node,
                    buf + (size_t)(2 * i) * BGS_N, buf + (size_t)(2 * i + 1) * BGS_N);
        }
        cur_n = next_n;
        if (target_idx >= 0) target_idx >>= 1;
    }
    memcpy(root_out, buf, BGS_N);
}

static void verify_guarded_tree(BgsHashCtx *hctx, uint8_t root_out[BGS_N],
                                const uint8_t leaf[BGS_N], int leaf_idx, int height,
                                const int *cg, const int *e_auth, const uint8_t *auth_in,
                                const BgsAdrs *tree_adrs_base, uint32_t domain_id) {
    uint8_t cur[BGS_N];
    memcpy(cur, leaf, BGS_N);
    BgsAdrs a_chain = *tree_adrs_base; adrs_set_type(&a_chain, ADRS_BGS_CHAIN);
    BgsAdrs a_node  = *tree_adrs_base; adrs_set_type(&a_node,  ADRS_BGS_NODE);

    int idx = leaf_idx;
    for (int d = height - 1; d >= 0; d--) {
        int clen = cg ? cg[d] : 0;
        int e_pos = e_auth ? e_auth[d] : 0;
        int sib_idx = idx ^ 1;
        uint8_t sib[BGS_N];
        memcpy(sib, auth_in + (size_t)(height - 1 - d) * BGS_N, BGS_N);

        if (clen > 0) {
            uint32_t ch_prefix = (domain_id << 16) | ((uint32_t)d << 12);
            BgsAdrs a_cur = a_chain; adrs_set_chain(&a_cur, ch_prefix | (uint32_t)idx);
            if (e_pos > 0) {
                BgsAdrs a_sib = a_chain; adrs_set_chain(&a_sib, ch_prefix | (uint32_t)sib_idx);
                uint8_t pair[2][BGS_N];
                BgsAdrs ap[2] = { a_cur, a_sib };
                uint32_t st[2] = { 0u, (uint32_t)(clen - e_pos) };
                memcpy(pair[0], cur, BGS_N);
                memcpy(pair[1], sib, BGS_N);
                bgs_th1_chain_x2(hctx, pair, ap, st, e_pos);
                memcpy(cur, pair[0], BGS_N);
                memcpy(sib, pair[1], BGS_N);
                if (clen > e_pos) walk_guard_chain(hctx, cur, &a_cur, e_pos, clen - e_pos);
            } else {
                walk_guard_chain(hctx, cur, &a_cur, 0, clen);
            }
        }
        adrs_set_chain(&a_node, (domain_id << 16) | (uint32_t)d);
        adrs_set_hash(&a_node, (uint32_t)(idx >> 1));
        if (idx & 1) bgs_th2(hctx, cur, &a_node, sib, cur);
        else         bgs_th2(hctx, cur, &a_node, cur, sib);
        idx >>= 1;
    }
    memcpy(root_out, cur, BGS_N);
}

/* Verify two independent guarded trees of the same height & guard lengths in parallel
   (4-lane / 2-lane guard chains + 2-lane Merkle parent hashing). */
static void verify_guarded_tree_x2(BgsHashCtx *hctx,
                                   uint8_t root0[BGS_N], uint8_t root1[BGS_N],
                                   const uint8_t leaf0[BGS_N], const uint8_t leaf1[BGS_N],
                                   int leaf_idx0, int leaf_idx1, int height,
                                   const int *cg, const int *e_auth0, const int *e_auth1,
                                   const uint8_t *auth_in0, const uint8_t *auth_in1,
                                   const BgsAdrs *base0, const BgsAdrs *base1, uint32_t domain_id) {
    uint8_t cur0[BGS_N], cur1[BGS_N];
    memcpy(cur0, leaf0, BGS_N);
    memcpy(cur1, leaf1, BGS_N);
    BgsAdrs ac0 = *base0; adrs_set_type(&ac0, ADRS_BGS_CHAIN);
    BgsAdrs ac1 = *base1; adrs_set_type(&ac1, ADRS_BGS_CHAIN);
    BgsAdrs an0 = *base0; adrs_set_type(&an0, ADRS_BGS_NODE);
    BgsAdrs an1 = *base1; adrs_set_type(&an1, ADRS_BGS_NODE);

    int idx0 = leaf_idx0, idx1 = leaf_idx1;
    for (int d = height - 1; d >= 0; d--) {
        int clen = cg ? cg[d] : 0;
        int e0 = e_auth0 ? e_auth0[d] : 0;
        int e1 = e_auth1 ? e_auth1[d] : 0;
        uint8_t sib0[BGS_N], sib1[BGS_N];
        memcpy(sib0, auth_in0 + (size_t)(height - 1 - d) * BGS_N, BGS_N);
        memcpy(sib1, auth_in1 + (size_t)(height - 1 - d) * BGS_N, BGS_N);

        if (clen > 0) {
            uint32_t ch_prefix = (domain_id << 16) | ((uint32_t)d << 12);
            BgsAdrs a_c0 = ac0; adrs_set_chain(&a_c0, ch_prefix | (uint32_t)idx0);
            BgsAdrs a_c1 = ac1; adrs_set_chain(&a_c1, ch_prefix | (uint32_t)idx1);
            BgsAdrs a_s0 = ac0; adrs_set_chain(&a_s0, ch_prefix | (uint32_t)(idx0 ^ 1));
            BgsAdrs a_s1 = ac1; adrs_set_chain(&a_s1, ch_prefix | (uint32_t)(idx1 ^ 1));
            uint32_t sc0 = 0, sc1 = 0;
            uint32_t ss0 = (uint32_t)(clen - e0);
            uint32_t ss1 = (uint32_t)(clen - e1);

            int m4 = (e0 < e1) ? e0 : e1;
            if (m4 > 0) {
                uint8_t nd4[4][BGS_N];
                BgsAdrs ad4[4] = { a_c0, a_c1, a_s0, a_s1 };
                uint32_t st4[4] = { sc0, sc1, ss0, ss1 };
                memcpy(nd4[0], cur0, BGS_N); memcpy(nd4[1], cur1, BGS_N);
                memcpy(nd4[2], sib0, BGS_N); memcpy(nd4[3], sib1, BGS_N);
                bgs_th1_chain_x4(hctx, nd4, ad4, st4, m4);
                memcpy(cur0, nd4[0], BGS_N); memcpy(cur1, nd4[1], BGS_N);
                memcpy(sib0, nd4[2], BGS_N); memcpy(sib1, nd4[3], BGS_N);
                sc0 += (uint32_t)m4; sc1 += (uint32_t)m4;
                ss0 += (uint32_t)m4; ss1 += (uint32_t)m4;
            }
            int c_rem = clen - m4;
            int e0_rem = e0 - m4;
            int e1_rem = e1 - m4;
            if (e0_rem > 0) {
                walk_3_chains_2lane(hctx, cur0, &a_c0, sc0, cur1, &a_c1, sc1,
                                    sib0, &a_s0, ss0, c_rem, e0_rem);
            } else if (e1_rem > 0) {
                walk_3_chains_2lane(hctx, cur0, &a_c0, sc0, cur1, &a_c1, sc1,
                                    sib1, &a_s1, ss1, c_rem, e1_rem);
            } else if (c_rem > 0) {
                uint8_t pair[2][BGS_N];
                BgsAdrs ap[2] = { a_c0, a_c1 };
                uint32_t st[2] = { sc0, sc1 };
                memcpy(pair[0], cur0, BGS_N); memcpy(pair[1], cur1, BGS_N);
                bgs_th1_chain_x2(hctx, pair, ap, st, c_rem);
                memcpy(cur0, pair[0], BGS_N); memcpy(cur1, pair[1], BGS_N);
            }
        }

        uint8_t lt[2][BGS_N], rt[2][BGS_N], out2[2][BGS_N];
        BgsAdrs an[2] = { an0, an1 };
        adrs_set_chain(&an[0], (domain_id << 16) | (uint32_t)d);
        adrs_set_hash(&an[0],  (uint32_t)(idx0 >> 1));
        adrs_set_chain(&an[1], (domain_id << 16) | (uint32_t)d);
        adrs_set_hash(&an[1],  (uint32_t)(idx1 >> 1));
        if (idx0 & 1) { memcpy(lt[0], sib0, BGS_N); memcpy(rt[0], cur0, BGS_N); }
        else          { memcpy(lt[0], cur0, BGS_N); memcpy(rt[0], sib0, BGS_N); }
        if (idx1 & 1) { memcpy(lt[1], sib1, BGS_N); memcpy(rt[1], cur1, BGS_N); }
        else          { memcpy(lt[1], cur1, BGS_N); memcpy(rt[1], sib1, BGS_N); }
        bgs_th2_x2(hctx, out2, an, lt, rt);
        memcpy(cur0, out2[0], BGS_N);
        memcpy(cur1, out2[1], BGS_N);
        idx0 >>= 1;
        idx1 >>= 1;
    }
    memcpy(root0, cur0, BGS_N);
    memcpy(root1, cur1, BGS_N);
}

static void combine_k_roots(BgsHashCtx *hctx, uint8_t root_out[BGS_N],
                            const uint8_t roots[][BGS_N], int K, uint64_t addr) {
    if (K == 1) { memcpy(root_out, roots[0], BGS_N); return; }
    uint8_t cur[BGS_MAX_K][BGS_N];
    for (int i = 0; i < K; i++) memcpy(cur[i], roots[i], BGS_N);
    BgsAdrs a; adrs_zero(&a); adrs_set_tree(&a, addr); adrs_set_type(&a, ADRS_BGS_ROOTS);
    int n = K, round = 0;
    while (n > 1) {
        int nxt = 0;
        for (int i = 0; i + 1 < n; i += 2) {
            adrs_set_chain(&a, (uint32_t)round);
            adrs_set_hash(&a, (uint32_t)nxt);
            bgs_th2(hctx, cur[nxt], &a, cur[i], cur[i + 1]);
            nxt++;
        }
        if (n & 1) { memcpy(cur[nxt], cur[n - 1], BGS_N); nxt++; }
        n = nxt; round++;
    }
    memcpy(root_out, cur[0], BGS_N);
}

static void build_owner_tree(const BgsScheme *sc, BgsHashCtx *hctx, const uint8_t sk_seed[BGS_N],
                             uint64_t addr, int inst, int b_idx, int lay, int owner_idx,
                             const uint8_t *next_roots, uint8_t root_out[BGS_N],
                             int extract_leaf, const int *e_layer, uint8_t *sig_layer_out) {
    const BgsParams *p = &sc->p;
    int t = 1 << p->L;
    uint8_t leaves[256 * BGS_N];
    assert(t <= 256);

    BgsAdrs base; adrs_zero(&base);
    adrs_set_layer(&base, (uint8_t)inst);
    adrs_set_tree(&base, addr);
    adrs_set_kp(&base, ((uint32_t)b_idx << 16) | ((uint32_t)lay << 9) | (uint32_t)owner_idx);

    BgsAdrs a_prf = base; adrs_set_type(&a_prf, ADRS_BGS_PRF);
    BgsAdrs a_ch  = base; adrs_set_type(&a_ch,  ADRS_BGS_CHAIN);
    BgsAdrs a_lf  = base; adrs_set_type(&a_lf,  ADRS_BGS_LEAF);

    int cL = p->c[p->L];
    int rev_leaf_step = (extract_leaf >= 0) ? (cL - e_layer[p->L]) : -1;

    int l = 0;
    for (; l + 3 < t; l += 4) {
        uint8_t nd[4][BGS_N], lf[4][BGS_N];
        BgsAdrs ap[4], ac[4], al[4];
        for (int k = 0; k < 4; k++) {
            ap[k] = a_prf; adrs_set_chain(&ap[k], (uint32_t)(l + k)); adrs_set_hash(&ap[k], 0);
            ac[k] = a_ch;  adrs_set_chain(&ac[k], (1u << 20) | (uint32_t)(l + k));
            al[k] = a_lf;  adrs_set_chain(&al[k], (uint32_t)(l + k)); adrs_set_hash(&al[k], 0);
        }
        bgs_prf_x4(hctx, nd, sk_seed, ap);

        if (cL > 0) {
            if (extract_leaf >= l && extract_leaf < l + 4) {
                int ek = extract_leaf - l;
                for (int s = 0; s < cL; s++) {
                    if (s == rev_leaf_step) memcpy(sig_layer_out, nd[ek], BGS_N);
                    for (int k = 0; k < 4; k++) adrs_set_hash(&ac[k], (uint32_t)s);
                    bgs_th1_x4(hctx, nd, ac, nd);
                }
                if (rev_leaf_step == cL) memcpy(sig_layer_out, nd[ek], BGS_N);
            } else {
                const uint32_t z0[4] = {0, 0, 0, 0};
                bgs_th1_chain_x4(hctx, nd, ac, z0, cL);
            }
        } else if (extract_leaf >= l && extract_leaf < l + 4) {
            memcpy(sig_layer_out, nd[extract_leaf - l], BGS_N);
        }

        if (next_roots) {
            uint8_t nr[4][BGS_N];
            for (int k = 0; k < 4; k++) memcpy(nr[k], next_roots + (size_t)(l + k) * BGS_N, BGS_N);
            bgs_th2_x4(hctx, lf, al, nd, nr);
        } else {
            bgs_th1_x4(hctx, lf, al, nd);
        }
        for (int k = 0; k < 4; k++) memcpy(leaves + (size_t)(l + k) * BGS_N, lf[k], BGS_N);
    }
    for (; l < t; l++) {
        uint8_t node[BGS_N];
        adrs_set_chain(&a_prf, (uint32_t)l); adrs_set_hash(&a_prf, 0);
        bgs_prf(hctx, node, sk_seed, &a_prf);

        adrs_set_chain(&a_ch, (1u << 20) | (uint32_t)l);
        for (int s = 0; s < cL; s++) {
            if (l == extract_leaf && s == rev_leaf_step) memcpy(sig_layer_out, node, BGS_N);
            adrs_set_hash(&a_ch, (uint32_t)s);
            bgs_th1(hctx, node, &a_ch, node);
        }
        if (l == extract_leaf && rev_leaf_step == cL) memcpy(sig_layer_out, node, BGS_N);

        adrs_set_chain(&a_lf, (uint32_t)l); adrs_set_hash(&a_lf, 0);
        if (next_roots) bgs_th2(hctx, leaves + (size_t)l * BGS_N, &a_lf, node, next_roots + (size_t)l * BGS_N);
        else            bgs_th1(hctx, leaves + (size_t)l * BGS_N, &a_lf, node);
    }

    build_guarded_tree(hctx, root_out, leaves, p->L, p->c, &base, 0u,
                       extract_leaf, e_layer,
                       (extract_leaf >= 0) ? (sig_layer_out + BGS_N) : NULL);
}

static void build_one_bucket(const BgsScheme *sc, BgsHashCtx *hctx, const uint8_t sk_seed[BGS_N],
                             uint64_t addr, int inst, int b_idx, const BgsEncoded *enc,
                             uint8_t bkt_root_out[BGS_N], uint8_t *u_auth_ptr, uint8_t *l_sig_base) {
    const BgsParams *p = &sc->p;
    int t = 1 << p->L, O = 1 << p->u;
    /* L and u are bounded at scheme initialization. These three work arrays
       use at most 12 KiB altogether. */
    uint8_t u_roots[(size_t)O * BGS_N];
    uint8_t next_roots[(size_t)t * BGS_N];
    uint8_t cur_roots[(size_t)t * BGS_N];

    int is_tb = (enc && b_idx == enc->b_idx[inst]);
    for (int lay = p->r - 1; lay >= 1; lay--) {
        int target_o = is_tb ? enc->l_idx[inst][lay - 1] : -1;
        for (int o = 0; o < t; o++) {
            int ext_leaf = (is_tb && o == target_o) ? enc->l_idx[inst][lay] : -1;
            uint8_t *sig_lay = (ext_leaf >= 0)
                ? (l_sig_base + (size_t)lay * (size_t)(p->L + 1) * BGS_N) : NULL;
            build_owner_tree(sc, hctx, sk_seed, addr, inst, b_idx, lay, o,
                             (lay == p->r - 1) ? NULL : next_roots,
                             cur_roots + (size_t)o * BGS_N,
                             ext_leaf, (ext_leaf >= 0) ? enc->el[inst][lay] : NULL, sig_lay);
        }
        memcpy(next_roots, cur_roots, (size_t)t * BGS_N);
    }
    for (int o = 0; o < O; o++) {
        int ext_leaf = (is_tb && o == enc->u_idx[inst]) ? enc->l_idx[inst][0] : -1;
        uint8_t *sig_lay = (ext_leaf >= 0) ? l_sig_base : NULL;
        build_owner_tree(sc, hctx, sk_seed, addr, inst, b_idx, 0, o,
                         (p->r > 1) ? next_roots : NULL,
                         u_roots + (size_t)o * BGS_N,
                         ext_leaf, (ext_leaf >= 0) ? enc->el[inst][0] : NULL, sig_lay);
    }
    BgsAdrs u_base; adrs_zero(&u_base);
    adrs_set_layer(&u_base, (uint8_t)inst);
    adrs_set_tree(&u_base, addr);
    adrs_set_kp(&u_base, ((uint32_t)b_idx << 16) | 0x8000u);
    build_guarded_tree(hctx, bkt_root_out, u_roots, p->u,
                       (p->Eu > 0) ? p->cu : NULL, &u_base, 1u,
                       is_tb ? enc->u_idx[inst] : -1,
                       is_tb ? enc->eu[inst] : NULL, u_auth_ptr);
}

#ifdef BGS_ENABLE_PTHREADS
typedef struct {
    const BgsScheme *sc;
    const uint8_t *pk_seed;
    const uint8_t *sk_seed;
    uint64_t addr;
    int inst, B;
    const BgsEncoded *enc;
    uint8_t *bkt_roots;
    uint8_t *u_auth_ptr;
    uint8_t *l_sig_base;
    int *next_b;
    uint64_t ops_spent;
} BucketThreadJob;

static void *bucket_worker(void *arg) {
    BucketThreadJob *j = (BucketThreadJob *)arg;
    BgsHashCtx lctx;
    bgs_hash_init(&lctx, j->sc->hash_kind, j->pk_seed);
    bgs_hash_reset_ops(&lctx);
    for (;;) {
        int b_idx = __atomic_fetch_add(j->next_b, 1, __ATOMIC_RELAXED);
        if (b_idx >= j->B) break;
        build_one_bucket(j->sc, &lctx, j->sk_seed, j->addr, j->inst, b_idx, j->enc,
                         j->bkt_roots + (size_t)b_idx * BGS_N, j->u_auth_ptr, j->l_sig_base);
    }
    j->ops_spent = lctx.ops_count;
    return NULL;
}
#endif

static void bgs_fts_build_or_sign(const BgsScheme *sc, BgsHashCtx *hctx,
                                  const uint8_t sk_seed[BGS_N], uint64_t addr,
                                  const BgsEncoded *enc, uint8_t fts_root_out[BGS_N],
                                  uint8_t *fts_sig_payload_out) {
    const BgsParams *p = &sc->p;
    int B = 1 << p->b;
    size_t per_inst_bytes = (size_t)BGS_N * (size_t)(p->b + p->u + p->r * (p->L + 1));

    uint8_t inst_roots[BGS_MAX_K][BGS_N];
    uint8_t bkt_roots[(size_t)B * BGS_N];

    for (int inst = 0; inst < p->K; inst++) {
        uint8_t *inst_sig   = fts_sig_payload_out ? (fts_sig_payload_out + (size_t)inst * per_inst_bytes) : NULL;
        uint8_t *b_auth_ptr = inst_sig;
        uint8_t *u_auth_ptr = inst_sig ? (inst_sig + (size_t)p->b * BGS_N) : NULL;
        uint8_t *l_sig_base = inst_sig ? (u_auth_ptr + (size_t)p->u * BGS_N) : NULL;

#ifdef BGS_ENABLE_PTHREADS
        int nt = bgs_get_num_threads();
        if (nt > 1 && B >= 4) {
            if (nt > B) nt = B;
            pthread_t th[32];
            int started[32];
            BucketThreadJob jobs[32];
            int next_b = 0;
            for (int t = 0; t < nt; t++) {
                jobs[t] = (BucketThreadJob){
                    sc, hctx->pk_seed, sk_seed, addr, inst, B, enc,
                    bkt_roots, u_auth_ptr, l_sig_base, &next_b, 0
                };
                started[t] = start_worker(&th[t], bucket_worker, &jobs[t]);
            }
            for (int t = 0; t < nt; t++) {
                if (started[t]) pthread_join(th[t], NULL);
                hctx->ops_count += jobs[t].ops_spent;
            }
        } else
#endif
        {
            for (int b_idx = 0; b_idx < B; b_idx++) {
                build_one_bucket(sc, hctx, sk_seed, addr, inst, b_idx, enc,
                                 bkt_roots + (size_t)b_idx * BGS_N, u_auth_ptr, l_sig_base);
            }
        }
        BgsAdrs b_base; adrs_zero(&b_base);
        adrs_set_layer(&b_base, (uint8_t)inst);
        adrs_set_tree(&b_base, addr);
        adrs_set_kp(&b_base, 0xFFFF0000u);
        build_guarded_tree(hctx, inst_roots[inst], bkt_roots, p->b,
                           (p->Eb > 0) ? p->cb : NULL, &b_base, 2u,
                           enc ? enc->b_idx[inst] : -1,
                           enc ? enc->eb[inst] : NULL, b_auth_ptr);
    }
    combine_k_roots(hctx, fts_root_out, inst_roots, p->K, addr);
}

static void bgs_fts_verify_root(const BgsScheme *sc, BgsHashCtx *hctx, const BgsEncoded *enc,
                                const uint8_t *fts_sig_payload, uint8_t fts_root_out[BGS_N]) {
    const BgsParams *p = &sc->p;
    size_t per_inst_bytes = (size_t)BGS_N * (size_t)(p->b + p->u + p->r * (p->L + 1));
    uint8_t inst_roots[BGS_MAX_K][BGS_N];
    int cL = p->c[p->L];

    int inst = 0;
    /* Pairwise interleaved verification across FTS instances (e.g., K=2 for 4096 B, K=6 for 128f) */
    for (; inst + 1 < p->K; inst += 2) {
        int i0 = inst, i1 = inst + 1;
        const uint8_t *isig0 = fts_sig_payload + (size_t)i0 * per_inst_bytes;
        const uint8_t *isig1 = fts_sig_payload + (size_t)i1 * per_inst_bytes;
        const uint8_t *b_auth0 = isig0, *b_auth1 = isig1;
        const uint8_t *u_auth0 = isig0 + (size_t)p->b * BGS_N;
        const uint8_t *u_auth1 = isig1 + (size_t)p->b * BGS_N;
        const uint8_t *l_base0 = u_auth0 + (size_t)p->u * BGS_N;
        const uint8_t *l_base1 = u_auth1 + (size_t)p->u * BGS_N;

        uint8_t child0[BGS_N], child1[BGS_N];
        for (int lay = p->r - 1; lay >= 0; lay--) {
            const uint8_t *sl0 = l_base0 + (size_t)lay * (size_t)(p->L + 1) * BGS_N;
            const uint8_t *sl1 = l_base1 + (size_t)lay * (size_t)(p->L + 1) * BGS_N;
            int own0 = (lay == 0) ? enc->u_idx[i0] : enc->l_idx[i0][lay - 1];
            int own1 = (lay == 0) ? enc->u_idx[i1] : enc->l_idx[i1][lay - 1];
            int lf0  = enc->l_idx[i0][lay];
            int lf1  = enc->l_idx[i1][lay];
            const int *el0 = enc->el[i0][lay];
            const int *el1 = enc->el[i1][lay];

            BgsAdrs base0, base1;
            adrs_zero(&base0); adrs_set_layer(&base0, (uint8_t)i0); adrs_set_tree(&base0, enc->addr);
            adrs_set_kp(&base0, ((uint32_t)enc->b_idx[i0] << 16) | ((uint32_t)lay << 9) | (uint32_t)own0);
            adrs_zero(&base1); adrs_set_layer(&base1, (uint8_t)i1); adrs_set_tree(&base1, enc->addr);
            adrs_set_kp(&base1, ((uint32_t)enc->b_idx[i1] << 16) | ((uint32_t)lay << 9) | (uint32_t)own1);

            uint8_t nd[2][BGS_N];
            memcpy(nd[0], sl0, BGS_N);
            memcpy(nd[1], sl1, BGS_N);
            int e0 = el0[p->L], e1 = el1[p->L];
            if (e0 > 0 || e1 > 0) {
                BgsAdrs ac[2] = { base0, base1 };
                adrs_set_type(&ac[0], ADRS_BGS_CHAIN); adrs_set_chain(&ac[0], (1u << 20) | (uint32_t)lf0);
                adrs_set_type(&ac[1], ADRS_BGS_CHAIN); adrs_set_chain(&ac[1], (1u << 20) | (uint32_t)lf1);
                int m2 = (e0 < e1) ? e0 : e1;
                if (m2 > 0) {
                    uint32_t st[2] = { (uint32_t)(cL - e0), (uint32_t)(cL - e1) };
                    bgs_th1_chain_x2(hctx, nd, ac, st, m2);
                }
                if (e0 > m2) walk_guard_chain(hctx, nd[0], &ac[0], cL - e0 + m2, e0 - m2);
                if (e1 > m2) walk_guard_chain(hctx, nd[1], &ac[1], cL - e1 + m2, e1 - m2);
            }

            BgsAdrs alf[2] = { base0, base1 };
            adrs_set_type(&alf[0], ADRS_BGS_LEAF); adrs_set_chain(&alf[0], (uint32_t)lf0); adrs_set_hash(&alf[0], 0);
            adrs_set_type(&alf[1], ADRS_BGS_LEAF); adrs_set_chain(&alf[1], (uint32_t)lf1); adrs_set_hash(&alf[1], 0);
            uint8_t lval[2][BGS_N];
            if (lay == p->r - 1) {
                bgs_th1_x2(hctx, lval, alf, nd);
            } else {
                uint8_t ch_in[2][BGS_N];
                memcpy(ch_in[0], child0, BGS_N);
                memcpy(ch_in[1], child1, BGS_N);
                bgs_th2_x2(hctx, lval, alf, nd, ch_in);
            }

            verify_guarded_tree_x2(hctx, child0, child1, lval[0], lval[1], lf0, lf1,
                                   p->L, p->c, el0, el1, sl0 + BGS_N, sl1 + BGS_N,
                                   &base0, &base1, 0u);
        }

        BgsAdrs ub0, ub1;
        adrs_zero(&ub0); adrs_set_layer(&ub0, (uint8_t)i0); adrs_set_tree(&ub0, enc->addr);
        adrs_set_kp(&ub0, ((uint32_t)enc->b_idx[i0] << 16) | 0x8000u);
        adrs_zero(&ub1); adrs_set_layer(&ub1, (uint8_t)i1); adrs_set_tree(&ub1, enc->addr);
        adrs_set_kp(&ub1, ((uint32_t)enc->b_idx[i1] << 16) | 0x8000u);
        uint8_t bkt0[BGS_N], bkt1[BGS_N];
        verify_guarded_tree_x2(hctx, bkt0, bkt1, child0, child1, enc->u_idx[i0], enc->u_idx[i1],
                               p->u, (p->Eu > 0) ? p->cu : NULL,
                               (p->Eu > 0) ? enc->eu[i0] : NULL, (p->Eu > 0) ? enc->eu[i1] : NULL,
                               u_auth0, u_auth1, &ub0, &ub1, 1u);

        BgsAdrs bb0, bb1;
        adrs_zero(&bb0); adrs_set_layer(&bb0, (uint8_t)i0); adrs_set_tree(&bb0, enc->addr);
        adrs_set_kp(&bb0, 0xFFFF0000u);
        adrs_zero(&bb1); adrs_set_layer(&bb1, (uint8_t)i1); adrs_set_tree(&bb1, enc->addr);
        adrs_set_kp(&bb1, 0xFFFF0000u);
        verify_guarded_tree_x2(hctx, inst_roots[i0], inst_roots[i1], bkt0, bkt1,
                               enc->b_idx[i0], enc->b_idx[i1], p->b,
                               (p->Eb > 0) ? p->cb : NULL,
                               (p->Eb > 0) ? enc->eb[i0] : NULL, (p->Eb > 0) ? enc->eb[i1] : NULL,
                               b_auth0, b_auth1, &bb0, &bb1, 2u);
    }

    for (; inst < p->K; inst++) {
        const uint8_t *inst_sig = fts_sig_payload + (size_t)inst * per_inst_bytes;
        const uint8_t *b_auth = inst_sig;
        const uint8_t *u_auth = inst_sig + (size_t)p->b * BGS_N;
        const uint8_t *l_base = u_auth + (size_t)p->u * BGS_N;

        uint8_t child_root[BGS_N];
        for (int lay = p->r - 1; lay >= 0; lay--) {
            const uint8_t *sig_lay = l_base + (size_t)lay * (size_t)(p->L + 1) * BGS_N;
            int owner_idx = (lay == 0) ? enc->u_idx[inst] : enc->l_idx[inst][lay - 1];
            int leaf_idx  = enc->l_idx[inst][lay];
            const int *el = enc->el[inst][lay];

            BgsAdrs base; adrs_zero(&base);
            adrs_set_layer(&base, (uint8_t)inst);
            adrs_set_tree(&base, enc->addr);
            adrs_set_kp(&base, ((uint32_t)enc->b_idx[inst] << 16) | ((uint32_t)lay << 9) | (uint32_t)owner_idx);

            uint8_t node[BGS_N];
            memcpy(node, sig_lay, BGS_N);
            if (el[p->L] > 0) {
                BgsAdrs a_ch = base; adrs_set_type(&a_ch, ADRS_BGS_CHAIN);
                adrs_set_chain(&a_ch, (1u << 20) | (uint32_t)leaf_idx);
                walk_guard_chain(hctx, node, &a_ch, cL - el[p->L], el[p->L]);
            }
            BgsAdrs a_lf = base; adrs_set_type(&a_lf, ADRS_BGS_LEAF);
            adrs_set_chain(&a_lf, (uint32_t)leaf_idx); adrs_set_hash(&a_lf, 0);
            uint8_t leaf_val[BGS_N];
            if (lay == p->r - 1) bgs_th1(hctx, leaf_val, &a_lf, node);
            else                 bgs_th2(hctx, leaf_val, &a_lf, node, child_root);

            verify_guarded_tree(hctx, child_root, leaf_val, leaf_idx, p->L, p->c, el,
                                sig_lay + BGS_N, &base, 0u);
        }
        BgsAdrs u_base; adrs_zero(&u_base);
        adrs_set_layer(&u_base, (uint8_t)inst); adrs_set_tree(&u_base, enc->addr);
        adrs_set_kp(&u_base, ((uint32_t)enc->b_idx[inst] << 16) | 0x8000u);
        uint8_t bkt_root[BGS_N];
        verify_guarded_tree(hctx, bkt_root, child_root, enc->u_idx[inst], p->u,
                            (p->Eu > 0) ? p->cu : NULL, (p->Eu > 0) ? enc->eu[inst] : NULL,
                            u_auth, &u_base, 1u);

        BgsAdrs b_base; adrs_zero(&b_base);
        adrs_set_layer(&b_base, (uint8_t)inst); adrs_set_tree(&b_base, enc->addr);
        adrs_set_kp(&b_base, 0xFFFF0000u);
        verify_guarded_tree(hctx, inst_roots[inst], bkt_root, enc->b_idx[inst], p->b,
                            (p->Eb > 0) ? p->cb : NULL, (p->Eb > 0) ? enc->eb[inst] : NULL,
                            b_auth, &b_base, 2u);
    }
    combine_k_roots(hctx, fts_root_out, inst_roots, p->K, enc->addr);
}

static int wots_extract_digits(const uint8_t dgst[BGS_N], int w, int l, int *dig) {
    int sum = 0;
    if (w == 16) {
        for (int i = 0; i < 16; i++) {
            dig[2 * i]     = (dgst[i] >> 4) & 0x0F;
            dig[2 * i + 1] = dgst[i] & 0x0F;
            sum += dig[2 * i] + dig[2 * i + 1];
        }
    } else {
        for (int i = 0; i < l; i++) { dig[i] = dgst[i]; sum += dig[i]; }
    }
    return sum;
}

static void wots_leaf_build(const BgsScheme *sc, BgsHashCtx *hctx, const uint8_t sk_seed[BGS_N],
                            int layer, uint64_t tree, uint32_t leaf, int is_sig,
                            const int *dig, uint8_t pk_out[BGS_N], uint8_t *sig_wots_out) {
    int l = sc->wots_l, w = sc->p.w;
    uint8_t tops[32 * BGS_N];
    BgsAdrs a_prf, a_h, a_pk;
    adrs_zero(&a_prf); adrs_set_layer(&a_prf, (uint8_t)layer); adrs_set_tree(&a_prf, tree);
    adrs_set_type(&a_prf, ADRS_WOTS_PRF); adrs_set_kp(&a_prf, leaf);
    a_h = a_prf; adrs_set_type(&a_h, ADRS_WOTS_HASH);
    a_pk = a_prf; adrs_set_type(&a_pk, ADRS_WOTS_PK);

    assert((l & 3) == 0);
    for (int i = 0; i < l; i += 4) {
        uint8_t nd[4][BGS_N];
        BgsAdrs ap[4], ah[4];
        for (int k = 0; k < 4; k++) {
            ap[k] = a_prf; adrs_set_chain(&ap[k], (uint32_t)(i + k)); adrs_set_hash(&ap[k], 0);
            ah[k] = a_h;   adrs_set_chain(&ah[k], (uint32_t)(i + k));
        }
        bgs_prf_x4(hctx, nd, sk_seed, ap);

        if (!is_sig) {
            const uint32_t z0[4] = {0, 0, 0, 0};
            bgs_th1_chain_x4(hctx, nd, ah, z0, w - 1);
        } else {
            for (int s = 0; s < w - 1; s++) {
                for (int k = 0; k < 4; k++) {
                    if (s == dig[i + k])
                        memcpy(sig_wots_out + (size_t)(i + k) * BGS_N, nd[k], BGS_N);
                    adrs_set_hash(&ah[k], (uint32_t)s);
                }
                bgs_th1_x4(hctx, nd, ah, nd);
            }
            for (int k = 0; k < 4; k++) {
                if (dig[i + k] == w - 1)
                    memcpy(sig_wots_out + (size_t)(i + k) * BGS_N, nd[k], BGS_N);
            }
        }
        for (int k = 0; k < 4; k++) memcpy(tops + (size_t)(i + k) * BGS_N, nd[k], BGS_N);
    }
    bgs_th_multi(hctx, pk_out, &a_pk, tops, (size_t)l);
}

static int xmss_find_wots_ctr(const BgsScheme *sc, BgsHashCtx *hctx, int layer, uint64_t tree,
                              uint32_t sig_leaf, const uint8_t msg[BGS_N],
                              int dig[32], uint32_t *ctr_out) {
    BgsAdrs a_ctr; adrs_zero(&a_ctr); adrs_set_layer(&a_ctr, (uint8_t)layer);
    adrs_set_tree(&a_ctr, tree); adrs_set_type(&a_ctr, ADRS_WOTS_CTR);
    adrs_set_kp(&a_ctr, sig_leaf);
    uint8_t dgst[BGS_N];
    for (uint64_t ctr = 0; ctr < (1ULL << 32); ctr++) {
        bgs_th1c(hctx, dgst, &a_ctr, msg, (uint32_t)ctr);
        if (wots_extract_digits(dgst, sc->p.w, sc->wots_l, dig) == sc->p.swn) {
            *ctr_out = (uint32_t)ctr;
            return 0;
        }
    }
    return -1;
}

static void xmss_fold_level(BgsHashCtx *hctx, const BgsAdrs *a_tree_level,
                            const uint8_t *child_nodes, uint8_t *parent_nodes, int next_n) {
    int i = 0;
    for (; i + 3 < next_n; i += 4) {
        uint8_t lt[4][BGS_N], rt[4][BGS_N], out4[4][BGS_N];
        BgsAdrs an[4];
        for (int k = 0; k < 4; k++) {
            memcpy(lt[k], child_nodes + (size_t)(2 * (i + k)) * BGS_N, BGS_N);
            memcpy(rt[k], child_nodes + (size_t)(2 * (i + k) + 1) * BGS_N, BGS_N);
            an[k] = *a_tree_level;
            adrs_set_hash(&an[k], (uint32_t)(i + k));
        }
        bgs_th2_x4(hctx, out4, an, lt, rt);
        for (int k = 0; k < 4; k++)
            memcpy(parent_nodes + (size_t)(i + k) * BGS_N, out4[k], BGS_N);
    }
    for (; i + 1 < next_n; i += 2) {
        uint8_t lt[2][BGS_N], rt[2][BGS_N], out2[2][BGS_N];
        BgsAdrs an[2];
        for (int k = 0; k < 2; k++) {
            memcpy(lt[k], child_nodes + (size_t)(2 * (i + k)) * BGS_N, BGS_N);
            memcpy(rt[k], child_nodes + (size_t)(2 * (i + k) + 1) * BGS_N, BGS_N);
            an[k] = *a_tree_level;
            adrs_set_hash(&an[k], (uint32_t)(i + k));
        }
        bgs_th2_x2(hctx, out2, an, lt, rt);
        memcpy(parent_nodes + (size_t)i * BGS_N, out2[0], BGS_N);
        memcpy(parent_nodes + (size_t)(i + 1) * BGS_N, out2[1], BGS_N);
    }
    for (; i < next_n; i++) {
        BgsAdrs an = *a_tree_level;
        adrs_set_hash(&an, (uint32_t)i);
        bgs_th2(hctx, parent_nodes + (size_t)i * BGS_N, &an,
                child_nodes + (size_t)(2 * i) * BGS_N,
                child_nodes + (size_t)(2 * i + 1) * BGS_N);
    }
}

#ifdef BGS_ENABLE_PTHREADS
typedef struct {
    const BgsScheme *sc;
    const uint8_t *pk_seed;
    const uint8_t *sk_seed;
    int layer, start_leaf, end_leaf, sig_leaf;
    uint64_t tree;
    const int *dig;
    uint8_t *nodes;
    uint8_t *sig_wots;
    uint64_t ops_spent;
} XmssLeafJob;

static void *xmss_leaf_worker(void *arg) {
    XmssLeafJob *j = (XmssLeafJob *)arg;
    BgsHashCtx lctx;
    bgs_hash_init(&lctx, j->sc->hash_kind, j->pk_seed);
    bgs_hash_reset_ops(&lctx);
    for (int leaf = j->start_leaf; leaf < j->end_leaf; leaf++) {
        wots_leaf_build(j->sc, &lctx, j->sk_seed, j->layer, j->tree, (uint32_t)leaf,
                        (leaf == j->sig_leaf), j->dig,
                        j->nodes + (size_t)leaf * BGS_N, j->sig_wots);
    }
    j->ops_spent = lctx.ops_count;
    return NULL;
}
#endif

static void xmss_build_leaves(const BgsScheme *sc, BgsHashCtx *hctx, const uint8_t sk_seed[BGS_N],
                              int layer, uint64_t tree, int nleaves, int sig_leaf,
                              const int *dig, uint8_t *leaves_out, uint8_t *sig_wots,
                              int allow_threads) {
#ifdef BGS_ENABLE_PTHREADS
    int nt = bgs_get_num_threads();
    if (allow_threads && nt > 1 && nleaves >= 64) {
        if (nt > nleaves) nt = nleaves;
        pthread_t th[32];
        int started[32];
        XmssLeafJob jobs[32];
        int per = (nleaves + nt - 1) / nt;
        int active = 0;
        for (int t = 0; t < nt; t++) {
            int st = t * per;
            if (st >= nleaves) break;
            int en = st + per; if (en > nleaves) en = nleaves;
            jobs[t] = (XmssLeafJob){
                sc, hctx->pk_seed, sk_seed, layer, st, en, sig_leaf,
                tree, dig, leaves_out, sig_wots, 0
            };
            started[t] = start_worker(&th[t], xmss_leaf_worker, &jobs[t]);
            active++;
        }
        for (int t = 0; t < active; t++) {
            if (started[t]) pthread_join(th[t], NULL);
            hctx->ops_count += jobs[t].ops_spent;
        }
        return;
    }
#else
    (void)allow_threads;
#endif
    for (int leaf = 0; leaf < nleaves; leaf++) {
        wots_leaf_build(sc, hctx, sk_seed, layer, tree, (uint32_t)leaf,
                        (leaf == sig_leaf), dig, leaves_out + (size_t)leaf * BGS_N, sig_wots);
    }
}

/* Populate a full 1-based binary heap tree of (2*nleaves - 1) nodes (root at slot 0,
   leaf j at slot (nleaves - 1 + j)), optionally also signing sig_leaf during the same pass. */
static int xmss_build_full_tree(const BgsScheme *sc, BgsHashCtx *hctx, const uint8_t sk_seed[BGS_N],
                                int layer, uint64_t tree, int sig_leaf, const uint8_t *msg_to_sign,
                                uint8_t *heap_nodes_out, uint8_t *ht_layer_sig_out,
                                int allow_threads) {
    int hp = sc->p.h / sc->p.d;
    int nleaves = 1 << hp;
    int dig[32] = {0};

    if (sig_leaf >= 0) {
        uint32_t ctr = 0;
        if (xmss_find_wots_ctr(sc, hctx, layer, tree, (uint32_t)sig_leaf, msg_to_sign, dig, &ctr) != 0)
            return -1;
        store_be32(ht_layer_sig_out, ctr);
    }

    uint8_t *leaves = heap_nodes_out + (size_t)(nleaves - 1) * BGS_N;
    uint8_t *sig_wots = (sig_leaf >= 0) ? (ht_layer_sig_out + 4) : NULL;
    xmss_build_leaves(sc, hctx, sk_seed, layer, tree, nleaves, sig_leaf, dig,
                      leaves, sig_wots, allow_threads);

    BgsAdrs a_tree; adrs_zero(&a_tree); adrs_set_layer(&a_tree, (uint8_t)layer);
    adrs_set_tree(&a_tree, tree); adrs_set_type(&a_tree, ADRS_TREE);

    uint8_t *auth_out = (sig_leaf >= 0) ? (ht_layer_sig_out + 4 + (size_t)sc->wots_l * BGS_N) : NULL;
    int idx = sig_leaf, cur_n = nleaves;
    for (int ht = 0; ht < hp; ht++) {
        uint8_t *child_base = heap_nodes_out + (size_t)(cur_n - 1) * BGS_N;
        if (idx >= 0) {
            memcpy(auth_out + (size_t)ht * BGS_N, child_base + (size_t)(idx ^ 1) * BGS_N, BGS_N);
            idx >>= 1;
        }
        int next_n = cur_n >> 1;
        uint8_t *parent_base = heap_nodes_out + (size_t)(next_n - 1) * BGS_N;
        adrs_set_chain(&a_tree, (uint32_t)(ht + 1));
        xmss_fold_level(hctx, &a_tree, child_base, parent_base, next_n);
        cur_n = next_n;
    }
    return 0;
}

static int xmss_build_or_sign(const BgsScheme *sc, BgsHashCtx *hctx, const uint8_t sk_seed[BGS_N],
                              int layer, uint64_t tree, int sig_leaf, const uint8_t *msg_to_sign,
                              uint8_t root_out[BGS_N], uint8_t *ht_layer_sig_out) {
    int hp = sc->p.h / sc->p.d;
    int nleaves = 1 << hp;
    int dig[32] = {0};

    if (sig_leaf >= 0) {
        uint32_t ctr = 0;
        if (xmss_find_wots_ctr(sc, hctx, layer, tree, (uint32_t)sig_leaf, msg_to_sign, dig, &ctr) != 0)
            return -1;
        store_be32(ht_layer_sig_out, ctr);
    }

    uint8_t *nodes = malloc((size_t)nleaves * BGS_N);
    if (!nodes) return -1;
    uint8_t *sig_wots = (sig_leaf >= 0) ? (ht_layer_sig_out + 4) : NULL;
    xmss_build_leaves(sc, hctx, sk_seed, layer, tree, nleaves, sig_leaf, dig, nodes, sig_wots, 1);

    BgsAdrs a_tree; adrs_zero(&a_tree); adrs_set_layer(&a_tree, (uint8_t)layer);
    adrs_set_tree(&a_tree, tree); adrs_set_type(&a_tree, ADRS_TREE);

    uint8_t *auth_out = (sig_leaf >= 0) ? (ht_layer_sig_out + 4 + (size_t)sc->wots_l * BGS_N) : NULL;
    int idx = sig_leaf, cur_n = nleaves;
    for (int ht = 0; ht < hp; ht++) {
        if (idx >= 0) {
            memcpy(auth_out + (size_t)ht * BGS_N, nodes + (size_t)(idx ^ 1) * BGS_N, BGS_N);
            idx >>= 1;
        }
        int next_n = cur_n >> 1;
        adrs_set_chain(&a_tree, (uint32_t)(ht + 1));
        xmss_fold_level(hctx, &a_tree, nodes, nodes, next_n);
        cur_n = next_n;
    }
    if (root_out) memcpy(root_out, nodes, BGS_N);
    free(nodes);
    return 0;
}

static int xmss_sign_from_cached_tree(const BgsScheme *sc, BgsHashCtx *hctx,
                                      const uint8_t sk_seed[BGS_N], int layer, uint64_t tree,
                                      int sig_leaf, const uint8_t msg_to_sign[BGS_N],
                                      const uint8_t *cached_nodes,
                                      uint8_t root_out[BGS_N], uint8_t *ht_layer_sig_out) {
    int hp = sc->p.h / sc->p.d;
    int nleaves = 1 << hp;
    int dig[32] = {0};
    uint32_t ctr = 0;
    if (xmss_find_wots_ctr(sc, hctx, layer, tree, (uint32_t)sig_leaf, msg_to_sign, dig, &ctr) != 0)
        return -1;
    store_be32(ht_layer_sig_out, ctr);

    uint8_t cur[BGS_N];
    wots_leaf_build(sc, hctx, sk_seed, layer, tree, (uint32_t)sig_leaf,
                    1, dig, cur, ht_layer_sig_out + 4);

    if (memcmp(cur, cached_nodes + (size_t)(nleaves - 1 + sig_leaf) * BGS_N, BGS_N) != 0)
        return -2;

    uint8_t *auth_out = ht_layer_sig_out + 4 + (size_t)sc->wots_l * BGS_N;
    BgsAdrs a_tree; adrs_zero(&a_tree); adrs_set_layer(&a_tree, (uint8_t)layer);
    adrs_set_tree(&a_tree, tree); adrs_set_type(&a_tree, ADRS_TREE);

    size_t heap_idx = (size_t)nleaves + (size_t)sig_leaf;
    uint32_t level_idx = (uint32_t)sig_leaf;
    for (int ht = 0; ht < hp; ht++) {
        const uint8_t *sib = cached_nodes + ((heap_idx ^ 1u) - 1u) * BGS_N;
        memcpy(auth_out + (size_t)ht * BGS_N, sib, BGS_N);
        adrs_set_chain(&a_tree, (uint32_t)(ht + 1));
        adrs_set_hash(&a_tree, level_idx >> 1);
        if (level_idx & 1u) bgs_th2(hctx, cur, &a_tree, sib, cur);
        else                bgs_th2(hctx, cur, &a_tree, cur, sib);
        heap_idx >>= 1;
        level_idx >>= 1;
    }
    if (memcmp(cur, cached_nodes, BGS_N) != 0) return -2;
    if (root_out) memcpy(root_out, cur, BGS_N);
    return 0;
}

static int xmss_verify_layer(const BgsScheme *sc, BgsHashCtx *hctx, int layer, uint64_t tree,
                             uint32_t leaf, const uint8_t msg[BGS_N], const uint8_t *ht_layer_sig,
                             uint8_t root_out[BGS_N]) {
    int hp = sc->p.h / sc->p.d;
    int l = sc->wots_l, w = sc->p.w, swn = sc->p.swn;
    uint32_t ctr = load_be32(ht_layer_sig);
    const uint8_t *sig_wots = ht_layer_sig + 4;
    const uint8_t *auth = sig_wots + (size_t)l * BGS_N;

    BgsAdrs a_ctr; adrs_zero(&a_ctr); adrs_set_layer(&a_ctr, (uint8_t)layer);
    adrs_set_tree(&a_ctr, tree); adrs_set_type(&a_ctr, ADRS_WOTS_CTR); adrs_set_kp(&a_ctr, leaf);
    uint8_t dgst[BGS_N];
    bgs_th1c(hctx, dgst, &a_ctr, msg, ctr);

    int dig[32];
    if (wots_extract_digits(dgst, w, l, dig) != swn) return -1;

    uint8_t tops[32 * BGS_N];
    memcpy(tops, sig_wots, (size_t)l * BGS_N);
    BgsAdrs a_h = a_ctr; adrs_set_type(&a_h, ADRS_WOTS_HASH);
    BgsAdrs a_pk = a_ctr; adrs_set_type(&a_pk, ADRS_WOTS_PK);

    /* 4-slot streaming LPT scheduler: sort non-empty chains descending by remaining steps
       so nearly 100% of WOTS+C verification compressions execute 4-way interleaved with
       zero dummy hashes and exact bit-for-bit parity. */
    int ord[32], rem_all[32];
    int n_nz = 0;
    for (int i = 0; i < l; i++) {
        int r = (w - 1) - dig[i];
        rem_all[i] = r;
        if (r > 0) ord[n_nz++] = i;
    }
    for (int i = 1; i < n_nz; i++) {
        int key = ord[i], rkey = rem_all[key], j = i - 1;
        while (j >= 0 && rem_all[ord[j]] < rkey) {
            ord[j + 1] = ord[j];
            j--;
        }
        ord[j + 1] = key;
    }

    int slot_idx[4], slot_rem[4];
    uint32_t slot_pos[4];
    uint8_t slot_nd[4][BGS_N];
    BgsAdrs slot_adrs[4];
    int active = 0, next_c = 0;

    while (active < 4 && next_c < n_nz) {
        int ci = ord[next_c++];
        slot_idx[active] = ci;
        slot_rem[active] = rem_all[ci];
        slot_pos[active] = (uint32_t)dig[ci];
        memcpy(slot_nd[active], tops + (size_t)ci * BGS_N, BGS_N);
        slot_adrs[active] = a_h;
        adrs_set_chain(&slot_adrs[active], (uint32_t)ci);
        active++;
    }

    while (active == 4) {
        int step = slot_rem[0];
        if (slot_rem[1] < step) step = slot_rem[1];
        if (slot_rem[2] < step) step = slot_rem[2];
        if (slot_rem[3] < step) step = slot_rem[3];
        bgs_th1_chain_x4(hctx, slot_nd, slot_adrs, slot_pos, step);
        int new_active = 0;
        for (int k = 0; k < 4; k++) {
            slot_pos[k] += (uint32_t)step;
            slot_rem[k] -= step;
            if (slot_rem[k] == 0) {
                memcpy(tops + (size_t)slot_idx[k] * BGS_N, slot_nd[k], BGS_N);
                if (next_c < n_nz) {
                    int ci = ord[next_c++];
                    slot_idx[new_active] = ci;
                    slot_rem[new_active] = rem_all[ci];
                    slot_pos[new_active] = (uint32_t)dig[ci];
                    memcpy(slot_nd[new_active], tops + (size_t)ci * BGS_N, BGS_N);
                    slot_adrs[new_active] = a_h;
                    adrs_set_chain(&slot_adrs[new_active], (uint32_t)ci);
                    new_active++;
                }
            } else {
                if (new_active != k) {
                    slot_idx[new_active] = slot_idx[k];
                    slot_rem[new_active] = slot_rem[k];
                    slot_pos[new_active] = slot_pos[k];
                    memcpy(slot_nd[new_active], slot_nd[k], BGS_N);
                    slot_adrs[new_active] = slot_adrs[k];
                }
                new_active++;
            }
        }
        active = new_active;
    }

    while (active >= 2) {
        int step = (slot_rem[0] < slot_rem[1]) ? slot_rem[0] : slot_rem[1];
        uint8_t nd2[2][BGS_N];
        BgsAdrs ad2[2] = { slot_adrs[0], slot_adrs[1] };
        uint32_t st2[2] = { slot_pos[0], slot_pos[1] };
        memcpy(nd2[0], slot_nd[0], BGS_N);
        memcpy(nd2[1], slot_nd[1], BGS_N);
        bgs_th1_chain_x2(hctx, nd2, ad2, st2, step);
        memcpy(slot_nd[0], nd2[0], BGS_N);
        memcpy(slot_nd[1], nd2[1], BGS_N);
        slot_pos[0] += (uint32_t)step; slot_rem[0] -= step;
        slot_pos[1] += (uint32_t)step; slot_rem[1] -= step;

        int new_active = 0;
        for (int k = 0; k < active; k++) {
            if (slot_rem[k] == 0) {
                memcpy(tops + (size_t)slot_idx[k] * BGS_N, slot_nd[k], BGS_N);
            } else {
                if (new_active != k) {
                    slot_idx[new_active] = slot_idx[k];
                    slot_rem[new_active] = slot_rem[k];
                    slot_pos[new_active] = slot_pos[k];
                    memcpy(slot_nd[new_active], slot_nd[k], BGS_N);
                    slot_adrs[new_active] = slot_adrs[k];
                }
                new_active++;
            }
        }
        active = new_active;
    }

    if (active == 1) {
        walk_guard_chain(hctx, slot_nd[0], &slot_adrs[0], (int)slot_pos[0], slot_rem[0]);
        memcpy(tops + (size_t)slot_idx[0] * BGS_N, slot_nd[0], BGS_N);
    }

    uint8_t cur[BGS_N];
    bgs_th_multi(hctx, cur, &a_pk, tops, (size_t)l);

    BgsAdrs a_tree; adrs_zero(&a_tree); adrs_set_layer(&a_tree, (uint8_t)layer);
    adrs_set_tree(&a_tree, tree); adrs_set_type(&a_tree, ADRS_TREE);
    uint32_t idx = leaf;
    for (int ht = 0; ht < hp; ht++) {
        adrs_set_chain(&a_tree, (uint32_t)(ht + 1));
        adrs_set_hash(&a_tree, idx >> 1);
        const uint8_t *sib = auth + (size_t)ht * BGS_N;
        if (idx & 1) bgs_th2(hctx, cur, &a_tree, sib, cur);
        else         bgs_th2(hctx, cur, &a_tree, cur, sib);
        idx >>= 1;
    }
    memcpy(root_out, cur, BGS_N);
    return 0;
}

/* Each published tree is immutable until exclusive cache destruction. */
static uint8_t *cache_mid_lookup(const BgsSignerCache *cache, size_t tree) {
    return __atomic_load_n(&cache->mid_trees[tree], __ATOMIC_ACQUIRE);
}

static void cache_mid_publish(BgsSignerCache *cache, size_t tree, uint8_t *nodes) {
    uint8_t *empty = NULL;
    if (!__atomic_compare_exchange_n(&cache->mid_trees[tree], &empty, nodes, 0,
                                     __ATOMIC_RELEASE, __ATOMIC_RELAXED)) {
        free(nodes);
        return;
    }
    __atomic_add_fetch(&cache->mid_populated, (size_t)1, __ATOMIC_RELAXED);
}

static int cache_build_mid(const BgsScheme *sc, BgsHashCtx *hctx, const BgsSecretKey *sk,
                           size_t tree, size_t tree_bytes, uint8_t **slot) {
    uint8_t *nodes = malloc(tree_bytes);
    if (!nodes) return -2;
    int rc = xmss_build_full_tree(sc, hctx, sk->sk_seed, sc->p.d - 2, tree,
                                  -1, NULL, nodes, NULL, 0);
    if (rc != 0) {
        free(nodes);
        return rc;
    }
    *slot = nodes;
    return 0;
}

#ifdef BGS_ENABLE_PTHREADS
typedef struct {
    const BgsScheme *sc;
    const BgsSecretKey *sk;
    BgsSignerCache *cache;
    size_t first, stride, tree_bytes;
    uint64_t ops_spent;
    int status;
} CacheMidJob;

static void *cache_mid_worker(void *arg) {
    CacheMidJob *job = arg;
    BgsHashCtx ctx;
    bgs_hash_init(&ctx, job->sc->hash_kind, job->sk->pk_seed);
    bgs_hash_reset_ops(&ctx);
    for (size_t i = job->first; i < job->cache->mid_tree_count; i += job->stride) {
        job->status = cache_build_mid(job->sc, &ctx, job->sk, i, job->tree_bytes,
                                      &job->cache->mid_trees[i]);
        if (job->status != 0) break;
    }
    job->ops_spent = ctx.ops_count;
    return NULL;
}
#endif

static int cache_build_all_mid(const BgsScheme *sc, BgsHashCtx *hctx, const BgsSecretKey *sk,
                               BgsSignerCache *cache, size_t tree_bytes) {
#ifdef BGS_ENABLE_PTHREADS
    int nt = bgs_get_num_threads();
    if (nt > 1 && cache->mid_tree_count >= 4) {
        if ((size_t)nt > cache->mid_tree_count) nt = (int)cache->mid_tree_count;
        pthread_t threads[32];
        CacheMidJob jobs[32];
        int started[32];
        for (int t = 0; t < nt; ++t) {
            jobs[t] = (CacheMidJob){sc, sk, cache, (size_t)t, (size_t)nt, tree_bytes, 0, 0};
            started[t] = start_worker(&threads[t], cache_mid_worker, &jobs[t]);
        }
        int status = 0;
        for (int t = 0; t < nt; ++t) {
            if (started[t]) pthread_join(threads[t], NULL);
            hctx->ops_count += jobs[t].ops_spent;
            if (jobs[t].status != 0) status = jobs[t].status;
        }
        return status;
    }
#endif
    for (size_t i = 0; i < cache->mid_tree_count; ++i) {
        int rc = cache_build_mid(sc, hctx, sk, i, tree_bytes, &cache->mid_trees[i]);
        if (rc != 0) return rc;
    }
    return 0;
}

/* A supplied root authenticates an existing key. During fused generation
   the top node instead supplies the new key's root. */
static int cache_init_with_root(const BgsScheme *sc, const BgsSecretKey *sk, BgsCacheMode mode,
                                const uint8_t *expected_root, BgsSignerCache *cache_out,
                                BgsMetrics *metrics_out) {
    if (metrics_out) memset(metrics_out, 0, sizeof(*metrics_out));
    if (!cache_out) return -1;
    memset(cache_out, 0, sizeof(*cache_out));
    if (!sc || !sk || !sc->total_sig_bytes ||
        mode < BGS_CACHE_NONE || mode > BGS_CACHE_LAZY_MID) return -1;
    if (mode == BGS_CACHE_NONE) return 0;

    int hp = 0;
    if (sc->p.d != 0) {
        if (sc->p.d < 0 || sc->p.h <= 0 || sc->p.h > 64 || sc->p.h % sc->p.d != 0)
            return -1;
        hp = sc->p.h / sc->p.d;
        if (hp <= 0 || hp > 16) return -1;
    }
    cache_out->mode = mode;
    cache_out->hash_kind = sc->hash_kind;
    cache_out->h = sc->p.h;
    cache_out->d = sc->p.d;
    cache_out->w = sc->p.w;
    cache_out->swn = sc->p.swn;
    memcpy(cache_out->pk_seed, sk->pk_seed, BGS_N);
    if (sc->p.d == 0) {
        memcpy(cache_out->pk_root, sk->pk_root, BGS_N);
        return 0;
    }

    cache_out->hp = hp;
    size_t nleaves = (size_t)1 << hp;
    cache_out->nodes_per_tree = 2 * nleaves - 1;
    size_t tree_bytes = cache_out->nodes_per_tree * BGS_N;
    BgsHashCtx hctx;
    bgs_hash_init(&hctx, sc->hash_kind, sk->pk_seed);
    bgs_hash_reset_ops(&hctx);

    int rc = -2;
    cache_out->top_tree = malloc(tree_bytes);
    if (!cache_out->top_tree) goto fail;
    rc = xmss_build_full_tree(sc, &hctx, sk->sk_seed, sc->p.d - 1, 0, -1, NULL,
                              cache_out->top_tree, NULL, 1);
    if (rc != 0) goto fail;
    if (expected_root && memcmp(cache_out->top_tree, expected_root, BGS_N) != 0) {
        rc = -3;
        goto fail;
    }
    memcpy(cache_out->pk_root, cache_out->top_tree, BGS_N);

    if (sc->p.d >= 2 && ((mode == BGS_CACHE_TOP_MID && hp <= 11) ||
                          (mode == BGS_CACHE_LAZY_MID && hp <= 14))) {
        cache_out->mid_tree_count = nleaves;
        cache_out->mid_trees = calloc(nleaves, sizeof(*cache_out->mid_trees));
        if (!cache_out->mid_trees) { rc = -2; goto fail; }
        if (mode == BGS_CACHE_TOP_MID) {
            rc = cache_build_all_mid(sc, &hctx, sk, cache_out, tree_bytes);
            if (rc != 0) goto fail;
            cache_out->mid_populated = nleaves;
        }
    }
    if (metrics_out) metrics_out->kg_ops = hctx.ops_count;
    return 0;

fail:
    bgs_cache_free(cache_out);
    return rc;
}

int bgs_cache_init(const BgsScheme *sc, const BgsSecretKey *sk, BgsCacheMode mode,
                   BgsSignerCache *cache_out, BgsMetrics *metrics_out) {
    return cache_init_with_root(sc, sk, mode, sk ? sk->pk_root : NULL, cache_out, metrics_out);
}

int bgs_keygen_cached(const BgsScheme *sc, BgsPublicKey *pk, BgsSecretKey *sk,
                      const uint8_t seed48[48], BgsCacheMode mode,
                      BgsSignerCache *cache_out, BgsMetrics *metrics_out) {
    if (metrics_out) memset(metrics_out, 0, sizeof(*metrics_out));
    if (cache_out) memset(cache_out, 0, sizeof(*cache_out));
    int rc = -1;
    if (!sc || !sc->total_sig_bytes || !pk || !sk || !seed48 || !cache_out ||
        mode < BGS_CACHE_NONE || mode > BGS_CACHE_LAZY_MID) goto fail;

    if (mode == BGS_CACHE_NONE || sc->p.d == 0) {
        rc = bgs_keygen_checked(sc, pk, sk, seed48, metrics_out);
        if (rc != 0) goto fail;
        rc = bgs_cache_init(sc, sk, mode, cache_out, NULL);
        if (rc != 0) goto fail;
        return 0;
    }

    memcpy(sk->sk_seed, seed48, BGS_N);
    memcpy(sk->sk_prf, seed48 + BGS_N, BGS_N);
    memcpy(sk->pk_seed, seed48 + 2 * BGS_N, BGS_N);
    rc = cache_init_with_root(sc, sk, mode, NULL, cache_out, metrics_out);
    if (rc != 0) goto fail;
    memcpy(sk->pk_root, cache_out->pk_root, BGS_N);
    memcpy(pk->pk_root, cache_out->pk_root, BGS_N);
    memcpy(pk->pk_seed, sk->pk_seed, BGS_N);
    return 0;

fail:
    if (metrics_out) memset(metrics_out, 0, sizeof(*metrics_out));
    if (pk) memset(pk, 0, sizeof(*pk));
    if (sk) memset(sk, 0, sizeof(*sk));
    return rc;
}

void bgs_cache_free(BgsSignerCache *cache) {
    if (!cache) return;
    free(cache->top_tree);
    if (cache->mid_trees) {
        for (size_t t = 0; t < cache->mid_tree_count; ++t) free(cache->mid_trees[t]);
        free(cache->mid_trees);
    }
    memset(cache, 0, sizeof(*cache));
}

size_t bgs_cache_bytes_allocated(const BgsSignerCache *cache) {
    if (!cache || !cache->top_tree) return 0;
    size_t populated = __atomic_load_n(&cache->mid_populated, __ATOMIC_RELAXED);
    return (1 + populated) * cache->nodes_per_tree * BGS_N;
}

size_t bgs_cache_storage_bytes(const BgsSignerCache *cache) {
    if (!cache) return 0;
    return bgs_cache_bytes_allocated(cache) + cache->mid_tree_count * sizeof(*cache->mid_trees);
}

int bgs_keygen_checked(const BgsScheme *sc, BgsPublicKey *pk, BgsSecretKey *sk,
                       const uint8_t seed48[48], BgsMetrics *metrics_out) {
    if (metrics_out) memset(metrics_out, 0, sizeof(*metrics_out));
    if (!sc || sc->total_sig_bytes == 0 || !pk || !sk || !seed48) goto fail;
    uint8_t root[BGS_N];
    BgsHashCtx hctx;
    bgs_hash_init(&hctx, sc->hash_kind, seed48 + 2 * BGS_N);
    bgs_hash_reset_ops(&hctx);

    if (sc->p.d > 0) {
        if (xmss_build_or_sign(sc, &hctx, seed48, sc->p.d - 1, 0, -1, NULL, root, NULL) != 0)
            goto fail;
    } else {
        bgs_fts_build_or_sign(sc, &hctx, seed48, 0, NULL, root, NULL);
    }
    memcpy(sk->sk_seed, seed48, BGS_N);
    memcpy(sk->sk_prf,  seed48 + BGS_N, BGS_N);
    memcpy(sk->pk_seed, seed48 + 2 * BGS_N, BGS_N);
    memcpy(pk->pk_seed, sk->pk_seed, BGS_N);
    memcpy(pk->pk_root, root, BGS_N);
    memcpy(sk->pk_root, root, BGS_N);
    if (metrics_out) metrics_out->kg_ops = hctx.ops_count;
    return 0;

fail:
    if (pk) memset(pk, 0, sizeof(*pk));
    if (sk) memset(sk, 0, sizeof(*sk));
    return -1;
}

void bgs_keygen(const BgsScheme *sc, BgsPublicKey *pk, BgsSecretKey *sk,
                const uint8_t seed48[48], BgsMetrics *metrics_out) {
    (void)bgs_keygen_checked(sc, pk, sk, seed48, metrics_out);
}

int bgs_sign_cached(const BgsScheme *sc, const BgsSecretKey *sk,
                    BgsSignerCache *cache,
                    const uint8_t *msg, size_t msg_len, const uint8_t opt_rand[BGS_N],
                    uint8_t *sig_out, size_t *sig_len_out, BgsMetrics *metrics_out) {
    if (sig_len_out) *sig_len_out = 0;
    if (metrics_out) memset(metrics_out, 0, sizeof(*metrics_out));
    if (!sc || !sk || !sc->total_sig_bytes || (!msg && msg_len) || !sig_out ||
        (sc->p.d > 0 && !opt_rand) ||
        (sc->hash_kind == BGS_HASH_SHA256 && msg_len > UINT64_MAX / 8)) return -1;
    if (cache && cache->mode != BGS_CACHE_NONE) {
        if (cache->mode < BGS_CACHE_TOP_ONLY || cache->mode > BGS_CACHE_LAZY_MID ||
            cache->hash_kind != sc->hash_kind || cache->h != sc->p.h || cache->d != sc->p.d ||
            cache->w != sc->p.w || cache->swn != sc->p.swn ||
            memcmp(cache->pk_seed, sk->pk_seed, BGS_N) != 0 ||
            memcmp(cache->pk_root, sk->pk_root, BGS_N) != 0) return -2;
    }

    BgsHashCtx hctx;
    bgs_hash_init(&hctx, sc->hash_kind, sk->pk_seed);
    bgs_hash_reset_ops(&hctx);

    uint8_t R[BGS_N] = {0}, h_msg[32];
    if (sc->p.d > 0) {
        bgs_prf_msg(&hctx, R, sk->sk_prf, opt_rand, msg, msg_len);
        bgs_h_msg(&hctx, h_msg, R, sk->pk_root, msg, msg_len);
    } else {
        bgs_h_msg(&hctx, h_msg, R, sk->pk_root, msg, msg_len);
    }

    uint64_t ops_before_enc = hctx.ops_count;
    BgsEncoded enc;
    uint32_t ctr = 0;
    if (!bgs_find_counter(sc, &hctx, h_msg, &ctr, &enc)) return -1;
    uint64_t ops_after_enc = hctx.ops_count;
    if (sc->p.d == 0) enc.addr = 0;

    const size_t sig_size = sc->total_sig_bytes;
    uint8_t *staged = malloc(sig_size);
    if (!staged) return -1;
    uint8_t *p_sig = staged;
    int status = -1;
    if (sc->p.d > 0) { memcpy(p_sig, R, BGS_N); p_sig += BGS_N; }
    store_be32(p_sig, ctr);
    p_sig += 4;

    uint8_t fts_root[BGS_N];
    bgs_fts_build_or_sign(sc, &hctx, sk->sk_seed, enc.addr, &enc, fts_root, p_sig);
    p_sig += (sc->fts_sig_bytes - 4);
    uint64_t ops_after_graph = hctx.ops_count;

    uint8_t *pending_mid = NULL;
    size_t pending_index = 0;
    if (sc->p.d > 0) {
        int hp = sc->p.h / sc->p.d;
        uint64_t leaf_mask = (1ULL << hp) - 1;
        uint64_t tree = enc.addr >> hp;
        int leaf = (int)(enc.addr & leaf_mask);
        uint8_t cur_root[BGS_N];
        memcpy(cur_root, fts_root, BGS_N);
        size_t per_lay_bytes = 4 + (size_t)BGS_N * (size_t)(sc->wots_l + hp);

        for (int lay = 0; lay < sc->p.d; lay++) {
            uint8_t next_root[BGS_N];
            int rc = 0;
            if (cache && cache->mode != BGS_CACHE_NONE && lay == sc->p.d - 1 &&
                tree == 0 && cache->top_tree) {
                rc = xmss_sign_from_cached_tree(sc, &hctx, sk->sk_seed, lay, tree, leaf,
                                                cur_root, cache->top_tree, next_root, p_sig);
            } else if (cache && cache->mid_trees && lay == sc->p.d - 2 &&
                       tree < cache->mid_tree_count) {
                uint8_t *nodes = cache_mid_lookup(cache, (size_t)tree);
                if (nodes) {
                    rc = xmss_sign_from_cached_tree(sc, &hctx, sk->sk_seed, lay, tree, leaf,
                                                    cur_root, nodes, next_root, p_sig);
                } else if (cache->mode == BGS_CACHE_LAZY_MID &&
                           (pending_mid = malloc(cache->nodes_per_tree * BGS_N)) != NULL) {
                    pending_index = (size_t)tree;
                    rc = xmss_build_full_tree(sc, &hctx, sk->sk_seed, lay, tree, leaf,
                                              cur_root, pending_mid, p_sig, 1);
                    if (rc == 0) memcpy(next_root, pending_mid, BGS_N);
                } else {
                    rc = xmss_build_or_sign(sc, &hctx, sk->sk_seed, lay, tree, leaf,
                                            cur_root, next_root, p_sig);
                }
            } else {
                rc = xmss_build_or_sign(sc, &hctx, sk->sk_seed, lay, tree, leaf,
                                        cur_root, next_root, p_sig);
            }
            if (rc != 0) {
                status = rc;
                goto cleanup;
            }
            memcpy(cur_root, next_root, BGS_N);
            p_sig += per_lay_bytes;
            leaf = (int)(tree & leaf_mask);
            tree >>= hp;
        }
        if (memcmp(cur_root, sk->pk_root, BGS_N) != 0) {
            status = -2;
            goto cleanup;
        }
    } else if (memcmp(fts_root, sk->pk_root, BGS_N) != 0) {
        status = -2;
        goto cleanup;
    }

    size_t written = (size_t)(p_sig - staged);
    if (written != sig_size) goto cleanup;
    if (pending_mid) {
        cache_mid_publish(cache, pending_index, pending_mid);
        pending_mid = NULL; /* Publication takes ownership. */
    }
    memcpy(sig_out, staged, written);
    if (sig_len_out) *sig_len_out = written;
    if (metrics_out) {
        metrics_out->fts_enc_ops    = ops_after_enc - ops_before_enc;
        metrics_out->fts_graph_ops  = ops_after_graph - ops_after_enc;
        metrics_out->ht_sign_ops    = hctx.ops_count - ops_after_graph;
        metrics_out->total_sign_ops = hctx.ops_count;
        metrics_out->fts_ctr_used   = ctr;
    }
    status = 0;

cleanup:
    free(pending_mid);
    /* A failed signature may contain previously undisclosed openings. */
    volatile uint8_t *wipe = staged;
    for (size_t i = 0; i < sig_size; i++) wipe[i] = 0;
    free(staged);
    return status;
}

int bgs_sign(const BgsScheme *sc, const BgsSecretKey *sk,
             const uint8_t *msg, size_t msg_len, const uint8_t opt_rand[BGS_N],
             uint8_t *sig_out, size_t *sig_len_out, BgsMetrics *metrics_out) {
    return bgs_sign_cached(sc, sk, NULL, msg, msg_len, opt_rand, sig_out, sig_len_out, metrics_out);
}

int bgs_verify(const BgsScheme *sc, const BgsPublicKey *pk,
               const uint8_t *msg, size_t msg_len,
               const uint8_t *sig, size_t sig_len, BgsMetrics *metrics_out) {
    if (metrics_out) memset(metrics_out, 0, sizeof(*metrics_out));
    if (!sc || sc->total_sig_bytes == 0 || !pk || (!msg && msg_len) ||
        (sc->hash_kind == BGS_HASH_SHA256 && msg_len > UINT64_MAX / 8) ||
        !sig || sig_len != sc->total_sig_bytes) return -1;
    BgsHashCtx hctx;
    bgs_hash_init(&hctx, sc->hash_kind, pk->pk_seed);
    bgs_hash_reset_ops(&hctx);

    const uint8_t *p_sig = sig;
    uint8_t R[BGS_N] = {0}, h_msg[32];
    if (sc->p.d > 0) { memcpy(R, p_sig, BGS_N); p_sig += BGS_N; }
    bgs_h_msg(&hctx, h_msg, R, pk->pk_root, msg, msg_len);
    uint64_t ops_after_hmsg = hctx.ops_count;

    uint32_t ctr = load_be32(p_sig);
    p_sig += 4;

    BgsEncoded enc;
    if (!bgs_encode_try(sc, &hctx, h_msg, ctr, &enc)) return -2;
    if (sc->p.d == 0) enc.addr = 0;

    uint8_t cur_root[BGS_N];
    bgs_fts_verify_root(sc, &hctx, &enc, p_sig, cur_root);
    p_sig += (sc->fts_sig_bytes - 4);
    uint64_t ops_after_fts = hctx.ops_count;

    if (sc->p.d > 0) {
        int hp = sc->p.h / sc->p.d;
        uint64_t leaf_mask = (1ULL << hp) - 1;
        uint64_t tree = enc.addr >> hp;
        uint32_t leaf = (uint32_t)(enc.addr & leaf_mask);
        size_t per_lay_bytes = 4 + (size_t)BGS_N * (size_t)(sc->wots_l + hp);

        for (int lay = 0; lay < sc->p.d; lay++) {
            uint8_t next_root[BGS_N];
            if (xmss_verify_layer(sc, &hctx, lay, tree, leaf, cur_root, p_sig, next_root) != 0) return -3;
            memcpy(cur_root, next_root, BGS_N);
            p_sig += per_lay_bytes;
            leaf = (uint32_t)(tree & leaf_mask);
            tree >>= hp;
        }
    }

    if (metrics_out) {
        memset(metrics_out, 0, sizeof(*metrics_out));
        metrics_out->fts_verify_ops = ops_after_fts - ops_after_hmsg;
        metrics_out->ht_verify_ops  = hctx.ops_count - ops_after_fts;
        metrics_out->verify_ops     = hctx.ops_count;
    }
    return (memcmp(cur_root, pk->pk_root, BGS_N) == 0) ? 0 : -4;
}
