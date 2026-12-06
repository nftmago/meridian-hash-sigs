/*
 * Self-contained Keccak-f[1600] (Keccak-256 / SHAKE256) + Unified Hash Dispatch
 */
#include "hash_backend.h"
#include <string.h>

extern void bgs_sha256_init_midstate(uint32_t mid[8], const uint8_t pk_seed[BGS_N]);
extern void bgs_sha256_mid_hash(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs,
                                const uint8_t *in1, size_t len1, const uint8_t *in2, size_t len2);
extern void bgs_sha256_enc_block_impl(BgsHashCtx *ctx, uint8_t out[BGS_N],
                                      const uint8_t h_msg[32], uint32_t ctr, uint32_t blk_idx);
extern void bgs_sha256_prf_x4_impl(BgsHashCtx *ctx, uint8_t out[4][BGS_N],
                                   const uint8_t sk_seed[BGS_N], const BgsAdrs adrs[4]);
extern void bgs_sha256_th1_x2_impl(BgsHashCtx *ctx, uint8_t out[2][BGS_N],
                                   const BgsAdrs adrs[2], const uint8_t in[2][BGS_N]);
extern void bgs_sha256_th1_x4_impl(BgsHashCtx *ctx, uint8_t out[4][BGS_N],
                                   const BgsAdrs adrs[4], const uint8_t in[4][BGS_N]);
extern void bgs_sha256_th2_x2_impl(BgsHashCtx *ctx, uint8_t out[2][BGS_N], const BgsAdrs adrs[2],
                                   const uint8_t left[2][BGS_N], const uint8_t right[2][BGS_N]);
extern void bgs_sha256_th2_x4_impl(BgsHashCtx *ctx, uint8_t out[4][BGS_N], const BgsAdrs adrs[4],
                                   const uint8_t left[4][BGS_N], const uint8_t right[4][BGS_N]);
extern void bgs_sha256_th1_chain_x2_impl(BgsHashCtx *ctx, uint8_t node[2][BGS_N],
                                         const BgsAdrs adrs_base[2],
                                         const uint32_t start_step[2], int steps);
extern void bgs_sha256_th1_chain_x4_impl(BgsHashCtx *ctx, uint8_t node[4][BGS_N],
                                         const BgsAdrs adrs_base[4],
                                         const uint32_t start_step[4], int steps);
extern void bgs_sha256_enc_block0_x4_impl(BgsHashCtx *ctx, uint8_t out[4][BGS_N], uint32_t v32[4],
                                          const uint8_t h_msg[32], uint32_t ctr_base);
extern void bgs_sha256_enc_blocks_x4_impl(BgsHashCtx *ctx, uint8_t out[4][BGS_N],
                                          const uint8_t h_msg[32], uint32_t ctr, uint32_t blk_start);

static const uint64_t KECCAK_RC[24] = {
    0x0000000000000001ULL, 0x0000000000008082ULL, 0x800000000000808aULL, 0x8000000080008000ULL,
    0x000000000000808bULL, 0x0000000080000001ULL, 0x8000000080008081ULL, 0x8000000000008009ULL,
    0x000000000000008aULL, 0x0000000000000088ULL, 0x0000000080008009ULL, 0x000000008000000aULL,
    0x000000008000808bULL, 0x800000000000008bULL, 0x8000000000008089ULL, 0x8000000000008003ULL,
    0x8000000000008002ULL, 0x8000000000000080ULL, 0x000000000000800aULL, 0x800000008000000aULL,
    0x8000000080008081ULL, 0x8000000000008080ULL, 0x0000000080000001ULL, 0x8000000080008008ULL
};

static const unsigned KECCAK_RHO[24] = {
     1,  3,  6, 10, 15, 21, 28, 36, 45, 55,  2, 14,
    27, 41, 56,  8, 25, 43, 62, 18, 39, 61, 20, 44
};

static const unsigned KECCAK_PI[24] = {
    10,  7, 11, 17, 18,  3,  5, 16,  8, 21, 24,  4,
    15, 23, 19, 13, 12,  2, 20, 14, 22,  9,  6,  1
};

static inline uint64_t rotl64(uint64_t x, unsigned n) { return (x << n) | (x >> (64 - n)); }

static void keccak_f1600(uint64_t st[25]) {
    uint64_t bc[5];
    for (int r = 0; r < 24; r++) {
        for (int i = 0; i < 5; i++)
            bc[i] = st[i] ^ st[i + 5] ^ st[i + 10] ^ st[i + 15] ^ st[i + 20];
        for (int i = 0; i < 5; i++) {
            uint64_t t = bc[(i + 4) % 5] ^ rotl64(bc[(i + 1) % 5], 1);
            for (int j = 0; j < 25; j += 5) st[j + i] ^= t;
        }
        uint64_t t = st[1];
        for (int i = 0; i < 24; i++) {
            unsigned j = KECCAK_PI[i];
            bc[0] = st[j];
            st[j] = rotl64(t, KECCAK_RHO[i]);
            t = bc[0];
        }
        for (int j = 0; j < 25; j += 5) {
            for (int i = 0; i < 5; i++) bc[i] = st[j + i];
            for (int i = 0; i < 5; i++) st[j + i] ^= (~bc[(i + 1) % 5]) & bc[(i + 2) % 5];
        }
        st[0] ^= KECCAK_RC[r];
    }
}

static void keccak_sponge(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen,
                          uint8_t domain_pad, uint64_t *perm_cnt) {
    const size_t rate = 136;
    uint64_t st[25];
    memset(st, 0, sizeof(st));
    size_t pos = 0;
    while (inlen > 0) {
        size_t take = rate - pos;
        if (take > inlen) take = inlen;
        for (size_t i = 0; i < take; i++) {
            size_t idx = pos + i;
            st[idx >> 3] ^= (uint64_t)in[i] << ((idx & 7) << 3);
        }
        pos += take;
        in += take;
        inlen -= take;
        if (pos == rate) {
            keccak_f1600(st);
            if (perm_cnt) (*perm_cnt)++;
            pos = 0;
        }
    }
    st[pos >> 3] ^= (uint64_t)domain_pad << ((pos & 7) << 3);
    st[(rate - 1) >> 3] ^= 0x80ULL << (((rate - 1) & 7) << 3);
    keccak_f1600(st);
    if (perm_cnt) (*perm_cnt)++;

    size_t out_pos = 0;
    while (outlen > 0) {
        size_t take = (outlen < rate) ? outlen : rate;
        for (size_t i = 0; i < take; i++) {
            out[out_pos + i] = (uint8_t)(st[i >> 3] >> ((i & 7) << 3));
        }
        out_pos += take;
        outlen -= take;
        if (outlen > 0) {
            keccak_f1600(st);
            if (perm_cnt) (*perm_cnt)++;
        }
    }
}

void bgs_keccak256_raw(uint8_t out[32], const uint8_t *msg, size_t len, uint64_t *perm_cnt) {
    keccak_sponge(out, 32, msg, len, 0x01u, perm_cnt);
}

void bgs_shake256_raw(uint8_t *out, size_t outlen, const uint8_t *msg, size_t len, uint64_t *perm_cnt) {
    keccak_sponge(out, outlen, msg, len, 0x1fu, perm_cnt);
}

static void keccak_tweak_hash(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs,
                              const uint8_t *in1, size_t len1, const uint8_t *in2, size_t len2) {
    uint8_t buf[1024];
    size_t tot = BGS_N + 22 + len1 + len2;
    if (tot <= sizeof(buf)) {
        memcpy(buf, ctx->pk_seed, BGS_N);
        memcpy(buf + BGS_N, adrs->b, 22);
        if (len1) memcpy(buf + BGS_N + 22, in1, len1);
        if (len2) memcpy(buf + BGS_N + 22 + len1, in2, len2);
        keccak_sponge(out, BGS_N, buf, tot, 0x01u, &ctx->ops_count);
    } else {
        uint64_t st[25];
        memset(st, 0, sizeof(st));
        const uint8_t *segs[4] = { ctx->pk_seed, adrs->b, in1, in2 };
        const size_t lens[4]   = { BGS_N, 22, len1, len2 };
        size_t pos = 0;
        for (int s = 0; s < 4; s++) {
            const uint8_t *p = segs[s];
            size_t rem = lens[s];
            while (rem > 0) {
                size_t take = 136 - pos;
                if (take > rem) take = rem;
                for (size_t i = 0; i < take; i++) {
                    size_t idx = pos + i;
                    st[idx >> 3] ^= (uint64_t)p[i] << ((idx & 7) << 3);
                }
                pos += take; p += take; rem -= take;
                if (pos == 136) { keccak_f1600(st); ctx->ops_count++; pos = 0; }
            }
        }
        st[pos >> 3] ^= 0x01ULL << ((pos & 7) << 3);
        st[135 >> 3] ^= 0x80ULL << ((135 & 7) << 3);
        keccak_f1600(st);
        ctx->ops_count++;
        for (size_t i = 0; i < BGS_N; i++) out[i] = (uint8_t)(st[i >> 3] >> ((i & 7) << 3));
    }
}

void bgs_hash_init(BgsHashCtx *ctx, BgsHashKind kind, const uint8_t pk_seed[BGS_N]) {
    memset(ctx, 0, sizeof(*ctx));
    ctx->kind = kind;
    memcpy(ctx->pk_seed, pk_seed, BGS_N);
    if (kind == BGS_HASH_SHA256) bgs_sha256_init_midstate(ctx->sha256_mid, pk_seed);
}

void bgs_prf(BgsHashCtx *ctx, uint8_t out[BGS_N], const uint8_t sk_seed[BGS_N], const BgsAdrs *adrs) {
    if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_mid_hash(ctx, out, adrs, sk_seed, BGS_N, NULL, 0);
    else keccak_tweak_hash(ctx, out, adrs, sk_seed, BGS_N, NULL, 0);
}

void bgs_th1(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs, const uint8_t in[BGS_N]) {
    if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_mid_hash(ctx, out, adrs, in, BGS_N, NULL, 0);
    else keccak_tweak_hash(ctx, out, adrs, in, BGS_N, NULL, 0);
}

void bgs_th2(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs,
             const uint8_t left[BGS_N], const uint8_t right[BGS_N]) {
    if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_mid_hash(ctx, out, adrs, left, BGS_N, right, BGS_N);
    else keccak_tweak_hash(ctx, out, adrs, left, BGS_N, right, BGS_N);
}

void bgs_th_multi(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs,
                  const uint8_t *in_nodes, size_t num_nodes) {
    if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_mid_hash(ctx, out, adrs, in_nodes, num_nodes * BGS_N, NULL, 0);
    else keccak_tweak_hash(ctx, out, adrs, in_nodes, num_nodes * BGS_N, NULL, 0);
}

void bgs_th1c(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs,
              const uint8_t msg_digest[BGS_N], uint32_t ctr) {
    uint8_t cbuf[4];
    store_be32(cbuf, ctr);
    if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_mid_hash(ctx, out, adrs, msg_digest, BGS_N, cbuf, 4);
    else keccak_tweak_hash(ctx, out, adrs, msg_digest, BGS_N, cbuf, 4);
}

void bgs_prf_msg(BgsHashCtx *ctx, uint8_t R_out[BGS_N], const uint8_t sk_prf[BGS_N],
                 const uint8_t opt_rand[BGS_N], const uint8_t *msg, size_t msg_len) {
    uint8_t tmp[32], buf[256];
    size_t pre = 1 + 2 * BGS_N;
    if (msg_len <= sizeof(buf) - pre) {
        buf[0] = 0x01u;
        memcpy(buf + 1, sk_prf, BGS_N);
        memcpy(buf + 1 + BGS_N, opt_rand, BGS_N);
        if (msg_len) memcpy(buf + pre, msg, msg_len);
        if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_raw(tmp, buf, pre + msg_len, &ctx->ops_count);
        else bgs_keccak256_raw(tmp, buf, pre + msg_len, &ctx->ops_count);
    } else {
        uint8_t mh[32];
        if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_raw(mh, msg, msg_len, &ctx->ops_count);
        else bgs_keccak256_raw(mh, msg, msg_len, &ctx->ops_count);
        buf[0] = 0x02u;
        memcpy(buf + 1, sk_prf, BGS_N);
        memcpy(buf + 1 + BGS_N, opt_rand, BGS_N);
        memcpy(buf + pre, mh, 32);
        if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_raw(tmp, buf, pre + 32, &ctx->ops_count);
        else bgs_keccak256_raw(tmp, buf, pre + 32, &ctx->ops_count);
    }
    memcpy(R_out, tmp, BGS_N);
}

void bgs_h_msg(BgsHashCtx *ctx, uint8_t digest_out[32], const uint8_t R[BGS_N],
               const uint8_t pk_root[BGS_N], const uint8_t *msg, size_t msg_len) {
    uint8_t buf[256];
    size_t pre = 1 + 3 * BGS_N;
    if (msg_len <= sizeof(buf) - pre) {
        buf[0] = 0x03u;
        memcpy(buf + 1, R, BGS_N);
        memcpy(buf + 1 + BGS_N, ctx->pk_seed, BGS_N);
        memcpy(buf + 1 + 2 * BGS_N, pk_root, BGS_N);
        if (msg_len) memcpy(buf + pre, msg, msg_len);
        if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_raw(digest_out, buf, pre + msg_len, &ctx->ops_count);
        else bgs_keccak256_raw(digest_out, buf, pre + msg_len, &ctx->ops_count);
    } else {
        uint8_t mh[32];
        if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_raw(mh, msg, msg_len, &ctx->ops_count);
        else bgs_keccak256_raw(mh, msg, msg_len, &ctx->ops_count);
        buf[0] = 0x04u;
        memcpy(buf + 1, R, BGS_N);
        memcpy(buf + 1 + BGS_N, ctx->pk_seed, BGS_N);
        memcpy(buf + 1 + 2 * BGS_N, pk_root, BGS_N);
        memcpy(buf + pre, mh, 32);
        if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_raw(digest_out, buf, pre + 32, &ctx->ops_count);
        else bgs_keccak256_raw(digest_out, buf, pre + 32, &ctx->ops_count);
    }
}

void bgs_enc_block(BgsHashCtx *ctx, uint8_t out[BGS_N], const uint8_t h_msg[32],
                   uint32_t ctr, uint32_t blk_idx) {
    if (ctx->kind == BGS_HASH_SHA256) bgs_sha256_enc_block_impl(ctx, out, h_msg, ctr, blk_idx);
    else {
        uint8_t buf[40];
        memcpy(buf, h_msg, 32);
        store_be32(buf + 32, ctr);
        store_be32(buf + 36, blk_idx);
        keccak_sponge(out, BGS_N, buf, 40, 0x01u, &ctx->ops_count);
    }
}

void bgs_prf_x4(BgsHashCtx *ctx, uint8_t out[4][BGS_N], const uint8_t sk_seed[BGS_N],
                const BgsAdrs adrs[4]) {
    if (ctx->kind == BGS_HASH_SHA256) {
        bgs_sha256_prf_x4_impl(ctx, out, sk_seed, adrs);
    } else {
        for (int k = 0; k < 4; k++) keccak_tweak_hash(ctx, out[k], &adrs[k], sk_seed, BGS_N, NULL, 0);
    }
}

void bgs_th1_x2(BgsHashCtx *ctx, uint8_t out[2][BGS_N], const BgsAdrs adrs[2],
                const uint8_t in[2][BGS_N]) {
    if (ctx->kind == BGS_HASH_SHA256) {
        bgs_sha256_th1_x2_impl(ctx, out, adrs, in);
    } else {
        for (int k = 0; k < 2; k++) keccak_tweak_hash(ctx, out[k], &adrs[k], in[k], BGS_N, NULL, 0);
    }
}

void bgs_th1_x4(BgsHashCtx *ctx, uint8_t out[4][BGS_N], const BgsAdrs adrs[4],
                const uint8_t in[4][BGS_N]) {
    if (ctx->kind == BGS_HASH_SHA256) {
        bgs_sha256_th1_x4_impl(ctx, out, adrs, in);
    } else {
        for (int k = 0; k < 4; k++) keccak_tweak_hash(ctx, out[k], &adrs[k], in[k], BGS_N, NULL, 0);
    }
}

void bgs_th2_x2(BgsHashCtx *ctx, uint8_t out[2][BGS_N], const BgsAdrs adrs[2],
                const uint8_t left[2][BGS_N], const uint8_t right[2][BGS_N]) {
    if (ctx->kind == BGS_HASH_SHA256) {
        bgs_sha256_th2_x2_impl(ctx, out, adrs, left, right);
    } else {
        for (int k = 0; k < 2; k++) keccak_tweak_hash(ctx, out[k], &adrs[k], left[k], BGS_N, right[k], BGS_N);
    }
}

void bgs_th2_x4(BgsHashCtx *ctx, uint8_t out[4][BGS_N], const BgsAdrs adrs[4],
                const uint8_t left[4][BGS_N], const uint8_t right[4][BGS_N]) {
    if (ctx->kind == BGS_HASH_SHA256) {
        bgs_sha256_th2_x4_impl(ctx, out, adrs, left, right);
    } else {
        for (int k = 0; k < 4; k++) keccak_tweak_hash(ctx, out[k], &adrs[k], left[k], BGS_N, right[k], BGS_N);
    }
}

void bgs_th1_chain_x2(BgsHashCtx *ctx, uint8_t node[2][BGS_N], const BgsAdrs adrs_base[2],
                      const uint32_t start_step[2], int steps) {
    if (steps <= 0) return;
    if (ctx->kind == BGS_HASH_SHA256) {
        bgs_sha256_th1_chain_x2_impl(ctx, node, adrs_base, start_step, steps);
    } else {
        for (int k = 0; k < 2; k++) {
            BgsAdrs a = adrs_base[k];
            for (int s = 0; s < steps; s++) {
                adrs_set_hash(&a, start_step[k] + (uint32_t)s);
                keccak_tweak_hash(ctx, node[k], &a, node[k], BGS_N, NULL, 0);
            }
        }
    }
}

void bgs_th1_chain_x4(BgsHashCtx *ctx, uint8_t node[4][BGS_N], const BgsAdrs adrs_base[4],
                      const uint32_t start_step[4], int steps) {
    if (steps <= 0) return;
    if (ctx->kind == BGS_HASH_SHA256) {
        bgs_sha256_th1_chain_x4_impl(ctx, node, adrs_base, start_step, steps);
    } else {
        for (int k = 0; k < 4; k++) {
            BgsAdrs a = adrs_base[k];
            for (int s = 0; s < steps; s++) {
                adrs_set_hash(&a, start_step[k] + (uint32_t)s);
                keccak_tweak_hash(ctx, node[k], &a, node[k], BGS_N, NULL, 0);
            }
        }
    }
}

void bgs_enc_block0_x4(BgsHashCtx *ctx, uint8_t out[4][BGS_N], uint32_t v32[4],
                       const uint8_t h_msg[32], uint32_t ctr_base) {
    if (ctx->kind == BGS_HASH_SHA256) {
        bgs_sha256_enc_block0_x4_impl(ctx, out, v32, h_msg, ctr_base);
    } else {
        for (int k = 0; k < 4; k++) {
            bgs_enc_block(ctx, out[k], h_msg, ctr_base + (uint32_t)k, 0u);
            v32[k] = load_be32(out[k]);
        }
    }
}

void bgs_enc_blocks_x4(BgsHashCtx *ctx, uint8_t out[4][BGS_N],
                       const uint8_t h_msg[32], uint32_t ctr, uint32_t blk_start) {
    if (ctx->kind == BGS_HASH_SHA256) {
        bgs_sha256_enc_blocks_x4_impl(ctx, out, h_msg, ctr, blk_start);
    } else {
        for (int k = 0; k < 4; k++) {
            bgs_enc_block(ctx, out[k], h_msg, ctr, blk_start + (uint32_t)k);
        }
    }
}
