/*
 * Meridian Track #1 — Clean C99 Tweakable Hash Backend (SHA-256 & Keccak-256/SHAKE256)
 *
 * Implements FIPS 205-style compressed 22-byte ADRS addressing with PK.seed midstate
 * caching so that every TH1 / TH2 / PRF call executes literally ONE SHA-256 compression
 * (or ONE Keccak-f[1600] permutation), matching SPHINCS-Parameters/model/model.py
 * compression counts exactly.
 *
 * Includes 2-lane and 4-lane batched primitives (bgs_*_x2 / bgs_*_x4) for ARMv8 SHA-2
 * instruction-level parallelism with exact bit-for-bit parity and compression counting.
 */
#ifndef BGS2P_HASH_BACKEND_H
#define BGS2P_HASH_BACKEND_H

#include <stddef.h>
#include <stdint.h>

#define BGS_N 16  /* 128-bit security parameter (n = 16 bytes) */

typedef enum {
    BGS_HASH_SHA256    = 0,  /* Bitcoin: FIPS 180-4 SHA-256 (cached PK.seed block) */
    BGS_HASH_KECCAK256 = 1   /* Ethereum / NIST: Keccak-f[1600] sponge (rate 136 B) */
} BgsHashKind;

/* Domain-separation ADRS types (22-byte compressed ADRS, FIPS 205 layout) */
enum {
    ADRS_WOTS_HASH   = 0,  /* WOTS+C chain step (TH1) */
    ADRS_WOTS_PK     = 1,  /* WOTS+C public key compression (TH_l) */
    ADRS_TREE        = 2,  /* Hypertree Merkle internal node (TH2) */
    ADRS_WOTS_PRF    = 5,  /* WOTS+C secret key generation (PRF) */
    ADRS_WOTS_CTR    = 7,  /* WOTS+C counter digest (TH1C) */
    ADRS_BGS_PRF     = 8,  /* BGS leaf source generation (PRF) */
    ADRS_BGS_CHAIN   = 9,  /* BGS leaf/edge guard chain step (TH1) */
    ADRS_BGS_LEAF    = 10, /* BGS leaf binding hash (TH1 / TH2) */
    ADRS_BGS_NODE    = 11, /* BGS owner/u/b tree internal node (TH2) */
    ADRS_BGS_ROOTS   = 12  /* BGS K-instance root compression (TH_K) */
};

/* 22-byte compressed address matching FIPS 205 ADRS_c */
typedef struct {
    uint8_t b[22];
} BgsAdrs;

static inline void adrs_zero(BgsAdrs *a) {
    for (int i = 0; i < 22; i++) a->b[i] = 0;
}

static inline void store_be32(uint8_t *dst, uint32_t v) {
    dst[0] = (uint8_t)(v >> 24);
    dst[1] = (uint8_t)(v >> 16);
    dst[2] = (uint8_t)(v >> 8);
    dst[3] = (uint8_t)(v);
}

static inline void store_be64(uint8_t *dst, uint64_t v) {
    store_be32(dst, (uint32_t)(v >> 32));
    store_be32(dst + 4, (uint32_t)v);
}

static inline uint32_t load_be32(const uint8_t *src) {
    return ((uint32_t)src[0] << 24) | ((uint32_t)src[1] << 16) |
           ((uint32_t)src[2] << 8)  | ((uint32_t)src[3]);
}

static inline void adrs_set_layer(BgsAdrs *a, uint8_t layer) { a->b[0] = layer; }
static inline void adrs_set_tree(BgsAdrs *a, uint64_t tree)  { store_be64(a->b + 1, tree); }
static inline void adrs_set_type(BgsAdrs *a, uint8_t type)   { a->b[9] = type; }
static inline void adrs_set_kp(BgsAdrs *a, uint32_t kp)      { store_be32(a->b + 10, kp); }
static inline void adrs_set_chain(BgsAdrs *a, uint32_t ch)   { store_be32(a->b + 14, ch); }
static inline void adrs_set_hash(BgsAdrs *a, uint32_t h)     { store_be32(a->b + 18, h); }

typedef struct {
    BgsHashKind kind;
    uint8_t pk_seed[BGS_N];
    uint32_t sha256_mid[8];
    uint64_t ops_count;
} BgsHashCtx;

int  bgs_sha256_has_hw(void);
void bgs_sha256_raw(uint8_t out[32], const uint8_t *msg, size_t len, uint64_t *comp_cnt);
void bgs_keccak256_raw(uint8_t out[32], const uint8_t *msg, size_t len, uint64_t *perm_cnt);
void bgs_shake256_raw(uint8_t *out, size_t outlen, const uint8_t *msg, size_t len, uint64_t *perm_cnt);

void bgs_hash_init(BgsHashCtx *ctx, BgsHashKind kind, const uint8_t pk_seed[BGS_N]);
static inline void bgs_hash_reset_ops(BgsHashCtx *ctx) { ctx->ops_count = 0; }

void bgs_prf(BgsHashCtx *ctx, uint8_t out[BGS_N], const uint8_t sk_seed[BGS_N], const BgsAdrs *adrs);
void bgs_th1(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs, const uint8_t in[BGS_N]);
void bgs_th2(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs,
             const uint8_t left[BGS_N], const uint8_t right[BGS_N]);
void bgs_th_multi(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs,
                  const uint8_t *in_nodes, size_t num_nodes);
void bgs_th1c(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs,
              const uint8_t msg_digest[BGS_N], uint32_t ctr);
void bgs_prf_msg(BgsHashCtx *ctx, uint8_t R_out[BGS_N], const uint8_t sk_prf[BGS_N],
                 const uint8_t opt_rand[BGS_N], const uint8_t *msg, size_t msg_len);
void bgs_h_msg(BgsHashCtx *ctx, uint8_t digest_out[32], const uint8_t R[BGS_N],
               const uint8_t pk_root[BGS_N], const uint8_t *msg, size_t msg_len);
/* Encoder blocks are the first BGS_N bytes of the chosen hash of
   h_msg[32] || BE32(ctr) || BE32(blk_idx). PK.seed enters via h_msg. */
void bgs_enc_block(BgsHashCtx *ctx, uint8_t out[BGS_N], const uint8_t h_msg[32],
                   uint32_t ctr, uint32_t blk_idx);

/* 2-lane and 4-lane batched primitives (exact bit-for-bit equivalence to single-lane) */
void bgs_prf_x4(BgsHashCtx *ctx, uint8_t out[4][BGS_N], const uint8_t sk_seed[BGS_N],
                const BgsAdrs adrs[4]);
void bgs_th1_x2(BgsHashCtx *ctx, uint8_t out[2][BGS_N], const BgsAdrs adrs[2],
                const uint8_t in[2][BGS_N]);
void bgs_th1_x4(BgsHashCtx *ctx, uint8_t out[4][BGS_N], const BgsAdrs adrs[4],
                const uint8_t in[4][BGS_N]);
void bgs_th2_x2(BgsHashCtx *ctx, uint8_t out[2][BGS_N], const BgsAdrs adrs[2],
                const uint8_t left[2][BGS_N], const uint8_t right[2][BGS_N]);
void bgs_th2_x4(BgsHashCtx *ctx, uint8_t out[4][BGS_N], const BgsAdrs adrs[4],
                const uint8_t left[4][BGS_N], const uint8_t right[4][BGS_N]);
void bgs_th1_chain_x2(BgsHashCtx *ctx, uint8_t node[2][BGS_N], const BgsAdrs adrs_base[2],
                      const uint32_t start_step[2], int steps);
void bgs_th1_chain_x4(BgsHashCtx *ctx, uint8_t node[4][BGS_N], const BgsAdrs adrs_base[4],
                      const uint32_t start_step[4], int steps);
void bgs_enc_block0_x4(BgsHashCtx *ctx, uint8_t out[4][BGS_N], uint32_t v32[4],
                       const uint8_t h_msg[32], uint32_t ctr_base);
void bgs_enc_blocks_x4(BgsHashCtx *ctx, uint8_t out[4][BGS_N],
                       const uint8_t h_msg[32], uint32_t ctr, uint32_t blk_start);

#endif /* BGS2P_HASH_BACKEND_H */
