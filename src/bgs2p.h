/*
 * Meridian Track #1 — Complete C99 Reference Implementation
 * Unified BGS-2P (Product-Guarded Top Trees) + BGS-1 (Rational Tilted Antichains)
 *         + BGS-5 (Pairwise Cross-Layer Coupling) + WOTS+C Hypertree
 */
#ifndef BGS2P_H
#define BGS2P_H

#include "hash_backend.h"
#include "code_dp.h"
#include <stddef.h>
#include <stdint.h>

#define BGS_MAX_K     8
#define BGS_MAX_R     32
#define BGS_MAX_L     8
#define BGS_MAX_TOP   8
#define BGS_MAX_D     24

typedef struct {
    const char *name;
    int h;
    int d;
    int w;
    int swn;
    int K;
    int L;
    int r;
    int b;
    int u;
    int c[BGS_MAX_L + 1];
    int E;
    int cb[BGS_MAX_TOP];
    int Eb;
    int cu[BGS_MAX_TOP];
    int Eu;
    /* Inner-layer weights only. Bucket and initial-owner guards are uniform. */
    uint64_t weights[BGS_MAX_L + 1];
    /* Odd r uses a singleton layer 0, then pairs (1,2), (3,4), ... */
    int use_pairs;
    uint64_t delta;
} BgsParams;

typedef struct {
    BgsParams p;
    BgsHashKind hash_kind;
    CodeDP dp_single;
    CodeDP dp_pair;
    CodeDP dp_b;
    CodeDP dp_u;
    BigUInt W_total;
    int e_bits;
    int blocks;
    int wots_l;
    size_t fts_sig_bytes;
    size_t ht_sig_bytes;
    size_t total_sig_bytes;
} BgsScheme;

typedef struct {
    uint8_t pk_seed[BGS_N];
    uint8_t pk_root[BGS_N];
} BgsPublicKey;

typedef struct {
    uint8_t sk_seed[BGS_N];
    uint8_t sk_prf[BGS_N];
    uint8_t pk_seed[BGS_N];
    uint8_t pk_root[BGS_N];
} BgsSecretKey;

typedef struct {
    uint64_t kg_ops;
    uint64_t fts_enc_ops;
    uint64_t fts_graph_ops;
    uint64_t ht_sign_ops;
    uint64_t total_sign_ops;
    /* Includes H_msg, FTS and hypertree. SHA-256 additionally performs one
       PK.seed midstate compression when initializing this verification call. */
    uint64_t verify_ops;
    uint64_t fts_verify_ops;
    uint64_t ht_verify_ops;
    uint32_t fts_ctr_used;
} BgsMetrics;

/* Optional signer cache of deterministic public hypertree nodes. Tree reuse
   preserves the signature bytes produced by bgs_sign for the same inputs. */
typedef enum {
    BGS_CACHE_NONE     = 0,  /* No caching (identical to bgs_sign) */
    BGS_CACHE_TOP_ONLY = 1,  /* Eagerly cache top hypertree layer (d-1): ~32 KiB at hp=10 */
    BGS_CACHE_TOP_MID  = 2,  /* Eagerly cache layers d-1 and d-2: ~32.02 MiB at hp=10 */
    BGS_CACHE_LAZY_MID = 3   /* Eager layer d-1 + populate layer d-2 trees lazily on first hit */
} BgsCacheMode;

typedef struct {
    BgsCacheMode mode;
    BgsHashKind hash_kind;
    int h;
    int d;
    int w;
    int swn;
    int hp;
    size_t nodes_per_tree;      /* (1 << (hp + 1)) - 1 */
    size_t mid_tree_count;      /* (d >= 2 && mid enabled) ? (1 << hp) : 0 */
    size_t mid_populated;       /* count of populated layer-(d-2) trees */
    uint8_t pk_seed[BGS_N];
    uint8_t pk_root[BGS_N];
    uint8_t *top_tree;          /* nodes_per_tree * BGS_N bytes (1-based heap at slot idx-1) */
    uint8_t **mid_trees;        /* array of mid_tree_count pointers (each nodes_per_tree * BGS_N) */
} BgsSignerCache;

void bgs_set_num_threads(int nthreads);
int  bgs_get_num_threads(void);

/* Returns 0 for representable parameters, -1 with a zeroed scheme on error.
   Keep an initialized scheme immutable. The legacy initializer discards status. */
int bgs_scheme_init_checked(BgsScheme *sc, const BgsParams *params, BgsHashKind hash_kind);
void bgs_scheme_init(BgsScheme *sc, const BgsParams *params, BgsHashKind hash_kind);
/* seed48 supplies SK.seed || SK.prf || PK.seed, 16 bytes each.
   The checked entry point returns 0 on success and -1 on failure. Both
   entry points clear supplied key and metrics outputs on failure. */
int  bgs_keygen_checked(const BgsScheme *sc, BgsPublicKey *pk, BgsSecretKey *sk,
                        const uint8_t seed48[48], BgsMetrics *metrics_out);
void bgs_keygen(const BgsScheme *sc, BgsPublicKey *pk, BgsSecretKey *sk,
                const uint8_t seed48[48], BgsMetrics *metrics_out);
/* For d > 0, the caller supplies BGS_N bytes in opt_rand on every call.
   For randomized signing, draw them uniformly and independently on each
   call. Reusing the same opt_rand, key and message gives the same R
   and signature. This API performs no randomness generation or reuse check.
   The wire prefix is R (16 bytes) followed by the big-endian FTS counter.

   For d == 0, the standalone FTS fixture uses address 0 and R = 0, ignores
   opt_rand, and emits the FTS counter and openings only.

   All three signing entry points copy the signature to sig_out only on
   success. On error, sig_out retains its previous contents and any supplied
   length and metrics are zero. Use separate storage for these outputs. */
int bgs_sign(const BgsScheme *sc, const BgsSecretKey *sk,
             const uint8_t *msg, size_t msg_len, const uint8_t opt_rand[BGS_N],
             uint8_t *sig_out, size_t *sig_len_out, BgsMetrics *metrics_out);
/* Capacity-checked signing. Pass NULL for cache to use the uncached signer.
   A short buffer is untouched. Use the signature only after a zero return. */
int bgs_sign_into(const BgsScheme *sc, const BgsSecretKey *sk, BgsSignerCache *cache,
                  const uint8_t *msg, size_t msg_len, const uint8_t opt_rand[BGS_N],
                  uint8_t *sig_out, size_t sig_capacity, size_t *sig_len_out, BgsMetrics *metrics_out);
int bgs_verify(const BgsScheme *sc, const BgsPublicKey *pk,
               const uint8_t *msg, size_t msg_len,
               const uint8_t *sig, size_t sig_len, BgsMetrics *metrics_out);

/* Pass fresh or freed storage to init. On failure cache_out is empty and
   safe to free. A live cache owns its allocations: never copy it, modify
   its members or persist its pointers. Wait for all users before freeing
   or reinitializing it. Freeing an empty cache is safe.

   The binding covers PK.seed, PK.root, hash backend and hypertree h,d,w,swn.
   FTS parameters can differ when those fields match. Layer d-2 is cached
   when d >= 2 and h/d <= 11 (eager) or <= 14 (lazy); otherwise only the
   top tree is retained. Cache initialization supports h/d through 16.
   The standalone FTS mode allocates no nodes.

   Every mode supports concurrent signing and size queries, even in
   builds that perform each signature on a single caller thread.
   Simultaneous lazy misses may compute temporary duplicate trees;
   only successful signatures can publish a tree, and only one copy is
   retained per slot. A signed path is checked against the cached leaf
   and root, and the final root against the key. On allocation failure
   lazy signing can fall back to the ordinary tree builder. Direct
   inspection of cache members requires quiescence. */
int    bgs_cache_init(const BgsScheme *sc, const BgsSecretKey *sk, BgsCacheMode mode,
                      BgsSignerCache *cache_out, BgsMetrics *metrics_out);
/* Generate the same key pair and retain its public cache in one pass.
   kg_ops counts the key and cache setup together. For an active cache,
   each retained tree costs bgs_expected_kg_ops(sc) at setup. The fused
   call saves exactly one top-tree build compared with separate keygen
   and cache initialization. NONE and standalone FTS cost ordinary keygen.
   On error, supplied keys, cache and metrics are cleared. */
int bgs_keygen_cached(const BgsScheme *sc, BgsPublicKey *pk, BgsSecretKey *sk,
                      const uint8_t seed48[48], BgsCacheMode mode,
                      BgsSignerCache *cache_out, BgsMetrics *metrics_out);
void   bgs_cache_free(BgsSignerCache *cache);
/* Node payload only, retained for compatibility. The storage query adds
   the allocated middle-tree pointer table. Both count retained heap
   bytes, excluding the caller-owned object, transient work and allocator
   overhead. Concurrent queries can briefly lag a successful publication. */
size_t bgs_cache_bytes_allocated(const BgsSignerCache *cache);
size_t bgs_cache_storage_bytes(const BgsSignerCache *cache);
int    bgs_sign_cached(const BgsScheme *sc, const BgsSecretKey *sk,
                       BgsSignerCache *cache,
                       const uint8_t *msg, size_t msg_len, const uint8_t opt_rand[BGS_N],
                       uint8_t *sig_out, size_t *sig_len_out, BgsMetrics *metrics_out);

uint64_t bgs_expected_fts_graph_ops(const BgsScheme *sc);
uint64_t bgs_expected_fts_verify_ops(const BgsScheme *sc);
uint64_t bgs_expected_kg_ops(const BgsScheme *sc);
uint64_t bgs_expected_ht_verify_ops(const BgsScheme *sc);

#endif /* BGS2P_H */
