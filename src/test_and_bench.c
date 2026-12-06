/*
 * Meridian Track #1 — Complete Verification, Tamper-Rejection, Exact Compression Audit,
 * Optional Signer Cache Parity, Deterministic KAT & Wall-Clock Benchmark Suite (SHA-256 & Keccak-256)
 */
#define _POSIX_C_SOURCE 200809L
#include "bgs2p.h"
#include "framing_kats.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "test_check.h"
#include <time.h>
#ifdef BGS_ENABLE_PTHREADS
#include <pthread.h>
#endif

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

static void hex_to_bytes(uint8_t *out, const char *hex, size_t nbytes) {
    for (size_t i = 0; i < nbytes; i++) {
        unsigned v = 0;
        sscanf(hex + 2 * i, "%02x", &v);
        out[i] = (uint8_t)v;
    }
}

static void print_hex(const uint8_t *buf, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%02x", buf[i]);
}

/* -------------------------------------------------------------------------
 * 1. Cryptographic Primitive KATs (FIPS 180-4 SHA-256 & Ethereum Keccak-256)
 * ------------------------------------------------------------------------- */
static void test_hash_kats(void) {
    uint8_t out[32], exp[32];
    uint64_t ops = 0;

    bgs_sha256_raw(out, (const uint8_t *)"", 0, &ops);
    hex_to_bytes(exp, "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855", 32);
    CHECK(memcmp(out, exp, 32) == 0 && ops == 1);

    ops = 0;
    bgs_sha256_raw(out, (const uint8_t *)"abc", 3, &ops);
    hex_to_bytes(exp, "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad", 32);
    CHECK(memcmp(out, exp, 32) == 0 && ops == 1);

    ops = 0;
    bgs_keccak256_raw(out, (const uint8_t *)"", 0, &ops);
    hex_to_bytes(exp, "c5d2460186f7233c927e7db2dcc703c0e500b653ca82273b7bfad8045d85a470", 32);
    CHECK(memcmp(out, exp, 32) == 0 && ops == 1);

    ops = 0;
    bgs_keccak256_raw(out, (const uint8_t *)"abc", 3, &ops);
    hex_to_bytes(exp, "4e03657aea45a94fc7d47ba826c8d667c0d1e6e33a64a036ec44f58fa12d6c45", 32);
    CHECK(memcmp(out, exp, 32) == 0 && ops == 1);

    ops = 0;
    bgs_shake256_raw(out, 32, (const uint8_t *)"abc", 3, &ops);
    hex_to_bytes(exp, "483366601360a8771c6863080cc4114d8db44530f8f1e1ee4f94ea37e78b5739", 32);
    CHECK(memcmp(out, exp, 32) == 0 && ops == 1);

    printf("[PASS] Hash Backend KATs: FIPS 180-4 SHA-256, Ethereum Keccak-256, NIST SHAKE256\n");
}

/* -------------------------------------------------------------------------
 * 2. Exact Integer DP Bijection & Weighted Distribution Tests
 * ------------------------------------------------------------------------- */
static void test_code_dp(void) {
    CodeDP cd1, cd2;
    int c1[3] = {1, 1, 2};
    code_dp_init(&cd1, 3, c1, 2, NULL);
    CHECK(cd1.total_weight == 4);
    int c2[6] = {1, 1, 2, 1, 1, 2};
    code_dp_init(&cd2, 6, c2, 4, NULL);
    CHECK(cd2.total_weight == 36);
    for (uint64_t r = 0; r < cd2.total_weight; r++) {
        int w[6], s = 0;
        code_dp_unrank(&cd2, r, w);
        for (int j = 0; j < 6; j++) { CHECK(w[j] >= 0 && w[j] <= c2[j]); s += w[j]; }
        CHECK(s == 4);
    }

    CodeDP cdt;
    int ct[3] = {2, 2, 3};
    uint64_t wt[3] = {2, 3, 4};
    code_dp_init(&cdt, 3, ct, 3, wt);
    int hits[3][3][4] = {{{0}}};
    for (uint64_t r = 0; r < cdt.total_weight; r++) {
        int w[3];
        code_dp_unrank(&cdt, r, w);
        CHECK(w[0] + w[1] + w[2] == 3);
        hits[w[0]][w[1]][w[2]]++;
    }
    for (int a = 0; a <= 2; a++)
        for (int b = 0; b <= 2; b++)
            for (int c = 0; c <= 3; c++)
                if (a + b + c == 3) {
                    uint64_t exp_w = 1;
                    for (int i = 0; i < a; i++) exp_w *= 2;
                    for (int i = 0; i < b; i++) exp_w *= 3;
                    for (int i = 0; i < c; i++) exp_w *= 4;
                    CHECK((uint64_t)hits[a][b][c] == exp_w);
                }

    CodeDP cstar, c7b, c128s, cb4, cu5, cb4_16, cu6_10;
    int cs[8] = {5,5,6,6,6,7,7,9}; code_dp_init(&cstar, 8, cs, 17, NULL);
    CHECK(cstar.total_weight == 201655ULL);
    int c7[8] = {6,6,7,7,8,8,9,11}; code_dp_init(&c7b, 8, c7, 22, NULL);
    CHECK(c7b.total_weight == 797308ULL);
    int c1s[6] = {3,3,3,3,3,6}; uint64_t w1s[6] = {2,3,4,4,4,4};
    code_dp_init(&c128s, 6, c1s, 8, w1s);
    CHECK(c128s.total_weight == 17029888ULL);
    int cb[4] = {8,8,8,8}; code_dp_init(&cb4, 4, cb, 16, NULL);
    int cu[5] = {6,6,6,6,6}; code_dp_init(&cu5, 5, cu, 15, NULL);
    int cb16[4] = {16,16,16,16}; code_dp_init(&cb4_16, 4, cb16, 32, NULL);
    CHECK(cb4_16.total_weight == 3281ULL);
    int cu10[6] = {10,10,10,10,10,10}; code_dp_init(&cu6_10, 6, cu10, 30, NULL);
    CHECK(cu6_10.total_weight == 88913ULL);
    printf("[PASS] CodeDP Exact Bijection & Tilted Multiplicity (N_star=%llu, N_c7b=%llu, W_128s=%llu, Nb16=%llu, Nu10=%llu)\n",
           (unsigned long long)cstar.total_weight, (unsigned long long)c7b.total_weight,
           (unsigned long long)c128s.total_weight,
           (unsigned long long)cb4_16.total_weight, (unsigned long long)cu6_10.total_weight);
}

/* Fixed vector for checking the odd-r wire layout. */
static const BgsParams p_128f_b5 = {
    .name = "128f BGS-5 Compact FTS (1828 B)",
    .h = 66, .d = 0, .w = 16, .swn = 240,
    .K = 6, .L = 2, .r = 5, .b = 2, .u = 2,
    .c = {1,1,2}, .E = 2,
    .cb = {0}, .Eb = 0, .cu = {0}, .Eu = 0,
    .weights = {1,1,1}, .use_pairs = 1, .delta = (1ULL << 32)
};

static void test_128f_odd_pair_layout(const uint8_t *sig) {
    uint8_t openings[5 * BGS_N], expected[32], actual[32];
    size_t first_leaf = 4 + (size_t)(p_128f_b5.b + p_128f_b5.u) * BGS_N;
    for (size_t layer = 0; layer < 5; layer++) {
        memcpy(openings + layer * BGS_N, sig + first_leaf + layer * 3 * BGS_N, BGS_N);
    }
    bgs_sha256_raw(actual, openings, sizeof(openings), NULL);
    hex_to_bytes(expected, "45235dcd7e8767caf1b9eda3e6b8919bbb3d60695576c7cb36cbfaf5bafe55a7", 32);
    CHECK(memcmp(actual, expected, sizeof(actual)) == 0);
    puts("[PASS] 128f odd-r singleton-first layer openings");
}

static void test_uniform_top_guards(void) {
    const BgsParams p = {
        .w = 16, .swn = 240, .delta = (1ULL << 32),
        .K = 1, .L = 2, .r = 1, .b = 3, .u = 3,
        .c = {1,1,2}, .E = 2, .weights = {2,3,4},
        .cb = {1,1,2}, .Eb = 2, .cu = {1,1,2}, .Eu = 2
    };
    const int words[4][3] = {{0,0,2}, {0,1,1}, {1,0,1}, {1,1,0}};
    BgsScheme scheme;
    bgs_scheme_init(&scheme, &p, BGS_HASH_SHA256);
    CHECK(scheme.dp_single.total_weight == 42);
    CHECK(scheme.dp_b.total_weight == 4 && scheme.dp_u.total_weight == 4);
    for (size_t rank = 0; rank < 4; rank++) {
        int bucket[3], owner[3];
        code_dp_unrank(&scheme.dp_b, rank, bucket);
        code_dp_unrank(&scheme.dp_u, rank, owner);
        CHECK(memcmp(bucket, words[rank], sizeof(bucket)) == 0);
        CHECK(memcmp(owner, words[rank], sizeof(owner)) == 0);
    }
    puts("[PASS] Uniform bucket and initial-owner guards with tilted inner weights");
}

/* Small deterministic profile keeps the cache and public API checks cheap in scalar CI. */
static const BgsParams cache_test_profile = {
    .name = "Cache API regression", .h = 6, .d = 3, .w = 16, .swn = 240,
    .K = 1, .L = 2, .r = 2, .b = 1, .u = 1, .c = {1,1,2}, .E = 2,
    .weights = {1,1,1}, .delta = 1ULL << 32
};

static void expect_invalid_profile(BgsParams params) {
    BgsScheme sc;
    memset(&sc, 0x5a, sizeof(sc));
    CHECK(bgs_scheme_init_checked(&sc, &params, BGS_HASH_SHA256) == -1);
    const unsigned char *bytes = (const unsigned char *)&sc;
    for (size_t i = 0; i < sizeof(sc); ++i) CHECK(bytes[i] == 0);
}

static void test_checked_api(void) {
    BgsParams params = cache_test_profile;
    params.L = 8; params.use_pairs = 1;
    expect_invalid_profile(params);
    params = cache_test_profile; params.delta = 0;
    expect_invalid_profile(params);
    params = cache_test_profile; params.h++;
    expect_invalid_profile(params);
    params = cache_test_profile; params.L = 1; params.r = 1;
    params.c[0] = params.c[1] = 2; params.weights[0] = UINT64_MAX;
    expect_invalid_profile(params);

    BgsScheme sc;
    BgsPublicKey pk; BgsSecretKey sk;
    uint8_t seed[48] = {0}, salt[BGS_N] = {0}, msg[] = {1,2,3};
    CHECK(bgs_scheme_init_checked(&sc, &cache_test_profile, BGS_HASH_SHA256) == 0);
    bgs_keygen(&sc, &pk, &sk, seed, NULL);
    BgsSignerCache cache = {0};
    CHECK(bgs_cache_init(&sc, &sk, (BgsCacheMode)99, &cache, NULL) != 0);
    CHECK(bgs_cache_storage_bytes(&cache) == 0);
    bgs_cache_free(&cache);
    CHECK(bgs_cache_init(&sc, &sk, BGS_CACHE_LAZY_MID, &cache, NULL) == 0);
    uint8_t *signature = malloc(sc.total_sig_bytes);
    CHECK(signature);
    memset(signature, 0x5a, sc.total_sig_bytes);
    size_t length = sc.total_sig_bytes;
    CHECK(bgs_sign_into(&sc, &sk, &cache, msg, sizeof(msg), salt, signature,
                         sc.total_sig_bytes - 1, &length, NULL) == -1);
    CHECK(length == 0 && cache.mid_populated == 0);
    for (size_t i = 0; i < sc.total_sig_bytes; ++i) CHECK(signature[i] == 0x5a);
    BgsPublicKey second_pk; BgsSecretKey second_sk;
    seed[0] = 1;
    CHECK(bgs_keygen_checked(&sc, &second_pk, &second_sk, seed, NULL) == 0);
    CHECK(memcmp(second_pk.pk_root, pk.pk_root, BGS_N) != 0);
    length = sc.total_sig_bytes;
    CHECK(bgs_sign_into(&sc, &second_sk, &cache, msg, sizeof(msg), salt, signature,
                         sc.total_sig_bytes, &length, NULL) != 0);
    CHECK(length == 0 && cache.mid_populated == 0);
    CHECK(bgs_sign_into(&sc, &sk, &cache, msg, sizeof(msg), salt, signature,
                         sc.total_sig_bytes, &length, NULL) == 0);
    CHECK(length == sc.total_sig_bytes && cache.mid_populated == 1);
    CHECK(bgs_verify(&sc, &pk, msg, sizeof(msg), signature, length, NULL) == 0);
    bgs_cache_free(&cache);
    CHECK(bgs_cache_storage_bytes(&cache) == 0);
    BgsMetrics fused_cost;
    seed[0] = 0;
    CHECK(bgs_keygen_cached(&sc, &second_pk, &second_sk, seed,
                             BGS_CACHE_TOP_ONLY, &cache, &fused_cost) == 0);
    CHECK(memcmp(&pk, &second_pk, sizeof(pk)) == 0 && memcmp(&sk, &second_sk, sizeof(sk)) == 0);
    CHECK(fused_cost.kg_ops == bgs_expected_kg_ops(&sc));
    bgs_cache_free(&cache);
    free(signature);
    puts("[PASS] Checked initialization, signature capacity and clean cache lifecycle");
}

#ifdef BGS_ENABLE_PTHREADS
typedef struct {
    const BgsScheme *scheme;
    const BgsSecretKey *key;
    BgsSignerCache *cache;
    pthread_mutex_t *start_gate;
    uint8_t message;
    const uint8_t *reference;
} CacheSignJob;

static void *sign_on_shared_cache(void *arg) {
    CacheSignJob *job = arg;
    CHECK(pthread_mutex_lock(job->start_gate) == 0);
    CHECK(pthread_mutex_unlock(job->start_gate) == 0);
    const size_t size = job->scheme->total_sig_bytes;
    uint8_t *signature = malloc(size), salt[BGS_N] = {0};
    CHECK(signature);
    size_t length = 0;
    int rc = bgs_sign_into(job->scheme, job->key, job->cache, &job->message, 1, salt,
                           signature, size, &length, NULL);
    CHECK(rc == 0 && length == size && memcmp(signature, job->reference, size) == 0);
    free(signature);
    return NULL;
}

static void test_shared_cache(BgsHashKind kind) {
    enum { MESSAGES = 4, WORKERS = 2 * MESSAGES };
    BgsScheme sc;
    CHECK(bgs_scheme_init_checked(&sc, &cache_test_profile, kind) == 0);
    uint8_t seed[48] = {0}, salt[BGS_N] = {0};
    BgsPublicKey pk; BgsSecretKey sk;
    bgs_keygen(&sc, &pk, &sk, seed, NULL);

    /* Compute every reference without shared state. The serial lazy cache also
       tells us how many distinct middle trees this fixed set of inputs visits. */
    uint8_t *reference = malloc(MESSAGES * sc.total_sig_bytes);
    uint8_t *serial = malloc(sc.total_sig_bytes);
    CHECK(reference && serial);
    BgsSignerCache sequential = {0};
    CHECK(bgs_cache_init(&sc, &sk, BGS_CACHE_LAZY_MID, &sequential, NULL) == 0);
    for (uint8_t m = 0; m < MESSAGES; ++m) {
        uint8_t *expected = reference + m * sc.total_sig_bytes;
        size_t length = 0;
        CHECK(bgs_sign(&sc, &sk, &m, 1, salt, expected, &length, NULL) == 0);
        CHECK(length == sc.total_sig_bytes && bgs_verify(&sc, &pk, &m, 1, expected, length, NULL) == 0);
        CHECK(bgs_sign_cached(&sc, &sk, &sequential, &m, 1, salt, serial, &length, NULL) == 0);
        CHECK(length == sc.total_sig_bytes && memcmp(serial, expected, length) == 0);
    }
    size_t distinct = sequential.mid_populated;
    CHECK(distinct > 1 && distinct <= 4);
    bgs_cache_free(&sequential);
    free(serial);

    const BgsCacheMode modes[] = {BGS_CACHE_TOP_ONLY, BGS_CACHE_TOP_MID, BGS_CACHE_LAZY_MID};
    for (size_t k = 0; k < sizeof(modes) / sizeof(modes[0]); ++k) {
        BgsSignerCache shared = {0};
        CHECK(bgs_cache_init(&sc, &sk, modes[k], &shared, NULL) == 0);
        pthread_mutex_t gate = PTHREAD_MUTEX_INITIALIZER;
        CHECK(pthread_mutex_lock(&gate) == 0);
        CacheSignJob jobs[WORKERS];
        pthread_t threads[WORKERS];
        for (int i = 0; i < WORKERS; ++i) {
            uint8_t m = (uint8_t)(i % MESSAGES);
            jobs[i] = (CacheSignJob){&sc, &sk, &shared, &gate, m, reference + m * sc.total_sig_bytes};
            CHECK(pthread_create(&threads[i], NULL, sign_on_shared_cache, &jobs[i]) == 0);
        }
        CHECK(pthread_mutex_unlock(&gate) == 0);
        for (int i = 0; i < WORKERS; ++i) CHECK(pthread_join(threads[i], NULL) == 0);
        CHECK(pthread_mutex_destroy(&gate) == 0);
        size_t populated = modes[k] == BGS_CACHE_TOP_ONLY ? 0 :
                           modes[k] == BGS_CACHE_TOP_MID ? 4 : distinct;
        CHECK(shared.mid_populated == populated);
        const size_t nodes = (1 + populated) * 7 * BGS_N;
        CHECK(bgs_cache_bytes_allocated(&shared) == nodes);
        CHECK(bgs_cache_storage_bytes(&shared) == nodes + shared.mid_tree_count * sizeof(*shared.mid_trees));
        bgs_cache_free(&shared);
    }
    free(reference);
    puts("[PASS] Shared eager and lazy caches agree with serial signatures and tree counts");
}
#endif

/* Verify optional BgsSignerCache parity (TOP_ONLY, LAZY_MID, TOP_MID), exact op savings,
   key-mismatch rejection, and bit-flip integrity detection. */
static void test_signer_cache_equivalence(const BgsParams *p_q40_4k, const BgsParams *p_q20_sub2k) {
    BgsScheme sc;
    bgs_scheme_init(&sc, p_q40_4k, BGS_HASH_SHA256);
    uint8_t seed48[48], opt_rand[BGS_N];
    for (int i = 0; i < 48; i++) seed48[i] = (uint8_t)(0xA5u ^ (uint8_t)(i * 17 + 3));
    for (int i = 0; i < BGS_N; i++) opt_rand[i] = (uint8_t)(0x3Cu + i);

    BgsPublicKey pk; BgsSecretKey sk;
    bgs_keygen(&sc, &pk, &sk, seed48, NULL);

    const char *msg = "Meridian Track #1: Bitcoin BIP-360 / Post-Quantum BGS-2P Reference Vector";
    size_t msg_len = strlen(msg);

    uint8_t *sig_ref  = malloc(sc.total_sig_bytes);
    uint8_t *sig_top  = malloc(sc.total_sig_bytes);
    uint8_t *sig_lazy = malloc(sc.total_sig_bytes);
    uint8_t *sig_full = malloc(sc.total_sig_bytes);
    CHECK(sig_ref && sig_top && sig_lazy && sig_full);
    size_t len_ref = 0, len_top = 0, len_lazy = 0, len_full = 0;
    BgsMetrics m_ref, m_top, m_lazy1, m_lazy2, m_full;

    CHECK(bgs_sign(&sc, &sk, (const uint8_t *)msg, msg_len, opt_rand, sig_ref, &len_ref, &m_ref) == 0);
    CHECK(len_ref == sc.total_sig_bytes);

    BgsSignerCache c_top;
    CHECK(bgs_cache_init(&sc, &sk, BGS_CACHE_TOP_ONLY, &c_top, NULL) == 0);
    CHECK(bgs_cache_bytes_allocated(&c_top) == 2047u * BGS_N);
    CHECK(bgs_sign_cached(&sc, &sk, &c_top, (const uint8_t *)msg, msg_len, opt_rand,
                           sig_top, &len_top, &m_top) == 0);
    CHECK(len_top == len_ref && memcmp(sig_top, sig_ref, len_ref) == 0);
    CHECK(m_ref.ht_sign_ops - m_top.ht_sign_ops == 533996ULL);

    BgsSecretKey bad_sk = sk;
    bad_sk.pk_root[0] ^= 0x01u;
    memset(sig_top, 0x5a, sc.total_sig_bytes);
    CHECK(bgs_sign_cached(&sc, &bad_sk, &c_top, (const uint8_t *)msg, msg_len, opt_rand,
                           sig_top, &len_top, NULL) == -2);
    CHECK(len_top == 0);
    for (size_t i = 0; i < sc.total_sig_bytes; ++i) CHECK(sig_top[i] == 0x5a);
    c_top.top_tree[0] ^= 0x01u;
    memset(sig_top, 0xa5, sc.total_sig_bytes);
    len_top = sc.total_sig_bytes;
    CHECK(bgs_sign_cached(&sc, &sk, &c_top, (const uint8_t *)msg, msg_len, opt_rand,
                           sig_top, &len_top, NULL) == -2);
    CHECK(len_top == 0);
    for (size_t i = 0; i < sc.total_sig_bytes; ++i) CHECK(sig_top[i] == 0xa5);
    bgs_cache_free(&c_top);

    BgsSignerCache c_lazy;
    CHECK(bgs_cache_init(&sc, &sk, BGS_CACHE_LAZY_MID, &c_lazy, NULL) == 0);
    CHECK(bgs_cache_bytes_allocated(&c_lazy) == 2047u * BGS_N);
    CHECK(bgs_sign_cached(&sc, &sk, &c_lazy, (const uint8_t *)msg, msg_len, opt_rand,
                           sig_lazy, &len_lazy, &m_lazy1) == 0);
    CHECK(len_lazy == len_ref && memcmp(sig_lazy, sig_ref, len_ref) == 0);
    CHECK(m_ref.ht_sign_ops - m_lazy1.ht_sign_ops == 533996ULL);
    CHECK(c_lazy.mid_populated == 1 && bgs_cache_bytes_allocated(&c_lazy) == 2u * 2047u * BGS_N);

    CHECK(bgs_sign_cached(&sc, &sk, &c_lazy, (const uint8_t *)msg, msg_len, opt_rand,
                           sig_lazy, &len_lazy, &m_lazy2) == 0);
    CHECK(len_lazy == len_ref && memcmp(sig_lazy, sig_ref, len_ref) == 0);
    CHECK(m_ref.ht_sign_ops - m_lazy2.ht_sign_ops == 1067992ULL);
    bgs_cache_free(&c_lazy);

    if (bgs_sha256_has_hw()) {
        BgsSignerCache c_full;
        double tc0 = now_ms();
        CHECK(bgs_cache_init(&sc, &sk, BGS_CACHE_TOP_MID, &c_full, NULL) == 0);
        double tc_ms = now_ms() - tc0;
        CHECK(bgs_cache_bytes_allocated(&c_full) == 1025u * 2047u * BGS_N);
        CHECK(bgs_sign_cached(&sc, &sk, &c_full, (const uint8_t *)msg, msg_len, opt_rand,
                               sig_full, &len_full, &m_full) == 0);
        CHECK(len_full == len_ref && memcmp(sig_full, sig_ref, len_ref) == 0);
        CHECK(m_ref.ht_sign_ops - m_full.ht_sign_ops == 1067992ULL);
        CHECK(bgs_verify(&sc, &pk, (const uint8_t *)msg, msg_len, sig_full, len_full, NULL) == 0);
        printf("[PASS] BgsSignerCache Parity (4096 B): TOP_ONLY (-533,996 ops, 32.0 KiB), "
               "LAZY_MID & TOP_MID (-1,067,992 ops, 32.02 MiB, init=%.1fms %dT), tamper/mismatch rejected\n",
               tc_ms, bgs_get_num_threads());
        bgs_cache_free(&c_full);
    } else {
        printf("[PASS] BgsSignerCache Parity (4096 B, Scalar): TOP_ONLY (-533,996 ops) & "
               "LAZY_MID (-1,067,992 ops warm), tamper/mismatch rejected\n");
    }

    BgsScheme sc2;
    bgs_scheme_init(&sc2, p_q20_sub2k, BGS_HASH_SHA256);
    BgsPublicKey pk2; BgsSecretKey sk2;
    bgs_keygen(&sc2, &pk2, &sk2, seed48, NULL);
    uint8_t *s2_ref = malloc(sc2.total_sig_bytes);
    uint8_t *s2_c   = malloc(sc2.total_sig_bytes);
    CHECK(s2_ref && s2_c);
    size_t l2_ref = 0, l2_c = 0;
    BgsMetrics m2_ref, m2_c1, m2_c2;
    CHECK(bgs_sign(&sc2, &sk2, (const uint8_t *)msg, msg_len, opt_rand, s2_ref, &l2_ref, &m2_ref) == 0);
    CHECK(l2_ref == sc2.total_sig_bytes);
    BgsSignerCache c2;
    CHECK(bgs_cache_init(&sc2, &sk2, BGS_CACHE_LAZY_MID, &c2, NULL) == 0);
    CHECK(bgs_sign_cached(&sc2, &sk2, &c2, (const uint8_t *)msg, msg_len, opt_rand, s2_c, &l2_c, &m2_c1) == 0);
    CHECK(l2_c == l2_ref && memcmp(s2_c, s2_ref, l2_ref) == 0);
    CHECK(m2_ref.ht_sign_ops - m2_c1.ht_sign_ops == 533996ULL);
    CHECK(bgs_sign_cached(&sc2, &sk2, &c2, (const uint8_t *)msg, msg_len, opt_rand, s2_c, &l2_c, &m2_c2) == 0);
    CHECK(l2_c == l2_ref && memcmp(s2_c, s2_ref, l2_ref) == 0);
    CHECK(m2_ref.ht_sign_ops - m2_c2.ht_sign_ops == 1067992ULL);
    bgs_cache_free(&c2);
    free(s2_ref); free(s2_c);

    free(sig_ref); free(sig_top); free(sig_lazy); free(sig_full);
}

/* -------------------------------------------------------------------------
 * 3. End-to-End Test, Exact Compression Audit, 11-Point Tamper Rejection & Bench
 * ------------------------------------------------------------------------- */
static void run_scheme_suite(const BgsParams *params, BgsHashKind kind, size_t expected_bytes,
                             int verify_iters, unsigned expected_full73) {
    BgsScheme sc;
    bgs_scheme_init(&sc, params, kind);
    CHECK(sc.total_sig_bytes == expected_bytes);

    uint8_t seed48[48], opt_rand[BGS_N];
    for (int i = 0; i < 48; i++) seed48[i] = (uint8_t)(0xA5u ^ (uint8_t)(i * 17 + 3));
    for (int i = 0; i < BGS_N; i++) opt_rand[i] = (uint8_t)(0x3Cu + i);
    const char *msg = "Meridian Track #1: Bitcoin BIP-360 / Post-Quantum BGS-2P Reference Vector";
    size_t msg_len = strlen(msg);

    BgsPublicKey pk;
    BgsSecretKey sk;
    BgsMetrics m_kg, m_sg, m_vf;

    double t0 = now_ms();
    bgs_keygen(&sc, &pk, &sk, seed48, &m_kg);
    double kg_ms = now_ms() - t0;

    uint64_t exp_kg = bgs_expected_kg_ops(&sc);
    CHECK(m_kg.kg_ops == exp_kg);

    uint8_t *sig = malloc(sc.total_sig_bytes);
    CHECK(sig);
    size_t sig_len = 0;
    double t1 = now_ms();
    int rc = bgs_sign(&sc, &sk, (const uint8_t *)msg, msg_len, opt_rand, sig, &sig_len, &m_sg);
    double sg_ms = now_ms() - t1;
    CHECK(rc == 0 && sig_len == expected_bytes);
    if (params == &p_128f_b5 && kind == BGS_HASH_SHA256) {
        test_128f_odd_pair_layout(sig);
    }

    uint64_t exp_graph = bgs_expected_fts_graph_ops(&sc);
    CHECK(m_sg.fts_graph_ops == exp_graph);

    rc = bgs_verify(&sc, &pk, (const uint8_t *)msg, msg_len, sig, sig_len, &m_vf);
    CHECK(rc == 0);
    uint64_t exp_fts_vf = bgs_expected_fts_verify_ops(&sc);
    uint64_t exp_ht_vf  = bgs_expected_ht_verify_ops(&sc);
    CHECK(m_vf.fts_verify_ops == exp_fts_vf);
    CHECK(m_vf.ht_verify_ops  == exp_ht_vf);
    /* The public-seed SHA midstate is built before the reported counter starts. */
    const uint64_t full73 = m_vf.verify_ops + (kind == BGS_HASH_SHA256);
    CHECK(full73 == expected_full73);

    double t2 = now_ms();
    for (int it = 0; it < verify_iters; it++) {
        CHECK(bgs_verify(&sc, &pk, (const uint8_t *)msg, msg_len, sig, sig_len, NULL) == 0);
    }
    double vf_ms = (now_ms() - t2) / (double)verify_iters;

    uint8_t *bad_sig = malloc(sig_len);
    CHECK(bad_sig);
    char bad_msg[128];
    memcpy(bad_msg, msg, msg_len + 1);
    bad_msg[0] ^= 0x01;
    CHECK(bgs_verify(&sc, &pk, (const uint8_t *)bad_msg, msg_len, sig, sig_len, NULL) != 0);

    BgsPublicKey bad_pk = pk;
    bad_pk.pk_root[0] ^= 0x01;
    CHECK(bgs_verify(&sc, &bad_pk, (const uint8_t *)msg, msg_len, sig, sig_len, NULL) != 0);

    size_t off_fts = (params->d > 0) ? BGS_N : 0;
    size_t probes[10];
    int nprobes = 0;
    if (params->d > 0) probes[nprobes++] = 0;
    probes[nprobes++] = off_fts + 3;
    if (params->b > 0) probes[nprobes++] = off_fts + 4;
    if (params->u > 0) probes[nprobes++] = off_fts + 4 + (size_t)params->b * 16;
    probes[nprobes++] = off_fts + 4 + (size_t)(params->b + params->u) * 16;
    probes[nprobes++] = off_fts + 4 + (size_t)(params->b + params->u + 1) * 16;
    probes[nprobes++] = off_fts + sc.fts_sig_bytes - 1;
    if (params->d > 0) {
        size_t off_ht = off_fts + sc.fts_sig_bytes;
        probes[nprobes++] = off_ht + 3;
        probes[nprobes++] = off_ht + 4 + 16;
        probes[nprobes++] = sig_len - 1;
    }
    for (int i = 0; i < nprobes; i++) {
        memcpy(bad_sig, sig, sig_len);
        bad_sig[probes[i]] ^= 0x80u;
        CHECK(bgs_verify(&sc, &pk, (const uint8_t *)msg, msg_len, bad_sig, sig_len, NULL) != 0);
    }
    CHECK(bgs_verify(&sc, &pk, (const uint8_t *)msg, msg_len, sig, sig_len - 1, NULL) != 0);

    const char *hname = (kind == BGS_HASH_SHA256) ? "SHA-256  " : "Keccak256";
    printf("  %-36s [%s] %4zu B | KG:%7.1fms (%9llu ops) | SG:%7.1fms (enc:%8llu gr:%8llu ctr:%u) | VF73:%6.3fms (FTS:%4llu HT:%4llu full73:%4llu ops) | %d signature bit probes + message/root/length rejected\n",
           params->name, hname, sig_len,
           kg_ms, (unsigned long long)m_kg.kg_ops,
           sg_ms, (unsigned long long)m_sg.fts_enc_ops, (unsigned long long)m_sg.fts_graph_ops, m_sg.fts_ctr_used,
           vf_ms, (unsigned long long)m_vf.fts_verify_ops, (unsigned long long)m_vf.ht_verify_ops, (unsigned long long)full73, nprobes);
    if (kind == BGS_HASH_SHA256) {
        printf("      KAT pk_root="); print_hex(pk.pk_root, 16);
        printf(" sig[0..15]="); print_hex(sig, 16);
        printf(" sig[-8..]="); print_hex(sig + sig_len - 8, 8);
        printf("\n");
    }

    free(bad_sig);
    free(sig);
}

int main(int argc, char **argv) {
    int nthreads = 1;
    if (argc > 1) {
        nthreads = atoi(argv[1]);
        if (nthreads < 1) nthreads = 1;
    }
    bgs_set_num_threads(nthreads);
    printf("============================================================================================================================\n");
    printf("MERIDIAN TRACK #1 — C99 REFERENCE IMPLEMENTATION VERIFICATION, EXACT-OP AUDIT & BENCHMARK SUITE (%s, %dT)\n",
           bgs_sha256_has_hw() ? "ARMv8 SHA-2 HW" : "Portable Scalar", bgs_get_num_threads());
    printf("============================================================================================================================\n");
    test_hash_kats();
    test_message_framing_kats();
    test_code_dp();
    test_uniform_top_guards();
    test_checked_api();
#ifdef BGS_ENABLE_PTHREADS
    test_shared_cache(BGS_HASH_SHA256);
    test_shared_cache(BGS_HASH_KECCAK256);
#endif

    const BgsParams p_q40_low_verify = {
        .name = "Q=2^40 tilted low verify (1071 ops)", .h = 30, .d = 3, .w = 16, .swn = 240,
        .K = 2, .L = 4, .r = 11, .b = 6, .u = 3, .c = {0,1,1,2,2}, .E = 3,
        .weights = {1,5,6,6,6}, .delta = 24832u
    };
    BgsParams p_q20_sub2k = {
        .name = "Q=2^20 BGS-2P Sub2KiB (2044 B)",
        .h = 20, .d = 2, .w = 16, .swn = 240,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 6,
        .c = {6,6,7,7,8,8,9,11}, .E = 22,
        .cb = {16,16,16,16}, .Eb = 32,
        .cu = {10,10,10,10,10,10}, .Eu = 30,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 176ULL
    };
    BgsParams p_q24_2108 = {
        .name = "Q=2^24 BGS-2P MinSize (2108 B)",
        .h = 24, .d = 2, .w = 16, .swn = 240,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 6,
        .c = {6,6,7,7,8,8,9,11}, .E = 22,
        .cb = {16,16,16,16}, .Eb = 32,
        .cu = {10,10,10,10,10,10}, .Eu = 30,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 176ULL
    };
    BgsParams p_q20_w256 = {
        .name = "Q=2^20 w=256 BGS-2P (1532 B)",
        .h = 20, .d = 2, .w = 256, .swn = 2040,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 6,
        .c = {6,6,7,7,8,8,9,11}, .E = 22,
        .cb = {16,16,16,16}, .Eb = 32,
        .cu = {10,10,10,10,10,10}, .Eu = 30,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 176ULL
    };
    BgsParams p_q24_w256 = {
        .name = "Q=2^24 w=256 BGS-2P (1596 B)",
        .h = 24, .d = 2, .w = 256, .swn = 2040,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 6,
        .c = {6,6,7,7,8,8,9,11}, .E = 22,
        .cb = {16,16,16,16}, .Eb = 32,
        .cu = {10,10,10,10,10,10}, .Eu = 30,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 176ULL
    };
    BgsParams p_q28_2172 = {
        .name = "Q=2^28 BGS-2P MinSize (2172 B)",
        .h = 28, .d = 2, .w = 16, .swn = 240,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 6,
        .c = {6,6,7,7,8,8,9,11}, .E = 22,
        .cb = {16,16,16,16}, .Eb = 32,
        .cu = {10,10,10,10,10,10}, .Eu = 30,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 176ULL
    };
    BgsParams p_q20 = {
        .name = "Q=2^20 BGS-2P Low-VF (2060 B)",
        .h = 22, .d = 2, .w = 16, .swn = 240,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 5,
        .c = {5,5,6,6,6,7,7,9}, .E = 17,
        .cb = {8,8,8,8}, .Eb = 16,
        .cu = {6,6,6,6,6}, .Eu = 15,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 160ULL
    };
    BgsParams p_q24 = {
        .name = "Q=2^24 BGS-2P Low-VF (2124 B)",
        .h = 26, .d = 2, .w = 16, .swn = 240,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 5,
        .c = {5,5,6,6,6,7,7,9}, .E = 17,
        .cb = {8,8,8,8}, .Eb = 16,
        .cu = {6,6,6,6,6}, .Eu = 15,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 160ULL
    };
    BgsParams p_q40_4k = {
        .name = "Q=2^40 K=2 BGS-1 3sb (4096 B)",
        .h = 30, .d = 3, .w = 16, .swn = 240,
        .K = 2, .L = 4, .r = 11, .b = 6, .u = 3,
        .c = {1,2,2,1,2}, .E = 3,
        .cb = {0}, .Eb = 0, .cu = {0}, .Eu = 0,
        .weights = {1,3,4,4,4}, .use_pairs = 0, .delta = 41984ULL
    };
    BgsParams p_q40_4k_p2 = {
        .name = "Q=2^40 K=2 BGS-1 d40960 (4096 B)",
        .h = 30, .d = 3, .w = 16, .swn = 240,
        .K = 2, .L = 4, .r = 11, .b = 6, .u = 3,
        .c = {1,2,2,1,2}, .E = 3,
        .cb = {0}, .Eb = 0, .cu = {0}, .Eu = 0,
        .weights = {1,3,4,4,4}, .use_pairs = 0, .delta = 40960ULL
    };
    BgsParams p_q40_rep = {
        .name = "Q=2^40 BGS-5 RepBnd (4128 B)",
        .h = 30, .d = 3, .w = 16, .swn = 240,
        .K = 1, .L = 4, .r = 24, .b = 6, .u = 4,
        .c = {0,1,1,1,2}, .E = 2,
        .cb = {0}, .Eb = 0, .cu = {0}, .Eu = 0,
        .weights = {1,1,1,1,1}, .use_pairs = 1, .delta = 32768ULL
    };
    BgsParams p_128s_tilt = {
        .name = "128s BGS-1 Tilted FTS (1012 B)",
        .h = 63, .d = 0, .w = 16, .swn = 240,
        .K = 1, .L = 5, .r = 10, .b = 0, .u = 3,
        .c = {1,2,3,4,4,6}, .E = 9,
        .cb = {0}, .Eb = 0, .cu = {0}, .Eu = 0,
        .weights = {2,3,4,4,4,4}, .use_pairs = 0, .delta = 1310720ULL
    };
    const BgsParams p_q40_tilted_pair = {
        .name = "Q=2^40 K=1 BGS-1+5 (4112 B)", .h = 30, .d = 3, .w = 16, .swn = 240,
        .K = 1, .L = 4, .r = 24, .b = 6, .u = 3, .c = {0,1,1,1,2}, .E = 2,
        .weights = {1,2,3,4,4}, .use_pairs = 1, .delta = 24832
    };
    BgsScheme tilted_pair;
    bgs_scheme_init(&tilted_pair, &p_q40_tilted_pair, BGS_HASH_SHA256);
    CHECK(bgs_expected_kg_ops(&tilted_pair) == 534527);
    CHECK(bgs_expected_fts_verify_ops(&tilted_pair) == 252);
    CHECK(bgs_expected_ht_verify_ops(&tilted_pair) == 780);

    test_signer_cache_equivalence(&p_q40_4k, &p_q20_sub2k);

    printf("\n--- END-TO-END SIGN / VERIFY / EXACT-OP ASSERTIONS / SAMPLED TAMPER REJECTION / WALL-CLOCK BENCHMARKS ---\n");
    run_scheme_suite(&p_128f_b5,   BGS_HASH_SHA256,    1828, 200, 246);
    run_scheme_suite(&p_128f_b5,   BGS_HASH_KECCAK256, 1828, 200, 243);
    run_scheme_suite(&p_128s_tilt, BGS_HASH_SHA256,    1012, 200, 301);
    run_scheme_suite(&p_128s_tilt, BGS_HASH_KECCAK256, 1012, 200, 298);
    run_scheme_suite(&p_q40_4k,    BGS_HASH_SHA256,    4096, 100, 1114);
    run_scheme_suite(&p_q40_4k,    BGS_HASH_KECCAK256, 4096, 100, 1099);
    run_scheme_suite(&p_q40_4k_p2, BGS_HASH_SHA256,    4096, 100, 1114);
    run_scheme_suite(&p_q40_low_verify, BGS_HASH_SHA256, 4096, 100, 1071);
    run_scheme_suite(&p_q40_tilted_pair, BGS_HASH_SHA256, 4112, 100, 1036);
    run_scheme_suite(&p_q40_rep,   BGS_HASH_SHA256,    4128, 100, 1036);
    run_scheme_suite(&p_q40_rep,   BGS_HASH_KECCAK256, 4128, 100, 1021);
    run_scheme_suite(&p_q20_sub2k, BGS_HASH_SHA256,    2044, 100, 1046);
    run_scheme_suite(&p_q20_sub2k, BGS_HASH_KECCAK256, 2044, 100, 1035);
    run_scheme_suite(&p_q24_2108,  BGS_HASH_SHA256,    2108, 100, 1050);
    run_scheme_suite(&p_q24_2108,  BGS_HASH_KECCAK256, 2108, 100, 1039);
    run_scheme_suite(&p_q20_w256,  BGS_HASH_SHA256,    1532,  50, 4638);
    run_scheme_suite(&p_q24_w256,  BGS_HASH_SHA256,    1596,  50, 4642);
    run_scheme_suite(&p_q28_2172,  BGS_HASH_SHA256,    2172, 100, 1054);
    run_scheme_suite(&p_q20,       BGS_HASH_SHA256,    2060, 100, 898);
    run_scheme_suite(&p_q20,       BGS_HASH_KECCAK256, 2060, 100, 887);
    run_scheme_suite(&p_q24,       BGS_HASH_SHA256,    2124, 100, 902);
    run_scheme_suite(&p_q24,       BGS_HASH_KECCAK256, 2124, 100, 891);

    printf("\n============================================================================================================================\n");
    puts("ALL 22 SCHEME x BACKEND SUITES + SIGNER CACHE PARITY PASSED: WIRE SIZES, EXACT OPS & TAMPER CHECKS");
    printf("============================================================================================================================\n");
    return 0;
}
