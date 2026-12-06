/* Exercise resource failures in the real implementation with assertions disabled.
   Only this translation unit substitutes its allocation and thread-launch calls. */
#include <errno.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int test_create(pthread_t *, const pthread_attr_t *, void *(*)(void *), void *);
static void *test_malloc(size_t);
#define pthread_create test_create
#define malloc test_malloc
#include "../src/bgs2p.c"
#undef pthread_create
#undef malloc

enum { ENCODER, BUCKET, XMSS, CACHE, NUM_WORKERS };
static int attempts[NUM_WORKERS], refused[NUM_WORKERS], fail_every;
static size_t denied_size;
static int denied_allocations;

static int test_create(pthread_t *thread, const pthread_attr_t *attr,
                       void *(*worker)(void *), void *job) {
    int kind;
    if (worker == enc_search_worker) kind = ENCODER;
    else if (worker == bucket_worker) kind = BUCKET;
    else if (worker == xmss_leaf_worker) kind = XMSS;
    else if (worker == cache_mid_worker) kind = CACHE;
    else abort();
    attempts[kind]++;
    if (fail_every && attempts[kind] % fail_every == 0) {
        refused[kind]++;
        return EAGAIN;
    }
    return pthread_create(thread, attr, worker, job);
}

static void *test_malloc(size_t n) {
    if (n == denied_size) {
        denied_allocations++;
        return NULL;
    }
    return malloc(n);
}

static int all_zero(const void *p, size_t n) {
    const unsigned char *bytes = p;
    for (size_t i = 0; i < n; i++) if (bytes[i]) return 0;
    return 1;
}

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "line %d: %s\n", __LINE__, #expr); exit(1); \
} } while (0)

int main(void) {
    BgsParams p = {.name = "resource tests", .h = 6, .d = 1, .w = 16, .swn = 240,
                   .K = 1, .L = 2, .r = 2, .b = 2, .u = 1, .c = {1, 1, 2},
                   .E = 2, .delta = 524288};
    BgsScheme sc;
    BgsPublicKey ref_pk, pk;
    BgsSecretKey ref_sk, sk;
    BgsMetrics ref, metrics;
    uint8_t seed[48] = {1}, rand[BGS_N] = {2}, msg[] = {3, 4, 5};
    uint8_t ref_sig[2048], sig[2048];
    size_t ref_len = 0, len = 0;
    bgs_scheme_init(&sc, &p, BGS_HASH_SHA256);
    CHECK(sc.total_sig_bytes && sc.total_sig_bytes <= sizeof(sig));
    bgs_set_num_threads(1);
    CHECK(bgs_keygen_checked(&sc, &ref_pk, &ref_sk, seed, &metrics) == 0);
    CHECK(metrics.kg_ops == bgs_expected_kg_ops(&sc));
    CHECK(bgs_sign(&sc, &ref_sk, msg, sizeof(msg), rand, ref_sig, &ref_len, &ref) == 0);

    bgs_set_num_threads(4);
    for (fail_every = 1; fail_every <= 2; fail_every++) {
        memset(attempts, 0, sizeof(attempts));
        memset(refused, 0, sizeof(refused));
        CHECK(bgs_keygen_checked(&sc, &pk, &sk, seed, &metrics) == 0);
        CHECK(metrics.kg_ops == bgs_expected_kg_ops(&sc));
        CHECK(!memcmp(&ref_pk, &pk, sizeof(pk)) && !memcmp(&ref_sk, &sk, sizeof(sk)));
        CHECK(bgs_sign(&sc, &sk, msg, sizeof(msg), rand, sig, &len, &metrics) == 0);
        CHECK(len == ref_len && !memcmp(sig, ref_sig, len));
        CHECK(metrics.fts_ctr_used == ref.fts_ctr_used && metrics.ht_sign_ops == ref.ht_sign_ops);
        CHECK(metrics.fts_graph_ops == ref.fts_graph_ops && metrics.fts_enc_ops >= ref.fts_enc_ops);
        CHECK(bgs_verify(&sc, &pk, msg, sizeof(msg), sig, len, NULL) == 0);
        for (int i = ENCODER; i <= XMSS; i++) {
            CHECK(refused[i] > 0);
            if (fail_every == 2) CHECK(refused[i] < attempts[i]);
        }
    }
    fail_every = 0;
    denied_size = 4 * sizeof(EncThreadJob);
    CHECK(bgs_sign(&sc, &sk, msg, sizeof(msg), rand, sig, &len, &metrics) == 0);
    CHECK(len == ref_len && !memcmp(sig, ref_sig, len) && denied_allocations == 1);
    CHECK(metrics.fts_enc_ops == ref.fts_enc_ops);

    denied_size = ((size_t)1 << p.h) * BGS_N;
    memset(&metrics, 0xff, sizeof(metrics));
    uint8_t original[sizeof(sig)];
    memset(original, 0x5a, sizeof(original));
    memcpy(sig, original, sizeof(sig));
    CHECK(bgs_sign(&sc, &sk, msg, sizeof(msg), rand, sig, &len, &metrics) != 0);
    CHECK(len == 0 && all_zero(&metrics, sizeof(metrics)));
    CHECK(memcmp(sig, original, sizeof(sig)) == 0);
    CHECK(bgs_keygen_checked(&sc, &pk, &sk, seed, &metrics) != 0);
    CHECK(all_zero(&pk, sizeof(pk)) && all_zero(&sk, sizeof(sk)) && all_zero(&metrics, sizeof(metrics)));
    pk = ref_pk; sk = ref_sk;
    bgs_keygen(&sc, &pk, &sk, seed, NULL);
    CHECK(all_zero(&pk, sizeof(pk)) && all_zero(&sk, sizeof(sk)) && denied_allocations == 4);
    denied_size = sc.total_sig_bytes;
    memset(&metrics, 0xff, sizeof(metrics));
    len = sizeof(sig);
    CHECK(bgs_sign_into(&sc, &ref_sk, NULL, msg, sizeof(msg), rand, sig, sizeof(sig),
                        &len, &metrics) == -1);
    CHECK(len == 0 && all_zero(&metrics, sizeof(metrics)) && denied_allocations == 5);
    CHECK(memcmp(sig, original, sizeof(sig)) == 0);
    denied_size = 0;

    /* Smaller layers exercise the eager middle-tree pool without costly fixtures. */
    p.h = 4; p.d = 2;
    bgs_scheme_init(&sc, &p, BGS_HASH_SHA256);
    CHECK(sc.total_sig_bytes && sc.total_sig_bytes <= sizeof(sig));
    CHECK(bgs_keygen_checked(&sc, &pk, &sk, seed, NULL) == 0);
    fail_every = 1;
    BgsSignerCache cache;
    CHECK(bgs_cache_init(&sc, &sk, BGS_CACHE_TOP_MID, &cache, NULL) == 0);
    CHECK(refused[CACHE] > 0 && cache.mid_populated == 4);
    CHECK(bgs_sign(&sc, &sk, msg, sizeof(msg), rand, ref_sig, &ref_len, NULL) == 0);
    CHECK(bgs_sign_cached(&sc, &sk, &cache, msg, sizeof(msg), rand, sig, &len, NULL) == 0);
    CHECK(len == ref_len && !memcmp(sig, ref_sig, len));
    bgs_cache_free(&cache);
    puts("Resource fallback: serial and mixed launches, encoder allocation fallback, failed XMSS outputs, and eager cache passed.");
    return 0;
}
