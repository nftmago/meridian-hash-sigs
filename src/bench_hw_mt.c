/*
 * Meridian Track #1 — Hardware (ARMv8 SHA-2 Interleaved) + Portable Scalar + Deterministic Multi-Threaded
 * Verification, Full-Signature SHA-256 Digest KAT Parity, Exact-Op Audit, Cache & Matched 32B/73B Benchmark
 */
#define _POSIX_C_SOURCE 200809L
#include "bgs2p.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "test_check.h"
#include <time.h>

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

static void sort_doubles(double *a, int n) {
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            if (a[j] < a[i]) { double tmp = a[i]; a[i] = a[j]; a[j] = tmp; }
}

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

    printf("[PASS] Hash KATs (SHA-256=%s, Keccak-256, SHAKE256)\n",
           bgs_sha256_has_hw() ? "ARMv8-SHA2-HW-x4" : "Portable-Scalar");
}

static void compute_full_kat_digest(uint8_t digest[32], const BgsPublicKey *pk,
                                    uint32_t ctr, const uint8_t *sig, size_t sig_len) {
    size_t total = 2 * BGS_N + 4 + sig_len;
    uint8_t *buf = malloc(total);
    CHECK(buf);
    memcpy(buf, pk->pk_seed, BGS_N);
    memcpy(buf + BGS_N, pk->pk_root, BGS_N);
    buf[2 * BGS_N + 0] = (uint8_t)(ctr >> 24);
    buf[2 * BGS_N + 1] = (uint8_t)(ctr >> 16);
    buf[2 * BGS_N + 2] = (uint8_t)(ctr >> 8);
    buf[2 * BGS_N + 3] = (uint8_t)(ctr);
    memcpy(buf + 2 * BGS_N + 4, sig, sig_len);
    uint64_t dummy = 0;
    bgs_sha256_raw(digest, buf, total, &dummy);
    free(buf);
}

static double bench_verify_median_us(const BgsScheme *sc, const BgsPublicKey *pk,
                                     const uint8_t *msg, size_t msg_len,
                                     const uint8_t *sig, size_t sig_len, int iters) {
    for (int i = 0; i < 20; i++)
        CHECK(bgs_verify(sc, pk, msg, msg_len, sig, sig_len, NULL) == 0);
    double trials[5];
    for (int b = 0; b < 5; b++) {
        double t0 = now_ms();
        for (int it = 0; it < iters; it++)
            CHECK(bgs_verify(sc, pk, msg, msg_len, sig, sig_len, NULL) == 0);
        trials[b] = 1000.0 * (now_ms() - t0) / (double)iters;
    }
    sort_doubles(trials, 5);
    return trials[2];
}

static void run_scheme(const BgsParams *params, BgsHashKind kind, size_t expected_bytes,
                       int nthreads, int vf_iters, unsigned expected_full73, unsigned expected_full32,
                       const char *expected_full_sha256) {
    bgs_set_num_threads(nthreads);
    BgsScheme sc;
    bgs_scheme_init(&sc, params, kind);
    CHECK(sc.total_sig_bytes == expected_bytes);

    uint8_t seed48[48], opt_rand[BGS_N];
    for (int i = 0; i < 48; i++) seed48[i] = (uint8_t)(0xA5u ^ (uint8_t)(i * 17 + 3));
    for (int i = 0; i < BGS_N; i++) opt_rand[i] = (uint8_t)(0x3Cu + i);
    const char *msg73 = "Meridian Track #1: Bitcoin BIP-360 / Post-Quantum BGS-2P Reference Vector";
    size_t msg73_len = strlen(msg73);

    BgsPublicKey pk; BgsSecretKey sk; BgsMetrics m_kg, m_sg, m_vf;
    double t0 = now_ms();
    bgs_keygen(&sc, &pk, &sk, seed48, &m_kg);
    double kg_ms = now_ms() - t0;
    CHECK(m_kg.kg_ops == bgs_expected_kg_ops(&sc));

    uint8_t *sig = malloc(sc.total_sig_bytes);
    CHECK(sig);
    size_t sig_len = 0;
    double t1 = now_ms();
    int rc = bgs_sign(&sc, &sk, (const uint8_t *)msg73, msg73_len, opt_rand, sig, &sig_len, &m_sg);
    double sg_ms = now_ms() - t1;
    CHECK(rc == 0 && sig_len == expected_bytes);
    CHECK(m_sg.fts_graph_ops == bgs_expected_fts_graph_ops(&sc));

    uint8_t full_kat[32];
    compute_full_kat_digest(full_kat, &pk, m_sg.fts_ctr_used, sig, sig_len);
    if (expected_full_sha256) {
        CHECK(strlen(expected_full_sha256) == 64);
        uint8_t exp_kat[32];
        hex_to_bytes(exp_kat, expected_full_sha256, 32);
        CHECK(memcmp(full_kat, exp_kat, 32) == 0);
    }

    rc = bgs_verify(&sc, &pk, (const uint8_t *)msg73, msg73_len, sig, sig_len, &m_vf);
    CHECK(rc == 0);
    CHECK(m_vf.fts_verify_ops == bgs_expected_fts_verify_ops(&sc));
    CHECK(m_vf.ht_verify_ops  == bgs_expected_ht_verify_ops(&sc));
    const unsigned long long setup_ops = (kind == BGS_HASH_SHA256);
    CHECK(m_vf.verify_ops + setup_ops == expected_full73);

    double vf73_us = bench_verify_median_us(&sc, &pk, (const uint8_t *)msg73, msg73_len, sig, sig_len, vf_iters);

    double vf32_us = 0.0;
    BgsMetrics m_vf32;
    if (expected_full32) {
        uint8_t msg32[32];
        for (int i = 0; i < 32; i++) msg32[i] = (uint8_t)(0x42u + i * 7);
        uint8_t *sig32 = malloc(sc.total_sig_bytes);
        CHECK(sig32);
        size_t sig32_len = 0;
        CHECK(bgs_sign(&sc, &sk, msg32, 32, opt_rand, sig32, &sig32_len, NULL) == 0);
        CHECK(sig32_len == expected_bytes);
        rc = bgs_verify(&sc, &pk, msg32, sizeof(msg32), sig32, sig32_len, &m_vf32);
        CHECK(rc == 0);
        CHECK(m_vf32.verify_ops + setup_ops == expected_full32);
        vf32_us = bench_verify_median_us(&sc, &pk, msg32, 32, sig32, sig32_len, vf_iters);
        free(sig32);
    }

    const char *hname = (kind == BGS_HASH_SHA256) ? (bgs_sha256_has_hw() ? "SHA2-HW " : "SHA2-SC ") : "Keccak  ";
    const char *unit = (kind == BGS_HASH_SHA256) ? "SHA-256 compressions" : "Keccak permutations";
    printf("  %-33s [%s %2dT] %4zu B | KG:%6.2fms | SG:%7.2fms | VF73:%5.2fus",
           params->name, hname, nthreads, sig_len, kg_ms, sg_ms, vf73_us);
    if (expected_full32) {
        printf(" VF32:%5.2fus", vf32_us);
    }
    printf(" | %s: fts=%llu ht=%llu full73=%llu", unit,
           (unsigned long long)m_vf.fts_verify_ops, (unsigned long long)m_vf.ht_verify_ops,
           (unsigned long long)m_vf.verify_ops + setup_ops);
    if (expected_full32) printf(" full32=%llu", (unsigned long long)m_vf32.verify_ops + setup_ops);
    printf(" | FULL-KAT=OK\n");
    if (!expected_full_sha256) {
        printf("      FULL_KAT_SHA256="); print_hex(full_kat, 32); printf("\n");
    }
    free(sig);
}

static void bench_4096_cache_modes(const BgsParams *p_q40_4k, int nthreads) {
    if (!bgs_sha256_has_hw()) return;
    bgs_set_num_threads(nthreads);
    BgsScheme sc;
    bgs_scheme_init(&sc, p_q40_4k, BGS_HASH_SHA256);

    uint8_t seed48[48];
    for (int i = 0; i < 48; i++) seed48[i] = (uint8_t)(0xA5u ^ (uint8_t)(i * 17 + 3));
    BgsPublicKey pk; BgsSecretKey sk;
    bgs_keygen(&sc, &pk, &sk, seed48, NULL);

    BgsSignerCache c_top, c_mid;
    double t0 = now_ms();
    CHECK(bgs_cache_init(&sc, &sk, BGS_CACHE_TOP_ONLY, &c_top, NULL) == 0);
    double init_top_ms = now_ms() - t0;

    t0 = now_ms();
    CHECK(bgs_cache_init(&sc, &sk, BGS_CACHE_TOP_MID, &c_mid, NULL) == 0);
    double init_mid_ms = now_ms() - t0;

    enum { NMSG = 24, NMODES = 3 };
    const int orders[6][NMODES] = {{0,1,2}, {1,2,0}, {2,0,1}, {2,1,0}, {1,0,2}, {0,2,1}};
    BgsSignerCache *caches[NMODES] = {NULL, &c_top, &c_mid};
    uint8_t *sig[NMODES];
    double elapsed[NMODES][NMSG];
    for (int i = 0; i < NMODES; ++i) {
        sig[i] = malloc(sc.total_sig_bytes);
        CHECK(sig[i]);
    }
    for (int m = 0; m < NMSG; m++) {
        uint8_t msg[32], rand_m[BGS_N];
        for (int i = 0; i < 32; i++) msg[i] = (uint8_t)(0x10u + m * 13 + i * 5);
        for (int i = 0; i < BGS_N; i++) rand_m[i] = (uint8_t)(0x70u + m * 3 + i);
        BgsMetrics metrics[NMODES];
        for (int j = 0; j < NMODES; ++j) {
            int i = orders[m % 6][j];
            size_t length = 0;
            double start = now_ms();
            int rc = bgs_sign_cached(&sc, &sk, caches[i], msg, sizeof(msg), rand_m,
                                     sig[i], &length, &metrics[i]);
            elapsed[i][m] = now_ms() - start;
            CHECK(rc == 0 && length == sc.total_sig_bytes);
        }
        CHECK(memcmp(sig[0], sig[1], sc.total_sig_bytes) == 0);
        CHECK(memcmp(sig[0], sig[2], sc.total_sig_bytes) == 0);
        CHECK(metrics[0].ht_sign_ops - metrics[1].ht_sign_ops == 533996ULL);
        CHECK(metrics[0].ht_sign_ops - metrics[2].ht_sign_ops == 1067992ULL);
        CHECK(bgs_verify(&sc, &pk, msg, sizeof(msg), sig[2], sc.total_sig_bytes, NULL) == 0);
    }

    const char *names[NMODES] = {"NONE", "TOP_ONLY", "TOP_MID"};
    const double init_ms[NMODES] = {0.0, init_top_ms, init_mid_ms};
    printf("\n  [CACHE BENCH 4096 B, %2dT, %d distinct 32B messages, balanced order]\n", nthreads, NMSG);
    for (int i = 0; i < NMODES; ++i) {
        sort_doubles(elapsed[i], NMSG);
        double median_ms = (elapsed[i][NMSG / 2 - 1] + elapsed[i][NMSG / 2]) / 2;
        printf("    %-8s (node bytes=%zu, heap bytes=%zu, init=%.1fms): median SG = %.2fms\n",
               names[i], bgs_cache_bytes_allocated(caches[i]), bgs_cache_storage_bytes(caches[i]),
               init_ms[i], median_ms);
        free(sig[i]);
    }
    bgs_cache_free(&c_top);
    bgs_cache_free(&c_mid);
}

int main(int argc, char **argv) {
    int nt = (argc > 1) ? atoi(argv[1]) : 1;
    printf("==========================================================================================================================\n");
    printf("MERIDIAN BENCHMARK (%s, threads=%d) — FULL-BYTE SHA-256 KAT & MATCHED 32B/73B TIMING\n",
           bgs_sha256_has_hw() ? "ARMv8 SHA-2 HARDWARE (4-LANE INTERLEAVED)" : "PORTABLE SCALAR C99", nt);
    printf("==========================================================================================================================\n");
    test_hash_kats();

    BgsParams p_128f = {
        .name = "128f BGS-5 Compact FTS (1828 B)", .h = 66, .d = 0, .w = 16, .swn = 240,
        .K = 6, .L = 2, .r = 5, .b = 2, .u = 2, .c = {1,1,2}, .E = 2,
        .weights = {1,1,1}, .use_pairs = 1, .delta = (1ULL << 32)
    };
    BgsParams p_128s = {
        .name = "128s BGS-1 Tilted FTS (1012 B)", .h = 63, .d = 0, .w = 16, .swn = 240,
        .K = 1, .L = 5, .r = 10, .b = 0, .u = 3, .c = {1,2,3,4,4,6}, .E = 9,
        .weights = {2,3,4,4,4,4}, .use_pairs = 0, .delta = 1310720ULL
    };
    BgsParams p_q40_4k_3sb = {
        .name = "Q=2^40 K=2 BGS-1 3sb (4096 B)", .h = 30, .d = 3, .w = 16, .swn = 240,
        .K = 2, .L = 4, .r = 11, .b = 6, .u = 3, .c = {1,2,2,1,2}, .E = 3,
        .weights = {1,3,4,4,4}, .use_pairs = 0, .delta = 41984ULL
    };
    BgsParams p_q40_4k = {
        .name = "Q=2^40 K=2 BGS-1 d40960 (4096 B)", .h = 30, .d = 3, .w = 16, .swn = 240,
        .K = 2, .L = 4, .r = 11, .b = 6, .u = 3, .c = {1,2,2,1,2}, .E = 3,
        .weights = {1,3,4,4,4}, .use_pairs = 0, .delta = 40960ULL
    };
    BgsParams p_q40_4112 = {
        .name = "Q=2^40 K=1 BGS-1+5 (4112 B)", .h = 30, .d = 3, .w = 16, .swn = 240,
        .K = 1, .L = 4, .r = 24, .b = 6, .u = 3, .c = {0,1,1,1,2}, .E = 2,
        .weights = {1,2,3,4,4}, .use_pairs = 1, .delta = 24832ULL
    };
    BgsParams p_q40 = {
        .name = "Q=2^40 BGS-5 RepBnd (4128 B)", .h = 30, .d = 3, .w = 16, .swn = 240,
        .K = 1, .L = 4, .r = 24, .b = 6, .u = 4, .c = {0,1,1,1,2}, .E = 2,
        .weights = {1,1,1,1,1}, .use_pairs = 1, .delta = 32768ULL
    };
    const BgsParams p_q40_low_verify = {
        .name = "Q=2^40 tilted low verify (1071 ops)", .h = 30, .d = 3, .w = 16, .swn = 240,
        .K = 2, .L = 4, .r = 11, .b = 6, .u = 3, .c = {0,1,1,2,2}, .E = 3,
        .weights = {1,5,6,6,6}, .delta = 24832u
    };
    BgsParams p_q20_sub2k = {
        .name = "Q=2^20 BGS-2P Sub2KiB (2044 B)", .h = 20, .d = 2, .w = 16, .swn = 240,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 6, .c = {6,6,7,7,8,8,9,11}, .E = 22,
        .cb = {16,16,16,16}, .Eb = 32, .cu = {10,10,10,10,10,10}, .Eu = 30,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 176ULL
    };
    BgsParams p_q24_2108 = {
        .name = "Q=2^24 BGS-2P MinSize (2108 B)", .h = 24, .d = 2, .w = 16, .swn = 240,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 6, .c = {6,6,7,7,8,8,9,11}, .E = 22,
        .cb = {16,16,16,16}, .Eb = 32, .cu = {10,10,10,10,10,10}, .Eu = 30,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 176ULL
    };
    BgsParams p_q28_2172 = {
        .name = "Q=2^28 BGS-2P MinSize (2172 B)", .h = 28, .d = 2, .w = 16, .swn = 240,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 6, .c = {6,6,7,7,8,8,9,11}, .E = 22,
        .cb = {16,16,16,16}, .Eb = 32, .cu = {10,10,10,10,10,10}, .Eu = 30,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 176ULL
    };
    BgsParams p_q20 = {
        .name = "Q=2^20 BGS-2P Low-VF (2060 B)", .h = 22, .d = 2, .w = 16, .swn = 240,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 5, .c = {5,5,6,6,6,7,7,9}, .E = 17,
        .cb = {8,8,8,8}, .Eb = 16, .cu = {6,6,6,6,6}, .Eu = 15,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 160ULL
    };
    BgsParams p_q24 = {
        .name = "Q=2^24 BGS-2P Low-VF (2124 B)", .h = 26, .d = 2, .w = 16, .swn = 240,
        .K = 1, .L = 7, .r = 4, .b = 4, .u = 5, .c = {5,5,6,6,6,7,7,9}, .E = 17,
        .cb = {8,8,8,8}, .Eb = 16, .cu = {6,6,6,6,6}, .Eu = 15,
        .weights = {1,1,1,1,1,1,1,1}, .use_pairs = 0, .delta = 160ULL
    };

    run_scheme(&p_128f,       BGS_HASH_SHA256,    1828, nt, 400, 246, 0,
               "754c498ae0487293f2e7d6779b1b0004b5b505f41c4f102e4d025fca4df7017f");
    run_scheme(&p_128s,       BGS_HASH_SHA256,    1012, nt, 400, 301, 0,
               "957e69d60062fb8bdad535d2f7e4c49d83dbb797e993ee01ba9bbe9d15fc63e5");
    run_scheme(&p_q40_4k_3sb, BGS_HASH_SHA256,    4096, nt, 300, 1114, 1113,
               "dee808bc31f7ab6ca023e791b0edb2fe4431282949f36a98800e642819a9af45");
    run_scheme(&p_q40_4k,     BGS_HASH_SHA256,    4096, nt, 300, 1114, 0,
               "dee808bc31f7ab6ca023e791b0edb2fe4431282949f36a98800e642819a9af45");
    run_scheme(&p_q40_low_verify, BGS_HASH_SHA256,   4096, nt, 300, 1071, 1070,
               "1f92529d176782bafb2048221bc5c022e0408a1d32cbf553751963e9b8bdc0d3");
    run_scheme(&p_q40_4112,   BGS_HASH_SHA256,    4112, nt, 300, 1036, 0,
               "7e2e1173e5205faee06aec0b313e89edb167c2eb52f9d4ee040348ef0dc2f4a1");
    run_scheme(&p_q40,        BGS_HASH_SHA256,    4128, nt, 300, 1036, 0,
               "2ae63a5c47435d09548e2a7001b919bdfe813779d5654eef9d320c0d11c733db");
    run_scheme(&p_q20_sub2k,  BGS_HASH_SHA256,    2044, nt, 300, 1046, 1045,
               "429f9175a72206619fb40c7fda5a3371088b1651c551fc02f72eb1b62865fb0e");
    run_scheme(&p_q24_2108,   BGS_HASH_SHA256,    2108, nt, 300, 1050, 1049,
               "d39c4970130ec571e1141414f02f8525bf6303548d3f3a8ff179c21ae23b8fb1");
    run_scheme(&p_q28_2172,   BGS_HASH_SHA256,    2172, nt, 300, 1054, 1053,
               "2b6597c168445c79159a0fb6c18fe023852ff9e603ab7fa9f19db3da64c1aeb0");
    run_scheme(&p_q20,        BGS_HASH_SHA256,    2060, nt, 300, 898, 897,
               "ad7951acd225942b090ef74d94e4b205d67a01929a6b4425f198e36ee38a9529");
    run_scheme(&p_q24,        BGS_HASH_SHA256,    2124, nt, 300, 902, 901,
               "7cbd5cfdb800ea7c51d41437f04c43ea443a998a2a6dd8833219cf3dee7693ff");
    run_scheme(&p_q40_4k_3sb, BGS_HASH_KECCAK256, 4096, nt, 100, 1099, 1099,
               "22b390f82b47aced3fa745d7484756921fba567e1ec21e2965f43402632cfbae");
    run_scheme(&p_q24_2108,   BGS_HASH_KECCAK256, 2108, nt, 100, 1039, 0,
               "42b85cb1cc248ab0a7dcdc62114d66925edcd62cc8936b11e3315031c2fd424c");

    bench_4096_cache_modes(&p_q40_4k_3sb, nt);

    printf("ALL FULL-SIGNATURE KAT ASSERTIONS PASSED (%d THREADS, %s)!\n",
           nt, bgs_sha256_has_hw() ? "ARMv8 SHA-2 HW" : "SCALAR");
    return 0;
}
