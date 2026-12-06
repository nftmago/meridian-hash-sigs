/*
 * Self-contained FIPS 180-4 SHA-256 with:
 *  - Optional ARMv8 Crypto Extension hardware SHA-256 acceleration (<arm_neon.h>)
 *    auto-enabled when __ARM_FEATURE_CRYPTO is defined (override with -DBGS_FORCE_SCALAR)
 *  - 2-lane and 4-lane interleaved SHA-256 compression for ARMv8 pipeline saturation
 *  - FIPS 205 PK.seed midstate caching (TH1 / TH2 / PRF = literally 1 compression!)
 *  - Exact 64-byte compression block counting
 */
#include "hash_backend.h"
#include <string.h>

#if defined(__ARM_FEATURE_CRYPTO) && !defined(BGS_FORCE_SCALAR)
#include <arm_neon.h>
#define BGS_USE_ARM_SHA2 1
#else
#define BGS_USE_ARM_SHA2 0
#endif

static const uint32_t SHA256_K[64] = {
    0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
    0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
    0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
    0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
    0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
    0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
    0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
    0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
};

static const uint32_t SHA256_IV[8] = {
    0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
    0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u
};

int bgs_sha256_has_hw(void) { return BGS_USE_ARM_SHA2; }

#if BGS_USE_ARM_SHA2

static inline void sha256_compress(uint32_t st[8], const uint8_t blk[64]) {
    uint32x4_t abcd = vld1q_u32(st);
    uint32x4_t efgh = vld1q_u32(st + 4);
    uint32x4_t abcd_save = abcd;
    uint32x4_t efgh_save = efgh;

    uint32x4_t m0 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(blk + 0)));
    uint32x4_t m1 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(blk + 16)));
    uint32x4_t m2 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(blk + 32)));
    uint32x4_t m3 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(blk + 48)));

    uint32x4_t tmp, wk;

    #define SHA256_4R_SU(M0, M1, M2, M3, IDX) do {                      \
        wk = vaddq_u32((M0), vld1q_u32(SHA256_K + (IDX)));              \
        tmp = abcd;                                                     \
        abcd = vsha256hq_u32(abcd, efgh, wk);                           \
        efgh = vsha256h2q_u32(efgh, tmp, wk);                          \
        (M0) = vsha256su1q_u32(vsha256su0q_u32((M0), (M1)), (M2), (M3));\
    } while (0)

    #define SHA256_4R_NO(M0, IDX) do {                                  \
        wk = vaddq_u32((M0), vld1q_u32(SHA256_K + (IDX)));              \
        tmp = abcd;                                                     \
        abcd = vsha256hq_u32(abcd, efgh, wk);                           \
        efgh = vsha256h2q_u32(efgh, tmp, wk);                          \
    } while (0)

    SHA256_4R_SU(m0, m1, m2, m3,  0);
    SHA256_4R_SU(m1, m2, m3, m0,  4);
    SHA256_4R_SU(m2, m3, m0, m1,  8);
    SHA256_4R_SU(m3, m0, m1, m2, 12);

    SHA256_4R_SU(m0, m1, m2, m3, 16);
    SHA256_4R_SU(m1, m2, m3, m0, 20);
    SHA256_4R_SU(m2, m3, m0, m1, 24);
    SHA256_4R_SU(m3, m0, m1, m2, 28);

    SHA256_4R_SU(m0, m1, m2, m3, 32);
    SHA256_4R_SU(m1, m2, m3, m0, 36);
    SHA256_4R_SU(m2, m3, m0, m1, 40);
    SHA256_4R_SU(m3, m0, m1, m2, 44);

    SHA256_4R_NO(m0, 48);
    SHA256_4R_NO(m1, 52);
    SHA256_4R_NO(m2, 56);
    SHA256_4R_NO(m3, 60);

    #undef SHA256_4R_SU
    #undef SHA256_4R_NO

    vst1q_u32(st,     vaddq_u32(abcd, abcd_save));
    vst1q_u32(st + 4, vaddq_u32(efgh, efgh_save));
}

/* Single-lane compression returning only the first 16 big-endian bytes (st[0..3]). */
static inline void sha256_compress_x1_trunc16(const uint32_t iv[8],
                                              uint8_t out[16], const uint8_t blk[64]) {
    uint32x4_t iv0  = vld1q_u32(iv);
    uint32x4_t abcd = iv0;
    uint32x4_t efgh = vld1q_u32(iv + 4);

    uint32x4_t m0 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(blk + 0)));
    uint32x4_t m1 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(blk + 16)));
    uint32x4_t m2 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(blk + 32)));
    uint32x4_t m3 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(blk + 48)));

    uint32x4_t tmp, wk;

    #define S1_4R_SU(M0, M1, M2, M3, IDX) do {                          \
        wk = vaddq_u32((M0), vld1q_u32(SHA256_K + (IDX)));              \
        tmp = abcd;                                                     \
        abcd = vsha256hq_u32(abcd, efgh, wk);                           \
        efgh = vsha256h2q_u32(efgh, tmp, wk);                          \
        (M0) = vsha256su1q_u32(vsha256su0q_u32((M0), (M1)), (M2), (M3));\
    } while (0)

    #define S1_4R_NO(M0, IDX) do {                                      \
        wk = vaddq_u32((M0), vld1q_u32(SHA256_K + (IDX)));              \
        tmp = abcd;                                                     \
        abcd = vsha256hq_u32(abcd, efgh, wk);                           \
        efgh = vsha256h2q_u32(efgh, tmp, wk);                          \
    } while (0)

    S1_4R_SU(m0, m1, m2, m3,  0); S1_4R_SU(m1, m2, m3, m0,  4);
    S1_4R_SU(m2, m3, m0, m1,  8); S1_4R_SU(m3, m0, m1, m2, 12);
    S1_4R_SU(m0, m1, m2, m3, 16); S1_4R_SU(m1, m2, m3, m0, 20);
    S1_4R_SU(m2, m3, m0, m1, 24); S1_4R_SU(m3, m0, m1, m2, 28);
    S1_4R_SU(m0, m1, m2, m3, 32); S1_4R_SU(m1, m2, m3, m0, 36);
    S1_4R_SU(m2, m3, m0, m1, 40); S1_4R_SU(m3, m0, m1, m2, 44);
    S1_4R_NO(m0, 48); S1_4R_NO(m1, 52); S1_4R_NO(m2, 56);
    /* Final 4 rounds: only abcd is needed for the 16-byte truncated output */
    wk = vaddq_u32(m3, vld1q_u32(SHA256_K + 60));
    abcd = vsha256hq_u32(abcd, efgh, wk);

    #undef S1_4R_SU
    #undef S1_4R_NO

    abcd = vaddq_u32(abcd, iv0);
    vst1q_u8(out, vrev32q_u8(vreinterpretq_u8_u32(abcd)));
}

#if defined(__GNUC__) || defined(__clang__)
#define BGS_ALWAYS_INLINE static inline __attribute__((always_inline))
#else
#define BGS_ALWAYS_INLINE static inline
#endif

/* Core 2-lane SHA-256 compression body operating directly on message word vectors.
   Returns st[0..3] in host-endian uint32x4_t via *out0, *out1. */
BGS_ALWAYS_INLINE void sha256_core_x2_words(uint32x4_t iv0, uint32x4_t iv1,
                                        uint32x4_t w00, uint32x4_t w01, uint32x4_t w02, uint32x4_t w03,
                                        uint32x4_t w10, uint32x4_t w11, uint32x4_t w12, uint32x4_t w13,
                                        uint32x4_t *out0, uint32x4_t *out1) {
    uint32x4_t a0 = iv0, e0 = iv1;
    uint32x4_t a1 = iv0, e1 = iv1;
    uint32x4_t kv, wk0, wk1, tmp;

    #define S2_4R_SU(M00,M10, M01,M11, M02,M12, M03,M13, IDX) do {            \
        kv  = vld1q_u32(SHA256_K + (IDX));                                    \
        wk0 = vaddq_u32((M00), kv);                                           \
        wk1 = vaddq_u32((M10), kv);                                           \
        tmp = a0; a0 = vsha256hq_u32(a0, e0, wk0); e0 = vsha256h2q_u32(e0, tmp, wk0); \
        tmp = a1; a1 = vsha256hq_u32(a1, e1, wk1); e1 = vsha256h2q_u32(e1, tmp, wk1); \
        (M00) = vsha256su0q_u32((M00), (M01));                                \
        (M10) = vsha256su0q_u32((M10), (M11));                                \
        (M00) = vsha256su1q_u32((M00), (M02), (M03));                         \
        (M10) = vsha256su1q_u32((M10), (M12), (M13));                         \
    } while (0)

    #define S2_4R_NO(M00,M10, IDX) do {                                       \
        kv  = vld1q_u32(SHA256_K + (IDX));                                    \
        wk0 = vaddq_u32((M00), kv);                                           \
        wk1 = vaddq_u32((M10), kv);                                           \
        tmp = a0; a0 = vsha256hq_u32(a0, e0, wk0); e0 = vsha256h2q_u32(e0, tmp, wk0); \
        tmp = a1; a1 = vsha256hq_u32(a1, e1, wk1); e1 = vsha256h2q_u32(e1, tmp, wk1); \
    } while (0)

    S2_4R_SU(w00,w10, w01,w11, w02,w12, w03,w13,  0);
    S2_4R_SU(w01,w11, w02,w12, w03,w13, w00,w10,  4);
    S2_4R_SU(w02,w12, w03,w13, w00,w10, w01,w11,  8);
    S2_4R_SU(w03,w13, w00,w10, w01,w11, w02,w12, 12);

    S2_4R_SU(w00,w10, w01,w11, w02,w12, w03,w13, 16);
    S2_4R_SU(w01,w11, w02,w12, w03,w13, w00,w10, 20);
    S2_4R_SU(w02,w12, w03,w13, w00,w10, w01,w11, 24);
    S2_4R_SU(w03,w13, w00,w10, w01,w11, w02,w12, 28);

    S2_4R_SU(w00,w10, w01,w11, w02,w12, w03,w13, 32);
    S2_4R_SU(w01,w11, w02,w12, w03,w13, w00,w10, 36);
    S2_4R_SU(w02,w12, w03,w13, w00,w10, w01,w11, 40);
    S2_4R_SU(w03,w13, w00,w10, w01,w11, w02,w12, 44);

    S2_4R_NO(w00,w10, 48);
    S2_4R_NO(w01,w11, 52);
    S2_4R_NO(w02,w12, 56);

    kv  = vld1q_u32(SHA256_K + 60);
    wk0 = vaddq_u32(w03, kv);
    wk1 = vaddq_u32(w13, kv);
    a0  = vsha256hq_u32(a0, e0, wk0);
    a1  = vsha256hq_u32(a1, e1, wk1);

    #undef S2_4R_SU
    #undef S2_4R_NO

    *out0 = vaddq_u32(a0, iv0);
    *out1 = vaddq_u32(a1, iv0);
}

/* Core 4-lane SHA-256 compression body operating directly on message word vectors.
   Uses 25 persistent NEON regs (4*a + 4*e + 16*w + 1*iv0) + 4 temps = 29 <= 32 regs. */
BGS_ALWAYS_INLINE void sha256_core_x4_words(uint32x4_t iv0, uint32x4_t iv1,
                                        uint32x4_t w00, uint32x4_t w01, uint32x4_t w02, uint32x4_t w03,
                                        uint32x4_t w10, uint32x4_t w11, uint32x4_t w12, uint32x4_t w13,
                                        uint32x4_t w20, uint32x4_t w21, uint32x4_t w22, uint32x4_t w23,
                                        uint32x4_t w30, uint32x4_t w31, uint32x4_t w32, uint32x4_t w33,
                                        uint32x4_t *out0, uint32x4_t *out1,
                                        uint32x4_t *out2, uint32x4_t *out3) {
    uint32x4_t a0 = iv0, e0 = iv1;
    uint32x4_t a1 = iv0, e1 = iv1;
    uint32x4_t a2 = iv0, e2 = iv1;
    uint32x4_t a3 = iv0, e3 = iv1;
    uint32x4_t kv, wk0, wk1, tmp;

    #define S4_4R_SU(M00,M10,M20,M30, M01,M11,M21,M31, M02,M12,M22,M32, M03,M13,M23,M33, IDX) do { \
        kv  = vld1q_u32(SHA256_K + (IDX));                                                         \
        wk0 = vaddq_u32((M00), kv); tmp = a0; a0 = vsha256hq_u32(a0, e0, wk0); e0 = vsha256h2q_u32(e0, tmp, wk0); \
        wk1 = vaddq_u32((M10), kv); tmp = a1; a1 = vsha256hq_u32(a1, e1, wk1); e1 = vsha256h2q_u32(e1, tmp, wk1); \
        wk0 = vaddq_u32((M20), kv); tmp = a2; a2 = vsha256hq_u32(a2, e2, wk0); e2 = vsha256h2q_u32(e2, tmp, wk0); \
        wk1 = vaddq_u32((M30), kv); tmp = a3; a3 = vsha256hq_u32(a3, e3, wk1); e3 = vsha256h2q_u32(e3, tmp, wk1); \
        (M00) = vsha256su0q_u32((M00), (M01));                                                     \
        (M10) = vsha256su0q_u32((M10), (M11));                                                     \
        (M20) = vsha256su0q_u32((M20), (M21));                                                     \
        (M30) = vsha256su0q_u32((M30), (M31));                                                     \
        (M00) = vsha256su1q_u32((M00), (M02), (M03));                                              \
        (M10) = vsha256su1q_u32((M10), (M12), (M13));                                              \
        (M20) = vsha256su1q_u32((M20), (M22), (M23));                                              \
        (M30) = vsha256su1q_u32((M30), (M32), (M33));                                              \
    } while (0)

    #define S4_4R_NO(M00,M10,M20,M30, IDX) do {                                                    \
        kv  = vld1q_u32(SHA256_K + (IDX));                                                         \
        wk0 = vaddq_u32((M00), kv); tmp = a0; a0 = vsha256hq_u32(a0, e0, wk0); e0 = vsha256h2q_u32(e0, tmp, wk0); \
        wk1 = vaddq_u32((M10), kv); tmp = a1; a1 = vsha256hq_u32(a1, e1, wk1); e1 = vsha256h2q_u32(e1, tmp, wk1); \
        wk0 = vaddq_u32((M20), kv); tmp = a2; a2 = vsha256hq_u32(a2, e2, wk0); e2 = vsha256h2q_u32(e2, tmp, wk0); \
        wk1 = vaddq_u32((M30), kv); tmp = a3; a3 = vsha256hq_u32(a3, e3, wk1); e3 = vsha256h2q_u32(e3, tmp, wk1); \
    } while (0)

    S4_4R_SU(w00,w10,w20,w30, w01,w11,w21,w31, w02,w12,w22,w32, w03,w13,w23,w33,  0);
    S4_4R_SU(w01,w11,w21,w31, w02,w12,w22,w32, w03,w13,w23,w33, w00,w10,w20,w30,  4);
    S4_4R_SU(w02,w12,w22,w32, w03,w13,w23,w33, w00,w10,w20,w30, w01,w11,w21,w31,  8);
    S4_4R_SU(w03,w13,w23,w33, w00,w10,w20,w30, w01,w11,w21,w31, w02,w12,w22,w32, 12);

    S4_4R_SU(w00,w10,w20,w30, w01,w11,w21,w31, w02,w12,w22,w32, w03,w13,w23,w33, 16);
    S4_4R_SU(w01,w11,w21,w31, w02,w12,w22,w32, w03,w13,w23,w33, w00,w10,w20,w30, 20);
    S4_4R_SU(w02,w12,w22,w32, w03,w13,w23,w33, w00,w10,w20,w30, w01,w11,w21,w31, 24);
    S4_4R_SU(w03,w13,w23,w33, w00,w10,w20,w30, w01,w11,w21,w31, w02,w12,w22,w32, 28);

    S4_4R_SU(w00,w10,w20,w30, w01,w11,w21,w31, w02,w12,w22,w32, w03,w13,w23,w33, 32);
    S4_4R_SU(w01,w11,w21,w31, w02,w12,w22,w32, w03,w13,w23,w33, w00,w10,w20,w30, 36);
    S4_4R_SU(w02,w12,w22,w32, w03,w13,w23,w33, w00,w10,w20,w30, w01,w11,w21,w31, 40);
    S4_4R_SU(w03,w13,w23,w33, w00,w10,w20,w30, w01,w11,w21,w31, w02,w12,w22,w32, 44);

    S4_4R_NO(w00,w10,w20,w30, 48);
    S4_4R_NO(w01,w11,w21,w31, 52);
    S4_4R_NO(w02,w12,w22,w32, 56);

    kv  = vld1q_u32(SHA256_K + 60);
    wk0 = vaddq_u32(w03, kv); a0 = vsha256hq_u32(a0, e0, wk0);
    wk1 = vaddq_u32(w13, kv); a1 = vsha256hq_u32(a1, e1, wk1);
    wk0 = vaddq_u32(w23, kv); a2 = vsha256hq_u32(a2, e2, wk0);
    wk1 = vaddq_u32(w33, kv); a3 = vsha256hq_u32(a3, e3, wk1);

    #undef S4_4R_SU
    #undef S4_4R_NO

    *out0 = vaddq_u32(a0, iv0);
    *out1 = vaddq_u32(a1, iv0);
    *out2 = vaddq_u32(a2, iv0);
    *out3 = vaddq_u32(a3, iv0);
}

static inline void sha256_compress_x2_trunc16(const uint32_t iv[8],
                                              uint8_t *out0, uint8_t *out1,
                                              const uint8_t *b0, const uint8_t *b1) {
    uint32x4_t a0, a1;
    sha256_core_x2_words(vld1q_u32(iv), vld1q_u32(iv + 4),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b0 +  0))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b0 + 16))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b0 + 32))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b0 + 48))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b1 +  0))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b1 + 16))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b1 + 32))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b1 + 48))),
                         &a0, &a1);
    vst1q_u8(out0, vrev32q_u8(vreinterpretq_u8_u32(a0)));
    vst1q_u8(out1, vrev32q_u8(vreinterpretq_u8_u32(a1)));
}

static inline void sha256_compress_x4_trunc16(const uint32_t iv[8],
                                              uint8_t *out0, uint8_t *out1,
                                              uint8_t *out2, uint8_t *out3,
                                              const uint8_t *b0, const uint8_t *b1,
                                              const uint8_t *b2, const uint8_t *b3) {
    uint32x4_t a0, a1, a2, a3;
    sha256_core_x4_words(vld1q_u32(iv), vld1q_u32(iv + 4),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b0 +  0))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b0 + 16))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b0 + 32))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b0 + 48))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b1 +  0))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b1 + 16))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b1 + 32))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b1 + 48))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b2 +  0))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b2 + 16))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b2 + 32))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b2 + 48))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b3 +  0))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b3 + 16))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b3 + 32))),
                         vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b3 + 48))),
                         &a0, &a1, &a2, &a3);
    vst1q_u8(out0, vrev32q_u8(vreinterpretq_u8_u32(a0)));
    vst1q_u8(out1, vrev32q_u8(vreinterpretq_u8_u32(a1)));
    vst1q_u8(out2, vrev32q_u8(vreinterpretq_u8_u32(a2)));
    vst1q_u8(out3, vrev32q_u8(vreinterpretq_u8_u32(a3)));
}

#else

static inline uint32_t rotr32(uint32_t x, unsigned n) { return (x >> n) | (x << (32 - n)); }

static void sha256_compress(uint32_t st[8], const uint8_t blk[64]) {
    uint32_t w[64];
    for (int i = 0; i < 16; i++) w[i] = load_be32(blk + 4 * i);
    for (int i = 16; i < 64; i++) {
        uint32_t s0 = rotr32(w[i - 15], 7) ^ rotr32(w[i - 15], 18) ^ (w[i - 15] >> 3);
        uint32_t s1 = rotr32(w[i - 2], 17) ^ rotr32(w[i - 2], 19) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    uint32_t a = st[0], b = st[1], c = st[2], d = st[3];
    uint32_t e = st[4], f = st[5], g = st[6], h = st[7];
    for (int i = 0; i < 64; i++) {
        uint32_t S1 = rotr32(e, 6) ^ rotr32(e, 11) ^ rotr32(e, 25);
        uint32_t ch = (e & f) ^ ((~e) & g);
        uint32_t t1 = h + S1 + ch + SHA256_K[i] + w[i];
        uint32_t S0 = rotr32(a, 2) ^ rotr32(a, 13) ^ rotr32(a, 22);
        uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = S0 + maj;
        h = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    st[0] += a; st[1] += b; st[2] += c; st[3] += d;
    st[4] += e; st[5] += f; st[6] += g; st[7] += h;
}

static inline void sha256_compress_x1_trunc16(const uint32_t iv[8],
                                              uint8_t out[16], const uint8_t blk[64]) {
    uint32_t st[8];
    memcpy(st, iv, 32);
    sha256_compress(st, blk);
    for (int i = 0; i < 4; i++) store_be32(out + 4 * i, st[i]);
}

static inline void sha256_compress_x2_trunc16(const uint32_t iv[8],
                                              uint8_t *out0, uint8_t *out1,
                                              const uint8_t *b0, const uint8_t *b1) {
    sha256_compress_x1_trunc16(iv, out0, b0);
    sha256_compress_x1_trunc16(iv, out1, b1);
}

static inline void sha256_compress_x4_trunc16(const uint32_t iv[8],
                                              uint8_t *out0, uint8_t *out1,
                                              uint8_t *out2, uint8_t *out3,
                                              const uint8_t *b0, const uint8_t *b1,
                                              const uint8_t *b2, const uint8_t *b3) {
    sha256_compress_x1_trunc16(iv, out0, b0);
    sha256_compress_x1_trunc16(iv, out1, b1);
    sha256_compress_x1_trunc16(iv, out2, b2);
    sha256_compress_x1_trunc16(iv, out3, b3);
}

#endif

typedef struct {
    uint32_t st[8];
    uint8_t buf[64];
    uint64_t bitlen;
    size_t used;
    uint64_t *comp_cnt;
} Sha256State;

static void sha256_start(Sha256State *s, const uint32_t iv[8], uint64_t pre_bytes, uint64_t *cnt) {
    memcpy(s->st, iv, 32);
    s->bitlen = pre_bytes * 8ULL;
    s->used = 0;
    s->comp_cnt = cnt;
}

static void sha256_update(Sha256State *s, const uint8_t *data, size_t len) {
    s->bitlen += (uint64_t)len * 8ULL;
    while (len > 0) {
        if (s->used == 0 && len >= 64) {
            sha256_compress(s->st, data);
            if (s->comp_cnt) (*s->comp_cnt)++;
            data += 64;
            len -= 64;
        } else {
            size_t take = 64 - s->used;
            if (take > len) take = len;
            memcpy(s->buf + s->used, data, take);
            s->used += take;
            data += take;
            len -= take;
            if (s->used == 64) {
                sha256_compress(s->st, s->buf);
                if (s->comp_cnt) (*s->comp_cnt)++;
                s->used = 0;
            }
        }
    }
}

static void sha256_final(Sha256State *s, uint8_t out[32]) {
    s->buf[s->used++] = 0x80u;
    if (s->used > 56) {
        memset(s->buf + s->used, 0, 64 - s->used);
        sha256_compress(s->st, s->buf);
        if (s->comp_cnt) (*s->comp_cnt)++;
        s->used = 0;
    }
    memset(s->buf + s->used, 0, 56 - s->used);
    store_be64(s->buf + 56, s->bitlen);
    sha256_compress(s->st, s->buf);
    if (s->comp_cnt) (*s->comp_cnt)++;
    for (int i = 0; i < 8; i++) store_be32(out + 4 * i, s->st[i]);
}

void bgs_sha256_raw(uint8_t out[32], const uint8_t *msg, size_t len, uint64_t *comp_cnt) {
    Sha256State s;
    sha256_start(&s, SHA256_IV, 0, comp_cnt);
    sha256_update(&s, msg, len);
    sha256_final(&s, out);
}

void bgs_sha256_init_midstate(uint32_t mid[8], const uint8_t pk_seed[BGS_N]) {
    uint8_t blk[64];
    memset(blk, 0, 64);
    memcpy(blk, pk_seed, BGS_N);
    memcpy(mid, SHA256_IV, 32);
    sha256_compress(mid, blk);
}

void bgs_sha256_mid_hash(BgsHashCtx *ctx, uint8_t out[BGS_N], const BgsAdrs *adrs,
                         const uint8_t *in1, size_t len1, const uint8_t *in2, size_t len2) {
    size_t tot = 22 + len1 + len2;
    if (tot <= 55) {
        uint8_t blk[64];
        memcpy(blk, adrs->b, 22);
        if (len1) memcpy(blk + 22, in1, len1);
        if (len2) memcpy(blk + 22 + len1, in2, len2);
        blk[tot] = 0x80u;
        memset(blk + tot + 1, 0, 55 - tot);
        store_be64(blk + 56, (64ULL + (uint64_t)tot) * 8ULL);
        sha256_compress_x1_trunc16(ctx->sha256_mid, out, blk);
        ctx->ops_count++;
        return;
    }
    Sha256State s;
    sha256_start(&s, ctx->sha256_mid, 64, &ctx->ops_count);
    sha256_update(&s, adrs->b, 22);
    if (len1) sha256_update(&s, in1, len1);
    if (len2) sha256_update(&s, in2, len2);
    uint8_t full[32];
    sha256_final(&s, full);
    memcpy(out, full, BGS_N);
}

void bgs_sha256_enc_block_impl(BgsHashCtx *ctx, uint8_t out[BGS_N],
                               const uint8_t h_msg[32], uint32_t ctr, uint32_t blk_idx) {
    uint8_t blk[64];
    memcpy(blk, h_msg, 32);
    store_be32(blk + 32, ctr);
    store_be32(blk + 36, blk_idx);
    blk[40] = 0x80u;
    memset(blk + 41, 0, 15);
    store_be64(blk + 56, 40ULL * 8ULL);
    sha256_compress_x1_trunc16(SHA256_IV, out, blk);
    ctx->ops_count++;
}

static inline void prep_th1_block(uint8_t blk[64], const BgsAdrs *adrs, const uint8_t in[BGS_N]) {
    memcpy(blk, adrs->b, 22);
    memcpy(blk + 22, in, BGS_N);
    blk[38] = 0x80u;
    memset(blk + 39, 0, 17);
    store_be64(blk + 56, (64ULL + 38ULL) * 8ULL);
}

static inline void prep_th2_block(uint8_t blk[64], const BgsAdrs *adrs,
                                  const uint8_t left[BGS_N], const uint8_t right[BGS_N]) {
    memcpy(blk, adrs->b, 22);
    memcpy(blk + 22, left, BGS_N);
    memcpy(blk + 38, right, BGS_N);
    blk[54] = 0x80u;
    blk[55] = 0;
    store_be64(blk + 56, (64ULL + 54ULL) * 8ULL);
}

void bgs_sha256_prf_x4_impl(BgsHashCtx *ctx, uint8_t out[4][BGS_N],
                            const uint8_t sk_seed[BGS_N], const BgsAdrs adrs[4]) {
    uint8_t blk[4][64];
    for (int k = 0; k < 4; k++) prep_th1_block(blk[k], &adrs[k], sk_seed);
    sha256_compress_x4_trunc16(ctx->sha256_mid,
                               out[0], out[1], out[2], out[3],
                               blk[0], blk[1], blk[2], blk[3]);
    ctx->ops_count += 4;
}

void bgs_sha256_th1_x2_impl(BgsHashCtx *ctx, uint8_t out[2][BGS_N],
                            const BgsAdrs adrs[2], const uint8_t in[2][BGS_N]) {
    uint8_t blk[2][64];
    prep_th1_block(blk[0], &adrs[0], in[0]);
    prep_th1_block(blk[1], &adrs[1], in[1]);
    sha256_compress_x2_trunc16(ctx->sha256_mid, out[0], out[1], blk[0], blk[1]);
    ctx->ops_count += 2;
}

void bgs_sha256_th1_x4_impl(BgsHashCtx *ctx, uint8_t out[4][BGS_N],
                            const BgsAdrs adrs[4], const uint8_t in[4][BGS_N]) {
    uint8_t blk[4][64];
    for (int k = 0; k < 4; k++) prep_th1_block(blk[k], &adrs[k], in[k]);
    sha256_compress_x4_trunc16(ctx->sha256_mid,
                               out[0], out[1], out[2], out[3],
                               blk[0], blk[1], blk[2], blk[3]);
    ctx->ops_count += 4;
}

void bgs_sha256_th2_x2_impl(BgsHashCtx *ctx, uint8_t out[2][BGS_N], const BgsAdrs adrs[2],
                            const uint8_t left[2][BGS_N], const uint8_t right[2][BGS_N]) {
    uint8_t blk[2][64];
    prep_th2_block(blk[0], &adrs[0], left[0], right[0]);
    prep_th2_block(blk[1], &adrs[1], left[1], right[1]);
    sha256_compress_x2_trunc16(ctx->sha256_mid, out[0], out[1], blk[0], blk[1]);
    ctx->ops_count += 2;
}

void bgs_sha256_th2_x4_impl(BgsHashCtx *ctx, uint8_t out[4][BGS_N], const BgsAdrs adrs[4],
                            const uint8_t left[4][BGS_N], const uint8_t right[4][BGS_N]) {
    uint8_t blk[4][64];
    for (int k = 0; k < 4; k++) prep_th2_block(blk[k], &adrs[k], left[k], right[k]);
    sha256_compress_x4_trunc16(ctx->sha256_mid,
                               out[0], out[1], out[2], out[3],
                               blk[0], blk[1], blk[2], blk[3]);
    ctx->ops_count += 4;
}

void bgs_sha256_th1_chain_x2_impl(BgsHashCtx *ctx, uint8_t node[2][BGS_N],
                                  const BgsAdrs adrs_base[2],
                                  const uint32_t start_step[2], int steps) {
    if (steps <= 0) return;
#if BGS_USE_ARM_SHA2
    const uint32x4_t iv0 = vld1q_u32(ctx->sha256_mid);
    const uint32x4_t iv1 = vld1q_u32(ctx->sha256_mid + 4);
    const uint32x4_t w00 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(adrs_base[0].b)));
    const uint32x4_t w10 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(adrs_base[1].b)));
    const uint16_t tail_a[8] = { 0x8000u, 0, 0, 0, 0, 0, 0, 0 };
    const uint32_t w3_a[4]   = { 0, 0, 0, (64u + 38u) * 8u };
    const uint16x8_t tail = vld1q_u16(tail_a);
    const uint32x4_t w3   = vld1q_u32(w3_a);

    uint16_t h0_a[8] = { 0, 0, 0, 0, 0, (uint16_t)(((uint16_t)adrs_base[0].b[16] << 8) | adrs_base[0].b[17]), 0, 0 };
    uint16_t h1_a[8] = { 0, 0, 0, 0, 0, (uint16_t)(((uint16_t)adrs_base[1].b[16] << 8) | adrs_base[1].b[17]), 0, 0 };
    uint16x8_t hdr0 = vld1q_u16(h0_a);
    uint16x8_t hdr1 = vld1q_u16(h1_a);
    uint32x4_t cur0 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(node[0])));
    uint32x4_t cur1 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(node[1])));

    for (int s = 0; s < steps; s++) {
        uint32_t st0 = start_step[0] + (uint32_t)s;
        uint32_t st1 = start_step[1] + (uint32_t)s;
        hdr0 = vsetq_lane_u16((uint16_t)(st0 >> 16), hdr0, 6);
        hdr0 = vsetq_lane_u16((uint16_t)(st0),       hdr0, 7);
        hdr1 = vsetq_lane_u16((uint16_t)(st1 >> 16), hdr1, 6);
        hdr1 = vsetq_lane_u16((uint16_t)(st1),       hdr1, 7);

        uint16x8_t r0 = vrev32q_u16(vreinterpretq_u16_u32(cur0));
        uint16x8_t r1 = vrev32q_u16(vreinterpretq_u16_u32(cur1));
        uint32x4_t w01 = vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(hdr0, r0, 5)));
        uint32x4_t w02 = vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(r0, tail, 5)));
        uint32x4_t w11 = vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(hdr1, r1, 5)));
        uint32x4_t w12 = vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(r1, tail, 5)));

        sha256_core_x2_words(iv0, iv1, w00, w01, w02, w3, w10, w11, w12, w3, &cur0, &cur1);
    }
    ctx->ops_count += (uint64_t)steps * 2ULL;
    vst1q_u8(node[0], vrev32q_u8(vreinterpretq_u8_u32(cur0)));
    vst1q_u8(node[1], vrev32q_u8(vreinterpretq_u8_u32(cur1)));
#else
    uint8_t blk[2][64];
    prep_th1_block(blk[0], &adrs_base[0], node[0]);
    prep_th1_block(blk[1], &adrs_base[1], node[1]);
    for (int s = 0; s < steps; s++) {
        store_be32(blk[0] + 18, start_step[0] + (uint32_t)s);
        store_be32(blk[1] + 18, start_step[1] + (uint32_t)s);
        sha256_compress_x2_trunc16(ctx->sha256_mid,
                                   blk[0] + 22, blk[1] + 22,
                                   blk[0], blk[1]);
    }
    ctx->ops_count += (uint64_t)steps * 2ULL;
    memcpy(node[0], blk[0] + 22, BGS_N);
    memcpy(node[1], blk[1] + 22, BGS_N);
#endif
}

void bgs_sha256_th1_chain_x4_impl(BgsHashCtx *ctx, uint8_t node[4][BGS_N],
                                  const BgsAdrs adrs_base[4],
                                  const uint32_t start_step[4], int steps) {
    if (steps <= 0) return;
#if BGS_USE_ARM_SHA2
    const uint32x4_t iv0 = vld1q_u32(ctx->sha256_mid);
    const uint32x4_t iv1 = vld1q_u32(ctx->sha256_mid + 4);
    uint32x4_t c_w0[4];
    uint16x8_t hdr[4];
    for (int k = 0; k < 4; k++) {
        c_w0[k] = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(adrs_base[k].b)));
        uint16_t ha[8] = {
            0, 0, 0, 0, 0,
            (uint16_t)(((uint16_t)adrs_base[k].b[16] << 8) | adrs_base[k].b[17]),
            0, 0
        };
        hdr[k] = vld1q_u16(ha);
    }
    const uint16_t tail_a[8] = { 0x8000u, 0, 0, 0, 0, 0, 0, 0 };
    const uint32_t w3_a[4]   = { 0, 0, 0, (64u + 38u) * 8u };
    const uint16x8_t tail = vld1q_u16(tail_a);
    const uint32x4_t w3   = vld1q_u32(w3_a);

    uint32x4_t cur0 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(node[0])));
    uint32x4_t cur1 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(node[1])));
    uint32x4_t cur2 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(node[2])));
    uint32x4_t cur3 = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(node[3])));

    for (int s = 0; s < steps; s++) {
        uint32_t st0 = start_step[0] + (uint32_t)s;
        uint32_t st1 = start_step[1] + (uint32_t)s;
        uint32_t st2 = start_step[2] + (uint32_t)s;
        uint32_t st3 = start_step[3] + (uint32_t)s;
        uint16x8_t h0 = vsetq_lane_u16((uint16_t)st0, vsetq_lane_u16((uint16_t)(st0 >> 16), hdr[0], 6), 7);
        uint16x8_t h1 = vsetq_lane_u16((uint16_t)st1, vsetq_lane_u16((uint16_t)(st1 >> 16), hdr[1], 6), 7);
        uint16x8_t h2 = vsetq_lane_u16((uint16_t)st2, vsetq_lane_u16((uint16_t)(st2 >> 16), hdr[2], 6), 7);
        uint16x8_t h3 = vsetq_lane_u16((uint16_t)st3, vsetq_lane_u16((uint16_t)(st3 >> 16), hdr[3], 6), 7);

        uint16x8_t r0 = vrev32q_u16(vreinterpretq_u16_u32(cur0));
        uint16x8_t r1 = vrev32q_u16(vreinterpretq_u16_u32(cur1));
        uint16x8_t r2 = vrev32q_u16(vreinterpretq_u16_u32(cur2));
        uint16x8_t r3 = vrev32q_u16(vreinterpretq_u16_u32(cur3));

        sha256_core_x4_words(
            iv0, iv1,
            c_w0[0], vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(h0, r0, 5))),
                     vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(r0, tail, 5))), w3,
            c_w0[1], vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(h1, r1, 5))),
                     vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(r1, tail, 5))), w3,
            c_w0[2], vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(h2, r2, 5))),
                     vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(r2, tail, 5))), w3,
            c_w0[3], vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(h3, r3, 5))),
                     vreinterpretq_u32_u16(vrev32q_u16(vextq_u16(r3, tail, 5))), w3,
            &cur0, &cur1, &cur2, &cur3);
    }
    ctx->ops_count += (uint64_t)steps * 4ULL;
    vst1q_u8(node[0], vrev32q_u8(vreinterpretq_u8_u32(cur0)));
    vst1q_u8(node[1], vrev32q_u8(vreinterpretq_u8_u32(cur1)));
    vst1q_u8(node[2], vrev32q_u8(vreinterpretq_u8_u32(cur2)));
    vst1q_u8(node[3], vrev32q_u8(vreinterpretq_u8_u32(cur3)));
#else
    uint8_t blk[4][64];
    for (int k = 0; k < 4; k++) prep_th1_block(blk[k], &adrs_base[k], node[k]);
    for (int s = 0; s < steps; s++) {
        store_be32(blk[0] + 18, start_step[0] + (uint32_t)s);
        store_be32(blk[1] + 18, start_step[1] + (uint32_t)s);
        store_be32(blk[2] + 18, start_step[2] + (uint32_t)s);
        store_be32(blk[3] + 18, start_step[3] + (uint32_t)s);
        sha256_compress_x4_trunc16(ctx->sha256_mid,
                                   blk[0] + 22, blk[1] + 22, blk[2] + 22, blk[3] + 22,
                                   blk[0], blk[1], blk[2], blk[3]);
    }
    ctx->ops_count += (uint64_t)steps * 4ULL;
    for (int k = 0; k < 4; k++) memcpy(node[k], blk[k] + 22, BGS_N);
#endif
}

void bgs_sha256_enc_block0_x4_impl(BgsHashCtx *ctx, uint8_t out[4][BGS_N], uint32_t v32[4],
                                   const uint8_t h_msg[32], uint32_t ctr_base) {
#if BGS_USE_ARM_SHA2
    const uint32x4_t iv0 = vld1q_u32(SHA256_IV);
    const uint32x4_t iv1 = vld1q_u32(SHA256_IV + 4);
    const uint32x4_t m0  = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(h_msg)));
    const uint32x4_t m1  = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(h_msg + 16)));
    const uint32_t m2_a[4] = { 0, 0, 0x80000000u, 0 };
    const uint32_t m3_a[4] = { 0, 0, 0, 40u * 8u };
    const uint32x4_t m2_base = vld1q_u32(m2_a);
    const uint32x4_t m3      = vld1q_u32(m3_a);
    uint32x4_t a0, a1, a2, a3;
    sha256_core_x4_words(iv0, iv1,
                         m0, m1, vsetq_lane_u32(ctr_base + 0u, m2_base, 0), m3,
                         m0, m1, vsetq_lane_u32(ctr_base + 1u, m2_base, 0), m3,
                         m0, m1, vsetq_lane_u32(ctr_base + 2u, m2_base, 0), m3,
                         m0, m1, vsetq_lane_u32(ctr_base + 3u, m2_base, 0), m3,
                         &a0, &a1, &a2, &a3);
    ctx->ops_count += 4;
    v32[0] = vgetq_lane_u32(a0, 0);
    v32[1] = vgetq_lane_u32(a1, 0);
    v32[2] = vgetq_lane_u32(a2, 0);
    v32[3] = vgetq_lane_u32(a3, 0);
    vst1q_u8(out[0], vrev32q_u8(vreinterpretq_u8_u32(a0)));
    vst1q_u8(out[1], vrev32q_u8(vreinterpretq_u8_u32(a1)));
    vst1q_u8(out[2], vrev32q_u8(vreinterpretq_u8_u32(a2)));
    vst1q_u8(out[3], vrev32q_u8(vreinterpretq_u8_u32(a3)));
#else
    uint8_t blk[4][64];
    for (int k = 0; k < 4; k++) {
        memcpy(blk[k], h_msg, 32);
        store_be32(blk[k] + 32, ctr_base + (uint32_t)k);
        store_be32(blk[k] + 36, 0u);
        blk[k][40] = 0x80u;
        memset(blk[k] + 41, 0, 15);
        store_be64(blk[k] + 56, 40ULL * 8ULL);
    }
    sha256_compress_x4_trunc16(SHA256_IV,
                               out[0], out[1], out[2], out[3],
                               blk[0], blk[1], blk[2], blk[3]);
    ctx->ops_count += 4;
    for (int k = 0; k < 4; k++) v32[k] = load_be32(out[k]);
#endif
}

void bgs_sha256_enc_blocks_x4_impl(BgsHashCtx *ctx, uint8_t out[4][BGS_N],
                                   const uint8_t h_msg[32], uint32_t ctr, uint32_t blk_start) {
#if BGS_USE_ARM_SHA2
    const uint32x4_t iv0 = vld1q_u32(SHA256_IV);
    const uint32x4_t iv1 = vld1q_u32(SHA256_IV + 4);
    const uint32x4_t m0  = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(h_msg)));
    const uint32x4_t m1  = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(h_msg + 16)));
    const uint32_t m2_a[4] = { ctr, 0, 0x80000000u, 0 };
    const uint32_t m3_a[4] = { 0, 0, 0, 40u * 8u };
    const uint32x4_t m2_base = vld1q_u32(m2_a);
    const uint32x4_t m3      = vld1q_u32(m3_a);
    uint32x4_t a0, a1, a2, a3;
    sha256_core_x4_words(iv0, iv1,
                         m0, m1, vsetq_lane_u32(blk_start + 0u, m2_base, 1), m3,
                         m0, m1, vsetq_lane_u32(blk_start + 1u, m2_base, 1), m3,
                         m0, m1, vsetq_lane_u32(blk_start + 2u, m2_base, 1), m3,
                         m0, m1, vsetq_lane_u32(blk_start + 3u, m2_base, 1), m3,
                         &a0, &a1, &a2, &a3);
    ctx->ops_count += 4;
    vst1q_u8(out[0], vrev32q_u8(vreinterpretq_u8_u32(a0)));
    vst1q_u8(out[1], vrev32q_u8(vreinterpretq_u8_u32(a1)));
    vst1q_u8(out[2], vrev32q_u8(vreinterpretq_u8_u32(a2)));
    vst1q_u8(out[3], vrev32q_u8(vreinterpretq_u8_u32(a3)));
#else
    uint8_t blk[4][64];
    for (int k = 0; k < 4; k++) {
        memcpy(blk[k], h_msg, 32);
        store_be32(blk[k] + 32, ctr);
        store_be32(blk[k] + 36, blk_start + (uint32_t)k);
        blk[k][40] = 0x80u;
        memset(blk[k] + 41, 0, 15);
        store_be64(blk[k] + 56, 40ULL * 8ULL);
    }
    sha256_compress_x4_trunc16(SHA256_IV,
                               out[0], out[1], out[2], out[3],
                               blk[0], blk[1], blk[2], blk[3]);
    ctx->ops_count += 4;
#endif
}
