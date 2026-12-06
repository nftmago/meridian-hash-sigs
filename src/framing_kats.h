#ifndef BGS_FRAMING_KATS_H
#define BGS_FRAMING_KATS_H

#include "hash_backend.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Ordinary SHA-256 and legacy Keccak-256 oracle digests from hashlib and
   OpenSSL. Each expectation concatenates R (16 bytes) and H_msg (32 bytes).
   PRF_msg uses tag 01 through 223 bytes, then tag 02 and H(message).
   H_msg uses tag 03 through 207 bytes, then tag 04 and H(message). */
static void test_message_framing_kats(void) {
    static const struct { size_t len; const char *hex[2]; } cases[] = {
        {207, {"318466e0d2c9bed307c2fac68771e7ba" "ca1ae2bb93081268d262f8b922d96b031a0136975dbcf09909435c0a8a7bae06",
               "770a71f012b5a15db9861b337014bb55" "37b89e045209a4667530ab48360c06ab3b28813e8d0d3608caeb664de57245da"}},
        {208, {"1df89f84937612fd734163f49ba31cdc" "2626be183800153db4a22f029a8f8b46b3a7ef1f29df576a531f09d5eec6a00b",
               "041144e9633df9053d7ddcc3768a8546" "d8f007cd4d7f1ba5dfd362117a4ede497f5f049815fed9f92b1631b85902bb15"}},
        {223, {"1b48eb59ac67c6e5c9af6af6298ba99e" "fe036bd6f1b96ffbeed0aac0df0c87c83ca120aacf5c1a9784c78fb4cccad26d",
               "42f5dbf5e26ef62e733419daa09b4006" "b4c890655c7610f0418bd3133cbd87a85a45f877b40d86c5217616d6fce7a0dc"}},
        {224, {"4a494d83f37d30db4c05f602150f02be" "03dd69f88551426f1e1837194cba0a322ea9e841830bfa5455d306f02dc7c9bf",
               "a9cdbb37db9b663fbf3bb31e837a63aa" "3ff56c6e49989ea2c4268c18e86ad31815bfa353978cc173c52f09c7efff5344"}}
    };
    const BgsHashKind kinds[] = {BGS_HASH_SHA256, BGS_HASH_KECCAK256};
    uint8_t seed[BGS_N], prf[BGS_N], rand_bytes[BGS_N], root[BGS_N], msg[224];
    for (int i = 0; i < BGS_N; i++) {
        seed[i] = (uint8_t)i;       prf[i] = (uint8_t)(16 + i);
        rand_bytes[i] = (uint8_t)(32 + i); root[i] = (uint8_t)(48 + i);
    }
    for (size_t i = 0; i < sizeof(msg); i++) msg[i] = (uint8_t)i;
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        for (size_t k = 0; k < sizeof(kinds) / sizeof(kinds[0]); k++) {
            BgsHashCtx ctx;
            uint8_t out[BGS_N + 32];
            char hex[2 * sizeof(out) + 1];
            bgs_hash_init(&ctx, kinds[k], seed);
            bgs_prf_msg(&ctx, out, prf, rand_bytes, msg, cases[i].len);
            bgs_h_msg(&ctx, out + BGS_N, out, root, msg, cases[i].len);
            for (size_t j = 0; j < sizeof(out); j++)
                snprintf(hex + 2 * j, 3, "%02x", (unsigned)out[j]);
            if (strcmp(hex, cases[i].hex[k]) != 0) {
                fprintf(stderr, "Framing KAT failed for backend %d and length %zu\n",
                        (int)kinds[k], cases[i].len);
                exit(1);
            }
        }
    }
    puts("[PASS] PRF_msg and H_msg at both prehash boundaries, SHA-256 and Keccak-256");
}
#endif
