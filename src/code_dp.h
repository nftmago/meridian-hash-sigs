/*
 * Meridian Track #1 — Exact Integer DP Codeword Unranking & Multi-Precision Decoder
 */
#ifndef BGS2P_CODE_DP_H
#define BGS2P_CODE_DP_H

#include <stdint.h>
#include <stddef.h>

#define CODE_MAX_LEN 16
#define CODE_MAX_CAP 64
#define CODE_MAX_E   64
#define BIG_LIMBS    16

typedef struct {
    uint64_t w[BIG_LIMBS];
    int n;
} BigUInt;

void big_set_u64(BigUInt *a, uint64_t v);
int big_mul_u64_checked(BigUInt *a, uint64_t m);
void big_mul_u64(BigUInt *a, uint64_t m);
uint64_t big_divmod_u64(BigUInt *a, uint64_t d);
int  big_cmp(const BigUInt *a, const BigUInt *b);
int  big_bit_length(const BigUInt *a);
void big_from_be_bits(BigUInt *a, const uint8_t *bytes, size_t bit_offset, int nbits);

typedef struct {
    int len;
    int E;
    int c[CODE_MAX_LEN];
    uint64_t wt[CODE_MAX_LEN];
    uint64_t pw[CODE_MAX_LEN][CODE_MAX_CAP + 1];
    uint64_t dp[CODE_MAX_LEN + 1][CODE_MAX_E + 1];
    uint64_t total_weight;
} CodeDP;

void code_dp_init(CodeDP *cd, int len, const int *c, int E, const uint64_t *wt_or_null);
int code_dp_init_checked(CodeDP *cd, int len, const int *c, int E, const uint64_t *wt_or_null);
void code_dp_unrank(const CodeDP *cd, uint64_t rank, int *out);

#endif /* BGS2P_CODE_DP_H */
