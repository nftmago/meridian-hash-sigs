/*
 * Exact Integer DP Codeword Unranking & Multi-Precision Unsigned Arithmetic
 */
#include "code_dp.h"
#include <string.h>
#include <assert.h>

static void big_norm(BigUInt *a) {
    while (a->n > 1 && a->w[a->n - 1] == 0) a->n--;
    if (a->n == 0) { a->n = 1; a->w[0] = 0; }
}

void big_set_u64(BigUInt *a, uint64_t v) {
    memset(a, 0, sizeof(*a));
    a->w[0] = v;
    a->n = 1;
}

int big_mul_u64_checked(BigUInt *a, uint64_t m) {
    unsigned __int128 carry = 0;
    for (int i = 0; i < a->n; i++) {
        unsigned __int128 cur = (unsigned __int128)a->w[i] * m + carry;
        a->w[i] = (uint64_t)cur;
        carry = cur >> 64;
    }
    if (carry) {
        if (a->n == BIG_LIMBS) {
            big_set_u64(a, 0);
            return -1;
        }
        a->w[a->n++] = (uint64_t)carry;
    }
    big_norm(a);
    return 0;
}

void big_mul_u64(BigUInt *a, uint64_t m) {
    (void)big_mul_u64_checked(a, m);
}

uint64_t big_divmod_u64(BigUInt *a, uint64_t d) {
    assert(d > 0);
    unsigned __int128 rem = 0;
    for (int i = a->n - 1; i >= 0; i--) {
        unsigned __int128 cur = (rem << 64) | a->w[i];
        a->w[i] = (uint64_t)(cur / d);
        rem = cur % d;
    }
    big_norm(a);
    return (uint64_t)rem;
}

int big_cmp(const BigUInt *a, const BigUInt *b) {
    if (a->n != b->n) return (a->n < b->n) ? -1 : 1;
    for (int i = a->n - 1; i >= 0; i--) {
        if (a->w[i] != b->w[i]) return (a->w[i] < b->w[i]) ? -1 : 1;
    }
    return 0;
}

int big_bit_length(const BigUInt *a) {
    if (a->n == 1 && a->w[0] == 0) return 0;
    uint64_t top = a->w[a->n - 1];
    int bits = (a->n - 1) * 64;
    while (top) { bits++; top >>= 1; }
    return bits;
}

void big_from_be_bits(BigUInt *a, const uint8_t *bytes, size_t bit_offset, int nbits) {
    big_set_u64(a, 0);
    if (nbits == 0) return;
    assert(nbits <= BIG_LIMBS * 64);
    for (int i = 0; i < nbits; i++) {
        size_t pos = bit_offset + (size_t)i;
        uint64_t bit = (bytes[pos >> 3] >> (7 - (pos & 7))) & 1u;
        int dst_bit = nbits - 1 - i;
        if (bit) {
            int limb = dst_bit >> 6;
            a->w[limb] |= (1ULL << (dst_bit & 63));
            if (limb + 1 > a->n) a->n = limb + 1;
        }
    }
    big_norm(a);
}

int code_dp_init_checked(CodeDP *cd, int len, const int *c, int E, const uint64_t *wt_or_null) {
    if (!cd) return -1;
    memset(cd, 0, sizeof(*cd));
    if (len < 0 || len > CODE_MAX_LEN || (len > 0 && !c) || E < 0 || E > CODE_MAX_E)
        return -1;
    cd->len = len;
    cd->E = E;
    for (int j = 0; j < len; j++) {
        cd->c[j] = c[j];
        if (c[j] < 0 || c[j] > CODE_MAX_CAP) return -1;
        cd->wt[j] = wt_or_null ? wt_or_null[j] : 1ULL;
        if (!cd->wt[j]) return -1;
        cd->pw[j][0] = 1ULL;
        for (int x = 1; x <= c[j] && x <= E; x++) {
            if (cd->pw[j][x - 1] > UINT64_MAX / cd->wt[j]) return -1;
            cd->pw[j][x] = cd->pw[j][x - 1] * cd->wt[j];
        }
    }
    cd->dp[len][0] = 1ULL;
    for (int j = len - 1; j >= 0; j--) {
        for (int s = 0; s <= E; s++) {
            uint64_t acc = 0;
            int top = (cd->c[j] < s) ? cd->c[j] : s;
            for (int x = 0; x <= top; x++) {
                uint64_t sub = cd->dp[j + 1][s - x];
                unsigned __int128 term = (unsigned __int128)cd->pw[j][x] * sub;
                if (term > UINT64_MAX - acc) return -1;
                acc += (uint64_t)term;
            }
            cd->dp[j][s] = acc;
        }
    }
    cd->total_weight = cd->dp[0][E];
    return cd->total_weight ? 0 : -1;
}

void code_dp_init(CodeDP *cd, int len, const int *c, int E, const uint64_t *wt_or_null) {
    (void)code_dp_init_checked(cd, len, c, E, wt_or_null);
}

void code_dp_unrank(const CodeDP *cd, uint64_t rank, int *out) {
    assert(rank < cd->total_weight);
    int rem_s = cd->E;
    uint64_t r = rank;
    for (int j = 0; j < cd->len; j++) {
        int top = (cd->c[j] < rem_s) ? cd->c[j] : rem_s;
        int chosen = -1;
        for (int x = 0; x <= top; x++) {
            uint64_t sub = cd->dp[j + 1][rem_s - x];
            if (sub == 0) continue;
            uint64_t block = cd->pw[j][x] * sub;
            if (r < block) {
                chosen = x;
                r = r / cd->pw[j][x];
                break;
            }
            r -= block;
        }
        assert(chosen >= 0);
        out[j] = chosen;
        rem_s -= chosen;
    }
    assert(rem_s == 0);
}
