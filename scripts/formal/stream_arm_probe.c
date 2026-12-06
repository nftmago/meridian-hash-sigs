/* Test-only bridge to the production single-threaded counter search and hash API. */
#include "bgs2p.c"

static BgsHashCtx probe_context(const uint8_t *seed) {
    BgsHashCtx ctx;
    bgs_hash_init(&ctx, BGS_HASH_SHA256, seed);
    /* A nonzero initial meter also checks that the caller's earlier count survives. */
    ctx.ops_count = 17;
    return ctx;
}

uint64_t probe_chain(int lanes, int steps, const uint8_t *seed, const BgsAdrs *adrs,
                     const uint32_t *starts, uint8_t nodes[][BGS_N]) {
    BgsHashCtx ctx = probe_context(seed);
    if (lanes == 2) bgs_th1_chain_x2(&ctx, nodes, adrs, starts, steps);
    else bgs_th1_chain_x4(&ctx, nodes, adrs, starts, steps);
    return ctx.ops_count - 17;
}

uint64_t probe_first(const uint8_t *msg, uint32_t counter, uint8_t out[][BGS_N],
                     uint32_t *values) {
    BgsHashCtx ctx = probe_context(msg);
    bgs_enc_block0_x4(&ctx, out, values, msg, counter);
    return ctx.ops_count - 17;
}

uint64_t probe_blocks(const uint8_t *msg, uint32_t counter, uint32_t start,
                      uint8_t out[][BGS_N]) {
    BgsHashCtx ctx = probe_context(msg);
    bgs_enc_blocks_x4(&ctx, out, msg, counter, start);
    return ctx.ops_count - 17;
}

int probe_encoder(const uint8_t *msg, uint64_t delta, uint32_t *counter,
                  int search, uint64_t *ops) {
    const BgsParams params = {
        .h = 30, .d = 3, .w = 16, .swn = 240, .K = 2, .L = 4, .r = 11,
        .b = 6, .u = 3, .c = {1,2,2,1,2}, .E = 3, .weights = {1,3,4,4,4},
        .delta = delta
    };
    BgsScheme sc;
    BgsEncoded enc;
    BgsHashCtx ctx = probe_context(msg);
    if (bgs_scheme_init_checked(&sc, &params, BGS_HASH_SHA256) != 0) return -1;
    int result = search ? bgs_find_counter(&sc, &ctx, msg, counter, &enc)
                        : bgs_encode_try(&sc, &ctx, msg, *counter, &enc);
    *ops = ctx.ops_count - 17;
    return result;
}
