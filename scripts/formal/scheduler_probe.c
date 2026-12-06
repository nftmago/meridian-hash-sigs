/* The driver inserts the unmodified scheduler from xmss_verify_layer here.
   Each node carries its chain number, current position, and a keyed canary.
   A machine independent trace checks that each (chain, step) occurs once. */
#include "hash_backend.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>

static const BgsAdrs tag = {{9,1,9,8,2,6,5,3,5,8,9,7,9,3,0,0,0,0,0,0,0,0}};
static unsigned traced[32], expected_digit[32], batches[5];
static unsigned test_limit;

static void trace_lane(uint8_t node[BGS_N], const BgsAdrs *address, unsigned start, int n) {
    unsigned id = load_be32(address->b + 14);
    assert(id < 32 && memcmp(address->b, tag.b, 14) == 0);
    assert(load_be32(node) == id && load_be32(node + 4) == start);
    assert(n > 0 && start == traced[id] && start + (unsigned)n <= test_limit);
    unsigned sum = load_be32(node + 8);
    for (int j = 0; j < n; j++) {
        sum = (sum ^ (traced[id] + 1000 * id)) * 16777619u;
        traced[id]++;
    }
    store_be32(node + 4, traced[id]);
    store_be32(node + 8, sum);
    assert(load_be32(node + 12) == 0xcafef00du);
}

#define bgs_th1_chain_x4(ctx,nd,adr,pos,n) do { batches[4]++; for(int q=0;q<4;q++) trace_lane(nd[q],adr+q,pos[q],n); } while(0)
#define bgs_th1_chain_x2(ctx,nd,adr,pos,n) do { batches[2]++; for(int q=0;q<2;q++) trace_lane(nd[q],adr+q,pos[q],n); } while(0)
#define walk_guard_chain(ctx,nd,adr,pos,n) do { batches[1]++; trace_lane(nd,adr,pos,n); } while(0)

static void check(int l, int w, int dig[32]) {
    uint8_t tops[32 * BGS_N];
    BgsAdrs a_h = tag;
    test_limit = (unsigned)w - 1;
    for (int i = 0; i < l; i++) {
        traced[i] = expected_digit[i] = (unsigned)dig[i];
        uint8_t *p = tops + i * BGS_N;
        store_be32(p, (unsigned)i);
        store_be32(p + 4, traced[i]);
        store_be32(p + 8, 4321u);
        store_be32(p + 12, 0xcafef00du);
    }
/* SCHEDULER_FROM_SOURCE */
    int nz = 0;
    for (int i = 0; i < l; i++) {
        assert(traced[i] == test_limit);
        unsigned sum = 4321u;
        for (unsigned j = expected_digit[i]; j < test_limit; j++)
            sum = (sum ^ (j + 1000u * (unsigned)i)) * 16777619u;
        const uint8_t *p = tops + i * BGS_N;
        assert(load_be32(p) == (unsigned)i && load_be32(p+4) == test_limit &&
               load_be32(p+8) == sum && load_be32(p+12) == 0xcafef00du);
        if (expected_digit[i] != test_limit) nz++;
    }
    unsigned seen = 0;
    assert(n_nz == nz);
    for (int i = 0; i < nz; i++) {
        int id = ord[i];
        assert(id >= 0 && id < l && !(seen & (1u << id)) && (unsigned)dig[id] < test_limit);
        seen |= 1u << id;
        if (i) assert(dig[ord[i-1]] < dig[id] || (dig[ord[i-1]] == dig[id] && ord[i-1] < id));
    }
}
int main(void) {
    int dig[32] = {0};
    unsigned count = 0, state = 42;
    /* All 4^7 vectors cover zero jobs, equal lengths, partial tails and refills. */
    for (int code = 0; code < 16384; code++) {
        for (int i = 0; i < 7; i++) dig[i] = 15 - ((code >> (2*i)) & 3);
        check(7, 16, dig); count++;
    }
    for (int w = 16; w <= 256; w *= 16) {
        int l = w == 16 ? 32 : 16;
        for (int t = 0; t < 2048; t++) {
            for (int i = 0; i < l; i++) {
                state = state * 1664525u + 1013904223u;
                dig[i] = (int)((state >> 16) % (unsigned)w);
            }
            check(l,w,dig); count++;
        }
    }
    assert(batches[4] && batches[2] && batches[1]);
    printf("C scheduler: %u traces matched ordered endpoints and exact address steps; x4/x2/x1 observed.\n",count);
    return 0;
}
