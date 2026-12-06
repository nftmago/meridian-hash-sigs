/* Include the shipped translation unit to call its file-local encode and cache
   entry points. The source tree is compiled unchanged in a temporary directory. */
#include "bgs2p.c"
#include <inttypes.h>
#include <stdio.h>

static void test_cache(void) {
    const uint8_t seed[16] = {1}, secret[16] = {2}, msg[16] = {3};
    BgsParams p = {.d=1,.w=16,.swn=240,.K=1,.L=2,.r=1,.E=1,.c={1,1,1},.delta=UINT64_C(1)<<32};
    unsigned hits = 0;
    for (int h = 1; h <= 4; h++) {
        p.h = h;
        BgsScheme sc;
        assert(bgs_scheme_init_checked(&sc, &p, BGS_HASH_SHA256) == 0);
        int n = 1 << h;
        uint8_t heap[31 * BGS_N], root[BGS_N], actual[BGS_N];
        uint8_t sig0[4 + (32 + 4) * BGS_N], sig1[sizeof sig0];
        BgsHashCtx ctx;
        bgs_hash_init(&ctx, sc.hash_kind, seed);
        assert(xmss_build_full_tree(&sc,&ctx,secret,2,7,-1,NULL,heap,NULL,0) == 0);
        for (int i=0; i<n; i++) {
            bgs_hash_reset_ops(&ctx);
            assert(xmss_build_or_sign(&sc,&ctx,secret,2,7,i,msg,root,sig0) == 0);
            uint64_t full = ctx.ops_count;
            bgs_hash_reset_ops(&ctx);
            assert(xmss_sign_from_cached_tree(&sc,&ctx,secret,2,7,i,msg,heap,actual,sig1) == 0);
            if (full-ctx.ops_count != (uint64_t)((n-1)*521+n-1-h)) fprintf(stderr,"h%d i%d full=%llu hit=%llu expected=%d\n",h,i,(unsigned long long)full,(unsigned long long)ctx.ops_count,(n-1)*521+n-1-h);
            assert(full - ctx.ops_count == (uint64_t)((n-1)*521 + n-1-h));
            assert(memcmp(root,actual,BGS_N) == 0 && memcmp(actual,heap,BGS_N) == 0);
            assert(memcmp(sig0,sig1,4+(32+h)*BGS_N) == 0);
            hits++;
        }
    }
    fprintf(stderr,"C heap/signing: %u targets matched roots, whole layer signatures and exact hash savings.\n",hits);
}
static void vector(int r, int k, int pairs, uint64_t delta, unsigned counter, int threads) {
    BgsParams p = {.h=30,.d=3,.w=16,.swn=240,.K=k,.L=2,.r=r,
                   .b=2,.u=2,.c={1,1,1},.E=1,.cb={1,1},.cu={1,1},
                   .Eb=1,.Eu=1,.weights={1,2,3},.use_pairs=pairs,.delta=delta};
    BgsScheme sc;
    BgsHashCtx ctx;
    BgsEncoded v = {0};
    uint8_t msg[32], seed[BGS_N] = {0};
    for (unsigned j=0;j<32;j++) msg[j]=(uint8_t)(17*j+9);
    assert(bgs_scheme_init_checked(&sc,&p,BGS_HASH_SHA256) == 0);
    bgs_hash_init(&ctx,sc.hash_kind,seed);
    uint32_t ctr=counter;
    int ok;
    if (threads) {
        bgs_set_num_threads(threads);
        ok=bgs_find_counter(&sc,&ctx,msg,&ctr,&v);
    } else ok=bgs_encode_try(&sc,&ctx,msg,ctr,&v);
    printf("%d %d %d %" PRIu32,sc.blocks,sc.e_bits,ok,ctr);
    if (ok) {
        printf(" %" PRIu64,v.addr);
        for(int i=0;i<k;i++) {
            printf(" %d %d",v.b_idx[i],v.u_idx[i]);
            for(int j=0;j<r;j++) printf(" %d",v.l_idx[i][j]);
        }
        for(int i=0;i<k;i++) {
            for(int j=0;j<2;j++) printf(" %d",v.eb[i][j]);
            for(int j=0;j<2;j++) printf(" %d",v.eu[i][j]);
            for(int j=0;j<r;j++) for(int u=0;u<3;u++) printf(" %d",v.el[i][j][u]);
        }
    }
    puts("");
}
int main(void) {
    test_cache();
    int r,k,pairs,threads;
    uint64_t delta;
    unsigned counter;
    while(scanf("%d %d %d %" SCNu64 " %u %d",&r,&k,&pairs,&delta,&counter,&threads)==6)
        vector(r,k,pairs,delta,counter,threads);
    return 0;
}
