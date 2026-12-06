/* Paired public-API comparison with the original pre-interleaving C99 implementation. */
#include "bgs2p.h"
#include "../../src/test_check.h"
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

void baseline_bgs_scheme_init(BgsScheme *, const BgsParams *, BgsHashKind);
void baseline_bgs_set_num_threads(int);
void baseline_bgs_keygen(const BgsScheme *, BgsPublicKey *, BgsSecretKey *, const uint8_t *, BgsMetrics *);
int baseline_bgs_sign(const BgsScheme *, const BgsSecretKey *, const uint8_t *, size_t,
                      const uint8_t *, uint8_t *, size_t *, BgsMetrics *);
int baseline_bgs_verify(const BgsScheme *, const BgsPublicKey *, const uint8_t *, size_t,
                        const uint8_t *, size_t, BgsMetrics *);

static const BgsParams profiles[] = {
    {.name="4096", .h=30, .d=3, .w=16, .swn=240, .K=2, .L=4, .r=11,
     .b=6, .u=3, .c={1,2,2,1,2}, .E=3, .weights={1,3,4,4,4}, .delta=41984},
    {.name="2044", .h=20, .d=2, .w=16, .swn=240, .K=1, .L=7, .r=4,
     .b=4, .u=6, .c={6,6,7,7,8,8,9,11}, .E=22, .cb={16,16,16,16}, .Eb=32,
     .cu={10,10,10,10,10,10}, .Eu=30, .delta=176},
    {.name="2060", .h=22, .d=2, .w=16, .swn=240, .K=1, .L=7, .r=4,
     .b=4, .u=5, .c={5,5,6,6,6,7,7,9}, .E=17, .cb={8,8,8,8}, .Eb=16,
     .cu={6,6,6,6,6}, .Eu=15, .delta=160}
};

static const char *modes[] = {"stock", "none", "top", "both"};
static const uint8_t reference_message[] =
    "Meridian Track #1: Bitcoin BIP-360 / Post-Quantum BGS-2P Reference Vector";
static const char *reference_digests[] = {
    "dee808bc31f7ab6ca023e791b0edb2fe4431282949f36a98800e642819a9af45",
    "429f9175a72206619fb40c7fda5a3371088b1651c551fc02f72eb1b62865fb0e",
    "ad7951acd225942b090ef74d94e4b205d67a01929a6b4425f198e36ee38a9529"
};
static const unsigned verify_counts_73[] = {1114, 1046, 898};

typedef struct {
    BgsScheme sc[2];
    BgsPublicKey pk[2];
    BgsSecretKey sk[2];
    BgsSignerCache cache[2];
    int threads;
    size_t size;
} Run;

static double now_ms(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) abort();
    return t.tv_sec*1000.0 + t.tv_nsec*1e-6;
}

static void row(const Run *r, const char *metric, size_t len, int input, int mode,
                double ms, uint64_t hashes, size_t bytes) {
    printf("%s,%zu,%d,%zu,%d,%s,%.8f,%" PRIu64 ",%zu\n",
           metric,r->size,r->threads,len,input,modes[mode],ms,hashes,bytes);
}

static void init_run(Run *r, int profile, int threads) {
    uint8_t seed[48];
    for (size_t i=0; i<sizeof(seed); i++) seed[i]=(uint8_t)(0xa5u^(i*17+3));
    r->threads=threads;
    baseline_bgs_set_num_threads(threads);
    bgs_set_num_threads(threads);
    baseline_bgs_scheme_init(&r->sc[0], &profiles[profile], BGS_HASH_SHA256);
    bgs_scheme_init(&r->sc[1], &profiles[profile], BGS_HASH_SHA256);
    r->size=r->sc[1].total_sig_bytes;
    CHECK(r->size==r->sc[0].total_sig_bytes && r->size<=4096);
    baseline_bgs_keygen(&r->sc[0], &r->pk[0], &r->sk[0], seed, NULL);
    bgs_keygen(&r->sc[1], &r->pk[1], &r->sk[1], seed, NULL);
    CHECK(memcmp(&r->pk[0],&r->pk[1],sizeof(r->pk[0]))==0);
    CHECK(memcmp(&r->sk[0],&r->sk[1],sizeof(r->sk[0]))==0);
}

static int verify(const Run *r, int current, const uint8_t *msg, size_t len,
                  const uint8_t *sig, BgsMetrics *metrics) {
    if (current)
        return bgs_verify(&r->sc[1], &r->pk[1], msg, len, sig, r->size, metrics);
    return baseline_bgs_verify(&r->sc[0], &r->pk[0], msg, len, sig, r->size, metrics);
}

static double sign(Run *r, int mode, const uint8_t *msg, size_t len,
                   const uint8_t *opt, uint8_t *sig, BgsMetrics *metrics) {
    size_t written=0;
    int status;
    double start=now_ms();
    if (mode==0)
        status=baseline_bgs_sign(&r->sc[0], &r->sk[0], msg, len, opt, sig, &written, metrics);
    else if (mode==1)
        status=bgs_sign(&r->sc[1], &r->sk[1], msg, len, opt, sig, &written, metrics);
    else
        status=bgs_sign_cached(&r->sc[1], &r->sk[1], &r->cache[mode-2],
                               msg, len, opt, sig, &written, metrics);
    const double elapsed=now_ms()-start;
    CHECK(status==0 && written==r->size);
    return elapsed;
}

static void check_kat(const Run *r, int profile, const uint8_t *sig, uint32_t counter) {
    uint8_t payload[36+4096], digest[32];
    char hex[65];
    memcpy(payload,r->pk[0].pk_seed,16);
    memcpy(payload+16,r->pk[0].pk_root,16);
    store_be32(payload+32,counter);
    memcpy(payload+36,sig,r->size);
    uint64_t ops=0;
    bgs_sha256_raw(digest,payload,36+r->size,&ops);
    for (size_t i=0;i<sizeof(digest);i++) snprintf(hex+2*i,3,"%02x",digest[i]);
    CHECK(strcmp(hex,reference_digests[profile])==0);
}

static void fixed_inputs(Run *r, int profile) {
    uint8_t short_msg[32], opt[16], sig[2][4096];
    for (size_t i=0;i<sizeof(opt);i++) opt[i]=(uint8_t)(0x3c+i);
    for (size_t i=0;i<sizeof(short_msg);i++) short_msg[i]=(uint8_t)(0x42+i*7);
    for (int which=0;which<2;which++) {
        const uint8_t *msg=which ? short_msg : reference_message;
        const size_t len=which ? sizeof(short_msg) : sizeof(reference_message)-1;
        if (r->threads!=1 && which) continue; /* Verification has no thread setting. */
        /* The fixed 73-byte signing observation is replayed twice in opposite orders. */
        const int reps=which ? 1 : 2;
        for (int i=0;i<reps;i++) {
            for (int position=0;position<2;position++) {
                const int mode=(position+i+profile)%2;
                BgsMetrics metrics;
                double elapsed=sign(r,mode,msg,len,opt,sig[mode],&metrics);
                if (!which) {
                    check_kat(r,profile,sig[mode],metrics.fts_ctr_used);
                    row(r,"sign_fixed_ms",len,i,mode,elapsed,metrics.total_sign_ops,0);
                }
            }
            CHECK(memcmp(sig[0],sig[1],r->size)==0);
        }
        if (r->threads!=1) continue;
        const unsigned full=verify_counts_73[profile]-(unsigned)which;
        for (int mode=0;mode<2;mode++) {
            BgsMetrics counts;
            CHECK(verify(r,mode,msg,len,sig[0],&counts)==0 && counts.verify_ops+1==full);
            for (int i=0;i<20;i++) CHECK(verify(r,mode,msg,len,sig[0],NULL)==0);
        }
        for (int i=0;i<12;i++) {
            for (int position=0;position<2;position++) {
                const int mode=(position+i+which)%2;
                double start=now_ms();
                for (int j=0;j<300;j++) CHECK(verify(r,mode,msg,len,sig[0],NULL)==0);
                row(r,"verify_batch_ms",len,i,mode,(now_ms()-start)/300.0,full,0);
            }
        }
    }
}

static void q40_signing(Run *r) {
    const BgsCacheMode cache_modes[]={BGS_CACHE_TOP_ONLY,BGS_CACHE_TOP_MID};
    const uint64_t init_cost[]={534527,547890175};
    for (int k=0;k<2;k++) {
        BgsMetrics metrics;
        double start=now_ms();
        int rc=bgs_cache_init(&r->sc[1],&r->sk[1],cache_modes[k],&r->cache[k],&metrics);
        double ms=now_ms()-start;
        CHECK(rc==0 && metrics.kg_ops==init_cost[k]);
        row(r,"cache_init_ms",0,0,k+2,ms,metrics.kg_ops,bgs_cache_bytes_allocated(&r->cache[k]));
        fprintf(stderr,"%dT %s retained heap=%zu bytes; cache object=%zu bytes\n",
                r->threads,modes[k+2],bgs_cache_storage_bytes(&r->cache[k]),sizeof(r->cache[k]));
    }
    /* A four-period balanced order counteracts first/last and carryover effects. */
    static const int order[4][4]={{0,1,3,2},{1,2,0,3},{2,3,1,0},{3,0,2,1}};
    for (int i=-1;i<25;i++) {
        uint8_t msg[32],opt[16],sigs[4][4096];
        BgsMetrics metrics[4];
        for (size_t j=0;j<sizeof(msg);j++) msg[j]=(uint8_t)(0x10u+i*13+j*5);
        for (size_t j=0;j<sizeof(opt);j++) opt[j]=(uint8_t)(0x70u+i*3+j);
        for (int pos=0;pos<4;pos++) {
            const int mode=order[(i+4)%4][pos];
            double ms=sign(r,mode,msg,sizeof(msg),opt,sigs[mode],&metrics[mode]);
            if (i>=0) row(r,"sign_ms",sizeof(msg),i,mode,ms,metrics[mode].total_sign_ops,0);
        }
        for (int mode=1;mode<4;mode++) {
            CHECK(memcmp(sigs[0],sigs[mode],r->size)==0);
            CHECK(metrics[mode].fts_ctr_used==metrics[0].fts_ctr_used);
            CHECK(metrics[mode].fts_graph_ops==metrics[0].fts_graph_ops);
        }
        CHECK(metrics[0].ht_sign_ops==metrics[1].ht_sign_ops);
        CHECK(metrics[1].ht_sign_ops-metrics[2].ht_sign_ops==533996);
        CHECK(metrics[1].ht_sign_ops-metrics[3].ht_sign_ops==1067992);
        CHECK(verify(r,0,msg,sizeof(msg),sigs[3],NULL)==0);
        CHECK(verify(r,1,msg,sizeof(msg),sigs[3],NULL)==0);
    }
    bgs_cache_free(&r->cache[0]);
    bgs_cache_free(&r->cache[1]);
}

int main(int argc, char **argv) {
    if (argc!=2) return 2;
    int threads=atoi(argv[1]);
    if (threads<1 || threads>32) return 2;
    fprintf(stderr,"Beginning %d-thread replay; ARM SHA-2 active=%d\n",threads,bgs_sha256_has_hw());
    for (int profile=0;profile<3;profile++) {
        Run run={0};
        init_run(&run,profile,threads);
        fixed_inputs(&run,profile);
        if (profile==0) q40_signing(&run);
    }
    if (fflush(stdout)!=0) return 1;
    return 0;
}
