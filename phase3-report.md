# Verification of the compact hash-signature parameters

4 December 2026. The released evaluators reproduce the 2,044-byte heavy-guard profile and the 4,096-byte primary profile under their respective model constraints. The latter saves 64 bytes and 105,557 expected signing compressions against the pinned upstream comparator, at a cost of 71 additional verification compressions. The security analysis still has an unbounded adaptive hidden-opening term. The reported coverage bits and operation counts support parameter comparisons within the model.

## Model and implementation

The encoder gives a lone outermost layer its own codeword when the number of coupled layers is odd, then encodes adjacent pairs. Upper guards use uniform ranks even when the inner code is tilted. The model and searches now follow both rules. These corrections preserve the existing C signing and verification behavior.

The compact 1,828-byte 128f component gives 128.269627535 coverage bits using the modeled address distribution. Its 73-byte verification vector takes 242 FTS calls plus message processing, for 246 SHA-256 compressions or 243 Keccak permutations. The standalone test uses address zero and transmits neither a randomizer nor a hypertree. Its timings and vectors demonstrate implementation behavior at that address. The 2,020-byte 128f profile gives 128.002364833 bits at threshold 138,477,568.

The threshold rule retains the three highest **set bits** of the allowed integer. Applying it to the 1,012-byte 128s uniform, tilted and tapered/tilted rows selects 311,296, 851,968 and 1,376,256 respectively. The expected signing counts are 157,180, 148,703 and 155,963. Historical timing runs retain the original thresholds for their measured profiles.

## Size and cost at 2⁴⁰ signing queries

| Profile | Bytes | Threshold | Expected signing | Verification | Coverage bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pinned upstream minimum | 4,160 | 43,008 | 4,422,812 | 1,043 | 128.0485 |
| Uniform pairs | 4,128 | 34,944 | 4,371,304 | 1,036 | 128.0045 |
| Uniform pairs, historical fixed threshold | 4,128 | 32,768 | 4,380,410 | 1,036 | 128.0973 |
| Tilted pairs | 4,112 | 24,832 | 4,423,689 | 1,036 | 128.002419640965 |
| Tilted inner code, primary | 4,096 | 41,984 | 4,317,255 | 1,114 | 128.024669 |
| Tilted inner code and uniform upper guard | 4,096 | 26,624 | 4,431,817 | 1,078 | 128.004044 |
| Tilted inner code, lower verification cost | 4,096 | 24,832 | 4,431,323 | 1,071 | 128.004871 |

Every row above uses 534,527 modeled key-generation compressions. The 4,112-byte row saves 16 bytes at the same verification cost as the 4,128-byte rows. It adds 52,385 expected signing compressions against the rounded-threshold row and 43,279 against the earlier fixed-threshold row. The 1,071-verification row uses capacities [0, 1, 1, 2, 2], energy 3 and weights [1, 5, 6, 6, 6]. It saves 43 verification compressions and adds 114,068 expected signing compressions against the primary at the same size. The C drivers count 1,071 for its 73-byte signature fixture and 1,070 for the 32-byte message. The 1,078-verification row retains its separate parameterization.

The corrected pairwise sweep enumerated 10,640 parameter entries. Of these, 7,040 enable all three mechanisms and 3,600 are controls. It found 31 passing entries at 4,096 bytes, five at 4,112 bytes, and none below 4,096 bytes. The best relaxed estimate below that size was 126.464 bits at 4,064 bytes. The uncoupled sweep enumerated 5,568 entries and found 87 passes at 4,096 bytes and none smaller. Its closest relaxed estimate was 127.455 bits at 4,064 bytes. Counts describe grid entries and may include equivalent parameterizations. The separate six-code study reproduces all 18 coverage scores in the manuscript.

## Comparison with the pinned upstream release

Each upstream comparator is the fastest-signing row at the minimum upstream size for the specified budget and w = 16. This selects rows 33,988, 33,861 and 33,788 in the pinned q20, q24 and q28 CSV files, respectively, counting the header as line one.

| Budget | Upstream → Meridian bytes | Key generation for either | Upstream → Meridian expected signing |
| --- | ---: | ---: | ---: |
| 2²⁰ | 2,108 → 2,044 | 534,527 | 32,900,414 → 62,741,055 |
| 2²⁴ | 2,172 → 2,108 | 2,138,111 | 36,107,580 → 65,948,221 |
| 2²⁸ | 2,236 → 2,172 | 8,552,447 | 48,936,250 → 78,776,891 |

Each heavy-guard row saves 64 bytes against upstream. The roughly twofold key-generation saving uses the earlier Meridian light-guard row as its comparator. The 2,044-byte result is 44 bytes above the decimal 2,000-byte target. At the larger budget, 4,096 bytes is 96 bytes above 4,000.

## Implementation and performance evidence

The ARMv8 SHA-256 backend interleaves independent hash chains in two or four lanes. The verifier can advance two FTS instances together. With one instance it can advance an active guard chain alongside its sibling. WOTS+C verification schedules up to four independent chains and returns each endpoint to its original chain index. The serialized signatures and logical hash counts are unchanged. A portable source check compares each lane’s SHA-256 round inputs, message schedule and truncated output with the single-lane core. It rejects a deliberately crossed output lane. [ARM core checker](scripts/formal/check_arm_core.py)

The 32-byte-message verification counts for the 2,044-, 2,108- and 4,096-byte SHA profiles are 1,045, 1,049 and 1,113 full compressions, including public-seed setup. The 73-byte fixture adds one compression to each. The paired 4,112-byte profile costs 1,035 and 1,036 on those two message lengths.

Two paired replays on the Apple M5 Pro used Apple clang 21.0.0 with ARM SHA-2 enabled. Each replay signed the same 25 deterministic 32-byte messages with the 4,096-byte primary profile in four rotating modes. The table gives the range of the two run medians in milliseconds per signature. Signing used one or twelve worker threads. Cache construction was timed separately. [Replay driver](tools/benchmark/replay.py) · [Timing and correctness checks](tools/benchmark/comparison.c)

| Signing workers | Stock | Integrated, uncached | Top tree cached | Top and all middle trees cached |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 90.53–93.06 | 65.95–67.76 | 58.46–59.74 | 50.35–51.73 |
| 12 | 10.71–10.83 | 7.32–7.36 | 6.59–6.65 | 5.80–5.84 |

Against stock, the median of per-message latency reductions was 27.44–27.89% uncached and 44.59–44.65% with all cached trees at one worker, or 31.26–31.34% and 45.67–46.14% at twelve workers. Against the integrated top-only cache, the eager full cache reduced signing latency by a further 13.33–13.37% at one worker and 12.07–12.56% at twelve. The replay measured eager cache setup at 7.39–8.04 ms for the top tree and 7.60–8.22 s for the full cache at one worker, or 0.78–0.94 ms and 0.684–0.685 s at twelve.

The separate final-source replay measured median signing times of 88.635 ms before optimization, 62.310 ms uncached and 47.683 ms with the eager cache on one thread, or 10.763, 7.333 and 5.814 ms respectively on twelve threads.

Verification used one worker and twelve alternating batches of 300 verifications per build and message. For 4,096 bytes, median times on 32-byte messages were 23.81–25.79 µs stock and 17.47–18.98 µs integrated. Median paired reductions were 26.40–26.64% on 32-byte messages and 26.72–26.78% on the 73-byte fixture. At 2,044 and 2,060 bytes, verification reductions across both runs and both message lengths were 22.44–23.14%. For the fixed 73-byte signing fixture at those sizes, uncached signing reductions were 41.88–42.73% and 52.12–53.04% at one worker, or 39.97–40.34% and 48.28–49.21% at twelve. These two signing results depend on the counter selected for that single message.

An earlier single-lane Apple M5 Pro benchmark measured 24.96, 24.97 and 27.44 µs to verify the fixed 32-byte message at 2,044, 2,108 and 4,096 bytes respectively. ECDSA verification including key and signature parsing took 14.14 µs with libsecp256k1 v0.8.0. These are historical measurements on that machine. Cross-build latency comparisons require the key, messages, processor, thread count and timed operations used in each run.

### Optional public-node signing cache

The cache stores deterministic XMSS nodes. It binds them to the public key, backend and hypertree parameters. At a subtree height of ten, a top-tree hit saves 533,996 signing compressions. A middle-tree hit saves a further 533,996. Eager initialization builds every supported middle tree. Lazy initialization builds a missing tree on demand and publishes its nodes after a successful signature. Concurrent calls may duplicate temporary work before one copy is retained. Signing can fall back to ordinary tree construction if a lazy allocation fails. The cache header documents ownership, concurrent access and how to release a cache. [Cache API](src/bgs2p.h)

For the 4,096-byte primary profile, the following are **retained heap bytes on LP64**. The storage query includes the 1,024-entry middle-tree pointer table whenever that table exists.

| Cache state | Node bytes | Pointer-table bytes | Retained heap bytes |
| --- | ---: | ---: | ---: |
| Top tree only | 32,752 | 0 | 32,752 |
| Lazy, before first middle tree | 32,752 | 8,192 | 40,944 |
| Eager or fully populated lazy | 33,570,800 | 8,192 | 33,578,992 |

Each additional lazy middle tree retains 32,752 bytes. The caller-owned cache object is another 104 bytes on the measured LP64 build. Allocator overhead and temporary working memory are additional. The legacy byte-count query reports node payload. The storage query adds the pointer table. In the fixed 25-message primary corpus, all 25 signatures selected different middle trees. An initially lazy cache would therefore miss every middle tree in that corpus. The timed replay used top-only and eager caches.

When creating a new key, `bgs_keygen_cached` retains the top tree built during key generation. For the 4,096-byte primary, top-only or initially lazy setup costs 534,527 compressions with the combined API and 1,069,054 with separate key generation and cache initialization. Eager top-and-middle setup costs 547,890,175 combined and 548,424,702 separately. These operation counts are distinct from the separate cache-construction timings above. [Cache and key-generation API](src/bgs2p.h)

## Security claims supported by the manuscript

The full signer derives its 16-byte randomizer from the message key, caller randomness and message. In the ideal-interface experiment, repeated calls on the same randomizer input return the same ideal value. Conditioning an independent fresh encoder row on acceptance gives the stated address, path and code-rank distributions. The paper uses these distributions in the classical covered-encoding analysis. The standalone few-time fixtures use address zero and fall outside the full-signer argument.

For the classical ideal tweakable-hash model, the uncovered branch satisfies **U_ROM ≤ (q_TH + V_TH)/2¹²⁸ + U_open**. The explicit term covers fresh random-oracle outputs matching a designated honest target for the queried tweak. The residual U_open covers adaptive interaction with honest inputs whose opening is still hidden. A bound on that residual requires a separate argument. The ten address-type tags and field widths support the logical-location accounting for the shipped hypertree profiles. Repeated evaluations of a logical location reuse its tweak.

At 2⁴⁰ signing queries and the stated public-query caps of 2⁶⁴, the quantified terms in the classical ideal-interface bound sum to less than 5.960465 × 10⁻⁸. The full expression adds U_open. Here V_TH counts logical tweakable-hash queries, including 1,083 for the 4,096-byte primary and 1,005 for the 4,112-byte paired profile. The compression totals in the parameter table account for different work. The independent static-transcript quantum search bound at coverage probability 2⁻¹²⁸·⁰⁰² is about 0.24965 at 2⁶² queries and 3.99446 before capping at one at 2⁶⁴ queries. Adaptive quantum signing, concrete shared-hash instantiation, and standard-model multi-target reductions remain open. [Security model and assumptions](paper/bgs_2p_paper.tex)

## Reproduction

The README gives package-root commands for the C suites, three audited parameter programs, search runners and manuscript. The Phase 3 code constructs its local probability tables from integer or rational counts and then uses non-negative float64 aggregation for the heavy-guard and uncoupled 4,096-byte rows, including the 1,078-verification case. For 4,112 bytes it propagates the integer-derived coefficients in 80-digit Decimal arithmetic. The 128f standalone audit runs through the Phase 1 entry point. [Commands and source](README.md)

The upstream patch changes the evaluator, batch search and frontier regression. Its regression compares historical fixtures and checks improved frontier rows using the upstream cost and tie-break rules. A fresh batch run may discover rows omitted by an earlier completed search. The search skips high-load cells when they exceed its documented tail limits. [Patched API and regression procedure](patches/PR_DESCRIPTION.md)

The C correctness driver covers 22 scheme/backend rows. The benchmark driver pins 14 known-answer cases, 12 using SHA-256 signatures and two using Keccak. For every case, the expected digest is SHA-256 of the public seed, public root, big-endian FTS counter and complete signature. Two threshold variants choose the same counter on this fixed 73-byte vector, giving 13 distinct expected digests. The cache lifecycle tests exercised allocation failure, fallback, delayed publication and retry. Four concurrent cold callers requesting the same middle tree obtained identical signatures and published one retained copy. The same deterministic test also passed under ThreadSanitizer on macOS. These tests establish behavior on the exercised inputs. [Reference test driver](src/test_and_bench.c) · [Known-answer driver](src/bench_hw_mt.c)

The manuscript build, portable and ARM verification commands, and CI configuration are available with the source. [Manuscript](paper/bgs_2p_paper.tex) · [Workflow](.github/workflows/ci.yml)
