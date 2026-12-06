# Compact stateless hash signatures

This reference implementation and research parameter study cover three extensions of BGS-CC. BGS-1 weights the inner codewords, BGS-2P samples guards on the upper trees, and BGS-5 couples adjacent inner layers. The public key for the hypertree construction is 32 bytes. The code includes portable SHA-256, ARMv8 SHA-2 acceleration and a Keccak backend. [Paper (PDF)](paper/bgs_2p_paper.pdf) · [Markdown manuscript](paper/bgs_2p_paper.md) · [Parameter study](phase3-report.md) · [Upstream patch notes](patches/PR_DESCRIPTION.md)

**A missed 4,096-byte candidate in Blockstream Research’s parameter search.** At a budget of 2⁴⁰ signatures, its BGS-CC evaluator stopped summing at 160 signatures per address when the mean was 1,024. For one uniform candidate, that gave **17.782971 modeled coverage bits**. An independent calculation gives **128.130087 bits**, enough to pass the search’s **128.002-bit threshold**. The cutoff made the search discard a qualifying candidate. These scores measure how often a fresh encoder attempt is both accepted and covered by earlier signatures in the model. The concrete forgery probability remains open. [Pinned upstream code](https://github.com/BlockstreamResearch/SPHINCS-Parameters/tree/b84af7a921639217e6f5e3368294bca5facd735a) · [Reproducer](https://github.com/BlockstreamResearch/SPHINCS-Parameters/issues/23) · [Proposed fix](https://github.com/BlockstreamResearch/SPHINCS-Parameters/pull/24)

**Research release.** The Lean proof covers the primary 4,096-byte and paired 4,112-byte profiles, each under one key and one hash backend. Generate an independent key for each profile and bind the key to that profile. A numerical bound on adaptive forgery for the concrete signature scheme remains open.

The smallest passing signature found at a signing budget of 2²⁰ with Winternitz parameter 16 is **2,044 B**. The smallest found at 2⁴⁰ under the Bitcoin report bounds is **4,096 B**. The decimal targets of 2,000 B and 4,000 B remain open. These figures describe the tested search space.

## Parameters

Coverage bits are the negative base-two logarithm of the modeled probability that a fresh encoder output is accepted and covered by prior openings. Signing work is an expectation over counter searches. Costs in this table are modeled SHA-256 compressions. The reported verification cost for full signatures uses the model's four-compression allowance for message hashing and setup.

| Signing budget and configuration | Signature | Key generation | Signing | Verification | Coverage bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2²⁰, heavy guards, w = 16 | 2,044 B | 534,527 | 62,741,055 | 1,046 | 128.0336 |
| 2²⁴, light guards, w = 16, δ = 164 | 2,124 B | 4,276,223 | 57,789,177 | 902 | 128.0052 |
| 2²⁴, heavy guards, w = 16 | 2,108 B | 2,138,111 | 65,948,221 | 1,050 | 128.0336 |
| 2²⁸, heavy guards, w = 16 | 2,172 B | 8,552,447 | 78,776,891 | 1,054 | 128.0336 |
| 2²⁰, heavy guards, w = 256 | 1,532 B | 4,200,447 | 70,072,465 | 4,638 | 128.0336 |
| 2²⁴, heavy guards, w = 256 | 1,596 B | 16,801,791 | 95,275,151 | 4,642 | 128.0336 |
| 2⁴⁰, pinned upstream minimum | 4,160 B | 534,527 | 4,422,812 | 1,043 | 128.0485 |
| 2⁴⁰, K = 2, tilted, δ = 41,984 | 4,096 B | 534,527 | 4,317,255 | 1,114 | 128.0247 |
| 2⁴⁰, K = 2, tilted with a uniform upper guard, δ = 26,624 | 4,096 B | 534,527 | 4,431,817 | 1,078 | 128.0040 |
| 2⁴⁰, K = 2, tilted, earlier δ = 40,960 | 4,096 B | 534,527 | 4,320,023 | 1,114 | 128.0603 |
| 2⁴⁰, K = 2, uniform | 4,096 B | 534,527 | 4,432,068 | 1,136 | 128.1301 |
| 2⁴⁰, K = 1, tilted pairs | 4,112 B | 534,527 | 4,423,689 | 1,036 | 128.0024 |
| 2⁴⁰, K = 1, uniform pairs, δ = 34,944 | 4,128 B | 534,527 | 4,371,304 | 1,036 | 128.0045 |
| 2⁴⁰, K = 1, uniform pairs, earlier δ = 32,768 | 4,128 B | 534,527 | 4,380,410 | 1,036 | 128.0973 |

The 2,108 B profile is 312 B shorter than ML-DSA-44’s 2,420-byte signature. With the Bitcoin witness discount, the signature bytes alone contribute 511, 527 and 1,024 virtual bytes for the 2,044, 2,108 and 4,096 B profiles, respectively. Transaction overhead is additional.

The three heavy-guard w = 16 rows save 64 bytes against the pinned upstream minima. The fastest-signing upstream rows at those minima have the same key-generation costs. The roughly twofold improvement in key generation is relative to Meridian's earlier light-guard profiles.

The signer and coverage model sample upper guard words uniformly. With an odd number of inner layers they use a singleton at the outermost layer, then adjacent pairs. For the compact 1,828 B 128f few-time component this gives **128.2696 modeled coverage bits** under its modeled address distribution. The standalone benchmark fixes its address to zero. Its 73-byte input consumes 246 SHA-256 compressions or 243 Keccak permutations for a full verification, including message processing.

## Security scope

The tables report the modeled probability that a fresh encoding is accepted and covered by previous disclosures. The classical ideal-interface analysis bounds covered forgeries and wrong-input hash matches. Under its $Q=2^{40}$ example assumptions the quantified terms sum to less than $5.960465\times10^{-8}$. The full bound still includes the probability $U_{\rm open}$ of producing a previously unavailable opening. The quantum search bound assumes a fixed, independently sampled signing transcript and a fresh encoder.

**What Lean proves.** For either named profile, the SHA-256 and legacy Keccak-256 word models decode a public message and signature, verify the FTS stage, then pass each recovered root through the three WOTS+C/XMSS stages to the published root. The theorem assumes correct key generation and a receipt for each successful signing attempt that ties its staged bytes and assigned address to a verified signature under the same key, backend and profile. For every accepted candidate, at least one of four events occurs. The candidate passes a necessary test for coverage by the history, an ordinary hash matches on a different input at the same address, a WOTS counter hash matches for a different child message at the same keypair, or verification uses an authentic operand outside the closure of prior disclosures under the modeled public operations. In the fourth case the selected hash computed the canonical value at one of at most $1+254s$ or $1+255s$ target locations, respectively, for $s$ successful signatures.

**What remains open.** For the fixed backends, repeating a digest on a fresh verification identity yields a full 256-bit hash collision. Matching a canonical tree value on a different input gives equality of the first 128 output bits. Target counts and the coverage test give no small upper bound on an adaptive attacker's success with the actual shared hash. This requires bounds for a fresh digest reusing covered openings, obtaining an undisclosed opening, and the hash-match events. A proof for adaptive quantum queries and a universal proof linking C execution, including signing writes, to the Lean model also remain open. Independent kernel replay covered all 96 Lean modules. The C checks included 164 honest signing responses across the two profiles and both backends. [Proofs and replay instructions](artifacts/meridian-unified-graph-proofs.zip) · [Matching C source](artifacts/meridian-tested-source.zip)

**Why keys belong to one profile.** The C key structs contain no profile identifier. In an honest Keccak experiment sharing one key across the two profiles, the same bottom WOTS keypair signed two distinct child roots and disclosed different positions on all 32 chains. This contradicts the single-message-per-WOTS-key assumption for shared-key use. The SHA-256 sample exhibited no such conflict and gives no cross-profile guarantee. [Security analysis](paper/bgs_2p_paper.md#4-what-the-security-estimates-establish)

## Performance

In an earlier single-lane Apple M5 Pro benchmark, verification of the 2,044 / 2,108 / 4,096 B profiles on the same 32-byte input took 24.96 / 24.97 / 27.44 µs. libsecp256k1 v0.8.0 took 14.14 µs including public-key and DER-signature parsing. The three single-lane BGS profiles used **1.77× to 1.94×** the ECDSA time. The single-lane internal driver used a different 32-byte vector and measured 22.5–24.1 µs for those profiles. For the same three profiles, full SHA-256 verification uses 1,045 / 1,049 / 1,113 compressions on the 32-byte vector and 1,046 / 1,050 / 1,114 on the 73-byte vector.

The ARM SHA-256 path processes independent hashes in two or four lanes. Its optional signer cache retains deterministic public Merkle nodes. On the 4,096-byte profile a top-tree hit saves 533,996 compressions. A top-tree hit plus a middle-tree hit saves 1,067,992. The original one-thread C signing path averages at most 4,317,512 metered compressions on a successful 73-byte message under independent uniform trial hashes. Two hits therefore save at least 24.73% of that expected work. Cache initialization and memory access are additional costs.

Two matched Apple M5 Pro runs compared the pre-interleaving implementation with the interleaved implementation through the public signing and verification APIs. Each run signed the same 25 distinct 32-byte messages in rotating mode order and measured single-threaded verification in 12 alternating batches of 300 calls. Ranges span the two run medians. Each percentage is the median of paired time reductions within a run, relative to the pre-interleaving implementation. Initialization is timed separately.

| 4,096 B, 32-byte messages | 1-thread median, ms | Paired time reduction | 12-thread median, ms | Paired time reduction |
| --- | ---: | ---: | ---: | ---: |
| Pre-interleaving implementation | 90.525–93.064 | — | 10.706–10.826 | — |
| Interleaved, no cache | 65.949–67.761 | 27.44–27.89% | 7.322–7.358 | 31.26–31.34% |
| Interleaved, top cache | 58.461–59.735 | 35.93–36.04% | 6.590–6.645 | 37.66–38.62% |
| Interleaved, eager top and middle cache | 50.354–51.727 | 44.59–44.65% | 5.802–5.838 | 45.67–46.14% |

| Profile | Median before, µs | Median after, µs | Paired verification time reduction |
| --- | ---: | ---: | ---: |
| 4,096 B, tilted | 23.810–25.790 | 17.473–18.977 | 26.40–26.64% |
| 2,044 B, heavy guards | 22.785–24.228 | 17.690–18.682 | 22.44–22.92% |
| 2,060 B, light guards | 19.067–19.113 | 14.713–14.717 | 22.71–23.14% |

The eager cache took 7.60–8.22 s to initialize on one thread and 684–685 ms on twelve after key generation. Using the mean per-message savings measured against interleaved uncached signing, the projected payback was 506–513 signatures on one thread and 431–437 on twelve. No middle-tree index repeated in these 25 messages, so a lazy cache would have had no middle hit in that corpus. [Paired benchmark driver](tools/benchmark/replay.py)

A separate replay on the same 25 messages, before private output staging was added, measured median paired 4,096-byte signing time reductions of 29.50% uncached and 46.13% with the eager cache on one thread, and 31.87% and 46.82% respectively on twelve threads.

### Using the signer cache

Bind each independently generated key to its profile at provisioning. Call `bgs_scheme_init_checked` and keep the initialized scheme immutable. For a new key and cache, call `bgs_keygen_cached`. For an existing key, call `bgs_cache_init` with fresh or previously freed storage. Check return values. Pass the cache and destination capacity to `bgs_sign_into`. A null cache selects ordinary signing. All three signing entry points build signatures in a private buffer and copy the complete result only on success. On failure the destination retains its previous contents and the reported length and metrics are zero. For randomized signing the caller supplies 16 fresh random bytes per call. `bgs_verify` accepts the public key, message and serialized signature. [Public API](src/bgs2p.h)

`TOP_ONLY` precomputes the top tree. `TOP_MID` also precomputes the eligible middle trees. `LAZY_MID` retains each such tree after its first successful use. The cache binds the public seed and root, hash backend and hypertree parameters. Signing and size queries may share a live cache even in single-thread-per-signature builds. Keep the object in place and call `bgs_cache_free` after its users finish. [Cache lifetime and limits](src/bgs2p.h)

For a newly generated key, `bgs_keygen_cached` builds the key and cache together. At the primary 4,096-byte profile this uses 534,527 compressions for top-only or initially lazy mode, compared with 1,069,054 for separate checked key generation and cache initialization. Eager top and middle use 547,890,175 together or 548,424,702 separately. These counts apply to setup, independently of the savings per subsequent signature.

At subtree height 10, the top tree holds 32,752 bytes. All 1,025 trees together hold 33,570,800 node bytes. The middle pointer table takes another 8,192 bytes on a 64-bit-pointer build, for 33,578,992 bytes of retained heap when full. Lazy mode starts at 40,944 bytes and adds 32,752 per populated middle slot. `bgs_cache_bytes_allocated` gives node bytes, and `bgs_cache_storage_bytes` includes the pointer table. The caller-owned cache object (104 bytes in the tested build), allocator overhead and temporary work buffers are separate.

## Reproduce the results

Run these commands from the package root. The C drivers need a C compiler and POSIX threads. The auditors use the Python standard library.

```sh
make -C src test
make -C src test-scalar
python3 scripts/audit_phase3_exact.py
python3 scripts/audit_4096_exact.py
python3 scripts/phase1_exact_audit.py
```

The C regression driver covers 22 parameter/backend combinations. The known-answer driver checks 14 cases across SHA-256 and Keccak, with 13 distinct pinned digests. One 4,096-byte profile uses 1,071 full verification compressions on the 73-byte vector and 1,070 on 32 bytes. [Regression driver](src/test_and_bench.c) · [Known-answer driver](src/bench_hw_mt.c)

The following checks use Python, a C compiler and the Z3 executable. They cover cache path indexing, WOTS chain scheduling, the FTS counter search, and the ARM compression schedule. The formal-check guide lists the precise properties and the assumptions used for each check. [Formal checks](scripts/formal/README.md)

```sh
python3 scripts/formal/check_obligations.py
python3 scripts/formal/check_arm_core.py
python3 scripts/formal/check_scheduler.py
python3 scripts/formal/check_encode.py
python3 scripts/formal/check_stream_arm.py
```

The paired benchmark accepts a baseline source directory. The companion evidence includes the frozen baseline, raw timing rows and build fingerprints. The output path must be new.

```sh
python3 tools/benchmark/replay.py --baseline /path/to/pre-interleaving/src --output timings.csv
```

The Phase 3 auditor builds the heavy-guard local tables with integer and rational arithmetic, then aggregates them in float64. For 4,112 B it derives integer coefficients and propagates them using 80-digit Decimal arithmetic. The modeled coverage score is **128.002419640965 bits** with δ = 24,832. The signing and verification costs satisfy the specified report bounds.

```sh
cc -std=c99 -O3 -pthread -Wall -Wextra -Werror scripts/sweep_q40_3way_combo.c -lm -o /tmp/meridian-q40
/tmp/meridian-q40
cc -std=c99 -O3 -Wall -Wextra -Werror scripts/phase3_multi3way.c -lm -o /tmp/meridian-coupling
/tmp/meridian-coupling
```

The combined grid includes 7,040 entries with all three mechanisms and 3,600 controls. After cost pruning and coverage evaluation, 31 entries pass at 4,096 B and none below it. The six-code study produces all 18 raw scores in manuscript Table 2.

### Apply and test the upstream patch

The patch updates the individual evaluator, batch search, and upstream regression tests. The example creates a new temporary checkout. Upstream's local suite uses Python with NumPy and Node.js.

```sh
meridian_patch="$PWD/patches/sphincs_parameters_bgs2p_bgs1_bgs5.patch"
upstream_dir="$(mktemp -d)/SPHINCS-Parameters"
git clone https://github.com/BlockstreamResearch/SPHINCS-Parameters.git "$upstream_dir"
git -C "$upstream_dir" checkout --detach b84af7a921639217e6f5e3368294bca5facd735a
git -C "$upstream_dir" apply --check "$meridian_patch"
git -C "$upstream_dir" apply "$meridian_patch"
make -C "$upstream_dir" check-local
```

Run a fresh batch search to discover candidates skipped in previously completed searches. The documented load limits still exclude some cells. The patch notes describe when to use the high-precision auditor and how the frontier regression is checked. [Upstream behavior and validation](patches/PR_DESCRIPTION.md)

### Build the manuscript

```sh
(cd paper && tectonic --keep-logs bgs_2p_paper.tex)
```

This local research release includes a GitHub Actions workflow for Linux and macOS. Hosted execution has not been verified for this local package. [Workflow](.github/workflows/ci.yml) · [MIT license](LICENSE)

## License

The manuscript is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The source code is distributed under the [MIT License](LICENSE).
