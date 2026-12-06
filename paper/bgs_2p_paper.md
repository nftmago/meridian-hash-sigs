# Product-Guarded Top Trees, Tilted Antichains, and Pairwise Layer Coupling for Compact Stateless Hash-Based Signatures

**Max von · December 2026**  
[nftmago@gmail.com](mailto:nftmago@gmail.com)

**Predominantly AI-generated work**

## Abstract

Blockstream Research’s BGS-CC parameter search at commit `b84af7a` misses a qualifying **4,096-byte uniform signature** at a budget of $2^{40}$ signatures. The evaluator stops summing at 160 signatures per address when the mean is 1,024. It reports **17.782971 modeled coverage bits** for this candidate. An independent interval calculation gives **128.130087 bits**, above the **128.002-bit** search threshold. The conservative cutoff changes which parameters qualify. [Numerical reproducer](https://github.com/BlockstreamResearch/SPHINCS-Parameters/issues/23) · [Proposed correction](https://github.com/BlockstreamResearch/SPHINCS-Parameters/pull/24)

We study three changes to the BGS-CC few-time signature (FTS) under a WOTS+C hypertree. For a budget of $Q=2^{40}$ signatures, a separate 4,096-byte candidate with weighted sampling satisfies the cost filters in BlockstreamResearch's report. It saves 64 bytes and 105,557 expected SHA-256 signing compressions against the smallest qualifying row in the pinned search, at an increase of 71 verification compressions. For $Q=2^{20},2^{24},2^{28}$, product guards give complete signatures of 2,044, 2,108 and 2,172 bytes at $w=16$. Each saves 64 bytes against the corresponding published minimum. Under these smaller-budget constraints, the fastest upstream rows tied for minimum size use fewer signing and verification compressions.

The numerical screen estimates how often a fresh encoding is accepted and covered. In the classical ideal-interface model, the analysis bounds covered forgeries and wrong-input matches against the honest hash targets. For the two named profiles, Lean connects the FTS and three WOTS+C/XMSS stages to the disclosures in a same-key, same-profile history. It classifies accepting signatures and bounds the number of target locations. Numerical bounds for adaptive forgery on SHA-256 and Keccak-256 remain open. Honest Keccak signatures demonstrate why each profile needs an independently generated key. The quantum result applies to search with an independent static transcript. The implementation interleaves independent ARM SHA-256 operations and optionally caches public Merkle nodes. At the primary 4,096-byte profile, two cached layers save exactly 1,067,992 SHA-256 compressions per successful warm signature. [Full manuscript](bgs_2p_paper.tex)

## 1. Protocol and counting conventions

Ren and Yu introduced BGS-CC as an FTS based on guarded sharing in a directed acyclic graph. Their work already reported a complete 2,228-byte signature at $Q=2^{24}$. BlockstreamResearch's parameter explorer combines that component with a WOTS+C hypertree. We use their pinned commit b84af7a921639217e6f5e3368294bca5facd735a. Throughout, $Q$ counts signatures made with one key. Sizes include both the FTS and hypertree when a row is labeled **complete**. An **FTS** row measures the component only. [Ren and Yu](https://eprint.iacr.org/2026/2502) · [WOTS+C](https://eprint.iacr.org/2022/778) · [Pinned upstream search](https://github.com/BlockstreamResearch/SPHINCS-Parameters/tree/b84af7a921639217e6f5e3368294bca5facd735a)

| Mechanism | Encoding in the reference implementation | Cost effect |
| --- | --- | --- |
| BGS-2P, product guards | The upper bucket and initial-owner paths have separate constant-sum codes. Each samples its own code uniformly, independently of any inner tilt. | Uses the siblings already present on the wire. The added graph work in the heavy-guard example is about 0.073%. Verification includes the upper guard chains. |
| BGS-1, tilted antichains | Each inner word $e$ has integer multiplicity $\prod_j w_j^{e_j}$. Dynamic-programming unranking samples the resulting distribution. | The graph and wire layout stay fixed. The number of encoder hash blocks can change. The 4,096-byte comparison uses three blocks under either distribution, whereas the 1,012-byte uniform and tilted profiles use two and four. |
| BGS-5, coupled layers | Two successive layers share a word in $\mathcal C(c\mathbin{\Vert} c,2E)$. A joint tilt repeats the weights on both halves. With an odd layer count the outermost layer, layer 0, is the singleton. For five layers the remaining pairs are (1,2) and (3,4). | The sum of chain steps over each pair is fixed. Changing word cardinality or weight can change encoder work. |

The implementation starts a path in the layer-0 initial-owner tree. Its transition order for five layers is single, pair, pair. Reversing that order gives different coverage estimates even though the serialized size and modeled cost agree. The standalone FTS harness sets its address to zero. Its byte counts, round trips, and timings describe component behavior. The modeled FTS coverage numbers assume independent addresses under the stated hypertree height.

We write $g=-\log_2 p_{\mathrm{cov}}(Q)$ for raw coverage bits and $s=-\log_2(\alpha p_{\mathrm{cov}}(Q))$ for accepted coverage bits, where $\alpha$ is the encoder acceptance probability. The tables use $s$. The search requires $s\ge128.002$ and at least 64 bits in the counter-exhaustion screen. For the upstream three-set-bit rule, find the largest allowed integer threshold and keep its three highest set bits. Retaining only the top three adjacent bit positions gives a different rule. Explicitly fixed thresholds identify alternate test vectors.

## 2. Complete signatures

### Bitcoin report filters at $Q=2^{40}$

The filters are KG $\le584{,}702$, SG $\le4{,}436{,}400$, VF $\le1{,}754$, and VF/bytes $\le2193/7856$. KG, SG and VF denote key-generation, expected signing and verification SHA-256 compressions. The complete signature has a 32-byte public key. Its default randomizer is 16 bytes. The verification counts in this table follow the upstream message-hash convention $C_{\mathrm{HMSG}}=4$.

| Profile | Bytes | Threshold $\delta$ | SG | VF | VF/bytes | Accepted bits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Pinned upstream minimum, $K=1$ | 4,160 | 43,008 | 4,422,812 | 1,043 | 0.2507 | 128.0485 |
| Uniform pairs, $K=1$ | 4,128 | 34,944 | 4,371,304 | 1,036 | 0.2510 | 128.0045 |
| Weighted pairs, $K=1$ | 4,112 | 24,832 | 4,423,689 | 1,036 | 0.2519 | 128.0024196410 |
| Uniform, $K=2,\ E=4$ | 4,096 | 28,672 | 4,432,068 | 1,136 | 0.2773 | 128.1301 |
| Tilted, $K=2,\ c=(1,2,2,1,2)$ | 4,096 | 41,984 | 4,317,255 | 1,114 | 0.2720 | 128.0247 |
| Same code, alternate fixed threshold | 4,096 | 40,960 | 4,320,023 | 1,114 | 0.2720 | 128.0603 |
| Tilted, $K=2,\ c=(1,1,2,1,2)$ | 4,096 | 20,992 | 4,348,193 | 1,092 | 0.2666 | 128.0191 |
| Tilted, $K=2,\ c=(1,1,1,2,2)$ | 4,096 | 57,344 | 4,377,441 | 1,092 | 0.2666 | 128.1923 |
| Tilt with uniform initial-owner guard, $K=2$ | 4,096 | 26,624 | 4,431,817 | 1,078 | 0.2632 | 128.0040 |

These rows have KG 534,527. The primary 4,096-byte code uses $h=30,d=3,w=16,L=4,r=11,b=6,u=3,E=3$ and inner weights $(1,3,4,4,4)$. At that shape, the raw coverage score rises from 110.0288 for uniform words to 111.2681 for the tilt. At fixed $\delta=32{,}768$, the uniform 4,128-byte pair profile has 128.0973 bits and expected SG 4,380,410. The corresponding C timing refers to that fixed threshold. The model's three-set-bit choice is 34,944, shown in the table. The 4,112-byte weighted-pair row uses $h=30,d=3,K=1,L=4,r=24,b=6,u=3,c=(0,1,1,1,2),E=2$ and weights $(1,2,3,4,4)$. Its verification costs 78 fewer compressions than the primary 4,096-byte row.

The independent baseline scan covered all 121,410 retained upstream rows and their admissible WOTS+C hypertrees. The sole minimum-size row under these filters was 4,160 bytes. Upstream separately documented a 603-code trial that reached 4,112 bytes and an unconverged search. That trial establishes an additional size comparison. Its sizes alone do not establish the profile or costs of our weighted-pair row. [Upstream search scope and trial](https://github.com/BlockstreamResearch/SPHINCS-Parameters/blob/b84af7a921639217e6f5e3368294bca5facd735a/docs/bgs_cc.md#what-the-numbers-rest-on)

### Smaller-budget MinSize filters

The following comparison uses $d\ge2$, expected total SG $\le 2^{27}$, and $w=16$. At each upstream minimum we select the fastest signer among tied sizes. The heavy-guard candidate has the same KG as this comparator at each budget. Relative to our earlier light-guard implementation at $w=16$, reducing $h$ by two at $d=2$ roughly halves KG.

| $Q$ | Pinned bytes | Heavy-guard bytes | Both KG | Pinned SG | Heavy SG | Pinned VF | Heavy VF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $2^{20}$ | 2,108 | 2,044 | 534,527 | 32,900,414 | 62,741,055 | 787 | 1,046 |
| $2^{24}$ | 2,172 | 2,108 | 2,138,111 | 36,107,580 | 65,948,221 | 791 | 1,050 |
| $2^{28}$ | 2,236 | 2,172 | 8,552,447 | 48,936,250 | 78,776,891 | 795 | 1,054 |

The three heavy-guard profiles use $L=7,r=4,b=4,u=6$, inner capacities $(6,6,7,7,8,8,9,11)$, $E=22$, four upper capacities of 16 with $E_b=32$, and six upper capacities of 10 with $E_u=30$. The inner code has 797,308 words. The two upper codes have 3,281 and 88,913 words. The heavy profiles have $\delta=176$ and 128.0336 accepted bits. At $w=256$, the same heavy guards give 1,532 bytes at $2^{20}$ and 1,596 bytes at $2^{24}$, against upstream minima of 1,596 and 1,660 bytes. Their verification costs rise to 4,638 and 4,642 compressions. The $2^{24}, w=256$ profile retains the previous implementation's KG of 16,801,791.

The light-guard $w=16$ profiles use 2,060, 2,124 and 2,188 bytes, with VF 898, 902 and 906. At $\delta=164$ their accepted score is 128.0052 bits, and expected SG is 51,374,843, 57,789,177 and 83,446,519. At $2^{24}$, the faster of the upstream minimum-size candidates costs 36,107,580 signing compressions. A different tied candidate costs 104,747,438. Choosing between those comparators reverses the direction of the signing comparison. The 2,108-byte heavy profile is 312 bytes smaller than ML-DSA-44's 2,420-byte signature. NIST assigns ML-DSA-44 category 2. This byte comparison does not assign a category to BGS. [FIPS 204, tables 1 and 2](https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.204.pdf)

The table extends the same MinSize comparison to the other reported $w$ and $Q$ choices. “Control” is the size of the corresponding evaluation without top guards in the local search. The five heavy-guard candidates at $Q=2^{20},2^{24},2^{28}$ save 32 bytes against their local controls. For $Q=2^{64},w=16$, the guard and its 3,828-byte control have the same size. The guard reduces expected signing by 13.81% relative to the control's 122,889,303 compressions, at the cost of 45 more verification compressions.

| $Q$ | $w$ | Guarded bytes | Control bytes | $\delta$ | Guarded SG | Guarded VF | Accepted bits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $2^{28}$ | 256 | 1,692 | 1,692 | 176 | 105,638,023 | 4,537 | 128.0950 |
| $2^{40}$ | 16 | 2,492 | 2,492 | 352 | 126,831,922 | 926 | 128.0496 |
| $2^{40}$ | 256 | 2,144 | 2,160 | 448 | 130,802,859 | 6,583 | 128.1699 |
| $2^{64}$ | 16 | 3,828 | 3,828 | 608 | 105,924,189 | 1,455 | 128.0565 |
| $2^{64}$ | 256 | 3,064 | 3,080 | 608 | 121,515,252 | 10,685 | 128.0565 |

## 3. Few-time signatures and parameter searches

The `128s` and `128f` rows below give FTS sizes and costs within a model with $Q=2^{64}$. The baseline `128s` shape has $h=63$ and the `128f` shapes have $h=66$. All thresholds here use the upstream rounding rule. The VF column excludes the separately measured message hashing. For `128s`, weights $(2,3,4,4,4,4)$ on the baseline and tapered capacities increase the raw score by 0.9657 and 2.0822 bits relative to baseline.

| FTS profile | Bytes | $\delta$ | SG | FTS VF | Accepted bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| `128s`, uniform | 1,012 | 311,296 | 157,180 | 295 | 128.0328 |
| `128s`, tilted | 1,012 | 851,968 | 148,703 | 297 | 128.0154 |
| `128s`, tapered and tilted | 1,012 | 1,376,256 | 155,963 | 297 | 128.0508 |
| `128f`, $K=7$, uniform independent layers | 2,020 | 14,680,064 | 7,350 | 275 | 128.0276 |
| `128f`, $K=7$, pairs and outer singleton | 2,020 | 138,477,568 | 7,106 | 275 | 128.002364833 |
| `128f`, $K=6$, pairs and outer singleton | 1,828 | $2^{32}$ | 12,101 | 242 | 128.269627535 |

For the two paired `128f` profiles, comparing at fixed $K$ with independent layers gives raw gains of 2.5914 bits ($K=7$) and 3.4750 bits ($K=6$). The difference between the two paired wire sizes is 192 bytes.

### Six-code comparison of layer grouping

The table compares raw scores before encoder acceptance. All rows have $E=2$. For each shape we compared single layers, pairs and triples. The $L=2$ rows have $Q=2^{64},K=6,b=1,u=2$. The other rows have $Q=2^{40},K=1,b=6,u=3$. Layer counts are multiples of six, so singleton placement plays no role here.

| $L$ | Inner capacities | Layers | Single | Pair | Triple |
| ---: | --- | ---: | ---: | ---: | ---: |
| 2 | 1,1,2 | 6 | 120.3029 | 123.5116 | 123.3237 |
| 2 | 1,2,2 | 6 | 126.3585 | 128.3086 | 128.2069 |
| 3 | 0,1,1,2 | 18 | 44.4604 | 45.4014 | 45.2581 |
| 4 | 0,1,1,1,2 | 24 | 108.5952 | 109.6225 | 109.1668 |
| 4 | 0,0,1,1,2 | 24 | 104.6540 | 106.2227 | 105.3814 |
| 4 | 0,1,1,1,1 | 24 | 103.6635 | 103.0360 | 102.3813 |

Pairwise coupling led on five tested codes. The flat-capacity control favored single layers. These observations describe the six parameter sets in the table.

At $Q=2^{40}$, the combined grid examined 10,640 configurations, including 7,040 with all three extensions and 3,600 controls. With uniform upper guards and the C encoder's singleton placement, 31 configurations passed at 4,096 bytes and five passed at 4,112 bytes. The closest sub-4,096-byte relaxed estimate was 126.464 bits at 4,064 bytes, 1.538 bits short of 128.002. This leaves the optimum outside the searched space open. [Combined sweep](../scripts/sweep_q40_3way_combo.c) · [Six-code study](../scripts/phase3_multi3way.c)

The separate 5,568-configuration unpaired search found 87 passing rows, all at 4,096 bytes. Its closest sub-4,096-byte relaxed estimate was 127.455 bits at 4,064 bytes. Grid counts can include different parameters with the same score. The 1,078-VF row uses $c=(0,1,1,2,2)$, $E=3$, tilt $(1,3,4,4,4)$, and a uniform initial-owner guard with capacities $(0,1,2)$ and $E_u=1$. The modeled score is 128.0040439990. A supplemental C sign/verify check on a 73-byte message counted 1,078 SHA-256 compressions. This profile costs 114,562 more expected signing compressions and 36 fewer verification compressions than the primary 4,096-byte row. [Unpaired sweep](../scripts/phase3_q40_combo.c)

## 4. What the security estimates establish

The signing budget $Q$ counts requests under one key. Let $\beta_Q$ upper-bound the probability that a fresh row is both accepted and covered by $Q$ independent honest encodings. The adaptive classical covered-encoding resistance (ACER) experiment caches the randomizer for repeated inputs $(a,m)$. A new input receives an independent uniform draw. For the reduction, a successful signing query also reveals the digest and accepted encoding already computed by the challenger. Let $A=2^{8n_R}$, $B=2^{256}$, let $q$ count external digest and encoder-block queries and let $a_m$ count distinct signing inputs at message $m$. With per-row acceptance probability $\alpha$, the covered bound, capped at one, is

$$
\frac{\mathbb E[\sum_m \binom{a_m}{2}]}{A}
+\frac{\binom{Q+q+1}{2}}{B}
+Qq\left(\frac1A+\frac1B\right)
+Q(1-\alpha)^{2^{32}}+(q+1)\beta_Q .
$$

For the primary 4,096-byte and paired 4,112-byte profiles, each logical non-counter node or chain step has its own tweak. Repeated evaluations of one location use the same tweak. In the ideal model, the manuscript bounds matching a canonical output on a different input, including the specified WOTS+C counter case. For an uncovered forgery, the resulting bound is

$$
U_{\rm ROM}\le (q_{\rm TH}+V_{\rm TH})/2^{128} + U_{\rm open}.
$$

Here $q_{\rm TH}$ counts external classical tweakable-hash queries and $V_{\rm TH}$ counts logical verifier queries to that interface. The primary 4,096-byte profile uses 1,083 such queries, while the paired 4,112-byte profile uses 1,005. On the 73-byte message, the full SHA-256 verifier takes 1,114 compressions for the 4,096-byte profile and 1,036 for the paired 4,112-byte profile. These counts include message processing and hashes that require multiple compressions. $U_{\rm open}$ is the unresolved probability of a valid uncovered forgery without the wrong-input match. The structural result below identifies a target location for an opening. Bounding the chance that adaptive signing responses and public hash queries let an attacker supply the corresponding value remains open.

For $n_R=16$, $Q=2^{40}$, $q_{\rm prf},q,q_{\rm TH}\le2^{64}$, $\beta_Q\le2^{-128.002}$ and $Q(1-\alpha)^{2^{32}}\le2^{-64}$, the quantified terms of the classical ideal-interface analysis, including the message-PRF term $q_{\rm prf}/2^{128}$, sum to less than $5.960465\times10^{-8}$. The full bound retains $U_{\rm open}$.

For fixed SHA-256 or Keccak-256, matching an earlier outer digest on a fresh verification identity gives two distinct inputs with the same 256-bit hash. A wrong input that matches the canonical tree value gives equality of the first 128 bits. The manuscript proves these implications and explains why a different digest can still select covered openings. A numerical bound on that event and on recovering an authentic value outside the forward closure of earlier disclosures remains open.

The independent static quantum experiment gives the searcher $Q$ honest accepted encodings and a fresh, independent encoder. The proved ceiling is $\min(1,(2q+1)^2\beta_Q)$. At $\beta_Q=2^{-128.002}$ it is about 0.250 at $q=2^{62}$ and reaches one at $q=2^{64}$. Adaptive quantum signing, standard-model multi-target reductions and instantiation of the independent interfaces with the concrete SHA-256 or Keccak backends remain open. The complete signatures here use a 16-byte randomizer. [Experiments and assumptions](bgs_2p_paper.tex)

### A checked theorem for a fixed key, profile and backend

The theorem `Meridian.FourStageSecurity.classify_public_wire` in `MeridianFourStage.lean` covers the primary 4,096-byte and paired 4,112-byte profiles. It uses the word-level equations for SHA-256 or legacy Keccak-256 and assumes the published root was generated by the corresponding signing model. For each successful prior attempt, a receipt identifies a verified signature under the same public key, backend and profile, equates its bytes to the staged signing bytes, and equates its decoded address to the signer’s assigned address. The candidate’s message, public key and signature determine its encoder row, the FTS opening and all three WOTS+C/XMSS addresses. Lean derives the FTS signing root and checks each handoff to the next stage on the way to the published root.

A location is *structurally available* if it was disclosed or can be computed from disclosures using the modeled public operations. At a WOTS keypair a chain position becomes available precisely when an earlier successful record disclosed that position or an earlier one on the same chain. For every accepted candidate at least one of the following statements holds.

1. The history contains the requisite private FTS site visits. This test is necessary for all the openings to be covered. A history can pass it and still lack an opening.
2. An ordinary hash at the same physical address matches the canonical output on a different input.
3. A WOTS counter hash at the same keypair matches for a different child message.
4. The verifier uses an authentic operand outside the structural closure, and the selected hash computes the canonical value at a public target location.

For $s$ successful responses the target table has at most $1+254s$ slots for the 4,096-byte profile and $1+255s$ for the 4,112-byte profile, counting duplicates. The bounds count the published root and the words in returned signatures. Relating a selected canonical label to the returned C bytes requires the corresponding signing and readback bindings. The number of slots gives no probability for recovering a hidden operand from such key-dependent targets.

A separate experiment used all $2^{16}$ zero-extended big-endian 256-bit digests for integers 0 through 65,535 and the 16 counters from 0 through 15. Of the $2^{20}$ pairs per profile and backend, the C encoder accepted 4 and 12 on SHA-256 and Keccak for 4,096 bytes, and 3 and 6 for 4,112 bytes. Within each bank every accepted pair had a distinct address. Lean proves the implication from that uniqueness to zero fresh-digest coverage when both the candidate and every returned signing row are in that same bank. The general game allows arbitrary valid digests and counters. A numerical bound there still requires bounding adaptive coverage, recovery of authentic values outside the closure and wrong-input matches on the shared fixed hash. A fresh message repeating a digest also needs separate accounting.

**Key provisioning.** Generate an independent key for each profile and bind it to that profile. The C verifier takes the scheme separately from the key, whose fields contain no profile identifier. In honest Keccak histories using one key for both profiles, 98 shared FTS addresses had different input and output bytes. One bottom WOTS keypair signed two different child roots, with different disclosure positions on every one of its 32 chains. This violates the single-message-per-WOTS-key property used in the proof when histories from both profiles are pooled. The SHA-256 sample contained 311 shared ordinary sites and showed no conflict. Cross-profile security remains unproved for either backend.

Independent kernel replay verified all 96 Lean modules. Four C captures agreed with Lean on all 16 recovered stage roots and all 12 WOTS counter digests. The 164 honest signing responses in the history tests exercised 171,216 hash calls across the four profile/backend histories. A universal refinement covering the C parser, signer staging, caches, workers and hash implementations remains open. These results support a structural theorem and a research implementation. [Proofs and replay instructions](../artifacts/meridian-unified-graph-proofs.zip) · [Matching C source](../artifacts/meridian-tested-source.zip)

## 5. Implementation and reproducibility

The C99 reference implements all three extensions with SHA-256 and Keccak. Benchmarking uses fixed keys and messages. Expected SG in the model averages over the rejection counter, whereas timed signing uses an individual test vector. Verification is single-threaded in every configuration. The 12-thread setting applies to key generation and signing.

| Complete profile | 73-byte input, 12-thread KG / SG (ms) | 32-byte input, single-thread VF in the matched harness (µs) | SHA-256 VF compressions (73-byte / 32-byte input) |
| --- | ---: | ---: | ---: |
| Heavy guards, 2,044 B | 1.26 / 109.9 | 24.956 | 1,046 / 1,045 |
| Heavy guards, 2,108 B | 4.54 / 102.8 | 24.974 | 1,050 / 1,049 |
| Tilted, 4,096 B, $\delta=41{,}984$ | 1.76 / 10.5 | 27.442 | 1,114 / 1,113 |

On the same Apple M5 Pro, the matched harness measured 14.136 µs for libsecp256k1 v0.8.0 ECDSA including public-key and signature parsing. BGS verified the 32 input bytes as a message. ECDSA used the same bytes as an already prepared digest. The three BGS times were 1.77–1.94 times the ECDSA time. An internal driver measured 22.5–24.1 µs for those three profiles on 32-byte inputs. Its 19.3–19.7 µs observations were for the light-guard 2,060/2,124-byte cases at fixed $\delta=160$. [libsecp256k1 release](https://github.com/bitcoin-core/secp256k1/releases/tag/v0.8.0)

For SHA-256 the measured total is FTS + hypertree + 4 (73-byte input), or FTS + hypertree + 3 (32-byte input). For Keccak, both tested input lengths add one permutation to the FTS and hypertree count. The 1,828-byte FTS has 242 FTS operations and 246 total SHA-256 compressions or 243 total Keccak permutations on the 73-byte input. Digest widths, message lengths, public key lengths and the 16-byte default randomizer refer to separate fields. The 4,112-byte weighted-pair row has no matched 32-byte timing.

### Fixed-vector timing context

The earlier implementation driver also recorded the following fixed-vector measurements on the same platform. Each cell gives key generation and signing in milliseconds, followed by single-thread verification of a 73-byte input in microseconds. The scalar column runs without ARM SHA-2 instructions. The right column uses twelve threads in key generation and signing.

| Profile and fixed threshold | Hash | Scalar 1T, KG / SG / VF | Native 1T, KG / SG / VF | Native 12T, KG / SG / VF |
| --- | --- | ---: | ---: | ---: |
| FTS 1,828 B, $\delta=2^{32}$ | SHA-256 | 3.73 / 3.27 / 46.4 | 0.27 / 0.27 / 5.36 | 1.05 / 1.15 / 9.95 |
| FTS 1,012 B, $\delta=1{,}310{,}720$ | SHA-256 | 21.4 / 21.9 / 43.0 | 3.24 / 3.22 / 6.69 | 4.97 / 4.65 / 8.82 |
| Complete 4,096 B, $\delta=41{,}984$ | SHA-256 | 74.9 / 595 / 161 | 11.6 / 86.8 / 24.2 | 1.76 / 10.5 / 26.5 |
| Complete 4,128 B, $\delta=32{,}768$ | SHA-256 | 75.5 / 603 / 147 | 11.6 / 87.9 / 22.3 | 1.35 / 9.53 / 22.4 |
| Complete 2,044 B, $\delta=176$ | SHA-256 | 76.9 / 5,490 / 148 | 11.8 / 899 / 22.6 | 1.26 / 109.9 / 22.5 |
| Complete 2,108 B, $\delta=176$ | SHA-256 | 305 / 5,230 / 148 | 46.9 / 827 / 22.7 | 4.54 / 102.8 / 22.8 |
| Complete 2,172 B, $\delta=176$ | SHA-256 | 1,210 / 9,920 / 149 | 186 / 1,670 / 22.9 | 17.7 / 183.3 / 22.7 |
| Complete 2,060 B, $\delta=160$ | SHA-256 | 155 / 14,300 / 128 | 24.2 / 2,680 / 19.6 | 2.53 / 274.1 / 19.5 |
| Complete 2,124 B, $\delta=160$ | SHA-256 | 620 / 7,130 / 128 | 93.8 / 1,210 / 19.3 | 8.95 / 134.1 / 19.5 |
| Complete 4,096 B, $\delta=41{,}984$ | Keccak | 163 / 1,300 / 348 | — | 16.0 / 135.3 / 343 |
| Complete 2,108 B, $\delta=176$ | Keccak | 652 / 11,900 / 324 | — | 62.8 / 1,510 / 322 |

### Interleaved ARMv8 SHA-2 scheduling and optional public-node caching

The C99 implementation schedules independent SHA-256 computations in two or four ARM lanes. This includes WOTS+C chains, paired-instance FTS verification, key generation and the FTS counter search. Both the threaded and sequential searches return the first acceptable counter. A WOTS+C layer signals failure if all 32-bit counters are exhausted.

The optional `BgsSignerCache` holds public hypertree nodes. At subtree height 10, rebuilding an XMSS tree costs 534,527 compressions. On a cache hit the signer rebuilds the selected WOTS+C leaf and authenticates ten path nodes, using 531. One hit saves 533,996 and two hits save 1,067,992. At this height the top tree holds 32,752 bytes. The eager cache retains 33,570,800 node bytes plus an 8,192-byte pointer table on the tested 64-bit build. Lazy mode starts with the top tree and pointer table and adds a tree after its first successful use. The caller-owned 104-byte object, temporary buffers and allocator overhead are additional. The API reports node and retained-heap totals separately. [Cache interfaces](../src/bgs2p.h)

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

At 73 bytes, the paired verification-time reductions across the two runs were 26.72–26.78% for 4,096 B, 22.95–23.06% for 2,044 B and 22.48–22.69% for 2,060 B. Uncached signing of one fixed 73-byte message reduced time by 41.88–42.73% on one thread and 39.97–40.34% on twelve for 2,044 B. The corresponding 2,060-byte reductions were 52.12–53.04% and 48.28–49.21%. Fixed-vector measurements depend on the counter selected by that input.

The eager cache took 7.60–8.22 s to initialize on one thread and 684–685 ms on twelve after key generation. Using the mean per-message savings measured against interleaved uncached signing, the projected payback was 506–513 signatures on one thread and 431–437 on twelve. No middle-tree index repeated in these 25 messages, so a lazy cache would have had no middle hit in that corpus.

For a newly generated key, `bgs_keygen_cached` builds the key and cache together. At the primary 4,096-byte profile this uses 534,527 compressions for top-only or initially lazy mode, compared with 1,069,054 for separate checked key generation and cache initialization. Eager top and middle use 547,890,175 together or 548,424,702 separately. These counts apply to setup, independently of the savings per subsequent signature. [Benchmark source](../tools/benchmark/replay.py)

### Test coverage and upstream reproduction

The harness exercises 22 profile/backend combinations with round-trip tests and selected mutations, plus `BgsSignerCache` byte-for-byte parity, exact compression-count savings, key-mismatch rejection, and corrupted-node rejection across `TOP_ONLY`, `LAZY_MID`, and `TOP_MID` modes. It also checks 14 known-answer cases, comprising 12 SHA-256 and two Keccak cases with 13 distinct expected digest values. The additional 4,096-byte profile uses 1,071 verification compressions on 73 bytes and 1,070 on 32 bytes. The 1,012-byte tapered C test uses the fixed threshold 1,310,720. Their outer check hashes the public seed, public root, counter and full signature. These checks establish reproducibility on the fixtures. The auditors use exact integer or rational local coefficients, then nonnegative floating-point transition sums for the main profiles. The weighted-pair 4,112-byte result also has a high-precision calculation. The number of displayed digits describes numerical evaluation within that model.

The upstream patch updates the individual evaluator, the batch search, and the model regression tests at the pinned commit. The original search capped address occupancy at 160. At $Q=2^{40},h=30$, the binomial mean is 1,024, so a bound that treats everything above 160 conservatively obscures usable candidates. The revised calculation sums mass around the mean and bounds the omitted tails. The batch search still has explicit eligibility limits, including adequate address-band capacity and a sufficiently small bucket tail at 160. Historical search files are snapshots. Reproducing membership with the changed evaluator requires a fresh search store. The binomial log approximation has no uniform error guarantee in units of the last binary64 place. Regression checks preserve the historical $K=1$ costs and allow replaced rows in the affected region only when a new same-height, same-size candidate satisfies the upstream cost ranking. [Auditor](../scripts/audit_phase3_exact.py) · [Verification and patch instructions](../README.md)

## Acknowledgments and license

Max von directed the research and takes responsibility for its claims. Google Gemini and OpenAI Codex performed most of the technical work, including developing and refining the methods, writing the implementation and Lean proofs, running the experimental checks, and drafting the manuscript. Reviewers may upload this manuscript to AI systems. The paper is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
