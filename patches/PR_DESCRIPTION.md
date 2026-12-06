# Evaluate high-load BGS-CC addresses and model weighted, guarded and paired codes

This patch updates `model/model.py`, `scripts/bgs_cc_search.py` and `tests/test_model.py` against `BlockstreamResearch/SPHINCS-Parameters` commit `b84af7a921639217e6f5e3368294bca5facd735a`.

## High-load address thinning

At a signing budget of 2⁴⁰ and address height 30, an address receives 1,024 queries on average. The original 160-query address cutoff gives a 17.7830-bit coverage score for the uniform `K=2, L=4, r=11, b=6, u=3, c=[1,2,2,1,2], E=4, delta=28672` instance. Summing the centered address distribution, then the conditional bucket distribution, gives **128.13008678 bits**. A fresh single-code batch search and frontier export retain the `d=3, w=16` hypertree for this instance. Its signature is 4,096 bytes.

The batch search retains its existing path when `q_s_log2 - h <= 5`. At higher means the batch search skips cells with `b=0`, an address-band span above 16,384, an upper-band bucket mean of at least 160, or a bucket tail above 2⁻¹⁷² at the 160-query cap. For example, `h=28, b=7` at 2⁴⁰ is skipped. An omitted cell can satisfy the model's cost and security thresholds. The scalar evaluator can check such a cell individually where its inputs are supported. To search already-completed codes again, start with a new `--sets` path. Existing `q<Q>_sets.json` files mark those codes done, and `--frontier-only` reuses stored candidates.

## Model interface

- `weights` supplies positive integer weights for the inner constant-sum code. `cb, Eb, cu, Eu` specify the two independently and uniformly sampled upper guard codes.
- `couple=2` samples adjacent inner layers from a doubled constant-sum code. In a weighted pair, each prior word and the target word contribute their full integer mass. For odd `r`, the C encoder places the single layer at layer zero and pairs the following layers. The coverage recursion uses that order. A zero-capacity leaf still requires a leaf opening.
- The coverage calculation uses exact integer inclusion–exclusion for the local transition coefficients, followed by binary64 normalization and propagation. Analytic tail bounds account for truncated query counts. `_binom_log_choose` uses a falling-product expression or a power-sum expansion for small `k/n` and a difference of log-gamma values in its general branch. Its rounding error depends on the arguments.

## Model comparisons

Sizes below include the hypertree. Signing counts are expected SHA-256 compressions. Coverage bits measure a modeled covered encoding at the stated budget. The pinned 4,160-byte row is the smallest among the stored 2⁴⁰ sets passing the specified report bounds.

| Signing budget and profile | Signature | Key generation | Signing | Verification | Coverage bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2⁴⁰, pinned upstream uniform minimum, δ = 43,008 | 4,160 B | 534,527 | 4,422,812 | 1,043 | 128.0485 |
| 2⁴⁰, K = 2 uniform, δ = 28,672 | 4,096 B | 534,527 | 4,432,068 | 1,136 | 128.1301 |
| 2⁴⁰, K = 2 weighted, δ = 41,984 | 4,096 B | 534,527 | 4,317,255 | 1,114 | 128.0247 |
| 2⁴⁰, K = 1 weighted pairs, δ = 24,832 | 4,112 B | 534,527 | 4,423,689 | 1,036 | 128.0024 |
| 2⁴⁰, K = 1 uniform pairs, δ = 34,944 | 4,128 B | 534,527 | 4,371,304 | 1,036 | 128.0045 |
| 2²⁰, heavy upper guards, w = 16, δ = 176 | 2,044 B | 534,527 | 62,741,055 | 1,046 | 128.0336 |
| 2²⁴, heavy upper guards, w = 16, δ = 176 | 2,108 B | 2,138,111 | 65,948,221 | 1,050 | 128.0336 |
| 2²⁸, heavy upper guards, w = 16, δ = 176 | 2,172 B | 8,552,447 | 78,776,891 | 1,054 | 128.0336 |

The 4,096-byte weighted profile saves 64 bytes and 105,557 signing compressions against the pinned 4,160-byte row, with 71 additional verification compressions. The heavy-guard `w=16` rows save 64 bytes against the pinned upstream minima and have the same key-generation costs as the fastest-signing upstream rows at those sizes. Their key-generation counts are roughly half those of the earlier Meridian light-guard profiles.

## Regression coverage

`make check-local` runs the patched model and batch-search tests. The extension cases check the 4,112-byte profile against the companion 80-digit Decimal result of **128.002419640965 bits** and the 1,828-byte standalone `128f` model against **128.269627534693 bits** for the outermost singleton. A small case with both upper guards and a weighted pair has an independently countable one-query contribution. The companion `scripts/check_legacy_parity.py` compares all 88 fixture-derived evaluations with the pinned unpatched model, including the binary64 representation of floating results.

The upstream regression keeps checking all historical rows for the sampled codes. If newly feasible `K>1` candidates displace a high-load `K=1` row, it recomputes the original `K=1` result and verifies that the retained alternatives win under the search's same-height, same-size cost ranking. At 2⁶⁰, one 3,268-byte example drops from 114,330,532 signing and 281 verification compressions to 107,372,044 and 276, respectively. The historical stored frontiers remain available for comparison.

Run these commands from the release directory with Git, Python 3, NumPy and Node.js available.

```sh
meridian_patch="$PWD/patches/sphincs_parameters_bgs2p_bgs1_bgs5.patch"
run_dir="$(mktemp -d)"
upstream_dir="$run_dir/SPHINCS-Parameters"
git clone https://github.com/BlockstreamResearch/SPHINCS-Parameters.git "$upstream_dir"
git -C "$upstream_dir" checkout --detach b84af7a921639217e6f5e3368294bca5facd735a
mkdir "$run_dir/original"
git -C "$upstream_dir" archive HEAD model/model.py parameters.json third_party | tar -x -C "$run_dir/original"
git -C "$upstream_dir" apply --check "$meridian_patch"
git -C "$upstream_dir" apply "$meridian_patch"
python3 scripts/check_legacy_parity.py "$run_dir/original/model/model.py" \
  "$upstream_dir/model/model.py" "$upstream_dir/tests/fixtures.json"
make -C "$upstream_dir" check-local
```
