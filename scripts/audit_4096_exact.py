#!/usr/bin/env python3
"""
Phase-2 Independent High-Precision Audit of the 4,096 B (4.00 KiB) Strict Bitcoin Q=2^40
Report-Bounded Champions (K=2, h=30, d=3, L=4, r=11, b=6, u=3) and K=1 4,112 B Code.

Uses:
  1. Exact integer/Fraction ratios for computed local entries through m=32,
     followed by non-negative IEEE-754 float64 Markov/binomial aggregation matching `model.py`.
  2. Centered binomial thinning for qa ~ Bin(2^40, 2^-30) (mu = 1024) with
     provable geometric-series tail upper bounds (< 2^-170) on BOTH left/right qa tails
     AND the qb > q_b_max tail.
  3. Tests the computed integer threshold cap and the largest threshold at or
     below it containing at most three set bits, against the reference
     Bitcoin Report Bounds (kg <= 584,702, sg <= 4,436,400, sv <= 1,754,
     rho <= 2193/7856, cnt >= 64, bits >= 128.002).
"""
import math
import os
import sys
import time
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_exact_audit import exact_f_table, hypertree_wc, three_bits, _binomial_rows


def binom_log_pmf_exact(n, k, p_log2):
    """Evaluate the binomial log PMF in binary64; use a short product at small k."""
    ln2 = math.log(2.0)
    if k <= 2000:
        lc = sum(math.log(n - i) for i in range(k)) - math.lgamma(k + 1)
    else:
        lc = math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    return lc - k * p_log2 * ln2 + (n - k) * math.log1p(-(2.0 ** (-p_log2)))


def binom_upper_tail_bound(n, k_start, p):
    """Provable upper bound on Pr[Bin(n, p) >= k_start] when k_start > (n+1)p
    via exact geometric-series domination."""
    r = ((n - k_start) / (k_start + 1.0)) * (p / (1.0 - p))
    assert r < 0.99, f"Not in upper tail: r={r}"
    lc = sum(math.log(n - i) for i in range(k_start)) - math.lgamma(k_start + 1)
    lp = lc + k_start * math.log(p) + (n - k_start) * math.log1p(-p)
    return math.exp(lp) / (1.0 - r)


def binom_lower_tail_bound(n, k_end, p):
    """Provable upper bound on Pr[Bin(n, p) <= k_end] when k_end < n*p
    via exact geometric-series domination."""
    r = (k_end / (n - k_end + 1.0)) * ((1.0 - p) / p)
    assert r < 0.99, f"Not in lower tail: r={r}"
    lc = sum(math.log(n - i) for i in range(k_end)) - math.lgamma(k_end + 1)
    lp = lc + k_end * math.log(p) + (n - k_end) * math.log1p(-p)
    return math.exp(lp) / (1.0 - r)


def audit_k2_q40(name, c, E, weights, r=11, b=6, u=3, h=30, d=3, m_cut=32, fixed_delta=None, expected_pass=None):
    t0 = time.time()
    f_bot, W_bot, N_bot = exact_f_table(c, E, m_cut, weights=weights)
    L = len(c) - 1
    t = 1 << L
    K = 2
    q_s = 1 << 40
    ln2 = math.log(2.0)

    # Exact centered qa window [qa_lo .. qa_hi] for Bin(2^40, 2^-30) (mu = 1024):
    qa_lo, qa_hi = 450, 1750
    tail_qa_lo = binom_lower_tail_bound(q_s, qa_lo - 1, 2.0**-30)
    tail_qa_hi = binom_upper_tail_bound(q_s, qa_hi + 1, 2.0**-30)
    tail_qa = tail_qa_lo + tail_qa_hi
    assert tail_qa < 2.0**-170, f"qa tail too large: {tail_qa}"

    # Exact qb max for worst-case qa = 1750 (mean 1750/64 = 27.34):
    qb_max = 140
    tail_qb_worst = binom_upper_tail_bound(qa_hi, qb_max + 1, 1.0 / (1 << b))
    assert tail_qb_worst < 2.0**-170, f"qb tail too large: {tail_qb_worst}"

    in_own = _binomial_rows(qb_max, 1.0 / t)
    in_first = _binomial_rows(qb_max, 1.0 / (1 << u))

    cover_b = [0.0]
    for qb in range(1, qb_max + 1):
        step = [None]
        for j in range(1, qb + 1):
            row = [0.0] * (qb + 1)
            rest = in_own[qb - j]
            for v in range(1, j + 1):
                a = in_own[j][v] * (f_bot[j][v] if j <= m_cut else 1.0)
                if a:
                    for ex, pr in enumerate(rest):
                        row[v + ex] += a * pr
            step.append(row)
        vec = [0.0] + [1.0] * qb
        for _ in range(r):
            vec = [0.0] + [sum(step[j][j2] * vec[j2] for j2 in range(1, qb + 1)) for j in range(1, qb + 1)]
        cover_b.append(sum(in_first[qb][j] * vec[j] for j in range(1, qb + 1)))

    tot = tail_qa
    l1 = math.log(1.0 / (1 << b))
    l63 = math.log(1.0 - 1.0 / (1 << b))
    for qa in range(qa_lo, qa_hi + 1):
        p_qa = math.exp(binom_log_pmf_exact(q_s, qa, h))
        if p_qa == 0.0:
            continue
        lb_a = math.lgamma(qa + 1)
        p1 = tail_qb_worst
        for qb in range(1, min(qb_max, qa) + 1):
            pb = math.exp(lb_a - math.lgamma(qb + 1) - math.lgamma(qa - qb + 1) + qb * l1 + (qa - qb) * l63)
            p1 += pb * cover_b[qb]
        tot += p_qa * (p1**K)

    raw = -math.log2(tot)
    words_tot = (W_bot**r) ** K
    eb = (words_tot - 1).bit_length()
    eta = Fraction(words_tot, 1 << eb)
    blk = -(-(32 + h + K * (b + u + r * L) + eb) // 128)
    own = t * (c[L] + 3) + sum((1 << (j + 1)) * c[j] for j in range(L)) - 1
    gr = K * (1 << b) * (((1 << u) + (r - 1) * t) * own + (1 << u)) - 1
    fsz = 4 + 16 * K * (b + u + r * (L + 1))
    fsv = blk + K * (b + u + r * (E + sum(c[:L]) + L + 1)) + K - 1
    ht = hypertree_wc(h, d, 16)
    cs = 1 << 32
    d_ex = min(cs, math.floor(cs * (2.0**-128.002) / (tot * float(eta))))
    d_3b = three_bits(d_ex)

    print(f"\n[{name}] ({time.time() - t0:.2f}s) | N={N_bot}, W={W_bot}, e_bits={eb}, eta={float(eta):.5f}, blk={blk}")
    print(f"  Provable tails: qa_tail={tail_qa:.2e} (<2^-170), qb_tail={tail_qb_worst:.2e} (<2^-170), m_cut={m_cut}")
    thresholds = [("INTEGER CAP", d_ex), ("3-SET-BIT", d_3b)]
    if fixed_delta is not None:
        assert 0 < fixed_delta <= d_ex
        thresholds.append(("HISTORICAL FIXED", fixed_delta))
    for lbl, dl in thresholds:
        acc = float(Fraction(dl, cs) * eta)
        bits = -math.log2(acc * tot)
        cnt = -(40 + cs * math.log1p(-acc) / ln2)
        sr = math.ceil(Fraction((1 << eb) * (cs + (blk - 1) * dl), dl * words_tot))
        tsz, tsg, tsv = ht["size"] + fsz, ht["sg"] + gr + sr, ht["sv"] + fsv
        rho = tsv / tsz
        rep = (ht["kg"] <= 584702 and tsg <= 4436400 and tsv <= 1754 and rho <= 2193 / 7856 and cnt >= 64 and bits >= 128.002)
        if expected_pass is not None and lbl != "INTEGER CAP":
            assert rep == expected_pass, (name, lbl, rep, expected_pass)
        print(
            f"  {lbl}: size={tsz} B | raw={raw:.4f} | d={dl:>6d} bits={bits:.4f} cnt={cnt:7.1f} | "
            f"kg={ht['kg']:,d} sg={tsg:,d} (gr={gr:,d} sr={sr:,d}) sv={tsv} rho={rho:.4f} -> {'REP-PASS!!' if rep else 'FAIL'}"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("This audit requires Python assertions. Disable optimization and rerun.")
    print("=" * 105)
    print("LOCAL-FRACTION / BINARY64 AUDIT: 4,096 B (4.00 KiB) STRICT BITCOIN Q=2^40 REPORT-BOUNDED CHAMPIONS (K=2)")
    print("=" * 105)
    audit_k2_q40("4,096 B c=[1,2,2,1,2] E=3 UNIFORM control",      [1, 2, 2, 1, 2], 3, [1, 1, 1, 1, 1], m_cut=32, expected_pass=False)
    audit_k2_q40("4,096 B c=[1,2,2,1,2] E=3 BGS-1 [1,3,4,4,4]",     [1, 2, 2, 1, 2], 3, [1, 3, 4, 4, 4], m_cut=32, expected_pass=True, fixed_delta=40960)
    audit_k2_q40("4,096 B c=[1,1,2,1,2] E=3 UNIFORM control",      [1, 1, 2, 1, 2], 3, [1, 1, 1, 1, 1], m_cut=32, expected_pass=False)
    audit_k2_q40("4,096 B c=[1,1,2,1,2] E=3 BGS-1 [2,3,4,4,4]",     [1, 1, 2, 1, 2], 3, [2, 3, 4, 4, 4], m_cut=32, expected_pass=True)
    audit_k2_q40("4,096 B c=[1,2,2,1,2] E=4 UNIFORM (no tilt)",    [1, 2, 2, 1, 2], 4, [1, 1, 1, 1, 1], m_cut=32, expected_pass=True)
    print("\n--- Also verifying K=1 4,112 B c=[0,1,2,1,2] E=3 (binary64 aggregation) ---")
    c_k1 = [0, 1, 2, 1, 2]
    for lbl_w, wts in [("UNIFORM", [1, 1, 1, 1, 1]), ("BGS-1 [1,3,4,4,4]", [1, 3, 4, 4, 4])]:
        f_k1, W_k1, _ = exact_f_table(c_k1, 3, 32, weights=wts)
        q_s, ln2 = 1 << 40, math.log(2.0)
        qm = 116
        in_own = _binomial_rows(qm, 1.0 / 16.0)
        in_u = _binomial_rows(qm, 1.0 / 8.0)
        tot = binom_upper_tail_bound(q_s, qm + 1, 2.0**-36)
        for q in range(1, qm + 1):
            step = [None]
            for j in range(1, q + 1):
                row = [0.0] * (q + 1)
                rest = in_own[q - j]
                for v in range(1, j + 1):
                    a = in_own[j][v] * (f_k1[j][v] if j <= 32 else 1.0)
                    if a:
                        for ex, pr in enumerate(rest):
                            row[v + ex] += a * pr
                step.append(row)
            vec = [0.0] + [1.0] * q
            for _ in range(24):
                vec = [0.0] + [sum(step[j][j2] * vec[j2] for j2 in range(1, q + 1)) for j in range(1, q + 1)]
            tot += math.exp(binom_log_pmf_exact(q_s, q, 36)) * sum(in_u[q][j] * vec[j] for j in range(1, q + 1))
        words = W_k1**24
        eb = (words - 1).bit_length()
        eta = Fraction(words, 1 << eb)
        blk = -(-(32 + 30 + 6 + 3 + 96 + eb) // 128)
        gr = 64 * ((8 + 23 * 16) * 115 + 8) - 1
        ht = hypertree_wc(30, 3, 16)
        cs = 1 << 32
        d3 = three_bits(min(cs, math.floor(cs * (2.0**-128.002) / (tot * float(eta)))))
        acc = float(Fraction(d3, cs) * eta)
        sr = math.ceil(Fraction((1 << eb) * (cs + (blk - 1) * d3), d3 * words))
        print(f"  K=1 4,112 B {lbl_w:18s}: raw={-math.log2(tot):.4f} 3b-d={d3} bits={-math.log2(acc*tot):.4f} "
              f"sg={ht['sg']+gr+sr:,d} sv={ht['sv']+blk+6+3+24*12} rho={(ht['sv']+blk+6+3+24*12)/4112:.4f}")
