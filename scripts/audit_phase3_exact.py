#!/usr/bin/env python3
"""Check the reported Bitcoin parameter sets with the Python standard library.

For the pinned 4,160 B baseline, five 4,096 B codes and five heavy-guard
MinSize profiles, integer/Fraction local cover tables feed binary64 Markov
and binomial sums. Local occupancies beyond the table are bounded by one;
the printed bit scores are conservative model estimates.

For the 4,112 B tilted and 4,128 B uniform pairwise codes, exact integer
event counts feed 80-digit Decimal transition matrices and binomial sums.
"""
import math
import os
import sys
import time
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from operator import mul

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_exact_audit import exact_f_table, exact_top_guard_table, hypertree_wc, _binomial_rows, three_bits as three_bits_upstream


def exact_f_table_fast(c, E, m_cut, weights=None):
    """
    Exact arbitrary-precision int/Fraction local table f[m][v], algebraically
    identical to phase1_exact_audit.exact_f_table, accelerated with C-level
    sum(map(mul, ...)) dot products and pre-reversed right polynomials.
    """
    k = len(c)
    L = k - 1
    if L == 0 or sum(c) == 0 or E == 0:
        f = [[0.0] * (m_cut + 1) for _ in range(m_cut + 1)]
        for m in range(1, m_cut + 1):
            for v in range(1, m + 1):
                f[m][v] = 1.0
        return f, 1, 1

    if weights is None:
        weights = [1] * k
    pw = [[weights[j] ** x for x in range(c[j] + 1)] for j in range(k)]
    mid = k // 2

    def build_half(j0, j1, reverse_out=False):
        @lru_cache(maxsize=None)
        def dp(bounds):
            poly = [1] + [0] * E
            for off, b in enumerate(bounds):
                j = j0 + off
                pwj = pw[j]
                nxt = [0] * (E + 1)
                for s, val in enumerate(poly):
                    if val:
                        top = min(b, E - s)
                        for x in range(top + 1):
                            nxt[s + x] += val * pwj[x]
                poly = nxt
            return tuple(poly[::-1]) if reverse_out else tuple(poly)
        return dp

    dpL = build_half(0, mid, False)
    dpR = build_half(mid, k, True)
    fullL = dpL(tuple(c[:mid]))
    fullR = dpR(tuple(c[mid:]))
    W_tot = sum(map(mul, fullL, fullR))

    words = []
    suffix_cap = [0] * (k + 1)
    for j in range(k - 1, -1, -1):
        suffix_cap[j] = suffix_cap[j + 1] + c[j]

    def walk(j, left, cur):
        if j == k:
            if left == 0:
                words.append(tuple(cur))
            return
        rem_cap = suffix_cap[j + 1]
        lo = max(0, left - rem_cap)
        hi = min(c[j], left)
        for x in range(lo, hi + 1):
            cur.append(x)
            walk(j + 1, left - x, cur)
            cur.pop()

    walk(0, E, [])
    n_words = len(words)

    terms = {}
    nL = 1 << mid
    nR = 1 << (k - mid)
    pop_sign = [-1 if bin(S).count("1") % 2 else 1 for S in range(1 << k)]
    pow2_branch = [1 << (L - j - 1) for j in range(L)]
    all_ones_L = [(1 << j) - 1 for j in range(L)]
    sl_bits = [[j for j in range(mid) if (sl >> j) & 1] for sl in range(nL)]
    sr_bits = [[mid + off for off in range(k - mid) if (sr >> off) & 1] for sr in range(nR)]
    cL = list(c[:mid])
    cR = list(c[mid:])

    _sum = sum
    _map = map
    _mul = mul
    dot_cache = {}
    dot_get = dot_cache.get

    for e in words:
        we = 1
        for j in range(k):
            we *= pw[j][e[j]]
        Lpolys = []
        for sl in range(nL):
            ok = True
            for j in sl_bits[sl]:
                if e[j] == 0:
                    ok = False
                    break
            if ok:
                bL = cL[:]
                for j in sl_bits[sl]:
                    bL[j] = e[j] - 1
                Lpolys.append((sl, dpL(tuple(bL))))
        Rpolys = []
        for sr in range(nR):
            ok = True
            for j in sr_bits[sr]:
                if e[j] == 0:
                    ok = False
                    break
            if ok:
                bR = cR[:]
                for j in sr_bits[sr]:
                    bR[j - mid] = e[j] - 1
                Rpolys.append((sr << mid, dpR(tuple(bR))))

        A = [0] * (1 << k)
        for base, pr in Rpolys:
            for sl, pl in Lpolys:
                key_d = (pl, pr)
                val = dot_get(key_d)
                if val is None:
                    val = _sum(_map(_mul, pl, pr))
                    if len(dot_cache) < 2_000_000:
                        dot_cache[key_d] = val
                A[base | sl] = val

        for S in range(1 << k):
            a_int = A[S]
            d_int = 0
            for j in range(L):
                if not ((S >> j) & 1):
                    d_int += pow2_branch[j] * A[S & all_ones_L[j]]
            if a_int == 0 and d_int == 0:
                continue
            key = (a_int, d_int)
            terms[key] = terms.get(key, 0) + pop_sign[S] * we

    live = [(a, d, coef) for (a, d), coef in terms.items() if coef != 0]
    t1 = (1 << L) - 1
    f = [[0.0] * (m_cut + 1) for _ in range(m_cut + 1)]
    a_pows = [[1] * (m_cut + 1) for _ in range(len(live))]
    d_pows = [[1] * (m_cut + 1) for _ in range(len(live))]
    for idx, (a, d, _) in enumerate(live):
        ap = a_pows[idx]
        dp_ = d_pows[idx]
        for p in range(1, m_cut + 1):
            ap[p] = ap[p - 1] * a
            dp_[p] = dp_[p - 1] * d

    for m in range(1, m_cut + 1):
        denom_base = W_tot ** (m + 1)
        for v in range(1, m + 1):
            mv = m - v
            num = 0
            for idx, (_, _, coef) in enumerate(live):
                num += coef * a_pows[idx][v] * d_pows[idx][mv]
            if mv > 0:
                val = Fraction(num, denom_base * (t1 ** mv))
            else:
                val = Fraction(num, denom_base)
            assert 0 <= val <= 1, f"Exact Fraction f[{m}][{v}] out of [0,1]: {val}"
            f[m][v] = float(val)
    return f, W_tot, n_words


def binom_log_choose(n, k):
    if k <= 4096:
        return k * math.log(n) + sum(math.log1p(-i / n) for i in range(k)) - math.lgamma(k + 1)
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def binom_upper_tail(n, k_start, p):
    r = ((n - k_start) / (k_start + 1.0)) * (p / (1.0 - p))
    assert r < 0.99
    lp = binom_log_choose(n, k_start) + k_start * math.log(p) + (n - k_start) * math.log1p(-p)
    return math.exp(lp) / (1.0 - r)


def binom_lower_tail(n, k_end, p):
    r = (k_end / (n - k_end + 1.0)) * ((1.0 - p) / p)
    assert r < 0.99
    lp = binom_log_choose(n, k_end) + k_end * math.log(p) + (n - k_end) * math.log1p(-p)
    return math.exp(lp) / (1.0 - r)


def audit_bgs2p_exact(name, q_log2, h, d, w, L, r, b, u, c, E, cb, Eb, cu, Eu,
                      f_bot, N_bot, gb, Nb, gu, Nu, m_cut=24, max_sg=(1 << 27)):
    t = 1 << L
    q_s = 1 << q_log2
    ln2 = math.log(2.0)
    x = h if Eb > 0 else (h + b)

    def log_pmf(q):
        return binom_log_choose(q_s, q) - x * q * ln2 + (q_s - q) * math.log1p(-(2.0**-x))

    def log_tail(q):
        return min(0.0, binom_log_choose(q_s, q + 1) - x * (q + 1) * ln2)

    q_max = 8
    while q_max < 160 and log_tail(q_max) > -170 * ln2:
        q_max += 1
    assert log_tail(q_max) <= -170 * ln2

    in_own = _binomial_rows(q_max, 1.0 / t)
    in_u = _binomial_rows(q_max, 1.0 / (1 << u))
    in_b = _binomial_rows(q_max, 1.0 / (1 << b))

    cover_b = [0.0]
    for qb in range(1, q_max + 1):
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
        cover_b.append(sum(in_u[qb][j] * (gu[qb][j] if (Eu > 0 and qb <= m_cut) else 1.0) * vec[j]
                           for j in range(1, qb + 1)))

    if Eb > 0:
        per_inst = [0.0] + [
            sum(in_b[q][qb] * (gb[q][qb] if q <= m_cut else 1.0) * cover_b[qb] for qb in range(1, q + 1))
            for q in range(1, q_max + 1)
        ]
    else:
        per_inst = cover_b

    tot = math.exp(log_tail(q_max)) + sum(math.exp(log_pmf(q)) * per_inst[q] for q in range(1, q_max + 1))
    words = Nb * Nu * (N_bot**r)
    eb = (words - 1).bit_length()
    eta = Fraction(words, 1 << eb)
    blk = -(-(32 + h + b + u + r * L + eb) // 128)

    own = t * (c[L] + 3) + sum((1 << (j + 1)) * c[j] for j in range(L)) - 1
    u_gr = sum((1 << (j + 1)) * cu[j] for j in range(u)) if Eu > 0 else 0
    b_gr = sum((1 << (j + 1)) * cb[j] for j in range(b)) if Eb > 0 else 0
    gr = (1 << b) * (((1 << u) + (r - 1) * t) * own + u_gr + (1 << u)) + b_gr - 1
    fsz = 4 + 16 * (b + u + r * (L + 1))
    fsv = blk + b + (Eb + sum(cb) if Eb > 0 else 0) + u + (Eu + sum(cu) if Eu > 0 else 0) + r * (E + sum(c[:L]) + L + 1)
    ht = hypertree_wc(h, d, w)

    cs = 1 << 32
    d_raw = min(cs, math.floor(cs * (2.0**-128.002) / (tot * float(eta))))
    d3 = three_bits_upstream(d_raw)
    acc = float(Fraction(d3, cs) * eta)
    bits = -math.log2(acc * tot)
    cnt = -(q_log2 + cs * math.log1p(-acc) / ln2)
    sr = math.ceil(Fraction((1 << eb) * (cs + (blk - 1) * d3), d3 * words))
    sz, sg, sv = ht["size"] + fsz, ht["sg"] + gr + sr, ht["sv"] + fsv
    assert bits >= 128.002 and cnt >= 64.0 and sg <= max_sg, (name, bits, cnt, sg)
    print(f"  [PASS] {name:38s} | {sz} B (FTS={fsz} B) | qm={q_max} raw={-math.log2(tot):.4f} | "
          f"d3={d3:>5d} bits={bits:.4f} cnt={cnt:7.1f} | kg={ht['kg']:>9,d} sg={sg:>10,d} (gr={gr:,d} sr={sr:,d}) sv={sv} rho={sv/sz:.4f}")
    return sz, bits, sg, sv, d3


def audit_k2_q40_upstream_rule(name, c, E, weights, m_cut=32, cu=(0, 0, 0), Eu=0):
    f_bot, W_bot, N_bot = exact_f_table(c, E, m_cut, weights=weights)
    q_s, ln2 = 1 << 40, math.log(2.0)
    qa_lo, qa_hi, qb_max = 450, 1750, 140
    tail_qa = binom_lower_tail(q_s, qa_lo - 1, 2.0**-30) + binom_upper_tail(q_s, qa_hi + 1, 2.0**-30)
    tail_qb = binom_upper_tail(qa_hi, qb_max + 1, 1.0 / 64.0)
    assert tail_qa < 2.0**-170 and tail_qb < 2.0**-170
    in_own = _binomial_rows(qb_max, 1.0 / 16.0)
    in_u = _binomial_rows(qb_max, 1.0 / 8.0)
    # The upper guard is uniform even when the inner code is tilted.
    guard, n_guard = exact_top_guard_table(3, cu, Eu, qb_max)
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
        for _ in range(11):
            vec = [0.0] + [sum(step[j][j2] * vec[j2] for j2 in range(1, qb + 1)) for j in range(1, qb + 1)]
        cover_b.append(sum(in_u[qb][j] * guard[qb][j] * vec[j] for j in range(1, qb + 1)))
    tot = tail_qa
    l1, l63 = math.log(1.0 / 64.0), math.log(63.0 / 64.0)
    lpa, l1pa = -30 * ln2, math.log1p(-(2.0**-30))
    lc = binom_log_choose(q_s, qa_lo)
    for qa in range(qa_lo, qa_hi + 1):
        if qa > qa_lo:
            lc += math.log(q_s - (qa - 1)) - math.log(qa)
        p_qa = math.exp(lc + qa * lpa + (q_s - qa) * l1pa)
        if p_qa == 0.0:
            continue
        lga = math.lgamma(qa + 1)
        p1 = tail_qb
        for qb in range(1, min(qb_max, qa) + 1):
            pb = math.exp(lga - math.lgamma(qb + 1) - math.lgamma(qa - qb + 1) + qb * l1 + (qa - qb) * l63)
            p1 += pb * cover_b[qb]
        tot += p_qa * (p1 * p1)
    words = (n_guard * W_bot**11) ** 2
    eb = (words - 1).bit_length()
    eta = Fraction(words, 1 << eb)
    blk = -(-(32 + 30 + 2 * (6 + 3 + 44) + eb) // 128)
    own = 16 * (c[4] + 3) + 2*c[0] + 4*c[1] + 8*c[2] + 16*c[3] - 1
    guard_edges = sum((2 << depth) * capacity for depth, capacity in enumerate(cu))
    gr = 2 * 64 * ((8 + 10 * 16) * own + 8 + guard_edges) - 1
    ht = hypertree_wc(30, 3, 16)
    fsz = 4 + 32 * (6 + 3 + 55)
    fsv = blk + 2 * (6 + 3 + Eu + sum(cu) + 11 * (E + sum(c[:4]) + 5)) + 1
    cs = 1 << 32
    d_raw = min(cs, math.floor(cs * (2.0**-128.002) / (tot * float(eta))))
    d3 = three_bits_upstream(d_raw)
    acc = float(Fraction(d3, cs) * eta)
    bits = -math.log2(acc * tot)
    cnt = -(40 + cs * math.log1p(-acc) / ln2)
    sr = math.ceil(Fraction((1 << eb) * (cs + (blk - 1) * d3), d3 * words))
    sz, sg, sv = ht["size"] + fsz, ht["sg"] + gr + sr, ht["sv"] + fsv
    assert ht["kg"] <= 584702 and bits >= 128.002 and cnt >= 64.0
    assert sg <= 4436400 and sv <= 1754 and sv * 7856 <= 2193 * sz
    print(f"  [PASS] {name:38s} | {sz} B | raw={-math.log2(tot):.4f} | d3={d3:>5d} (3-set-bit) "
          f"bits={bits:.4f} cnt={cnt:7.1f} | sg={sg:,d} (gr={gr:,d} sr={sr:,d}) sv={sv} rho={sv/sz:.4f}")

    return sz, d3, sg, sv, bits


def audit_k1_pair_decimal(u, wt, published_delta=None):
    """Evaluate the 24-layer K=1 pairwise codes using 80-digit Decimal matrices.

    Returns the automatic three-set-bit metrics. Optionally prints the metrics of
    a separately labelled, historically published fixed threshold as well.
    """
    q_log2, h, d, w, L, r, b = 40, 30, 3, 16, 4, 24, 6
    c = [0, 1, 1, 1, 2]
    E = 2
    t = 1 << L
    n_pairs = r // 2

    # Active coordinates (c[0]=0 is top depth d=0, unconditionally covered by every
    # signature entering an owner tree, so only j in {1,2,3,4} can be uncovered).
    act = [j for j in range(L + 1) if c[j] > 0]
    na = len(act)
    ktot = 2 * na
    caps = [c[act[i % na]] for i in range(ktot)]
    w_act = [wt[act[i % na]] for i in range(ktot)]

    words = []
    word_w = []
    suffix = [0] * (ktot + 1)
    for j in range(ktot - 1, -1, -1):
        suffix[j] = suffix[j + 1] + caps[j]

    def walk(j, rem, cur, wprod):
        if j == ktot:
            if rem == 0:
                words.append(tuple(cur))
                word_w.append(wprod)
            return
        lo = max(0, rem - suffix[j + 1])
        hi = min(caps[j], rem)
        for x in range(lo, hi + 1):
            cur.append(x)
            walk(j + 1, rem - x, cur, wprod * (w_act[j] ** x))
            cur.pop()

    walk(0, 2 * E, [], 1)
    W_pair = sum(word_w)

    # Branching outcomes for a single height-L owner tree:
    # o=0 hits target leaf (weight 1, branch_d=L+1); o=1..L branches at depth L-o (weight 2^{o-1}).
    no = L + 1
    o_w = [1] + [1 << (m - 1) for m in range(1, L + 1)]
    branch_d = [L + 1] + [L - m for m in range(1, L + 1)]
    o_unc = [0] * no
    o_chk = [0] * no
    for o in range(no):
        for i in range(na):
            if act[i] == branch_d[o]:
                o_unc[o] |= (1 << i)
            elif act[i] < branch_d[o]:
                o_chk[o] |= (1 << i)

    in_p = []
    out_p = []
    for o1 in range(no):
        for o2 in range(no):
            wt_p = o_w[o1] * o_w[o2]
            hn = 1 if o2 == 0 else 0
            iu, ic = o_unc[o1], o_chk[o1]
            ou, oc = 0, 0
            if o1 == 0:
                iu |= (o_unc[o2] << na)
                ic |= (o_chk[o2] << na)
                ou |= (o_unc[o2] << na)
                oc |= (o_chk[o2] << na)
            in_p.append((iu, ic, wt_p, hn))
            out_p.append((ou, oc, wt_p, hn))

    nS = 1 << ktot
    pop_sign = [-1 if bin(S).count("1") % 2 else 1 for S in range(nS)]
    grouped = {}
    for ei, e in enumerate(words):
        we = word_w[ei]
        sos = [0] * nS
        for ej, wj in enumerate(words):
            m = 0
            for j in range(ktot):
                if wj[j] < e[j]:
                    m |= (1 << j)
            sos[m] += word_w[ej]
        for j in range(ktot):
            bit = 1 << j
            step = bit << 1
            for base in range(0, nS, step):
                for off in range(bit):
                    sos[base + off] += sos[base + bit + off]
        for S in range(nS):
            n0i = n1i = n0o = n1o = 0
            for iu, ic, wt_p, hn in in_p:
                if not (S & iu):
                    val = wt_p * sos[S & ic]
                    if hn:
                        n1i += val
                    else:
                        n0i += val
            for ou, oc, wt_p, hn in out_p:
                if not (S & ou):
                    val = wt_p * sos[S & oc]
                    if hn:
                        n1o += val
                    else:
                        n0o += val
            if not (n0i or n1i or n0o or n1o):
                continue
            key = (n0i, n1i, n0o, n1o)
            grouped[key] = grouped.get(key, 0) + pop_sign[S] * we

    live = [(n0i, n1i, n0o, n1o, cf) for (n0i, n1i, n0o, n1o), cf in grouped.items() if cf != 0]

    with localcontext() as ctx:
        ctx.prec = 80
        D = Decimal
        q_s = 1 << q_log2
        x = h + b
        p_hit = D(1) / D(1 << x)
        q_miss = D(1) - p_hit

        # Choose q_max with provable upper binomial tail < 2^-175.
        q_max = 120
        # Exact binomial pmfs via recurrence: P(q) = P(q-1) * (q_s - q + 1)/q * p/(1-p).
        pmf = [D(0)] * (q_max + 2)
        pmf[0] = q_miss ** q_s
        ratio_p = p_hit / q_miss
        for q in range(1, q_max + 2):
            pmf[q] = pmf[q - 1] * D(q_s - q + 1) / D(q) * ratio_p
        # Provable geometric-series upper tail for q >= q_max + 1:
        r_tail = D(q_s - (q_max + 1)) / D(q_max + 2) * ratio_p
        assert r_tail < D("0.5")
        tail_upper = pmf[q_max + 1] / (D(1) - r_tail)
        assert tail_upper < (D(2) ** -175), f"Tail too large: {tail_upper}"

        pu = D(1) / D(1 << u)
        qu = D(1) - pu
        in_u = [[D(0)] * (q_max + 1) for _ in range(q_max + 1)]
        in_u[0][0] = D(1)
        for n in range(1, q_max + 1):
            in_u[n][0] = in_u[n - 1][0] * qu
            for j in range(1, n + 1):
                in_u[n][j] = in_u[n - 1][j] * qu + in_u[n - 1][j - 1] * pu

        inv_d = D(1) / D((t * t) * W_pair)
        inv_W = D(1) / D(W_pair)
        by_out = {}
        for n0i, n1i, n0o, n1o, cf in live:
            by_out.setdefault((n0o, n1o), []).append(
                (D(n0i) * inv_d, D(n1i) * inv_d, D(cf) * inv_W)
            )

        # Factor by (n0o, n1o) and multiply by (p0o + p1o*y) incrementally: O(|out| * q_max^3).
        M_all = [None] + [[[D(0)] * (q + 1) for _ in range(q + 1)] for q in range(1, q_max + 1)]
        for (n0o, n1o), grp in by_out.items():
            p0o = D(n0o) * inv_d
            p1o = D(n1o) * inv_d
            A_g = [[D(0)] * (jin + 1) for jin in range(q_max + 1)]
            for p0i, p1i, cf in grp:
                pin = [D(1)]
                for kk in range(1, q_max + 1):
                    nxt_p = [D(0)] * (kk + 1)
                    nxt_p[0] = pin[0] * p0i
                    for z in range(1, kk):
                        nxt_p[z] = pin[z] * p0i + pin[z - 1] * p1i
                    nxt_p[kk] = pin[kk - 1] * p1i
                    pin = nxt_p
                    rowA = A_g[kk]
                    for z in range(kk + 1):
                        if pin[z]:
                            rowA[z] += cf * pin[z]
            for jin in range(1, q_max + 1):
                poly = A_g[jin]
                max_rem = q_max - jin
                for rem in range(max_rem + 1):
                    deg = jin + rem
                    rowM = M_all[deg][jin]
                    for z in range(deg + 1):
                        rowM[z] += poly[z]
                    if rem < max_rem:
                        nxt_poly = [D(0)] * (deg + 2)
                        nxt_poly[0] = poly[0] * p0o
                        for z in range(1, deg + 1):
                            nxt_poly[z] = poly[z] * p0o + poly[z - 1] * p1o
                        nxt_poly[deg + 1] = poly[deg] * p1o
                        poly = nxt_poly

        tot = tail_upper
        for q in range(1, q_max + 1):
            M = M_all[q]
            vec = [D(0)] + [D(1)] * q
            for _ in range(n_pairs):
                nxt = [D(0)] * (q + 1)
                for j in range(1, q + 1):
                    s = D(0)
                    rowM = M[j]
                    for j2 in range(1, q + 1):
                        s += rowM[j2] * vec[j2]
                    nxt[j] = s
                vec = nxt
            cov_q = sum(in_u[q][j] * vec[j] for j in range(1, q + 1))
            tot += pmf[q] * cov_q

        words_tot = W_pair ** n_pairs
        eb = (words_tot - 1).bit_length()
        eta = D(words_tot) / D(1 << eb)
        blk = -(-(32 + h + b + u + r * L + eb) // 128)
        own = t * (c[L] + 3) + sum((1 << (j + 1)) * c[j] for j in range(L)) - 1
        gr = (1 << b) * (((1 << u) + (r - 1) * t) * own + (1 << u)) - 1
        fsz = 4 + 16 * (b + u + r * (L + 1))
        fsv = blk + b + u + r * (E + sum(c[:L]) + L + 1)
        ht = hypertree_wc(h, d, w)

        cs = 1 << 32
        target_p = D(2) ** D("-128.002")
        d_raw = min(cs, int((D(cs) * target_p / (tot * eta)).to_integral_value(rounding="ROUND_FLOOR")))
        d3 = three_bits_upstream(d_raw)
        ln2 = D(2).ln()
        raw_bits = -(tot.ln() / ln2)
        sz, sv = ht["size"] + fsz, ht["sv"] + fsv
        def evaluate(label, delta):
            acc = D(delta) / D(cs) * eta
            bits = -(acc * tot).ln() / ln2
            cnt = -D(q_log2) - D(cs) * (1 - acc).ln() / ln2
            sr = math.ceil(Fraction((1 << eb) * (cs + (blk - 1) * delta), delta * words_tot))
            sg = ht["sg"] + gr + sr
            assert ht["kg"] <= 584702 and sg <= 4436400 and sv <= 1754
            assert sv * 7856 <= 2193 * sz and bits >= D("128.002") and cnt >= 64
            print(f"  [PASS] {sz:,d} B K=1 pairwise {label}: delta={delta}, "
                  f"raw={raw_bits:.8f} bits={bits:.12f} cnt={cnt:.1f} kg={ht['kg']:,d} "
                  f"sg={sg:,d} sv={sv} rho={sv/sz:.4f} integer cap={d_raw}")
            return sz, sg, sv, delta, bits

        result = evaluate("three-set-bit", d3)
        if published_delta is not None and published_delta != d3:
            evaluate("historical fixed", published_delta)
        return result



def audit_4112_bgs1_bgs5_decimal():
    """Return the 4,112 B profile in the original auditor's result order."""
    size, sg, sv, delta, bits = audit_k1_pair_decimal(3, [1, 2, 3, 4, 4])
    assert (size, sg, sv, delta) == (4112, 4423689, 1036, 24832)
    assert abs(bits - Decimal("128.002419640965")) < Decimal("1e-9")
    return size, float(bits), sg, sv, delta


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("This audit requires Python assertions. Disable optimization and rerun.")
    t0 = time.time()
    fa, Wa, Na = exact_f_table([1, 2, 2, 1, 2], 3, 24, weights=[1, 3, 4, 4, 4])
    fb, Wb, Nb = exact_f_table_fast([1, 2, 2, 1, 2], 3, 24, weights=[1, 3, 4, 4, 4])
    assert Wa == Wb and Na == Nb and fa == fb, "exact_f_table_fast mismatch!"

    print("=" * 116)
    print("1. EXACT-FRACTION LOCAL TABLE AUDIT (FLOAT64 AGG.): PINNED 4,160 B & FIVE 4,096 B Q=2^40 CHAMPIONS (3-SET-BIT)")
    print("=" * 116)
    f_up, _, N_up = exact_f_table([0, 1, 1, 1, 2], 2, 24)
    sz_up, bits_up, sg_up, sv_up, d3_up = audit_bgs2p_exact(
        "Upstream CSV 4,160 B (K=1 r=25 b=6 u=1)", 40, 30, 3, 16, 4, 25, 6, 1,
        [0, 1, 1, 1, 2], 2, [], 0, [], 0, f_up, N_up, None, 1, None, 1, m_cut=24, max_sg=4436400
    )
    assert (sz_up, sg_up, sv_up, d3_up) == (4160, 4422812, 1043, 43008)
    assert abs(bits_up - 128.0485) < 5e-5

    for name, c, energy, weights, expected in [
        ("Primary", [1,2,2,1,2], 3, [1,3,4,4,4], (41984,4317255,1114,128.0247)),
        ("Low-VF", [1,1,2,1,2], 3, [2,3,4,4,4], (20992,4348193,1092,128.0191)),
        ("Low-VF2", [1,1,1,2,2], 3, [1,3,4,4,4], (57344,4377441,1092,128.1923)),
        ("Uniform", [1,2,2,1,2], 4, [1]*5, (28672,4432068,1136,128.1301)),
    ]:
        size, delta, sg, sv, bits = audit_k2_q40_upstream_rule(name, c, energy, weights)
        assert size == 4096 and (delta, sg, sv) == expected[:3]
        assert abs(bits - expected[3]) < 5e-5
    guarded = audit_k2_q40_upstream_rule(
        "Tilt with uniform initial-owner guard", [0, 1, 1, 2, 2], 3, [1, 3, 4, 4, 4],
        cu=(0, 1, 2), Eu=1)
    assert guarded[:4] == (4096, 26624, 4431817, 1078)
    assert abs(guarded[4] - 128.004043999003) < 1e-8

    print("\n" + "=" * 116)
    print("2. EXACT-FRACTION LOCAL TABLE AUDIT (FLOAT64 AGG.): PHASE-3 -64 B BGS-2P MINSIZE CHAMPIONS")
    print("=" * 116)
    t1 = time.time()
    c7b = [6, 6, 7, 7, 8, 8, 9, 11]
    print("  Computing exact Fraction local table for c7b=[6,6,7,7,8,8,9,11] E=22 (N=797,308) + top guards...")
    f7b, W7b, N7b = exact_f_table_fast(c7b, 22, 24)
    assert N7b == 797308
    gb4_16, Nb4_16 = exact_top_guard_table(4, [16, 16, 16, 16], 32, 24)
    gu6_10, Nu6_10 = exact_top_guard_table(6, [10, 10, 10, 10, 10, 10], 30, 24)
    print(f"  Exact c7b tables ready in {time.time() - t1:.1f}s! N7b={N7b:,d}, Nb4_16={Nb4_16:,d}, Nu6_10={Nu6_10:,d}")

    assert (N7b, Nb4_16, Nu6_10) == (797308, 3281, 88913)
    for h, w, expected in [
        (20, 16, (2044, 62741055, 1046)),
        (20, 256, (1532, 70072465, 4638)),
        (24, 16, (2108, 65948221, 1050)),
        (24, 256, (1596, 95275151, 4642)),
        (28, 16, (2172, 78776891, 1054)),
    ]:
        size, bits, sg, sv, delta = audit_bgs2p_exact(
            f"Q=2^{h} w={w} heavy guards", h, h, 2, w, 7, 4, 4, 6, c7b, 22,
            [16]*4, 32, [10]*6, 30, f7b, N7b, gb4_16, Nb4_16, gu6_10, Nu6_10)
        assert (size, sg, sv) == expected and delta == 176
        assert abs(bits - 128.0336) < 5e-5

    print("\n" + "=" * 116)
    print("3. K=1 PAIRWISE REPORT-BOUNDED CANDIDATES (80-DIGIT DECIMAL MATRICES)")
    print("=" * 116)
    uniform_pair = audit_k1_pair_decimal(4, [1,1,1,1,1], published_delta=32768)
    assert uniform_pair[:4] == (4128, 4371304, 1036, 34944)
    assert abs(uniform_pair[4] - Decimal("128.004505432122")) < Decimal("1e-9")
    audit_4112_bgs1_bgs5_decimal()

    print(f"\nALL HIGH-PRECISION AUDITS PASSED IN {time.time() - t0:.1f}s!")
