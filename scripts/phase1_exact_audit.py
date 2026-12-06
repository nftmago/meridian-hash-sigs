#!/usr/bin/env python3
"""Evaluate the Phase 1 code families, controls and standalone FTS examples.

Integer/Fraction local counts feed nonnegative binary64 transition sums. Above
the local occupancy cutoff the upper bound assigns a cover probability of one.
The standalone 128f examples use exact rational matrices in audit_128f.py.
"""
import math
import time
import sys
from pathlib import Path
from decimal import Decimal, getcontext
from fractions import Fraction
from functools import lru_cache

getcontext().prec = 120  # ~400-bit precision for high-q pairwise cross-check

N_BYTES = 16
C_SIZE = 4
R_SIZE = 16
C_TH1 = C_TH1C = C_PRF = C_TH2 = 1
C_HMSG = 4
C_PRFMSG = 3
SWN = {16: 240, 256: 2040}


def compute_th(x):
    return math.ceil((22 * 8 + 128 * x + 65) / 512)


def wots_len1(w):
    return math.ceil(8 * N_BYTES / math.log2(w))


def _digit_strings(n, s, w):
    if s < 0:
        return 0
    return sum(
        (-1) ** j * math.comb(n, j) * math.comb(s - j * w + n - 1, n - 1)
        for j in range(min(n, s // w) + 1)
    )


def wots_c_attempts(w, swn):
    l1 = wots_len1(w)
    return -(-(2 ** (8 * N_BYTES)) // _digit_strings(l1, swn, w))


def hypertree_wc(h, d, w):
    assert h % d == 0
    hp = h // d
    swn = SWN[w]
    l = wots_len1(w)
    thl = compute_th(l)
    merkle = 2**hp * (l * C_PRF + l * (w - 1) * C_TH1 + thl) + (2**hp - 1) * C_TH2
    search = d * wots_c_attempts(w, swn)
    verify = ((w - 1) * l - swn) * C_TH1 + C_TH1C + thl
    size = d * (hp * N_BYTES + l * N_BYTES + C_SIZE) + R_SIZE
    sg = (C_HMSG + C_PRFMSG) + d * merkle + search * C_TH1C - verify - hp * C_TH2
    sv = C_HMSG + d * verify + h * C_TH2
    return {"size": size, "kg": merkle, "sg": sg, "sv": sv}


def three_bits(delta):
    """Keep the largest three *set* bits, as in the upstream parameter search."""
    if delta < 0:
        raise ValueError("delta must be nonnegative")
    kept = 0
    for _ in range(3):
        if not delta:
            break
        bit = 1 << (delta.bit_length() - 1)
        kept |= bit
        delta -= bit
    return kept


def exact_f_table(c, E, m_cut, weights=None):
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

    def build_half(j0, j1):
        @lru_cache(maxsize=None)
        def dp(bounds):
            if any(b < 0 for b in bounds):
                return None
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
            return tuple(poly)
        return dp

    dpL = build_half(0, mid)
    dpR = build_half(mid, k)
    fullL, fullR = dpL(tuple(c[:mid])), dpR(tuple(c[mid:]))
    W_tot = sum(fullL[s] * fullR[E - s] for s in range(E + 1))

    words = []
    def walk(j, left, cur):
        if j == k:
            if left == 0:
                words.append(tuple(cur))
            return
        for x in range(min(c[j], left) + 1):
            cur.append(x); walk(j + 1, left - x, cur); cur.pop()
    walk(0, E, [])

    terms = {}
    nL_masks, nR_masks = 1 << mid, 1 << (k - mid)
    pop_sign = [-1 if bin(S).count("1") % 2 else 1 for S in range(1 << k)]
    pow2_branch = [1 << (L - j - 1) for j in range(L)]

    for e in words:
        we = 1
        for j in range(k):
            we *= pw[j][e[j]]
        Lpolys = [None] * nL_masks
        for sl in range(nL_masks):
            bL = []
            for j in range(mid):
                if (sl >> j) & 1:
                    if e[j] == 0:
                        bL = None; break
                    bL.append(e[j] - 1)
                else:
                    bL.append(c[j])
            if bL is not None:
                Lpolys[sl] = dpL(tuple(bL))
        Rpolys = [None] * nR_masks
        for sr in range(nR_masks):
            bR = []
            for off in range(k - mid):
                j = mid + off
                if (sr >> off) & 1:
                    if e[j] == 0:
                        bR = None; break
                    bR.append(e[j] - 1)
                else:
                    bR.append(c[j])
            if bR is not None:
                Rpolys[sr] = dpR(tuple(bR))
        A = [0] * (1 << k)
        for sr in range(nR_masks):
            pr = Rpolys[sr]
            if pr is None:
                continue
            base = sr << mid
            for sl in range(nL_masks):
                pl = Lpolys[sl]
                if pl is not None:
                    A[base | sl] = sum(pl[s] * pr[E - s] for s in range(E + 1) if pl[s])
        for S in range(1 << k):
            a_int = A[S]
            d_int = sum(pow2_branch[j] * A[S & ((1 << j) - 1)] for j in range(L) if not ((S >> j) & 1))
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
        for p in range(1, m_cut + 1):
            a_pows[idx][p] = a_pows[idx][p - 1] * a
            d_pows[idx][p] = d_pows[idx][p - 1] * d

    for m in range(1, m_cut + 1):
        denom_base = W_tot ** (m + 1)
        for v in range(1, m + 1):
            mv = m - v
            num = sum(coef * a_pows[idx][v] * d_pows[idx][mv] for idx, (_, _, coef) in enumerate(live))
            assert num >= 0
            f[m][v] = float(Fraction(num, denom_base * (t1**mv)))
    return f, W_tot, len(words)


def exact_top_guard_table(dh, cg, Eg, m_cut):
    if dh == 0 or Eg == 0 or sum(cg) == 0:
        return [[1.0] * (m_cut + 1) for _ in range(m_cut + 1)], 1
    f, W_tot, n_words = exact_f_table(list(cg) + [0], Eg, m_cut)
    assert W_tot == n_words
    return f, n_words


def _binomial_rows(n_max, p):
    rows = [[1.0]]
    for n in range(1, n_max + 1):
        prev = rows[-1] + [0.0]
        rows.append([prev[j] * (1.0 - p) + (prev[j - 1] * p if j else 0.0) for j in range(n + 1)])
    return rows


def audit_bgs2p(name, q_s_log2, h, d, w, K, L, r, b, u, c, E, cb, Eb, cu, Eu, f_bot, W_bot, m_cut=24, fixed_delta=None, expected=None):
    use_b, use_u = (b > 0 and Eb > 0), (u > 0 and Eu > 0)
    gb, Nb = exact_top_guard_table(b, cb, Eb, m_cut) if use_b else (None, 1)
    gu, Nu = exact_top_guard_table(u, cu, Eu, m_cut) if use_u else (None, 1)
    t, x, q_s, ln2 = 1 << L, (h if (use_b or K > 1) else h + b), 1 << q_s_log2, math.log(2.0)

    def lc(q): return sum(math.log(q_s - i) for i in range(q)) - math.lgamma(q + 1)
    def lpmf(q): return lc(q) - x * q * ln2 + (q_s - q) * math.log1p(-(2.0**-x))
    def ltail(q): return min(0.0, lc(q + 1) - x * (q + 1) * ln2)

    q_max = 8
    while q_max < 160 and ltail(q_max) > -170 * ln2:
        q_max += 1
    assert ltail(q_max) <= -170 * ln2, "address window too short"
    in_owner, in_first = _binomial_rows(q_max, 1.0 / t), _binomial_rows(q_max, 1.0 / (1 << u))

    cover_b = [0.0]
    for qb in range(1, q_max + 1):
        step = [None]
        for j in range(1, qb + 1):
            row = [0.0] * (qb + 1)
            rest = in_owner[qb - j]
            for v in range(1, j + 1):
                a = in_owner[j][v] * (f_bot[j][v] if j <= m_cut else 1.0)
                if a:
                    for ex, pr in enumerate(rest):
                        row[v + ex] += a * pr
            step.append(row)
        vec = [0.0] + [1.0] * qb
        for _ in range(r):
            vec = [0.0] + [sum(step[j][j2] * vec[j2] for j2 in range(1, qb + 1)) for j in range(1, qb + 1)]
        cover_b.append(sum(in_first[qb][j] * (gu[qb][j] if (use_u and qb <= m_cut) else 1.0) * vec[j]
                           for j in range(1, qb + 1)))

    if use_b or K > 1:
        in_bkt = _binomial_rows(q_max, 1.0 / (1 << b))
        per_inst = [0.0] + [
            sum(in_bkt[qa][qb] * (gb[qa][qb] if (use_b and qa <= m_cut) else 1.0) * cover_b[qb]
                for qb in range(1, qa + 1)) ** K
            for qa in range(1, q_max + 1)
        ]
    else:
        per_inst = cover_b

    total = math.exp(ltail(q_max)) + sum(math.exp(lpmf(q)) * per_inst[q] for q in range(1, q_max + 1))
    words_tot = (Nb * Nu * (W_bot**r)) ** K
    e_bits = (words_tot - 1).bit_length()
    eta = Fraction(words_tot, 1 << e_bits)
    blocks = -(-(32 + h + K * (b + u + r * L) + e_bits) // 128)
    owner = t * (c[L] + 3) + sum((1 << (j + 1)) * c[j] for j in range(L)) - 1
    u_gr = sum((1 << (j + 1)) * cu[j] for j in range(u)) if use_u else 0
    b_gr = sum((1 << (j + 1)) * cb[j] for j in range(b)) if use_b else 0
    graph = K * ((1 << b) * (((1 << u) + (r - 1) * t) * owner + u_gr + (1 << u)) + b_gr) - 1
    fts_size = 4 + N_BYTES * K * (b + u + r * (L + 1))
    fts_sv = blocks + K * (b + (Eb + sum(cb) if use_b else 0) + u + (Eu + sum(cu) if use_u else 0)
                           + r * (E + sum(c[:L]) + L + 1)) + K - 1
    ht = hypertree_wc(h, d, w) if d > 0 else {"size": 0, "kg": 0, "sg": 0, "sv": 0}
    cs = 1 << 32
    d_ex = min(cs, math.floor(cs * (2.0**-128.002) / (total * float(eta))))
    d_3b = three_bits(d_ex)
    thresholds = [("INTEGER CAP", d_ex), ("3-SET-BIT", d_3b)]
    if fixed_delta is not None and fixed_delta != d_3b:
        assert 0 < fixed_delta <= d_ex
        thresholds.append(("HISTORICAL FIXED", fixed_delta))
    for lbl, dl in thresholds:
        acc = float(Fraction(dl, cs) * eta)
        bits = -math.log2(acc * total)
        cnt = -(q_s_log2 + cs * math.log1p(-min(acc, 0.5)) / ln2)
        sr = math.ceil(Fraction((1 << e_bits) * (cs + (blocks - 1) * dl), dl * words_tot))
        assert bits >= 128.002 and cnt >= 64, (name, lbl, bits, cnt)
        if lbl == "3-SET-BIT" and expected is not None:
            assert (dl, ht['sg'] + graph + sr, ht['sv'] + fts_sv) == expected[:3]
            assert abs(bits - expected[3]) < 5e-5
        print(f"  [{name}] {lbl}: {ht['size']+fts_size} B (FTS={fts_size}) | raw={-math.log2(total):.4f} "
              f"d={dl} bits={bits:.4f} cnt={cnt:.1f} sg={ht['sg']+graph+sr:,d} sv={ht['sv']+fts_sv}")
    return -math.log2(total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("This audit requires Python assertions. Disable optimization and rerun.")
    t0 = time.time()
    c_star = [5, 5, 6, 6, 6, 7, 7, 9]
    f_star, W_star, N_star = exact_f_table(c_star, 17, 24)
    assert N_star == 201655
    print(f"Computed exact f_star (N={N_star}) in {time.time()-t0:.1f}s")

    # Uniform no-guard controls used for the table deltas.
    for q, h, d, w, b, u in [
        (20, 24, 2, 16, 0, 0), (20, 22, 2, 256, 2, 0),
        (24, 26, 2, 16, 2, 0), (24, 24, 2, 256, 3, 1),
        (28, 28, 2, 16, 3, 1), (28, 26, 2, 256, 4, 2),
        (40, 36, 3, 256, 4, 5), (64, 60, 4, 16, 4, 5), (64, 60, 5, 256, 3, 7),
    ]:
        audit_bgs2p(f"Q=2^{q} w={w} NO-GUARD", q, h, d, w, 1, 7, 5, b, u,
                    c_star, 17, [0]*b, 0, [0]*u, 0, f_star, W_star)
    audit_bgs2p("Q=2^28 w=256 BGS-2P", 28, 26, 2, 256, 1, 7, 5, 3, 3, c_star, 17,
                [8]*3, 12, [8]*3, 12, f_star, W_star)
    audit_bgs2p("Q=2^64 w=16 BGS-2P", 64, 60, 4, 16, 1, 7, 5, 4, 5, c_star, 17,
                [0]*4, 0, [6]*5, 15, f_star, W_star)
    c_q40 = [3,4,4,5,5,6,8]
    f_q40, W_q40, _ = exact_f_table(c_q40,15,24)
    for guard in (0,8):
        label = "BGS-2P" if guard else "NO-GUARD"
        audit_bgs2p("Q=2^40 w=16 " + label,40,32,2,16,1,6,7,6,3,c_q40,15,
                    [0]*6,0,[guard]*3,12 if guard else 0,f_q40,W_q40)

    # Product-guarded candidates.
    audit_bgs2p("Q=2^20 w=16  BGS-2P", 20, 22, 2, 16,  1, 7, 4, 4, 5, c_star, 17, [8]*4, 16, [6]*5, 15, f_star, W_star, fixed_delta=160)
    audit_bgs2p("Q=2^20 w=256 BGS-2P", 20, 22, 2, 256, 1, 7, 4, 4, 5, c_star, 17, [8]*4, 16, [6]*5, 15, f_star, W_star)
    audit_bgs2p("Q=2^24 w=16  BGS-2P", 24, 26, 2, 16,  1, 7, 4, 4, 5, c_star, 17, [8]*4, 16, [6]*5, 15, f_star, W_star, fixed_delta=160)
    audit_bgs2p("Q=2^24 w=256 BGS-2P", 24, 24, 2, 256, 1, 7, 4, 4, 7, c_star, 17, [8]*4, 16, [0,0,4,6,6,6,6], 14, f_star, W_star)
    audit_bgs2p("Q=2^28 w=16  BGS-2P", 28, 30, 2, 16,  1, 7, 4, 4, 5, c_star, 17, [8]*4, 16, [6]*5, 15, f_star, W_star, fixed_delta=160)
    audit_bgs2p("Q=2^40 w=256 BGS-2P", 40, 39, 3, 256, 1, 7, 5, 3, 2, c_star, 17, [8]*3, 12, [8]*2, 8,  f_star, W_star)
    audit_bgs2p("Q=2^64 w=256 BGS-2P", 64, 60, 5, 256, 1, 7, 5, 4, 5, c_star, 17, [0]*4, 0,  [6]*5, 15, f_star, W_star)

    # Part B: BGS-1 Rational Tilted Antichains on Ren & Yu's 128s
    f_128s_u, W_128s_u, _ = exact_f_table([3, 3, 3, 3, 3, 6], 8, 24)
    f_128s_t, W_128s_t, _ = exact_f_table([3, 3, 3, 3, 3, 6], 8, 24, weights=[2, 3, 4, 4, 4, 4])
    ru = audit_bgs2p("128s [3,3,3,3,3,6] E=8 UNIFORM", 64, 63, 0, 16, 1, 5, 10, 0, 3, [3,3,3,3,3,6], 8, [], 0, [0]*3, 0, f_128s_u, W_128s_u, expected=(311296, 157180, 295, 128.0328))
    rt = audit_bgs2p("128s [3,3,3,3,3,6] E=8 BGS-1",   64, 63, 0, 16, 1, 5, 10, 0, 3, [3,3,3,3,3,6], 8, [], 0, [0]*3, 0, f_128s_t, W_128s_t, expected=(851968, 148703, 297, 128.0154))
    print(f"  BGS-1 raw gain on 128s = {rt - ru:+.4f} bits")
    c_taper = [1,2,3,4,4,6]
    f_taper, W_taper, _ = exact_f_table(c_taper,9,24,weights=[2,3,4,4,4,4])
    raw_taper = audit_bgs2p("128s TAPER + TILT",64,63,0,16,1,5,10,0,3,c_taper,9,
                            [], 0, [0]*3, 0, f_taper, W_taper, fixed_delta=1310720,
                            expected=(1376256, 155963, 297, 128.0508))
    print(f"  Tapered tilt gain over original uniform 128s = {raw_taper - ru:+.4f} raw bits")

    # Make the sibling auditor available even under Python's isolated mode.
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from audit_128f import run_audit
    run_audit(three_bits)
