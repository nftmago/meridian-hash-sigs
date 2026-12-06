#!/usr/bin/env python3
"""Audit the four uniform-code 128f FTS rows with Python's standard library.

The C encoder assigns an odd singleton to layer 0. Layers 1–2 and 3–4
share pair codewords. Using the reverse arrangement changes the bound.
The signed counts, transition matrices, and binomial probability enclosures
here use integers and fractions. Decimal is used for reporting and thresholds.
"""
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import ceil, comb, factorial, prod


CAPS = (1, 1, 2)
ENERGY = 2
HEIGHT = 66
Q = 1 << 64
TREE_HEIGHT = 2
LEAVES = 1 << TREE_HEIGHT
INITIAL_OWNER_BITS = 2
QMAX = 34
COUNTERS = 1 << 32
MIN_BITS = Decimal("128.002")


def transition_counts(width):
    """Count integer polynomial coefficients for one layer or one coupled pair."""
    caps = CAPS * width
    words = [e for e in product(*(range(c + 1) for c in caps))
             if sum(e) == ENERGY * width]
    coordinates = len(caps)
    paths = Counter()
    for leaves in product(range(LEAVES), repeat=width):
        for entered in (0, 1):
            active = entered
            tested = exposed = 0
            for layer, leaf in enumerate(leaves):
                shift = layer * (TREE_HEIGHT + 1)
                if active and leaf == 0:
                    tested |= ((1 << (TREE_HEIGHT + 1)) - 1) << shift
                elif active:
                    depth = TREE_HEIGHT - leaf.bit_length()
                    exposed |= 1 << (shift + depth)
                    tested |= ((1 << depth) - 1) << shift
                active = int(leaf == 0)
            paths[2 * entered + active, tested, exposed] += 1

    terms = Counter()
    for target in words:
        # below[S] counts sampler codewords strictly below the target on all of S.
        below = [0] * (1 << coordinates)
        for e in words:
            mask = sum((a < b) << i for i, (a, b) in enumerate(zip(e, target)))
            below[mask] += 1
        for i in range(coordinates):
            for mask in range(1 << coordinates):
                if not mask & (1 << i):
                    below[mask] += below[mask | (1 << i)]
        for subset in range(1 << coordinates):
            counts = [0, 0, 0, 0]  # outside/inside input, then outside/inside output
            for (slot, tested, exposed), mass in paths.items():
                if not exposed & subset:
                    counts[slot] += mass * below[tested & subset]
            terms[tuple(counts)] += (-1) ** bin(subset).count("1")
    return len(words), {key: count for key, count in terms.items() if count and any(key)}


def transition_matrices(width):
    word_count, terms = transition_counts(width)
    sample_space = word_count * LEAVES ** width
    # Evaluate a polynomial at a power of two larger than the largest possible
    # coefficient. Once inclusion–exclusion finishes, its ordinary nonnegative
    # base digits are the exact exit-occupancy counts.
    digit_bits = (word_count * sample_space ** QMAX).bit_length()
    base = 1 << digit_bits

    @lru_cache(maxsize=None)
    def packed(a, b, power):
        return (a + b * base) ** power

    transitions = {}
    for q in range(1, QMAX + 1):
        denominator = word_count * sample_space ** q
        rows = [[0] * (q + 1)]
        for entered in range(1, q + 1):
            total = sum(count * packed(i0, i1, entered) * packed(o0, o1, q - entered)
                        for (o0, o1, i0, i1), count in terms.items())
            if total < 0:
                raise ArithmeticError("Negative transition polynomial")
            row = []
            for _ in range(q + 1):
                total, digit = divmod(total, base)
                row.append(digit)
            if total or row[0] or sum(row) > denominator:
                raise ArithmeticError("Transition row exceeds its support or probability bound")
            rows.append(row)
        transitions[q] = rows, denominator
    return word_count, transitions


def binomial_mix(values, n, choices):
    """Expectation of values[j] when each of n draws hits with probability 1/choices."""
    return sum(comb(n, j) * (choices - 1) ** (n - j) * values[j]
               for j in range(n + 1)) / choices ** n


def coverage_interval(layer_widths, instances, bucket_bits, matrices):
    # layer_widths are in C wire order from outermost to innermost. A backward
    # recurrence starts at the innermost transition and ends at layer 0.
    covered_in_bucket = [Fraction(0)]
    for q in range(1, QMAX + 1):
        values = [0] + [1] * q
        denominator = 1
        for width in reversed(layer_widths):
            rows, row_denominator = matrices[width][q]
            values = [sum(a * b for a, b in zip(row, values)) for row in rows]
            denominator *= row_denominator
        fractions = [Fraction(x, denominator) for x in values]
        covered_in_bucket.append(binomial_mix(fractions, q, 1 << INITIAL_OWNER_BITS))

    # Divide the retained mass by its own sum. PMF(q)/PMF(0) is rational without
    # explicitly representing (1 - 2^-66)^(2^64). The omitted mass is at most
    # E[choose(X, qmax+1)] <= (Q / 2^66)^(qmax+1)/(qmax+1)!.
    mass = mass_sum = Fraction(1)
    success = Fraction(0)
    for q in range(1, QMAX + 1):
        mass *= Fraction(Q - q + 1, q * ((1 << HEIGHT) - 1))
        mass_sum += mass
        success += mass * binomial_mix(covered_in_bucket, q, 1 << bucket_bits) ** instances
    conditional = success / mass_sum
    tail = Fraction(Q, 1 << HEIGHT) ** (QMAX + 1) / factorial(QMAX + 1)
    return (1 - tail) * conditional, conditional + tail * (1 - conditional)


def as_decimal(value):
    return Decimal(value.numerator) / Decimal(value.denominator)


@dataclass(frozen=True)
class Row:
    raw_bits: Decimal
    delta: int
    bits: Decimal
    counter_bits: Decimal
    size: int
    keygen: int
    sign: int
    verify: int


def audit_row(instances, bucket_bits, layer_widths, counts, matrices, round_delta):
    lower, upper = coverage_interval(layer_widths, instances, bucket_bits, matrices)
    ln2 = Decimal(2).ln()
    raw = -as_decimal(upper).ln() / ln2
    if (-as_decimal(lower).ln() / ln2) - raw > Decimal("1e-12"):
        raise ArithmeticError("Coverage enclosure is too wide for reported digits")

    words = prod(counts[w] for w in layer_widths) ** instances
    encoder_bits = (words - 1).bit_length()
    eta = Fraction(words, 1 << encoder_bits)
    caps = [min(COUNTERS, int(COUNTERS * (Decimal(2) ** -MIN_BITS) / as_decimal(x * eta)))
            for x in (upper, lower)]
    if caps[0] != caps[1]:
        raise ArithmeticError("Coverage enclosure straddles a delta threshold")
    delta = round_delta(caps[0])
    accept = eta * Fraction(delta, COUNTERS)
    bits = -as_decimal(upper * accept).ln() / ln2
    # Use the upstream conservative cap on acceptance for counter exhaustion.
    counter_bits = -64 - COUNTERS * (1 - as_decimal(min(accept, Fraction(1, 2)))).ln() / ln2

    layers = sum(layer_widths)
    index_bits = HEIGHT + instances * (bucket_bits + INITIAL_OWNER_BITS + layers * TREE_HEIGHT)
    blocks = (32 + index_bits + encoder_bits + 127) // 128
    owner = LEAVES * (CAPS[-1] + 3) - 1 + sum((2 << d) * c for d, c in enumerate(CAPS[:-1]))
    owners = (1 << INITIAL_OWNER_BITS) + (layers - 1) * LEAVES
    graph = instances * (1 << bucket_bits) * (owners * owner + (1 << INITIAL_OWNER_BITS)) - 1
    search = ceil(Fraction((1 << encoder_bits) * (COUNTERS + (blocks - 1) * delta), delta * words))
    size = 4 + 16 * instances * (bucket_bits + INITIAL_OWNER_BITS + layers * (TREE_HEIGHT + 1))
    per_layer_verify = ENERGY + sum(CAPS[:-1]) + TREE_HEIGHT + 1
    verify = blocks + instances * (bucket_bits + INITIAL_OWNER_BITS + layers * per_layer_verify) + instances - 1
    return Row(raw, delta, bits, counter_bits, size, graph, graph + search, verify)


def run_audit(round_delta):
    """Verify and print the regular and compact profiles, each with its unpaired control."""
    counts, matrices = {}, {}
    for width in (1, 2):
        counts[width], matrices[width] = transition_matrices(width)
    if counts != {1: 4, 2: 36}:
        raise ArithmeticError(f"Unexpected code cardinalities {counts}")

    # Expected columns are size, delta, graph, sign, verify, raw bits, accepted bits.
    expected = {
        (7, False): (2020, 14680064, 7055, 7350, 275, "119.834995729", "128.027640807"),
        (7, True): (2020, 138477568, 7055, 7106, 275, "122.426391905", "128.002364833"),
        (6, False): (1828, 234881024, 12095, 12115, 241, "123.833749572", "128.026394650"),
        (6, True): (1828, COUNTERS, 12095, 12101, 242, "127.308727552", "128.269627535"),
    }
    results = {}
    with localcontext() as ctx:
        ctx.prec = 80
        for instances, bucket_bits in ((7, 1), (6, 2)):
            for paired in (False, True):
                widths = (1, 2, 2) if paired else (1, 1, 1, 1, 1)
                row = audit_row(instances, bucket_bits, widths, counts, matrices, round_delta)
                reference = expected[instances, paired]
                if ((row.size, row.delta, row.keygen, row.sign, row.verify) != reference[:5]
                    or abs(row.raw_bits - Decimal(reference[5])) > Decimal("1e-8")
                    or abs(row.bits - Decimal(reference[6])) > Decimal("1e-8")
                    or row.bits < MIN_BITS or row.counter_bits < 64):
                    raise AssertionError(f"128f audit mismatch for K={instances}, widths={widths}: {row}")
                print(f"128f K={instances} widths={widths} size={row.size} raw={row.raw_bits:.8f} "
                      f"delta={row.delta} bits={row.bits:.8f} cnt={row.counter_bits:.2f} "
                      f"kg={row.keygen} sg={row.sign} sv={row.verify}")
                results[instances, paired] = row
            gain = results[instances, True].raw_bits - results[instances, False].raw_bits
            print(f"128f K={instances} pairwise gain={gain:+.8f} raw bits")
    return results


if __name__ == "__main__":
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from phase1_exact_audit import three_bits

    run_audit(three_bits)
