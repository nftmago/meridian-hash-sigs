#!/usr/bin/env python3
"""Native ARM SHA2 differential checks for chain lanes, encoder streams and counters."""

import argparse
import ctypes as ct
from hashlib import sha256
from itertools import product
from math import prod
import os
from pathlib import Path
import platform
import shlex
import subprocess
import tempfile


def available():
    if platform.machine().lower() not in ("arm64", "aarch64"):
        return False
    libc = ct.CDLL(None)
    if platform.system() == "Darwin":
        enabled = ct.c_int()
        size = ct.c_size_t(ct.sizeof(enabled))
        result = libc.sysctlbyname(b"hw.optional.arm.FEAT_SHA256", ct.byref(enabled),
                                   ct.byref(size), None, 0)
        return result == 0 and bool(enabled.value)
    if platform.system() == "Linux" and hasattr(libc, "getauxval"):
        libc.getauxval.argtypes = [ct.c_ulong]
        libc.getauxval.restype = ct.c_ulong
        return bool(libc.getauxval(16) & (1 << 6))  # AT_HWCAP, AArch64 HWCAP_SHA2
    return False


def equal(actual, expected, case):
    if actual != expected:
        raise AssertionError(f"{case}: expected {expected!r}, got {actual!r}")


def load_bridge(directory):
    helper = Path(__file__).resolve().with_name("stream_arm_probe.c")
    src = helper.parents[2] / "src"
    library = Path(directory) / "stream-arm.so"
    shared = "-dynamiclib" if platform.system() == "Darwin" else "-shared"
    subprocess.run([*shlex.split(os.environ.get("CC", "cc")), "-std=c99", "-O3",
                    "-D_POSIX_C_SOURCE=200809L", "-Wall", "-Wextra", "-Werror",
                    "-march=armv8-a+crypto", "-fPIC", shared, "-I", str(src),
                    str(helper), *(str(src / f) for f in ("sha256.c", "keccak256.c", "code_dp.c")),
                    "-o", str(library)], check=True)
    lib = ct.CDLL(str(library))
    equal(lib.bgs_sha256_has_hw(), 1, "compiled ARM SHA2 path")
    ptr, i32, u32, u64 = ct.c_void_p, ct.c_int, ct.c_uint32, ct.c_uint64
    for fn, args in ((lib.probe_chain, [i32, i32, ptr, ptr, ptr, ptr]),
                     (lib.probe_first, [ptr, u32, ptr, ptr]),
                     (lib.probe_blocks, [ptr, u32, u32, ptr])):
        fn.argtypes = args
        fn.restype = u64
    lib.probe_encoder.argtypes = [ptr, u64, ct.POINTER(u32), i32, ct.POINTER(u64)]
    lib.probe_encoder.restype = i32
    return lib


def be32(value):
    return value.to_bytes(4, "big")


def check_chains(lib):
    cases = 0
    addresses = (255, 256, 65535, 65536)
    for lanes in (2, 4):
        for domain, limit in ((0, 255), (9, 2)):
            for steps in range(limit + 1):
                salt = bytes((lanes, domain, steps))
                seed = sha256(b"public seed" + salt).digest()[:16]
                nodes, adrs, starts, answers = [], [], [], []
                for lane in range(lanes):
                    # Rotate tree and keypair choices for both x2 and x4.
                    index = (lane + steps) % 4
                    tree = addresses[index]
                    if domain == 0:  # WOTS, h=30,d=3,w=256, bottom layer
                        layer, keypair, chain = 0, (255, 256, 511, 1023)[index], 3 * lane
                    else:  # BGS Q40, bucket 0..63, inner layer 1, owner/leaf 0..15
                        layer, keypair, chain = lane % 2, (lane << 16) | (1 << 9) | lane, (1 << 20) | lane
                    prefix = (bytes([layer]) + tree.to_bytes(8, "big") + bytes([domain])
                              + be32(keypair) + be32(chain))
                    start = (0, limit - steps, (limit - steps) // 2, (limit - steps) // 3)[lane]
                    node = sha256(b"node" + salt + bytes([lane])).digest()[:16]
                    nodes.append(node)
                    adrs.append(prefix + be32(0))
                    starts.append(start)
                    for step in range(start, start + steps):
                        node = sha256(seed + bytes(48) + prefix + be32(step) + node).digest()[:16]
                    answers.append(node)
                buf = ct.create_string_buffer(b"".join(nodes), lanes * 16)
                count = lib.probe_chain(lanes, steps, seed, b"".join(adrs),
                                        (ct.c_uint32 * lanes)(*starts), buf)
                case = f"x{lanes} domain={domain} steps={steps}"
                equal(buf.raw, b"".join(answers), case)
                equal(count, lanes * steps, case + " operations")
                cases += 1
    return cases


def block(msg, counter, index):
    return sha256(msg + be32(counter) + be32(index)).digest()[:16]


def check_blocks(lib, messages):
    batches = 0
    for msg in messages:
        for counter in (0, 1, 0xfd, 0xfe, 0xff, 0xfffd, 0xffff, 0xfffffe, 0x7ffffffe, 0xfffffffc):
            buf = ct.create_string_buffer(64)
            values = (ct.c_uint32 * 4)()
            ops = lib.probe_first(msg, counter, buf, values)
            blocks = [block(msg, counter + lane, 0) for lane in range(4)]
            equal(buf.raw, b"".join(blocks), f"block0 {counter}")
            equal(list(values), [int.from_bytes(b[:4], "big") for b in blocks], "threshold words")
            equal(ops, 4, "block0 operations")
            batches += 1
            for index in range(1, 125, 4):  # same starts as bgs_encode_finish, last 121..124
                ops = lib.probe_blocks(msg, counter, index, buf)
                expected = b"".join(block(msg, counter, index + lane) for lane in range(4))
                equal(buf.raw, expected, f"continuation {counter}, {index}")
                equal(ops, 4, "continuation operations")
                batches += 1
    return batches


def check_encoder(lib, messages):
    # Enumerate one weighted Q40 codeword, then independently form the 2*11-layer rank.
    caps, weights = (1, 2, 2, 1, 2), (1, 3, 4, 4, 4)
    single = sum(prod(w ** digit for w, digit in zip(weights, digits))
                 for digits in product(*(range(cap + 1) for cap in caps)) if sum(digits) == 3)
    equal(single, 793, "single-layer weight")
    total = single ** 22
    bits = (total - 1).bit_length()
    offset = 32 + 30 + 2 * (6 + 3 + 11 * 4)
    block_count = (offset + bits + 127) // 128

    def attempt(msg, counter, delta):
        first = block(msg, counter, 0)
        if int.from_bytes(first[:4], "big") >= delta:
            return False, 1
        stream = first + b"".join(block(msg, counter, i) for i in range(1, block_count))
        rank = (int.from_bytes(stream, "big") >> (len(stream) * 8 - offset - bits)) % (1 << bits)
        return rank < total, block_count

    attempts, searches, outcomes = 0, [], set()
    for msg in messages:
        for counter in (*range(32), 0xff, 0x100, 0xffff, 0x10000, 0xfffffffe, 0xffffffff):
            value = int.from_bytes(block(msg, counter, 0)[:4], "big")
            for delta in (value, value + 1):
                if delta == 0:  # zero is outside the public parameter range
                    continue
                answer, count = attempt(msg, counter, delta)
                actual_ctr, ops = ct.c_uint32(counter), ct.c_uint64()
                ok = lib.probe_encoder(msg, delta, ct.byref(actual_ctr), 0, ct.byref(ops))
                equal((ok, ops.value), (int(answer), count), f"attempt {counter} delta={delta}")
                outcomes.add((answer, count))
                attempts += 1
        for delta in (41984, (1 << 28) - 1, 1 << 28, 1 << 32):
            count = 0
            for counter in range(2_000_000):
                accepted, spent = attempt(msg, counter, delta)
                count += spent
                if accepted:
                    break
            else:
                raise AssertionError("fixed minimum-counter vector exceeded search bound")
            if delta < (1 << 28):  # complete the final block0 batch in the x4 path
                count += 3 - counter % 4
            actual_ctr, ops = ct.c_uint32(), ct.c_uint64()
            ok = lib.probe_encoder(msg, delta, ct.byref(actual_ctr), 1, ct.byref(ops))
            equal((ok, actual_ctr.value, ops.value), (1, counter, count), f"search delta={delta}")
            searches.append(counter)
    equal(outcomes, {(False, 1), (False, block_count), (True, block_count)}, "decision coverage")
    return attempts, searches


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-arm", action="store_true", help="fail if native SHA2 is unavailable")
    args = parser.parse_args()
    if not available():
        print("SKIP: native AArch64 SHA2 unavailable")
        return 1 if args.require_arm else 0
    messages = [bytes(range(32)), sha256(b"independent encoder test").digest()]
    with tempfile.TemporaryDirectory() as temp:
        lib = load_bridge(temp)
        chains = check_chains(lib)
        batches = check_blocks(lib, messages)
        attempts, searches = check_encoder(lib, messages)
    print(f"PASS: {chains} chain batches, {batches} encoder batches, {attempts} threshold/rank "
          f"decisions, {len(searches)} minimum-counter searches; bytes and operation counts match.")
    print(f"Q40 delta=41984 minimum counters: {searches[::4]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
