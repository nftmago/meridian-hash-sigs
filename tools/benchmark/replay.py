#!/usr/bin/env python3
"""Rebuild and compare the pre-interleaving implementation with the current public API.

Example: python3 tools/benchmark/replay.py --baseline /path/to/old-release/src --output timings.csv
Use a baseline with the original BgsParams, BgsScheme, key and metrics layouts.
Both implementations are compiled separately with the same C compiler and flags.
CSV output includes every paired timing and setup measurement. Diagnostics and source
fingerprints go to stderr. The default 25-message experiment runs on one and twelve threads.
"""
import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from statistics import mean, median

HERE = Path(__file__).resolve().parent
CFILES = ('bgs2p.c', 'sha256.c', 'keccak256.c', 'code_dp.c')
FILES = (*CFILES, 'bgs2p.h', 'hash_backend.h', 'code_dp.h')


def fingerprint(src):
    h = hashlib.sha256()
    for name in sorted(FILES):
        h.update(name.encode() + b'\0' + (src / name).read_bytes() + b'\0')
    return h.hexdigest()


def build(baseline, current, temp, arm_crypto, force_scalar):
    cc = shlex.split(os.environ.get('CC', 'cc'))
    flags = ['-std=c99', '-D_POSIX_C_SOURCE=200809L', '-DBGS_ENABLE_PTHREADS',
             '-pthread', '-O3', '-Wall', '-Wextra', '-Werror']
    if arm_crypto:
        flags.append('-march=armv8-a+crypto')
    if force_scalar:
        flags.append('-DBGS_FORCE_SCALAR')
    print(subprocess.check_output([*cc, '--version'], text=True).splitlines()[0], file=sys.stderr)
    print('Compiler flags:', ' '.join(flags), file=sys.stderr)
    # Give every externally defined legacy function a distinct link name. This also
    # isolates the two backends and their global thread settings on ELF and Mach-O.
    symbols = set()
    for name in CFILES:
        symbols.update(re.findall(r'^(?:void|int|size_t|uint64_t|uint32_t)\s+(\w+)\s*\(',
                                  (baseline / name).read_text(), re.M))
    prefix = temp / 'baseline-names.h'
    prefix.write_text(''.join(f'#define {s} baseline_{s}\n' for s in sorted(symbols)))
    objects = []
    for i, name in enumerate(CFILES):
        obj = temp / f'baseline-{i}.o'
        subprocess.run([*cc, *flags, '-include', str(prefix), '-c', str(baseline/name),
                        '-o', str(obj)], check=True)
        objects.append(str(obj))
    exe = temp/'replay'
    subprocess.run([*cc, *flags, '-I', str(current), str(HERE/'comparison.c'),
                    *(str(current/name) for name in CFILES), *objects, '-o', str(exe)], check=True)
    return exe


def summarize(path):
    with path.open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    for threads in sorted({int(row['threads']) for row in rows}):
        selected = [r for r in rows if int(r['threads']) == threads]
        for metric, size, length in sorted({(r['metric'], r['bytes'], r['msg_bytes']) for r in selected}):
            if metric == 'cache_init_ms':
                continue
            group = [r for r in selected if (r['metric'], r['bytes'], r['msg_bytes']) == (metric, size, length)]
            samples = {}
            for r in group:
                samples.setdefault(r['mode'], {})[int(r['input'])] = float(r['time_ms'])
            baseline = samples['stock']
            for mode, times in samples.items():
                if times.keys() != baseline.keys():
                    raise ValueError(f'Unpaired timing rows for {metric}, {mode}')
                fractions = [(baseline[k] - times[k])/baseline[k] for k in baseline]
                unit, scale = ('us', 1000) if metric == 'verify_batch_ms' else ('ms', 1)
                message = f'{metric} {size} B {threads}T {length}-byte input {mode}: {median(times.values())*scale:.3f} {unit}'
                if mode != 'stock':
                    message += f', median paired latency reduction vs stock {median(fractions):.2%}'
                print(message, file=sys.stderr)
            if metric == 'sign_ms':
                setup = {r['mode']: float(r['time_ms']) for r in selected if r['metric'] == 'cache_init_ms'}
                for mode in ('top', 'both'):
                    difference = mean(samples['none'].values()) - mean(samples[mode].values())
                    if difference > 0:
                        count = math.floor(setup[mode]/difference) + 1
                        print(f'Public {mode} setup {setup[mode]:.3f} ms, '
                              f'projected time payback vs current uncached: {count} signs', file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--baseline', type=Path, required=True, help='Directory containing the pre-optimization bgs2p.c')
    p.add_argument('--current', type=Path, default=HERE.parent.parent/'src')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--threads', type=int, nargs='+', default=[1, 12], choices=range(1, 33), metavar='N')
    p.add_argument('--scalar', action='store_true', help='Use the portable scalar SHA-256 backend in both versions')
    args = p.parse_args()
    base, current = args.baseline.resolve(), args.current.resolve()
    arm_crypto = not args.scalar and platform.machine().lower() in ('arm64', 'aarch64')
    print(f'{platform.platform()}, ARMv8 +crypto flag={arm_crypto}', file=sys.stderr)
    with tempfile.TemporaryDirectory() as folder:
        # Report the exact files compiled even when the enclosing checkout changes.
        temp = Path(folder)
        for label, path in [('baseline', base), ('current', current)]:
            snapshot = temp/label
            snapshot.mkdir()
            for name in FILES:
                shutil.copyfile(path/name, snapshot/name)
            print(f'{label} source SHA256 {fingerprint(snapshot)}', file=sys.stderr)
        exe = build(temp/'baseline', temp/'current', temp, arm_crypto, args.scalar)
        with args.output.open('x') as out:
            out.write('metric,bytes,threads,msg_bytes,input,mode,time_ms,hashes,cache_bytes\n')
            out.flush()
            for threads in dict.fromkeys(args.threads):
                subprocess.run([str(exe), str(threads)], check=True, stdout=out)
    summarize(args.output)


if __name__ == '__main__':
    main()
