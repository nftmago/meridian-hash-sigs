#!/usr/bin/env python3
"""Compare the 88 legacy fixture evaluations at SPHINCS-Parameters b84af7a.

Usage: python3 check_legacy_parity.py BASELINE_MODEL PATCHED_MODEL FIXTURES
Each model.py must be in its upstream model/ directory beside the corresponding
parameters.json and third_party/ tree. The fixture file is tests/fixtures.json.
"""
import argparse
import importlib.util
import json
from pathlib import Path
import struct


EXPECTED_EVALUATIONS = 88


def load_model(name, path):
    spec = importlib.util.spec_from_file_location(name, path.resolve())
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def evaluate(model, fixtures):
    results = {}
    for w in fixtures['wots_len']:
        results['wots_len/' + w] = model.wots_len(int(w))
    for w in fixtures['wots_len_wc']:
        results['wots_len_wc/' + w] = model.wots_len(int(w), wc=True)
    for w in fixtures['swn']:
        results['swn/' + w] = model.SWN[int(w)]

    baseline = model.PARAMETERS['baseline']
    results['baseline'] = model.spx_metrics(*(baseline[k] for k in ('h', 'd', 'k', 'a', 'w')))
    for key in fixtures['stateless']:
        results['stateless/' + key] = model.spx_metrics(*map(int, key.split(',')))
    for key in fixtures['variants']:
        scheme, args = key.split('|')
        results['variants/' + key] = model.scheme_metrics(scheme, *map(int, args.split(',')))
    for family, rows in fixtures['stateful'].items():
        metrics = getattr(model, family + '_metrics')
        for key in rows:
            scheme, *args = key.split(',')
            results[f'stateful/{family}/{key}'] = metrics(scheme, *map(int, args))

    for key in fixtures['bgs']:
        scheme, dw, cfg = key.split('|', 2)
        h, *fts = model.bgs_key(cfg)
        results['bgs/' + key] = model.bgs_metrics(scheme, h, *map(int, dw.split(',')), *fts)
    for key, row in fixtures['bgs_paper'].items():
        if key == '_about':
            continue
        args = model.bgs_key(key)
        results['bgs_paper/' + key] = model.bgs_fts_metrics(*args)
        if 'bits' in row:
            results['bgs_paper_bits/' + key] = model.bgs_cover_bits(*args, row['q_s_log2'])
    q = model.PARAMETERS['bgs_cc']['q_s_log2']
    for key in fixtures['bgs_cover_bits']:
        results['bgs_cover_bits/' + key] = model.bgs_cover_bits(*model.bgs_key(key), q)
    return results


def check_equal(path, baseline, patched):
    if type(baseline) is not type(patched):
        raise SystemExit(f'{path}: types differ ({type(baseline).__name__}, {type(patched).__name__})')
    if isinstance(baseline, dict):
        if baseline.keys() != patched.keys():
            raise SystemExit(f'{path}: fields differ ({baseline.keys() ^ patched.keys()})')
        for key in baseline:
            check_equal(f'{path}/{key}', baseline[key], patched[key])
    elif isinstance(baseline, float):
        if struct.pack('>d', baseline) != struct.pack('>d', patched):
            raise SystemExit(f'{path}: float64 values differ ({baseline.hex()}, {patched.hex()})')
    elif baseline != patched:
        raise SystemExit(f'{path}: values differ ({baseline!r}, {patched!r})')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('baseline_model', 'patched_model', 'fixtures'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    with args.fixtures.open(encoding='utf-8') as stream:
        fixtures = json.load(stream)
    baseline = evaluate(load_model('baseline_model', args.baseline_model), fixtures)
    patched = evaluate(load_model('patched_model', args.patched_model), fixtures)
    if len(baseline) != EXPECTED_EVALUATIONS:
        raise SystemExit(f'Expected {EXPECTED_EVALUATIONS} legacy evaluations, found {len(baseline)}')
    check_equal('fixtures', baseline, patched)
    print(f'{len(baseline)}/{EXPECTED_EVALUATIONS} fixture-derived evaluations match exactly, '
          'including the binary64 representation of floating results.')


if __name__ == '__main__':
    main()
