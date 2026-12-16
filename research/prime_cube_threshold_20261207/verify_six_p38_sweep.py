#!/usr/bin/env python3
"""Independently replay the frozen larger-field sweep, including partial runs."""
import contextlib, io, json, re, runpy
from pathlib import Path

here = Path(__file__).resolve().parent
with contextlib.redirect_stdout(io.StringIO()):
    verify = runpy.run_path(str(here / 'verify_sixdlp.py'))['verify']

raw = json.loads((here / 'six_p38_sweep_raw.json').read_text())
assert len(raw) == 8
cases = {}
for r in raw:
    key = (r['seed'], r['size'])
    assert key not in cases and r['p'] == 274877906899
    lines = list(map(json.loads, r['stdout'].splitlines()))
    match = re.search(r'MAX_RSS_KIB=(\d+)', r['stderr'])
    failed = r.get('timeout', False) or r.get('exit_code') != 0
    if lines:
        x = verify(r['stdout'], allow_partial=failed)
        h = lines[0]
        assert (h['p'], h['size'], h['seed']) == (r['p'], r['size'], r['seed'])
        x['q'] = [h['qx'], h['qy']]
        perm = next((z for z in lines if z['arm'] == 'permutation_setup'), None)
        setup = next((z for z in lines if z['arm'] == 'setup'), None)
        if setup:
            assert perm and perm['entries'] == setup['triples']
            assert perm['permutation_ms'] <= setup['table_ms']
        x['permutation_ms'] = perm['permutation_ms'] if perm else None
    else:
        assert failed
        x = {'partial': True, 'reason': 'before_header'}
    x.update(exit_code=r.get('exit_code'), timeout=r.get('timeout', False),
             rss_kib=int(match.group(1)) if match else None,
             elapsed_s=r['elapsed_s'])
    cases[key] = x

out = []
for seed in (20261581, 20261582):
    baseline = cases[(seed, 80)]
    known_q = [cases[(seed, b)].get('q') for b in (80, 120, 160, 180)]
    assert len({tuple(q) for q in known_q if q is not None}) <= 1
    for b in (80, 120, 160, 180):
        x = cases[(seed, b)]
        complete = x.get('complete', False)
        x['cold_ratio_to_b80'] = (x['cold_ms'] / baseline['cold_ms']
                                  if complete and baseline.get('complete') else None)
        x['cold_ratio_to_bsgs'] = (x['cold_ms'] / x['bsgs_ms']
                                   if complete and x.get('bsgs_ms') else None)
        out.append({'seed': seed, 'B': b, **x})

(here / 'six_p38_sweep_summary.json').write_text(json.dumps(out, indent=2) + '\n')
print('PASS: all available transcripts independently replayed')
for row in out:
    print(json.dumps(row))
