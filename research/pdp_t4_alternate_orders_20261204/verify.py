#!/usr/bin/env python3
"""Independent archive and progress replay of the two alternate orders."""

import csv
import hashlib
import json
import sys
from pathlib import Path

EXPECTED = {'qquu': (329, 18_153, 154_378_790, 30_546, 1_600_543),
            'uquq': (321, 33_593, 447_381_316, 53_998, 2_403_308)}


def run(root):
    hashes = (root/'SHA256SUMS').read_text().splitlines()
    assert len(hashes) == 6
    for line in hashes:
        digest, rel = line.split('  ', 1)
        assert hashlib.sha256((root/rel).read_bytes()).hexdigest() == digest
    manifest = dict(line.split('\t', 1) for line in (root/'manifest.tsv').read_text().splitlines())
    assert manifest['source_sha'] == '94916a82a2058f0d53b9aa6995bdb98299abc1ba'
    assert manifest['binary_sha256'] == '2ce729fac370d48c10e4aa1a89bde207d5a1a404e581d037d0074503cecb98cd'
    flow = list(csv.DictReader((root/'flow.tsv').open(), delimiter='\t'))
    assert [r['order'] for r in flow] == ['qquu', 'uquq']
    cells = []
    for row in flow:
        order = row['order']
        n_events, n_reducers, n_dense, n_cols, n_nnz = EXPECTED[order]
        assert int(row['exit_code']) == 124
        assert 59_000_000_000 <= int(row['wall_ns']) <= 65_000_000_000
        assert not (root/'cases'/f'{order}.json').read_bytes()
        events = []
        for line in (root/'cases'/f'{order}.stderr').read_text().splitlines():
            assert line.startswith('pdp_f4_progress/v1 ')
            e = dict(item.split('=', 1) for item in line.split()[1:])
            assert int(e['done']) <= int(e['total'])
            events.append(e)
        assert len(events) == n_events
        step = [e for e in events if e['step'] == '35']
        probes = [e for e in step if e['phase'] == 'reachable_probe']
        assert len(probes) == 1
        probe = probes[0]
        assert (int(probe['done']), int(probe['total']),
                int(probe['dense_entries']), int(probe['cols']), int(probe['nnz'])) == (
                    n_reducers, n_reducers, n_dense, n_cols, n_nnz)
        phases = [e['phase'] for e in step]
        assert phases.index('reducer_start') < phases.index('reachable_probe')
        assert phases.index('reachable_probe') < phases.index('stop_oversize')
        assert events[-1]['phase'] == 'snapshot_done' and events[-1]['step'] == '35'
        cells.append({'order': order, 'exit_code': 124, 'events': len(events),
                      'dense_entries': n_dense, 'reachable_reducers': n_reducers,
                      'last_phase': events[-1]['phase']})
    return {'schema': 'pdp-t4-alternate-orders-independent-replay/v1',
            'status': 'pass', 'hashed_files': len(hashes), 'cells': cells}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
