#!/usr/bin/env python3
"""Independent archive and progress replay of the censored 30-second F4 cell."""

import hashlib
import json
import sys
from pathlib import Path


def run(root):
    hashes = (root/'SHA256SUMS').read_text().splitlines()
    assert len(hashes) == 5
    for line in hashes:
        digest, rel = line.split('  ', 1)
        assert hashlib.sha256((root/rel).read_bytes()).hexdigest() == digest
    manifest = dict(line.split('\t', 1) for line in (root/'manifest.tsv').read_text().splitlines())
    assert manifest['source_sha'] == 'aef5368b612765b724362f3e7a2f9f4f4942535a'
    assert manifest['binary_sha256'] == '77f5f411df75b51a0a0ebf6173e614cb7842bc355cd1317d0b5d83ae16119980'
    flow = dict(line.split('\t', 1) for line in (root/'flow.tsv').read_text().splitlines())
    assert flow['exit_code'] == '124'
    assert 179_000_000_000 <= int(flow['wall_ns']) <= 183_000_000_000
    assert not (root/'case.json').read_bytes()
    assert 'real 180.' in (root/'resource.txt').read_text()
    events = []
    for line in (root/'case.stderr').read_text().splitlines():
        assert line.startswith('pdp_f4_progress/v1 ')
        event = dict(item.split('=', 1) for item in line.split()[1:])
        assert int(event['done']) <= int(event['total'])
        events.append(event)
    assert len(events) == 388
    assert any(e['step'] == '35' and e['phase'] == 'eliminate_done'
               and int(e['done']) == 2854 for e in events)
    assert any(e['step'] == '36' and e['phase'] == 'reducer_start'
               and int(e['dense_entries']) == 1_121_968_882 for e in events)
    assert any(e['step'] == '36' and e['phase'] == 'stop_oversize' for e in events)
    assert events[-1]['step'] == '36' and events[-1]['phase'] == 'snapshot_done'
    assert int(events[-1]['muladds']) == 11_317_652_252
    return {'schema': 'pdp-f4-budget30-independent-replay/v1',
            'status': 'pass', 'hashed_files': len(hashes),
            'exit_code': 124, 'events': len(events),
            'last_phase': events[-1]['phase'], 'last_step': 36,
            'wall_ns': int(flow['wall_ns'])}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
