"""Restore and audit Git source-file bytes only; never algebra or test execution."""
from pathlib import Path
import hashlib
import json
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
STUDY = Path(__file__).resolve().parent
GIT = ['git', '-c', 'gc.auto=0', '-c', 'maintenance.auto=false']
roots = ['src', 'crates', 'tools/factor-base', 'tools/volcano-cli',
         'isogeny_algos', 'research/pencil_large_prime_20261029']
literal = re.compile(r'(?:include(?:_str|_bytes)?!\s*\(\s*|#\[path\s*=\s*)"([^"\n]+)"')
concat = re.compile(r'concat!\s*\(\s*env!\s*\(\s*"CARGO_MANIFEST_DIR"\s*\)\s*,\s*"([^"\n]+)"', re.S)
seen = set()
targets = set()
verified = {}
restored = {}
untracked = set()


def entries(paths):
    raw = subprocess.check_output(GIT + ['ls-tree', '-rz', 'HEAD', '--', *sorted(paths)], cwd=ROOT)
    result = {}
    for item in raw.split(b'\0'):
        if not item:
            continue
        meta, path = item.decode().split('\t', 1)
        mode, kind, blob = meta.split()
        if kind == 'blob':
            result[path] = (mode, blob)
    return result


def check(name, mode, blob):
    p = ROOT / name
    b = p.read_bytes()
    actual = hashlib.sha1(f'blob {len(b)}\0'.encode() + b).hexdigest()
    assert actual == blob, 'Git byte mismatch: ' + name
    assert bool(p.stat().st_mode & 0o111) == (mode == '100755'), 'Git mode mismatch: ' + name
    verified[name] = {'git_blob': blob, 'mode': mode, 'bytes': len(b),
                      'sha256': hashlib.sha256(b).hexdigest()}


with (STUDY / 'raw/hydration-rounds.jsonl').open('x') as log:
    while True:
        pending = [p for d in roots for p in (ROOT / d).rglob('*.rs') if p not in seen]
        if not pending:
            break
        for p in pending:
            seen.add(p)
            text = p.read_text(errors='replace')
            candidates = [p.parent / n for n in literal.findall(text) if '\\' not in n]
            for suffix in concat.findall(text):
                candidates.append(Path(str(ROOT) + suffix))
                for parent in p.parents:
                    if parent == ROOT:
                        break
                    if (parent / 'Cargo.toml').is_file():
                        candidates.append(Path(str(parent) + suffix))
                        break
            for q in candidates:
                q = q.resolve()
                if q.is_relative_to(ROOT):
                    targets.add(q.relative_to(ROOT).as_posix())
        selected = {n: v for n, v in entries(targets).items() if n in targets}
        missing = [n for n in selected if not (ROOT / n).is_file()]
        log.write(json.dumps({'requested_before_restore': missing}) + '\n')
        log.flush()
        if missing:
            subprocess.run(GIT + ['restore', '--worktree', '--ignore-skip-worktree-bits',
                                 '--', *sorted(missing)], cwd=ROOT, check=True)
        for n, (mode, blob) in selected.items():
            check(n, mode, blob)
            if n in missing:
                restored[n] = verified[n]
            if n.endswith('.rs'):
                parent = n.rsplit('/', 1)[0]
                if parent not in roots:
                    roots.append(parent)
        untracked = targets - selected.keys()
    # Audit every materialized tracked source/dependency file, not just its presence.
    for n, (mode, blob) in entries(roots).items():
        if (ROOT / n).is_file():
            check(n, mode, blob)
    out = {'schema': 'current-root-git-source-custody/v1',
           'git_head': subprocess.check_output(GIT + ['rev-parse', 'HEAD'], text=True).strip(),
           'verified': verified, 'restored': restored,
           'parser_or_untracked_targets_not_synthesized': sorted(untracked),
           'dynamic_macros_compiler_authoritative': True, 'numerical_execution': False}
    with (STUDY / 'HYDRATION.json').open('x') as f:
        json.dump(out, f, indent=2)
        f.write('\n')
    with (ROOT / '.git/info/sparse-checkout').open('a') as f:
        f.write(''.join('/' + n + '\n' for n in restored))
print('Git source closure:', len(verified), 'exact files;', len(restored), 'restored literals.')
