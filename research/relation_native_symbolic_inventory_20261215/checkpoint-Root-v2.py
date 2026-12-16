"""Byte/mode checkpoint of the full new source+machine context; metadata only."""
from pathlib import Path
import hashlib
import io
import json
import lzma
import os
import stat
import tarfile

study = Path(__file__).resolve().parent
target = Path('/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2')
durable = Path('/workspace/relation-native-symbolic-inventory-Root-20261215-v2')
archive = durable/'complete-source-and-machine-context.tar.xz'
floor = 1073741824
archive_cap = 167772160
precheck = json.loads((study/'ROOT_CODEGEN_PRECHECK_V2.json').read_text())
assert precheck['full_fresh_ELF_objects'] == 256
assert precheck['source_dependency_context_postguards_pass']
assert precheck['all_sampled_resource_limits_pass']
rows = []


def free():
    fs = os.statvfs('/workspace')
    return fs.f_bavail*fs.f_frsize


def digest(stream):
    h = hashlib.sha256()
    size = 0
    for block in iter(lambda:stream.read(1048576), b''):
        h.update(block)
        size += len(block)
    return h.hexdigest(), size


for p in sorted(target.rglob('*')):
    if p.is_dir():
        continue
    assert p.is_file() and not p.is_symlink(), str(p)
    with p.open('rb') as f:
        h, size = digest(f)
    rows.append({'path':str(p.relative_to(target)), 'sha256':h, 'bytes':size,
                 'mode':stat.S_IMODE(p.stat().st_mode), 'mtime_ns':p.stat().st_mtime_ns})
assert len(rows) == 4926, len(rows)
manifest = durable/'COMPLETE_FILES.json'
manifest.open('x').write(json.dumps(rows,indent=2)+'\n')
before = free()
assert before-floor >= archive_cap+16777216


class BudgetWriter:
    def __init__(self, file):
        self.file = file
        self.written = 0

    def write(self, block):
        if self.written+len(block) > archive_cap or free()-len(block) < floor+16777216:
            raise OSError('durable checkpoint budget exhausted; preserve partial archive unqualified')
        result = self.file.write(block)
        self.written += result
        return result

    def flush(self):
        self.file.flush()


with archive.open('xb') as raw:
    budget = BudgetWriter(raw)
    with lzma.LZMAFile(budget,'w',preset=6) as packed:
        with tarfile.open(fileobj=packed,mode='w|',format=tarfile.PAX_FORMAT) as tar:
            for row in rows:
                p = target/row['path']
                info = tarfile.TarInfo(row['path'])
                info.size = row['bytes']
                info.mode = row['mode']
                info.mtime = 0
                with p.open('rb') as source:
                    tar.addfile(info,source)
    raw.flush()
    os.fsync(raw.fileno())
expected = {row['path']:row for row in rows}
seen = set()
with lzma.open(archive,'rb') as packed:
    with tarfile.open(fileobj=packed,mode='r|') as tar:
        for member in tar:
            assert member.isfile() and member.name in expected and member.name not in seen
            row = expected[member.name]
            assert member.mode == row['mode'] and member.size == row['bytes']
            stream = tar.extractfile(member)
            assert digest(stream) == (row['sha256'],row['bytes'])
            seen.add(member.name)
assert seen == set(expected)
for row in rows:
    p=target/row['path']
    with p.open('rb') as f:
        assert digest(f) == (row['sha256'],row['bytes'])
    assert stat.S_IMODE(p.stat().st_mode) == row['mode']
with archive.open('rb') as f:
    archive_sha, archive_bytes = digest(f)
receipt = {'schema':'complete-full-source-machine-Root-checkpoint/v1',
    'archive':str(archive), 'archive_sha256':archive_sha, 'archive_bytes':archive_bytes,
    'file_count':len(rows), 'logical_bytes':sum(r['bytes']for r in rows),
    'every_archive_member_readback_bytes_modes_exact':True,
    'all_live_files_postguard_exact':True,'persistent_free_before':before,
    'persistent_free_after':free(),'original_floor_preserved':free()>=floor,
    'old_artifacts_or_sources_changed':False,'GNU_link_admitted_by_this_receipt_alone':False,
    'runtime_qualification':False,'clock_observations':0,'original15x_achieved':False}
(study/'ROOT_DURABLE_CHECKPOINT_V2.json').open('x').write(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
