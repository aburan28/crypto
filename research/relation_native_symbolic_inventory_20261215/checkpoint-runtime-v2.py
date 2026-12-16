"""Exact deduplicated custody of actual runtime/observation bytes and modes."""
from pathlib import Path
import hashlib
import json
import lzma
import os
import stat
import tarfile

study=Path(__file__).resolve().parent
target=Path('/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2')
durable=Path('/workspace/relation-native-symbolic-inventory-runtime-20261215-v2')
durable.mkdir(exist_ok=False)
archive=durable/'complete-runtime-and-observations.tar.xz'
floor=1073741824
cap=31457280
reserve=8388608
assert (study/'census-runtime-v1/execute/build.exit').read_text().strip()=='0'
assert (study/'analysis-stage-v1/run.exit').read_text().strip()=='0'
assert (study/'parent-runtime-v1/transport/build.exit').read_text().strip()=='0'
assert json.loads((study/'ENTRY_REFUSALS_V1.json').read_text())['actual_refusals']==6


def digest(stream):
    h=hashlib.sha256();size=0
    for block in iter(lambda:stream.read(1048576),b''):
        h.update(block);size+=len(block)
    return h.hexdigest(),size


def free():
    f=os.statvfs('/workspace')
    return f.f_bavail*f.f_frsize


paths=[]
for root in [study,target/'native-build-v2',target/'native-results-v1',target/'call-results-v1',target/'census-results-v1']:
    for p in sorted(root.rglob('*')):
        if root == study and 'runtime-checkpoint-v2' in p.relative_to(study).parts:
            continue  # Exclude this checkpoint's active stdout/stderr/receipt.
        if p.is_file():
            assert not p.is_symlink()
            paths.append(p)
paths += [target/'native-monitor',target/'gnu-v2/link.sh',target/'gnu-v2/bin/ld',target/'gnu-v2/bin/ld.lld']
assert len(set(paths))==len(paths)
records=[];objects={}
for p in sorted(paths):
    with p.open('rb')as f:h,size=digest(f)
    records.append({'absolute_path':str(p),'bytes':size,'mode':stat.S_IMODE(p.stat().st_mode),'sha256':h})
    objects.setdefault(h,p)
manifest={'schema':'complete-actual-runtime-content-custody/v1','records':records,
          'base_complete_Root_context':'/workspace/relation-native-symbolic-inventory-Root-20261215-v2/complete-source-and-machine-context.tar.xz',
          'base_complete_Root_sha256':'5e17ce0b97745a59f48f642e76ffffab85c706f50a2970c3fb2cebdb26feb5fc',
          'base_derived_GNU_metadata_and_interface_reconstruct_from_exact_Root_bytes':True,
          'whole_Root_default_optimized_Cargo_or_historical_profile_qualification':False,
          'restore_rule':'Read every object and verify SHA/size, create only absent known original paths with manifest modes; never overwrite source/evidence'}
data=(json.dumps(manifest,indent=2)+'\n').encode()
(durable/'MANIFEST.json').open('xb').write(data)
before=free();assert before-floor>=cap+reserve


class Budget:
    def __init__(self,file):self.file=file;self.written=0
    def write(self,block):
        if self.written+len(block)>cap or free()-len(block)<floor+reserve:
            raise OSError('fixed runtime checkpoint budget exhausted; partial remains unqualified')
        n=self.file.write(block);self.written+=n;return n
    def flush(self):self.file.flush()


filters=[{'id':lzma.FILTER_LZMA2,'dict_size':67108864,'lc':3,'lp':0,'pb':2,
          'mode':lzma.MODE_NORMAL,'nice_len':64,'mf':lzma.MF_BT4,'depth':0}]
with archive.open('xb')as raw:
    with lzma.LZMAFile(Budget(raw),'w',filters=filters)as packed:
        with tarfile.open(fileobj=packed,mode='w|',format=tarfile.PAX_FORMAT)as tar:
            import io
            info=tarfile.TarInfo('MANIFEST.json');info.size=len(data);info.mode=0o600
            tar.addfile(info,io.BytesIO(data))
            for h,p in sorted(objects.items()):
                info=tarfile.TarInfo('objects/'+h);info.size=p.stat().st_size;info.mode=0o600
                with p.open('rb')as f:tar.addfile(info,f)
    raw.flush();os.fsync(raw.fileno())
seen=set();manifest_seen=False
with lzma.open(archive,'rb')as packed:
    with tarfile.open(fileobj=packed,mode='r|')as tar:
        for member in tar:
            assert member.isfile()
            f=tar.extractfile(member)
            if member.name=='MANIFEST.json':
                assert not manifest_seen and f.read()==data;manifest_seen=True;continue
            h=member.name.removeprefix('objects/')
            assert member.name=='objects/'+h and h in objects and h not in seen
            actual,size=digest(f);assert actual==h and size==objects[h].stat().st_size
            seen.add(h)
assert manifest_seen and seen==set(objects)
for row in records:
    p=Path(row['absolute_path'])
    with p.open('rb')as f:assert digest(f)==(row['sha256'],row['bytes'])
    assert stat.S_IMODE(p.stat().st_mode)==row['mode']
with archive.open('rb')as f:h,size=digest(f)
receipt={'schema':'complete-actual-runtime-checkpoint-result/v1','archive':str(archive),
         'archive_sha256':h,'archive_bytes':size,'logical_files':len(records),
         'unique_literal_objects':len(objects),'logical_bytes':sum(r['bytes']for r in records),
         'all_archive_objects_and_manifest_read_back':True,'every_live_byte_mode_postguard_equal':True,
         'persistent_free_before':before,'persistent_free_after':free(),
         'original_free_floor_preserved':free()>=floor,'all_old_artifacts_retained':True,
         'comparative_clocks':0,'original15x_achieved':False}
(study/'RUNTIME_DURABLE_CHECKPOINT_V2.json').open('x').write(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
