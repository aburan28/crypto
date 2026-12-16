"""Metadata custody only: all selected source/runtime/observation bytes and modes."""
from pathlib import Path
import hashlib, io, json, lzma, os, stat, tarfile
s=Path(__file__).resolve().parent
repo=s.parents[1]
base=Path('/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2')
runtime=base/'phase-ledger-v1'
archive=runtime/'source-and-runtime-v1.tar.xz'
cap=6*1024*1024
floor=1073741824
def digest(f):
    h=hashlib.sha256();n=0
    for b in iter(lambda:f.read(1048576),b''):h.update(b);n+=len(b)
    return h.hexdigest(),n
def free(path):
    v=os.statvfs(path);return v.f_bavail*v.f_frsize
for stage,code in [('build',0),('ledger-unit',0),('producer-unit',0),('checker-unit',0),('run',0),('analyze',0),('entry-refusal',1)]:
    assert (runtime/stage/'build.exit').read_text().strip()==str(code)
    assert (runtime/stage/'resource-monitor-finished.txt').read_text().strip()=='resource_refused=false'
paths=[]
for root in [repo/'crates/certified-relations',repo/'crates/relation-replay-checker',repo/'crates/relation-field-ledger',s]:
    paths.extend(p for p in root.rglob('*')if p.is_file())
paths.extend(p for p in runtime.rglob('*')if p.is_file() and 'cargo-target' not in p.relative_to(runtime).parts)
images=[runtime/'cargo-target/debug/relation-phase-ledger']
import re
for p in (runtime/'cargo-target').rglob('*'):
    if p.is_file() and re.fullmatch(r'(certified_relations|relation_replay_checker|relation_field_ledger)-[0-9a-f]+',p.name):
        assert p.read_bytes()[:4]==b'\x7fELF'
        images.append(p)
assert len(images)==4
paths.extend(images+[base/'native-monitor',repo/'src/cryptanalysis/f4_fp.rs',repo/'src/cryptanalysis/f4_fp/certified.rs'])
refs=json.loads(lzma.decompress((s/'BASELINE_GUARD_V1.json.xz').read_bytes()))['records']
paths.extend(Path(r['path'])for r in refs)

paths=sorted(set(paths))
assert archive not in paths
records=[];objects={}
for p in sorted(paths):
    assert not p.is_symlink()
    with p.open('rb')as f:h,n=digest(f)
    records.append({'absolute_path':str(p),'bytes':n,'mode':stat.S_IMODE(p.stat().st_mode),'sha256':h})
    objects.setdefault(h,p)
manifest={'schema':'exact-phase-runtime-custody/v1','records':records,'scope':'whole coupled producer/checker source; all raw calls/queries/proofs/inputs and stage records; all4 new runtime/unit images; frozen monitor; all4682 immutable baseline files; two Root source files as references only','excluded':'Cargo compilation intermediates remain in existingtmpfs; no complete Root or whole-build-object custody claim','prefixes':{str(repo)+'/':'source',str(base)+'/':'native-context','/workspace/relation-p53-native-lazy-20261209/':'historical-reference'}}
data=(json.dumps(manifest,indent=2)+'\n').encode()
assert free('/workspace')>floor+4*1024*1024 and free('/dev/shm')>floor+cap
class Budget:
    def __init__(self,f):self.f=f;self.n=0
    def write(self,b):
        assert self.n+len(b)<=cap and free('/workspace')>floor and free('/dev/shm')>floor+len(b)
        n=self.f.write(b);self.n+=n;return n
    def flush(self):self.f.flush()
filters=[{'id':lzma.FILTER_LZMA2,'dict_size':67108864,'lc':3,'lp':0,'pb':2,'mode':lzma.MODE_NORMAL,'nice_len':64,'mf':lzma.MF_BT4,'depth':0}]
with archive.open('xb')as raw:
    with lzma.LZMAFile(Budget(raw),'w',filters=filters)as packed:
        with tarfile.open(fileobj=packed,mode='w|',format=tarfile.PAX_FORMAT)as tar:
            info=tarfile.TarInfo('MANIFEST.json');info.size=len(data);info.mode=0o600;tar.addfile(info,io.BytesIO(data))
            for h,p in sorted(objects.items()):
                info=tarfile.TarInfo('objects/'+h);info.size=p.stat().st_size;info.mode=0o600
                with p.open('rb')as f:tar.addfile(info,f)
    raw.flush();os.fsync(raw.fileno())
seen=set();manifest_seen=False
with lzma.open(archive,'rb')as packed:
    with tarfile.open(fileobj=packed,mode='r|')as tar:
        for member in tar:
            assert member.isfile();f=tar.extractfile(member)
            if member.name=='MANIFEST.json':assert not manifest_seen and f.read()==data;manifest_seen=True;continue
            h=member.name.removeprefix('objects/');assert member.name=='objects/'+h and h in objects and h not in seen
            assert digest(f)==(h,objects[h].stat().st_size);seen.add(h)
assert manifest_seen and seen==set(objects)
for r in records:
    p=Path(r['absolute_path'])
    with p.open('rb')as f:assert digest(f)==(r['sha256'],r['bytes'])
    assert stat.S_IMODE(p.stat().st_mode)==r['mode']
with archive.open('rb')as f:h,n=digest(f)
receipt={'schema':'exact-phase-runtime-custody-result/v1','archive':str(archive),'archive_sha256':h,'archive_bytes':n,'logical_files':len(records),'literal_objects':len(objects),'logical_bytes':sum(r['bytes']for r in records),'all_archive_and_live_bytes_modes_verified':True,'public':False,'Root_qualified':False,'Root_fastpath_executed':False,'performance_admitted':False,'original15x_achieved':False}
(s/'RUNTIME_CUSTODY_V1.json').open('x').write(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
