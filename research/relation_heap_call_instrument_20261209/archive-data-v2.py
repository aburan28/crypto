"""Lossless content-addressed custody using standard SHA256, gzip and tar.
All paths/modes are indexed. Literal equality is checked before content dedup;
unchanged inode identity binds aliases, and each archived blob is read back.
"""
from pathlib import Path
import gzip
import hashlib
import io
import json
import os
import stat
import tarfile

s=Path(__file__).resolve().parent
archive=s/'evidence-data-cas.tar.gz'
index=Path('/workspace/scratch/heap-call-content-index.jsonl.gz')
assert not archive.exists() and not index.exists()
groups=[('qualification',Path('/workspace/relation-heap-call-qualification-20261209')),
 ('synthetic-pretty-refused',Path('/workspace/relation-heap-call-synthetic-neutral-20261209')),
 ('synthetic-neutral',Path('/workspace/relation-heap-call-synthetic-neutral-v2-20261209')),
 ('synthetic-invented-positive',Path('/workspace/relation-heap-call-synthetic-hypothetical20-v2-20261209')),
 ('canary-clock',Path('/workspace/relation-heap-call-canary-clock-20261209')),
 ('canary-duplicate',Path('/workspace/relation-heap-call-canary-duplicate-20261209')),
 ('raw',s/'raw')]
for p in sorted(s.glob('*ANALYSIS*')):
 if p.is_dir():groups.append(('reports/'+p.name,p))


def entries():
 for label,root in groups:
  for directory,dirs,files in os.walk(root):
   dirs.sort()
   for name in sorted(files):
    p=Path(directory)/name;st=p.lstat()
    assert stat.S_ISREG(st.st_mode) and not p.is_symlink()
    yield label,label+'/'+p.relative_to(root).as_posix(),p,st


def fingerprint(st):
 return st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns,st.st_ctime_ns,stat.S_IMODE(st.st_mode)


inodes={};objects={};counts={};total=0
with index.open('xb') as raw,gzip.GzipFile(filename='',mode='wb',fileobj=raw,compresslevel=1,mtime=0) as gz,io.TextIOWrapper(gz,encoding='utf8',newline='\n') as manifest:
 for label,name,p,st in entries():
  fp=fingerprint(st);key=fp[:2]
  if key in inodes:
   old,digest=inodes[key];assert old==fp
  else:
   data=p.read_bytes();digest=hashlib.sha256(data).hexdigest()
   if digest in objects:assert data==objects[digest].read_bytes()
   else:objects[digest]=p
   inodes[key]=(fp,digest)
  manifest.write(json.dumps({'path':name,'bytes':st.st_size,'mode':stat.S_IMODE(st.st_mode),'sha256':digest},sort_keys=True,separators=(',',':'))+'\n')
  total+=1;counts[label]=counts.get(label,0)+1
  if total%100000==0:print('All logical paths indexed:',total,'unique content:',len(objects),flush=True)


def add(out,name,p,mode):
 t=tarfile.TarInfo(name);t.size=p.stat().st_size;t.mode=mode;t.uid=t.gid=t.mtime=0;t.uname=t.gname=''
 with p.open('rb') as f:out.addfile(t,f)


with archive.open('xb') as raw,gzip.GzipFile(filename='',mode='wb',fileobj=raw,compresslevel=1,mtime=0) as gz,tarfile.open(fileobj=gz,mode='w|',format=tarfile.PAX_FORMAT) as out:
 for digest,p in sorted(objects.items()):add(out,'objects/'+digest,p,0o444)
 add(out,'INDEX.jsonl.gz',index,0o444)
for_pass=0
with tarfile.open(archive,'r|gz') as check:
 for digest,p in sorted(objects.items()):
  m=check.next();assert m is not None and m.name=='objects/'+digest and m.isreg()
  data=check.extractfile(m).read();assert data==p.read_bytes() and hashlib.sha256(data).hexdigest()==digest
  for_pass+=1
 m=check.next();assert m is not None and m.name=='INDEX.jsonl.gz' and check.extractfile(m).read()==index.read_bytes();assert check.next() is None
checked=0
with gzip.open(index,'rt',encoding='utf8') as manifest:
 for label,name,p,st in entries():
  row=json.loads(next(manifest));fp=fingerprint(st);old,digest=inodes[fp[:2]]
  assert fp==old and row=={'path':name,'bytes':st.st_size,'mode':stat.S_IMODE(st.st_mode),'sha256':digest}
  checked+=1
 assert next(manifest,None) is None
assert checked==total and for_pass==len(objects)
with (s/'ARCHIVES.json').open('x') as f:
 json.dump({'schema':'complete-content-custody-archive/v2','archive':{'path':archive.name,'bytes':archive.stat().st_size,'sha256':hashlib.sha256(archive.read_bytes()).hexdigest()},
  'format':'standard gzip/tar; objects/<sha256> plus compressed INDEX.jsonl.gz mapping every original path, size and mode',
  'logical_files':total,'unique_content_objects':len(objects),'groups':counts,
  'all_distinct_source_inodes_read_and_literal_duplicates_compared':True,
  'each_archive_content_object_literal_bytes_read_back':True,'every_logical_path_mode_size_content_identity_checked':True,
  'all_original_trees_and_failed_contexts_retained_locally':True,
  'superseded_partial_tar':'PACKAGING_V1.json; retained separately, never called verified',
  'mathematical_checks_or_data_or_gate_changes':False,'comparative_timing_observations':0,'original15x_achieved':False},f,indent=2);f.write('\n')
print('Complete lossless custody verified:',total,'logical files;',len(objects),'content objects;',archive.stat().st_size,'archive bytes.',flush=True)
