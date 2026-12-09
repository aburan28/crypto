"""Verify or restore the complete lossless evidence pack using standard tools.
Examples: unpack-data.py ARCHIVE --verify-only
          unpack-data.py ARCHIVE NEW_DIR --only qualification
"""
from pathlib import Path,PurePosixPath
import argparse
import gzip
import hashlib
import io
import json
import os
import re
import tarfile

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('archive');p.add_argument('out',nargs='?');p.add_argument('--verify-only',action='store_true');p.add_argument('--only')
a=p.parse_args()
if not a.verify_only and not a.out:p.error('NEW_DIR required unless --verify-only')
objects={};compressed_index=None
with tarfile.open(a.archive,'r|gz') as archive:
 for m in archive:
  if not m.isreg():raise ValueError('nonregular archive entry')
  data=archive.extractfile(m).read()
  if m.name=='INDEX.jsonl.gz':
   if compressed_index is not None:raise ValueError('duplicate index')
   compressed_index=data
  elif m.name.startswith('objects/') and re.fullmatch('[0-9a-f]{64}',m.name[8:]):
   digest=m.name[8:]
   if digest in objects or hashlib.sha256(data).hexdigest()!=digest:raise ValueError('object hash/duplicate')
   objects[digest]=len(data)
  else:raise ValueError('unknown archive path')
if compressed_index is None:raise ValueError('missing index')
seen=set();selected=[];logical=0
with gzip.GzipFile(fileobj=io.BytesIO(compressed_index),mode='rb') as stream:
 for line in stream:
  row=json.loads(line);name=row['path'];path=PurePosixPath(name)
  if path.is_absolute() or '..' in path.parts or not path.parts or str(path)!=name or name in seen:raise ValueError('unsafe/duplicate logical path')
  if row['sha256'] not in objects or row['bytes']!=objects[row['sha256']]:raise ValueError('missing/wrong object')
  if not isinstance(row['mode'],int) or row['mode'] & ~0o777:raise ValueError('unsafe file mode')
  seen.add(name);logical+=1
  if not a.verify_only and (not a.only or name.startswith(a.only+'/')):selected.append(row)
if a.verify_only:
 print(json.dumps({'logical_files_verified':logical,'content_objects_verified':len(objects),'all_data_hashes_paths_modes_sizes_checked':True,'mathematics_reexecuted':False}));raise SystemExit(0)
out=Path(a.out)
if out.exists():raise FileExistsError(out)
out.mkdir(parents=True)
wanted={row['sha256'] for row in selected};cache={}
with tarfile.open(a.archive,'r|gz') as archive:
 for m in archive:
  if m.name.startswith('objects/') and m.name[8:] in wanted:
   data=archive.extractfile(m).read()
   if hashlib.sha256(data).hexdigest()!=m.name[8:]:raise ValueError('object changed between reads')
   cache[m.name[8:]]=data
if set(cache)!=wanted:raise ValueError('missing restoration data')
for row in selected:
 target=out.joinpath(*PurePosixPath(row['path']).parts);target.parent.mkdir(parents=True,exist_ok=True)
 with target.open('xb') as f:f.write(cache[row['sha256']])
 target.chmod(row['mode'])
print(json.dumps({'logical_files_verified':logical,'content_objects_verified':len(objects),'selected_files_restored':len(selected),'only_group':a.only,'mathematics_reexecuted':False}))
