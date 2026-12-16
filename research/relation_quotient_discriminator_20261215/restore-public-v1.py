"""Metadata-only public archive readback/restore; never executes an image."""
from pathlib import Path, PurePosixPath
import base64
import hashlib
import json
import lzma
import os
import shutil
import stat
import sys
import tarfile

if len(sys.argv)!=3:
    raise SystemExit('usage: restore-public-v1.py PAYLOAD_INDEX FRESH_DESTINATION')
index=Path(sys.argv[1]).resolve();dest=Path(sys.argv[2]).resolve()
dest.mkdir(exist_ok=False)
data=json.loads(index.read_text())
archive=dest/'runtime.tar.xz'
digest=hashlib.sha256();size=0
with archive.open('xb')as out:
    for row in data['parts']:
        rel=PurePosixPath(row['path'])
        assert not rel.is_absolute() and '..' not in rel.parts
        encoded=(index.parent/str(rel)).read_bytes()
        assert len(encoded)==row['bytes'] and hashlib.sha256(encoded).hexdigest()==row['sha256']
        block=base64.b85decode(encoded.strip())
        digest.update(block);size+=len(block);out.write(block)
assert digest.hexdigest()==data['archive_sha256'] and size==data['archive_bytes']
objects=dest/'objects';objects.mkdir()
manifest=None;seen=set()
with lzma.open(archive,'rb')as packed:
    with tarfile.open(fileobj=packed,mode='r|')as tar:
        for member in tar:
            assert member.isfile()
            source=tar.extractfile(member)
            if member.name=='MANIFEST.json':
                assert manifest is None
                manifest=json.load(source)
                continue
            h=member.name.removeprefix('objects/')
            assert member.name=='objects/'+h and len(h)==64 and all(c in '0123456789abcdef'for c in h) and h not in seen
            actual=hashlib.sha256();n=0
            with (objects/h).open('xb')as out:
                for block in iter(lambda:source.read(1048576),b''):
                    actual.update(block);n+=len(block);out.write(block)
            assert actual.hexdigest()==h and n==member.size
            seen.add(h)
assert manifest is not None
expected={r['sha256']for r in manifest['records']};assert seen==expected
prefixes={'/workspace/crypto-quotient-basis-discriminator/':'source', '/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2/':'native-context', '/workspace/relation-p53-native-lazy-20261209/':'historical-reference'}
paths=set()
for row in manifest['records']:
    original=row['absolute_path'];match=[(prefix,name)for prefix,name in prefixes.items()if original.startswith(prefix)]
    assert len(match)==1,original
    prefix,name=match[0];relative=PurePosixPath(original[len(prefix):])
    assert not relative.is_absolute() and '..' not in relative.parts
    path=dest/name/str(relative)
    assert path not in paths;paths.add(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    with (objects/row['sha256']).open('rb')as source,path.open('xb')as out:shutil.copyfileobj(source,out)
    path.chmod(row['mode'])
    assert path.stat().st_size==row['bytes'] and stat.S_IMODE(path.stat().st_mode)==row['mode']
    h=hashlib.sha256()
    with path.open('rb')as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    assert h.hexdigest()==row['sha256']
receipt={'schema':'actual-public-complete-runtime-restore/v1','archive_sha256':digest.hexdigest(),
         'archive_bytes':size,'unique_literal_objects':len(seen),'logical_files':len(paths),
         'all_bytes_modes_reconstructed_exact':True,'old_paths_modified':False,
         'images_executed':0,'no_comparison_clocks':True,'original15x_achieved':False}
(dest/'RESULT.json').open('x').write(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
