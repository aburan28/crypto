"""Restore an unchanged retained PNG payload; no image editing or execution."""
from pathlib import Path, PurePosixPath
import base64,hashlib,json,sys
index=Path(sys.argv[1]);dest=Path(sys.argv[2]);j=json.loads(index.read_text());blocks=[]
for r in j['parts']:
    p=PurePosixPath(r['path']);assert not p.is_absolute() and '..' not in p.parts
    b=(index.parent/str(p)).read_bytes();assert len(b)==r['bytes'] and hashlib.sha256(b).hexdigest()==r['sha256']
    blocks.append(base64.b85decode(b.strip()))
raw=b''.join(blocks);assert len(raw)==j['original_bytes'] and hashlib.sha256(raw).hexdigest()==j['sha256']
with dest.open('xb')as f:f.write(raw)
dest.chmod(j['mode'])
print('exact retained render bytes/mode restored; no image executed')
