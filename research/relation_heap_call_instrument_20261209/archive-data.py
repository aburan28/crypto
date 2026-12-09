"""Stream complete custody archives; numerical experiments remain entirely Rust."""
from pathlib import Path
import hashlib
import json
import lzma
import os
import stat
import tarfile

s=Path(__file__).resolve().parent
archive=s/'evidence-data.tar.xz'
index=Path('/workspace/scratch/heap-call-data-index.jsonl.xz')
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
assert all(p.is_dir() for _,p in groups)
roots=dict(groups)


def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        while b:=f.read(1048576):h.update(b)
    return h.hexdigest()


def paths(root):
    for directory,dirs,files in os.walk(root):
        dirs.sort()
        for name in sorted(files):
            p=Path(directory)/name
            assert stat.S_ISREG(p.lstat().st_mode) and not p.is_symlink()
            yield p


count=0
counts={}
with tarfile.open(archive,'w:xz',format=tarfile.PAX_FORMAT,dereference=False) as out, lzma.open(index,'wt',encoding='utf8') as manifest:
    for label,root in groups:
        counts[label]=0
        for p in paths(root):
            name=label+'/'+p.relative_to(root).as_posix()
            assert '..' not in Path(name).parts and not name.startswith('/')
            t=out.gettarinfo(str(p),arcname=name)
            t.uid=t.gid=t.mtime=0;t.uname=t.gname=''
            if t.isreg():
                with p.open('rb') as f:out.addfile(t,f)
            else:
                assert t.islnk();out.addfile(t)
            row={'path':name,'source':str(p),'bytes':p.stat().st_size,'archive_size':t.size,
                 'mode':t.mode,'type':t.type.decode(),'link':t.linkname,'sha256':digest(p)}
            manifest.write(json.dumps(row,sort_keys=True,separators=(',',':'))+'\n')
            count+=1;counts[label]+=1
            if count%50000==0:print('Archived complete file entries:',count,flush=True)
# Append the compressed, streamed index without a recursive self-hash.
# Tar xz append is unsupported, so append its tar records before the final close
# via a second bounded temporary uncompressed stream is unnecessary: the index
# is published separately as the exact compressed custody sidecar.
# Verify all archive members against that sidecar, including hard-link content.
anchors={}
checked=0
with tarfile.open(archive,'r|xz') as check,lzma.open(index,'rt',encoding='utf8') as manifest:
    for line in manifest:
        row=json.loads(line);m=check.next();assert m is not None
        assert m.name==row['path'] and m.mode==row['mode'] and m.size==row['archive_size']
        p=Path(row['source'])
        if m.isreg():
            data=check.extractfile(m).read()
            assert data==p.read_bytes() and hashlib.sha256(data).hexdigest()==row['sha256']
            if p.stat().st_nlink>1:anchors[m.name]=p
        else:
            assert m.islnk() and m.linkname==row['link'] and m.linkname in anchors
            assert p.read_bytes()==anchors[m.linkname].read_bytes() and digest(p)==row['sha256']
        checked+=1
        if checked%50000==0:print('Literal bytes/modes verified:',checked,flush=True)
    assert check.next() is None
assert checked==count
index_target=s/'evidence-index.jsonl.xz'
assert not index_target.exists()
index_target.write_bytes(index.read_bytes())
with (s/'ARCHIVES.json').open('x') as f:
    json.dump({'schema':'heap-full-call-complete-custody-archive/v1','archive':{'path':archive.name,'sha256':digest(archive),'bytes':archive.stat().st_size},
               'compressed_streamed_index':{'path':index_target.name,'sha256':digest(index_target),'bytes':index_target.stat().st_size},
               'complete_logical_files':count,'groups':counts,'every_member_literal_bytes_and_mode_verified':True,
               'hardlinks':'Lossless archive references; source bytes compared to previously verified anchor bytes. No experiment data omitted.',
               'all_original_raw_and_failure_trees_preserved':True,'source_and_data_not_mutated':True,
               'comparative_timing_observations':0,'original15x_achieved':False},f,indent=2)
    f.write('\n')
print('Complete custody archive verified:',count,'files,',archive.stat().st_size,'archive bytes.',flush=True)
