"""Copy only immutable dependency artifacts; never reuse root/checker outputs."""
from pathlib import Path
import hashlib
import json
import re
import shutil

s = Path(__file__).resolve().parent
old = Path('/workspace/relation-p53-root-build-20261209')
new = Path('/workspace/relation-native-frontier-check-build-20261209')
assert not new.exists()
def excluded(directory, names):
    result=[]
    for name in names:
        if name in {'baseline-audit','baseline-audit.d','pairgraph-audit','pairgraph-audit.d'}:
            result.append(name)
            continue
        if Path(directory).name=='build' and name in ['crypto','relation-replay-checker','certified-relations']:
            result.append(name)
        elif Path(directory).name=='.fingerprint' and re.fullmatch(r'(crypto|relation-replay-checker|certified-relations)-[0-9a-f]+', name):
            result.append(name)
        elif name.startswith(('libcrypto_lib-', 'crypto_lib-', 'librelation_replay_checker-', 'relation_replay_checker-', 'libcertified_relations-', 'certified_relations-')):
            result.append(name)
    return result
shutil.copytree(old,new,ignore=excluded,copy_function=shutil.copy2)
count=0;size=0
for p in new.rglob('*'):
    if not p.is_file():continue
    source=old/p.relative_to(new)
    assert (source.stat().st_dev,source.stat().st_ino)!=(p.stat().st_dev,p.stat().st_ino)
    assert p.stat().st_size==source.stat().st_size
    assert hashlib.sha256(p.read_bytes()).digest()==hashlib.sha256(source.read_bytes()).digest()
    count+=1;size+=p.stat().st_size
assert not (new/'release/build/crypto').exists()
assert not (new/'release/build/relation-replay-checker').exists()
assert not (new/'release/build/certified-relations').exists()
(s/'CACHE_COPY.json').write_text(json.dumps({'schema':'literal-dependency-only-cache-copy/v1','source':str(old),'destination':str(new),'files':count,'bytes':size,'every_file_literal_hash_size_equal_and_inode_distinct':True,'all_root_checker_producer_outputs_and_fingerprints_excluded':True,'original_target_writes':False,'fresh_root_codegen_required':True},indent=2)+'\n')
print('Dependency-only cache copied:',count,'files,',size,'bytes; every byte/inode checked')
