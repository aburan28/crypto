"""Freeze actual linked workers and complete source/input custody before calls."""
from pathlib import Path
import hashlib
import json
import shutil

s=Path(__file__).resolve().parent
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        while b:=f.read(1048576):h.update(b)
    return h.hexdigest()
assert (s/'raw/audit-build.exit').read_text().strip()=='0'
for lane in ['original','pairgraph','heap','lazy']:assert (s/f'raw/v2-compile-{lane}.exit').read_text().strip()=='0'
root=json.loads((s/'ARCHIVE_INPUTS.json').read_text());links=json.loads((s/'GNU_COMMANDS_V2.json').read_text())
for catalog in [root['files'],links['files']]:
    for path,entry in catalog.items():assert sha(Path(path))==entry['sha256'] and Path(path).stat().st_size==entry['bytes']
old=Path('research/relation_heap_production_20261209')
old_workers={line.split('  ',1)[1]:line.split('  ',1)[0]for line in (old/'PRECALL_WORKERS.sha256').read_text().splitlines()}
sources={name:Path('/workspace/relation-lazy-gnu-build-20261209')/name for name in ['original','pairgraph','heap','lazy']}
for name in ['baseline-audit','pairgraph-audit','heap-audit']:
    source=Path('/workspace/relation-heap-workers-20261209')/name;assert sha(source)==old_workers[str(source)];sources[name]=source
sources['lazy-audit']=Path('/workspace/relation-lazy-production-checker-build-20261209/release/lazy-independent-audit')
workers=Path('/workspace/relation-lazy-workers-20261209');workers.mkdir(exist_ok=False);entries={}
for name,source in sources.items():
    target=workers/name;shutil.copy2(source,target);target.chmod(0o555);assert sha(source)==sha(target)
    entries[str(target)]={'sha256':sha(target),'bytes':target.stat().st_size,'source':str(source),'frozen':True}
(s/'PRECALL_WORKERS.sha256').write_text(''.join(e['sha256']+'  '+p+'\n'for p,e in entries.items()))
(s/'PRECALL_INPUTS.sha256').write_bytes((old/'PRECALL_INPUTS.sha256').read_bytes())
paths={Path(line.split('  ',1)[1])for line in (s/'NATIVE_COMPILE_SOURCE_V2.sha256').read_text().splitlines()}
paths|={p for p in s.rglob('*')if p.is_file() and 'raw'not in p.parts and '__pycache__'not in p.parts and p.name not in ['PRECALL_SOURCE.sha256','PRECALL.json']}
(s/'PRECALL_SOURCE.sha256').write_text(''.join(sha(p)+'  '+str(p)+'\n'for p in sorted(paths)))
(s/'PRECALL.json').write_text(json.dumps({'schema':'production-lazy-native-precall/v1','source_checkpoint':'de2965bbe8a6cd934d8998815400f23bafc66565','qualified_baseline':'496897f9464939dc9e6b5d882a8921044bc8d452','workers':entries,'source_paths':len(paths),'cpu':0,'numerical_threads':1,'AS_bytes':2147483648,'file_bytes':134217728,'per_call_seconds':1200,'original_cases':36,'pairgraph_pairs':108,'old_heap_pairs':216,'new_lazy_triples':216,'old_native_mutations':2952,'new_lazy_mutations':1836,'old_unsupported_checks':14,'new_unsupported_checks':12,'old_auditors_byte_exact':True,'new_lazy_auditor':'frozen independent Tree arithmetic, full expected216triple roster/coverage/bindings, all5old semantic canaries retained','root_all256fresh_ELF_and_metadata_reverified':True,'ordinary_Cargo_archive_exit':101,'native_runtime_outcome':'uncomputed before calls','comparative_clocks':False,'original15x_achieved':False},indent=2)+'\n')
print('Eight immutable images and complete source/input rosters frozen before native runtime')
