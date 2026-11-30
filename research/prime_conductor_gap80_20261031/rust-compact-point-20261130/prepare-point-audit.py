"""Literal decimal/identity copying; GP performs every mathematical comparison."""
from pathlib import Path
import json,re,sys
raw,out=map(Path,sys.argv[1:]);assert not out.exists()
def dec(v):
 s=str(v);assert re.fullmatch('[0-9]+',s);return s
def vec(v):
 if v is None:return '[0]'
 return '['+','.join(map(dec,v))+']'
def cpoint(v):
 if v['kind']=='origin':return '[0]'
 assert v['kind']=='finite'
 return vec(v['coordinates'])
rows=[]
for line in (raw/'records.jsonl').read_text().splitlines():
 v=json.loads(line);rows.append('['+','.join([dec(v['case']),dec(v['point']),vec(v['projection']),cpoint(v['lifted']),cpoint(v['reference_lifted'])])+']')
neg=[]
for line in (raw/'negative-records.jsonl').read_text().splitlines():
 v=json.loads(line);assert v['error'];neg.append('['+','.join([dec(v['case']),dec(v['point']),dec(v['component']),cpoint(v['input'])])+']')
out.write_text('compact_rows=['+','.join(rows)+'];\ncompact_negatives=['+','.join(neg)+'];\n')
