"""Copy decimal records/point encoding to GP literals; no mathematical arithmetic."""
from pathlib import Path
import json,sys,re
native,out=map(Path,sys.argv[1:]);assert not out.exists()
def dec(x):
 s=str(x);assert re.fullmatch('[0-9]+',s);return s
def point(p):
 if p is None:return '[0]'
 assert len(p)==2
 return '['+','.join(map(dec,p))+']'
rows=[]
for line in native.read_text().splitlines():
 v=json.loads(line)
 rows.append('['+','.join([dec(v['model']),dec(v['point']),dec(v['scalar']),point(v['output']),point(v['low64_output']),point(v['low128_output']),dec(v['group_ops']['scalar_mults'])])+']')
out.write_text('projector_rows=['+','.join(rows)+'];\n')
