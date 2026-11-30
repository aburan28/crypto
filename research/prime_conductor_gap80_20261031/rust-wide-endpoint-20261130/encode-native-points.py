"""Administrative literal radix conversion for the strict production point decoder."""
from pathlib import Path
import json,re,sys
source,out=map(Path,sys.argv[1:]);assert not out.exists()
v=json.loads(source.read_text())
assert v['schema']=='conductor.wide-projector-fixture/v1'
for model in v['models']:
 points=[]
 for p in model['points']:
  if p is None:points.append(None);continue
  assert len(p)==2
  assert all(isinstance(x,str) and re.fullmatch('[0-9]+',x) for x in p)
  points.append([hex(int(x,10)) for x in p])
 model['points']=points
out.write_text(json.dumps(v,indent=2)+'\n')
