"""Administrative copies of prior saved native values into GP; no curve arithmetic."""
from pathlib import Path
import sys,json,re,hashlib
out=Path(sys.argv[1]);assert not out.exists();base=Path('/workspace/recovery-tools/miller-cover-runs')
files=[base/f'replay-a/result-line{i}.json' for i in range(1,5)]+[base/f'control19-a/native/result-case{i}.json' for i in range(1,61)]+[base/'compact80-a/native-result.json']
def dec(s):
 assert isinstance(s,str) and re.fullmatch('[0-9]+',s)
 return s
def vec(v):return '['+','.join(map(dec,v))+']'
cases=[]
for path in files:
 v=json.loads(path.read_text());assert v['schema']=='conductor.miller-cover-prototype-output/v1'
 assert v['certified_End_conductor_target'] is None and v['original80bit_goal_complete'] is False
 steps=[]
 for step in v['miller_program']:
  line=step['line'];sq='1' if step['square_before'] else '0'
  if line['kind']=='Vertical':steps.append('['+sq+',0,0,0,'+dec(line['x'])+']')
  else:
   assert line['kind']=='Ratio';steps.append('['+sq+',1,'+','.join(dec(line[k]) for k in ['lambda','beta','denominator_x'])+']')
 rows=[vec(row['cover_x_c_a_b']) for row in v['images']]
 cases.append('['+','.join([dec(v['p']),dec(v['ell']),dec(v['d']),vec(v['auxiliary']),vec(v['kernel']),'['+','.join(steps)+']','['+','.join(rows)+']'])+']')
out.write_text('origin_cases=['+','.join(cases)+'];\n')
Path(str(out)+'.inputs.sha256').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)+'\n' for p in files))
