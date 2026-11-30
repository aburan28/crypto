"""Copy previously saved coordinate-only class/point values into new API controls."""
from pathlib import Path
import hashlib,json,re,sys
out=Path(sys.argv[1]);assert not out.exists();out.mkdir()
base=Path('/workspace/recovery-tools/miller-cover-runs')
files=[base/f'replay-a/result-line{i}.json' for i in range(1,5)]+[base/f'control19-a/native/result-case{i}.json' for i in range(1,61)]+[base/'compact80-a/native-result.json']
def dec(x):
 s=str(x);assert re.fullmatch('[0-9]+',s);return s
def vec(xs):return '['+','.join(map(dec,xs))+']'
fields=['source_object_uid','cover_object_uid','p','ell','d','source','auxiliary','kernel','subgroup_order','source_group_order','external_parameter_certificate']
cases=[];expected=[]
for path in files:
 v=json.loads(path.read_text())
 assert v['schema']=='conductor.miller-cover-prototype-output/v1'
 assert v['certified_End_conductor_target'] is None and v['original80bit_goal_complete'] is False
 parameters={k:v[k] for k in fields}
 parameters.update(schema='conductor.miller-coordinate-input/v1',points=[])
 points=[{'kind':'origin'}]+[{'kind':'finite','coordinates':row['cover_x_c_a_b']} for row in v['images']]
 cases.append({'parameters':parameters,'points':points})
 program=[]
 for step in v['miller_program']:
  line=step['line'];square='1' if step['square_before'] else '0'
  if line['kind']=='Vertical':program.append('['+square+',0,0,0,'+dec(line['x'])+']')
  else:
   assert line['kind']=='Ratio'
   program.append('['+square+',1,'+','.join(dec(line[k]) for k in ['lambda','beta','denominator_x'])+']')
 cpoints='[[0],'+','.join(vec(row['cover_x_c_a_b']) for row in v['images'])+']'
 projections='[[0],'+','.join(vec(row['dual_projection']) for row in v['images'])+']'
 expected.append('['+','.join([dec(v['p']),dec(v['ell']),dec(v['d']),vec(v['source']),vec(v['auxiliary']),vec(v['kernel']),dec(v['subgroup_order']),dec(v['source_group_order']),'['+','.join(program)+']',cpoints,projections])+']')
(out/'fixture.json').write_text(json.dumps({'schema':'conductor.compact-point-fixture/v1','cases':cases},indent=2)+'\n')
(out/'expected.gpvec').write_text('compact_cases=['+','.join(expected)+'];\n')
(out/'inputs.sha256').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)+'\n' for p in files))
