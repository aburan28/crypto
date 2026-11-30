"""Administrative literal/radix encoding only. All curve arithmetic is in GP/Rust."""
from pathlib import Path
import json,sys
field,out=map(Path,sys.argv[1:])
old=Path('/workspace/recovery-tools/compact-endpoint-runs/endpoint-resume-v6-f/inputs')
old_points=Path('/workspace/recovery-tools/compact-point-runs/qualify-v2-b/fixtures/fixture.json')
c=json.loads((out/'coordinates.json').read_text())
params=json.loads((field/'source/native-input.json').read_text());params['points']=[]
original=json.loads((old/'cases.json').read_text())
# Radix changes encode the same integer; no field/group operations or statistics.
def hexpoint(point):
 assert len(point)==2 and all(isinstance(x,str) and x.isdecimal() for x in point)
 return [format(int(x),'#x') for x in point]
def compact(point):
 assert len(point)==4 and all(isinstance(x,str) and x.isdecimal() for x in point)
 return {'kind':'finite','coordinates':point}
source= params['source_object_uid'];cover=params['cover_object_uid']
models=[{'tag':'source_E','a':params['source'][0],'b':params['source'][1],'generator':c['source_generator'],'object_uid':source,'arithmetic_object_uid':source},
 {'tag':'compact_C_via_Pi','a':params['source'][0],'b':params['source'][1],'generator':c['projected_generator'],'compact_generator':compact(c['compact_generator']),'object_uid':cover,'arithmetic_object_uid':source,'representation':'C coordinates; arithmetic transported by explicit Pi to E'},
 {'tag':'E_projected_generator_control','a':params['source'][0],'b':params['source'][1],'generator':c['projected_generator'],'object_uid':source,'arithmetic_object_uid':source}]
points=[[hexpoint(x) for x in c['source_targets']],[compact(x) for x in c['compact_targets']],[hexpoint(x) for x in c['projected_targets']]]
assert all(len(x)==32 for x in points)
data={'schema':original['schema'],'parameters':params,'p':params['p'],'N':params['source_group_order'],'r':original['r'],'ell':params['ell'],'models':models,'points':points}
assert params['subgroup_order']==str(original['r']) and params['ell']==original['ell']
for key in ['scalar_values','scalar_batch_repetitions','warmup_rounds','measured_rounds','solver_seed','IC_factor_base_size','IC_trial_cap']:data[key]=original[key]
fixture=json.loads(old_points.read_text())
assert len(fixture['cases'])==65
fixture['cases'][64]={'parameters':params,'points':[{'kind':'origin'}]+points[1]}
for name,value in [('cases.json',data),('fixture.json',fixture)]:
 with (out/name).open('x') as f:json.dump(value,f,indent=2);f.write('\n')
for name in ('answers.json','answers.gpvec'):
 with (out/name).open('xb') as f:f.write((old/name).read_bytes())
print('COPIED literal matched metadata/answers; GP coordinates radix-encoded; only native case65 replaced')
