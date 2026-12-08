"""Copy native JSON decimals/flags into GP literals; no mathematical calculations."""
import json,re,sys
from pathlib import Path
p,out=map(Path,sys.argv[1:]);assert not out.exists();v=json.loads(p.read_text())
assert v['schema']=='conductor.miller-cover-prototype-output/v1'
assert v['certified_End_conductor_target'] is None and v['target_Weierstrass_coefficients'] is None
assert v['independently_verified'] is False and v['ECDLP_measured'] is False and v['original80bit_goal_complete'] is False
assert len(v['images'])==32
def dec(s):
 assert isinstance(s,str) and re.fullmatch('[0-9]+',s)
 return s
def vec(a):return '['+','.join(map(dec,a))+']'
steps=[]
for step in v['miller_program']:
 line=step['line'];sq='1' if step['square_before'] else '0'
 if line['kind']=='Vertical':steps.append('['+sq+',0,0,0,'+dec(line['x'])+']')
 else:
  assert line['kind']=='Ratio'
  steps.append('['+sq+',1,'+','.join(dec(line[k]) for k in ['lambda','beta','denominator_x'])+']')
rows=[]
for row in v['images']:rows.append(vec(row['source_point']+row['cover_x_c_a_b']+row['miller_value_real_imag']+[row['prescribed_norm']]))
out.write_text('native_program=['+','.join(steps)+'];\nnative_rows=['+','.join(rows)+'];\nnative_exponents='+vec([v['norm_root_exponents']['e'],v['norm_root_exponents']['k']])+';\n')
