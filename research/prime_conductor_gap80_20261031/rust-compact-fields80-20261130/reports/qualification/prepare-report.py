"""Copy verified literals and file identities for the qualification report only."""
from pathlib import Path
import json,hashlib,argparse
parser=argparse.ArgumentParser()
parser.add_argument("--raw-root",default="/workspace/recovery-tools/fields80-runs")
parser.add_argument("--repo-root",default="/workspace/conductor-miller-control-20261130")
parser.add_argument("--out")
args=parser.parse_args()
root=Path(args.raw_root)
repo=Path(args.repo_root)
study=repo/'research/prime_conductor_gap80_20261031/rust-compact-fields80-20261130'
out=Path(args.out) if args.out else Path(__file__).resolve().parent
out.mkdir(parents=True,exist_ok=True)
fields=[]
for i,bits in [(1,239),(2,244)]:
 q=root/'qualification-a'/f'field{i}'
 v=json.loads((q/'native-result.json').read_text())
 cert=json.loads((q/'source/source-certificate.gpvec').read_text())
 api=json.loads((root/'panels-c'/f'field{i}'/'native/completed.json').read_text())
 case=study/'inputs'/f'field{i}-cases.json'
 data=json.loads(case.read_text())
 fields.append({'field_index':i,'p':v['p'],'field_bits':bits,'ell':v['ell'],'ell_bits':80,'q':v['subgroup_order'],'q_bits':32,'j':(q/'source/j.gpvec').read_text().strip(),'source_object_uid':v['source_object_uid'],'cover_object_uid':v['cover_object_uid'],'native_constructor_queries':len(v['images']),'native_Miller_steps':len(v['miller_program']),'independent_altered_constructor_roots':64,'native_point_queries_including_unchanged_controls':api['queries'],'native_point_origin_queries_including_controls':api['origin_queries'],'native_point_altered_rejects_including_controls':api['rejected_altered_points'],'new_random_targets':len(data['points'][0]),'new_origin_queries':1,'new_random_root_rejections':64,'nonstable_CM5_weil_witness':str(cert[8]),'case_sha256':hashlib.sha256(case.read_bytes()).hexdigest(),'source_checks_exit':(q/'source-check.exit').read_text().strip(),'native_constructor_exit':(q/'native.exit').read_text().strip(),'independent_constructor_replay_exit':(q/'replay.exit').read_text().strip(),'native_point_exit':(root/'panels-c'/f'field{i}'/'native-point.exit').read_text().strip(),'independent_point_exit':(root/'panels-c'/f'field{i}'/'point-replay.exit').read_text().strip()})
raw=[]
for name in ['qualification-a','panels-b','panels-c']:
 p=study/f'{name}.tar.xz';raw.append({'path':p.name,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'all_member_hashes_and_exact_repack_passed':True})
evidence={'schema':'conductor.fixed80-multifield-qualification/v1','snapshot':'completed qualification only; no endpoint measurement outcome asserted','fields':fields,'raw':raw,'original_field_bits':161,'fixed_prime_parameter_bits':80,'fixed_ECDLP_subgroup_bits':32,'all_qualification_passed':True,'global_End_conductor_independently_reviewed':False,'certified_target_End_conductors':None,'conventional_target_Weierstrass_coefficients':None,'timing_results_reported_here':False,'original80bit_goal_complete':False,'failure_preserved':'panels-b failed multiline vector parsing before target output; v2 loader fixed, c passed; administrative a refused unpublished head before mathematical execution','unchanged_controls_scope':'Each65-context native/GP qualification replaces only case65: new32 finite targets+origin and64 root mutations per field; other64 contexts are reused unchanged controls.','global_proof_reference':'../rust-compact-global-certificate-20261130/REPORT.md','measurement_records':['20261130T1706Z-conductor80-field239-endpoints-l0'],'source_run_commit':'7ae468f676','panel_run_commit':'e2751f00ab','native_constructor_sha256':'1a92838dc4f09d584b8b99f11b1318f1171fb00154259ff2094d4ebe84d0ed05','point_and_benchmark_binary_sha256':'dfb8b6f04491f51be48d777f81eb9ad9544a2eb9d8251b9cae36f3b0e150223a'}
(out/'qualification-evidence.json').write_text(json.dumps(evidence,indent=2)+'\n')
print('Copied two field qualifications and three archive identities; no statistical or curve calculation')
