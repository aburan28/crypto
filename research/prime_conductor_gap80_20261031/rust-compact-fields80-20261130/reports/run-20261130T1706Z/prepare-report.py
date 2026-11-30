"""Administrative raw metadata copying; no curve arithmetic or statistics."""
from pathlib import Path
import json,hashlib,argparse
parser=argparse.ArgumentParser()
parser.add_argument("--raw-root",default="/workspace/recovery-tools/fields80-runs")
parser.add_argument("--repo-root",default="/workspace/conductor-miller-control-20261130")
parser.add_argument("--out")
args=parser.parse_args()
base=Path(args.out) if args.out else Path(__file__).resolve().parent
base.mkdir(parents=True,exist_ok=True)
repo=Path(args.repo_root)
root=Path(args.raw_root)/'endpoint-field1-a'
study=repo/'research/prime_conductor_gap80_20261031/rust-compact-fields80-20261130'
record=json.loads((repo/'benchmarks/records/20261130T1706Z-conductor80-field239-endpoints-l0.json').read_text())
b=(root/'native/records.jsonl').read_bytes();lines=b.splitlines();last=json.loads(lines[-1])
assert b.endswith(b'\n') and (root/'native.exit').read_text().strip()=='124'
assert not (root/'native/completed.json').exists()
archive=study/'endpoint-field1-a.tar.xz'
e={'schema':'conductor.fixed80-multifield-censored-segment/v1','record':record['id'],'field_index':1,'prime_field_bits':239,'isogeny_parameter_bits':80,'ECDLP_subgroup_bits':32,'status':'censored','native_exit':124,'wrapper_exit':1,'native_stderr':'timeout-triggered interrupted panic; retained verbatim','start_utc':(root/'native.start-utc.txt').read_text().strip(),'end_utc':(root/'native.end-utc.txt').read_text().strip(),'recorded_launcher_wall_s':record['commands'][-1]['wall_s'],'raw_complete_json_rows':len(lines),'raw_ends_in_newline':True,'last_row_tag':{k:last.get(k) for k in ['round','target','model','kind','method','warmup']},'requested_full_rows':6762,'requested_measured_rounds':6,'full_native_completed':False,'full_independent_replay_completed':False,'retained_prefix_independently_validated':False,'prefix_retained_rows':None,'cold_timing_distributions_reported':False,'clock_admission':'L0 unadmitted','case_sha256':hashlib.sha256((root/'inputs/cases.json').read_bytes()).hexdigest(),'raw_archive':{'path':archive.name,'bytes':archive.stat().st_size,'sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),'all_member_hashes_and_exact_repack_passed':True},'next_action':'Qualified whole-round restart on identical case bytes; retain only validated complete rounds, preserve partial round, rerun entire incomplete round. Full GP replay and Rust statistics after completion.','original80bit_goal_complete':False}
(base/'censor-evidence.json').write_text(json.dumps(e,indent=2)+'\n')
print('Copied actual native status/row tags/controller metadata and archive identity')
