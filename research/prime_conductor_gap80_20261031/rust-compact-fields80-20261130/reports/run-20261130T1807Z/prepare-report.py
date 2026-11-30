"""Copy verified native observations and format their literals; no research arithmetic."""
from pathlib import Path
import argparse, hashlib, json, shutil

parser = argparse.ArgumentParser()
parser.add_argument('--raw-root', required=True)
parser.add_argument('--repo-root', required=True)
parser.add_argument('--out', required=True)
a = parser.parse_args()
raw, repo, out = Path(a.raw_root), Path(a.repo_root), Path(a.out)
out.mkdir(exist_ok=True, parents=True)
run = raw/'endpoint-field1-resume-b'
analysis = raw/'analysis-field1-a/data/analysis.json'
v = json.loads(analysis.read_text())
assert v['scope'] == 'completed frozen panel; descriptive L0 diagnostics only'
assert v['raw_rows'] == 6762 and not v['wall_clock_admitted']
assert hashlib.sha256((run/'native/records.jsonl').read_bytes()).hexdigest() == v['raw_sha256']
for name in ['native', 'endpoint-check', 'compact-check']:
    assert (run/f'{name}.exit').read_text().strip() == '0'
    assert not (run/f'{name}.stderr').read_bytes()
assert (run/'exit').read_text().strip() == '0'
study = repo/'research/prime_conductor_gap80_20261031/rust-compact-fields80-20261130'
archives = []
for name in ['endpoint-field1-a', 'endpoint-field1-resume-b', 'analysis-field1-a']:
    p = study/f'{name}.tar.xz'
    archives.append({'path':p.name, 'bytes':p.stat().st_size,
                     'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
e = {'schema':'conductor.fixed80-multifield-completed-endpoint/v1',
     'record':'20261130T1807Z-conductor80-field239-endpoints-resume-b-l0',
     'field_index':1, 'prime_field_bits':239, 'isogeny_parameter_bits':80,
     'ECDLP_subgroup_bits':32, 'execution_complete':True,
     'analysis_sha256':hashlib.sha256(analysis.read_bytes()).hexdigest(),
     'resume_prefix':json.loads((run/'native/retained-prefix.json').read_text()),
     'native_start_utc':(run/'native.start-utc.txt').read_text().strip(),
     'native_end_utc':(run/'native.end-utc.txt').read_text().strip(),
     'endpoint_replay':(run/'endpoint-check.stdout').read_text().strip(),
     'compact_replay':(run/'compact-check.stdout').read_text().strip(),
     'raw_rows':v['raw_rows'],
     'recoveries_including_warmup_AA':v['recovered_all_including_warmup_AA'],
     'scalar_calls_including_warmup':v['scalar_calls_including_warmup'],
     'compact_scalar_lifts_including_warmup':v['compact_scalar_lifts_including_warmup'],
     'paired_solver_core_comparisons':v['independent_paired_solver_core_comparisons'],
     'paired_scalar_core_comparisons':v['independent_paired_scalar_core_comparisons'],
     'raw_archives':archives, 'clock_admission':'L0 unadmitted',
     'global_End_conductor_independently_reviewed':False,
     'conventional_target_Weierstrass_coefficients':None,
     'original80bit_goal_complete':False}
(out/'endpoint-evidence.json').write_text(json.dumps(e,indent=2)+'\n')
shutil.copyfile(analysis,out/'analysis.json')
arms = ['E', r'C via $\Pi$', 'E control']
names = {'rho.negation':'rho','bsgs.prime_mont4_v1':'BSGS',
         'ic.generic_signed_2sum_bigcofactor_v2':'bounded IC'}
lines = [r'\begin{tabular}{llrrr}\toprule',
         r'Arm&Method&Recovered/192&Cold median [Q1,Q3] ms&Core median ms\\\midrule']
for row in v['solvers']:
    c, core = row['cold_total_ms'], row['core_ms']
    lines.append(f"{arms[row['model']]}&{names[row['method']]}&{row['recovered']}/192&"
                 f"{c['median']:.3f} [{c['q25']:.3f},{c['q75']:.3f}]&{core['median']:.3f}"+r'\\')
lines.append(r'\bottomrule\end{tabular}')
(out/'solver-table.tex').write_text('\n'.join(lines)+'\n')
lines = [r'\begin{tabular}{rrrrrr}\toprule',
         r'Scalar&E batch&C batch&E control&C core sum&C lift sum\\\midrule']
for row in [x for x in v['scalars'] if x['model']==0]:
    k = row['scalar']
    rows = [next(x for x in v['scalars'] if x['model']==m and x['scalar']==k) for m in range(3)]
    cells = [str(k)] + [f"{x['whole_batch_ms']['median']:.3f}" for x in rows]
    cells += [f"{rows[1]['core_sum_per_batch_ms']['median']:.3f}",
              f"{rows[1]['lift_sum_per_batch_ms']['median']:.3f}"]
    lines.append('&'.join(cells)+r'\\')
lines.append(r'\bottomrule\end{tabular}')
(out/'scalar-table.tex').write_text('\n'.join(lines)+'\n')
print('Copied complete Rust statistics, independent receipts, restart provenance and archive identities')
