"""Administrative binding/copying of completed native summaries; no statistics."""
from pathlib import Path
import argparse, hashlib, json, re

p = argparse.ArgumentParser()
p.add_argument('--repo-root', required=True)
p.add_argument('--run-root', required=True)
p.add_argument('--old-run', required=True)
p.add_argument('--out', required=True)
a = p.parse_args()
repo, runs, out = Path(a.repo_root), Path(a.run_root), Path(a.out)
out.mkdir(parents=True, exist_ok=True)
prefix = Path('research/prime_conductor_gap80_20261031')
study = prefix/'rust-compact-fields80-20261130'
specs = [
    (161, prefix/'rust-compact-endpoints-20261130/reports/run-20261130T1539Z/analysis.json',
     Path(a.old_run), '1539Z', 'validated prefix plus one resumed measured round'),
    (239, study/'reports/run-20261130T1807Z/analysis.json',
     runs/'endpoint-field1-resume-b', '1807Z', 'validated prefix plus three resumed measured rounds'),
    (244, study/'reports/run-20261130T1846Z/analysis.json',
     runs/'endpoint-field2-v2-a', '1846Z', 'one fresh full native process')]
fields = []
cohort = None
for bits, path, run, record, provenance in specs:
    raw = (repo/path).read_bytes()
    v = json.loads(raw)
    assert v['schema'] == 'conductor.compact-endpoint-analysis/v1'
    assert v['raw_rows'] == 6762 and not v['wall_clock_admitted']
    assert hashlib.sha256((run/'native/records.jsonl').read_bytes()).hexdigest() == v['raw_sha256']
    assert (run/'exit').read_text().strip() == '0'
    for name in ['endpoint-check', 'compact-check']:
        assert (run/f'{name}.exit').read_text().strip() == '0'
        assert not (run/f'{name}.stderr').read_bytes()
    ep = (run/'endpoint-check.stdout').read_text().strip()
    cp = (run/'compact-check.stdout').read_text().strip()
    assert ep.startswith('PASS independent endpoint replay:')
    assert cp.startswith('PASS independent compact endpoint replay:')
    scalars = [x['scalar'] for x in v['scalars'] if x['model']==0]
    if cohort is None: cohort = scalars
    assert scalars == cohort
    for row in v['solvers']: assert row['attempts'] == 192
    for row in v['scalars']: assert row['batches'] == 192 and row['calls_per_batch'] == 64
    fields.append({
        'field_bits':bits, 'record_suffix':record, 'process_provenance':provenance,
        'analysis_path':str(path), 'analysis_sha256':hashlib.sha256(raw).hexdigest(),
        'raw_sha256':v['raw_sha256'], 'raw_rows':v['raw_rows'],
        'recoveries_including_warmup_AA':v['recovered_all_including_warmup_AA'],
        'scalar_calls_including_warmup':v['scalar_calls_including_warmup'],
        'compact_scalar_lifts_including_warmup':v['compact_scalar_lifts_including_warmup'],
        'paired_solver_core_comparisons':v['independent_paired_solver_core_comparisons'],
        'paired_scalar_core_comparisons':v['independent_paired_scalar_core_comparisons'],
        'endpoint_replay':ep, 'compact_replay':cp,
        'endpoint_check_count':int(re.search(r'checks=(\d+)',ep).group(1)),
        'compact_check_count':int(re.search(r'replay:(\d+)',cp).group(1)),
        'solvers':[{k:x[k] for k in ['model','method','attempts','recovered','cold_total_ms','core_ms']}
                   for x in v['solvers']],
        'scalars':[{k:x[k] for k in ['model','scalar','batches','calls_per_batch','whole_batch_ms']}
                   for x in v['scalars']]})
e = {'schema':'conductor.fixed80-multifield-summary/v1', 'fields':fields,
     'fixed_isogeny_prime':'604462909808096348171963', 'fixed_isogeny_prime_bits':80,
     'fixed_ECDLP_subgroup_prime':'2489023279', 'fixed_ECDLP_subgroup_bits':32,
     'scalar_values':cohort, 'same_scalar_answer_cohort_across_fields':True,
     'comparison':'descriptive L0 only; no confidence interval, independence, scaling fit or causal conductor effect',
     'wall_clock_admitted':False, 'global_End_independently_reviewed':False,
     'conventional80_target_coefficients':None, 'original80bit_goal_complete':False}
(out/'summary.json').write_text(json.dumps(e,indent=2)+'\n')
names = {'rho.negation':'rho','bsgs.prime_mont4_v1':'BSGS',
         'ic.generic_signed_2sum_bigcofactor_v2':'bounded IC'}
lines = [r'\begin{tabular}{rlrrrr}\toprule',
         r'Field bits&Method&E cold ms&C cold ms&E control ms&Recovered/192\\\midrule']
for f in fields:
    for method in names:
        rows = [next(x for x in f['solvers'] if x['model']==m and x['method']==method) for m in range(3)]
        assert rows[0]['recovered'] == rows[1]['recovered'] == rows[2]['recovered']
        cells = [str(f['field_bits']),names[method]]
        cells += [f"{x['cold_total_ms']['median']:.3f}" for x in rows]
        cells += [str(rows[0]['recovered'])+'/192 each']
        lines.append('&'.join(cells)+r'\\')
lines.append(r'\bottomrule\end{tabular}')
(out/'solver-table.tex').write_text('\n'.join(lines)+'\n')
lines = [r'\begin{tabular}{rrrrr}\toprule',
         r'Field bits&Scalar&E batch ms&C batch ms&E control ms\\\midrule']
for f in fields:
    for k in cohort:
        rows = [next(x for x in f['scalars'] if x['model']==m and x['scalar']==k) for m in range(3)]
        cells = [str(f['field_bits']),str(k)]
        cells += [f"{x['whole_batch_ms']['median']:.3f}" for x in rows]
        lines.append('&'.join(cells)+r'\\')
lines.append(r'\bottomrule\end{tabular}')
(out/'scalar-table.tex').write_text('\n'.join(lines)+'\n')
print('Bound all three completed raw hashes and copied native values/GP receipts; no numerical recomputation')
