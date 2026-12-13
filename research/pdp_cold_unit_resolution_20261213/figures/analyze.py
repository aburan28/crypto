#!/usr/bin/env python3
"""Summarise the pdp-cold-unit-resolution cells (analysis glue only; every
number comes from the Rust instrument). Writes records/SUMMARY.{json,md}."""
import glob, json, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PRED = os.path.join(os.path.dirname(ROOT), 'prime_pdp_cold_scaling_bigger_20261212',
                    'native', 'runs', 'raw-result-rev1.json')
MERGED = [0, 2, 4, 6]          # arms as published by the predecessor
CHARGED = [1, 3, 5, 7]         # their charged twins
PAIRS = list(zip(MERGED, CHARGED))

cells = []
for f in sorted(glob.glob(os.path.join(ROOT, 'records', 'cell_*.json'))):
    d = json.load(open(f))
    for c in d['cells']:
        c['_file'] = os.path.basename(f)
        c['_label'] = d['label']
        cells.append(c)

pred = {}
if os.path.exists(PRED):
    for p in json.load(open(PRED))['passes']:
        pred[(p['p'], p['mult'], p['label'])] = p['cell']

out = {'cells': [], 'p1_identity': True, 'p2_invariance': True, 'parity': True,
       'verified': True, 'provenance': [], 'p3': [], 'p4': [], 'p5': []}
rows, prov_rows = [], []
for c in cells:
    arms = c['arms']
    if not c['identity_ok']:
        out['p1_identity'] = False
    if not c['invariance_ok']:
        out['p2_invariance'] = False
    if not c['parity_ok']:
        out['parity'] = False
    if not c['all_witnesses_verified']:
        out['verified'] = False
    # provenance: merged arms must equal the predecessor's published cell
    key = (c['p'], c['mult'], 'primary' if c['_label'] in ('primary', 'dp-cell') else c['_label'])
    pc_ = pred.get(key) or pred.get((c['p'], c['mult'], 'primary-dp'))
    if pc_:
        same = all(
            [c[k][i] for i in MERGED] == pc_[k]
            for k in ('median_query_adds', 'median_query_glc', 'median_query_pc')
        )
        wits = all(
            a['wit_hash'] == b['wit_hash']
            for t, u in zip(c['per_target'], pc_['per_target'])
            for a, b in zip([t['arms'][i] for i in MERGED], u['arms'])
        )
        out['provenance'].append({'p': c['p'], 'mult': c['mult'], 'label': c['_label'],
                                  'medians_match': same, 'witness_hashes_match': wits})
        prov_rows.append((c['p'], c['mult'], c['_label'], same, wits))
    # P3: the scan arm's comparisons against its charged twin
    s, ch = c['median_query_pc'][6], c['median_query_pc'][7]
    out['p3'].append({'p': c['p'], 'mult': c['mult'], 'label': c['_label'],
                      'scan_pc': s, 'charged_pc': ch,
                      'factor': (s / ch) if ch else None})
    # P4: membership priced on the arms that got it free
    for mi, ci in PAIRS[:3]:
        out['p4'].append({'p': c['p'], 'mult': c['mult'], 'label': c['_label'],
                          'arm': arms[mi], 'merged_pc': c['median_query_pc'][mi],
                          'charged_pc': c['median_query_pc'][ci],
                          'states': c['split_states']})
    # P5: do the three units agree among the commensurate arms?
    w = (c['winner_by_adds'], c['winner_by_glc'], c['winner_by_pc'])
    agree = len(set(w)) == 1
    gap = None
    if not agree:
        # the disagreement that matters: what the adds-unit winner costs in
        # the comparison unit, against what the comparison-unit winner costs
        tot = c['total_arm_pc']
        wa = arms.index(c['winner_by_adds'])
        wp = arms.index(c['winner_by_pc'])
        gap = {'unit': 'point comparisons', 'adds_winner': arms[wa], 'pc_winner': arms[wp],
               'adds_winner_pc': tot[wa], 'pc_winner_pc': tot[wp],
               'ratio': tot[wa] / tot[wp] if tot[wp] else None}
    out['p5'].append({'p': c['p'], 'mult': c['mult'], 'label': c['_label'],
                      'winners': w, 'units_agree': agree, 'residual_gap': gap})
    out['cells'].append({'p': c['p'], 'mult': c['mult'], 'label': c['_label'], 'b': c['b'],
                         'states': c['split_states'], 'density': c['densities'][0],
                         'winners': w,
                         'total_pc': {arms[i]: c['total_arm_pc'][i] for i in CHARGED},
                         'total_adds': {arms[i]: c['total_arm_adds'][i] for i in CHARGED}})
    rows.append(c)

# A/A: primary and aa cells at the same p/mult must be identical
aa = {}
for c in cells:
    if c['_label'] in ('primary', 'aa'):
        aa.setdefault((c['p'], c['mult']), {})[c['_label']] = c
out['aa'] = []
for k, v in sorted(aa.items()):
    if 'primary' in v and 'aa' in v:
        same = all(v['primary'][f] == v['aa'][f] for f in
                   ('median_query_adds', 'median_query_glc', 'median_query_pc', 'per_target'))
        out['aa'].append({'p': k[0], 'mult': k[1], 'identical': same})
out['aa_ok'] = all(x['identical'] for x in out['aa']) if out['aa'] else None
out['p3_holds'] = all((x['factor'] or 0) >= 100 for x in out['p3'])
out['p4_holds'] = all(x['charged_pc'] > x['merged_pc'] for x in out['p4'])
out['p5_holds'] = all(x['units_agree'] for x in out['p5'])
out['provenance_ok'] = all(x['medians_match'] and x['witness_hashes_match'] for x in out['provenance']) if out['provenance'] else None

json.dump(out, open(os.path.join(ROOT, 'records', 'SUMMARY.json'), 'w'), indent=1)
with open(os.path.join(ROOT, 'records', 'SUMMARY.md'), 'w') as fh:
    fh.write('# Cross-unit resolution summary (generated by figures/analyze.py; every number [pcc:unverified])\n\n')
    fh.write(f"P1 witness identity: {'holds' if out['p1_identity'] else 'FAILS'}  |  "
             f"P2 arithmetic invariance: {'holds' if out['p2_invariance'] else 'FAILS'}  |  "
             f"parity: {'holds' if out['parity'] else 'FAILS'}  |  "
             f"all witnesses verified: {out['verified']}  |  A/A identical: {out['aa_ok']}\n\n")
    fh.write(f"P3 (scan vs charged, >= 100x): {'holds' if out['p3_holds'] else 'FAILS'}  |  "
             f"P4 (membership priced): {'holds' if out['p4_holds'] else 'FAILS'}  |  "
             f"P5 (units agree): {'holds' if out['p5_holds'] else 'FAILS'}\n\n")
    fh.write(f"Provenance (merged arms reproduce PR #7923's published cells): {out['provenance_ok']}\n\n")
    fh.write('| p | mult | label | medians match | witness hashes match |\n|---|---|---|---|---|\n')
    for p, m, l, s, w in prov_rows:
        fh.write(f'| {p} | {m} | {l} | {s} | {w} |\n')
    fh.write('\n## P3: the linear scan against the charged structure (median query, point comparisons)\n\n')
    fh.write('| p | mult | label | both_lazy_scan | both_lazy_charged | factor |\n|---|---|---|---|---|---|\n')
    for x in out['p3']:
        fh.write(f"| {x['p']} | {x['mult']} | {x['label']} | {x['scan_pc']:,} | {x['charged_pc']:,} | "
                 f"{x['factor']:.1f}x |\n")
    fh.write('\n## P4: membership that was priced at zero (median query, point comparisons)\n\n')
    fh.write('| p | mult | label | arm | as merged | charged | left-table states |\n|---|---|---|---|---|---|---|\n')
    for x in out['p4']:
        fh.write(f"| {x['p']} | {x['mult']} | {x['label']} | `{x['arm']}` | {x['merged_pc']:,} | "
                 f"{x['charged_pc']:,} | {x['states']:,} |\n")
    fh.write('\n## P5: winners under commensurate charging\n\n')
    fh.write('| p | mult | label | by adds | by group-law calls | by comparisons | units agree | residual |\n')
    fh.write('|---|---|---|---|---|---|---|---|\n')
    for x in out['p5']:
        g = x['residual_gap']
        res = (f"{g['adds_winner']} costs {g['ratio']:.2f}x the {g['pc_winner']} in comparisons"
               if g else '-')
        fh.write(f"| {x['p']} | {x['mult']} | {x['label']} | {x['winners'][0]} | {x['winners'][1]} | "
                 f"{x['winners'][2]} | {x['units_agree']} | {res} |\n")
print(json.dumps({k: out[k] for k in ('p1_identity', 'p2_invariance', 'parity', 'verified',
                                      'aa_ok', 'provenance_ok', 'p3_holds', 'p4_holds', 'p5_holds')}))
for x in out['p3']:
    print(' P3', x['p'], x['mult'], x['label'], f"{x['scan_pc']:,} -> {x['charged_pc']:,}", f"{x['factor']:.0f}x")
for x in out['p5']:
    print(' P5', x['p'], x['mult'], x['label'], x['winners'], x['residual_gap'])
