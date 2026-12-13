#!/usr/bin/env python3
"""Summarise the pplus1-census records (analysis glue only; every number comes
from the Rust instrument's exact census). Writes records/SUMMARY.json and
records/SUMMARY.md. Usage: python3 figures/analyze.py"""
import glob, json, os, re
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
recs = sorted(glob.glob(os.path.join(ROOT, 'records', 'census_p*_s*.json')))
out = {'records': [], 'p1_cells': 0, 'p1_violations': [], 'p2_min_abs_z': None,
       'p3': [], 'p4_disagreements': []}
cls = {}  # (p, arm, m) -> list of |z|<=3 verdicts per seed
rows_md = []
for f in recs:
    d = json.load(open(f)); seed = d['master_seed_hex']
    for inst in d['instances']:
        p = inst['p']; cv = inst['curve']
        r = {'file': os.path.basename(f), 'seed': seed, 'p': p, 'p_plus_1': inst['p_plus_1_factorization'],
             'curve': {k: cv[k] for k in ('a', 'b', 'order_N', 'trace', 'N_prime', 'log_table_closes')},
             'nodal_iso_ok': inst['nodal_cubic']['isomorphism_phi_checks_ok'] if inst.get('nodal_cubic') else None,
             'nodal_iso_fail': inst['nodal_cubic']['isomorphism_phi_checks_fail'] if inst.get('nodal_cubic') else None,
             'union_formula_ok': all(u['size'] == u['formula_2_plus_sum_phi_half'] for u in inst['union_ladder']),
             'arms': [], 'wall_seconds_not_a_benchmark': inst['wall_seconds_not_a_benchmark']}
        for a in inst['arms']:
            fam = a['family']; checks_ok = all(c['ok'] for c in a['checks'])
            for st, z in zip(a['stats'], a['z_against_matched_random']):
                m = st['m']; rd = z['random_distinct']
                cell = {'arm': a['name'], 'family': fam, 'n': a['signed_points_n'], 'm': m,
                        'distinct': st['distinct_nonzero_sums'], 'rand_mean': rd['mean'], 'rand_sd': rd['sd'],
                        'z_distinct': z['z_distinct'], 'z_half': z['z_pplus1_half_fraction'],
                        'half_frac': st['pplus1_half_fraction_of_distinct_sums'], 'max_mult': st['max_multiplicity'],
                        'checks_ok': checks_ok, 'base_in_pplus1_half': a['base_in_pplus1_half']}
                r['arms'].append(cell)
                saturated = rd['sd'] == 0.0
                if fam in ('dickson_coset', 'dickson_subgroup', 'smooth_order_union', 'interval'):
                    if saturated:
                        ok = st['distinct_nonzero_sums'] == rd['mean']
                    else:
                        ok = abs(z['z_distinct']) <= 3 and (z['z_pplus1_half_fraction'] is None or abs(z['z_pplus1_half_fraction']) <= 3)
                    out['p1_cells'] += 1
                    cls.setdefault((p, a['name'], m), []).append(ok)
                    if not ok:
                        out['p1_violations'].append({'p': p, 'seed': seed, **cell})
                    rows_md.append((p, seed[-8:], a['name'], m, a['signed_points_n'], st['distinct_nonzero_sums'],
                                    rd['mean'], rd['sd'], z['z_distinct'], z['z_pplus1_half_fraction'], ok))
                if fam == 'arith_progression' and m == 2:
                    zz = z['z_distinct']
                    v = abs(zz) if zz is not None else float('inf')
                    out['p2_min_abs_z'] = v if out['p2_min_abs_z'] is None else min(out['p2_min_abs_z'], v)
        for a in inst.get('nodal_arms', []):
            d_ = int(re.search(r'_d(\d+)', a['name']).group(1))
            for st in a['stats']:
                m = st['m']; dist = st['distinct_nonzero_sums']
                if a['family'] == 'nodal_dickson_coset':
                    bound_signed = (m + 1) * d_ - (1 if m % 2 == 0 else 0); bound_worded = d_
                else:
                    bound_signed = d_ - 1; bound_worded = d_ // 2 + 1
                out['p3'].append({'p': p, 'seed': seed, 'arm': a['name'], 'm': m, 'n': a['signed_points_n'], 'distinct': dist,
                                  'bound_as_worded': bound_worded, 'holds_as_worded': dist <= bound_worded,
                                  'bound_signed_cosets': bound_signed, 'equals_signed_bound': dist == bound_signed,
                                  'residue_ok': all(c['ok'] for c in a['checks']),
                                  'z_vs_nodal_random': a['z_against_matched_random_in_nodal_group'][m - 2].get('z_distinct')})
        out['records'].append(r)
for k, v in cls.items():
    if len(set(v)) > 1:
        out['p4_disagreements'].append({'p': k[0], 'arm': k[1], 'm': k[2], 'verdicts': v})
out['p1_holds'] = not out['p1_violations']; out['p2_holds'] = out['p2_min_abs_z'] is not None and out['p2_min_abs_z'] > 10
out['p3_holds_as_worded'] = all(x['holds_as_worded'] for x in out['p3'])
out['p3_signed_coset_bound_exact'] = all(x['equals_signed_bound'] and x['residue_ok'] for x in out['p3'])
out['p4_holds'] = not out['p4_disagreements']
json.dump(out, open(os.path.join(ROOT, 'records', 'SUMMARY.json'), 'w'), indent=1)
with open(os.path.join(ROOT, 'records', 'SUMMARY.md'), 'w') as fh:
    fh.write('# Census summary (generated by figures/analyze.py; every number [pcc:unverified])\n\n')
    fh.write(f"P1 cells: {out['p1_cells']}, violations: {len(out['p1_violations'])} -> P1 {'holds' if out['p1_holds'] else 'FAILS'}\n\n")
    fh.write(f"P2 min |z| of arithmetic-progression arms at m=2: {out['p2_min_abs_z']} -> P2 {'holds' if out['p2_holds'] else 'FAILS'}\n\n")
    fh.write(f"P3 as worded (<= d): {'holds' if out['p3_holds_as_worded'] else 'FAILS (wording erratum, see PROTOCOL_ERRATA.md)'}; signed-coset bound (m+1)d-[m even] met exactly with residue check: {out['p3_signed_coset_bound_exact']}\n\n")
    fh.write(f"P4 A/A disagreements: {len(out['p4_disagreements'])} -> P4 {'holds' if out['p4_holds'] else 'FAILS'}\n\n")
    fh.write('| p | seed | arm | m | n | distinct | random mean | random sd | z distinct | z half | random-like |\n|---|---|---|---|---|---|---|---|---|---|---|\n')
    for row in rows_md:
        p, s, name, m, n, dist, mu, sd, z, zh, ok = row
        fz = lambda v: 'n/a' if v is None else f'{v:+.2f}'
        fh.write(f'| {p} | {s} | `{name}` | {m} | {n} | {dist} | {mu:.1f} | {sd:.1f} | {fz(z)} | {fz(zh)} | {"yes" if ok else "NO"} |\n')
    fh.write('\n## Nodal positive control\n\n| p | seed | arm | m | n | distinct | (m+1)d-[m even] | equal | residue ok | z vs nodal random |\n|---|---|---|---|---|---|---|---|---|---|\n')
    for x in out['p3']:
        fh.write(f"| {x['p']} | {x['seed'][-8:]} | `{x['arm']}` | {x['m']} | {x['n']} | {x['distinct']} | {x['bound_signed_cosets']} | {x['equals_signed_bound']} | {x['residue_ok']} | {x['z_vs_nodal_random']} |\n")
print(json.dumps({k: out[k] for k in ('p1_cells', 'p1_holds', 'p2_min_abs_z', 'p2_holds', 'p3_holds_as_worded', 'p3_signed_coset_bound_exact', 'p4_holds')}))
print('violations', [(v['p'], v['seed'][-4:], v['arm'], v['m'], v['z_distinct'], v['z_half']) for v in out['p1_violations']])
print('p4', out['p4_disagreements'])
