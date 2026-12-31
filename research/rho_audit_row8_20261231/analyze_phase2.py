#!/usr/bin/env python3
"""Row 8 phase 2 analysis, frozen by PROTOCOL_PHASE2.md.

Reads nagao.jsonl (this phase's measurement), profile.jsonl (phase 1's Cantor
arm, for control C5), analysis.json (phase 1's bound B) and the retained raw
rows of row 8's own run. Computes the controls of PROTOCOL_PHASE2 section 2,
the measured factor of section 4, the repricing and per-cell verdicts of
section 5, and the price-convention sensitivity of section 6 under both
FPM_1 and FPM_g2. Writes analysis_phase2.json. Every number is
[pcc:unverified].
"""
import glob, json, math, os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
IC = os.path.join(REPO, 'research', 'ic_genus2_16_speedup_20261117')
P1_SOURCES = (sorted(glob.glob(os.path.join(IC, 'P1', 'main', '*_cDER.jsonl')))
              + sorted(glob.glob(os.path.join(IC, 'P1', 'supp', '*_cDER.jsonl')))
              + sorted(glob.glob(os.path.join(IC, 'P4_followup', 'certs',
                                              'g10_p11_c27_cert.jsonl'))))
I_MID = 10
AT_RISK = ['g6/p31', 'g8/p17', 'g7/p31', 'g6/p53', 'g10/p11']
RECORDED_ROBUST = ['g6/p101', 'g6/p211', 'g7/p53', 'g8/p31']


def read(path):
    return [json.loads(l) for l in open(path) if l.strip()]


def main():
    rows = read(os.path.join(HERE, 'nagao.jsonl'))
    prof1 = read(os.path.join(HERE, 'profile.jsonl'))
    ph1 = json.load(open(os.path.join(HERE, 'analysis.json')))
    res = {'units': {'FPM_1': 'mul + 10 inv (row 8 convention)',
                     'FPM_g2': 'cantor_mul + 10 inv + rel_mul + g^2 la_mul'},
           'standing': 'every number [pcc:unverified]; one producer, not validated'}

    by = defaultdict(list)
    for r in rows:
        by[(r['kind'], r['genus'], r['p'])].append(r)

    # ---- control C1: identity --------------------------------------------
    ident = {}
    tot_pairs = tot_bad = tot_batt = tot_batt_bad = 0
    for (kind, g, p), rs in sorted(by.items()):
        if kind != 'identity':
            continue
        pairs = sum(r['pairs'] for r in rs)
        bad = sum(r['mismatches'] for r in rs)
        bc = sum(r['battery_cases'] for r in rs)
        bb = sum(r['battery_mismatches'] for r in rs)
        fast = sum(r['fast_ops'] for r in rs)
        fb = sum(r['fallback_ops'] for r in rs)
        tv = sum(r['trivial_ops'] for r in rs)
        ident[f'g{g}/p{p}'] = {'pairs': pairs, 'mismatches': bad,
                               'battery_cases': bc, 'battery_mismatches': bb,
                               'curves': len(rs), 'fast_ops': fast,
                               'fallback_ops': fb, 'trivial_ops': tv,
                               'fast_frac': fast / max(fast + fb + tv, 1)}
        tot_pairs += pairs; tot_bad += bad; tot_batt += bc; tot_batt_bad += bb
    res['C1_identity'] = {'cells': ident, 'random_pairs': tot_pairs,
                          'random_mismatches': tot_bad,
                          'battery_cases': tot_batt,
                          'battery_mismatches': tot_batt_bad,
                          'pass': tot_bad == 0 and tot_batt_bad == 0}

    # ---- control C2: identical walk --------------------------------------
    fps = defaultdict(dict)
    for r in rows:
        if r['kind'] in ('cantor', 'nagao', 'fastj'):
            fps[(r['genus'], r['p'], r['curve_seed'])][r['kind']] = r['walk_fp']
    c2 = {'checked': 0, 'equal': 0, 'unequal': []}
    for key, d in sorted(fps.items()):
        if 'cantor' in d and 'nagao' in d:
            c2['checked'] += 1
            if d['cantor'] == d['nagao']:
                c2['equal'] += 1
            else:
                c2['unequal'].append(f'g{key[0]}/p{key[1]}/c{key[2]}')
    c2['pass'] = c2['checked'] > 0 and not c2['unequal']
    res['C2_walk_equality'] = c2

    # ---- control C5: the Cantor arm reproduces phase 1 exactly ------------
    p1 = {(r['genus'], r['p'], r['curve_seed']): r for r in prof1
          if r['kind'] == 'walk_add'}
    c5 = {'checked': 0, 'identical': 0, 'differing': []}
    for r in rows:
        if r['kind'] != 'cantor':
            continue
        k = (r['genus'], r['p'], r['curve_seed'])
        if k not in p1:
            continue
        c5['checked'] += 1
        a, b = p1[k], r
        same = all(a[f] == b[f] for f in ('mul_total', 'inv_total', 'compose_mul',
                                          'reduce_mul', 'cantor_calls'))
        if same:
            c5['identical'] += 1
        else:
            c5['differing'].append(f'g{k[0]}/p{k[1]}/c{k[2]}')
    c5['pass'] = c5['checked'] > 0 and not c5['differing']
    res['C5_default_path'] = c5

    # ---- the measured factor (section 4) ---------------------------------
    meas = {}
    for (kind, g, p), rs in sorted(by.items()):
        if kind != 'cantor':
            continue
        key = f'g{g}/p{p}'
        ops = sum(r['cantor_calls'] for r in rs)
        cm = sum(r['mul_total'] for r in rs) / ops
        ci = sum(r['inv_total'] for r in rs) / ops
        cf = cm + I_MID * ci
        nrs = by.get(('nagao', g, p), [])
        if not nrs:
            continue
        nops = sum(r['ops_requested'] for r in nrs)
        nm = sum(r['fast_mul'] + r['fallback_mul'] for r in nrs) / nops
        ni = sum(r['fast_inv'] + r['fallback_inv'] for r in nrs) / nops
        nf = nm + I_MID * ni
        fast = sum(r['fast_ops'] for r in nrs)
        fb = sum(r['fallback_ops'] for r in nrs)
        tv = sum(r['trivial_ops'] for r in nrs)
        fast_only = None
        if fast:
            fast_only = cf / ((sum(r['fast_mul'] for r in nrs)
                               + I_MID * sum(r['fast_inv'] for r in nrs)) / fast)
        cell = {'cantor_mul_per_op': cm, 'cantor_inv_per_op': ci,
                'cantor_fpm1': cf,
                'nagao_mul_per_op': nm, 'nagao_inv_per_op': ni, 'nagao_fpm1': nf,
                'F_measured': cf / nf,
                'fast_frac': fast / max(fast + fb + tv, 1),
                'fallback_ops': fb, 'trivial_ops': tv,
                'reduce_iters_per_op': sum(r['reduce_iters'] for r in nrs) / nops,
                # sensitivity: inversions batched (Montgomery), 3 mul each
                'F_batched_inv': cf / (nm + 3 * ni),
                'F_fast_path_only': fast_only}
        frs = by.get(('fastj', g, p), [])
        if frs:
            fops = sum(r['ops_requested'] for r in frs)
            fm = sum(r['fast_mul'] + r['fallback_mul'] for r in frs) / fops
            fi = sum(r['fast_inv'] + r['fallback_inv'] for r in frs) / fops
            cell['fastj_fpm1'] = fm + I_MID * fi
            cell['F_fastj'] = cf / cell['fastj_fpm1']
            cell['nagao_over_fastj'] = cell['F_measured'] / cell['F_fastj']
        b1 = ph1['bounds']['calibrated_at_g3_p8209']['cells'].get(key)
        if b1:
            cell['B'] = b1['B']
            cell['B_A'] = b1['B_A']
            cell['B_B'] = b1['B_B']
            cell['C4_within_bound'] = cell['F_measured'] <= b1['B'] + 1e-9
        meas[key] = cell
    res['measured'] = meas

    # ---- control C3: the anchor ------------------------------------------
    c3 = {'cells': {}, 'pass': True}
    for key, cell in meas.items():
        if 'F_fastj' not in cell:
            continue
        ok = cell['F_measured'] <= 1.25 * cell['F_fastj'] + 1e-12
        c3['cells'][key] = {'F_nagao': cell['F_measured'], 'F_fastj': cell['F_fastj'],
                            'ratio': cell['nagao_over_fastj'], 'ok': ok}
        c3['pass'] &= ok
    res['C3_anchor'] = c3
    res['C4_bound_consistency'] = {
        'cells': {k: {'F_measured': v['F_measured'], 'B': v.get('B'),
                      'ok': v.get('C4_within_bound')}
                  for k, v in meas.items() if 'B' in v},
        'pass': all(v.get('C4_within_bound', True) for v in meas.values())}

    # ---- repricing (section 5) under both conventions (section 6) --------
    pairs = defaultdict(dict)
    for path in P1_SOURCES:
        for d in read(path):
            if d.get('kind') == 'run':
                pairs[(d['g'], d['p'], d['curve_seed'], d['seed'])][d['arm']] = d
    by_cell = defaultdict(list)
    for key, arms in pairs.items():
        by_cell[key[:2]].append(arms)

    def gm(xs):
        return math.exp(sum(math.log(x) for x in xs) / len(xs))

    def collect(conv):
        out = {}
        for (g, p), lst in sorted(by_cell.items()):
            per_arm = defaultdict(list)
            for arms in lst:
                rho = arms.get('R_rho_neg')
                if not rho or rho['kind'] != 'run':
                    continue
                rf = rho['cantor_mul'] + I_MID * rho['cantor_inv']
                rhoE = rf / rho['steps'] * math.sqrt(math.pi * rho['r'] / 4)
                for name in ('C_double_lp+pre', 'D_deg2_full', 'E_deg2_lp'):
                    d = arms.get(name)
                    if not d or d['kind'] != 'run':
                        continue
                    c = d['cantor_mul'] + I_MID * d['cantor_inv']
                    la = d.get('la_mul', 0) * (g * g if conv == 'FPM_g2' else 1)
                    o = d.get('rel_mul', 0) + la
                    per_arm[name].append({'E': (c + o) / rhoE, 'c': c, 'o': o})
            if not per_arm:
                continue
            cell = {'arms': {}}
            for name, rs in per_arm.items():
                cell['arms'][name] = {'E': gm([r['E'] for r in rs]),
                                      'pairs': len(rs),
                                      'share': sum(r['c'] for r in rs)
                                      / sum(r['c'] + r['o'] for r in rs),
                                      'rows': rs}
            best = min(cell['arms'], key=lambda n: cell['arms'][n]['E'])
            cell['best_arm'] = best
            cell['E_recorded'] = cell['arms'][best]['E']
            cell['M'] = 1 / cell['E_recorded']
            out[f'g{g}/p{p}'] = cell
        return out

    def E_of_F(rs, F):
        return gm([r['E'] * (r['c'] + F * r['o']) / (r['c'] + r['o']) for r in rs])

    def F_needed(rs):
        lo, hi = 1.0, 1e9
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if E_of_F(rs, mid) < 1.0:
                lo = mid
            else:
                hi = mid
        return hi if hi < 9e8 else None

    conv_out = {}
    for conv in ('FPM_1', 'FPM_g2'):
        cells = collect(conv)
        v = {}
        for key, cell in cells.items():
            m = meas.get(key)
            if not m:
                continue
            best = cell['arms'][cell['best_arm']]
            F = m['F_measured']
            e_meas = E_of_F(best['rows'], F)
            e_b = E_of_F(best['rows'], m['B']) if 'B' in m else None
            if e_meas >= 1.0:
                verdict = 'REVERSED'
            elif e_b is not None and e_b < 1.0:
                verdict = 'SURVIVES'
            else:
                verdict = 'UNRESOLVED'
            v[key] = {'best_arm': cell['best_arm'], 'E_recorded': cell['E_recorded'],
                      'M': cell['M'], 'group_law_share': best['share'],
                      'F_measured': F, 'E_at_F_measured': e_meas,
                      'B': m.get('B'), 'E_at_B': e_b,
                      'F_needed_to_flip': F_needed(best['rows']),
                      'E_at_F_batched_inv': E_of_F(best['rows'], m['F_batched_inv']),
                      'verdict': verdict,
                      'below_rho_as_recorded': cell['E_recorded'] < 1.0,
                      'at_risk': key in AT_RISK,
                      'recorded_robust': key in RECORDED_ROBUST}
        conv_out[conv] = v
    res['repricing'] = conv_out

    # ---- row verdict ------------------------------------------------------
    rowv = {}
    for conv, v in conv_out.items():
        scored = {k: d for k, d in v.items()
                  if (d['at_risk'] or d['recorded_robust']) and k != 'g10/p11'
                  and d['below_rho_as_recorded']}
        verdicts = {k: d['verdict'] for k, d in scored.items()}
        if any(x == 'REVERSED' for x in verdicts.values()):
            row = 'REVERSED'
        elif verdicts and all(x == 'SURVIVES' for x in verdicts.values()):
            row = 'SURVIVES'
        else:
            row = 'UNRESOLVED'
        rowv[conv] = {'row_verdict': row, 'scored_cells': verdicts,
                      'unresolved': [k for k, x in verdicts.items()
                                     if x == 'UNRESOLVED'],
                      'reversed': [k for k, x in verdicts.items()
                                   if x == 'REVERSED']}
    res['row_verdict'] = rowv

    # convention disagreements
    dis = {'below_rho': [], 'verdict': []}
    for key in conv_out['FPM_1']:
        a, b = conv_out['FPM_1'][key], conv_out['FPM_g2'].get(key)
        if not b:
            continue
        if a['below_rho_as_recorded'] != b['below_rho_as_recorded']:
            dis['below_rho'].append({'cell': key, 'FPM_1_E': a['E_recorded'],
                                     'FPM_g2_E': b['E_recorded']})
        if a['verdict'] != b['verdict']:
            dis['verdict'].append({'cell': key, 'FPM_1': a['verdict'],
                                   'FPM_g2': b['verdict']})
    res['convention_disagreements'] = dis

    out = os.path.join(HERE, 'analysis_phase2.json')
    json.dump(res, open(out, 'w'), indent=1, sort_keys=True)
    print(f'wrote {out}')
    print('C1', res['C1_identity']['pass'], 'C2', res['C2_walk_equality']['pass'],
          'C3', res['C3_anchor']['pass'], 'C4', res['C4_bound_consistency']['pass'],
          'C5', res['C5_default_path']['pass'])
    for k, v in sorted(res['measured'].items()):
        print(f"{k:10s} F={v['F_measured']:.3f} cantor={v['cantor_fpm1']:.1f} "
              f"nagao={v['nagao_fpm1']:.1f} fast={v['fast_frac']:.3f} "
              f"B={v.get('B', float('nan')):.2f}")
    for conv in ('FPM_1', 'FPM_g2'):
        print(conv, res['row_verdict'][conv]['row_verdict'],
              res['row_verdict'][conv]['scored_cells'])
    return res


if __name__ == '__main__':
    main()
