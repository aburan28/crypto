#!/usr/bin/env python3
"""Row 8 phase 1 analysis, frozen by PROTOCOL.md.

Reads profile.jsonl and anchor.jsonl (this study's measurements) and the
retained raw rows of research/ic_genus2_16_speedup_20261117/P1/main/*.jsonl
(row 8's own run). Computes the per-genus Cantor field-work breakdown, the
two floors and the bound of PROTOCOL.md section 6, the controls of section 5,
the method-soundness gate of section 8, and the repricing of section 7.
Writes analysis.json. Every number is [pcc:unverified].
"""
import glob, json, math, os, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
IC = os.path.join(REPO, 'research', 'ic_genus2_16_speedup_20261117')
# ADDENDUM 2026-12-31: PROTOCOL sections 1 and 7 name P1/main. The g = 10 cells
# and three curves of g6/p211 and g8/p31 are not there: the committed rows are
# in P1/supp, and erratum E3b's admitted-but-omitted curve 27 of g10/p11 is in
# P4_followup/certs. The source set below is the one the erratum's own script
# (validation/g10p11_with_c27.py) reads, so the reproduced cells are the
# erratum-corrected ones.
P1_SOURCES = (sorted(glob.glob(os.path.join(IC, 'P1', 'main', '*_cDER.jsonl')))
              + sorted(glob.glob(os.path.join(IC, 'P1', 'supp', '*_cDER.jsonl')))
              + sorted(glob.glob(os.path.join(IC, 'P4_followup', 'certs', 'g10_p11_c27_cert.jsonl'))))
F = ["mul_total", "inv_total", "compose_mul", "compose_inv", "reduce_mul",
     "reduce_inv", "final_monic_mul", "final_monic_inv", "outside_mul",
     "outside_inv", "divrem_mul", "divrem_inv", "xgcd_mul", "xgcd_inv",
     "sqr_diag", "sqr_offdiag", "reduce_iters"]
I_MID = 10


def read(path):
    return [json.loads(l) for l in open(path) if l.strip()]


def per_op(rows):
    """Aggregate rows of one (kind, g, p) cell: totals / cantor calls."""
    n = sum(r['cantor_calls'] for r in rows)
    out = {k: sum(r[k] for r in rows) / n for k in F}
    out['cantor_calls'] = n
    out['curves'] = len(rows)
    out['coprime_frac'] = sum(r['coprime_calls'] for r in rows) / n
    out['fpm_mid'] = out['mul_total'] + I_MID * out['inv_total']
    return out


def main():
    prof = read(os.path.join(HERE, 'profile.jsonl'))
    anch = read(os.path.join(HERE, 'anchor.jsonl'))
    res = {'units': 'FPM_1 = mul + 10*inv, the convention row 8 is recorded in',
           'standing': '[pcc:unverified]'}

    # ---- breakdown, per (kind, g, p) --------------------------------------
    cells = defaultdict(list)
    for r in prof:
        cells[(r['kind'], r['genus'], r['p'])].append(r)
    bd = {}
    for k, rows in cells.items():
        bd[f'{k[0]}/g{k[1]}/p{k[2]}'] = per_op(rows)
    res['breakdown'] = bd

    # ---- IC1 closure ------------------------------------------------------
    bad = []
    for r in prof + [a for a in anch if a['kind'] == 'cantor']:
        if (r['compose_mul'] + r['reduce_mul'] + r['final_monic_mul'] +
                r['outside_mul'] != r['mul_total']):
            bad.append(['mul', r['kind'], r['genus'], r['p'], r['curve_seed']])
        if (r['compose_inv'] + r['reduce_inv'] + r['final_monic_inv'] +
                r['outside_inv'] != r['inv_total']):
            bad.append(['inv', r['kind'], r['genus'], r['p'], r['curve_seed']])
    res['IC1_closure'] = {'rows_checked': len(prof) + sum(1 for a in anch if a['kind'] == 'cantor'),
                          'violations': bad}

    # ---- IC2 provenance against row 8's own recorded rho runs -------------
    prov = {}
    for path in P1_SOURCES:
        for d in read(path):
            if d.get('arm') != 'R_rho_neg' or d.get('kind') != 'run':
                continue
            key = f"g{d['g']}/p{d['p']}"
            prov.setdefault(key, {'mul': [], 'inv': []})
            prov[key]['mul'].append(d['cantor_mul'] / d['group_ops'])
            prov[key]['inv'].append(d['cantor_inv'] / d['group_ops'])
    ic2 = {}
    for key, v in sorted(prov.items()):
        g = int(key.split('/')[0][1:]); p = int(key.split('/')[1][1:])
        here = bd.get(f'walk_add/g{g}/p{p}')
        if not here:
            continue
        rec_m = sum(v['mul']) / len(v['mul'])
        rec_i = sum(v['inv']) / len(v['inv'])
        rec_f = rec_m + I_MID * rec_i
        ic2[key] = {'recorded_mul_per_op': rec_m, 'recorded_inv_per_op': rec_i,
                    'recorded_fpm_mid': rec_f,
                    'here_mul_per_op': here['mul_total'],
                    'here_inv_per_op': here['inv_total'],
                    'here_fpm_mid': here['fpm_mid'],
                    'rel_err_fpm_mid': here['fpm_mid'] / rec_f - 1,
                    'rho_runs': len(v['mul'])}
    res['IC2_provenance'] = ic2

    # ---- IC3 anchor, and the measured factor at g = 3 and 4 ---------------
    acells = defaultdict(list)
    for r in anch:
        acells[(r['kind'], r['genus'], r['p'])].append(r)
    anchor = {}
    for g in (3, 4):
        for p in (31, 8209):
            cr = acells.get(('cantor', g, p))
            fr = acells.get(('fastj', g, p))
            if not cr or not fr:
                continue
            c = per_op(cr)
            nf = sum(x['fast_ops'] + x['fallback_ops'] for x in fr)
            fm = sum(x['fast_mul'] + x['fallback_mul'] for x in fr) / nf
            fi = sum(x['fast_inv'] + x['fallback_inv'] for x in fr) / nf
            fb = sum(x['fallback_ops'] for x in fr) / nf
            ff = fm + I_MID * fi
            anchor[f'g{g}/p{p}'] = {
                'cantor_mul_per_op': c['mul_total'], 'cantor_inv_per_op': c['inv_total'],
                'cantor_fpm_mid': c['fpm_mid'],
                'fast_mul_per_op': fm, 'fast_inv_per_op': fi, 'fast_fpm_mid': ff,
                'fallback_frac': fb, 'ops': nf,
                'measured_factor_fpm_mid': c['fpm_mid'] / ff,
                'fast_per_sqdeg': ff / (g + 1) ** 2}
    res['anchor'] = anchor
    res['IC3_recorded_g3_rerunB'] = {'cantor_mul_per_op': 219.02113713561423,
                                     'cantor_inv_per_op': 4.998797296102679,
                                     'fast_mul_per_op': 97.08000141084044,
                                     'fast_inv_per_op': 1.0017190706030321,
                                     'factor_fpm_mid': (219.02113713561423 + 10 * 4.998797296102679)
                                     / (97.08000141084044 + 10 * 1.0017190706030321),
                                     'source': 'research/rho_audit_rerun_B_20261229/reprice.json per_group_op, p = 8209'}

    # ---- the bound --------------------------------------------------------
    def bound_at(g, p, a_per_sqdeg):
        b = bd.get(f'walk_add/g{g}/p{p}')
        if not b:
            return None
        floor_a = a_per_sqdeg * (g + 1) ** 2
        floor_b = b['compose_mul'] - b['xgcd_mul'] + I_MID * 1
        ba = b['fpm_mid'] / floor_a
        bb = b['fpm_mid'] / floor_b
        return {'cantor_fpm_mid': b['fpm_mid'], 'floor_A': floor_a, 'floor_B': floor_b,
                'B_A': ba, 'B_B': bb, 'B': max(ba, bb)}
    res['bounds'] = {}
    for cal_p in (31, 8209):
        a3 = anchor.get(f'g3/p{cal_p}')
        if not a3:
            continue
        a = a3['fast_per_sqdeg']
        tag = f'calibrated_at_g3_p{cal_p}'
        res['bounds'][tag] = {'A_per_sqdeg': a, 'cells': {}}
        for g, ps in ((3, [31, 8209]), (4, [31, 8209]), (6, [31, 53, 101, 211]),
                      (7, [17, 31, 53]), (8, [11, 17, 31]), (10, [11, 13])):
            for p in ps:
                v = bound_at(g, p, a)
                if v:
                    res['bounds'][tag]['cells'][f'g{g}/p{p}'] = v

    # ---- repricing of row 8's cells (PROTOCOL section 7) ------------------
    def fpm1(d):
        return d['cantor_mul'] + 10 * d['cantor_inv'] + d.get('rel_mul', 0) + d.get('la_mul', 0)
    pairs = defaultdict(dict)
    for path in P1_SOURCES:
        for d in read(path):
            if d.get('kind') != 'run':
                continue
            pairs[(d['g'], d['p'], d['curve_seed'], d['seed'])][d['arm']] = d
    by_cell = defaultdict(list)
    for key, arms in pairs.items():
        by_cell[key[:2]].append(arms)
    rep = {}
    for (g, p), lst in sorted(by_cell.items()):
        per_arm = defaultdict(list)
        for arms in lst:
            rho = arms.get('R_rho_neg')
            if not rho or rho['kind'] != 'run':
                continue
            rf = rho['cantor_mul'] + 10 * rho['cantor_inv']
            rhoE = rf / rho['steps'] * math.sqrt(math.pi * rho['r'] / 4)
            for name in ('C_double_lp+pre', 'D_deg2_full', 'E_deg2_lp'):
                d = arms.get(name)
                if not d or d['kind'] != 'run':
                    continue
                c = d['cantor_mul'] + 10 * d['cantor_inv']
                o = d.get('rel_mul', 0) + d.get('la_mul', 0)
                per_arm[name].append({'E': fpm1(d) / rhoE, 'c': c, 'o': o,
                                      'exhausted': bool(d.get('exhausted'))})
        if not per_arm:
            continue
        gm = lambda xs: math.exp(sum(math.log(x) for x in xs) / len(xs))
        cell = {'pairs': {k: len(v) for k, v in per_arm.items()}, 'arms': {}}
        for name, rows in per_arm.items():
            cell['arms'][name] = {
                'E': gm([r['E'] for r in rows]),
                'group_law_share_of_IC_FPM1': sum(r['c'] for r in rows) /
                sum(r['c'] + r['o'] for r in rows),
                'exhausted': sum(r['exhausted'] for r in rows),
                'rows': rows}
        best = min(cell['arms'], key=lambda n: cell['arms'][n]['E'])
        cell['best_arm'] = best
        cell['E_best'] = cell['arms'][best]['E']
        cell['M'] = 1 / cell['E_best']
        rep[f'g{g}/p{p}'] = cell
    res['recorded_cells'] = rep

    # ---- E(F) under the bound --------------------------------------------
    def E_of_F(rows, Fv):
        return math.exp(sum(math.log(r['E'] * (r['c'] + Fv * r['o']) / (r['c'] + r['o']))
                            for r in rows) / len(rows))
    verdicts = {}
    for tag, bset in res['bounds'].items():
        v = {}
        for key, cell in rep.items():
            bb = bset['cells'].get(key)
            if not bb:
                continue
            best = cell['arms'][cell['best_arm']]
            Fv = bb['B']
            e = E_of_F(best['rows'], Fv)
            v[key] = {'best_arm': cell['best_arm'], 'E_recorded': cell['E_best'],
                      'M': cell['M'], 'B': Fv, 'B_A': bb['B_A'], 'B_B': bb['B_B'],
                      'E_at_B_A': E_of_F(best['rows'], bb['B_A']),
                      'group_law_share': best['group_law_share_of_IC_FPM1'],
                      'E_at_B': e, 'can_flip': e >= 1.0,
                      'F_needed_to_flip': None}
            # F needed: solve E*(c+F o)/(c+o) = 1 on the cell geometric mean
            lo, hi = 1.0, 1e9
            for _ in range(200):
                mid = math.sqrt(lo * hi)
                if E_of_F(best['rows'], mid) < 1.0:
                    lo = mid
                else:
                    hi = mid
            v[key]['F_needed_to_flip'] = hi if hi < 9e8 else None
        verdicts[tag] = v
    res['verdicts'] = verdicts

    # ---- soundness gate ---------------------------------------------------
    gate = {}
    for tag, bset in res['bounds'].items():
        g3 = {k: v for k, v in bset['cells'].items() if k.startswith('g3/')}
        g4 = {k: v for k, v in bset['cells'].items() if k.startswith('g4/')}
        f3 = [anchor[k]['measured_factor_fpm_mid'] for k in anchor if k.startswith('g3/')]
        f4 = [anchor[k]['measured_factor_fpm_mid'] for k in anchor if k.startswith('g4/')]
        gate[tag] = {
            'g3_measured_factor': f3, 'g4_measured_factor': f4,
            'g3_bound_B': {k: v['B'] for k, v in g3.items()},
            'g3_bound_B_A': {k: v['B_A'] for k, v in g3.items()},
            'g3_bound_B_B': {k: v['B_B'] for k, v in g3.items()},
            'g4_bound_B': {k: v['B'] for k, v in g4.items()},
            # ADDENDUM 2026-12-31: PROTOCOL section 8 writes the gate as a
            # single number (2.512, the g = 3 factor at p = 8209) but the
            # measured factor depends on p through FastJ's fallback rate, so
            # the gate is read per p: the bound at (g, p) against the factor
            # measured at the same (g, p). The literal single-number reading
            # is reported beside it.
            'gate1_g3_per_p': {k: {'B_A': bset['cells'][k]['B_A'],
                                   'B_B': bset['cells'][k]['B_B'],
                                   'measured': anchor[k]['measured_factor_fpm_mid'],
                                   'ok': bset['cells'][k]['B_A'] >= anchor[k]['measured_factor_fpm_mid'] - 1e-9
                                   and bset['cells'][k]['B_B'] >= anchor[k]['measured_factor_fpm_mid'] - 1e-9}
                               for k in g3 if k in anchor},
            'gate1_literal_2512': all(
                v['B_A'] >= max(f3) - 1e-9 and v['B_B'] >= max(f3) - 1e-9 for v in g3.values()),
            'gate1_reported_bound_vs_2512': all(v['B'] >= max(f3) - 1e-9 for v in g3.values()),
            'gate2_g4_per_p': {k: {'B': bset['cells'][k]['B'], 'B_A': bset['cells'][k]['B_A'],
                                   'measured': anchor[k]['measured_factor_fpm_mid'],
                                   'ok': bset['cells'][k]['B'] >= anchor[k]['measured_factor_fpm_mid'] - 1e-9,
                                   'ok_floorA_only': bset['cells'][k]['B_A'] >= anchor[k]['measured_factor_fpm_mid'] - 1e-9,
                                   'floorA_tightness': bset['cells'][k]['B_A'] / anchor[k]['measured_factor_fpm_mid']}
                               for k in g4 if k in anchor},
            'gate2_g4_out_of_sample': all(
                v['B'] >= max(f4) - 1e-9 for v in g4.values()) if g4 and f4 else None}
    res['soundness_gate'] = gate

    out = os.path.join(HERE, 'analysis.json')
    json.dump(res, open(out, 'w'), indent=1, sort_keys=True)
    print(f'wrote {out}')
    return res


if __name__ == '__main__':
    main()
