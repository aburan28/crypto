#!/usr/bin/env python3
"""Row 8 phase 1 REPORT.pdf. No typst or LaTeX on this host (ADDENDUM):
the PDF is rendered from analysis.json with matplotlib. [pcc:unverified]

RETRACTED, 2026-12-31 (ADDENDUM.md section 19). The verdict text below is the
PRE-REPAIR phase-1 text. Three of its statements were retracted by the repair
round and are kept here only as the record of what was written:

  * "Row 8 is ROBUST at every at-risk cell but one" - the frozen verdict word
    for this outcome is "still open" (PROTOCOL.md section 7); see RESULTS.md.
  * "RECOMMENDATION.  Do not write a faster group law for row 8." - reversed:
    the frozen rule prescribes writing and measuring the law, which phase 2 did.
  * "Against the floor calibrated on the lab's one measured faster law those
    two read 0.842 and 0.807" and "IC4 out-of-sample at g = 4: bound 2.767" -
    Floor A is withdrawn as a floor; it is exceeded by a measurement.
  * "IC3 reproduces the lab's g = 3 anchor to three decimals" - only the
    derived factor does; the per-operation figures agree to about 0.03%.

This script therefore no longer writes REPORT.pdf. It writes
REPORT_phase1_superseded.pdf and stamps a retraction banner on the page, so
that running it cannot overwrite the repaired report with retracted text.
The current conclusions are in RESULTS.md and REPORT.typ/REPORT.pdf.
"""
import json, os, textwrap
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE = os.path.dirname(os.path.abspath(__file__))
a = json.load(open(os.path.join(HERE, 'analysis.json')))
bd, ver = a['breakdown'], a['verdicts']['calibrated_at_g3_p8209']
bset = a['bounds']['calibrated_at_g3_p8209']['cells']
anc = a['anchor']
ic2 = a['IC2_provenance']

def page(pdf, title, body, mono=True):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.07, 0.955, title, fontsize=13, weight='bold', va='top')
    fig.text(0.07, 0.905, body, fontsize=7.4, va='top',
             family='monospace' if mono else 'sans-serif', linespacing=1.45)
    pdf.savefig(fig); plt.close(fig)

L = []
L.append('*** RETRACTED RENDERING - superseded 2026-12-31 (ADDENDUM.md section 19). ***')
L.append('*** The verdict word, the recommendation and the Floor A figures below were ***')
L.append('*** retracted by the repair round. Current conclusions: RESULTS.md, REPORT.pdf. ***')
L.append('')
L.append('VERDICT (PROTOCOL.md section 7).  All numbers [pcc:unverified].')
L.append('')
L.append('Row 8 is ROBUST at every at-risk cell but one.  g7 p31, g6 p53 and every cell')
L.append('recorded ROBUST return "cannot flip" under the bound.  g10 p11 is not a')
L.append('below-rho cell at all: its 0.725 was withdrawn by row 8\'s own erratum E3b and')
L.append('the reproduced value is 1.027.  g8 p17 fails the rule by 2% (E(B) = 0.981).')
L.append('The one cell returning "can still flip" is g6 p31, and it clears by 1%')
L.append('(E(B) = 1.010).  Against the floor calibrated on the lab\'s one measured faster')
L.append('law those two read 0.842 and 0.807, both clearly below 1.')
L.append('')
L.append('RECOMMENDATION.  Do not write a faster group law for row 8.  The factor a flip')
L.append('needs at g6 p31 and g8 p17 is 4.4x and 5.0x, against 2.512x measured at g = 3')
L.append('and 2.313x at g = 4 -- and the measured factor FALLS with genus while the')
L.append('bound rises.  g7 p31 is the clearest robust cell: it needs 10.2x against a')
L.append('bound of 4.94x.  E(F) grows linearly in F with slope 1 - share, where share')
L.append('is the group law\'s part of the index-calculus cost (0.47-0.72 here), so a')
L.append('cell is never unflippable in principle, only beyond the bound.')
L.append('')
L.append('CONTROLS.  IC1 stage closure 0/108 violations.  IC2 per-operation cost against')
L.append('row 8\'s own recorded rho runs, -0.72% to +0.19% at all 11 covered cells (a first')
L.append('frozen run failed this at -48% and was discarded, retained and re-run:')
L.append('ADDENDUM.md section 1).  IC3 reproduces the lab\'s g = 3 anchor to three')
L.append('decimals.  IC4 out-of-sample at g = 4: bound 2.767 against measured 2.313.')
L.append('IC0 blocked: the crate test build is killed for lack of memory on this host.')

with PdfPages(os.path.join(HERE, 'REPORT_phase1_superseded.pdf')) as pdf:
    page(pdf, 'Audit row 8, phase 1: a Cantor step at genus 6-10\nand the ceiling on a faster group law',
         '\n'.join(L))

    t = ['PER GROUP OPERATION, walk mix, 3 curves x 20000 ops, FPM_1 = mul + 10 inv', '',
         f"{'cell':11s}{'mul':>9s}{'inv':>7s}{'FPM_1':>9s}{'comp%':>7s}{'red%':>7s}"
         f"{'xgcd%':>7s}{'drem%':>7s}{'10i/FPM%':>10s}{'rit':>6s}", '-' * 80]
    for k in ['g3/p8209', 'g4/p8209', 'g6/p31', 'g6/p53', 'g6/p101', 'g6/p211',
              'g7/p17', 'g7/p31', 'g7/p53', 'g8/p11', 'g8/p17', 'g8/p31',
              'g10/p11', 'g10/p13']:
        v = bd['walk_add/' + k]; m, f = v['mul_total'], v['fpm_mid']
        t.append(f"{k:11s}{m:9.1f}{v['inv_total']:7.2f}{f:9.1f}"
                 f"{100*v['compose_mul']/m:7.1f}{100*v['reduce_mul']/m:7.1f}"
                 f"{100*v['xgcd_mul']/m:7.1f}{100*v['divrem_mul']/m:7.1f}"
                 f"{1000*v['inv_total']/f:10.1f}{v['reduce_iters']:6.2f}")
    t += ['', 'IC2 PROVENANCE: this harness against row 8\'s own recorded rho runs', '',
          f"{'cell':11s}{'recorded FPM_1':>16s}{'here':>10s}{'rel':>8s}", '-' * 46]
    for k, v in sorted(ic2.items()):
        t.append(f"{k:11s}{v['recorded_fpm_mid']:16.1f}{v['here_fpm_mid']:10.1f}"
                 f"{v['rel_err_fpm_mid']*100:+7.1f}%")
    t += ['', 'IC3 / IC4 ANCHOR: the two genera where a faster law exists (FastJ)', '',
          f"{'cell':11s}{'cantor':>9s}{'fastj':>9s}{'fallback':>10s}{'measured':>10s}"
          f"{'floor A':>9s}{'bound':>8s}", '-' * 68]
    for k in ['g3/p31', 'g3/p8209', 'g4/p31', 'g4/p8209']:
        v = anc[k]
        t.append(f"{k:11s}{v['cantor_fpm_mid']:9.1f}{v['fast_fpm_mid']:9.1f}"
                 f"{v['fallback_frac']*100:9.2f}%{v['measured_factor_fpm_mid']:10.3f}"
                 f"{bset[k]['B_A']:9.2f}{bset[k]['B']:8.2f}")
    page(pdf, 'The breakdown, and the controls', '\n'.join(t))

    t = ['THE BOUND AND THE PER-CELL VERDICT (PROTOCOL.md sections 6 and 7)', '',
         f"{'cell':11s}{'arm':16s}{'E rec':>8s}{'M':>7s}{'share':>7s}{'B_A':>6s}"
         f"{'B':>6s}{'E(B)':>8s}{'F need':>8s}  verdict", '-' * 92]
    for k in ['g6/p31', 'g8/p17', 'g6/p53', 'g7/p31', 'g6/p101', 'g7/p53',
              'g8/p31', 'g6/p211', 'g7/p17', 'g8/p11', 'g10/p11']:
        if k not in ver:
            continue
        c = ver[k]; fn = c['F_needed_to_flip']
        verdict = ('already at or above rho' if c['E_recorded'] >= 1
                   else ('CAN STILL FLIP' if c['can_flip'] else 'cannot flip'))
        t.append(f"{k:11s}{c['best_arm']:16s}{c['E_recorded']:8.4f}{c['M']:7.2f}"
                 f"{c['group_law_share']:7.2f}{c['B_A']:6.2f}{c['B']:6.2f}"
                 f"{c['E_at_B']:8.3f}{(('%.1f' % fn) if fn else '-'):>8s}  {verdict}")
    t += ['', 'WHAT THE BOUND DOES NOT COVER (frozen before the data):', '']
    for s in ['Neither floor is an information-theoretic lower bound; both are accounting '
              'floors. The claim is "no faster law in this family recovers more than B", '
              'not "no algorithm can".',
              'A change of polynomial-arithmetic method (Karatsuba, FFT, fast Euclidean) '
              'would change the floor itself.',
              'Batched inversion below one inversion per operation; at these genera it is '
              'worth at most 3.8-8.6% of FPM_1.',
              'A different walk: large steps, distinguished points, automorphisms.',
              'Repricing the index-calculus arm\'s own non-group-law work, which this '
              'bound holds fixed.',
              'Floor A assumes an explicit-formula law at genus g is no cheaper per '
              '(g+1)^2 than FastJ is at genus 3. That is an assumption, not a theorem, '
              'and it is the bound\'s main weakness.']:
        t += ['  - ' + l for l in textwrap.wrap(s, 86)]
    page(pdf, 'The bound, the verdicts, and what they do not cover', '\n'.join(t))

    fig = plt.figure(figsize=(11.69, 8.27))
    img = plt.imread(os.path.join(HERE, 'figure.png'))
    ax = fig.add_axes((0, 0, 1, 1)); ax.imshow(img); ax.axis('off')
    pdf.savefig(fig); plt.close(fig)
print('wrote REPORT_phase1_superseded.pdf (retracted rendering; see ADDENDUM.md section 19)')
