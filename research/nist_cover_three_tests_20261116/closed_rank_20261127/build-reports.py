#!/usr/bin/env python3
"""Render recorded values only; no curve, group, polynomial or rank arithmetic."""
import json
import re
from pathlib import Path
import subprocess
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
plt.rcParams.update({'svg.fonttype': 'none', 'font.size': 10})

def plot(destination, labels, values, title, ylabel):
    fig, axis = plt.subplots(figsize=(6.6, 2.6), layout='constrained')
    bars = axis.bar(labels, values, color=['#315a8c', '#759ab5', '#54856d'][:len(labels)])
    if len(labels) <= 6:
        axis.bar_label(bars, padding=3)
    else:
        axis.tick_params(axis='x', labelrotation=60, labelsize=8)
    axis.set_ylabel(ylabel)
    axis.set_title(title, fontsize=11)
    axis.set_ylim(0, max(values, default=1)*1.22 or 1)
    for suffix in ('svg', 'pdf'):
        fig.savefig(destination.with_suffix('.'+suffix))
    plt.close(fig)

def pdf(source):
    subprocess.run(['pandoc', source.name, '--from', 'markdown+tex_math_dollars',
                    '--pdf-engine=pdflatex', '-V', 'colorlinks=true',
                    '-V', 'geometry:margin=0.65in', '-V', 'fontsize=10pt',
                    '--resource-path=.', '-o', source.with_suffix('.pdf').name],
                   cwd=source.parent, check=True)

attempts = {
    'pilot-v1': 'Fibre pilot recovered2 rational points over O and5 over signed old column0; original witnesses retained.',
    'full-v1': 'All226 signed target fibres completed in15 batches;652 rational curve points including all original226.',
    'sections-old-v1': 'Four native blocks recovered seven complete line sections on226 points; every block retained rank6.',
    'sections-lifted-v1': 'Eleven blocks covered212878 pair/tangent attempts on652 points; only the same seven sections, rank6.',
    'audit-old-v1': 'Strict build failed: missing iostream header. No mathematical worker ran. Original diagnostics retained.',
    'audit-old-v2': 'Corrected strict build and independent audit passed. Full rank108, auxiliary102, closed6, gain0.',
    'audit-lifted-v1': 'Independent audit of the lifted pool passed. Full rank108, auxiliary102, closed6, gain0.',
    'norms-v1': 'Strict build failed: audit::SSL/OpenSSL type ambiguity and misleading indentation. No mathematical worker ran.',
    'norms-v2': 'Both signed-norm domains passed. Old101926 pairs:7rows, rank6. Augmented369370 pairs:109rows including zero, full108, auxiliary102, closed6, gain0.',
    'trace-v1': 'Strict build failed: integer multiplication in a boolean condition under -Werror. No mathematical worker ran.',
    'trace-v2': 'Both domains passed at targets0,kappa,2kappa. Only the formal zero row at0; no quartet at2kappa. Closed rank6 in both modes; gain0.',
    'conics-v1': 'All64pencils completed on652points:41632candidate occurrences;21supported conics, exactly known line products; full108, auxiliary102, closed6, gain0. Repeated-line multiplicity control passed.',
    'fibre-conics-v1': 'Input-copy wrapper failed before any build or mathematical worker: a stray mode argument was passed to cp. Partial snapshot and full stderr retained.',
    'partial-v1': 'All212843distinct pair/tangent lines checked:212836at old support degree2,seven at degree4,none at degree3. No old flex. Hidden-support extraction and corruption controls pass;closed rank6.',
    'partial-audit-v1': 'Separate GMP prime-field arithmetic reproduces every ordered pair-line key,tangent contact and retained support. Geometry controls pass;closed rank6. This stage does not re-prove the parent elliptic map.',
    'graph-v1': 'Complete rational two-residual graph:106421new partial edges;106319rows peeled;102two-row core components. Full/auxiliary/closed ranks106427/106421/6,gain0. Eight graph fixtures match dense ranks;two invalid singleton witnesses reject.',
    'mixed-v1': 'All101926aggregate pairs and212842individual residual-image slots checked:101701distinct signed aggregate labels,zero cross-aliases. Disjoint-block ranks208128/208122/6are derived from the saved graph and private aggregate pivots;no giant dense matrix was formed. Cached/full map,membership and matrix controls pass.',
    'divided-v1': 'Strict build failed: unqualified helper SSL collides with the OpenSSL global typedef. No mathematical worker ran. Frozen source and diagnostics retained.',
    'divided-v2': 'All three denominators1,2,3pass:101926pairs and226checked divisions each;305103distinct xlabels,zero unequal-expression aliases and zero candidate rows. Actual augmented ranks108/102/6,gain0. Nonempty G,2Gfixture finds primitive(2,-1),rank1;three identity branches and all corruption controls pass.',
    'mixed-divided-v1': 'Both new divided families pass:203852pairs,203402distinct signed labels,212842individual residual-image slots,and zero cross-aliases. The full individual image stream matches mixed-v1. Derived disjoint-block ranks309829/309823/6,gain0;no giant dense matrix formed. All declared controls pass.',
    'expanded-conics-v1': 'First16new signed-fibre conic pencils pass on1434actual points:22944candidate occurrences,zero supported conics,computed ranks236/230/6,gain0. All31qualifying signed groups admit general-position anchors. Separate same-collector pencil finds one nonzero conic;21direct products span6;all controls pass.',
    'all-expanded-conics-v1': 'Wrapper failed during input copy before compiler or mathematical worker. A broad path-suffix replacement added an unintended third cp argument. Frozen partial snapshot and exact stderr retained;no scientific scan ran.',
}

figure_only = '--figure-only' in sys.argv[1:]
selected = set(sys.argv[1:]) - {'--figure-only'}
six_result = ROOT/'evidence/six-v1/calls/full/stdout.json'
six_exit = six_result.parent/'exit-code.txt'
if six_exit.exists() and six_exit.read_text().strip() == '0':
    six = json.loads(six_result.read_text())
    attempts['six-v1'] = (
        f"Pilot and full length-six workers passed. Full original225-column domain: "
        f"{six['unordered_triples']} triples;{six['distinct_nonzero_spanning_rows']} "
        f"nonzero spanning rows;closed rank{six['closed_rank']};gain{six['candidate_gain']}. "
        "Separate arithmetic and nonempty known-answer controls passed.")
fibre_result = ROOT/'evidence/fibre-conics-v2/calls/collect/stdout.json'
fibre_exit = fibre_result.parent/'exit-code.txt'
if fibre_exit.exists() and fibre_exit.read_text().strip() == '0':
    fibre = json.loads(fibre_result.read_text())
    attempts['fibre-conics-v2'] = (
        f"Fibre extension passed:{fibre['four_point_image_groups']} signed image groups;"
        f"{fibre['degenerate_image_groups_excluded']} degenerate groups excluded;"
        f"{fibre['pencil_count']} pencils;{fibre['candidate_occurrences']} candidate occurrences;"
        f"{fibre['supported_conics']} supported conics;closed rank{fibre['closed_rank']};"
        f"gain{fibre['candidate_gain']}. All declared controls passed.")
for anchor_attempt in ('anchors-v1','anchors-expanded-v1'):
    source=ROOT/'evidence'/anchor_attempt/'calls/scan/stdout.json'
    terminal=source.parent/'exit-code.txt'
    if terminal.exists() and terminal.read_text().strip()=='0':
        anchor=json.loads(source.read_text())
        attempts[anchor_attempt]=(
            f"Actual fibre expansion passed:{anchor['selected_sections']}selected sections,"
            f"{anchor['new_auxiliary_columns']}new auxiliary image columns,"
            f"{anchor['new_curve_points']}new rational curve points,"
            f"{anchor['expanded_curve_pool']}total curve points. "
            f"{anchor['signed_norm_pairs']}signed pairs yield"
            f"{anchor['distinct_norm_rows_including_zero']}necessary image rows;"
            f"computed full/auxiliary/closed ranks{anchor['full_rank']}/"
            f"{anchor['auxiliary_rank']}/{anchor['closed_rank']},gain{anchor['candidate_gain']}. "
            f"Reused{anchor.get('reused_fibres',0)}frozen complete fibres;"
            f"solved{anchor.get('freshly_solved_fibres',anchor['new_auxiliary_columns'])}fresh fibres. "
            "Both elliptic streams/joins,actual witness recovery and corruption controls pass.")
all_conics_source=ROOT/'evidence/all-expanded-conics-v2/calls/scan/stdout.json'
all_conics_exit=all_conics_source.parent/'exit-code.txt'
if all_conics_exit.exists() and all_conics_exit.read_text().strip()=='0':
    all_conics=json.loads(all_conics_source.read_text())
    attempts['all-expanded-conics-v2']=(
        f"Complete same-image four-subset family passes:"
        f"{all_conics['qualifying_groups']}signed groups,"
        f"{all_conics['combined_pencil_count']}total general-position pencils;"
        f"{all_conics['reused_pencils']}reused empty pencils and"
        f"{all_conics['pencil_count']}fresh scans. "
        f"{all_conics['combined_candidate_occurrences']}combined candidate occurrences,"
        f"{all_conics['supported_conics']}new supported conics;computed ranks"
        f"{all_conics['full_rank']}/{all_conics['auxiliary_rank']}/"
        f"{all_conics['closed_rank']},gain{all_conics['candidate_gain']}. All controls pass.")
mixed_sign_source=ROOT/'evidence/mixed-sign-conics-v1/calls/combine/stdout.json'
mixed_sign_exit=mixed_sign_source.parent/'exit-code.txt'
if mixed_sign_exit.exists() and mixed_sign_exit.read_text().strip()=='0':
    mixed_sign=json.loads(mixed_sign_source.read_text())
    attempts['mixed-sign-conics-v1']=(
        f"Native plan/batch/combine passes:{mixed_sign['mixed_sign_pencils']}new mixed-sign pencils,"
        f"{mixed_sign['batch_count']}complete batches,"
        f"{mixed_sign['same_sign_pencils_skipped']}completed same-sign cases skipped;"
        f"{mixed_sign['candidate_occurrences']}candidate occurrences,"
        f"{mixed_sign['supported_conics']}supported conics. Computed core ranks"
        f"{mixed_sign['core_full_rank']}/{mixed_sign['core_auxiliary_rank']}/"
        f"{mixed_sign['closed_rank']};restored full/auxiliary ranks"
        f"{mixed_sign['full_rank']}/{mixed_sign['auxiliary_rank']}derive by adding102private ranks. "
        "Coverage,replay,nonempty and corruption controls pass.")
balanced_source=ROOT/'evidence/expanded-balanced-v1/calls/scan/stdout.json'
balanced_exit=balanced_source.parent/'exit-code.txt'
if balanced_exit.exists() and balanced_exit.read_text().strip()=='0':
    balanced=json.loads(balanced_source.read_text())
    attempts['expanded-balanced-v1']=(
        "Expanded481-image bound passes:464166pairs at each new target0and2kappa;"
        f"{balanced['domains'][0]['distinct_rows_including_zero']}row at0and"
        f"{balanced['domains'][1]['distinct_rows_including_zero']}rows at2kappa. "
        "Zero patterns are formal;balanced conic pattern excluded at this domain. "
        f"Imported{balanced['imported_kappa_rows']}kappa rows without reenumeration. Computed core"
        f"{balanced['core_full_rank']}/{balanced['core_auxiliary_rank']}/{balanced['closed_rank']};"
        f"restored{balanced['full_rank']}/{balanced['auxiliary_rank']}counts derive by adding102private ranks. All controls pass.")
mixed_image_source=ROOT/'evidence/mixed-image-conics-v1/calls/combine/stdout.json'
if (mixed_image_source.parent/'exit-code.txt').exists() and (mixed_image_source.parent/'exit-code.txt').read_text().strip()=='0':
    mixed_image=json.loads(mixed_image_source.read_text())
    attempts['mixed-image-conics-v1']=(
        f"All{mixed_image['mixed_image_pencils']}mixed-image pencils pass:"
        f"{mixed_image['candidate_occurrences']}candidate occurrences,"
        f"{mixed_image['known_product_conics']}supported known products,"
        f"{mixed_image['additional_conics']}additional conics and"
        f"{mixed_image['independent_additional_rows']}independent added rows. "
        "Exact polynomial/parent-row certificates,coverage and replay controls pass. "
        f"Computed core{mixed_image['core_full_rank']}/{mixed_image['core_auxiliary_rank']}/"
        f"{mixed_image['closed_rank']};restored236/230counts derive by adding102private ranks. "
        "Separate numerical rank7control is excluded from actual data.")
full_image_source=ROOT/'evidence/full-image-bound-v1/calls/scan/stdout.json'
if (full_image_source.parent/'exit-code.txt').exists() and (full_image_source.parent/'exit-code.txt').read_text().strip()=='0':
    full_image=json.loads(full_image_source.read_text())
    attempts['full-image-bound-v1']=(
        "Complete685-image union passes with all460auxiliaries active. "
        +';'.join(f"target{d['target_multiple']}: {d['pairs']}pairs,"
                 f"{d['distinct_rows_including_zero']}rows" for d in full_image['domains'])+'. '
        f"Imported{full_image['imported_kappa_union_rows']}distinct kappa rows from both inventories;"
        f"{full_image['new_independent_rows']}new independent rows. Directly computed ranks"
        f"{full_image['full_rank']}/{full_image['auxiliary_rank']}/{full_image['closed_rank']};"
        "no private-block restoration formula used. Both group engines,joins,basis "
        "reconstruction and corruption controls pass. Separate numerical rank7control "
        "is excluded from actual data.")
extension_source=ROOT/'evidence/mixed-image-extension-v1/calls/combine/stdout.json'
if (extension_source.parent/'exit-code.txt').exists() and (extension_source.parent/'exit-code.txt').read_text().strip()=='0':
    extension=json.loads(extension_source.read_text())
    attempts['mixed-image-extension-v1']=(
        f"Complete old-pair strata for seeds 0,32,64,96 pass: {extension['raw_choices']} raw choices, "
        f"{extension['degenerate_choices']} degenerate, {extension['completed_choices_skipped']} completed "
        f"tuples skipped, {extension['excluded_image_choices']} image-pattern exclusions, "
        f"{extension['mixed_image_pencils']} new pencils. "
        f"{extension['candidate_occurrences']} candidate occurrences recover "
        f"{extension['known_product_conics']} distinct known products and "
        f"{extension['additional_conics']} additional conics. "
        "Native prior-plan binding, exact domain partition, geometry replay and parent-row "
        "certificates pass. Computed core "
        f"{extension['core_full_rank']}/{extension['core_auxiliary_rank']}/{extension['closed_rank']}; "
        f"restored full/auxiliary {extension['full_rank']}/{extension['auxiliary_rank']} are derived. "
        "Separate numerical rank-seven control is excluded from actual data.")
four_line_source=ROOT/'evidence/four-line-conics-v1/calls/combine/stdout.json'
if (four_line_source.parent/'exit-code.txt').exists() and (four_line_source.parent/'exit-code.txt').read_text().strip()=='0':
    four_line=json.loads(four_line_source.read_text())
    attempts['four-line-conics-v1']=(
        f"Product-free four-line selection completes {four_line['raw_choices']} raw choices: "
        f"{four_line['mixed_image_pencils']} admitted pencils, "
        f"{four_line['degenerate_choices']} degenerate and "
        f"{four_line['excluded_image_choices']} image-pattern exclusions. "
        f"{four_line['candidate_occurrences']} candidate occurrences yield "
        f"{four_line['supported_conics']} supported conics and "
        f"{four_line['independent_additional_rows']} independent added rows. "
        "Native incidence checks exclude every known line product; both completed plans "
        "bind 356 prior tuples and actual pencils repeat none. Full geometry collector, "
        "nonempty separate fixtures and final coverage/replay controls pass. Computed core "
        f"{four_line['core_full_rank']}/{four_line['core_auxiliary_rank']}/{four_line['closed_rank']}; "
        f"restored {four_line['full_rank']}/{four_line['auxiliary_rank']} counts are derived.")
tangent_source=ROOT/'evidence/tangent-conics-v1/calls/combine/stdout.json'
if (tangent_source.parent/'exit-code.txt').exists() and (tangent_source.parent/'exit-code.txt').read_text().strip()=='0':
    tangent=json.loads(tangent_source.read_text())
    attempts['tangent-conics-v1']=(
        f"Three-point/forced-tangent selection completes {tangent['raw_choices']} raw choices: "
        f"{tangent['tangent_pencils']} admitted pencils in {tangent['batch_count']} batches. "
        f"{tangent['candidate_occurrences']} candidate occurrences yield "
        f"{tangent['supported_conics']} supported conics and "
        f"{tangent['independent_additional_rows']} independent added rows. "
        f"All {tangent['forced_contact_candidates_verified']} forced second-coefficient parameters "
        "are checked. Separate same-collector product fixture is nonempty; its higher-contact "
        f"candidate has order {tangent['control_higher_contact_order']}. "
        "Four-constraint basis, local multiplicity, corrupted selector/support/row/origin and "
        "coverage controls pass. Computed core "
        f"{tangent['core_full_rank']}/{tangent['core_auxiliary_rank']}/{tangent['closed_rank']}; "
        f"restored {tangent['full_rank']}/{tangent['auxiliary_rank']} counts are derived. "
        "Separate numerical rank-seven control enters no actual matrix.")
bitangent_source=ROOT/'evidence/bitangent-conics-v1/calls/combine/stdout.json'
if (bitangent_source.parent/'exit-code.txt').exists() and (bitangent_source.parent/'exit-code.txt').read_text().strip()=='0':
    bitangent=json.loads(bitangent_source.read_text())
    attempts['bitangent-conics-v1']=(
        f"Two-point/bitangent selection completes {bitangent['raw_choices']} raw choices: "
        f"{bitangent['bitangent_pencils']} admitted pencils. "
        f"{bitangent['candidate_occurrences']} candidate occurrences yield "
        f"{bitangent['supported_conics']} supported conics and "
        f"{bitangent['independent_additional_rows']} independent added rows. "
        f"All {bitangent['forced_contact_candidates_verified']} higher-contact branches are checked. "
        "The same-collector known-line-square fixture recovers a nonzero row; its "
        f"higher-contact orders are {bitangent['control_higher_contact_orders']}. "
        "Both contact constraints, exact product exclusion, local multiplicities, "
        "selector/profile/origin/support/row and coverage controls pass. Computed core "
        f"{bitangent['core_full_rank']}/{bitangent['core_auxiliary_rank']}/{bitangent['closed_rank']}; "
        f"restored {bitangent['full_rank']}/{bitangent['auxiliary_rank']} counts are derived. "
        "Separate numerical rank-seven control enters no actual matrix.")
high_controls_source=ROOT/'evidence/high-contact-controls-v1/calls/preflight/stdout.json'
if (high_controls_source.parent/'exit-code.txt').exists() and (high_controls_source.parent/'exit-code.txt').read_text().strip()=='0':
    high_controls=json.loads(high_controls_source.read_text())
    attempts['high-contact-controls-v1']=(
        "Control-only preflight passes; no actual rank-search pencils ran. "
        f"Seed {high_controls['selected_seed']} provides a split tangent at old anchor "
        f"{high_controls['anchor']}. Separate pool expands to {high_controls['control_pool_size']} "
        f"points/{high_controls['control_columns']} columns, then restores exact 1434/481 subjects. "
        "Same-collector fixtures recover nonzero product rows with prescribed contacts three "
        "and four, matching tangent-plus-seed and twice-tangent decompositions. "
        f"Higher-contact parameter orders are {high_controls['fixtures'][0]['higher_contact_orders']} "
        f"and {high_controls['fixtures'][1]['higher_contact_orders']}. All geometry, group, basis, selector, "
        "support, row, factor and state-restoration controls pass. Fixture row rank two is "
        "control evidence only; no fixture row enters actual data. Actual core remains 134/128/6.")
high_scan_source=ROOT/'evidence/high-contact-scan-v1/calls/combine/stdout.json'
if (high_scan_source.parent/'exit-code.txt').exists() and (high_scan_source.parent/'exit-code.txt').read_text().strip()=='0':
    high_scan=json.loads(high_scan_source.read_text())
    attempts['high-contact-scan-v1']=(
        f"Actual higher-contact domain completes {high_scan['raw_choices']} raw choices: "
        f"{high_scan['pencil_count']} pencils, {high_scan['candidate_occurrences']} candidate occurrences, "
        f"{high_scan['contact_branches_verified']} contact branches. "
        f"{high_scan['supported_conics']} supported conics and "
        f"{high_scan['independent_additional_rows']} independent added rows. "
        "Every normalized parameter/order witness replays against the original homogeneous "
        "evaluator; full batch/branch coverage and all declared corruption controls pass. "
        "Control workspace restores exactly and contributes no actual row. Computed core "
        f"{high_scan['core_full_rank']}/{high_scan['core_auxiliary_rank']}/{high_scan['closed_rank']}; "
        f"restored {high_scan['full_rank']}/{high_scan['auxiliary_rank']} counts are derived. "
        "Contact-order histogram is retained in the synthesis with exact branch witnesses.")
shifted_failure=ROOT/'evidence/shifted-six-v1/calls/full/exit-code.txt'
if shifted_failure.exists():
    attempts['shifted-six-v1']=(
        "Strict native build passes; nonzero fixture and brute six-word controls pass before "
        "actual enumeration. Source review finds a hard-coded final reference-word label "
        "off by one column. The actual target calculation is correct. Native worker is "
        "intentionally interrupted by SIGTERM (exit 143); wrapper exits 1. Partial progress "
        "and source/input/binary receipts remain intact. No complete enumeration, final "
        "stream digest, final result or rank outcome is claimed from this attempt. "
        "The correction derives labels from verified reference images and checks them "
        "before enumeration; it runs in a fresh v2 snapshot.")
shifted_source=ROOT/'evidence/shifted-six-v2/calls/full/stdout.json'
if (shifted_source.parent/'exit-code.txt').exists() and (shifted_source.parent/'exit-code.txt').read_text().strip()=='0':
    shifted=json.loads(shifted_source.read_text())
    attempts['shifted-six-v2']=(
        f"Complete reference-shifted six-symbol necessary bound: {shifted['unordered_triples']} "
        f"unordered triples on {shifted['signed_alphabet']} symbols at target 2rho. "
        f"Both arithmetic streams and both joins agree. Retained distinct rows including "
        f"zero: {shifted['distinct_rows_including_zero']}; independent added rows: "
        f"{shifted['independent_added_rows']}. Full/auxiliary/closed ranks: "
        f"{shifted['full_rank']}/{shifted['auxiliary_rank']}/{shifted['closed_rank']}. "
        "Actual reference points 223,224,225 are freshly mapped and checked in both "
        "group implementations. Formal labels derive from those bindings and pass "
        "before enumeration. Nonempty fixture agrees with independent brute six-word "
        "enumeration; altered row, missing row/triple and changed orientation reject. "
        "Fixture rank one enters no actual data. This is a necessary image bound, "
        "not geometric principal-divisor or KM realization evidence.")
canonical_source=ROOT/'evidence/canonical-six-v1/calls/full/stdout.json'
if (canonical_source.parent/'exit-code.txt').exists() and (canonical_source.parent/'exit-code.txt').read_text().strip()=='0':
    canonical=json.loads(canonical_source.read_text())
    attempts['canonical-six-v1']=(
        f"Degree-six pole divisor H+2R has target kappa; H is the verified split canonical "
        f"section x=56 and R is original exceptional point 0 mapping to O. All "
        f"{canonical['unordered_triples']} shifted triples agree between named OpenSSL "
        f"and GMP; both joins agree on {canonical['distinct_rows_including_zero']} "
        f"distinct rows including zero. All seven original section rows are recovered; "
        f"independent additions: {canonical['independent_added_rows']}. Actual ranks are "
        f"{canonical['full_rank']}/{canonical['auxiliary_rank']}/{canonical['closed_rank']}. "
        "Exact line factor product, exceptional charts, derived formal labels, half-target, "
        "all word/row group sums, nonzero fixture/brute enumeration and corruption controls "
        "pass. No fixture enters actual data. The earlier kappa test covered four symbols; "
        "this completes the necessary six-symbol image condition in the fixed domain.")
exceptional_source=ROOT/'evidence/exceptional-conic-six-v1/calls/full/stdout.json'
if (exceptional_source.parent/'exit-code.txt').exists() and (exceptional_source.parent/'exit-code.txt').read_text().strip()=='0':
    exceptional=json.loads(exceptional_source.read_text())
    attempts['exceptional-conic-six-v1']=(
        f"Complete six-image necessary bound for conics tangent at exceptional R, using "
        f"RR divisor 2H-2R and target 2kappa. H is disjoint from smooth R; the two "
        f"conic local constraints have native rank {exceptional['conic_contact_constraint_rank']}. "
        f"All {exceptional['unordered_triples']} triples agree between GMP and named "
        f"OpenSSL. Both joins agree on {exceptional['distinct_rows_including_zero']} "
        f"rows including zero; independent additions {exceptional['independent_added_rows']}. "
        f"Actual full/auxiliary/closed ranks {exceptional['full_rank']}/"
        f"{exceptional['auxiliary_rank']}/{exceptional['closed_rank']}. No formal zero "
        "word is required or inserted for this divisor. Actual reference-sign corruption, "
        "nonzero fixture/brute enumeration and all row/triple/orientation controls pass. "
        "Fixtures enter no actual data. Individual rational images remain restricted to "
        "the frozen original signed domain; this does not exhaust other conics.")
trace3_source=ROOT/'evidence/three-trace-six-v1/calls/full/stdout.json'
if (trace3_source.parent/'exit-code.txt').exists() and (trace3_source.parent/'exit-code.txt').read_text().strip()=='0':
    triple_trace=json.loads(trace3_source.read_text())
    attempts['three-trace-six-v1']=(
        f"Three whole residual traces require six signed old images at target 3kappa. "
        f"All {triple_trace['unordered_triples']} triples agree between native GMP and "
        f"named OpenSSL; both joins agree on {triple_trace['distinct_rows_including_zero']} "
        f"rows, with no formal zero inserted. Full/auxiliary/closed ranks "
        f"{triple_trace['full_rank']}/{triple_trace['auxiliary_rank']}/{triple_trace['closed_rank']}. "
        "Three actual split sections have complete factor/map/trace checks. A separate "
        "nonzero G,G,-2G trace-closure fixture gives a rank-one coefficient row; its "
        "changed-anchor control rejects. Earlier nonzero fixture/brute six-word and "
        "row/triple/orientation controls also pass. No fixture enters actual data. "
        "Combined with the completed kappa six-symbol bound, all signed three-whole-trace "
        "closures add no rank in the original image domain. This does not bound cycles "
        "involving selected individual residual points or longer trace combinations.")
closed_residual_source=ROOT/'evidence/closed-residual-v1/calls/full/stdout.json'
if (closed_residual_source.parent/'exit-code.txt').exists() and (closed_residual_source.parent/'exit-code.txt').read_text().strip()=='0':
    closed_residual=json.loads(closed_residual_source.read_text())
    attempts['closed-residual-v1']=(
        f"Degree-five/six same-image residual bound: one reconstructed stream of "
        f"{closed_residual['pair_records_reconstructed_once']} pairs and "
        f"{closed_residual['query_records']} queries mP. Both arithmetic streams and "
        f"lookup/sorted joins agree. Raw matches by degree: "
        f"{[f['raw_matches'] for f in closed_residual['families']]}; distinct rows "
        f"{closed_residual['distinct_rows_including_zero']}; independent additions "
        f"{closed_residual['independent_added_rows']}. Actual ranks "
        f"{closed_residual['full_rank']}/{closed_residual['auxiliary_rank']}/{closed_residual['closed_rank']}. "
        "H/R map and factor bindings, all seven imported kappa rows and exact baseline "
        "representations pass. No old six-symbol enumeration runs. Public G/2G controls "
        f"find nonzero matches {closed_residual['nonzero_fixture_matches']} and identity-query "
        f"matches {closed_residual['identity_fixture_identity_matches']}; rank one, separate "
        "from actual data. Brute small-domain comparisons and all query/row/missing-data "
        "corruptions pass. Combining the earlier kappa bound covers residue degrees "
        "one through six for this one same-image residual pattern in the fixed domain.")
ramification_source=ROOT/'evidence/ramification-v1/calls/full/stdout.json'
if (ramification_source.parent/'exit-code.txt').exists() and (ramification_source.parent/'exit-code.txt').read_text().strip()=='0':
    ramification=json.loads(ramification_source.read_text())
    attempts['ramification-v1']=(
        "Actual differential ramification support: complete monic factorization has source "
        f"degrees {[b['source_degree'] for b in ramification['branches']]} with all multiplicities one "
        "and map indices two. All source-conjugate traces and the fresh quadratic-conjugate "
        "local lift pass. No infinity support; the two retained rational O-preimages have "
        "map index one. Actual polar rank three excludes a reflection with this specified "
        "axis; positive/conjugated/odd-perturbation fixtures and all corruption controls pass. "
        f"Ram-H is one independent actual row requiring {ramification['new_auxiliary_columns']} "
        f"fresh trace auxiliaries: direct ranks {ramification['full_rank']}/"
        f"{ramification['auxiliary_rank']}/{ramification['closed_rank']}. All 460 old auxiliaries "
        "remain active. The isolated numerical old-unit fixture reaches closed seven and "
        "fails the actual group-relation checks. No earlier enumeration rerun.")
ram_poles_source=ROOT/'evidence/ramification-poles-v1/calls/combine/stdout.json'
if (ram_poles_source.parent/'exit-code.txt').exists() and (ram_poles_source.parent/'exit-code.txt').read_text().strip()=='0':
    ram_poles=json.loads(ram_poles_source.read_text())
    ram_pole_families=[json.loads((ROOT/f'evidence/ramification-poles-v1/calls/family-{i}/stdout.json').read_text()) for i in range(3)]
    attempts['ramification-poles-v1']=(
        "Three individual ramification pole divisors H+2B1,H+2B2,H+Q have signed-distinct "
        "new targets after both-group reference/half checks. Each family examines "
        f"{ram_pole_families[0]['unordered_triples']} unordered signed triples with repeated slots; "
        "every shifted triple agrees in GMP/named OpenSSL and both joins give identical "
        "coefficient rows/minimal witnesses. Family row counts are "
        f"{ram_poles['family_row_counts']}; joint independent additions "
        f"{ram_poles['independent_added_rows']}, candidate ranks "
        f"{ram_poles['full_rank']}/{ram_poles['auxiliary_rank']}/{ram_poles['closed_rank']}. "
        "The actual 237/231/6 matrix retains all 688 columns and 463 auxiliaries. "
        "Nonempty auxiliary-reference/brute controls give full2/aux1/closed1; a numerical "
        "old-unit mutant gives closed2 and fails groups. All declared corruptions reject. "
        "Riemann--Roch L(H+Bi)=L(H) reduces partial new rational poles to the old "
        "canonical space; Q poles occur in conjugate pairs. Thus null full-pole bounds "
        "and the prior canonical bound cover these three complete spaces on old images. "
        "Any necessary candidate still requires actual RR/KM and separate replay.")
ram_mixed_source=ROOT/'evidence/ramification-mixed-pole-v1/calls/combine/stdout.json'
if (ram_mixed_source.parent/'exit-code.txt').exists() and (ram_mixed_source.parent/'exit-code.txt').read_text().strip()=='0':
    ram_mixed=json.loads(ram_mixed_source.read_text())
    ram_mixed_family=json.loads((ROOT/'evidence/ramification-mixed-pole-v1/calls/family-3/stdout.json').read_text())
    ram_mixed_plan=json.loads((ROOT/'evidence/ramification-mixed-pole-v1/calls/plan/stdout.json').read_text())
    attempts['ramification-mixed-pole-v1']=(
        "The remaining mixed pole class H+B1+B2 has target kappa+P1+P2=2kappa-TQ, "
        "new up to sign. Its full reference/half pass both group engines before allocation. "
        f"The sole new family examines {ram_mixed_family['unordered_triples']} unordered triples; "
        "both arithmetic streams and exact joins agree. New rows "
        f"{ram_mixed_family['distinct_rows_including_zero']}; four-case joint row counts "
        f"{ram_mixed['family_row_counts']}; ranks {ram_mixed['full_rank']}/"
        f"{ram_mixed['auxiliary_rank']}/{ram_mixed['closed_rank']}. "
        "Prior three receipts are imported and verified without enumeration. All688columns/463aux "
        "remain active. Native weighted-degree inventory proves exactly four effective Fp degree-two "
        "divisors supported on Ram; missing/duplicate cases reject. A two-signed-auxiliary fixture "
        "matches exhaustive words,full2/aux1/closed1; numerical old-unit closed2 fails groups. "
        "Old modes0/1/2 and all corruption controls reject. Riemann--Roch reduces incomplete "
        "new poles to the canonical space,so four nulls close this whole ramification-supported "
        "pole family on old zero images. Other pole classes and image domains remain open.")
theta_dir = ROOT/'evidence/theta-six-v1'
if (theta_dir/'exit-code.txt').is_file() and (theta_dir/'exit-code.txt').read_text().strip() == '0':
    theta = json.loads((theta_dir/'calls/full/stdout.json').read_text())
    attempts['theta-six-v1'] = (
        "For the P-192 kernel3 quartic, the sum required for a divisor in "
        "$|3\\theta|$ differs from both signs of all eight prior nonzero targets. "
        f"The two arithmetic streams agree on {theta['new_unordered_triples']:,} "
        "unordered triples. The grouped and indexed joins agree. "
        f"The joins produced {theta['distinct_weighted_rows']} distinct weighted rows. "
        f"Full, auxiliary and closed ranks are {theta['full_rank']}, "
        f"{theta['auxiliary_rank']} and {theta['closed_rank']}. "
        "The exhaustive small fixture has weighted rank two. The isolated "
        "unit row raises numerical rank but fails both elliptic checks. "
        "No fixture entered the actual matrix. No theta divisor was constructed. "
        "See [the native result](../../evidence/theta-six-v1/calls/full/stdout.json) "
        "and [protocol](../../THETA_SIX_PROTOCOL.md).")
if selected - attempts.keys():
    raise SystemExit('Unknown attempt selected')
for name, outcome in attempts.items():
    if figure_only:
        continue
    if selected and name not in selected:
        continue
    raw = ROOT/'evidence'/name
    destination = ROOT/'reports'/name
    destination.mkdir(parents=True, exist_ok=True)
    calls = sorted((raw/'calls').iterdir())
    if name in ('mixed-sign-conics-v1','mixed-image-conics-v1','mixed-image-extension-v1','four-line-conics-v1','tangent-conics-v1','bitangent-conics-v1','high-contact-scan-v1'):
        def call_order(call):
            if call.name=='build': return (0,0)
            if call.name=='plan': return (1,0)
            if call.name.startswith('batch-'): return (2,int(call.name.removeprefix('batch-')))
            return (3,0)
        calls.sort(key=call_order)
    if name in ('ramification-poles-v1','ramification-mixed-pole-v1','theta-six-v1'):
        def pole_call_order(call):
            if call.name=='build': return (0,0)
            if call.name=='plan': return (1,0)
            if call.name.startswith('family-'): return (2,int(call.name.removeprefix('family-')))
            return (3,0)
        calls.sort(key=pole_call_order)
    entries = []
    for call in calls:
        entries.append({'call': call.name,
                        'exit': int((call/'exit-code.txt').read_text()),
                        **json.loads(next(line for line in reversed((call/'cost.json').read_text().splitlines())
                                         if line.startswith('{"wall_seconds":')))})
    wrapper_lines = (raw/'wrapper-stderr-and-cost.txt').read_text().splitlines()
    cost_line = next(line for line in reversed(wrapper_lines) if line.startswith('{"wall_seconds":'))
    commit_file = raw/'source-commit.txt'
    records = {'attempt': name, 'calls': entries,
               'wrapper': json.loads(cost_line),
               'source_commit': commit_file.read_text().strip() if commit_file.exists()
               else 'not captured: wrapper failed before this stage'}
    (destination/'recorded-values.json').write_text(json.dumps(records, indent=2)+'\n')
    # Times are resource receipts; labels distinguish builds from mathematical workers.
    if len(entries) >= 2:
        plot(destination/'calls', [r['call'].replace('batch-', 'b') for r in entries],
             [r['wall_seconds'] for r in entries], f'{name}: one execution per call',
             'Recorded wall seconds')
    else:
        middle = 'Strict native build' if entries else 'Input copy'
        last = 'Build failure; no worker' if entries else 'Wrapper failure; no build or worker'
        dot = f'digraph G {{rankdir=LR;node[shape=box];a[label="Source snapshot"];b[label="{middle}"];c[label="{last}"];a->b->c;}}\n'
        (destination/'calls.dot').write_text(dot)
        for suffix in ('svg', 'pdf'):
            subprocess.run(['dot', '-T'+suffix, 'calls.dot', '-o', 'calls.'+suffix], cwd=destination, check=True)
    table = '\n'.join(f"|{r['call']}|{r['exit']}|{r['wall_seconds']}|" for r in entries)
    text = f'''# Native attempt {name}

{outcome} [pcc:unverified]

![Recorded calls for {name}. One execution each; no repeated-sample interval. Failed builds use a workflow diagram because no comparable mathematical executions exist.](calls.pdf)

| Call | Exit | Recorded wall seconds |
|---|---|---|
{table}

Complete wrapper: {records['wrapper']['wall_seconds']} wall seconds. These are
resource receipts, not performance comparisons. Host: Linux6.18.57 x86_64;
allowed CPU is in resource-envelope.txt when that stage was reached. Declared
limits:one CPU,1GiB address space,300s build and600s per native worker. No
random seeds or statistical sampling: fixed inputs and bounded deterministic
enumerations. Sample size is one execution per listed call. No timing spread
was measured.

Exact command/configuration: frozen source/run script and protocol under
../../evidence/{name}/source/. Source ancestor,when captured:

```
{records['source_commit']}
```

The manifest,when reached,identifies the frozen source, including uncommitted
changes at execution time. Available inputs,stdout,stderr,terminal exits,cost
receipts and subject hashes are under ../../evidence/{name}/. A pre-build
wrapper failure has no compiler,worker or later-stage sealing receipt.
See ../../REPORT.md for controls, domain limits, primary references,
interpretation and follow-up; no positive additional rank is established.
'''
    if name == 'theta-six-v1':
        text = f'''# P-192 theta characteristics on the fixed cover

{outcome} [pcc:unverified]

![Each call ran once. The table gives the recorded wall times.](calls.pdf)

| Call | Exit | Recorded wall seconds |
|---|---|---|
{table}

The wrapper took {records['wrapper']['wall_seconds']} seconds on Linux 6.18.64 x86_64.
The [resource limits](../../evidence/{name}/resource-envelope.txt) were one CPU,
1 GiB of virtual memory, 300 seconds for the build and 600 seconds per worker.
The inputs were fixed. A single execution gives no estimate of timing variation.

The [source snapshot](../../evidence/{name}/source/) is tied to commit

~~~
{records['source_commit']}
~~~

The [execution assessment](../../cards/CARD-p192-theta-six-20261215-1.assessment.yaml)
verified all eight output digests. The automated relay check flagged six lines
because the saved receipt sorts paths alphabetically, while the live log uses
the order in the task card. The original log matches the reconstructed live
output byte for byte. The assessment covers execution only.
See the [study report](../../REPORT.md) for the geometric scope and rank argument.
'''
    (destination/'REPORT.md').write_text(text)
    pdf(destination/'REPORT.md')

if 'high_controls' in globals():
    dot=(
        'digraph G {rankdir=LR;node[shape=box,fontname="Helvetica",fontsize=11];'
        f'a[label="Actual pool\\n{high_controls["actual_pool_size"]} points / '
        f'{high_controls["actual_working_columns"]} columns"];'
        f'b[label="Control workspace\\n{high_controls["control_pool_size"]} points / '
        f'{high_controls["control_columns"]} columns\\n3+1 and 4 fixtures"];'
        f'c[label="Exact restoration\\n{high_controls["actual_pool_size"]} points / '
        f'{high_controls["actual_working_columns"]} columns\\n0 fixture rows in actual data"];'
        'a->b;b->c[label="matching subject digest"];}'
    )
    (ROOT/'control-isolation.dot').write_text(dot+'\n')
    for suffix in ('svg','pdf'):
        subprocess.run(['dot','-T'+suffix,'control-isolation.dot','-o','control-isolation.'+suffix],cwd=ROOT,check=True)
if 'high_scan' in globals():
    histogram=high_scan['contact_histogram']
    (ROOT/'contact-orders.json').write_text(json.dumps({
        'source':'evidence/high-contact-scan-v1/calls/combine/stdout.json',
        'pencil_count':high_scan['pencil_count'],
        'verified_branches':high_scan['contact_branches_verified'],
        'fixture_rows_in_actual_matrix':high_scan['fixture_rows_entering_actual_matrix'],
        'histogram':histogram},indent=2)+'\n')
    plot(ROOT/'contact-orders',
         [f"{r['profile']}: {r['prescribed']} → {r['observed']}" for r in histogram],
         [r['count'] for r in histogram], 'First unfixed contact parameters: actual 512-pencil domain',
         'Verified branches (count)')

if 'shifted' in globals() and 'canonical' in globals():
    records=[{'divisor':'2E_ref','target':'2rho','source':'evidence/shifted-six-v2/calls/full/stdout.json','native':shifted},
             {'divisor':'H+2R','target':'kappa','source':'evidence/canonical-six-v1/calls/full/stdout.json','native':canonical}]
    if 'exceptional' in globals():
        records.append({'divisor':'2H-2R','target':'2kappa','source':'evidence/exceptional-conic-six-v1/calls/full/stdout.json','native':exceptional})
    (ROOT/'degree-six-values.json').write_text(json.dumps(records,indent=2)+'\n')
    dot='digraph G {rankdir=LR;node[shape=box,fontname="Helvetica",fontsize=11];'
    for i,record in enumerate(records):
        native=record['native']
        dot+=(f'a{i}[label="RR divisor {record["divisor"]}\\nImage target {record["target"]}"];'
              f'b{i}[label="{native["unordered_triples"]:,} shifted triples\\nTwo arithmetic engines / two joins"];'
              f'c{i}[label="{native["distinct_rows_including_zero"]} distinct rows incl. zero\\n'
              f'{native["independent_added_rows"]} independent additions\\nClosed rank {native["closed_rank"]}"];'
              f'a{i}->b{i}->c{i};')
    dot+='}'
    (ROOT/'degree-six.dot').write_text(dot+'\n')
    for suffix in ('svg','pdf'):
        subprocess.run(['dot','-T'+suffix,'degree-six.dot','-o','degree-six.'+suffix],cwd=ROOT,check=True)

if 'triple_trace' in globals():
    (ROOT/'three-trace-values.json').write_text(json.dumps({
        'new_source':'evidence/three-trace-six-v1/calls/full/stdout.json',
        'new_result':triple_trace,
        'imported_kappa_source':'evidence/canonical-six-v1/calls/full/stdout.json',
        'imported_kappa_result':canonical,
        'sign_reduction':'sum(s_i*T_i)=0 implies six signed anchor images sum to (sum s_i)*kappa; sum s_i is +/-1 or +/-3'},indent=2)+'\n')
    dot=('digraph G {rankdir=LR;node[shape=box,fontname="Helvetica",fontsize=11];'
         'a[label="Three whole traces\\nT_i = kappa - A_i - B_i"];'
         'b[label="Signed closure\\ns_i = +1 or -1"];'
         f'c[label="All signs equal: +/-3kappa\\n{triple_trace["unordered_triples"]:,} triples\\n{triple_trace["distinct_rows_including_zero"]} rows"];'
         f'd[label="Mixed signs: +/-kappa\\nPrior complete six-symbol bound\\n{canonical["distinct_rows_including_zero"]} known rows incl. zero"];'
         f'e[label="No independent added row\\nClosed rank {triple_trace["closed_rank"]} on original 225 columns"];'
         'a->b;b->c;b->d;c->e;d->e;}')
    (ROOT/'three-trace.dot').write_text(dot+'\n')
    for suffix in ('svg','pdf'):
        subprocess.run(['dot','-T'+suffix,'three-trace.dot','-o','three-trace.'+suffix],cwd=ROOT,check=True)

if 'closed_residual' in globals():
    (ROOT/'closed-residual-values.json').write_text(json.dumps({
        'new_source':'evidence/closed-residual-v1/calls/full/stdout.json','new_result':closed_residual,
        'prior_source':'evidence/canonical-six-v1/calls/full/stdout.json',
        'prior_kappa_rows':canonical['distinct_rows_including_zero'],
        'derived_low_degree_reduction':'A+B+mP is a signed word of length<=6 for m=1..4; pad by O'},indent=2)+'\n')
    dot=('digraph G {rankdir=LR;node[shape=box,fontname="Helvetica",fontsize=11];'
         'a[label="Two old image slots A,B\\nSame-image residual trace mP"];'
         'b[label="m=1..4: reuse kappa six-word bound\\n7 known rows; original span"];'
         f'c[label="m=5,6: shared {closed_residual["pair_records_reconstructed_once"]:,} pairs\\n{closed_residual["query_records"]} signed multiple queries\\n0 matches in each degree"];'
         f'd[label="Closed rank {closed_residual["closed_rank"]}\\nAll admissible single-point\\nresidue degrees 1..6 covered"];'
         'a->b;a->c;b->d;c->d;}')
    (ROOT/'closed-residual.dot').write_text(dot+'\n')
    for suffix in ('svg','pdf'):
        subprocess.run(['dot','-T'+suffix,'closed-residual.dot','-o','closed-residual.'+suffix],cwd=ROOT,check=True)

if 'ramification' in globals():
    (ROOT/'ramification-values.json').write_text(json.dumps({
        'source':'evidence/ramification-v1/calls/full/stdout.json',
        'native':ramification,
        'interpretation':'Ramification line support and actual principal Ram-H row; only specified-axis involution tested'},indent=2)+'\n')
    dot=('digraph G {rankdir=LR;node[shape=box,fontname="Helvetica",fontsize=11];'
         'a[label="Exact pullback differential\\nRam = C intersect L\\nTotal geometric degree 4"];'
         'b[label="Two rational points\\nOne quadratic conjugate pair\\nEach local map index 2"];'
         'c[label="Three rational image traces\\nWeighted sum = kappa\\nAll three need fresh auxiliaries"];'
         f'd[label="Actual Ram-H row\\nFull {ramification["full_rank"]}; auxiliary {ramification["auxiliary_rank"]}\\nClosed rank {ramification["closed_rank"]}"];'
         'e[label="4 x 3 restricted polars\\nRank 3: no center\\nOnly this axis classified"];'
         'f[label="Two retained points over O\\nMap index 1; poles (-2,-3)"];'
         'a->b;b->c;c->d;a->e;a->f;}')
    (ROOT/'ramification.dot').write_text(dot+'\n')
    for suffix in ('svg','pdf'):
        subprocess.run(['dot','-T'+suffix,'ramification.dot','-o','ramification.'+suffix],cwd=ROOT,check=True)

if 'ram_poles' in globals():
    (ROOT/'ramification-poles-values.json').write_text(json.dumps({
        'source':'evidence/ramification-poles-v1/calls/combine/stdout.json',
        'native':ram_poles,'families':ram_pole_families,
        'scope':'Full poles use six old image slots; Riemann--Roch reduces partial poles to L(H); candidate rows need geometry'},indent=2)+'\n')
    dot=('digraph G {rankdir=TB;node[shape=box,fontname="Helvetica",fontsize=11];'
         'a[label="Individual ramification components\\n2B1, 2B2, Q\\nD = H + component; degree 6"];'
         'b[label="Three different image targets\\nDistinct from completed targets up to sign\\nFull reference and half checked in two groups"];'
         'd[label="Full poles: six old image slots\\nPartial poles: L(H+Bi) = L(H)\\nReuse the canonical rank-six bound"];')
    for i,record in enumerate(ram_pole_families):
        dot+=(f'c{i}[label="{record["divisor"]}\\n{record["unordered_triples"]:,} shifted triples\\n'
              f'{record["distinct_rows_including_zero"]} candidate rows"];b->c{i};c{i}->d;')
    dot+=(f'e[label="Joint necessary-candidate ranks\\n{ram_poles["full_rank"]} full / {ram_poles["auxiliary_rank"]} auxiliary / {ram_poles["closed_rank"]} closed\\n'
          f'Actual baseline stays 237 / 231 / 6"];a->b;d->e;}}')
    (ROOT/'ramification-poles.dot').write_text(dot+'\n')
    for suffix in ('svg','pdf'):
        subprocess.run(['dot','-T'+suffix,'ramification-poles.dot','-o','ramification-poles.'+suffix],cwd=ROOT,check=True)

if 'ram_mixed' in globals():
    (ROOT/'ramification-degree-two-values.json').write_text(json.dumps({
        'new_source':'evidence/ramification-mixed-pole-v1/calls/family-3/stdout.json',
        'native_new':ram_mixed_family,'native_inventory':ram_mixed_plan['degree_two_support_inventory'],
        'joint_source':'evidence/ramification-mixed-pole-v1/calls/combine/stdout.json',
        'native_joint':ram_mixed,
        'reused_sources':[f'evidence/ramification-poles-v1/calls/family-{i}/stdout.json' for i in range(3)],
        'scope':'All effective Fp degree2Z supportedRam, D=H+Z; old individual zero images; incomplete poles reduceL(H)'},indent=2)+'\n')
    dot=('digraph G {rankdir=TB;node[shape=box,fontname="Helvetica",fontsize=11];'
         'a[label="Ram has closed degrees 1,1,2\\nNative weighted-degree inventory\\n2B1 / 2B2 / Q / B1+B2"];'
         'b[label="Prior three cases: reused receipts\\nH+2B1 / H+2B2 / H+Q\\nNo enumeration repeated"];'
         f'c[label="New H+B1+B2 only\\n{ram_mixed_family["unordered_triples"]:,} shifted triples\\n'
         f'{ram_mixed_family["distinct_rows_including_zero"]} candidate rows"];'
         f'd[label="Joint row counts {ram_mixed["family_row_counts"]}\\nAll 688 columns / 463 auxiliaries\\n'
         f'Ranks {ram_mixed["full_rank"]} / {ram_mixed["auxiliary_rank"]} / {ram_mixed["closed_rank"]}"];'
         'e[label="Riemann-Roch: partial poles reduce L(H)\\nPrior canonical bound applies\\nThis degree-two ramification-supported family closed"];'
         'a->b;a->c;b->d;c->d;d->e;}')
    (ROOT/'ramification-degree-two.dot').write_text(dot+'\n')
    for suffix in ('svg','pdf'):
        subprocess.run(['dot','-T'+suffix,'ramification-degree-two.dot','-o','ramification-degree-two.'+suffix],cwd=ROOT,check=True)

old = json.loads((ROOT/'evidence/norms-v2/calls/old/stdout.json').read_text())
aug = json.loads((ROOT/'evidence/norms-v2/calls/augmented/stdout.json').read_text())
metrics = ('full_rank','auxiliary_rank','closed_rank')
cases = [('Norm225',old),('Norm429',aug)]
for label, relative in [('Trace429','trace-v2/calls/augmented'),
                        ('Conic64','conics-v1/calls/collect'),
                        ('Fibre conics','fibre-conics-v2/calls/collect'),
                        ('Six225','six-v1/calls/full'),
                        ('Partial','partial-v1/calls/collect'),
                        ('Residual graph','graph-v1/calls/collect'),
                        ('Mixed (derived)','mixed-v1/calls/scan'),
                        ('Divided','divided-v2/calls/scan'),
                        ('Mixed /2,/3','mixed-divided-v1/calls/scan'),
                        ('Anchor16','anchors-v1/calls/scan'),
                        ('Anchor256','anchors-expanded-v1/calls/scan'),
                        ('Conic16','expanded-conics-v1/calls/scan'),
                        ('Fibre-all','all-expanded-conics-v2/calls/scan'),
                        ('Mixed sign*','mixed-sign-conics-v1/calls/combine'),
                        ('Balanced*','expanded-balanced-v1/calls/scan'),
                        ('Mixed image*','mixed-image-conics-v1/calls/combine'),
                        ('Union685','full-image-bound-v1/calls/scan'),
                        ('Old-pair*','mixed-image-extension-v1/calls/combine'),
                        ('Four-line*','four-line-conics-v1/calls/combine'),
                        ('Tangent*','tangent-conics-v1/calls/combine'),
                        ('Bitangent*','bitangent-conics-v1/calls/combine'),
                        ('Higher contact*','high-contact-scan-v1/calls/combine'),
                        ('2Eref six','shifted-six-v2/calls/full'),
                        ('H+2R six','canonical-six-v1/calls/full'),
                        ('2H-2R six','exceptional-conic-six-v1/calls/full'),
                        ('Three traces','three-trace-six-v1/calls/full'),
                        ('Closed m5/m6','closed-residual-v1/calls/full'),
                        ('Ramification','ramification-v1/calls/full'),
                        ('Ram poles','ramification-poles-v1/calls/combine'),
                        ('Ram mixed','ramification-mixed-pole-v1/calls/combine'),
                        ('Theta six','theta-six-v1/calls/full')]:
    source = ROOT/'evidence'/relative/'stdout.json'
    terminal = source.parent/'exit-code.txt'
    if terminal.exists() and terminal.read_text().strip() == '0':
        record=json.loads(source.read_text())
        if label == 'Theta six' and ('theta-six-v1' not in attempts or record['distinct_weighted_rows']):
            continue  # Image candidates must pass geometric verification before plotting.
        if label in ('Ram poles','Ram mixed') and record['distinct_candidate_rows']!=0:
            continue  # Required geometric realization precedes actual-rank plotting.
        if label in ('Mixed (derived)','Mixed /2,/3'):
            record={key:record['combined_'+key] for key in metrics}
        cases.append((label,record))
data = {label:{k:record[k] for k in metrics} for label,record in cases}
for label,record in cases:
    if record.get('restored_ranks_are_derived'):
        data[label].update({key:record[key] for key in
                            ('restored_ranks_are_derived','core_full_rank','core_auxiliary_rank')})
(ROOT/'rank-values.json').write_text(json.dumps(data, indent=2)+'\n')
fig, (axis,closed_axis) = plt.subplots(2,1,figsize=(9,5.2),sharex=True,
                                     gridspec_kw={'height_ratios':[2,1]},layout='constrained')
for position, key in enumerate(metrics[:2]):
    x = [i+(position-.5)*.36 for i in range(len(cases))]
    values=[record[key] for _,record in cases]
    bars=axis.bar(x,values,width=.33,label=key.replace('_',' '))
    axis.bar_label(bars,labels=[str(v) if 0<v<1000 else '' for v in values],padding=2+8*position,fontsize=6.5)
    for at,value in zip(x,values):
        if not value:
            axis.text(at,.9,'0',ha='center',va='bottom',fontsize=7)
axis.set_yscale('log')
axis.set_ylim(.7,max(record['full_rank'] for _,record in cases)*8)
axis.set_ylabel('Full / auxiliary rank (log scale)')
axis.legend(loc='upper left',bbox_to_anchor=(0,1.25),ncol=2,fontsize=9)
closed_values=[record['closed_rank'] for _,record in cases]
bars=closed_axis.bar(range(len(cases)),closed_values,width=.55,color='#54856d')
closed_axis.bar_label(bars,padding=2,fontsize=8)
closed_axis.set_ylim(0,max(closed_values)*1.5)
closed_axis.set_ylabel('Closed rank')
closed_axis.set_xticks(range(len(cases)),[label for label,_ in cases])
closed_axis.tick_params(axis='x',labelsize=7,labelrotation=55)
for label in closed_axis.get_xticklabels(): label.set_ha('right')
for suffix in ('svg','pdf'):
    fig.savefig(ROOT/('ranks.'+suffix))
plt.close(fig)
pdf(ROOT/'REPORT.md')
for svg in [ROOT/'ranks.svg', ROOT/'control-isolation.svg', ROOT/'contact-orders.svg', *([ROOT/'degree-six.svg'] if (ROOT/'degree-six.svg').exists() else []), *([ROOT/'three-trace.svg'] if (ROOT/'three-trace.svg').exists() else []), *([ROOT/'closed-residual.svg'] if (ROOT/'closed-residual.svg').exists() else []), *([ROOT/'ramification.svg'] if (ROOT/'ramification.svg').exists() else []), *([ROOT/'ramification-poles.svg'] if (ROOT/'ramification-poles.svg').exists() else []), *([ROOT/'ramification-degree-two.svg'] if (ROOT/'ramification-degree-two.svg').exists() else []), *(ROOT/'reports').glob('*/calls.svg')]:
    svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')

# Compact only the editable rank SVG; source values and all sealed evidence stay exact.
rank_svg=ROOT/'ranks.svg'
s=rank_svg.read_text()
s=re.sub(r'<!--.*?-->','',s,flags=re.S)
s=re.sub(r'>\s+<','><',s)
s=re.sub(r'(?<![A-Za-z0-9_])(-?\d+\.\d{4,})',
         lambda m:format(float(m.group()),'.2f').rstrip('0').rstrip('.'),s)
refs=set(re.findall(r'(?:url\(#|href="#)([^)" ]+)',s))
s=re.sub(r' id="([^"]+)"',lambda m:m.group() if m[1] in refs else '',s)
s=re.sub(r'style="([^"]*)"',lambda m:'style="'+re.sub(r'\s*([:;])\s*',r'\1',m[1])+'"',s)
s=re.sub(r"font-family:'DejaVu Sans'[^;\"]*", "font-family:'DejaVu Sans',sans-serif",s)
rank_svg.write_text(s.rstrip()+'\n')
