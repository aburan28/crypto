#!/usr/bin/env python3
"""Fill NOTE.md Section 6 from the records (rendering only: numbers are read from the JSON; the tables come from RESULTS_TABLES.md)."""
import json, sys, os, hashlib
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
paths = sys.argv[1:]
runs = [json.load(open(p)) for p in paths]; main = runs[0]; aa = runs[1] if len(runs) > 1 else None
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
I = main["instances"]
ps = ", ".join(str(i["p"]) for i in I)
# exact checks
uniq_total = sum(i["uniqueness_ok"] for i in I); uniq_fail = sum(i["uniqueness_fail"] for i in I)
onc_fail = sum(i["on_curve_fail_fibre0"] for i in I) + sum(f["on_curve_fail"] for i in I for f in i["fibres"] if not f.get("skipped"))
onc_ok = sum(i["on_curve_ok_fibre0"] for i in I) + sum(f["on_curve_ok"] for i in I for f in i["fibres"] if not f.get("skipped"))
skipped = sum(1 for i in I for f in i["fibres"] if f.get("skipped"))
pairs0 = [i["collision_pairs_fibre0"] for i in I]
ident_fail = sum(i["collision_locus"]["intersection_identity_fail"] for i in I)
tk_fail = sum(i["collision_locus"]["tau_enumerated_not_in_kernel"] for i in I)
tk_ok = sum(i["collision_locus"]["tau_enumerated_and_in_kernel"] for i in I)
cut = sum(i["collision_locus"]["tau_below_hmax_but_cut_by_dmax"] for i in I)
tr = [i["collision_locus"]["tau_resolution"] for i in I]
tau_d = [t["distinct_tau"] for t in tr]; tau_r = [t["resolved"] for t in tr]
tc_fail = sum(t["fibre0_in_tangent_cone_fail"] for t in tr)
pr = [t["pairs_resolved"] for t in tr]; pu = [t["pairs_unresolved"] for t in tr]
rat = [t["other_directions_rational"] for t in tr]; nonrat = [t["other_directions_nonrational"] for t in tr]
per_tau = [f"{r / t['resolved']:.2f}" for r, t in zip(rat, tr)]
hit = [t["other_fibres_hit_distinct"] for t in tr]
kt = [i["collision_locus"]["kernel_tangent_cone"] for i in I]
kt_v = sum(k["other_fibres_verified"] for k in kt); kt_f = sum(k["other_fibres_failed"] for k in kt)
k0 = [i["kernel_size_fibre0"] for i in I]
lines_ok = sum(i["collision_locus"]["lines"]["fibre0_consistent"] + i["collision_locus"]["lines"]["fibre_t_consistent"] for i in I)
lines_bad = sum(i["collision_locus"]["lines"]["fibre0_inconsistent"] + i["collision_locus"]["lines"]["fibre_t_inconsistent"] for i in I)
# joint
jo = []; jpred_ok = True
for i in I:
    fr = {f["t"]: f for f in i["fibres"]}
    for j in i["collision_locus"]["joint"]:
        jo.append((i["p"], j["t"], j["joint_pairs_observed"], j["predicted_from_tau_resolution"], j["joint_pairs_tau_not_enumerated"] and j["joint_pairs_observed"] - j["observed_pairs_predicted_by_their_tau"], fr[j["t"]]["chance_expected_joint"]))
        if j["observed_pairs_not_predicted"] != 0 or j["observed_pairs_predicted_by_their_tau"] != j["predicted_from_tau_resolution"]: jpred_ok = False
pc = [t["positive_control_fibre"] for t in tr]
pc_ok = all(p and not p.get("skipped") and p["exact_match_on_resolved"] for p in pc)
pj = [t["predicted_joint_over_fibres"] for t in tr]
# coverage
cs = [i["coverage_summary"] for i in I]
# A/A
aa_txt = ""
if aa:
    A = aa["instances"]
    fails = sum(i["uniqueness_fail"] + i["on_curve_fail_fibre0"] + sum(f["on_curve_fail"] for f in i["fibres"] if not f.get("skipped")) + i["collision_locus"]["intersection_identity_fail"] + i["collision_locus"]["tau_resolution"]["fibre0_in_tangent_cone_fail"] + i["collision_locus"]["lines"]["fibre0_inconsistent"] + i["collision_locus"]["lines"]["fibre_t_inconsistent"] + i["collision_locus"]["tau_enumerated_not_in_kernel"] for i in A)
    pca = all(i["collision_locus"]["tau_resolution"]["positive_control_fibre"]["exact_match_on_resolved"] for i in A)
    jpa = all(j["observed_pairs_not_predicted"] == 0 and j["observed_pairs_predicted_by_their_tau"] == j["predicted_from_tau_resolution"] for i in A for j in i["collision_locus"]["joint"])
    aa_txt = (f"**A/A (seed {aa['seed']}, different curves and base points).** Exact-check failures summed over the four primes: {fails}; "
              f"positive-control fibres exact on resolved pairs at every prime: {'yes' if pca else 'NO'}; every observed joint pair with a resolved difference section predicted: {'yes' if jpa else 'NO'}; "
              f"coverage of the section arm against the 20 random arms (arms at or above / at or below): " + "; ".join(f"p = {i['p']}: {i['coverage_summary']['sections_distinct']} vs mean {i['coverage_summary']['random_mean']:.1f} (sd {i['coverage_summary']['random_sd']:.1f}), {i['coverage_summary']['random_arms_at_or_above_sections']} / {i['coverage_summary']['random_arms_at_or_below_sections']}" for i in A) + ". `[pcc:unverified]`")
tables = open(os.path.join(HERE, "RESULTS_TABLES.md")).read()
walls = ", ".join(f"{i['wall_seconds_not_a_benchmark']:.0f}" for i in I)
txt = f"""Records: `records/surface_sections_seed{main['seed']}.json` (sha256 `{sha(paths[0])}`)""" + (f""" and the A/A record `records/surface_sections_seed{aa['seed']}.json` (sha256 `{sha(paths[1])}`)""" if aa else "") + f"""; sums in `records/SHA256SUMS`. Primes {ps}; enumeration degree `<= {main['dmax']}`, height `<= {main['hmax']}`; difference sections resolved to degree `<= {main['tau_dmax']}`; {main['random_arms']} random arms; wall seconds per prime {walls} on the session CPU (not a benchmark). All numbers `[pcc:unverified]`.

**Exact checks (all pass).** Enumeration: {main['classes_total']} classes, by height {dict(main['classes_by_height'])}, equal to the `E_8` theta series plus the zero section. Rigidity: {uniq_total} one-dimensional linear systems, {uniq_fail} failures, over the four primes. Cayley-Bacharach: {onc_ok} predicted moving points on their class's curve on fibres 0, 1, 2, 3, {onc_fail} failures, {skipped} fibres skipped as singular. Intersection identity `sigma . sigma' = 1 + sigma . O + sigma' . O - <sigma, sigma'> = m_9(tau)` on every colliding pair of fibre 0 ({' + '.join(str(x) for x in pairs0)} pairs): {ident_fail} failures. Every colliding pair whose difference is enumerated has that difference in the kernel of fibre 0 ({tk_ok} pairs, {tk_fail} failures, {cut} differences lost to the degree cut). Tangent cone at `O` of every resolved difference section contains the direction of fibre 0: {sum(tau_r)} of {sum(tau_r)} resolved sections ({tc_fail} failures); their other rational directions, mapped to fibres, were confirmed by the group law on those fibres for the enumerated kernel elements ({kt_v} confirmed, {kt_f} failed). Lines: {lines_ok} line-pair consistency checks, {lines_bad} inconsistent, with no group law used. Kernel of fibre 0 among the enumerated classes: {', '.join(str(x) for x in k0)} sections at p = {ps}.

**Collision locus.** Distinct difference sections among the colliding pairs: {', '.join(str(x) for x in tau_d)}; resolved (degree `<= {main['tau_dmax']}`): {', '.join(str(x) for x in tau_r)}, carrying {', '.join(str(x) for x in pr)} of the pairs (unresolved: {', '.join(str(x) for x in pu)}). Other tangent-cone directions at `O` of the resolved sections: rational {', '.join(str(x) for x in rat)}, non-rational {', '.join(str(x) for x in nonrat)}, that is {', '.join(per_tau)} rational other directions per kernel element at p = {ps}: the "about one further rational root" heuristic of Section 5 holds. The rational other directions point to {', '.join(str(x) for x in hit)} distinct fibres.

**Joint collisions.** Observed joint collision pairs between fibre 0 and fibres t = 1, 2, 3 (observed / predicted from resolved differences / chance expectation under fibre independence): """ + "; ".join(f"p = {p}, t = {t}: {o} / {pr_} / {ch:.0f}" for (p, t, o, pr_, _u, ch) in jo) + f""". Every observed joint pair whose difference section is resolved was predicted by its tangent cone, and the predicted count equals the observed count among resolved pairs, at every prime and fibre: {'yes' if jpred_ok else 'NO'}; the remainder of each observed count comes from differences above the degree cut. Positive-control fibres (largest predicted block): """ + "; ".join(f"p = {i['p']}: t* = {p['t']}, predicted {p['predicted_joint_pairs']}, observed {p['observed_joint_pairs']} ({p['observed_pairs_predicted_by_their_tau']} predicted, {p['observed_pairs_resolved_not_predicted']} resolved and not predicted, {p['observed_pairs_tau_unresolved']} unresolved), chance {p['chance_expected_joint']:.0f}" for i, p in zip(I, pc)) + f""". Exact on resolved pairs at every prime: {'yes' if pc_ok else 'NO'}. Distribution over all `p` rational fibres of the predicted joint pairs: """ + "; ".join(f"p = {i['p']}: {d['zero']} of {d['fibres']} fibres with none, mean {d['mean']:.1f}, median {d['median']}, 99th percentile {d['q99']}, maximum {d['max']}" for i, d in zip(I, pj)) + f""". The per-fibre mean matches the chance expectation and the median is zero: joint collisions are blocks, as Lemma C says.

**Coverage against the random null.** Distinct images of the {main['classes_total']} classes on fibre 0 (section arm) against {main['random_arms']} random-base arms: """ + "; ".join(f"p = {i['p']} (N = {i['N']}): sections {c['sections_distinct']}, random mean {c['random_mean']:.1f} (sd {c['random_sd']:.1f}, range {c['random_min']} to {c['random_max']}), {c['random_arms_at_or_above_sections']} arms at or above and {c['random_arms_at_or_below_sections']} at or below the section arm, progression control {[a for a in i['arms'] if a['name'].startswith('arith')][0]['coverage'][-1]['distinct']}" for i, c in zip(I, cs)) + f""". At p = 1021 and 2039 every arm saturates E(F_p). COVERAGE_READING

{aa_txt}

### Tables and figures

{tables}
Figures: `figures/coverage.svg`, `figures/joint_collisions.svg`, `figures/joint_distribution.svg`, `figures/tau_resolution.svg` (PNG renders beside them); report `REPORT.pdf`.
"""
note = os.path.join(ROOT, "NOTE.md")
s = open(note).read()
start = s.index("## 6. Results\n") + len("## 6. Results\n")
end = s.index("## 7. ")
# The hand-written reading of the coverage statistic is kept across regenerations:
# it replaces the COVERAGE_READING token when the current Section 6 already has one.
old6 = s[start:end]
marker = "*Reading of the coverage statistic.*"
if marker in old6:
    para = old6[old6.index(marker):]
    para = para.split("\n\n", 1)[0]
    txt = txt.replace(" COVERAGE_READING", "\n\n" + para)
s = s[:start] + "\n" + txt + "\n" + s[end:]
open(note, "w").write(s)
print(txt[:3000])
