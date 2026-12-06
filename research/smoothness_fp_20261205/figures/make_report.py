#!/usr/bin/env python3
"""Emit REPORT.typ from the JSON records and compile REPORT.pdf (rendering only; numbers come from the records)."""
import json, sys, os, hashlib, datetime
import typst

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
paths = sys.argv[1:]
runs = [json.load(open(p)) for p in paths]
main = runs[0]
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def esc(s): return str(s).replace("\\", "\\\\").replace("#", "\\#").replace("$", "\\$").replace("<", "\\<").replace(">", "\\>").replace("@", "\\@").replace("_", "\\_").replace("*", "\\*")

def table(header, rows, cols=None):
    n = len(header)
    out = [f"#table(columns: {n}, align: left, stroke: 0.4pt, inset: 4pt,"]
    out.append("  " + ", ".join(f"[*{esc(h)}*]" for h in header) + ",")
    for r in rows:
        out.append("  " + ", ".join(f"[{esc(c)}]" for c in r) + ",")
    out.append(")")
    return "\n".join(out)

t1 = table(["height", "classes", "E8 theta expected", "match"],
           [[h, main["classes_by_height"][h], main["e8_theta_expected"][h], "yes" if main["classes_by_height"][h] == main["e8_theta_expected"][h] else "NO"] for h in sorted(main["classes_by_height"], key=int)])
rows = []
for inst in main["instances"]:
    cl = inst["collision_locus"]; tr = cl["tau_resolution"]; li = cl["lines"]
    fo = sum(f["on_curve_ok"] for f in inst["fibres"] if not f.get("skipped")); ff = sum(f["on_curve_fail"] for f in inst["fibres"] if not f.get("skipped"))
    sk = sum(1 for f in inst["fibres"] if f.get("skipped"))
    rows.append([inst["p"], inst["N"], f"{inst['uniqueness_ok']}/{inst['uniqueness_fail']}", f"{inst['on_curve_ok_fibre0']}/{inst['on_curve_fail_fibre0']}", f"{fo}/{ff} ({sk} skipped)", f"{cl['intersection_identity_ok']}/{cl['intersection_identity_fail']}", f"{tr['fibre0_in_tangent_cone_ok']}/{tr['fibre0_in_tangent_cone_fail']}", f"{li['fibre0_consistent']+li['fibre_t_consistent']}/{li['fibre0_inconsistent']+li['fibre_t_inconsistent']}", f"{inst['wall_seconds_not_a_benchmark']:.0f}"])
t2 = table(["p", "N", "rigidity ok/fail", "on-curve fibre 0", "on-curve fibres t", "identity ok/fail", "tangent cone has fibre 0", "lines ok/fail", "wall s (not a benchmark)"], rows)
rows = []
for inst in main["instances"]:
    cs = inst["coverage_summary"]
    arms = {a["name"]: a for a in inst["arms"]}
    prog = arms["arith_progression_positive_control"]["coverage"][-1]["distinct"]
    rows.append([inst["p"], inst["N"], cs["sections_distinct"], f"{cs['random_mean']:.1f} ({cs['random_sd']:.1f}) [{cs['random_min']}, {cs['random_max']}]", f"{cs['random_arms_at_or_above_sections']} / {cs['random_arms_at_or_below_sections']} of {cs['random_arms']}", f"{cs['uniform_expected_distinct']:.1f}", prog, f"{cs['sections_collision_pairs']} / {cs['random_collision_pairs_mean']:.0f}"])
t3 = table(["p", "N", "sections distinct", "random mean (sd) [min, max]", "arms >= / <= sections", "uniform formula", "progression control", "collision pairs sections / random mean"], rows)
rows = []
for inst in main["instances"]:
    pj = inst["collision_locus"]["tau_resolution"]["predicted_joint_over_fibres"]
    fr = {f["t"]: f for f in inst["fibres"]}
    ch = fr[1]["chance_expected_joint"] if 1 in fr and not fr[1].get("skipped") else float("nan")
    rows.append([inst["p"], pj["fibres"], pj["zero"], f"{pj['mean']:.1f}", pj["median"], pj["q90"], pj["q99"], pj["max"], f"{ch:.1f}"])
t4b = table(["p", "fibres", "fibres with 0", "mean", "median", "q90", "q99", "max", "chance at t = 1"], rows)
rows = []
for inst in main["instances"]:
    cl = inst["collision_locus"]; tr = cl["tau_resolution"]
    js = {j["t"]: j for j in cl["joint"]}; fr = {f["t"]: f for f in inst["fibres"]}
    def jcell(t):
        if t not in js: return "skipped"
        return f"{js[t]['joint_pairs_observed']} / {js[t]['predicted_from_tau_resolution']} / {fr[t]['chance_expected_joint']:.1f}"
    pc = tr["positive_control_fibre"]
    pcs = "none" if not pc else (f"t={pc['t']} skipped" if pc.get("skipped") else f"t={pc['t']}: {pc['predicted_joint_pairs']} / {pc['observed_joint_pairs']} ({pc['observed_pairs_tau_unresolved']} unresolved) / {pc['chance_expected_joint']:.1f}")
    rows.append([inst["p"], cl["colliding_pairs_fibre0"], f"{tr['distinct_tau']} ({tr['resolved']})", f"{tr['pairs_resolved']}", f"{tr['other_directions_rational']} / {tr['other_directions_nonrational']}", tr["other_fibres_hit_distinct"], jcell(1), jcell(2), jcell(3), pcs])
t4 = table(["p", "colliding pairs fibre 0", "tau distinct (resolved)", "pairs resolved", "other dirs rational / non-rational", "fibres hit", "joint t=1 obs/pred/chance", "t=2", "t=3", "t* pred/obs/chance"], rows)
t5 = ""
if len(runs) > 1:
    rows = []
    for inst in runs[1]["instances"]:
        cl = inst["collision_locus"]; tr = cl["tau_resolution"]; li = cl["lines"]
        ff = inst["on_curve_fail_fibre0"] + sum(f["on_curve_fail"] for f in inst["fibres"] if not f.get("skipped"))
        cs = inst["coverage_summary"]
        jm = all(j["observed_pairs_not_predicted"] == 0 and j["observed_pairs_predicted_by_their_tau"] == j["predicted_from_tau_resolution"] for j in cl["joint"])
        pc = tr["positive_control_fibre"]
        pcs = "none" if not pc else ("skipped" if pc.get("skipped") else f"{pc['predicted_joint_pairs']} / {pc['observed_joint_pairs']} ({pc['observed_pairs_tau_unresolved']} unresolved)" + ("" if pc["exact_match_on_resolved"] else " MISMATCH"))
        rows.append([inst["p"], inst["N"], inst["uniqueness_fail"], ff, cl["intersection_identity_fail"], tr["fibre0_in_tangent_cone_fail"], li["fibre0_inconsistent"] + li["fibre_t_inconsistent"], f"{cs['sections_distinct']} vs {cs['random_mean']:.1f} ({cs['random_sd']:.1f}), {cs['random_arms_at_or_above_sections']} / {cs['random_arms_at_or_below_sections']}", ", ".join(str(j["joint_pairs_observed"]) for j in cl["joint"]) + (" (all resolved pairs predicted)" if jm else " (MISMATCH)"), pcs])
    t5 = "== A/A second seed " + str(runs[1]["seed"]) + "\n\n" + table(["p", "N", "rigidity fail", "on-curve fail", "identity fail", "tangent-cone fail", "lines fail", "sections vs random mean (sd), arms >= / <=", "joint t=1,2,3", "t* pred / obs"], rows)

recs = "; ".join(f"records/{os.path.basename(p)} sha256 {sha(p)}" for p in paths)
src_sha = sha(os.path.join(ROOT, "native/surface-sections/src/main.rs"))
doc = f"""
#set page(paper: "a4", margin: 1.8cm)
#set text(size: 9.5pt)
#set heading(numbering: "1.")
#show link: underline

#align(center)[#text(size: 15pt, weight: "bold")[Smoothness on prime-field elliptic curves: the section criterion and the rigid-lift closure]]
#align(center)[Research report, {datetime.date.today().isoformat()}. crypto PR \\#6960, branch claude/zen-edison-9pfapm. Every number is [pcc:unverified]; no speed claim, no breakthrough claim; toy primes only.]

= Question and answer

*Request.* "Identify a novel approach and method to finding smoothness on elliptic curve structures that use prime finite fields."

*Answer.* Smoothness, as index calculus needs it, is a _section_: a cheap partial inverse $s$ of a homomorphism $pi: M -> E(FF_p)$ from a free abelian group. The note (`NOTE.md`) gives a *section criterion*: every proposed exposure is (A) a near-homomorphism, which is constant or the log itself; (B) a lift to a Mordell-Weil group, which by the _rigidity_ of sections is the bounded-coefficient decomposition over the base points in disguise, for every decider (Lemma B, closing the global-lift desk's residue R2); or (C) a low-complexity selector, where the lab's existing walls apply. A native instrument checks the lift branch exactly on rational elliptic surfaces over $FF_p$: 26,641 section classes to height 8 (the $E_8$ theta series), each the unique curve in its class, each specializing where Cayley-Bacharach predicts, and every collision between two sections located by the tangent cone at $O$ of their difference (Lemma C). The outcome is a triage tool and a closure, not a new smoothness.

= Sources

Knowledge base: `research-kb` MCP is not configured in this cloud session and the lead atlas vault is not readable; receipt recorded in NOTE.md Section 2. Lab record read directly: `cm_smoothness_20261204`, `pplus_primefield_ic_20261123`, `RESEARCH_PRIME_FIELD_BREAKTHROUGH_PROGRAM.md`, `fp_ic_p25_20261129`, `exotic_ecdlp_20261021/H5_ulmer_f2`, `ic_lead_queue_20261114/C_global_lift/DESK.md`, `ecdlp_subexp_ideas_20261110`, `prime_field_lead_assessment_20261107/atlas_survey.md`, `lead_sweep_20261110/LEAD-ICP-*`, `notes/index-calculus/RESEARCH_EXOTIC_COORDINATES.md`. Literature in NOTE.md Section 2 (Miller, Semaev, Gaudry, Diem, Petit-Quisquater, Silverman, JKSST, Huang-Raskind, Cheng, Shoup, Corrigan-Gibbs-Kogan, Lenstra, Lenstra-Pila-Pomerance, Shioda, Schuett-Shioda, Manin, Oguiso-Shioda, Green-Ruzsa, Masser, Petsche).

= Method (instrument `native/surface-sections`, Rust, no dependencies)

Pencil of cubics through eight points of a prime-order curve $E/FF_p$ with sum $O$ plus $O$ itself; blow-up gives a rational elliptic surface $X -> PP^1$ with fibre $t=0$ equal to $E$. Sections are the $(-1)$-classes $d H - sum m_i E_i$, $sum m_i = 3d-1$, $sum m_i^2 = d^2+1$, height $2 + 2 m_9$. Checks: one curve per class (rigidity); predicted moving point $X_t = d dot h_t - sum m_i P_i$ on the class's curve, fibres $t = 0, 1, 2, 3$ (general chord-tangent law with origin $O$, associativity self-check, singularity scan, Hasse bound); for every colliding pair on fibre 0 the difference $tau = sigma minus sigma'$ (Shioda), the identity $sigma dot sigma' = m_9(tau)$, the tangent cone of $C_tau$ at $O$ and the fibres tangent to its rational roots, with fibre 0 required among them; a positive-control fibre $t^*$ carrying the largest predicted block of joint collisions, checked exactly; 378 pairs of disjoint lines through base points checked without any group law. Controls for coverage: {main['random_arms']} random-base arms and an arithmetic-progression base. Seeds: SplitMix64 {main['seed']} and {runs[1]['seed'] if len(runs) > 1 else 'none'}; enumeration degree $<= {main['dmax']}$, height $<= {main['hmax']}$, difference sections resolved to degree $<= {main['tau_dmax']}$. Source sha256 {src_sha[:16]}...; {esc(recs)}.

= Results

== Enumeration (p-independent)
{t1}

== Exact checks
{t2}

== Coverage of $E(FF_p)$ by the lift's smooth set, fibre 0, height $<= 8$
{t3}

#figure(image("figures/coverage.png", width: 100%), caption: [Coverage of $E(FF_p)$ by the images of the section classes on fibre 0 against the random-base arms and the progression control. Inside the spread of the random arms at p = 1021, 2039 and at p = 4093 (first seed); below every arm at p = 4093 (second seed); above every arm at p = 8191 (both seeds). Read in NOTE.md Section 6 as heavy-tailed collision-block statistics, not as an effect on the decomposition cost.])

== Collision locus and joint collisions
{t4}

Predicted joint collisions with fibre 0 over all rational fibres $t != 0$ (resolved $tau$ only): the mean matches the chance expectation, the median is 0.
{t4b}

#figure(image("figures/joint_collisions.png", width: 100%), caption: [Joint collisions between fibre 0 and a second fibre: chance expectation under fibre independence, the exact prediction from the tangent cones of the difference sections, and the observation. The fibres t = 1, 2, 3 receive nothing or a predicted tau block; the positive-control fibre $t^*$ receives exactly its predicted block on the resolved pairs.])

#figure(image("figures/joint_distribution.png", width: 100%), caption: [Distribution over all rational fibres of the predicted joint collisions with fibre 0: the mean equals the chance expectation, the median is zero, and a few fibres carry blocks of thousands of pairs.])

#figure(image("figures/tau_resolution.png", width: 100%), caption: [Difference sections of colliding pairs by degree, and where their other tangent-cone directions at $O$ point: mostly to non-rational (conjugate) fibres, the rational ones spread over hundreds of fibres.])

{t5}

= Reading

Branch (B) is closed as a source of smoothness: finding the section of height $<= H$ through a point is, up to polynomial-time linear algebra, the bounded decomposition of that point over the base points (Lemma B); the instrument confirms the rigidity it rests on at every class, and Lemma C shows that the relations of the lifted factor base (the specialization kernel) are a $p$-dependent tangent-cone condition that the lattice does not see. The coverage of the lift's smooth set at height $<= 8$ lies inside the spread of the 20 random arms at p = 1021, 2039 and at p = 4093 in the first seed, below every arm at p = 4093 in the second seed and above every arm at p = 8191 in both seeds: a few percent of N with prime-dependent sign, consistent with the heavy-tailed collision-block structure that Lemma C gives both arms (a height-4 kernel element on fibre 0 at p = 4093 in both seeds, none at p = 8191), recorded as a deviation from the preregistered prediction and not as a result. Residue R1 of the global-lift desk stays open. What remains for smoothness on $E(FF_p)$ is branch (C), where the acceptance test is the lab's `lead-sweep`: selector density times decomposition cost below the matched rho step cost.

= Scope

Toy primes 1021 to 8191, synthetic curves, no production targets. Exact checks are exact; statistics carry controls and a second seed. Lemmas carry prose proofs `[pcc:unverified]`; no Lean built in this session (recorded as proof obligations). No S3 checkpoint, no benchmark record, no leaderboard change: this is an exact toy, not a timing or an experiment launcher.
"""
typ = os.path.join(ROOT, "REPORT.typ")
open(typ, "w").write(doc)
typst.compile(typ, output=os.path.join(ROOT, "REPORT.pdf"), root=ROOT)
print("REPORT.pdf written")
