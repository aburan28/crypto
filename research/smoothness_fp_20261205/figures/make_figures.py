#!/usr/bin/env python3
"""Render the figures and the results tables for NOTE.md from the instrument's JSON records.

Rendering only: every number is read from records/*.json produced by the native crate.
Usage: make_figures.py records/surface_sections_seed20261205.json [records/surface_sections_seed20261206.json]
"""
import json, sys, os, hashlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
paths = sys.argv[1:]
runs = [json.load(open(p)) for p in paths]
main = runs[0]

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

# ---------- Figure 1: coverage vs classes, per p, arms ----------
fig, axes = plt.subplots(1, len(main["instances"]), figsize=(4.2 * len(main["instances"]), 3.6), sharey=False)
if len(main["instances"]) == 1:
    axes = [axes]
def style(name):
    if name == "sections_fibre0": return ("#1f4e79", "sections (fibre 0)", 1.8, 1.0)
    if name.startswith("random_"): return ("#9a9a9a", "random bases (%d arms)" % main["random_arms"], 0.8, 0.5)
    return ("#c0392b", "progression g..8g (control)", 1.4, 1.0)
for ax, inst in zip(axes, main["instances"]):
    N = inst["N"]
    seen = set()
    for arm in inst["arms"]:
        xs = [c["classes"] for c in arm["coverage"]]
        ys = [c["distinct"] / N for c in arm["coverage"]]
        col, lab, lw, al = style(arm["name"])
        ax.plot(xs, ys, marker="o" if not arm["name"].startswith("random_") else None, ms=4, lw=lw, alpha=al, color=col, label=None if lab in seen else lab, zorder=3 if arm["name"] == "sections_fibre0" else 2)
        seen.add(lab)
    exp = [c["random_expected_distinct"] / N for c in inst["arms"][0]["coverage"]]
    ax.plot(xs, exp, ls="--", lw=1, color="black", label="random expectation N(1-(1-1/N)^n)")
    ax.set_xscale("log")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"h<={c['height']}\n{c['classes']}" for c in inst["arms"][0]["coverage"]], fontsize=7)
    ax.minorticks_off()
    ax.set_ylim(0, 1.05)
    ax.set_title(f"p = {inst['p']}, N = {N}")
    ax.set_xlabel("section classes up to height h")
    ax.grid(alpha=0.3)
axes[0].set_ylabel("fraction of E(F_p) covered")
axes[0].legend(fontsize=7, loc="lower right")
fig.suptitle("Smooth set of the lift (images of the section classes on fibre 0): coverage against random bases and a progression control", fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "coverage.svg"))
fig.savefig(os.path.join(HERE, "coverage.png"), dpi=150)
plt.close(fig)

# ---------- Figure 2: joint collisions, chance vs observed vs tau prediction ----------
fig, ax = plt.subplots(figsize=(8.4, 3.8))
xt, obs, chance, pred, tags = [], [], [], [], []
for inst in main["instances"]:
    cl = inst["collision_locus"]
    for j in cl["joint"]:
        tags.append(f"p={inst['p']}\nt={j['t']}")
        obs.append(j["joint_pairs_observed"]); pred.append(j["predicted_from_tau_resolution"])
        fr = [f for f in inst["fibres"] if f.get("t") == j["t"] and not f.get("skipped")]
        chance.append(fr[0]["chance_expected_joint"] if fr else 0)
    pc = cl["tau_resolution"]["positive_control_fibre"]
    if pc and not pc.get("skipped"):
        tags.append(f"p={inst['p']}\nt*={pc['t']}")
        obs.append(pc["observed_joint_pairs"]); pred.append(pc["predicted_joint_pairs"]); chance.append(pc["chance_expected_joint"])
import numpy as np
x = np.arange(len(tags)); w = 0.27
ax.bar(x - w, [c for c in chance], w, color="#7f7f7f", label="chance (independent fibres)")
ax.bar(x, pred, w, color="#1f4e79", label="predicted from tangent cones of tau")
ax.bar(x + w, obs, w, color="#c0392b", label="observed")
ax.set_yscale("symlog", linthresh=1)
ax.set_xticks(x); ax.set_xticklabels(tags, fontsize=7)
ax.set_ylabel("joint collision pairs (fibre 0 and fibre t)")
ax.set_title("Collisions between sections on two fibres: chance vs tangent-cone prediction vs observed (t* = positive-control fibre)", fontsize=9)
ax.legend(fontsize=7); ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "joint_collisions.svg"))
fig.savefig(os.path.join(HERE, "joint_collisions.png"), dpi=150)
plt.close(fig)

# ---------- Figure 3: tau resolution: degree histogram and other-direction rationality ----------
fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
for inst in main["instances"]:
    tr = inst["collision_locus"]["tau_resolution"]
    hist = {int(k): v for k, v in tr["tau_degree_histogram"].items()}
    ks = sorted(hist)
    axes[0].plot(ks, [hist[k] for k in ks], marker=".", lw=1, label=f"p={inst['p']} ({tr['distinct_tau']} tau)")
axes[0].axvline(main["tau_dmax"], color="black", ls="--", lw=1, label="resolution cut (degree)")
axes[0].set_xlabel("degree of the difference section tau"); axes[0].set_ylabel("distinct tau among colliding pairs")
axes[0].set_title("Difference sections of colliding pairs, by degree", fontsize=9); axes[0].legend(fontsize=7); axes[0].grid(alpha=0.3)
ps = [inst["p"] for inst in main["instances"]]
rat = [inst["collision_locus"]["tau_resolution"]["other_directions_rational"] for inst in main["instances"]]
nonrat = [inst["collision_locus"]["tau_resolution"]["other_directions_nonrational"] for inst in main["instances"]]
hit = [inst["collision_locus"]["tau_resolution"]["other_fibres_hit_distinct"] for inst in main["instances"]]
xx = np.arange(len(ps))
axes[1].bar(xx - 0.2, rat, 0.4, color="#1f4e79", label="rational other O-directions")
axes[1].bar(xx + 0.2, nonrat, 0.4, color="#b0b0b0", label="non-rational (conjugate) directions")
for i, h in enumerate(hit):
    axes[1].text(xx[i] - 0.2, rat[i], f"{h} fibres", ha="center", va="bottom", fontsize=7)
axes[1].set_xticks(xx); axes[1].set_xticklabels([f"p={p}" for p in ps])
axes[1].set_ylabel("tangent-cone directions at O (resolved tau)"); axes[1].set_title("Where else a kernel element meets O", fontsize=9)
axes[1].legend(fontsize=7); axes[1].grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "tau_resolution.svg"))
fig.savefig(os.path.join(HERE, "tau_resolution.png"), dpi=150)
plt.close(fig)

# ---------- Figure 4: distribution over fibres of the predicted joint pairs ----------
fig, ax = plt.subplots(figsize=(8.4, 3.6))
ps = [inst["p"] for inst in main["instances"]]
keys = ["median", "q90", "q99", "max"]
cols = ["#b0b0b0", "#7f7f7f", "#1f4e79", "#c0392b"]
xx = np.arange(len(ps)); w = 0.18
for k, (key, col) in enumerate(zip(keys, cols)):
    vals = [inst["collision_locus"]["tau_resolution"]["predicted_joint_over_fibres"][key] for inst in main["instances"]]
    ax.bar(xx + (k - 1.5) * w, vals, w, color=col, label=key)
means = [inst["collision_locus"]["tau_resolution"]["predicted_joint_over_fibres"]["mean"] for inst in main["instances"]]
chances = []
for inst in main["instances"]:
    fr = [f for f in inst["fibres"] if f.get("t") == 1 and not f.get("skipped")]
    chances.append(fr[0]["chance_expected_joint"] if fr else float("nan"))
ax.plot(xx, means, "k_", ms=22, mew=2, label="mean over all fibres")
ax.plot(xx, chances, "kx", ms=8, label="chance expectation (t = 1)")
for i, inst in enumerate(main["instances"]):
    pj = inst["collision_locus"]["tau_resolution"]["predicted_joint_over_fibres"]
    ax.text(xx[i], 0.6, f"{100.0 * pj['zero'] / pj['fibres']:.0f}% of fibres: 0", ha="center", fontsize=7)
ax.set_yscale("symlog", linthresh=1)
ax.set_xticks(xx); ax.set_xticklabels([f"p={p}" for p in ps])
ax.set_ylabel("predicted joint pairs with fibre 0, per fibre")
ax.set_title("Joint collisions are blocks: distribution over all rational fibres of the predicted joint pairs (resolved tau)", fontsize=9)
ax.legend(fontsize=7, ncol=3); ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "joint_distribution.svg"))
fig.savefig(os.path.join(HERE, "joint_distribution.png"), dpi=150)
plt.close(fig)

# ---------- Results tables (Markdown) ----------
out = []
out.append(f"Records: " + ", ".join(f"`records/{os.path.basename(p)}` (sha256 `{sha(p)[:16]}...`)" for p in paths) + f". Enumeration: degree <= {main['dmax']}, height <= {main['hmax']}, tau resolved to degree <= {main['tau_dmax']}.")
out.append("")
out.append("**Table 1. Class enumeration (p-independent).** Classes by height against the `E_8` theta series `240 sigma_3(k)` (height 0 is the zero section).")
out.append("")
out.append("| height | classes | expected | match |")
out.append("|---|---|---|---|")
for h in sorted(main["classes_by_height"], key=int):
    c = main["classes_by_height"][h]; e = main["e8_theta_expected"][h]
    out.append(f"| {h} | {c} | {e} | {'yes' if c == e else 'NO'} |")
out.append("")
out.append("**Table 2. Exact checks per prime (seed " + str(main["seed"]) + ").** uniq = classes whose linear system has a one-dimensional kernel (rigidity); on-curve = predicted moving point lies on the class's curve, fibre 0 and fibres t = 1, 2, 3; identity = `sigma.sigma' = 1 + sigma.O + sigma'.O - <sigma,sigma'> = m_9(tau)` on every colliding pair; tc0 = resolved difference sections whose tangent cone at O contains the direction of fibre 0; lines = disjoint line pairs collide exactly at the fibre through their meeting point (fibre 0 / fibres t).")
out.append("")
out.append("| p | N | uniq ok/fail | on-curve fibre 0 ok/fail | on-curve fibres t ok/fail (skipped fibres) | assoc | identity ok/fail | tc0 ok/fail | lines ok/fail | wall s (not a benchmark) |")
out.append("|---|---|---|---|---|---|---|---|---|---|")
for inst in main["instances"]:
    cl = inst["collision_locus"]; tr = cl["tau_resolution"]
    fo = sum(f["on_curve_ok"] for f in inst["fibres"] if not f.get("skipped")); ff = sum(f["on_curve_fail"] for f in inst["fibres"] if not f.get("skipped"))
    sk = sum(1 for f in inst["fibres"] if f.get("skipped"))
    assoc = "/".join(f"{f['assoc_checks_ok']}of4" for f in inst["fibres"] if not f.get("skipped"))
    li = cl["lines"]
    out.append(f"| {inst['p']} | {inst['N']} | {inst['uniqueness_ok']}/{inst['uniqueness_fail']} | {inst['on_curve_ok_fibre0']}/{inst['on_curve_fail_fibre0']} | {fo}/{ff} ({sk}) | {assoc} | {cl['intersection_identity_ok']}/{cl['intersection_identity_fail']} | {tr['fibre0_in_tangent_cone_ok']}/{tr['fibre0_in_tangent_cone_fail']} | {li['fibre0_consistent']}+{li['fibre_t_consistent']}/{li['fibre0_inconsistent']+li['fibre_t_inconsistent']} | {inst['wall_seconds_not_a_benchmark']:.0f} |")
out.append("")
out.append("**Table 3. Coverage of E(F_p) by the lift's smooth set at height <= 8 (fibre 0) against controls.** distinct = distinct images among all 26,641 classes; random = mean, sd, min and max over the random-base arms and how many of them are at or above / at or below the section arm; uniform = `N(1-(1-1/N)^n)` (the arms are not independent uniform draws, so the random arms, not this formula, are the null).")
out.append("")
out.append("| p | N | sections distinct | random mean (sd) [min, max] | arms >= / <= sections | uniform formula | progression control | sections collision pairs / random mean |")
out.append("|---|---|---|---|---|---|---|---|")
for inst in main["instances"]:
    cs = inst["coverage_summary"]
    arms = {a["name"]: a for a in inst["arms"]}
    prog = arms["arith_progression_positive_control"]["coverage"][-1]["distinct"]
    out.append(f"| {inst['p']} | {inst['N']} | {cs['sections_distinct']} | {cs['random_mean']:.1f} ({cs['random_sd']:.1f}) [{cs['random_min']}, {cs['random_max']}] | {cs['random_arms_at_or_above_sections']} / {cs['random_arms_at_or_below_sections']} of {cs['random_arms']} | {cs['uniform_expected_distinct']:.1f} | {prog} | {cs['sections_collision_pairs']} / {cs['random_collision_pairs_mean']:.0f} |")
out.append("")
out.append("**Table 4. Collision locus on fibre 0 and joint collisions.** pairs = colliding pairs on fibre 0; tau = distinct difference sections among them (resolved = curve and tangent cone computed, degree <= cut); other rational / non-rational = tangent-cone directions at O other than fibre 0, summed over resolved tau; fibres hit = distinct rational fibres carrying at least one tau block; joint t=1,2,3 = observed / predicted / chance; t* = positive-control fibre with the largest predicted block: predicted / observed / chance.")
out.append("")
out.append("| p | pairs | tau distinct (resolved) | pairs resolved | other dirs rational / non-rational | fibres hit | joint t=1 | joint t=2 | joint t=3 | t*: predicted / observed / chance |")
out.append("|---|---|---|---|---|---|---|---|---|---|")
for inst in main["instances"]:
    cl = inst["collision_locus"]; tr = cl["tau_resolution"]
    js = {j["t"]: j for j in cl["joint"]}
    fr = {f["t"]: f for f in inst["fibres"]}
    def jcell(t):
        if t not in js: return "fibre skipped"
        return f"{js[t]['joint_pairs_observed']} / {js[t]['predicted_from_tau_resolution']} / {fr[t]['chance_expected_joint']:.1f}"
    pc = tr["positive_control_fibre"]
    pcs = "none" if not pc else (f"t={pc['t']} skipped" if pc.get("skipped") else f"t={pc['t']}: {pc['predicted_joint_pairs']} / {pc['observed_joint_pairs']} ({pc['observed_pairs_predicted_by_their_tau']} predicted, {pc['observed_pairs_resolved_not_predicted']} resolved-unpredicted, {pc['observed_pairs_tau_unresolved']} unresolved) / {pc['chance_expected_joint']:.1f}")
    out.append(f"| {inst['p']} | {cl['colliding_pairs_fibre0']} | {tr['distinct_tau']} ({tr['resolved']}) | {tr['pairs_resolved']} of {cl['colliding_pairs_fibre0']} | {tr['other_directions_rational']} / {tr['other_directions_nonrational']} | {tr['other_fibres_hit_distinct']} | {jcell(1)} | {jcell(2)} | {jcell(3)} | {pcs} |")
out.append("")
out.append("**Table 4b. Predicted joint collisions with fibre 0 over all p rational fibres t != 0 (resolved tau only).** The mean matches the chance expectation; the median is 0.")
out.append("")
out.append("| p | fibres | fibres with 0 | mean | median | q90 | q99 | max | chance expectation at t = 1 |")
out.append("|---|---|---|---|---|---|---|---|---|")
for inst in main["instances"]:
    pj = inst["collision_locus"]["tau_resolution"]["predicted_joint_over_fibres"]
    fr = {f["t"]: f for f in inst["fibres"]}
    ch = fr[1]["chance_expected_joint"] if 1 in fr and not fr[1].get("skipped") else float("nan")
    out.append(f"| {inst['p']} | {pj['fibres']} | {pj['zero']} | {pj['mean']:.1f} | {pj['median']} | {pj['q90']} | {pj['q99']} | {pj['max']} | {ch:.1f} |")
out.append("")
if len(runs) > 1:
    out.append("**Table 5. A/A second seed (" + str(runs[1]["seed"]) + "): exact checks and coverage.**")
    out.append("")
    out.append("| p | N | rigidity fail | on-curve fail (all fibres) | identity fail | tangent-cone fail | lines fail | sections distinct vs random mean (sd), arms >= / <= | joint t=1,2,3 observed (resolved pairs all predicted) | t*: predicted / observed (unresolved) |")
    out.append("|---|---|---|---|---|---|---|---|---|---|")
    for inst in runs[1]["instances"]:
        cl = inst["collision_locus"]; tr = cl["tau_resolution"]; li = cl["lines"]
        ff = inst["on_curve_fail_fibre0"] + sum(f["on_curve_fail"] for f in inst["fibres"] if not f.get("skipped"))
        cs = inst["coverage_summary"]
        jm = all(j["observed_pairs_not_predicted"] == 0 and j["observed_pairs_predicted_by_their_tau"] == j["predicted_from_tau_resolution"] for j in cl["joint"])
        pc = tr["positive_control_fibre"]
        pcs = "none" if not pc else ("skipped" if pc.get("skipped") else f"{pc['predicted_joint_pairs']} / {pc['observed_joint_pairs']} ({pc['observed_pairs_tau_unresolved']})" + ("" if pc["exact_match_on_resolved"] else " MISMATCH"))
        out.append(f"| {inst['p']} | {inst['N']} | {inst['uniqueness_fail']} | {ff} | {cl['intersection_identity_fail']} | {tr['fibre0_in_tangent_cone_fail']} | {li['fibre0_inconsistent']+li['fibre_t_inconsistent']} | {cs['sections_distinct']} vs {cs['random_mean']:.1f} ({cs['random_sd']:.1f}), {cs['random_arms_at_or_above_sections']} / {cs['random_arms_at_or_below_sections']} | {', '.join(str(j['joint_pairs_observed']) for j in cl['joint'])} ({'yes' if jm else 'NO'}) | {pcs} |")
    out.append("")
open(os.path.join(HERE, "RESULTS_TABLES.md"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
