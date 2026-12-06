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
colors = {"sections_fibre0": "#1f4e79", "random_A": "#7f7f7f", "random_B": "#b0b0b0", "arith_progression_positive_control": "#c0392b"}
labels = {"sections_fibre0": "sections (fibre 0)", "random_A": "random base A", "random_B": "random base B", "arith_progression_positive_control": "progression g..8g (control)"}
for ax, inst in zip(axes, main["instances"]):
    N = inst["N"]
    for arm in inst["arms"]:
        xs = [c["classes"] for c in arm["coverage"]]
        ys = [c["distinct"] / N for c in arm["coverage"]]
        ax.plot(xs, ys, marker="o", ms=4, lw=1.4, color=colors[arm["name"]], label=labels[arm["name"]])
    exp = [c["random_expected_distinct"] / N for c in inst["arms"][0]["coverage"]]
    ax.plot(xs, exp, ls="--", lw=1, color="black", label="random expectation N(1-(1-1/N)^n)")
    ax.set_xscale("log")
    ax.set_ylim(0, 1.05)
    ax.set_title(f"p = {inst['p']}, N = {N}")
    ax.set_xlabel("section classes (height <= 2, 4, 6, 8)")
    ax.grid(alpha=0.3)
axes[0].set_ylabel("fraction of E(F_p) covered")
axes[0].legend(fontsize=7, loc="lower right")
fig.suptitle("Smooth set of the rational-elliptic-surface lift: image coverage on fibre 0 vs controls", fontsize=10)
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
out.append("**Table 3. Coverage of E(F_p) by the lift's smooth set at height <= 8 (fibre 0) against controls.** distinct = distinct images among all classes; expected = `N(1-(1-1/N)^n)`.")
out.append("")
out.append("| p | N | classes | sections distinct | random A | random B | expected random | progression control |")
out.append("|---|---|---|---|---|---|---|---|")
for inst in main["instances"]:
    arms = {a["name"]: a for a in inst["arms"]}
    last = lambda a: arms[a]["coverage"][-1]
    out.append(f"| {inst['p']} | {inst['N']} | {last('sections_fibre0')['classes']} | {last('sections_fibre0')['distinct']} | {last('random_A')['distinct']} | {last('random_B')['distinct']} | {last('sections_fibre0')['random_expected_distinct']:.1f} | {last('arith_progression_positive_control')['distinct']} |")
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
    pcs = "none" if not pc else (f"t={pc['t']} skipped" if pc.get("skipped") else f"t={pc['t']}: {pc['predicted_joint_pairs']} / {pc['observed_joint_pairs']} / {pc['chance_expected_joint']:.1f}")
    out.append(f"| {inst['p']} | {cl['colliding_pairs_fibre0']} | {tr['distinct_tau']} ({tr['resolved']}) | {tr['pairs_resolved']} of {cl['colliding_pairs_fibre0']} | {tr['other_directions_rational']} / {tr['other_directions_nonrational']} | {tr['other_fibres_hit_distinct']} | {jcell(1)} | {jcell(2)} | {jcell(3)} | {pcs} |")
out.append("")
if len(runs) > 1:
    out.append("**Table 5. A/A second seed (" + str(runs[1]["seed"]) + "): exact checks and coverage.**")
    out.append("")
    out.append("| p | N | uniq fail | on-curve fail (all fibres) | identity fail | tc0 fail | lines fail | sections distinct / expected random | joint t=1,2,3 observed = predicted | t*: predicted / observed |")
    out.append("|---|---|---|---|---|---|---|---|---|---|")
    for inst in runs[1]["instances"]:
        cl = inst["collision_locus"]; tr = cl["tau_resolution"]; li = cl["lines"]
        ff = inst["on_curve_fail_fibre0"] + sum(f["on_curve_fail"] for f in inst["fibres"] if not f.get("skipped"))
        arms = {a["name"]: a for a in inst["arms"]}
        s = arms["sections_fibre0"]["coverage"][-1]
        jm = all(j["joint_pairs_observed"] == j["predicted_from_tau_resolution"] for j in cl["joint"])
        pc = tr["positive_control_fibre"]
        pcs = "none" if not pc else (f"skipped" if pc.get("skipped") else f"{pc['predicted_joint_pairs']} / {pc['observed_joint_pairs']}")
        out.append(f"| {inst['p']} | {inst['N']} | {inst['uniqueness_fail']} | {ff} | {cl['intersection_identity_fail']} | {tr['fibre0_in_tangent_cone_fail']} | {li['fibre0_inconsistent']+li['fibre_t_inconsistent']} | {s['distinct']} / {s['random_expected_distinct']:.1f} | {'yes' if jm else 'NO'} ({', '.join(str(j['joint_pairs_observed']) for j in cl['joint'])}) | {pcs} |")
    out.append("")
open(os.path.join(HERE, "RESULTS_TABLES.md"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
