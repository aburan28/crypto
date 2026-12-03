#!/usr/bin/env python3
"""Render recorded native statistics; no research computation or experiments."""
import json
import pathlib
import sys
root = pathlib.Path(sys.argv[1])
s = json.loads((root / "summary.json").read_text())
models = ["E maximal", "C nonmaximal", "E isomorphism"]
methods = ["rho.negation", "bsgs.prime_mont4_v1", "ic.generic_signed_2sum_v1"]
short = ["rho", "BSGS", "bounded IC"]
groups = {x["key"]: x for x in s["groups"]}
text = ["\\begin{center}\\begin{tabular}{llrrrr}\\toprule Model & Method & Recovered & Calls & Group ops median & ms median (L0)\\\\\\midrule"]
for m in range(3):
    for method, name in zip(methods, short):
        row = groups[f"solve/{method}/model{m}"]
        text.append(f'{models[m]} & {name} & {row["recovered"]} & {row["n"]} & {row["native_group_additions_plus_doublings"]["median"]:,.1f} & {row["wall_ms_L0_unadmitted"]["median"]:.3f} \\\\')
text.append("\\bottomrule\\end{tabular}\\end{center}")
text.append(f'The full panel retains {s["raw_rows"]:,} raw rows, {s["total_solver_calls_including_warmup_AA"]:,} solver calls, {s["native_recovered_including_warmup_AA"]:,} native recoveries, {s["scalar_batches_including_warmup"]:,} scalar batches and {s["scalar_multiplications_including_warmup"]:,} scalar executions, including warmup and A/A. Independent replay status and exact counts are in the archived replay receipt.')
(root / "observations.tex").write_text("\n".join(text)+"\n")
ids = json.loads((root / "curve-identities.json").read_text())
md = ["# Completed 40-bit crossing and endpoint diagnostics", "", "Prime End-conductor ratio **841409508619 (40 bits)**. Actual quotient, three forward images and three normalized dual compositions pass independent PARI checks. Original80-bit evaluated crossing remains open. [pcc:unverified]", "", "The figures and PDF use native Rust summary.json; analysis source/lock and all raw records are retained. Warmup/A/A are excluded from the table; each row has192 measured calls (32targets ×6rounds). All wall values are **L0 unadmitted**. IC exhausted calls are included. [pcc:unverified]", "", "| Model | Method | Recovered /192 | Native adds+doublings median | Wall ms median (L0) |", "|---|---|---:|---:|---:|"]
for m in range(3):
    for method,name in zip(methods,short):
        row=groups[f"solve/{method}/model{m}"]
        md.append(f'| {models[m]} | {name} | {row["recovered"]} | {row["native_group_additions_plus_doublings"]["median"]:,.1f} | {row["wall_ms_L0_unadmitted"]["median"]:.3f} |')
md += ["", "[Report PDF](report.pdf) · [solver plots](solver-diagnostics.svg) · [scalar counts](scalar-counts.svg) · [crossing diagram](volcano.svg).", "", "Counts are native implementation ledgers, with semantic counters for unpriced work. Missing PSI and unestablished PMU/frequency/IPC prevent high-fidelity wall admission. No conductor-causal, complete bit-work, fastest-tool or online unknown-target transfer claim. Models1/2 were generated from the checked generator image using known public scalars; the new32 targets were not individually passed through the expensive isogeny evaluator. Full details and inputs are in the protocol at ../../rust-local-20261130/README.md. [pcc:unverified]", "", "The original202-bit field/80-bit prime/33-point source passed independent validation, but the optimized60second map attempt exited124 without quotient/images. Prior failures are retained; no impossibility claim. [pcc:unverified]", "", "Curve identities (unchanged production ICV1 generator; End conductors supplied separately by the companion certificate):", ""]
for item in ids:
    md.append(f'- `{item["tag"]}`: `{item["icv1"]}`; End conductor `{item["End_conductor_from_companion_certificate"]}`.')
md += ["", "Canonical IC leaderboard/time rankings remain unchanged: these are L0 diagnostics. The dedicated progress metric tracks the actually evaluated40-bit End-ratio separately from parameter-only Frobenius conductors. Git checkpoints are owner-authorized; no local S3 upload is asserted.", "", "Sources and raw evidence: ../../rust-local-20261130/conductor40-certificate.json; endpoint-bench-a.tar.xz and extraction/repack receipts; rust-bench-20261130 source/lock/manifests; separate PARI check scripts. Independent replay uses a different arithmetic engine on the same host, not a separate external auditor. [pcc:unverified]"]
(root / "RESULTS.md").write_text("\n".join(md)+"\n")
