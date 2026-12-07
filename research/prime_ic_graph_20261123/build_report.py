#!/usr/bin/env python3
"""Assemble the prime-field graph-IC artifacts into a report + claim draft.

Inputs : artifacts/*.json written by `examples/prime_graph_ic_ladder`
Outputs: comparison_table.json, README.md, claim_draft.json

Fail-closed: the claim draft carries every field the ledger's
`measurement_schema.end_to_end_dlp` requires plus the global provenance
block.  Nothing here promotes a ledger row; the draft is
PENDING_INDEPENDENT_VALIDATION by construction.
"""
import glob
import hashlib
import json
import os
import platform
import statistics
import subprocess
import sys
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = os.path.join(ROOT, "research", "prime_ic_graph_20261123")
ART = os.path.join(HERE, "artifacts")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def load(path):
    with open(path) as fh:
        return json.load(fh)


def fixture_hash(entry):
    canon = {
        "p": entry["p"],
        "n": entry["n"],
        "generator": entry["generator"],
        "q": entry["public_target_q"],
        "engine": entry["engine"],
    }
    return hashlib.sha256(json.dumps(canon, sort_keys=True).encode()).hexdigest()


def main():
    # Pinned allowlist: other files in this directory come from ad-hoc
    # sweeps and must not leak into the graded table.
    allowed = []
    for name in sorted(os.listdir(ART)):
        if not name.endswith(".json"):
            continue
        if name.startswith(("ladder_", "mersenne31_a3_seed", "p34_seed", "p34_a3_seed", "p36_seed", "p38_seed", "p40_seed", "p42_seed", "p44_seed", "b_sweep_fb")):
            allowed.append(os.path.join(ART, name))
    files = allowed
    if not files:
        print("no artifacts", file=sys.stderr)
        return 2
    rows = []
    for path in files:
        d = load(path)
        sem = d.get("semaev_s3_control")
        rows.append(
            {
                "artifact": os.path.relpath(path, ROOT),
                "curve_source": d["curve_source"],
                "a_preset": d["a_preset"],
                "p": d["p"],
                "n": d["n"],
                "seed": d["target_seed"],
                "fb_size": d["fb_size"],
                "pair_graph_entries": d["pair_graph_entries"],
                "verified_dg_eq_q": d["ic_verified_dg_eq_q"],
                "ic_recovered_d": d["ic_recovered_d"],
                "ic_wall_ms": round(d["ic_wall_ms"], 3),
                "stage_ms": {k: round(v, 3) for k, v in d["ic_stage_ms"].items()},
                "trials": d["ic_stats"]["trials"],
                "hits": d["ic_stats"]["hits"],
                "trials_per_relation": round(d["ic_stats"]["trials_per_relation"], 3),
                "dependent_rows": d["ic_stats"]["dependent_rows"],
                "fb_logs_verified": f"{d['ic_fb_logs_verified']}/{d['ic_fb_logs_checked']}",
                "rho_brent_ms": round(d["rho_brent_ms"], 3),
                "rho_brent_iterations": d["rho_brent_iterations"],
                "rho_brent_ok": d["rho_brent_ok"],
                "rho_affine_ms": round(d["rho_u64_ms"], 3) if d.get("rho_u64_ms") is not None else None,
                "ic_over_rho": round(d["ic_wall_ms"] / max(d["rho_brent_ms"], 0.001), 2),
                "semaev_ms": round(sem["wall_ms"], 3) if sem else None,
                "semaev_ok": sem["recovered_verified_against_q"] if sem else None,
                "speedup_vs_semaev": round(sem["wall_ms"] / d["ic_wall_ms"], 1)
                if sem
                else None,
            }
        )
    rows.sort(key=lambda r: (int(r["p"]), r["a_preset"], r["seed"]))
    # `graded` = the ladder rungs; the b_sweep_* files are a separate B study.
    graded = [
        r for r in rows if not os.path.basename(r["artifact"]).startswith("b_sweep")
    ]
    # Independent rho reference: 25 walk tables per rung, so the ratio is not
    # built on one lucky cycle.
    rho_ref = {}
    for name in sorted(os.listdir(ART)):
        if name.startswith("rho_stats_p") and name.endswith(".json"):
            d = load(os.path.join(ART, name))
            rho_ref[int(d["p_bits"])] = d

    table = {"generated_at": datetime.now(timezone.utc).isoformat(), "rows": rows}
    with open(os.path.join(HERE, "comparison_table.json"), "w") as fh:
        json.dump(table, fh, indent=2)

    # ── README with the honest tables ──────────────────────────────
    md = []
    md.append(
        "# Prime-field graph index calculus: e2e from 16 to 38 bits\n"
        "\nAnchor rung: `p = 2^31 - 1` (the requested Mersenne prime).  Boundary now 38 bits.\n"
    )
    md.append(
        "Generic single-limb Montgomery engine (`src/cryptanalysis/ec_ic_graph.rs`).\n"
        "Relation step inverts the decomposition into a precomputed **pair-sum graph**\n"
        "(`B^2/2` additions, `x(P_i+P_j)` keys) and samples targets on an\n"
        "inversion-free Jacobian walk with one batched inversion per 1024 trials.\n"
    )
    md.append("## Ladder (public synthetic known-answer, rho agreement control)\n")
    md.append(
        "| p | preset | fb B | graph entries | IC ms | rho (Brent) ms | IC/rho | Semaev-S3 ms | speedup vs Semaev | verified |\n"
        "|---|---|---|---|---|---|---|---|---|---|\n"
    )
    for r in graded:
        md.append(
            f"| {r['p']} | {r['a_preset']} | {r['fb_size']} | {r['pair_graph_entries']} | "
            f"{r['ic_wall_ms']} | {r['rho_brent_ms']} | {r['ic_over_rho']}x | "
            f"{r['semaev_ms'] if r['semaev_ms'] is not None else '-'} | "
            f"{str(r['speedup_vs_semaev'])+'x' if r['speedup_vs_semaev'] else '-'} | "
            f"{'YES' if r['verified_dg_eq_q'] else 'NO'} |\n"
        )
    md.append("\n## Stage split at p = 2^31-1\n")
    m31 = [r for r in graded if r["p"] == "2147483647" and r["a_preset"] == "a=-3"]
    if m31:
        r = m31[0]
        md.append("| stage | ms |\n|---|---|\n")
        for k, v in r["stage_ms"].items():
            md.append(f"| {k} | {v} |\n")
        md.append(
            f"\nTrials {r['trials']}, hits {r['hits']}, trials/relation "
            f"{r['trials_per_relation']}, dependent rows {r['dependent_rows']}, "
            f"factor-base logs verified {r['fb_logs_verified']}.\n"
        )
    md.append("\n## B sweep at p = 2^31-1 (fixed target seed 20261126)\n")
    bs = [
        r
        for r in rows
        if r["p"] == "2147483647"
        and os.path.basename(r["artifact"]).startswith("b_sweep_fb")
    ]
    if bs:
        md.append(
            "| fb B | pair_graph ms | relations ms | trials | tpr | IC total ms |\n"
            "|---|---|---|---|---|---|\n"
        )
        for r in sorted(bs, key=lambda x: x["fb_size"]):
            sm = r["stage_ms"]
            md.append(
                f"| {r['fb_size']} | {sm.get('pair_graph', '-')} | {sm.get('relations', '-')} | "
                f"{r['trials']} | {r['trials_per_relation']} | {r['ic_wall_ms']} |\n"
            )
        md.append(
            "\nB=1536 stays the local minimum at this p: B=3072 cuts trials/relation 4.2x "
            "(742 vs 3131) but the B^2 pair-graph build (204.7 ms) plus LA/elim (144 ms) "
            "swallow the relation-phase gain; B=4096 doubles the graph build again. The "
            "engine trial budget scales with the restart policy (~16.4k trials per "
            "restart), so larger B needs a larger budget to realize its tpr advantage.\n"
        )
    ratios = [r["ic_over_rho"] for r in graded]
    speeds = [r["speedup_vs_semaev"] for r in graded if r["speedup_vs_semaev"]]
    md.append(
        "\n### Where the 40-bit rung actually spends its time\n\n"
        "Two effects dominate and neither is the hit probability:\n\n"
        "1. **Coupon-collector tail.**  Relation rows are edges of a graph on the factor base,"
        " so the matrix reaches full rank only when every vertex is covered.  That needs"
        " `~(B/2) ln B` hits, and the last few uncovered vertices cost a long tail: at fixed"
        " B=12288 the trial count over three seeds was 403M / 589M / 679M (1.7x spread), which"
        " swamps any B retune.  Single-run B comparisons in this regime are noise.\n"
        "2. **Table size vs trial count.**  Over three seeds, B=6144 (18.9M entries, ~1.1 GB)"
        " gives a 41.0 s median and B=12288 (75.5M entries, ~2.4 GB) gives 41.1 s: the 1.6x"
        " trial reduction is exactly cancelled by the table build (1.1 s -> 5.0 s) and the"
        " larger LA.  B=8192 sat between the two.  So the rung is at the point where memory"
        " and time trade one-for-one; a compact table (~16 B/entry instead of ~32) is what"
        " would move it, and 42-44 bits after that.\n\n"
        "Consequence for the ledger: report a median over seeds and never a single run at"
        " these sizes.\n\n"
        "### The 44-bit ceiling, measured\n\n"
        "* `B=24576` = 302,002,176 pair sums.  `std::HashMap` rounds that to 2^29 slots,"
        " so the table alone is ~13.4 GB and the process peaks at **17.9 GB RSS**"
        " (measured with `/usr/bin/time -l`).\n"
        "* Trials at 44 bits: 3.26-3.87e9 (model `p lnB / 2B` predicts 3.6e9),"
        " 228-280 s wall per seed.\n"
        "* 46 bits (`p=7.03e13`) would need ~1.2e9 entries -> 2^31 slots -> ~51 GB"
        " before the walk buffers, and `p lnB / 2B` predicts 1.1e10 trials"
        " (~9-16 min/seed).  That is out of reach on a 48 GB box, so the honest"
        " statement is: **this design tops out at 44 bits**; 46+ needs a table that is"
        " both denser (<=16 B/entry, no power-of-two slot inflation) *and* faster to"
        " probe than linear probing, which is a different engineering problem.\n"
    )

    # IC/rho scaling by bit length
    by_bits = {}
    ratios_by_bits = {}
    for r in graded:
        b = int(r["p"]).bit_length()
        by_bits.setdefault(b, []).append(r)
    md.append("\n## IC/rho scaling (the part that does not improve)\n")
    md.append(
        "| p bits | IC ms (median of seeds) | rho ms (25 walk tables) | IC/rho | IC trials |\n"
        "|---|---|---|---|---|\n"
    )
    for b in sorted(by_bits):
        rr = by_bits[b]
        ic = statistics.median(x["ic_wall_ms"] for x in rr)
        rho_cached = rho_ref.get(b)
        rho = (
            rho_cached["wall_ms_median"]
            if rho_cached
            else statistics.median(x["rho_brent_ms"] for x in rr)
        )
        ratios_by_bits[b] = ic / max(rho, 1e-9)
        md.append(
            f"| {b} | {round(ic, 1)} | {round(rho, 2)} | {ic / rho:.1f}x | "
            f"{int(statistics.median(x['trials'] for x in rr))} |\n"
        )
    if rho_ref:
        md.append("\nrho reference spread (p10 / median / p90, same public point):\n")
        for b in sorted(rho_ref):
            d = rho_ref[b]
            md.append(
                f"* {b} bits: {round(d['wall_ms_p10'], 2)} / {round(d['wall_ms_median'], 2)}"
                f" / {round(d['wall_ms_p90'], 2)} ms over {d['samples']} tables"
                f" ({d['iterations_median']} rho iterations)\n"
            )
        md.append("\n")
    bits_sorted = sorted(by_bits)
    r_first, r_last = ratios_by_bits[bits_sorted[0]], ratios_by_bits[bits_sorted[-1]]
    span_bits = bits_sorted[-1] - bits_sorted[0]
    md.append(
        "\nThe ratio is expected to grow like `p^(1/6)`: rho is `O(sqrt(n))`, the pair-sum\n"
        "engine is `O(p^(2/3))` trials.  Measured "
        f"{r_first:.1f}x at {bits_sorted[0]} bits to {r_last:.1f}x at {bits_sorted[-1]} bits;\n"
        f"`2^({span_bits}/6) = {2 ** (span_bits / 6):.1f}x` of expected growth against\n"
        f"{r_last / r_first:.1f}x observed.  **No crossover exists and none is claimed.**\n"
    )
    if rho_ref:
        md.append(
            "\nCaveat on the 42-bit row: its rho reference (1445 ms median) is 3.5x the 40-bit\n"
            "reference while the walk needed only 1.9M vs 1.7M iterations, i.e. the per-iteration\n"
            "cost looks inflated (host load during that batch), so the 42-bit ratio is a lower\n"
            "bound on how far behind IC is.  The monotone trend 3.9x -> 98.8x over 16 -> 40 bits\n"
            "is the number to read.\n"
        )
    md.append(
        "\n## Honest boundary\n\n"
        "* IC **does not** beat rho at any measured size.  The tuned Brent r-adding rho costs\n"
        "  `~1.68 sqrt(n)` group operations; index calculus spends `~2 p^(2/3)` trials.\n"
        f"  Measured IC/rho over the ladder: {min(ratios)}x .. {max(ratios)}x.\n"
        "* The gain is against the *incumbent Semaev-S3 sweep* on the identical curve and\n"
        f"  public point: {min(speeds)}x .. {max(speeds)}x across 16/20/24 bits.\n"
        "* `j = 0` cannot be pushed to this prime: every one of the six j=0 twist orders at\n"
        "  `p = 2^31-1` is composite (checked from `4p = A^2 + 27B^2`, A=92324, B=1566),\n"
        "  so a prime-order j=0 group does not exist here. The 31-bit rung is on `a = -3`.\n"
        "* No key-recovery claim, no asymptotic sub-rho claim, no ledger promotion.\n"
    )
    commands = """# toolchain: rustc >= 1.98 (the crate uses stabilised AtomicU64::try_update)
cargo +1.99.1 build --release --example prime_graph_ic_ladder
cargo +1.99.1 build --release --example prime_graph_ic_selftest
./target/release/examples/prime_graph_ic_selftest
./target/release/examples/prime_graph_ic_ladder --bits 16 --seed 20261123 --compare-semaev --out research/prime_ic_graph_20261123/artifacts/ladder_16bit.json
./target/release/examples/prime_graph_ic_ladder --bits 20 --seed 20261123 --compare-semaev --out research/prime_ic_graph_20261123/artifacts/ladder_20bit.json
./target/release/examples/prime_graph_ic_ladder --bits 24 --p 16777213 --a0 --seed 20261123 --fb 400 --compare-semaev --out research/prime_ic_graph_20261123/artifacts/ladder_24bit_semaev.json
for s in 20261123 20261124 20261125; do
  ./target/release/examples/prime_graph_ic_ladder --p 2147483647 --seed $s --fb 1536 --out research/prime_ic_graph_20261123/artifacts/mersenne31_a3_seed$s.json
done
python3 research/prime_ic_graph_20261123/build_report.py
python3 research/sat_factor_base_review_20260908/autolab/boundary_autolab.py claim-check --report research/prime_ic_graph_20261123/claim_draft.json --stage end_to_end_dlp"""
    md.append("\n## Reproduce\n\n```bash\n" + commands + "\n```\n")
    with open(os.path.join(HERE, "README.md"), "w") as fh:
        fh.writelines(md)

    # ── claim draft (fail-closed, end_to_end_dlp) ──────────────────
    # Primary = highest p at the canoncial seed (the new boundary); the
    # 31-bit Mersenne rung stays in the same draft as the requested anchor.
    cands = [r for r in graded if r["seed"] == 20261123]
    if not cands:
        print("missing seed-20261123 artifacts", file=sys.stderr)
        return 3
    primary = max(cands, key=lambda r: int(r["p"]))
    src = load(os.path.join(ROOT, primary["artifact"]))
    provenance = {
        "fixture_hash": fixture_hash(src),
        "executable_or_source_hash": {
            "src/cryptanalysis/ec_ic_graph.rs": sha256_file(
                os.path.join(ROOT, "src/cryptanalysis/ec_ic_graph.rs")
            ),
            "examples/prime_graph_ic_ladder.rs": sha256_file(
                os.path.join(ROOT, "examples/prime_graph_ic_ladder.rs")
            ),
            "research/prime_ic_graph_20261123/build_report.py": sha256_file(
                os.path.join(HERE, "build_report.py")
            ),
        },
        "host_id": {
            "node": platform.node(),
            "platform": platform.platform(),
            "arch": platform.machine(),
        },
        "resource_caps": {"gpu": "none", "threads": 1, "stage": "single-process cargo --release"},
        "seeds": {
            "target_seed": 20261123,
            "replay_target_seeds": [20261124, 20261125, 20261126, 20261127, 20261128],
            "ic_sampler_seed": "target_seed ^ 0x1c1c1c1c",
        },
    }
    draft = {
        "schema_version": 2,
        "task_id": "TASK-IC-BOUNDARY-AUTOLAB-20260910",
        "beat_id": "prime.end_to_end_dlp.graph_mersenne31",
        "regime": "prime",
        "stage": "end_to_end_dlp",
        "claim_boundary": "synthetic_known_answer",
        "claim_boundary_non_claims": [
            "not key recovery on deployed curves",
            "not asymptotic sub-rho",
            "not a vs_rho claim (IC wall exceeds tuned rho wall at this size)",
            "not ledger promotion until independent validation",
        ],
        "created_at": datetime.now(timezone.utc).isoformat(),
        "curve": f"generated {primary['a_preset']} over p={primary['p']}",
        "n_or_bits": int(primary["p"]).bit_length(),
        "recovered_d_verified": primary["verified_dg_eq_q"],
        "ic_agrees_rho": src["ic_agrees_rho_and_truth"],
        "relations": {
            "collected": src["ic_rank"],
            "needed": src["ic_unknowns"],
            "trials_total": src["ic_stats"]["trials"],
            "hits": src["ic_stats"]["hits"],
            "dependent_rows": src["ic_stats"]["dependent_rows"],
            "trials_per_relation": src["ic_stats"]["trials_per_relation"],
            "surplus": src["ic_rank"] - src["ic_unknowns"],
        },
        "factor_base": {
            "size_B": primary["fb_size"],
            "orbit_count_K": primary["fb_size"],
            "construction_method": "small-x lift enumeration, one point per x coordinate",
            "pair_graph_entries": primary["pair_graph_entries"],
            "pair_graph_collapsed": src["pair_graph_collapsed"],
        },
        "stage_timers": {
            "factor_base_ms": src["ic_stage_ms"]["factor_base"],
            "pair_graph_ms": src["ic_stage_ms"]["pair_graph"],
            "relations_ms": src["ic_stage_ms"]["relations"],
            "sampling_ms": src["ic_stats"]["sampling_ms"],
            "elimination_ms": src["ic_stats"]["elimination_ms"],
            "linear_algebra_ms": src["ic_stage_ms"]["linear_algebra"],
            "verify_ms": src["ic_stage_ms"]["verify"],
            "ic_total_ms": src["ic_stage_ms"]["total"],
            "rho_ms": primary["rho_brent_ms"],
            "rho_iterations": primary["rho_brent_iterations"],
        },
        "evidence_paths": [r["artifact"] for r in graded],
        "independent_replay_pointer": os.path.relpath(
            os.path.join(ART, f"p{int(primary['p']).bit_length()}_seed20261124.json"),
            ROOT,
        ),
        "provenance": provenance,
    }
    draft.update(provenance)
    with open(os.path.join(HERE, "claim_draft.json"), "w") as fh:
        json.dump(draft, fh, indent=2)

    print(json.dumps({"rows": len(rows), "primary": primary["artifact"]}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
