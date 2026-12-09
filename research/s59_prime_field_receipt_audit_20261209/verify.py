"""Audit published receipts using forward multiplication and descriptive statistics."""

import argparse
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import linear_regression
import subprocess

WORKSPACE = (
    "repos/isogeny-labs/workspace",
    "9ea77b6d569e8744e55ac86838e81f5e94412601",
    "docs/notes/pure-ic-e2e-breakthrough-drive-20261208/data",
)
TRACK = (
    "repos/isogeny-labs/cryptanalysis",
    "66731ddf50ac9b038b7fa30e7742aba8429f81e5",
    "research/prime_ecdlp_cuberoot_ic_20261209/data",
)
DIGESTS = {
    "multirung_e2e_scaling_20261208.json": "7c6d5adc604e3212c0da3738dbbec9274d3c8780283cd0c7a0fd84ce680e6811",
    "composition_panel_15b_20261208.json": "2d5b2f433a23fa1351c96a1fb8d31d68f78944a1f5de00f2b9b0d77efef9abae",
    "composition_panel_17b_20261208.json": "5b1f8b989a8fec15e69e7bb950fe1d0030e675e760d88b09d3fa6b747332d8e7",
    "track26_42bit_2lp_pure_ic.jsonl": "8c74b04aa17c59c4c00f1e1adae11cc994e245960a596c694298ffe1314f5dc0",
    "phase6_summary.json": "429cd68a0bb1157cfb7d9b40f9b2471d994d3736c5de0210dcd6e202da2d45c6",
    "track16_pkm_kummer_d83.json": "e7649e81517d8b876f36bfd70d1ee496e58e9a0306375dab3a3036df46384590",
    "track21_pkm_t3_uncensored.json": "54ee3ac789579775740b4bc449c3d0c9a26038f9c673a2974574572680462bf5",
}


def read_receipt(filename, source, offline):
    if offline is None:
        repo, commit, directory = source
        endpoint = f"{repo}/contents/{directory}/{filename}?ref={commit}"
        raw = subprocess.check_output(["gh", "api", "-H", "Accept: application/vnd.github.raw+json", endpoint])
    else:
        raw = (offline / filename).read_bytes()
    if hashlib.sha256(raw).hexdigest() != DIGESTS[filename]:
        raise ValueError(f"Unexpected contents of {filename}")
    if filename.endswith(".jsonl"):
        return [json.loads(line) for line in raw.splitlines()]
    return json.loads(raw)


def log_slope(orders, costs):
    return linear_regression(list(map(math.log2, orders)), list(map(math.log2, costs))).slope


def check_scaling(offline):
    from sage.all import EllipticCurve, GF, ZZ

    data = read_receipt("multirung_e2e_scaling_20261208.json", WORKSPACE, offline)
    primary = data["primary_12bit_span_receipts"]
    companion = data["companion_m4_receipts"]
    distinct = set()
    arms = ("baseline", "champion_AB")
    matches = 0
    for row in primary + companion:
        p, n = ZZ(row["p"]), ZZ(row["n"])
        assert p.is_prime(proof=True) and n.is_prime(proof=True)
        curve = EllipticCurve(GF(p), [row["a"], row["b"]])
        generator = curve(*row["G"])
        target = curve(*row["target_Q"])
        assert curve.cardinality(algorithm="pari") == n
        assert not generator.is_zero() and not target.is_zero()
        distinct.add((p, row["a"], row["b"], tuple(row["G"]), tuple(row["target_Q"])))
        for arm in arms:
            result = row[arm]
            scalar, = result["recovered_x"]
            assert 0 <= scalar < n and scalar * generator == target
            assert sum(result["phase_cost"].values()) == result["total_cost"]
            matches += 1
    print(f"Scaling rows: {len(primary)} primary, {len(companion)} companion, "
          f"{len(distinct)} distinct curve/point targets, {matches} verified outputs.")
    published = data["exponent_fits_13_to_25_bits"]
    for arm in arms:
        for metric, label in (("total_cost", "total_ops"), ("wall_seconds", "wall")):
            slope = log_slope([r["n"] for r in primary], [r[arm][metric] for r in primary])
            assert round(slope, 5) == published[f"{arm}_{label}_exponent"]["point_estimate"]
            print(f"  {arm} {label}: {slope:.5f}")
    for bits in (15, 17):
        panel = read_receipt(f"composition_panel_{bits}b_20261208.json", WORKSPACE, offline)
        paired = defaultdict(list)
        for row in panel["receipts"]:
            paired[row["pair_id"]].append(row)
        for group in paired.values():
            assert len(group) == len({r["arm"] for r in group}) == 5
            assert len({r["context"]["ordered_targets_digest"] for r in group}) == 1
            assert all(r["context"]["target_count"] == r["verified_count"] == 4 for r in group)
        receipts = panel["receipts"]
        print(f"  {bits}-bit panel: {len(paired)} paired groups, {len(receipts)} batch records, "
              f"{sum(r['verified_count'] for r in receipts)} reported verifications.")


def check_track(offline):
    rows = read_receipt("track26_42bit_2lp_pure_ic.jsonl", TRACK, offline)
    summary = read_receipt("phase6_summary.json", TRACK, offline)["track26_42bit_pure_ic_summary"]
    assert len(rows) == summary["total_jsonl_rows"]
    targets = sum(r["verified_targets"] for r in rows)
    assert targets == summary["total_scalar_blind_targets_verified"]
    for r in rows:
        timed = r["rel_ms"] + r["la_ms"] + r["online_avg_ms"]
        assert math.isclose(r["cold_total_ms"], timed, rel_tol=0, abs_tol=0.0011)
    engine = "PureIC_Cold_2LP_TargetEmbed"
    arm = [r for r in rows if r["engine"] == engine]
    print(f"Track 26: {len(rows)} rows, {len(set(r['engine'] for r in rows))} arms, "
          f"{targets} reported verifications. Target-embedded arm has {len(arm)} rows "
          f"on {len(set(r['p'] for r in arm))} primes.")
    fits = summary["ols_scaling_fits"][engine]
    for bits, suffix in ((0, "all"), (20, "asymp_ge_20b"), (27, "deep_ge_27b")):
        selected = [r for r in arm if r["n"].bit_length() >= bits]
        orders = [r["n"] for r in selected]
        for metric, label in (("cold_total_muls", "cold_muls"), ("cold_total_ms", "cold_wall_ms")):
            slope = log_slope(orders, [r[metric] for r in selected])
            field = f"{label}_vs_n_{suffix}"
            if field in fits:
                assert round(slope, 5) == fits[field]["alpha_slope"]
            print(f"  min subgroup bits {bits}, {len(orders)} curves, {metric}: {slope:.5f}")
    print("  Target-embedded per-curve target counts:", sorted(Counter(r["verified_targets"] for r in arm).items()))
    print("  Largest field prime:", max(r["p"] for r in rows))


def check_f4_traces(offline):
    track16 = read_receipt("track16_pkm_kummer_d83.json", TRACK, offline)
    rows16 = (track16["panel1_t2_obligation_O1"] + track16["panel2_t3_d83_climb"]
              + track16["panel3_t_depth_growth"])
    track21 = read_receipt("track21_pkm_t3_uncensored.json", TRACK, offline)
    rows21 = track21["part_21B_uncensored_t3_campaign"]
    inputs = defaultdict(list)
    for track, rows in ((16, rows16), (21, rows21)):
        timeouts = 0
        rounds = 0
        partial_rounds = 0
        for row in rows:
            digest = row["ms_sha256"]
            assert re.fullmatch("[0-9a-f]{64}", digest)
            inputs[digest].append((track, row["presentation"]))
            sequence = row["f4_degree_sequence"]
            assert sequence and len(sequence) == row["f4_round_count"]
            assert max(sequence) == row["solving_degree_max"]
            rounds += len(sequence)
            if row["timed_out"]:
                assert row["return_code"] == -1 and row["is_unit_ideal_unsat"] is None
                timeouts += 1
                partial_rounds += len(sequence)
            else:
                assert row["return_code"] == 0 and isinstance(row["is_unit_ideal_unsat"], bool)
        distinct = len({row["ms_sha256"] for row in rows})
        print(f"Track {track}: {len(rows)} attempts, {len(rows) - timeouts} completed, "
              f"{timeouts} timed out, {distinct} distinct input digests. "
              f"{rounds} recorded rounds, {partial_rounds} on timed-out attempts.")
    repeated = [labels for labels in inputs.values() if len(labels) > 1]
    assert all(sorted(labels) == [(16, "bal_tree"), (16, "raw_chain")] for labels in repeated)
    print(f"Combined: {len(inputs)} distinct digests, {len(repeated)} repeated pairs.")

    by_case = defaultdict(list)
    for row in rows21:
        if row["mode"] == "generic_unsat":
            by_case[(row["t"], row["m"], row["p"])].append(row)
    paired = {}
    for (depth, arity, p), rows in sorted(by_case.items()):
        assert len(rows) == len({row["presentation"] for row in rows})
        completed = {row["presentation"]: row["wall_sec"] for row in rows if not row["timed_out"]}
        print(f"Track 21 generic t={depth}, m={arity}, p={p}: {len(completed)}/{len(rows)} completed.")
        if (depth, arity) == (3, 4):
            paired[p] = completed
    assert set(paired) == {638977, 786433}
    for p, times in sorted(paired.items()):
        raw, eliminated = times["raw_chain"], times["elim_kummer_bal"]
        print(f"p={p}: raw {raw:.4f} s, eliminated {eliminated:.4f} s, ratio {raw/eliminated:.2f}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions. Run Python without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, help="directory containing the pinned files for the selected check")
    parser.add_argument("--f4-traces", action="store_true", help="check only the two F4 trace archives")
    args = parser.parse_args()
    if args.f4_traces:
        check_f4_traces(args.inputs)
    else:
        check_scaling(args.inputs)
        check_track(args.inputs)
