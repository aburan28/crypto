"""Audit published receipts using forward multiplication and descriptive statistics."""

import argparse
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import linear_regression
import subprocess

from sage.all import EllipticCurve, GF, ZZ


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


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions. Run Python without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, help="directory containing the five pinned files for offline replay")
    offline = parser.parse_args().inputs
    check_scaling(offline)
    check_track(offline)
