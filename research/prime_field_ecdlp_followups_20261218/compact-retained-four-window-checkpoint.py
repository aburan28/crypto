"""Verify the four-window witnesses against frozen PR #260."""

import argparse
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-three-window-checkpoint.py"))
MODEL, LAYOUT, WINDOW = (PREVIOUS[key] for key in ("MODEL", "LAYOUT", "WINDOW"))
COHORTS = {"unique": (9,), "changed": (), "ambiguous": (9,), "invalid": ()}


def corpus(cohort="unique"):
    variant = "" if cohort == "unique" else cohort
    for prime, seed, table, identity, _, _ in PREVIOUS["corpus"]():
        name = f"compactretainedfourwindowtie{variant}257263-offset"
        yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort):
    fourth = {0, 9, 90, 121, 180} if cohort == "ambiguous" else {9, 90, 121, 180}
    joint = {0, 9} if cohort == "ambiguous" else {9}
    expected = ({0, 9, 121, 180}, {0, 9, 90, 180}, {0, 9, 90, 121}, fourth)
    phases = WINDOW["matching_phases"]
    checked = prefixes = 0
    for prime, seed, table, identity, name, records in streams:
        context = name, prime.bit_length(), seed
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert len(record) == 257, context
                assert phases(reference, record, 0, 4) == (0, 9), context
                phase_sets = tuple(set(phases(reference, record, start, start + 4))
                                   for start in (6, 20, 45, 70))
                assert phase_sets == expected, context
                assert all(len(set.intersection(*subset)) > 1
                           for subset in combinations(phase_sets, 3)), context
                assert set.intersection(*phase_sets) == joint, context
                assert phases(reference, record, 0, 257) == COHORTS[cohort], context
                differences = tuple(row for row, value in enumerate(record)
                                    if value != reference[(row + 9) % 263])
                assert differences == ((112,) if cohort in ("changed", "invalid") else ()), context
                prefixes += 1
            else:
                assert len(record) == 264 and record[263] == record[0] != record[257], context
                reference = record[:263]
            payload = MODEL["certificate"](identity, record)
            accepted = not short or cohort != "invalid"
            assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT) == accepted, context
            checked += 1
    assert (len(streams), checked, prefixes) == (9, 144, 99)
    print(f"Verified {prefixes} {cohort} four-window phase sets and {checked} affine decisions in {len(streams)} streams.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #260 native source directory")
    args = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    if args.baseline:
        WINDOW["verify_frozen_paths"](cohorts, args.baseline)
        native = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        native["measure_native_baseline"](cohorts["unique"], args.baseline)
