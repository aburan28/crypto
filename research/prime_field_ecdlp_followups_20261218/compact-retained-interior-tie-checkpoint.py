"""Check bounded interior witnesses against frozen PR #265."""

import argparse
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-final-row-checkpoint.py"))
MODEL, LAYOUT, WINDOW = (PREVIOUS[key] for key in ("MODEL", "LAYOUT", "WINDOW"))
PERIOD, PHASE = PREVIOUS["PERIOD"], PREVIOUS["PHASE"]
FIXED_WITNESSES = (*PREVIOUS["WINDOWS"], (PREVIOUS["FINAL_ROW"], 1))
INTERIOR_ROWS = MODEL["COMPACT_RETAINED_INTERIOR_ROWS"]
COHORTS = {
    # The first informative interior row, the surviving phases, and full matches.
    "first": (133, {PHASE}, (PHASE,)),
    "last": (224, {PHASE}, (PHASE,)),
    "ambiguous": (None, {0, PHASE}, (PHASE,)),
    "changed": (224, {PHASE}, ()),
    "invalid": (224, {PHASE}, ()),
    "neither": (224, set(), ()),
}


def corpus(cohort="first"):
    name = f"compactretainedinteriortie{cohort}257263-offset"
    for prime, seed, table, identity, _, _ in PREVIOUS["corpus"]("ambiguous"):
        yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort):
    expected_row, surviving, full = COHORTS[cohort]
    phases = WINDOW["matching_phases"]
    checked = decisions = 0
    for prime, seed, table, identity, name, records in streams:
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            context = cohort, name, prime.bit_length(), seed, decisions
            if short:
                assert len(record) == 257, context
                assert phases(reference, record, 0, 4) == (0, PHASE), context
                fixed = [set(phases(reference, record, start, start + width))
                         for start, width in FIXED_WITNESSES]
                assert set.intersection(*fixed) == {0, PHASE}, context
                matching = [
                    (index, {phase for phase in (0, PHASE)
                             if record[index] == reference[(phase + index) % PERIOD]})
                    for index in INTERIOR_ROWS
                ]
                assert next(((index, rivals) for index, rivals in matching
                             if len(rivals) < 2), (None, {0, PHASE})) == (expected_row, surviving), context
                assert phases(reference, record, 0, 257) == full, context
                checked += 1
            else:
                assert len(record) == 264 and record[263] == record[0] != record[257], context
                reference = record[:PERIOD]
            payload = MODEL["certificate"](identity, record)
            accepted = not short or cohort != "invalid"
            decision = MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT)
            assert decision == accepted, context
            decisions += 1
    assert (len(streams), checked, decisions) == (9, 99, 144)
    print(f"Verified {checked} {cohort} interior-witness geometries and {decisions} affine decisions.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #265 native source directory")
    args = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    if args.baseline:
        WINDOW["verify_frozen_paths"](cohorts, args.baseline, expected_decisions=216)
        native = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        for cohort in ("first", "last"):
            print(f"Native frozen baseline for the {cohort} interior witness.", flush=True)
            native["measure_native_baseline"](cohorts[cohort], args.baseline)
