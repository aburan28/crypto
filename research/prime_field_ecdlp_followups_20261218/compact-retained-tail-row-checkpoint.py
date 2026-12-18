"""Verify the six windows and tail row against frozen PR #263."""

import argparse
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-four-row-checkpoint.py"))
MODEL, LAYOUT, WINDOW = (PREVIOUS[key] for key in ("MODEL", "LAYOUT", "PREVIOUS"))
WINDOWS = ((6, 4), (20, 4), (45, 4), (70, 4), (96, 4), (110, 4), (243, 1))
OMITTED = (148, 129, 54, 138, 19, 134, 0)
PHASE = 9
PERIOD = 263
CONTROL_ROW = 120
MATCHES = tuple({PHASE, *OMITTED} - {omitted} for omitted in OMITTED)


COHORTS = {"unique": (PHASE,), "changed": (), "ambiguous": (PHASE,), "invalid": ()}


def corpus(cohort="unique"):
    control = "" if cohort == "unique" else cohort
    name = f"compactretainedtailrowtie{control}257263-offset"
    for prime, seed, table, identity, _, _ in PREVIOUS["corpus"]("ambiguous"):
        yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort):
    # Reserve phase 0 at row 243 for the ambiguity control as well.
    witness_rows = [(phase + start + index) % PERIOD
                    for (start, width), matches in zip(WINDOWS, (*MATCHES[:-1], MATCHES[-1] | {0}), strict=True)
                    for phase in matches for index in range(width)]
    assert len(witness_rows) == len(set(witness_rows))
    assert set(witness_rows).isdisjoint({0, 1, 2, 3, 10, 11, 12, 257})

    expected = MATCHES
    if cohort == "ambiguous":
        expected = (*MATCHES[:-1], MATCHES[-1] | {0})
    full_match = COHORTS[cohort]
    joint = {0, PHASE} if cohort == "ambiguous" else {PHASE}
    phases = WINDOW["matching_phases"]
    short_records = decisions = 0
    for prime, seed, table, identity, name, batch in streams:
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], batch, strict=True):
            context = name, prime.bit_length(), seed, decisions
            if short:
                assert len(record) == 257, context
                assert phases(reference, record, 0, 4) == (0, PHASE), context
                found = tuple(set(phases(reference, record, start, start + width)) for start, width in WINDOWS)
                assert found == expected, (context, found, expected)
                assert all(len(set.intersection(*subset)) > 1
                           for subset in combinations(found, 6)), context
                assert set.intersection(*found) == joint, context
                assert phases(reference, record, 0, 257) == full_match, context
                changed = tuple(row for row, value in enumerate(record)
                                if value != reference[(row + PHASE) % PERIOD])
                assert changed == ((CONTROL_ROW,) if cohort in ("changed", "invalid") else ()), context
                short_records += 1
            else:
                assert len(record) == 264 and record[263] == record[0] != record[257], context
                reference = record[:PERIOD]
            payload = MODEL["certificate"](identity, record)
            accepted = not short or cohort != "invalid"
            assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT) == accepted, context
            decisions += 1
    assert (len(streams), short_records, decisions) == (9, 99, 144)
    print(f"Verified {short_records} {cohort} six-window and tail-row geometries and {decisions} affine decisions.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #263 native source directory")
    args = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    if args.baseline:
        WINDOW["verify_frozen_paths"](cohorts, args.baseline)
        native = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        native["measure_native_baseline"](cohorts["unique"], args.baseline)
