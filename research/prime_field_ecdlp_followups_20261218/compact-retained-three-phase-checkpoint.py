"""Check three-phase synthetic geometry against frozen PR #266."""

import argparse
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-interior-tie-checkpoint.py"))
MODEL, LAYOUT, WINDOW = (PREVIOUS[key] for key in ("MODEL", "LAYOUT", "WINDOW"))
PERIOD, PHASE = PREVIOUS["PERIOD"], PREVIOUS["PHASE"]
FIXED, INTERIOR = PREVIOUS["FIXED_WITNESSES"], PREVIOUS["INTERIOR_ROWS"]
THIRD = 18
PHASES = {0, PHASE, THIRD}
COHORTS = {
    # Terminal phase set and complete matching phases.
    "early": ({PHASE}, (PHASE,)),
    "last": ({PHASE}, (PHASE,)),
    "ambiguous": ({PHASE, THIRD}, (PHASE,)),
    "changed": ({PHASE}, ()),
    "invalid": ({PHASE}, ()),
    "neither": (set(), ()),
}


def corpus(cohort="early"):
    name = f"compactretainedthreephasetie{cohort}257263-offset"
    for prime, seed, table, identity, _, _ in PREVIOUS["corpus"]("first"):
        yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(cohort, streams):
    terminal, full = COHORTS[cohort]
    first_count, third_count = MODEL["COMPACT_THREE_PHASE_ALIASES"][cohort]
    expected = [PHASES] + [{PHASE} | ({0} if index < first_count else set()) |
                           ({THIRD} if index < third_count else set()) for index in range(len(INTERIOR))]
    expected[-1] = terminal
    phases = WINDOW["matching_phases"]
    checked = decisions = 0
    for prime, seed, table, identity, name, records in streams:
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            context = cohort, prime.bit_length(), seed, name, decisions
            if short:
                assert len(record) == 257, context
                assert phases(reference, record, 0, 4) == (0, PHASE), context
                fixed = set.intersection(*(set(phases(reference, record, start, start + width))
                                           for start, width in FIXED))
                assert fixed == PHASES, (context, fixed)
                found = [fixed]
                for row in INTERIOR:
                    found.append({phase for phase in found[-1]
                                  if record[row] == reference[(phase + row) % PERIOD]})
                assert found == expected, (context, found, expected)
                assert phases(reference, record, 0, 257) == full, context
                checked += 1
            else:
                assert len(record) == 264 and record[263] == record[0] != record[257], context
                reference = record[:PERIOD]
            payload = MODEL["certificate"](identity, record)
            accepted = not short or cohort != "invalid"
            assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT) == accepted, context
            decisions += 1
    assert (checked, decisions) == (99, 144)
    print(f"Verified {checked} {cohort} three-phase geometries and {decisions} affine decisions.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #266 native source directory")
    args = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(cohort, streams)
    if args.baseline:
        WINDOW["verify_frozen_paths"](cohorts, args.baseline, expected_decisions=216)
        native = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        for cohort in ("early", "last"):
            print(f"Native frozen baseline for the {cohort} three-phase fixture.", flush=True)
            native["measure_native_baseline"](cohorts[cohort], args.baseline)
