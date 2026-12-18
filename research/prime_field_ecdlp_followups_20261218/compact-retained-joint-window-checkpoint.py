"""Verify the joint phase witnesses against frozen PR #258."""

import argparse
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-four-row-checkpoint.py"))
MODEL, LAYOUT = PREVIOUS["MODEL"], PREVIOUS["LAYOUT"]
WINDOW = PREVIOUS["PREVIOUS"]
COHORTS = {"unique": (9,), "changed": (), "ambiguous": (9,), "invalid": ()}


def corpus(cohort="unique"):
    variant = "" if cohort == "unique" else cohort
    for prime, seed, table, identity, _, _ in PREVIOUS["corpus"]("ambiguous"):
        name = f"compactretainedjointtie{variant}257263-offset"
        yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort):
    later_phases = (0, 9, 31) if cohort == "ambiguous" else (9, 31)
    joint_phases = {0, 9} if cohort == "ambiguous" else {9}
    phases = WINDOW["matching_phases"]
    checked = prefixes = 0
    for prime, seed, table, identity, name, records in streams:
        context = name, prime.bit_length(), seed
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert len(record) == 257, context
                assert phases(reference, record, 0, 4) == (0, 9), context
                first = phases(reference, record, 6, 10)
                later = phases(reference, record, 20, 24)
                assert first == (0, 9) and later == later_phases, context
                assert set(first) & set(later) == joint_phases, context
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
    print(f"Verified {prefixes} {cohort} joint phase sets and {checked} affine decisions in {len(streams)} streams.",
          flush=True)


def verify_following_checkpoint(streams):
    phases = WINDOW["matching_phases"]
    for ambiguous in (False, True):
        checked = 0
        for prime, seed, table, identity, name, records in streams:
            held = []
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if not short:
                    reference = record[:263]
                    reference[37:41] = reference[15:19]
                    reference[20:24] = reference[29:33]
                    reference[87:91] = reference[29:33]
                    reference[76:80] = reference[54:58]
                    reference[112:116] = reference[54:58]
                    if ambiguous:
                        reference[45:49] = reference[54:58]
                    record = reference + reference[:1]
                held.append(record)
            for control in ("", "changed"):
                batch = MODEL["compact_retained_prefix_records"](held, 9, control)
                for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], batch, strict=True):
                    context = name, prime.bit_length(), seed, ambiguous, control
                    if not short:
                        assert record[263] == record[0] != record[257], context
                        reference = record[:263]
                        continue
                    first = phases(reference, record, 6, 10)
                    second = phases(reference, record, 20, 24)
                    third = phases(reference, record, 45, 49)
                    assert first == (0, 9, 31) and second == (0, 9, 67), context
                    assert third == ((0, 9, 31, 67) if ambiguous else (9, 31, 67)), context
                    assert len(set(first) & set(second)) > 1, context
                    assert len(set(first) & set(third)) > 1, context
                    assert len(set(second) & set(third)) > 1, context
                    assert set(first) & set(second) & set(third) == ({0, 9} if ambiguous else {9}), context
                    assert phases(reference, record, 0, 257) == (() if control else (9,)), context
                    payload = MODEL["certificate"](identity, record)
                    assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT), context
                    checked += 1
        assert checked == 198
        label = "ambiguous" if ambiguous else "unique"
        print(f"Verified {checked} compact controls with {label} three-window intersections.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #258 native source directory")
    args = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    verify_following_checkpoint(list(PREVIOUS["corpus"]("ambiguous")))
    if args.baseline:
        WINDOW["verify_frozen_paths"](cohorts, args.baseline)
        native = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        native["measure_native_baseline"](cohorts["unique"], args.baseline)
