"""Verify the three-window witnesses against frozen PR #259."""

import argparse
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-joint-window-checkpoint.py"))
MODEL, LAYOUT, WINDOW = (PREVIOUS[key] for key in ("MODEL", "LAYOUT", "WINDOW"))
COHORTS = {"unique": (9,), "changed": (), "ambiguous": (9,), "invalid": ()}


def corpus(cohort="unique"):
    variant = "" if cohort == "unique" else cohort
    for prime, seed, table, identity, _, _ in PREVIOUS["corpus"]():
        name = f"compactretainedthreewindowtie{variant}257263-offset"
        yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort):
    third_phases = {0, 9, 31, 67} if cohort == "ambiguous" else {9, 31, 67}
    joint_phases = {0, 9} if cohort == "ambiguous" else {9}
    phases = WINDOW["matching_phases"]
    checked = prefixes = 0
    for prime, seed, table, identity, name, records in streams:
        context = name, prime.bit_length(), seed
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert len(record) == 257, context
                assert phases(reference, record, 0, 4) == (0, 9), context
                phase_sets = tuple(set(phases(reference, record, start, start + 4))
                                   for start in (6, 20, 45))
                assert phase_sets == ({0, 9, 31}, {0, 9, 67}, third_phases), context
                assert all(len(a & b) > 1 for a, b in combinations(phase_sets, 2)), context
                assert set.intersection(*phase_sets) == joint_phases, context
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
    print(f"Verified {prefixes} {cohort} three-window phase sets and {checked} affine decisions in {len(streams)} streams.",
          flush=True)


def verify_following_checkpoint(streams):
    phases = WINDOW["matching_phases"]
    starts, omitted = (6, 20, 45, 70), (90, 121, 180, 0)
    rivals = {0, 90, 121, 180}
    for ambiguous in (False, True):
        checked = 0
        expected = [{9} | (rivals - {missing}) for missing in omitted]
        if ambiguous:
            expected[-1].add(0)
        for prime, seed, table, identity, name, records in streams:
            held = []
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if not short:
                    reference = record[:263]
                    for start, supported in zip(starts, expected, strict=True):
                        template = reference[start + 9:start + 13]
                        for rival in supported - {9}:
                            offset = start + rival
                            reference[offset:offset + 4] = template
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
                    found = [set(phases(reference, record, start, start + 4)) for start in starts]
                    assert found == expected, context
                    assert all(len(set.intersection(*subset)) > 1 for subset in combinations(found, 3)), context
                    assert set.intersection(*found) == ({0, 9} if ambiguous else {9}), context
                    assert phases(reference, record, 0, 257) == (() if control else (9,)), context
                    payload = MODEL["certificate"](identity, record)
                    assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT), context
                    checked += 1
        assert checked == 198
        label = "ambiguous" if ambiguous else "unique"
        print(f"Verified {checked} compact controls with {label} four-window intersections.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #259 native source directory")
    args = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    verify_following_checkpoint(list(PREVIOUS["PREVIOUS"]["corpus"]("ambiguous")))
    if args.baseline:
        WINDOW["verify_frozen_paths"](cohorts, args.baseline)
        native = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        native["measure_native_baseline"](cohorts["unique"], args.baseline)
