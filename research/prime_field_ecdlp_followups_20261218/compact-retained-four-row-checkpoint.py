"""Verify the four-row phase witness against frozen PR #256."""

import argparse
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-later-window-checkpoint.py"))
MODEL, LAYOUT = PREVIOUS["MODEL"], PREVIOUS["LAYOUT"]
COHORTS = {
    "unique": ((9,), (9,)),
    "changed": ((9,), ()),
    "ambiguous": ((0, 9), (9,)),
    "invalid": ((9,), ()),
}


def corpus(cohort="unique"):
    variant = "" if cohort == "unique" else cohort
    for prime, seed, table, identity, _, _ in PREVIOUS["corpus"]("ambiguous"):
        name = f"compactretainedfourrowtie{variant}257263-offset"
        yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort):
    window_phases, full_phases = COHORTS[cohort]
    phases = PREVIOUS["matching_phases"]
    checked = prefixes = 0
    for prime, seed, table, identity, name, records in streams:
        context = name, prime.bit_length(), seed
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert len(record) == 257, context
                assert phases(reference, record, 0, 4) == (0, 9), context
                assert phases(reference, record, 6, 9) == (0, 9), context
                assert phases(reference, record, 6, 10) == window_phases, context
                assert phases(reference, record, 0, 257) == full_phases, context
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
    print(f"Verified {prefixes} {cohort} phase sets and {checked} affine decisions in {len(streams)} streams.",
          flush=True)


def verify_following_checkpoint(streams):
    phases = PREVIOUS["matching_phases"]
    for ambiguous in (False, True):
        checked = 0
        for prime, seed, table, identity, name, records in streams:
            held = []
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if not short:
                    reference = record[:263]
                    reference[51:55] = reference[29:33]
                    if ambiguous:
                        reference[20:24] = reference[29:33]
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
                    later = phases(reference, record, 20, 24)
                    assert first == (0, 9), context
                    assert later == ((0, 9, 31) if ambiguous else (9, 31)), context
                    assert set(first) & set(later) == ({0, 9} if ambiguous else {9}), context
                    assert phases(reference, record, 0, 257) == (() if control else (9,)), context
                    payload = MODEL["certificate"](identity, record)
                    assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT), context
                    checked += 1
        assert checked == 198
        label = "ambiguous" if ambiguous else "unique"
        print(f"Verified {checked} compact controls with {label} joint phases.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #256 native source directory")
    args = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    verify_following_checkpoint(cohorts["ambiguous"])
    if args.baseline:
        PREVIOUS["verify_frozen_paths"](cohorts, args.baseline)
        native = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        native["measure_native_baseline"](cohorts["unique"], args.baseline)
