"""Verify the later-window phase-tie fixtures against frozen PR #255."""

import argparse
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-phase-tie-checkpoint.py"))
MODEL, LAYOUT = PREVIOUS["MODEL"], PREVIOUS["LAYOUT"]
COHORTS = {
    "unique": ((9,), (9,)),
    "changed": ((9,), ()),
    "ambiguous": ((0, 9), (9,)),
    "invalid": ((9,), ()),
}


def corpus(cohort="unique"):
    variant = "" if cohort == "unique" else cohort
    for prime, seed, table, identity, _, _ in PREVIOUS["corpus"]():
        name = f"compactretainedwindowtie{variant}257263-offset"
        yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def matching_phases(reference, body, start, stop):
    return tuple(phase for phase in range(263)
                 if all(body[row] == reference[(phase + row) % 263] for row in range(start, stop)))


def verify_geometry(streams, cohort):
    window_phases, full_phases = COHORTS[cohort]
    checked = prefixes = 0
    for prime, seed, table, identity, name, records in streams:
        context = name, prime.bit_length(), seed
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert len(record) == 257, context
                assert matching_phases(reference, record, 0, 4) == (0, 9), context
                assert matching_phases(reference, record, 6, 8) == (0, 9), context
                assert matching_phases(reference, record, 6, 9) == window_phases, context
                assert matching_phases(reference, record, 0, 257) == full_phases, context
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
    checked = 0
    for prime, seed, table, identity, name, records in streams:
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if not short:
                reference = record[:263]
                continue
            context = name, prime.bit_length(), seed
            changed = record.copy()
            changed[112] = next(row for row in reference if row != record[112])
            for body, full_phases in ((record, (9,)), (changed, ())):
                assert matching_phases(reference, body, 6, 9) == (0, 9), context
                assert matching_phases(reference, body, 6, 10) == (9,), context
                assert matching_phases(reference, body, 0, 257) == full_phases, context
                payload = MODEL["certificate"](identity, body)
                assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT), context
            checked += 1
    assert checked == 99
    print(f"A fourth row isolated phase 9 in {checked} exact and {checked} changed-valid prefixes.", flush=True)


def verify_frozen_paths(cohorts, baseline, *, expected_decisions=144):
    probe = runpy.run_path(str(HERE / "compact-earlier-anchor-probes.py"))
    checked = 0
    with TemporaryDirectory() as directory, TemporaryFile(buffering=0) as stream:
        library = probe["compile_probe"](baseline, Path(directory) / "baseline")
        reader = probe["reader"](library)
        for cohort, streams in cohorts.items():
            for prime, seed, table, identity, name, records in streams:
                payload = b"".join(MODEL["certificate"](identity, record) for record in records)
                for cap in probe["CAPS"]:
                    context = name, prime.bit_length(), seed, cap
                    probe["replace_stream"](stream, payload)
                    library.reset_probes()
                    assert reader(table, stream.fileno(), len(records), prime, cap) == (cohort != "invalid"), context
                    assert library.read_probe(11) == 0, context
                    assert library.read_probe(12) == (1 if cohort == "invalid" else 11), context
                    checked += 1
    assert checked == expected_decisions
    print(f"Frozen UBSan baseline preserved {checked} file decisions and recorded no retained-prefix replay.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #255 native source directory")
    args = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    verify_following_checkpoint(cohorts["ambiguous"])
    if args.baseline:
        verify_frozen_paths(cohorts, args.baseline)
        native = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        native["measure_native_baseline"](cohorts["unique"], args.baseline)
