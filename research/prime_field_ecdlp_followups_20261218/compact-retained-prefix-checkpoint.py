"""Verify length-257 retained-prefix fixtures and the frozen PR #253 baseline."""

import argparse
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-warm-single-row-checkpoint.py"))
MODEL, LAYOUT = PREVIOUS["MODEL"], PREVIOUS["LAYOUT"]
COHORTS = ("exact", "changed", "invalid")


def corpus(cohort="exact"):
    variant = "" if cohort == "exact" else cohort
    for prime, seed, table, identity, previous, _ in PREVIOUS["corpus"]():
        shape, placement = previous.split("-")
        if shape.endswith("263"):
            name = f"compactretainedprefix{variant}257263-{placement}"
            yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort):
    checked = prefixes = 0
    expected_differences = () if cohort == "exact" else (112,)
    for prime, seed, table, identity, name, records in streams:
        placement = name.split("-")[1]
        prior = MODEL["periodic_records"](table, seed, prime, f"compactthirdwarmsingle258263-{placement}")
        phase = 0 if placement == "start" else 9
        expected_spans = (257, 0) if phase == 0 else (254, 3)
        assert (min(257, 263 - phase), max(0, phase + 257 - 263)) == expected_spans
        context = name, prime.bit_length(), seed
        reference = prior[0][:263]
        for short, record, previous in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, prior, strict=True):
            if short:
                assert len(record) == 257, context
                differences = tuple(row for row, value in enumerate(record)
                                    if value != reference[(phase + row) % 263])
                assert differences == expected_differences, context
                prefixes += 1
            else:
                assert len(record) == 264 and record == previous and record[263] == record[0], context
                reference = record[:263]
            payload = MODEL["certificate"](identity, record)
            expected = not short or cohort != "invalid"
            assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT) == expected, context
            checked += 1
    assert (len(streams), checked, prefixes) == (18, 288, 198)
    print(f"Verified {prefixes} {cohort} geometries across {checked} affine decisions in {len(streams)} streams.",
          flush=True)


def verify_no_overlap_boundary():
    checked = 0
    for target, control in zip(PREVIOUS["corpus"](), PREVIOUS["corpus"]("missing offset-0 witness"), strict=True):
        assert target[:4] == control[:4]
        for short, exact, different in zip(MODEL["COMPACT_MIXED_SCHEDULE"], target[-1], control[-1], strict=True):
            if short:
                assert len(exact) == len(different) == 258
                assert exact[:257] == different[:257]
                assert exact[0] == exact[257] and different[0] != different[257]
                checked += 1
            else:
                assert exact == different and len(exact) == 264
    assert checked == 396
    print(f"{checked} byte-identical length-257 prefixes have opposite stride-257 continuations.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #253 native source directory")
    arguments = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    verify_no_overlap_boundary()
    if arguments.baseline:
        native = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        native["measure_native_baseline"](cohorts["exact"], arguments.baseline)
