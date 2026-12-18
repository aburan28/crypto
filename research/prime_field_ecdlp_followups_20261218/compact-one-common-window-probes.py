"""Verify length-267 nomination, cold retention, and historical paths under UBSan."""

import argparse
from itertools import product
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-one-common-window-checkpoint.py"))
ASYMMETRIC = runpy.run_path(str(HERE / "compact-asymmetric-budget-probes.py"))
ABSENT = ASYMMETRIC["ABSENT"]
MODEL, PROBE, NOMINATE = ASYMMETRIC["MODEL"], ASYMMETRIC["PROBE"], ASYMMETRIC["NOMINATE"]


def verify_controls(baseline, candidate, source, held, *, baseline_offset_0_incomplete=128,
                    candidate_offset_0_incomplete=128):
    expectations = (
        (267, (False, False, True, False, True), (2, 4)),
        (267, (True, False, True, False, True), (2, 3)),
        (267, (False, False, False, False, True), (3, 4)),
        (266, (True, False, True, False, True), (1, 3)),
        (267, (True, False, True, False, True), (1, 3)),
        (267, (True, False, False, False, False), (3, 4)),
    )
    for (label, record), (rows, matches, changes) in zip(
            MODEL["compact_one_common_window_controls"](source), expectations, strict=True):
        assert len(record) == rows and not record[267:271], label
        windows = tuple((record[offset:offset + 4], record[stride + offset:stride + offset + 4])
                        for offset, stride in product((0, 1), (257, 263)))
        assert tuple(len(tail) for _, tail in windows) == (4, rows - 263, 4, rows - 264), label
        assert tuple(head == tail for head, tail in windows) + (record[4:8] == record[261:265],) == matches, label
        assert tuple(sum(a != b for a, b in zip(record, record[stride:]))
                     for stride in (257, 263)) == changes, label
        expected = (baseline_offset_0_incomplete, candidate_offset_0_incomplete) if rows == 266 else (128, 128)
        assert (NOMINATE(baseline, record, held), NOMINATE(candidate, record, held)) == expected, label


def verify_independent_controls(baseline, candidate, *, checkpoint=CHECKPOINT):
    for cohort in checkpoint["COHORTS"]:
        if cohort == "target":
            continue
        streams = list(checkpoint["corpus"](cohort))
        checkpoint["verify_geometry"](streams, cohort)
        checked = 0
        for _, _, _, _, name, records in streams:
            held = int(name.split("-")[0][-3:])
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if short:
                    assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 128, name
                    checked += 1
        assert checked == 396
        print(f"All {checked} {cohort} controls retained stride 128.", flush=True)


def verify_history(baseline, candidate, *, study=243):
    checkpoint = ASYMMETRIC["CHECKPOINT"]
    checked = 0
    for prime, seed, table, _, name, records in checkpoint["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                checked += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        ASYMMETRIC["verify_controls"](baseline, candidate, source, held,
                                      baseline_offset_1_incomplete=257 if study >= 244 else 128,
                                      candidate_offset_1_incomplete=257)
    assert checked == 396
    print(f"Preserved {checked} length-268 nominations.", flush=True)
    ABSENT["verify_visible_first_misses"](baseline, candidate, checkpoint=checkpoint)
    ASYMMETRIC["verify_history"](baseline, candidate, study=study)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #243 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](baseline, candidate, one_common_window=True, control_check=verify_controls)
        verify_independent_controls(baseline, candidate)
        ASYMMETRIC["verify_cold_witness"](candidate, checkpoint=CHECKPOINT, offset=0)
        ABSENT["TWO"]["verify_cold_bootstrap_rejections"](candidate, checkpoint=CHECKPOINT, offset=0)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, one_common_window=True)
        if args.with_history:
            verify_history(baseline, candidate)
