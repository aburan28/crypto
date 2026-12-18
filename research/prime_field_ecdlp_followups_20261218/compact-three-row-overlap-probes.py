"""Verify length-266 nomination, cold retention, and historical paths under UBSan."""

import argparse
from itertools import product
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-three-row-overlap-checkpoint.py"))
COMMON = runpy.run_path(str(HERE / "compact-one-common-window-probes.py"))
ASYMMETRIC = COMMON["ASYMMETRIC"]
ABSENT = ASYMMETRIC["ABSENT"]
MODEL, PROBE, NOMINATE = ASYMMETRIC["MODEL"], ASYMMETRIC["PROBE"], ASYMMETRIC["NOMINATE"]


def verify_controls(baseline, candidate, source, held, *, baseline_incomplete_overlap=128, candidate_incomplete_overlap=128):
    expectations = (
        (266, (False, False, True, False, True), (1, 3)),
        (266, (True, False, True, False, True), (1, 2)),
        (266, (False, False, False, False, True), (2, 3)),
        (265, (True, False, True, False, True), (0, 2)),
        (266, (True, False, True, False, True), (0, 3)),
        (266, (True, False, False, False, False), (2, 3)),
    )
    for (label, record), (rows, matches, changes) in zip(
            MODEL["compact_three_row_overlap_controls"](source), expectations, strict=True):
        assert len(record) == rows and not record[267:271], label
        windows = tuple((record[offset:offset + 4], record[stride + offset:stride + offset + 4])
                        for offset, stride in product((0, 1), (257, 263)))
        assert tuple(len(tail) for _, tail in windows) == (4, rows - 263, 4, rows - 264), label
        assert tuple(head == tail for head, tail in windows) + (record[4:8] == record[261:265],) == matches, label
        assert tuple(sum(a != b for a, b in zip(record, record[stride:]))
                     for stride in (257, 263)) == changes, label
        expected = (baseline_incomplete_overlap, candidate_incomplete_overlap) if rows == 265 else (128, 128)
        assert (NOMINATE(baseline, record, held), NOMINATE(candidate, record, held)) == expected, label


def verify_history(baseline, candidate, *, study=244):
    checkpoint = COMMON["CHECKPOINT"]
    checked = 0
    for prime, seed, table, _, name, records in checkpoint["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                checked += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        COMMON["verify_controls"](baseline, candidate, source, held,
                                  baseline_offset_0_incomplete=257 if study >= 245 else 128,
                                  candidate_offset_0_incomplete=257)
    assert checked == 396
    print(f"Preserved {checked} length-267 nominations.", flush=True)
    COMMON["verify_independent_controls"](baseline, candidate, checkpoint=checkpoint)
    COMMON["verify_history"](baseline, candidate, study=study)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #244 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](baseline, candidate, three_row_overlap=True, control_check=verify_controls)
        COMMON["verify_independent_controls"](baseline, candidate, checkpoint=CHECKPOINT)
        ASYMMETRIC["verify_cold_witness"](candidate, checkpoint=CHECKPOINT, offset=0, width=3)
        ABSENT["TWO"]["verify_cold_bootstrap_rejections"](candidate, checkpoint=CHECKPOINT, offset=0, width=3)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, three_row_overlap=True)
        if args.with_history:
            verify_history(baseline, candidate)
