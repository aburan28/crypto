"""Verify length-265 nomination, cold retention, and historical paths under UBSan."""

import argparse
from itertools import product
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-zero-shorter-changes-checkpoint.py"))
THREE = runpy.run_path(str(HERE / "compact-three-row-overlap-probes.py"))
COMMON = THREE["COMMON"]
ASYMMETRIC = COMMON["ASYMMETRIC"]
ABSENT = ASYMMETRIC["ABSENT"]
MODEL, PROBE, NOMINATE = ASYMMETRIC["MODEL"], ASYMMETRIC["PROBE"], ASYMMETRIC["NOMINATE"]


def verify_controls(baseline, candidate, source, held, *, candidate_incomplete_overlap=128):
    expectations = (
        (265, (False, False, True, False, True), (1, 2)),
        (265, (True, False, True, False, True), (0, 1)),
        (265, (False, False, False, False, True), (1, 2)),
        (264, (True, False, True, False, False), (0, 1)),
        (265, (True, False, True, False, True), (0, 0)),
        (265, (True, False, False, False, False), (1, 2)),
    )
    for (label, record), (rows, matches, changes) in zip(
            MODEL["compact_zero_shorter_changes_controls"](source), expectations, strict=True):
        assert len(record) == rows and not record[267:271], label
        windows = tuple((record[offset:offset + 4], record[stride + offset:stride + offset + 4])
                        for offset, stride in product((0, 1), (257, 263)))
        assert tuple(len(tail) for _, tail in windows) == (4, rows - 263, 4, rows - 264), label
        assert tuple(head == tail for head, tail in windows) + (record[4:8] == record[261:265],) == matches, label
        assert tuple(sum(a != b for a, b in zip(record, record[stride:]))
                     for stride in (257, 263)) == changes, label
        assert NOMINATE(baseline, record, held) == 128, label
        expected = candidate_incomplete_overlap if rows == 264 else 128
        assert NOMINATE(candidate, record, held) == expected, label


def verify_history(baseline, candidate, *, study=245):
    checkpoint = THREE["CHECKPOINT"]
    checked = 0
    for prime, seed, table, _, name, records in checkpoint["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                checked += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        THREE["verify_controls"](baseline, candidate, source, held,
                                 baseline_incomplete_overlap=257 if study >= 246 else 128,
                                 candidate_incomplete_overlap=257)
    assert checked == 396
    print(f"Preserved {checked} length-266 nominations.", flush=True)
    COMMON["verify_independent_controls"](baseline, candidate, checkpoint=checkpoint)
    THREE["verify_history"](baseline, candidate, study=study)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #245 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](baseline, candidate, zero_shorter_changes=True, control_check=verify_controls)
        COMMON["verify_independent_controls"](baseline, candidate, checkpoint=CHECKPOINT)
        ASYMMETRIC["verify_cold_witness"](candidate, checkpoint=CHECKPOINT, offset=0, width=2)
        ABSENT["TWO"]["verify_cold_bootstrap_rejections"](candidate, checkpoint=CHECKPOINT, offset=0, width=2)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, zero_shorter_changes=True)
        if args.with_history:
            verify_history(baseline, candidate)
