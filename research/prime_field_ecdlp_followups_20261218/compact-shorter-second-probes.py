"""Check the length-272 nominations and stream proofs under UBSan."""

import argparse
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
DISJOINT = runpy.run_path(str(HERE / "compact-disjoint-window-probes.py"))
MODEL = DISJOINT["MODEL"]
PROBE = DISJOINT["PROBE"]
PREVIOUS = DISJOINT["PREVIOUS"]
NOMINATE = PROBE["nomination"]


def verify_controls(baseline, candidate, source, held, *, frozen_incomplete_winner=128):
    expectations = (
        (272, False, (True, False, True, False), (3, 4)),
        (272, True, (False, False, True, False), (4, 4)),
        (272, True, (True, False, False, False), (4, 4)),
        (272, True, (True, False, True, True), (4, 4)),
        (272, True, (True, True, True, False), (4, 1)),
        (271, True, (True, False, True, False), (4, 4)),
        (272, True, (True, False, True, False), (3, 3)),
        (272, True, (True, False, True, False), (5, 5)),
    )
    for (label, record), (rows, missed, witnesses, changes) in zip(
            MODEL["compact_shorter_second_controls"](source), expectations, strict=True):
        assert len(record) == rows, label
        assert [stride for stride in range(257, 264)
                if record[4:8] == record[stride + 4:stride + 8]] == [257, 263], label
        second = record[269:273]
        assert len(second) == rows - 269 and (second != record[12:12 + len(second)]) == missed, label
        assert not record[275:279], label
        windows = tuple(record[stride + offset:stride + offset + 4]
                        for offset in (0, 5) for stride in (257, 263))
        assert tuple(len(window) for window in windows) == (4, 4, 4, rows - 268), label
        assert tuple(window == record[offset:offset + 4]
                     for offset, pair in zip((0, 5), (windows[:2], windows[2:]), strict=True)
                     for window in pair) == witnesses, label
        assert tuple(sum(a != b for a, b in zip(record, record[stride:]))
                     for stride in (257, 263)) == changes, label
        frozen_expected = frozen_incomplete_winner if label == "latest window incomplete" else 128
        assert NOMINATE(baseline, record, held) == frozen_expected, label
        expected = 128
        if label == "latest window incomplete":
            assert record[3:7] == record[260:264] and record[3:7] != record[266:270], label
            expected = 257
        assert NOMINATE(candidate, record, held) == expected, label


def verify_prior_disjoint_nominations(baseline, candidate, *, frozen_incomplete_winner=128):
    checked = 0
    for prime, seed, table, _, name, records in DISJOINT["CHECKPOINT"]["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                checked += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        for label, record in MODEL["compact_disjoint_controls"](source):
            incomplete = label == "latest window incomplete"
            frozen_expected = frozen_incomplete_winner if incomplete else 128
            assert NOMINATE(baseline, record, held) == frozen_expected, (name, label)
            expected = 257 if incomplete else 128
            assert NOMINATE(candidate, record, held) == expected, (name, label)
    assert checked == 1188
    print(f"Preserved {checked} complete-shorter second-window nominations.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #237 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        DISJOINT["verify_targets"](baseline, candidate, shorter_second=True, control_check=verify_controls)
        PREVIOUS["verify_boundary_pipes"](candidate, shorter_second=True)
        if args.with_history:
            verify_prior_disjoint_nominations(baseline, candidate)
            DISJOINT["verify_prior_nominations"](baseline, candidate)
            PREVIOUS["verify_previous_windows"](baseline, candidate)
            PREVIOUS["verify_latest_choices"](baseline, candidate)
            PROBE["verify_history"](baseline, candidate, study=237)
