"""Check the length-271 selector, stream proofs, and prior choices under UBSan."""

import argparse
from itertools import product
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-overlapping-window-checkpoint.py"))
SHORTER = runpy.run_path(str(HERE / "compact-shorter-second-probes.py"))
DISJOINT, MODEL, PROBE = SHORTER["DISJOINT"], SHORTER["MODEL"], SHORTER["PROBE"]
PREVIOUS, NOMINATE = SHORTER["PREVIOUS"], SHORTER["NOMINATE"]


def verify_controls(baseline, candidate, source, held, *, frozen_incomplete_winner=128):
    expectations = (
        (271, False, (True, False, True, False), (4, 4)),
        (271, True, (False, False, True, False), (4, 4)),
        (271, True, (False, False, False, False), (4, 4)),
        (271, True, (True, False, True, True), (4, 3)),
        (271, True, (True, True, True, True), (4, 0)),
        (270, True, (True, False, True, False), (4, 4)),
        (269, False, (True, False, True, False), (3, 4)),
        (271, True, (True, False, True, False), (3, 3)),
        (271, True, (True, False, True, False), (5, 4)),
    )
    for (label, record), (rows, missed, matches, changes) in zip(
            MODEL["compact_overlapping_window_controls"](source), expectations, strict=True):
        assert len(record) == rows, label
        leads = [stride for stride in range(257, 264)
                 if record[4:8] == record[stride + 4:stride + 8]]
        assert leads == ([257, 263] if rows == 271 else [257]), label
        second = record[269:273]
        assert len(second) == rows - 269, label
        assert (second != record[12:12 + len(second)]) == missed and not record[275:279], label
        windows = tuple((record[offset:offset + 4], record[stride + offset:stride + offset + 4])
                        for offset, stride in product((0, 3), (257, 263)))
        assert tuple(len(tail) for _, tail in windows) == (4, 4, 4, min(4, rows - 266)), label
        assert tuple(head == tail for head, tail in windows) == matches, label
        assert tuple(sum(a != b for a, b in zip(record, record[stride:]))
                     for stride in (257, 263)) == changes, label
        frozen_expected = frozen_incomplete_winner if label == "incomplete first prefix" else 128
        assert NOMINATE(baseline, record, held) == frozen_expected, label
        expected = 128
        if label == "incomplete first prefix":
            assert record[4:7] == record[267:270], label
            expected = 257
        assert NOMINATE(candidate, record, held) == expected, label


def verify_agreement(baseline, candidate):
    streams = list(CHECKPOINT["corpus"](agreement=True))
    CHECKPOINT["verify_geometry"](streams, agreement=True)
    checked = 0
    for _, _, _, _, name, records in streams:
        held = int(name.split("-")[0][-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 128, name
                checked += 1
    assert checked == 396
    print(f"All {checked} exact-budget visible-agreement controls retained stride 128.", flush=True)


def verify_prior_shorter_nominations(baseline, candidate, *, frozen_incomplete_winner=128):
    prior = runpy.run_path(str(HERE / "compact-shorter-second-checkpoint.py"))
    checked = 0
    for prime, seed, table, _, name, records in prior["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                checked += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        SHORTER["verify_controls"](baseline, candidate, source, held,
                                  frozen_incomplete_winner=frozen_incomplete_winner)
    assert checked == 396
    print(f"Preserved {checked} length-272 shorter-second nominations.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #238 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        DISJOINT["verify_targets"](baseline, candidate, overlapping_window=True, control_check=verify_controls)
        verify_agreement(baseline, candidate)
        PREVIOUS["verify_boundary_pipes"](candidate, overlapping_window=True)
        if args.with_history:
            verify_prior_shorter_nominations(baseline, candidate)
            SHORTER["verify_prior_disjoint_nominations"](baseline, candidate, frozen_incomplete_winner=257)
            DISJOINT["verify_prior_nominations"](baseline, candidate)
            PREVIOUS["verify_previous_windows"](baseline, candidate)
            PREVIOUS["verify_latest_choices"](baseline, candidate)
            PROBE["verify_history"](baseline, candidate, study=238)
