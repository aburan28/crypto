"""Verify the length-269 selector, stream proofs, and prior choices under UBSan."""

import argparse
from itertools import product
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-absent-second-checkpoint.py"))
TWO = runpy.run_path(str(HERE / "compact-two-partial-windows-probes.py"))
OVERLAP, SHORTER, DISJOINT = TWO["OVERLAP"], TWO["SHORTER"], TWO["DISJOINT"]
MODEL, PROBE, PREVIOUS, NOMINATE = TWO["MODEL"], TWO["PROBE"], TWO["PREVIOUS"], TWO["NOMINATE"]


def verify_controls(baseline, candidate, source, held, *, baseline_offset_2_incomplete=128,
                    candidate_offset_2_incomplete=128):
    expectations = (
        (269, False, (True, False, True, False), (4, 4)),
        (269, True, (False, False, True, False), (4, 4)),
        (269, True, (False, False, False, False), (4, 4)),
        (268, True, (True, False, True, False), (3, 4)),
        (269, True, (True, False, True, False), (3, 3)),
        (269, True, (True, False, True, False), (4, 3)),
    )
    for (label, record), (rows, first_agrees, matches, changes) in zip(
            MODEL["compact_absent_second_controls"](source), expectations, strict=True):
        assert len(record) == rows, label
        first = record[267:271]
        assert len(first) == rows - 267 and (first == record[4:4 + len(first)]) == first_agrees, label
        assert not record[269:273] and not record[275:279], label
        windows = tuple((record[offset:offset + 4], record[stride + offset:stride + offset + 4])
                        for offset, stride in product((0, 2), (257, 263)))
        assert tuple(len(tail) for _, tail in windows) == (4, 4, 4, rows - 265), label
        assert tuple(head == tail for head, tail in windows) == matches, label
        assert tuple(sum(a != b for a, b in zip(record, record[stride:]))
                     for stride in (257, 263)) == changes, label
        expected = (baseline_offset_2_incomplete, candidate_offset_2_incomplete) if rows == 268 else (128, 128)
        assert (NOMINATE(baseline, record, held), NOMINATE(candidate, record, held)) == expected, label


def verify_visible_first_misses(baseline, candidate, *, checkpoint=CHECKPOINT):
    streams = list(checkpoint["corpus"](first_agrees=False))
    checkpoint["verify_geometry"](streams, first_agrees=False)
    checked = 0
    for _, _, _, _, name, records in streams:
        held = int(name.split("-")[0][-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 128, name
                checked += 1
    assert checked == 396
    print(f"All {checked} visible-first disagreement controls retained stride 128.", flush=True)


def verify_prior_two_partial_nominations(baseline, candidate):
    checked = 0
    for prime, seed, table, _, name, records in TWO["CHECKPOINT"]["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                checked += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        TWO["verify_controls"](baseline, candidate, source, held)
    assert checked == 396
    print(f"Preserved {checked} length-270 two-partial-window nominations.", flush=True)
    TWO["verify_isolated_controls"](baseline, candidate)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #241 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        DISJOINT["verify_targets"](baseline, candidate, absent_second=True, control_check=verify_controls)
        verify_visible_first_misses(baseline, candidate)
        TWO["verify_cold_bootstrap_rejections"](candidate, checkpoint=CHECKPOINT, offset=2)
        PREVIOUS["verify_boundary_pipes"](candidate, absent_second=True)
        if args.with_history:
            verify_prior_two_partial_nominations(baseline, candidate)
            TWO["verify_prior_overlap_nominations"](baseline, candidate, frozen_incomplete_winner=257)
            OVERLAP["verify_prior_shorter_nominations"](baseline, candidate, frozen_incomplete_winner=257)
            SHORTER["verify_prior_disjoint_nominations"](baseline, candidate, frozen_incomplete_winner=257)
            DISJOINT["verify_prior_nominations"](baseline, candidate)
            PREVIOUS["verify_previous_windows"](baseline, candidate)
            PREVIOUS["verify_latest_choices"](baseline, candidate)
            PROBE["verify_history"](baseline, candidate, study=241)
