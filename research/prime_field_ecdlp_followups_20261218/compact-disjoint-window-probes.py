"""Check the disjoint earlier-window selector and stream proofs under UBSan."""

import argparse
from collections import Counter
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-disjoint-window-checkpoint.py"))
PARTIAL = runpy.run_path(str(HERE / "compact-partial-second-probes.py"))
PREVIOUS = PARTIAL["PREVIOUS"]
MODEL, LAYOUT = CHECKPOINT["MODEL"], CHECKPOINT["LAYOUT"]
PROBE = PARTIAL["PROBE"]
NOMINATE = PROBE["nomination"]


def verify_controls(baseline, candidate, source, held):
    expectations = (
        (273, (False, False, True, False), 4), (273, (True, False, False, False), 4),
        (273, (True, False, True, True), 4), (275, (True, True, True, False), 4),
        (272, (True, False, True, False), 4), (273, (True, False, True, False), 3),
    )
    for (label, record), (rows, matches, changes) in zip(
            MODEL["compact_disjoint_controls"](source), expectations, strict=True):
        assert len(record) == rows, label
        assert [stride for stride in range(257, 264)
                if record[4:8] == record[stride + 4:stride + 8]] == [257, 263], label
        assert not record[275:279], label
        second = record[269:273]
        assert len(second) == min(4, rows - 269) and second != record[12:12 + len(second)], label
        offsets = (0, max(6, rows - 267))
        windows = tuple(record[stride + offset:stride + offset + 4]
                        for offset in offsets for stride in (257, 263))
        assert tuple(len(window) for window in windows) == (4, 4, 4, 3 if rows == 272 else 4), label
        assert tuple(window == record[offset:offset + 4]
                     for offset, pair in zip(offsets, (windows[:2], windows[2:]), strict=True)
                     for window in pair) == matches, label
        assert all(sum(a != b for a, b in zip(record, record[stride:])) == changes
                   for stride in (257, 263)), label
        assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 128, label


def verify_targets(baseline, candidate, *, shorter_second=False, overlapping_window=False,
                   two_partial_windows=False, absent_second=False, asymmetric_budget=False,
                   one_common_window=False, three_row_overlap=False, zero_shorter_changes=False, one_row_overlap=False,
                   warm_no_overlap=False, warm_final_row=False, warm_complete_window=False,
                   warm_partial_window=False, warm_shifted_seed=False, warm_single_row=False,
                   control_check=verify_controls):
    if warm_single_row:
        checkpoint = runpy.run_path(str(HERE / "compact-warm-single-row-checkpoint.py"))
        case_options = {"warm_single_row": True}
        expected_counts = {"target nominations": 396, "short controls": 108, "stream decisions": 1872,
                           "both slots replayed": 144, "proof rejections": 288}
        controls_per_stream = 3
    elif warm_shifted_seed:
        checkpoint = runpy.run_path(str(HERE / "compact-warm-shifted-seed-checkpoint.py"))
        case_options = {"warm_shifted_seed": True}
        expected_counts = {"target nominations": 396, "short controls": 108, "stream decisions": 1872,
                           "both slots replayed": 144, "proof rejections": 288}
        controls_per_stream = 3
    elif warm_partial_window:
        checkpoint = runpy.run_path(str(HERE / "compact-warm-partial-window-checkpoint.py"))
        case_options = {"warm_partial_window": True}
        expected_counts = {"target nominations": 396, "short controls": 108, "stream decisions": 1872,
                           "both slots replayed": 144, "proof rejections": 288}
        controls_per_stream = 3
    elif warm_complete_window:
        checkpoint = runpy.run_path(str(HERE / "compact-warm-complete-window-checkpoint.py"))
        case_options = {"warm_complete_window": True}
        expected_counts = {"target nominations": 396, "short controls": 108, "stream decisions": 1872,
                           "both slots replayed": 144, "proof rejections": 288}
        controls_per_stream = 3
    elif warm_final_row:
        checkpoint = runpy.run_path(str(HERE / "compact-warm-final-row-checkpoint.py"))
        case_options = {"warm_final_row": True}
        expected_counts = {"target nominations": 396, "short controls": 144, "stream decisions": 2016,
                           "both slots replayed": 144, "proof rejections": 288}
        controls_per_stream = 4
    elif warm_no_overlap:
        checkpoint = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        case_options = {"warm_no_overlap": True}
        expected_counts = {"target nominations": 396, "short controls": 180, "stream decisions": 2160,
                           "both slots replayed": 144, "proof rejections": 288}
        controls_per_stream = 5
    elif absent_second or asymmetric_budget or one_common_window or three_row_overlap or zero_shorter_changes or one_row_overlap:
        study = ("one-row-overlap" if one_row_overlap else "zero-shorter-changes" if zero_shorter_changes
                 else "three-row-overlap" if three_row_overlap
                 else "one-common-window" if one_common_window
                 else "asymmetric-budget" if asymmetric_budget else "absent-second")
        checkpoint = runpy.run_path(str(HERE / f"compact-{study}-checkpoint.py"))
        case_options = {study.replace("-", "_"): True}
        expected_counts = {"target nominations": 396, "short controls": 216, "stream decisions": 2592,
                           "both slots replayed": 144, "proof rejections": 576}
        if three_row_overlap:
            expected_counts.update({"stream decisions": 2304, "proof rejections": 432})
        if zero_shorter_changes or one_row_overlap:
            expected_counts.update({"stream decisions": 2304, "proof rejections": 288})
        controls_per_stream = 6
    elif two_partial_windows:
        checkpoint = runpy.run_path(str(HERE / "compact-two-partial-windows-checkpoint.py"))
        case_options = {"two_partial_windows": True}
        expected_counts = {"target nominations": 396, "short controls": 252, "stream decisions": 2736,
                           "both slots replayed": 144, "proof rejections": 576}
        controls_per_stream = 7
    elif overlapping_window:
        checkpoint = runpy.run_path(str(HERE / "compact-overlapping-window-checkpoint.py"))
        case_options = {"overlapping_window": True}
        expected_counts = {"target nominations": 396, "short controls": 324, "stream decisions": 3024,
                           "both slots replayed": 144, "proof rejections": 576}
        controls_per_stream = 9
    elif shorter_second:
        checkpoint = runpy.run_path(str(HERE / "compact-shorter-second-checkpoint.py"))
        case_options = {"shorter_second": True}
        expected_counts = {"target nominations": 396, "short controls": 288, "stream decisions": 2736,
                           "both slots replayed": 144, "proof rejections": 432}
        controls_per_stream = 8
    else:
        checkpoint = CHECKPOINT
        case_options = {"disjoint_window": True}
        expected_counts = {"target nominations": 1188, "short controls": 648, "stream decisions": 7488,
                           "both slots replayed": 432, "proof rejections": 1440}
        controls_per_stream = 6
    streams = list(checkpoint["corpus"]())
    checkpoint["verify_geometry"](streams)
    reader = PROBE["reader"](candidate)
    checked = Counter()
    rejections = {"malformed proof seed", "malformed changed tail", "malformed final change",
                  "malformed displaced row and witness copy", "malformed offset-3 row and witness copy",
                  "malformed offset-2 row and witness copy", "malformed offset-1 row and witness copy",
                  "malformed offset-0 row and witness copy"}
    with TemporaryFile(buffering=0) as stream:
        for prime, seed, table, _, name, records in streams:
            shape, placement = name.split("-")
            rows, held = int(shape[-6:-3]), int(shape[-3:])
            source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
            control_check(baseline, candidate, source, held)
            checked["short controls"] += controls_per_stream
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if short:
                    assert NOMINATE(baseline, record, held) == 128, name
                    assert NOMINATE(candidate, record, held) == 257, name
                    checked["target nominations"] += 1
            for label, payload, expected in MODEL["compact_third_tie_cases"](
                    table, seed, prime, rows, held, placement, **case_options):
                assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT) == expected
                for cap in PROBE["CAPS"]:
                    context = (name, prime.bit_length(), seed, label, cap)
                    PROBE["replace_stream"](stream, payload)
                    candidate.reset_probes()
                    assert reader(table, stream.fileno(), 16, prime, cap) == expected, context
                    checked["stream decisions"] += 1
                    if label == "target":
                        assert candidate.read_probe(8) and candidate.read_probe(9), context
                        assert candidate.read_probe(7 if held == 257 else 6) == 1, context
                        checked["both slots replayed"] += 1
                    if label in rejections:
                        assert candidate.read_probe(1), context
                        checked["proof rejections"] += 1
    assert checked == expected_counts, checked
    print(dict(checked), flush=True)


def verify_prior_nominations(baseline, candidate):
    boundary = runpy.run_path(str(HERE / "compact-boundary-anchor-checkpoint.py"))
    checked = Counter()
    for label, checkpoint in (("partial", PARTIAL["CHECKPOINT"]), ("boundary", boundary)):
        for prime, seed, table, _, name, records in checkpoint["corpus"]():
            shape, placement = name.split("-")
            held, winner = int(shape[-6:-3]), int(shape[-3:])
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if short:
                    assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == winner, name
                    checked[label] += 1
            if label == "partial":
                source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
                PARTIAL["verify_controls"](baseline, candidate, source, held)
            else:
                for control, record in MODEL["compact_boundary_window_controls"](records[3]):
                    expected = 257 if control == "incomplete second window" else 128
                    assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == expected, control
    assert checked == {"partial": 2376, "boundary": 792}, checked
    print(f"Preserved {checked['partial']} visible-partial and {checked['boundary']} boundary nominations.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #236 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        verify_targets(baseline, candidate)
        PREVIOUS["verify_boundary_pipes"](candidate, disjoint=True)
        if args.with_history:
            verify_prior_nominations(baseline, candidate)
            PREVIOUS["verify_previous_windows"](baseline, candidate)
            PREVIOUS["verify_latest_choices"](baseline, candidate)
            PROBE["verify_history"](baseline, candidate, study=236)
