"""Check partial second-window nominations and exact stream proofs under UBSan."""

import argparse
from collections import Counter
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-partial-second-checkpoint.py"))
PREVIOUS = runpy.run_path(str(HERE / "compact-latest-anchor-probes.py"))
MODEL, LAYOUT = CHECKPOINT["MODEL"], CHECKPOINT["LAYOUT"]
PROBE = PREVIOUS["PROBE"]
NOMINATE = PROBE["nomination"]


def verify_controls(baseline, candidate, source, held):
    expectations = (
        (278, True, (True, True), 4), (276, True, (False, False), 4),
        (278, False, (True, False), 4), (275, False, (True, False), 4),
        (276, True, (True, False), 3), (276, True, (True, False), 5),
    )
    for (label, record), (rows, mismatch, matches, changes) in zip(
            MODEL["compact_partial_second_controls"](source), expectations, strict=True):
        assert len(record) == rows, label
        assert [stride for stride in range(257, 264)
                if record[4:8] == record[stride + 4:stride + 8]] == [257, 263], label
        assert record[269:273] != record[12:16], label
        visible = record[275:279]
        assert (visible != record[12:12 + len(visible)]) == mismatch, label
        offset = rows - 268 if rows > 275 else 9
        for stride, match in zip((257, 263), matches, strict=True):
            witness = record[stride + offset:stride + offset + 4]
            assert len(witness) == min(4, rows - stride - offset), label
            assert (witness == record[offset:offset + 4]) == match, label
            assert sum(a != b for a, b in zip(record, record[stride:])) == changes, label
        assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 128, label


def verify_targets(baseline, candidate):
    streams = list(CHECKPOINT["corpus"]())
    CHECKPOINT["verify_geometry"](streams)
    reader = PROBE["reader"](candidate)
    checked = Counter()
    rejections = {"malformed proof seed", "malformed changed tail", "malformed final change"}
    with TemporaryFile(buffering=0) as stream:
        for prime, seed, table, _, name, records in streams:
            shape, placement = name.removeprefix("compactthirdpartial").split("-")
            rows, held, winner = (int(shape[index:index + 3]) for index in (0, 3, 6))
            source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
            verify_controls(baseline, candidate, source, held)
            checked["short controls"] += 6
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if short:
                    assert NOMINATE(baseline, record, held) == 128, name
                    assert NOMINATE(candidate, record, held) == winner, name
                    checked["target nominations"] += 1
            for label, payload, expected in MODEL["compact_third_tie_cases"](
                    table, seed, prime, rows, held, placement, partial_winner=winner):
                assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT) == expected
                for cap in PROBE["CAPS"]:
                    context = (name, prime.bit_length(), seed, label, cap)
                    PROBE["replace_stream"](stream, payload)
                    candidate.reset_probes()
                    assert reader(table, stream.fileno(), 16, prime, cap) == expected, context
                    checked["stream decisions"] += 1
                    if label == "target":
                        assert candidate.read_probe(8) and candidate.read_probe(9), context
                        assert candidate.read_probe(7 if held == winner else 6) == 1, context
                        checked["both slots replayed"] += 1
                    if label in rejections:
                        assert candidate.read_probe(1), context
                        checked["proof rejections"] += 1
    assert checked == {"target nominations": 2376, "short controls": 1296, "stream decisions": 14688,
                       "both slots replayed": 864, "proof rejections": 2592}, checked
    print(dict(checked), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #235 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        verify_targets(baseline, candidate)
        PREVIOUS["verify_boundary_pipes"](candidate, partial=True)
        if args.with_history:
            PREVIOUS["verify_targets"](baseline, candidate, boundary=True, partial=True)
            PREVIOUS["verify_previous_windows"](baseline, candidate)
            PREVIOUS["verify_latest_choices"](baseline, candidate)
            PREVIOUS["verify_boundary_pipes"](candidate)
            PROBE["verify_history"](baseline, candidate, study=235)
