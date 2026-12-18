"""Check the latest common anchor and earlier selections with UBSan probes."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from os import fdopen, pipe
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-latest-anchor-checkpoint.py"))
PROBE = runpy.run_path(str(HERE / "compact-earlier-anchor-probes.py"))
MODEL, LAYOUT = CHECKPOINT["MODEL"], CHECKPOINT["LAYOUT"]
NOMINATE = PROBE["nomination"]


def verify_previous_windows(baseline, candidate):
    checked = Counter()
    families = (("compactthirdearly", (285, 286, 287, 288)),
                ("compactthirdheld", (289, 290, 292, 294)),
                ("compactthirdtie", (289, 290, 292, 294)))
    for prime, seed in product(LAYOUT.primes, PROBE["TIMING"]["SEEDS"]):
        table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
        for family, lengths in families:
            for rows, held, placement in product(lengths, (257, 263), ("start", "offset")):
                name = f"{family}{rows}{held}-{placement}"
                records = MODEL["periodic_records"](table, seed, prime, name)
                for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                    if short:
                        expected = NOMINATE(baseline, record, held)
                        assert expected in (257, 263) and NOMINATE(candidate, record, held) == expected, name
                        checked[family] += 1
                if family == "compactthirdearly":
                    for label, control in MODEL["compact_earlier_window_controls"](records[3]):
                        assert NOMINATE(baseline, control, held) == NOMINATE(candidate, control, held), (name, label)
                        checked["earlier controls"] += 1
    assert checked == {"compactthirdearly": 1584, "compactthirdheld": 1584,
                       "compactthirdtie": 1584, "earlier controls": 720}, checked
    print(dict(checked), flush=True)


def verify_latest_choices(baseline, candidate):
    checked = Counter()
    for _, _, _, _, name, records in CHECKPOINT["corpus"]():
        held, winner = int(name.split("-")[0][-6:-3]), int(name.split("-")[0][-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert all(NOMINATE(library, record, held) == winner for library in (baseline, candidate)), name
                checked["prior latest nominations"] += 1
        for label, control in MODEL["compact_latest_window_controls"](records[3]):
            assert all(NOMINATE(library, control, held) == 128 for library in (baseline, candidate)), (name, label)
            checked["prior latest controls"] += 1
    assert checked == {"prior latest nominations": 3960, "prior latest controls": 1800}, checked
    print(dict(checked), flush=True)


def verify_targets(baseline, candidate, *, boundary=False, partial=False):
    checkpoint = runpy.run_path(str(HERE / "compact-boundary-anchor-checkpoint.py")) if boundary else CHECKPOINT
    prefix = "compactthirdboundary" if boundary else "compactthirdlatest"
    controls = MODEL["compact_boundary_window_controls" if boundary else "compact_latest_window_controls"]
    winner_option = "boundary_winner" if boundary else "latest_winner"
    rejection_labels = {"malformed proof seed", "malformed changed tail"}
    if not boundary:
        rejection_labels.add("malformed proof anchor row")
    streams = list(checkpoint["corpus"]())
    checkpoint["verify_geometry"](streams)
    checked = Counter()
    native = PROBE["reader"](candidate)
    with TemporaryFile(buffering=0) as stream:
        for prime, seed, table, _, name, records in streams:
            geometry, placement = name.removeprefix(prefix).split("-")
            rows, held, winner = (int(geometry[index:index + 3]) for index in (0, 3, 6))
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if short:
                    assert NOMINATE(baseline, record, held) == (winner if partial else 128), name
                    assert NOMINATE(candidate, record, held) == winner, name
                    checked["target nominations"] += 1
            for label, control in controls(records[3]):
                expected = 257 if partial and label == "incomplete second window" else 128
                assert NOMINATE(baseline, control, held) == 128, (name, label)
                assert NOMINATE(candidate, control, held) == expected, (name, label)
                checked["short controls"] += 1
            for label, payload, expected in MODEL["compact_third_tie_cases"](
                    table, seed, prime, rows, held, placement, **{winner_option: winner}):
                assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT) == expected
                for cap in PROBE["CAPS"]:
                    PROBE["replace_stream"](stream, payload)
                    candidate.reset_probes()
                    valid = native(table, stream.fileno(), 16, prime, cap)
                    assert valid == expected, (name, label, cap)
                    checked["stream decisions"] += 1
                    if label == "target":
                        assert candidate.read_probe(8) and candidate.read_probe(9), (name, cap)
                        assert candidate.read_probe(7 if held == winner else 6) == 1, (name, cap)
                        checked["both slots replayed"] += 1
                    if label in rejection_labels:
                        assert candidate.read_probe(1), (name, cap, label)
                        checked["proof rejections"] += 1
    expected = ({"target nominations": 792, "short controls": 432, "stream decisions": 4896,
                 "both slots replayed": 288, "proof rejections": 576} if boundary else
                {"target nominations": 3960, "short controls": 1800, "stream decisions": 24480,
                 "both slots replayed": 1440, "proof rejections": 4320})
    assert checked == expected, checked
    print(dict(checked), flush=True)


def write_pipe(descriptor, payload):
    with fdopen(descriptor, "wb", buffering=0) as sink:
        for start in range(0, len(payload), 113):
            sink.write(payload[start:start + 113])


def verify_boundary_pipes(candidate, *, partial=False, disjoint=False, shorter_second=False,
                          overlapping_window=False, two_partial_windows=False, absent_second=False,
                          asymmetric_budget=False, one_common_window=False, three_row_overlap=False,
                          zero_shorter_changes=False, one_row_overlap=False, warm_no_overlap=False,
                          warm_final_row=False, warm_complete_window=False, warm_partial_window=False,
                          warm_shifted_seed=False, warm_single_row=False):
    reader = PROBE["reader"](candidate)
    seed = PROBE["TIMING"]["SEEDS"][0]
    labels = {"target", "partial header", "partial body"}
    decisions = 0
    if warm_single_row:
        lengths, winners, winner_option = (258,), (True,), "warm_single_row"
    elif warm_shifted_seed:
        lengths, winners, winner_option = (259,), (True,), "warm_shifted_seed"
    elif warm_partial_window:
        lengths, winners, winner_option = (260,), (True,), "warm_partial_window"
    elif warm_complete_window:
        lengths, winners, winner_option = (261,), (True,), "warm_complete_window"
    elif warm_final_row:
        lengths, winners, winner_option = (262,), (True,), "warm_final_row"
    elif warm_no_overlap:
        lengths, winners, winner_option = (263,), (True,), "warm_no_overlap"
    elif one_row_overlap:
        lengths, winners, winner_option = (264,), (True,), "one_row_overlap"
    elif zero_shorter_changes:
        lengths, winners, winner_option = (265,), (True,), "zero_shorter_changes"
    elif three_row_overlap:
        lengths, winners, winner_option = (266,), (True,), "three_row_overlap"
    elif one_common_window:
        lengths, winners, winner_option = (267,), (True,), "one_common_window"
    elif asymmetric_budget:
        lengths, winners, winner_option = (268,), (True,), "asymmetric_budget"
    elif absent_second:
        lengths, winners, winner_option = (269,), (True,), "absent_second"
    elif two_partial_windows:
        lengths, winners, winner_option = (270,), (True,), "two_partial_windows"
    elif overlapping_window:
        lengths, winners, winner_option = (271,), (True,), "overlapping_window"
    elif shorter_second:
        lengths, winners, winner_option = (272,), (True,), "shorter_second"
    elif disjoint:
        lengths, winners, winner_option = range(273, 276), (True,), "disjoint_window"
    elif partial:
        lengths, winners, winner_option = range(276, 279), (257, 263), "partial_winner"
    else:
        lengths, winners, winner_option = (279,), (257, 263), "boundary_winner"
    with ThreadPoolExecutor(max_workers=1) as writers:
        for prime in LAYOUT.primes:
            table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
            for rows, held, winner in product(lengths, (257, 263), winners):
                for label, payload, expected in MODEL["compact_third_tie_cases"](
                        table, seed, prime, rows, held, "start", **{winner_option: winner}):
                    if label not in labels:
                        continue
                    assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT) == expected
                    for cap in PROBE["CAPS"]:
                        ingest, produce = pipe()
                        with fdopen(ingest, "rb", buffering=0) as source:
                            written = writers.submit(write_pipe, produce, payload)
                            candidate.reset_probes()
                            accepted = reader(table, source.fileno(), 16, prime, cap)
                        assert accepted == expected, (prime, rows, held, winner, label, cap)
                        written.result()
                        decisions += 1
    assert decisions == 72 * len(lengths) * len(winners)
    print(f"{decisions} UBSan pipe decisions matched affine replay", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #233 native source directory")
    parser.add_argument("--with-history", action="store_true", help="include the historical path counters")
    parser.add_argument("--boundary-window", action="store_true", help="check the length-279 study against PR #234")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        verify_targets(baseline, candidate, boundary=args.boundary_window)
        verify_previous_windows(baseline, candidate)
        if args.boundary_window:
            verify_latest_choices(baseline, candidate)
            verify_boundary_pipes(candidate)
        if args.with_history:
            PROBE["verify_history"](baseline, candidate, study=234 if args.boundary_window else 233)
