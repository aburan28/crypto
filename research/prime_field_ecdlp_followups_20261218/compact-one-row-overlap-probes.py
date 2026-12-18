"""Verify length-264 nomination, cold retention, and historical paths under UBSan."""

import argparse
from itertools import product
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-one-row-overlap-checkpoint.py"))
ZERO = runpy.run_path(str(HERE / "compact-zero-shorter-changes-probes.py"))
THREE = ZERO["THREE"]
COMMON = THREE["COMMON"]
ASYMMETRIC = COMMON["ASYMMETRIC"]
ABSENT = ASYMMETRIC["ABSENT"]
MODEL, PROBE, NOMINATE = ASYMMETRIC["MODEL"], ASYMMETRIC["PROBE"], ASYMMETRIC["NOMINATE"]


def verify_controls(baseline, candidate, source, held):
    expectations = (
        (264, (False, False, True, False, True), (1, 1)),
        (264, (True, False, True, False, True), (0, 0)),
        (264, (False, False, False, False, True), (1, 1)),
        (263, (True, False, True, False, True), (0, 0)),
        (264, (True, False, True, False, False), (1, 1)),
        (264, (True, False, False, False, False), (1, 1)),
    )
    for (label, record), (rows, matches, changes) in zip(
            MODEL["compact_one_row_overlap_controls"](source), expectations, strict=True):
        assert len(record) == rows and not record[267:271], label
        windows = tuple((record[offset:offset + 4], record[stride + offset:stride + offset + 4])
                        for offset, stride in product((0, 1), (257, 263)))
        assert tuple(len(tail) for _, tail in windows) == (4, rows - 263, 4, 0), label
        first = record[261:265]
        assert len(first) == rows - 261, label
        assert tuple(head == tail for head, tail in windows) + (record[4:4 + len(first)] == first,) == matches, label
        assert tuple(sum(a != b for a, b in zip(record, record[stride:]))
                     for stride in (257, 263)) == changes, label
        assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 128, label


def verify_cold_257(candidate):
    reader = PROBE["reader"](candidate)
    checked = 0
    with TemporaryFile(buffering=0) as stream:
        for prime, seed, table, identity, name, records in CHECKPOINT["corpus"]():
            if not name.split("-")[0].endswith("257"):
                continue
            cold = records[0]
            first_miss, one_change, malformed = cold.copy(), cold.copy(), cold.copy()
            first_miss[-1] = next(row for row in cold if row != cold[6])
            one_change[257] = cold[0]
            left, right, result = malformed[112]
            malformed[112] = (left, right, 1 if result != 1 else 2)
            cases = ((cold, True, 1, 0), (first_miss, True, 0, 0),
                     (one_change, True, 0, 0), (malformed, False, 0, 1))
            for record, accepted, retained, rejected in cases:
                payload = MODEL["certificate"](identity, record)
                assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"],
                                       layout=CHECKPOINT["LAYOUT"]) == accepted, name
                for cap in PROBE["CAPS"]:
                    context = name, prime.bit_length(), seed, cap, retained, rejected
                    PROBE["replace_stream"](stream, payload)
                    candidate.reset_probes()
                    assert reader(table, stream.fileno(), 1, prime, cap) == accepted, context
                    assert candidate.read_probe(2) == retained and candidate.read_probe(1) == rejected, context
                    checked += 1
    assert checked == 288
    print(f"Verified {checked} cold stride-257 decisions with exact, missing, or invalid evidence.", flush=True)


def verify_history(baseline, candidate):
    checkpoint = ZERO["CHECKPOINT"]
    checked = 0
    for prime, seed, table, _, name, records in checkpoint["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                checked += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        ZERO["verify_controls"](baseline, candidate, source, held, candidate_incomplete_overlap=257)
    assert checked == 396
    print(f"Preserved {checked} length-265 nominations.", flush=True)
    COMMON["verify_independent_controls"](baseline, candidate, checkpoint=checkpoint)
    ZERO["verify_history"](baseline, candidate, study=246)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #246 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](baseline, candidate, one_row_overlap=True, control_check=verify_controls)
        COMMON["verify_independent_controls"](baseline, candidate, checkpoint=CHECKPOINT)
        ASYMMETRIC["verify_cold_witness"](candidate, checkpoint=CHECKPOINT, offset=0, width=1)
        verify_cold_257(candidate)
        ABSENT["TWO"]["verify_cold_bootstrap_rejections"](candidate, checkpoint=CHECKPOINT, offset=0, width=1)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, one_row_overlap=True)
        if args.with_history:
            verify_history(baseline, candidate)
