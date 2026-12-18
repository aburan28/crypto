"""Check the length-270 selector, stream proofs, and prior choices under UBSan."""

import argparse
from itertools import product
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-two-partial-windows-checkpoint.py"))
OVERLAP = runpy.run_path(str(HERE / "compact-overlapping-window-probes.py"))
SHORTER, DISJOINT = OVERLAP["SHORTER"], OVERLAP["DISJOINT"]
MODEL, PROBE = OVERLAP["MODEL"], OVERLAP["PROBE"]
PREVIOUS, NOMINATE = OVERLAP["PREVIOUS"], OVERLAP["NOMINATE"]


def verify_controls(baseline, candidate, source, held):
    expectations = (
        (270, True, False, (True, False, True, False), (4, 4)),
        (270, False, True, (True, False, True, False), (4, 4)),
        (270, True, True, (False, False, True, False), (4, 4)),
        (270, True, True, (False, False, False, False), (4, 4)),
        (269, True, False, (True, False, True, False), (3, 4)),
        (270, True, True, (True, False, True, False), (3, 3)),
        (270, True, True, (True, False, True, False), (5, 4)),
    )
    for (label, record), (rows, first_agrees, second_misses, matches, changes) in zip(
            MODEL["compact_two_partial_window_controls"](source), expectations, strict=True):
        assert len(record) == rows, label
        first, second = record[267:271], record[269:273]
        assert len(first) == rows - 267 and (first == record[4:4 + len(first)]) == first_agrees, label
        assert len(second) == rows - 269 and (second != record[12:12 + len(second)]) == second_misses, label
        assert not record[275:279], label
        windows = tuple((record[offset:offset + 4], record[stride + offset:stride + offset + 4])
                        for offset, stride in product((0, 3), (257, 263)))
        assert tuple(len(tail) for _, tail in windows) == (4, 4, 4, rows - 266), label
        assert tuple(head == tail for head, tail in windows) == matches, label
        assert tuple(sum(a != b for a, b in zip(record, record[stride:]))
                     for stride in (257, 263)) == changes, label
        assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 128, label


def verify_isolated_controls(baseline, candidate):
    for shape in ("second agreement", "first miss"):
        streams = list(CHECKPOINT["corpus"](shape))
        CHECKPOINT["verify_geometry"](streams, shape)
        checked = 0
        for _, _, _, _, name, records in streams:
            held = int(name.split("-")[0][-3:])
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if short:
                    assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 128, name
                    checked += 1
        assert checked == 396
        print(f"All {checked} {shape} controls retained stride 128.", flush=True)


def verify_cold_bootstrap_rejections(candidate, *, checkpoint=CHECKPOINT, offset=3, width=4):
    reader = PROBE["reader"](candidate)
    layout = checkpoint["LAYOUT"]
    tail = 263 + offset
    checked = 0
    with TemporaryFile(buffering=0) as stream:
        for prime, seed, table, identity, name, records in checkpoint["corpus"]():
            if not name.split("-")[0].endswith("263"):
                continue
            cold = records[0].copy()
            left, right, result = cold[offset]
            cold[offset] = cold[tail] = (left, right, 1 if result != 1 else 2)
            assert cold[offset:offset + width] == cold[tail:tail + width], name
            payload = b"".join(MODEL["certificate"](identity, record) for record in (cold, *records[1:]))
            assert not MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=layout), name
            for cap in PROBE["CAPS"]:
                context = name, prime.bit_length(), seed, cap
                PROBE["replace_stream"](stream, payload)
                candidate.reset_probes()
                assert not reader(table, stream.fileno(), 16, prime, cap), context
                assert candidate.read_probe(1) == 1, context
                checked += 1
    assert checked == 72
    print(f"All {checked} malformed cold bootstrap witnesses rejected without changing retained state.", flush=True)


def verify_prior_overlap_nominations(baseline, candidate, *, frozen_incomplete_winner=128):
    checked = 0
    for prime, seed, table, _, name, records in OVERLAP["CHECKPOINT"]["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                checked += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        OVERLAP["verify_controls"](baseline, candidate, source, held,
                                  frozen_incomplete_winner=frozen_incomplete_winner)
    assert checked == 396
    print(f"Preserved {checked} length-271 overlapping-window nominations.", flush=True)
    OVERLAP["verify_agreement"](baseline, candidate)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #239 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        DISJOINT["verify_targets"](baseline, candidate, two_partial_windows=True, control_check=verify_controls)
        verify_isolated_controls(baseline, candidate)
        verify_cold_bootstrap_rejections(candidate)
        PREVIOUS["verify_boundary_pipes"](candidate, two_partial_windows=True)
        if args.with_history:
            verify_prior_overlap_nominations(baseline, candidate)
            OVERLAP["verify_prior_shorter_nominations"](baseline, candidate, frozen_incomplete_winner=257)
            SHORTER["verify_prior_disjoint_nominations"](baseline, candidate, frozen_incomplete_winner=257)
            DISJOINT["verify_prior_nominations"](baseline, candidate)
            PREVIOUS["verify_previous_windows"](baseline, candidate)
            PREVIOUS["verify_latest_choices"](baseline, candidate)
            PROBE["verify_history"](baseline, candidate, study=239)
