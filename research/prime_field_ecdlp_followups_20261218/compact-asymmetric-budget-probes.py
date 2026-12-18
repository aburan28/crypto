"""Verify length-268 nomination, cold retention, and historical paths under UBSan."""

import argparse
from itertools import product
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-asymmetric-budget-checkpoint.py"))
ABSENT = runpy.run_path(str(HERE / "compact-absent-second-probes.py"))
MODEL, PROBE, NOMINATE = ABSENT["MODEL"], ABSENT["PROBE"], ABSENT["NOMINATE"]


def verify_controls(baseline, candidate, source, held, *, baseline_offset_1_incomplete=128,
                    candidate_offset_1_incomplete=128):
    expectations = (
        (268, False, (True, False, True, False), (3, 4)),
        (268, True, (False, False, True, False), (4, 4)),
        (268, True, (False, False, False, False), (4, 4)),
        (267, False, (True, False, True, False), (2, 4)),
        (268, True, (True, False, True, False), (2, 4)),
        (268, True, (True, False, True, False), (3, 3)),
    )
    for (label, record), (rows, first_agrees, matches, changes) in zip(
            MODEL["compact_asymmetric_budget_controls"](source), expectations, strict=True):
        assert len(record) == rows and not record[269:273] and not record[275:279], label
        assert record[4:8] == record[261:265], label
        first = record[267:271]
        assert len(first) == rows - 267 and (first == record[4:5]) == first_agrees, label
        windows = tuple((record[offset:offset + 4], record[stride + offset:stride + offset + 4])
                        for offset, stride in product((0, 1), (257, 263)))
        assert tuple(len(tail) for _, tail in windows) == (4, 4, 4, rows - 264), label
        assert tuple(head == tail for head, tail in windows) == matches, label
        assert tuple(sum(a != b for a, b in zip(record, record[stride:]))
                     for stride in (257, 263)) == changes, label
        expected = (baseline_offset_1_incomplete, candidate_offset_1_incomplete) if rows == 267 else (128, 128)
        assert (NOMINATE(baseline, record, held), NOMINATE(candidate, record, held)) == expected, label


def verify_cold_witness(candidate, *, checkpoint=CHECKPOINT, offset=1, width=4):
    reader = PROBE["reader"](candidate)
    layout = checkpoint["LAYOUT"]
    tail = 263 + offset
    checked = 0
    with TemporaryFile(buffering=0) as stream:
        for prime, seed, table, identity, name, records in checkpoint["corpus"]():
            if not name.split("-")[0].endswith("263"):
                continue
            cold = records[0]
            missing = cold.copy()
            missing[-1] = next(row for row in cold if row != cold[offset + width - 1])
            assert cold[offset:offset + width] == cold[tail:tail + width], name
            assert missing[offset:offset + width] != missing[tail:tail + width], name
            for record, retained in ((cold, 1), (missing, 0), (cold[:-1], 0)):
                payload = MODEL["certificate"](identity, record)
                assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=layout), name
                for cap in PROBE["CAPS"]:
                    context = name, prime.bit_length(), seed, len(record), retained, cap
                    PROBE["replace_stream"](stream, payload)
                    candidate.reset_probes()
                    assert reader(table, stream.fileno(), 1, prime, cap), context
                    assert candidate.read_probe(3) == retained, context
                    checked += 1
    assert checked == 216
    print(f"Verified {checked} cold admissions with complete, missing, and truncated witnesses.", flush=True)


def verify_history(baseline, candidate, *, study=242):
    checked = 0
    earlier_choice = 257 if study >= 243 else 128
    for prime, seed, table, _, name, records in ABSENT["CHECKPOINT"]["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                checked += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        ABSENT["verify_controls"](baseline, candidate, source, held,
                                  baseline_offset_2_incomplete=earlier_choice, candidate_offset_2_incomplete=257)
    assert checked == 396
    print(f"Preserved {checked} length-269 nominations.", flush=True)
    ABSENT["verify_visible_first_misses"](baseline, candidate)
    ABSENT["verify_prior_two_partial_nominations"](baseline, candidate)
    ABSENT["TWO"]["verify_prior_overlap_nominations"](baseline, candidate, frozen_incomplete_winner=257)
    ABSENT["OVERLAP"]["verify_prior_shorter_nominations"](baseline, candidate, frozen_incomplete_winner=257)
    ABSENT["SHORTER"]["verify_prior_disjoint_nominations"](baseline, candidate, frozen_incomplete_winner=257)
    ABSENT["DISJOINT"]["verify_prior_nominations"](baseline, candidate)
    ABSENT["PREVIOUS"]["verify_previous_windows"](baseline, candidate)
    ABSENT["PREVIOUS"]["verify_latest_choices"](baseline, candidate)
    PROBE["verify_history"](baseline, candidate, study=study)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #242 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier choices and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](baseline, candidate, asymmetric_budget=True, control_check=verify_controls)
        ABSENT["verify_visible_first_misses"](baseline, candidate, checkpoint=CHECKPOINT)
        verify_cold_witness(candidate)
        ABSENT["TWO"]["verify_cold_bootstrap_rejections"](candidate, checkpoint=CHECKPOINT, offset=1)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, asymmetric_budget=True)
        if args.with_history:
            verify_history(baseline, candidate)
