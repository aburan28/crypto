"""Check warm length-258 retention and earlier choices under UBSan."""

import argparse
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-warm-single-row-checkpoint.py"))
PREVIOUS = runpy.run_path(str(HERE / "compact-warm-shifted-seed-probes.py"))
MODEL, PROBE, NOMINATE = PREVIOUS["MODEL"], PREVIOUS["PROBE"], PREVIOUS["NOMINATE"]
COMMON, ABSENT, COLD = PREVIOUS["COMMON"], PREVIOUS["ABSENT"], PREVIOUS["COLD"]


def verify_controls(baseline, candidate, source, held):
    expected = ((258, (0,), False), (257, (), False), (258, (), True))
    for (label, record), (rows, differences, short_fits) in zip(
            MODEL["compact_warm_single_row_controls"](source), expected, strict=True):
        context = label, held
        assert len(record) == rows and not record[258:] and not record[261:] and not record[263:], context
        actual = tuple(i for i, (head, tail) in enumerate(zip(record, record[257:])) if head != tail)
        assert actual == differences, context
        assert record[4:8] == record[132:136] and len(record[130:258]) == rows - 130, context
        if rows == 258:
            changes = sum(row != record[130 + (i - 130) % 128] for i, row in enumerate(record))
            assert (changes <= 2) == short_fits, context
        assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 128, context


def verify_previous_nominations(baseline, candidate):
    count = 0
    for prime, seed, table, _, name, records in PREVIOUS["CHECKPOINT"]["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                count += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        PREVIOUS["verify_controls"](baseline, candidate, source, held, incomplete_nomination=257)
    assert count == 396
    print(f"Preserved {count} length-259 target and 72 control nominations. "
          "Promoted 36 former length-258 controls.", flush=True)


def verify_history(baseline, candidate):
    verify_previous_nominations(baseline, candidate)
    previous = PREVIOUS
    for rows in range(259, 263):
        COLD["verify_cold"](candidate, checkpoint=previous["CHECKPOINT"], rows=rows)
        previous = previous["PREVIOUS"]
    COLD["verify_cold"](candidate)
    one_row = COLD["ONE_ROW"]
    one_row["verify_cold_257"](candidate)
    one_row["ASYMMETRIC"]["verify_cold_witness"](candidate, checkpoint=one_row["CHECKPOINT"], offset=0, width=1)
    PROBE["verify_history"](baseline, candidate, study=252)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #252 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier stream decisions and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](
            baseline, candidate, warm_single_row=True, control_check=verify_controls)
        COMMON["verify_independent_controls"](baseline, candidate, checkpoint=CHECKPOINT)
        PREVIOUS["verify_budget_boundary"](candidate, checkpoint=CHECKPOINT)
        COLD["verify_cold"](candidate, checkpoint=CHECKPOINT, rows=258)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, warm_single_row=True)
        if args.with_history:
            verify_history(baseline, candidate)
