"""Check warm length-261 retention and historical paths under UBSan."""

import argparse
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-warm-complete-window-checkpoint.py"))
PREVIOUS = runpy.run_path(str(HERE / "compact-warm-final-row-probes.py"))
MODEL, PROBE, NOMINATE = PREVIOUS["MODEL"], PREVIOUS["PROBE"], PREVIOUS["NOMINATE"]
COMMON, ABSENT = PREVIOUS["COMMON"], PREVIOUS["ABSENT"]
COLD = PREVIOUS["PREVIOUS"]


def verify_controls(baseline, candidate, source, held, *, incomplete_nomination=128):
    expected = (
        (261, (0,), True, False),
        (260, (), False, False),
        (261, (), True, True),
    )
    for (label, record), (rows, changes, complete, short_fits) in zip(
            MODEL["compact_warm_complete_window_controls"](source), expected, strict=True):
        context = label, held
        assert len(record) == rows and not record[261:], context
        assert (len(record[257:]) == 4) == complete, context
        assert record[1:rows - 257] == record[258:], context
        actual_changes = tuple(i for i, (head, tail) in enumerate(zip(record, record[257:])) if head != tail)
        assert actual_changes == changes, context
        assert len(record[132:260]) == 128, context
        short_changes = sum(row != record[132 + (i - 132) % 128] for i, row in enumerate(record))
        assert (short_changes <= 2) == short_fits, context
        expected_nomination = incomplete_nomination if rows == 260 else 128
        assert NOMINATE(baseline, record, held) == 128, context
        assert NOMINATE(candidate, record, held) == expected_nomination, context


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
    print(f"Preserved {count} length-262 target and 108 control nominations. "
          "Promoted 36 former length-261 controls.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #249 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier stream decisions and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](
            baseline, candidate, warm_complete_window=True, control_check=verify_controls)
        COMMON["verify_independent_controls"](baseline, candidate, checkpoint=CHECKPOINT)
        COLD["verify_cold"](candidate, checkpoint=CHECKPOINT, rows=261)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, warm_complete_window=True)
        if args.with_history:
            verify_previous_nominations(baseline, candidate)
            COLD["verify_cold"](candidate, checkpoint=PREVIOUS["CHECKPOINT"], rows=262)
            COLD["verify_cold"](candidate)
            one_row = COLD["ONE_ROW"]
            one_row["verify_cold_257"](candidate)
            one_row["ASYMMETRIC"]["verify_cold_witness"](candidate, checkpoint=one_row["CHECKPOINT"],
                                                        offset=0, width=1)
            PROBE["verify_history"](baseline, candidate, study=249)
