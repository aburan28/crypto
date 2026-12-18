"""Check warm length-260 retention and historical paths under UBSan."""

import argparse
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-warm-partial-window-checkpoint.py"))
PREVIOUS = runpy.run_path(str(HERE / "compact-warm-complete-window-probes.py"))
MODEL, PROBE, NOMINATE = PREVIOUS["MODEL"], PREVIOUS["PROBE"], PREVIOUS["NOMINATE"]
COMMON, ABSENT, COLD = PREVIOUS["COMMON"], PREVIOUS["ABSENT"], PREVIOUS["COLD"]


def verify_controls(baseline, candidate, source, held, *, incomplete_nomination=128):
    expected = (
        (260, (0,), 128, False),
        (259, (), 127, False),
        (260, (), 128, True),
    )
    for (label, record), (rows, changes, seed_rows, short_fits) in zip(
            MODEL["compact_warm_partial_window_controls"](source), expected, strict=True):
        context = label, held
        assert len(record) == rows and not record[261:] and not record[263:], context
        assert len(record[257:]) == rows - 257, context
        assert record[1:rows - 257] == record[258:], context
        actual_changes = tuple(i for i, (head, tail) in enumerate(zip(record, record[257:])) if head != tail)
        assert actual_changes == changes, context
        assert record[4:8] == record[132:136] and len(record[132:260]) == seed_rows, context
        if seed_rows == 128:
            short_changes = sum(row != record[132 + (i - 132) % 128] for i, row in enumerate(record))
            assert (short_changes <= 2) == short_fits, context
        assert NOMINATE(baseline, record, held) == 128, context
        assert NOMINATE(candidate, record, held) == (128 if rows == 260 else incomplete_nomination), context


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
    print(f"Preserved {count} length-261 target and 72 control nominations. "
          "Promoted 36 former length-260 controls.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #250 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier stream decisions and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](
            baseline, candidate, warm_partial_window=True, control_check=verify_controls)
        COMMON["verify_independent_controls"](baseline, candidate, checkpoint=CHECKPOINT)
        COLD["verify_cold"](candidate, checkpoint=CHECKPOINT, rows=260)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, warm_partial_window=True)
        if args.with_history:
            verify_previous_nominations(baseline, candidate)
            COLD["verify_cold"](candidate, checkpoint=PREVIOUS["CHECKPOINT"], rows=261)
            COLD["verify_cold"](candidate, checkpoint=PREVIOUS["PREVIOUS"]["CHECKPOINT"], rows=262)
            COLD["verify_cold"](candidate)
            one_row = COLD["ONE_ROW"]
            one_row["verify_cold_257"](candidate)
            one_row["ASYMMETRIC"]["verify_cold_witness"](candidate, checkpoint=one_row["CHECKPOINT"],
                                                        offset=0, width=1)
            PROBE["verify_history"](baseline, candidate, study=250)
