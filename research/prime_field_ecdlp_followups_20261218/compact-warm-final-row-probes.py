"""Check warm length-262 retention and historical paths under UBSan."""

import argparse
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-warm-final-row-checkpoint.py"))
PREVIOUS = runpy.run_path(str(HERE / "compact-warm-no-overlap-probes.py"))
MODEL, PROBE, NOMINATE = PREVIOUS["MODEL"], PREVIOUS["PROBE"], PREVIOUS["NOMINATE"]
COMMON, ABSENT = PREVIOUS["COMMON"], PREVIOUS["ABSENT"]


def verify_controls(baseline, candidate, source, held, *, incomplete_nomination=128):
    expected = (
        (262, (0,), False, True, True, False),
        (262, (4,), True, False, False, False),
        (261, (), True, False, False, False),
        (262, (), True, True, True, True),
    )
    for (label, record), (rows, changes, offset_0, offset_1, first, short_fits) in zip(
            MODEL["compact_warm_final_row_controls"](source), expected, strict=True):
        context = label, held
        assert len(record) == rows and not record[263:], context
        assert (record[:4] == record[257:261]) == offset_0, context
        assert (record[1:5] == record[258:262]) == offset_1, context
        assert (record[4:5] == record[261:262]) == first, context
        actual_changes = tuple(i for i, (head, tail) in enumerate(zip(record, record[257:])) if head != tail)
        assert actual_changes == changes, context
        assert len(record[132:260]) == 128, context
        short_changes = sum(row != record[132 + (i - 132) % 128] for i, row in enumerate(record))
        assert (short_changes <= 2) == short_fits, context
        expected_nomination = incomplete_nomination if rows == 261 else 128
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
    print(f"Preserved {count} length-263 target and 144 control nominations. "
          "Promoted 36 former length-262 controls.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #248 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier stream decisions and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](baseline, candidate, warm_final_row=True, control_check=verify_controls)
        COMMON["verify_independent_controls"](baseline, candidate, checkpoint=CHECKPOINT)
        PREVIOUS["verify_cold"](candidate, checkpoint=CHECKPOINT, rows=262)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, warm_final_row=True)
        if args.with_history:
            verify_previous_nominations(baseline, candidate)
            PREVIOUS["verify_cold"](candidate)
            one_row = PREVIOUS["ONE_ROW"]
            one_row["verify_cold_257"](candidate)
            one_row["ASYMMETRIC"]["verify_cold_witness"](candidate, checkpoint=one_row["CHECKPOINT"],
                                                        offset=0, width=1)
            PROBE["verify_history"](baseline, candidate, study=248)
