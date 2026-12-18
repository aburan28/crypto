"""Check warm length-259 retention and earlier choices under UBSan."""

import argparse
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-warm-shifted-seed-checkpoint.py"))
PREVIOUS = runpy.run_path(str(HERE / "compact-warm-partial-window-probes.py"))
MODEL, PROBE, NOMINATE = PREVIOUS["MODEL"], PREVIOUS["PROBE"], PREVIOUS["NOMINATE"]
COMMON, ABSENT, COLD = PREVIOUS["COMMON"], PREVIOUS["ABSENT"], PREVIOUS["COLD"]


def verify_controls(baseline, candidate, source, held, *, incomplete_nomination=128):
    expected = ((259, (0,), False), (258, (), False), (259, (), True))
    for (label, record), (rows, differences, short_fits) in zip(
            MODEL["compact_warm_shifted_seed_controls"](source), expected, strict=True):
        context = label, held
        assert len(record) == rows and not record[261:] and not record[263:], context
        actual = tuple(i for i, (head, tail) in enumerate(zip(record, record[257:])) if head != tail)
        assert actual == differences and record[1:rows - 257] == record[258:], context
        assert record[4:8] == record[132:136] and len(record[131:259]) == rows - 131, context
        if rows == 259:
            changes = sum(row != record[131 + (i - 131) % 128] for i, row in enumerate(record))
            assert (changes <= 2) == short_fits, context
        assert NOMINATE(baseline, record, held) == 128, context
        assert NOMINATE(candidate, record, held) == (128 if rows == 259 else incomplete_nomination), context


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
    print(f"Preserved {count} length-260 target and 72 control nominations. "
          "Promoted 36 former length-259 controls.", flush=True)


def verify_budget_boundary(candidate, *, checkpoint=CHECKPOINT):
    checked = 0
    for _, _, _, _, name, records in checkpoint["corpus"]("short proof within budget"):
        held = int(name.split("-")[0][-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if not short:
                continue
            changed = record.copy()
            seed_row = len(record) - 128
            for count, row in enumerate((30, 60, 90), 1):
                changed[row] = next(alternate for alternate in record if alternate != record[row])
                assert changed[:len(record) - 257] == changed[257:], (name, count)
                assert sum(value != changed[seed_row + (i - seed_row) % 128]
                           for i, value in enumerate(changed)) == count, (name, count)
                assert NOMINATE(candidate, changed, held) == (128 if count <= 2 else 257), (name, count)
                assert NOMINATE(candidate, changed, 264) == 128, (name, count)
                checked += 1
    assert checked == 1188
    print(f"{checked} exact budget-boundary nominations and their held-264 controls passed.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #251 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier stream decisions and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](
            baseline, candidate, warm_shifted_seed=True, control_check=verify_controls)
        COMMON["verify_independent_controls"](baseline, candidate, checkpoint=CHECKPOINT)
        verify_budget_boundary(candidate)
        COLD["verify_cold"](candidate, checkpoint=CHECKPOINT, rows=259)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, warm_shifted_seed=True)
        if args.with_history:
            verify_previous_nominations(baseline, candidate)
            COLD["verify_cold"](candidate, checkpoint=PREVIOUS["CHECKPOINT"], rows=260)
            COLD["verify_cold"](candidate, checkpoint=PREVIOUS["PREVIOUS"]["CHECKPOINT"], rows=261)
            COLD["verify_cold"](candidate, checkpoint=PREVIOUS["PREVIOUS"]["PREVIOUS"]["CHECKPOINT"], rows=262)
            COLD["verify_cold"](candidate)
            one_row = COLD["ONE_ROW"]
            one_row["verify_cold_257"](candidate)
            one_row["ASYMMETRIC"]["verify_cold_witness"](candidate, checkpoint=one_row["CHECKPOINT"],
                                                        offset=0, width=1)
            PROBE["verify_history"](baseline, candidate, study=251)
