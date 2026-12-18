"""Check warm length-263 retention and preserved historical paths under UBSan."""

import argparse
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
ONE_ROW = runpy.run_path(str(HERE / "compact-one-row-overlap-probes.py"))
MODEL, PROBE, NOMINATE = ONE_ROW["MODEL"], ONE_ROW["PROBE"], ONE_ROW["NOMINATE"]
COMMON, ABSENT = ONE_ROW["COMMON"], ONE_ROW["ABSENT"]
LAYOUT = CHECKPOINT["LAYOUT"]


def verify_controls(baseline, candidate, source, held, *, incomplete_nomination=128):
    expected = (
        (263, (0,), False, True, True, False),
        (263, (5,), True, True, False, False),
        (262, (), True, True, True, False),
        (263, (4,), True, False, False, False),
        (263, (), True, True, True, True),
    )
    for (label, record), (rows, changes, offset_0, offset_1, first, short_fits) in zip(
            MODEL["compact_warm_no_overlap_controls"](source), expected, strict=True):
        context = label, held
        assert len(record) == rows and not record[263:], context
        assert (record[:4] == record[257:261]) == offset_0, context
        assert (record[1:5] == record[258:262]) == offset_1, context
        assert (record[4:rows - 257] == record[261:]) == first, context
        actual_changes = tuple(i for i, (head, tail) in enumerate(zip(record, record[257:])) if head != tail)
        assert actual_changes == changes, context
        assert (sum(head != tail for head, tail in zip(record, record[128:])) <= 2) == short_fits, context
        expected_nomination = incomplete_nomination if rows == 262 else 128
        assert NOMINATE(baseline, record, held) == 128, context
        assert NOMINATE(candidate, record, held) == expected_nomination, context


def verify_cold(candidate, *, checkpoint=CHECKPOINT, rows=263):
    reader = PROBE["reader"](candidate)
    checked = 0
    with TemporaryFile(buffering=0) as stream:
        for prime, seed, table, identity, name, records in checkpoint["corpus"]():
            for record in (records[0][:rows], records[3]):
                malformed = record.copy()
                left, right, result = malformed[112]
                malformed[112] = (left, right, 1 if result != 1 else 2)
                for case, expected in ((record, True), (malformed, False)):
                    payload = MODEL["certificate"](identity, case)
                    assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT) == expected
                    for cap in PROBE["CAPS"]:
                        context = name, prime.bit_length(), seed, cap, expected
                        PROBE["replace_stream"](stream, payload)
                        candidate.reset_probes()
                        assert reader(table, stream.fileno(), 1, prime, cap) == expected, context
                        assert candidate.read_probe(0) == 0, context
                        checked += 1
    assert checked == 576
    print(f"{checked} cold length-{rows} decisions attempted no long proof.", flush=True)


def verify_previous_nominations(baseline, candidate):
    checked = preserved_controls = warm_transitions = 0
    for prime, seed, table, _, name, records in ONE_ROW["CHECKPOINT"]["corpus"]():
        shape, placement = name.split("-")
        held = int(shape[-3:])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert NOMINATE(baseline, record, held) == NOMINATE(candidate, record, held) == 257, name
                checked += 1
        source = MODEL["periodic_records"](table, seed, prime, f"compactthirdearly285{held}-{placement}")[3]
        for label, record in MODEL["compact_one_row_overlap_controls"](source):
            context = name, label
            assert NOMINATE(baseline, record, held) == 128, context
            if len(record) == 263:
                assert NOMINATE(candidate, record, held) == 257, context
                warm_transitions += 1
            else:
                assert NOMINATE(candidate, record, held) == 128, context
                preserved_controls += 1
    assert (checked, preserved_controls, warm_transitions) == (396, 180, 36)
    print(f"Preserved {checked} length-264 target and {preserved_controls} control nominations. "
          f"Promoted {warm_transitions} former length-263 controls.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #247 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare earlier stream decisions and path counters")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        ABSENT["DISJOINT"]["verify_targets"](baseline, candidate, warm_no_overlap=True, control_check=verify_controls)
        COMMON["verify_independent_controls"](baseline, candidate, checkpoint=CHECKPOINT)
        verify_cold(candidate)
        ABSENT["PREVIOUS"]["verify_boundary_pipes"](candidate, warm_no_overlap=True)
        if args.with_history:
            verify_previous_nominations(baseline, candidate)
            ONE_ROW["verify_cold_257"](candidate)
            ONE_ROW["ASYMMETRIC"]["verify_cold_witness"](candidate, checkpoint=ONE_ROW["CHECKPOINT"], offset=0, width=1)
            PROBE["verify_history"](baseline, candidate, study=247)
