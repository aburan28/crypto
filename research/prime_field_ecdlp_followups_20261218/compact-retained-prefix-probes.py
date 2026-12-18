"""Check exact length-257 retained-prefix replay under UBSan."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from os import fdopen, pipe
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-retained-prefix-checkpoint.py"))
MODEL, LAYOUT = CHECKPOINT["MODEL"], CHECKPOINT["LAYOUT"]
PROBE = runpy.run_path(str(HERE / "compact-earlier-anchor-probes.py"))
PIPES = runpy.run_path(str(HERE / "compact-latest-anchor-probes.py"))


def verify_cohorts(baseline, candidate):
    readers = tuple(PROBE["reader"](library) for library in (baseline, candidate))
    checked = replays = 0
    with TemporaryFile(buffering=0) as stream:
        for cohort in CHECKPOINT["COHORTS"]:
            streams = list(CHECKPOINT["corpus"](cohort))
            CHECKPOINT["verify_geometry"](streams, cohort)
            for prime, seed, table, identity, name, records in streams:
                encoded = [MODEL["certificate"](identity, record) for record in records]
                payload = b"".join(encoded)
                expected = cohort != "invalid"
                cases = [(payload, len(records), expected, 11 if cohort == "exact" else 0)]
                if cohort == "exact":
                    wrong_tail = records[-1].copy()
                    left, right, result = wrong_tail[-1]
                    wrong_tail[-1] = left, right, 1 if result != 1 else 2
                    cases.extend(((encoded[3], 1, True, 0), (payload[:-1], len(records), False, 10),
                                  (b"".join(encoded[:3]) + encoded[3][:MODEL["HEADER"].size - 1],
                                   4, False, 0),
                                  (b"".join(encoded[:-1]) + MODEL["certificate"](identity, wrong_tail),
                                   len(records), False, 10)))
                for data, count, valid, matched in cases:
                    for cap in PROBE["CAPS"]:
                        context = (name, prime, seed, count, len(data), cap)
                        PROBE["replace_stream"](stream, data)
                        baseline.reset_probes()
                        assert readers[0](table, stream.fileno(), count, prime, cap) == valid, context
                        candidate.reset_probes()
                        stream.seek(0)
                        assert readers[1](table, stream.fileno(), count, prime, cap) == valid, context
                        actual = candidate.read_probe(11)
                        assert actual == matched, (context, actual, matched)
                        if cohort == "changed":
                            assert candidate.read_probe(10) == 11, context
                        if cohort == "invalid":
                            assert candidate.read_probe(10) == 1, context
                        replays += actual
                        checked += 1
    assert (checked, replays) == (504, 2232), (checked, replays)
    print(f"{checked} file decisions and {replays} exact partial replays matched expectations.", flush=True)


def verify_pipes(candidate, *, checkpoint=CHECKPOINT, expected_decisions=72):
    reader = PROBE["reader"](candidate)
    count = 0
    with ThreadPoolExecutor(max_workers=1) as writers:
        for prime, seed, table, identity, name, records in checkpoint["corpus"]():
            if seed != 133:
                continue
            encoded = [MODEL["certificate"](identity, record) for record in records]
            data = b"".join(encoded)
            for payload, expected in ((data, True), (data[:-1], False),
                                      (b"".join(encoded[:3]) + encoded[3][:MODEL["HEADER"].size - 1], False)):
                for cap in PROBE["CAPS"]:
                    ingest, produce = pipe()
                    with fdopen(ingest, "rb", buffering=0) as source:
                        written = writers.submit(PIPES["write_pipe"], produce, payload)
                        candidate.reset_probes()
                        assert reader(table, source.fileno(), len(records), prime, cap) == expected, (name, cap)
                    written.result()
                    count += 1
    assert count == expected_decisions
    print(f"{count} exact and partial pipe decisions matched expectations.", flush=True)


def verify_boundary_and_slots(baseline, candidate):
    CHECKPOINT["verify_no_overlap_boundary"]()
    previous = CHECKPOINT["PREVIOUS"]
    reader = PROBE["reader"](candidate)
    checked = 0
    with TemporaryFile(buffering=0) as stream:
        for prime, seed, table, identity, name, records in previous["corpus"]():
            held = int(name.split("-")[0][-3:])
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if short:
                    boundary = record[:257]
                    assert PROBE["nomination"](baseline, boundary, held) == 128, name
                    assert PROBE["nomination"](candidate, boundary, held) == 128, name
            payload = b"".join(MODEL["certificate"](identity, record) for record in records)
            for cap in PROBE["CAPS"]:
                PROBE["replace_stream"](stream, payload)
                candidate.reset_probes()
                assert reader(table, stream.fileno(), len(records), prime, cap), (name, cap)
                assert candidate.read_probe(8) and candidate.read_probe(9), (name, cap)
                checked += 1
    assert checked == 144
    print(f"{checked} historical target decisions replayed both retained slots.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #253 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare the historical stream grid")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        verify_cohorts(baseline, candidate)
        verify_pipes(candidate)
        verify_boundary_and_slots(baseline, candidate)
        if args.with_history:
            PROBE["verify_history"](baseline, candidate, study=253)
