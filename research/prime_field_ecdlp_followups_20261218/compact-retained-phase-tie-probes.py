"""Check the bounded warm phase-tie replay under UBSan."""

import argparse
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-retained-phase-tie-checkpoint.py"))
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-prefix-probes.py"))
MODEL, PROBE = CHECKPOINT["MODEL"], PREVIOUS["PROBE"]


def verify_cohorts(baseline, candidate):
    readers = tuple(PROBE["reader"](library) for library in (baseline, candidate))
    checked = retries = replays = 0
    with TemporaryFile(buffering=0) as stream:
        for cohort in CHECKPOINT["COHORTS"]:
            streams = list(CHECKPOINT["corpus"](cohort))
            CHECKPOINT["verify_geometry"](streams, cohort)
            for prime, seed, table, identity, name, records in streams:
                frames = [MODEL["certificate"](identity, record) for record in records]
                payload = b"".join(frames)
                cases = [(payload, len(records), cohort != "invalid", 11 if cohort in ("unique", "multiple") else 0,
                          1 if cohort == "invalid" else 0 if cohort == "multiple" else 11)]
                if cohort == "unique":
                    wrong_tail = records[-1].copy()
                    left, right, result = wrong_tail[-1]
                    wrong_tail[-1] = left, right, 1 if result != 1 else 2
                    cases.extend(((frames[3], 1, True, 0, 0), (payload[:-1], len(records), False, 10, 10),
                                  (b"".join(frames[:3]) + frames[3][:MODEL["HEADER"].size - 1], 4, False, 0, 0),
                                  (b"".join(frames[:-1]) + MODEL["certificate"](identity, wrong_tail),
                                   len(records), False, 10, 11)))
                for data, count, accepted, matched, attempts in cases:
                    for cap in PROBE["CAPS"]:
                        context = name, prime.bit_length(), seed, count, len(data), cap
                        PROBE["replace_stream"](stream, data)
                        baseline.reset_probes()
                        assert readers[0](table, stream.fileno(), count, prime, cap) == accepted, context
                        candidate.reset_probes()
                        stream.seek(0)
                        assert readers[1](table, stream.fileno(), count, prime, cap) == accepted, context
                        actual = candidate.read_probe(12)
                        assert actual == attempts, (context, actual, attempts)
                        successes = candidate.read_probe(11)
                        assert successes == matched, (context, successes, matched)
                        retries += actual
                        replays += successes if cohort != "multiple" else 0
                        checked += 1
    assert (checked, retries, replays) == (288, 1584, 1116), (checked, retries, replays)
    print(f"{checked} file decisions, {retries} later-pair attempts, and {replays} alternative replays matched expectations.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #254 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare the historical stream grid")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        verify_cohorts(baseline, candidate)
        PREVIOUS["verify_pipes"](candidate, checkpoint=CHECKPOINT, expected_decisions=36)
        PREVIOUS["verify_boundary_and_slots"](baseline, candidate)
        if args.with_history:
            PROBE["verify_history"](baseline, candidate, study=254)
