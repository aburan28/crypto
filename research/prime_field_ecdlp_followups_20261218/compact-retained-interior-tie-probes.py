"""Check bounded interior nomination and exact replay under UBSan."""

import argparse
from ctypes import c_char_p, c_uint
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-retained-interior-tie-checkpoint.py"))
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-final-row-probes.py"))
MODEL = CHECKPOINT["MODEL"]
PROBE, PRIOR_PREFIX, PRIOR_TIE = (PREVIOUS[key] for key in ("PROBE", "PRIOR_PREFIX", "PRIOR_TIE"))
PERIOD, PHASE = CHECKPOINT["PERIOD"], CHECKPOINT["PHASE"]
INTERIOR = CHECKPOINT["INTERIOR_ROWS"]


def verify_nomination(candidate, *, expected_third=PERIOD):
    nominate = candidate.probe_retained_window_shift_263
    nominate.argtypes = (c_char_p, c_char_p, c_uint)
    nominate.restype = c_uint
    pack = MODEL["ROW"].pack
    fixed = tuple(row for start, width in CHECKPOINT["FIXED_WITNESSES"]
                  for row in range(start, start + width))
    original = [pack(index, index, index) for index in range(PERIOD)]
    body = (original[PHASE:] + original[:PHASE])[:257]
    encoded_body = b"".join(body)

    def add_alias(reference, phase, rows):
        for index in rows:
            reference[(phase + index) % PERIOD] = body[index]

    tied = original.copy()
    add_alias(tied, 0, fixed)
    for rotation in range(PERIOD):
        failed = rotation
        expected = (PHASE + rotation) % PERIOD
        rotated = b"".join(tied[-rotation:] + tied[:-rotation])
        assert nominate(rotated, encoded_body, failed) == expected, rotation
        assert nominate(rotated, encoded_body, expected) == PERIOD, rotation

    for index in INTERIOR:
        assert nominate(b"".join(tied), encoded_body, 0) == PHASE, index
        add_alias(tied, 0, (index,))
    assert nominate(b"".join(tied), encoded_body, 0) == PERIOD

    neither = body.copy()
    neither[INTERIOR[-1]] = pack(PERIOD, PERIOD, PERIOD)
    assert nominate(b"".join(tied), b"".join(neither), 0) == PERIOD

    third = original.copy()
    for rival in (0, 18):
        add_alias(third, rival, fixed)
    matches = CHECKPOINT["WINDOW"]["matching_phases"]
    phases = set.intersection(*(set(matches(third, body, start, start + width))
                                for start, width in CHECKPOINT["FIXED_WITNESSES"]))
    assert phases == {0, PHASE, 18}
    assert {phase for phase in phases if body[133] == third[(phase + 133) % PERIOD]} == {PHASE}
    assert nominate(b"".join(third), encoded_body, 0) == expected_third
    print("Two-phase nomination passed all 263 rotations, four witness positions, and the three-match control.",
          flush=True)


def verify_files(baseline, candidate, cohorts):
    readers = tuple(PROBE["reader"](library) for library in (baseline, candidate))
    # Later-window attempts, complete alternative comparisons, and retained-prefix replays.
    paths = {
        "first": (11, 11, 11),
        "last": (11, 11, 11),
        "ambiguous": (11, 0, 0),
        "changed": (11, 11, 0),
        "invalid": (1, 1, 0),
        "neither": (11, 0, 0),
    }
    decisions = attempts = comparisons = replays = 0
    with TemporaryFile(buffering=0) as stream:
        for cohort, streams in cohorts.items():
            for prime, seed, table, identity, name, records in streams:
                frames = [MODEL["certificate"](identity, record) for record in records]
                cases = [(b"".join(frames), len(frames), cohort != "invalid", paths[cohort])]
                if cohort == "first":
                    wrong_tail = records[-1].copy()
                    left, right, result = wrong_tail[-1]
                    wrong_tail[-1] = left, right, 1 if result != 1 else 2
                    cases.extend((
                        (frames[3], 1, True, (0, 0, 0)),
                        (b"".join(frames)[:-1], len(frames), False, (10, 10, 10)),
                        (b"".join(frames[:3]) + frames[3][:MODEL["HEADER"].size - 1], 4, False, (0, 0, 0)),
                        (b"".join(frames[:-1]) + MODEL["certificate"](identity, wrong_tail),
                         len(frames), False, (11, 10, 10)),
                    ))
                for payload, count, accepted, expected in cases:
                    for cap in PROBE["CAPS"]:
                        context = name, prime.bit_length(), seed, count, len(payload), cap
                        PROBE["replace_stream"](stream, payload)
                        baseline.reset_probes()
                        assert readers[0](table, stream.fileno(), count, prime, cap) == accepted, context
                        assert baseline.read_probe(11) == 0, context
                        stream.seek(0)
                        candidate.reset_probes()
                        assert readers[1](table, stream.fileno(), count, prime, cap) == accepted, context
                        actual = tuple(candidate.read_probe(index) for index in (12, 13, 11))
                        assert actual == expected, (context, actual, expected)
                        assert candidate.read_probe(10) == actual[0], context
                        attempts += actual[0]
                        comparisons += actual[1]
                        replays += actual[2]
                        decisions += 1
    assert (decisions, attempts, comparisons, replays) == (360, 2772, 1944, 1512)
    print(f"{decisions} file decisions matched with {attempts} nomination attempts, "
          f"{comparisons} complete alternative comparisons, and {replays} replays.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #265 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare the full historical grid")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        PREVIOUS["verify_window_offsets"](baseline)
        verify_nomination(candidate)
        cohorts = {name: list(CHECKPOINT["corpus"](name)) for name in CHECKPOINT["COHORTS"]}
        for cohort, streams in cohorts.items():
            CHECKPOINT["verify_geometry"](streams, cohort)
        verify_files(baseline, candidate, cohorts)
        PREVIOUS["verify_length_256"](baseline, candidate, checkpoint=CHECKPOINT, cohorts=cohorts)
        PRIOR_PREFIX["verify_pipes"](candidate, checkpoint=CHECKPOINT, expected_decisions=36)
        PRIOR_PREFIX["verify_boundary_and_slots"](baseline, candidate)
        PRIOR_TIE["verify_cohorts"](baseline, candidate)
        if args.with_history:
            PROBE["verify_history"](baseline, candidate, study=265, counter_count=14)
