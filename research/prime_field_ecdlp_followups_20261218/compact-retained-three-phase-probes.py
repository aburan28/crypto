"""Check the three-phase bound and exact retained-prefix replay under UBSan."""

import argparse
from ctypes import c_char_p, c_uint
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-retained-three-phase-checkpoint.py"))
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-interior-tie-probes.py"))
MODEL, PERIOD, PHASE = (CHECKPOINT[key] for key in ("MODEL", "PERIOD", "PHASE"))
FIXED, INTERIOR, THIRD = (CHECKPOINT[key] for key in ("FIXED", "INTERIOR", "THIRD"))
PROBE, PRIOR_PREFIX, PRIOR_TIE = (PREVIOUS[key] for key in ("PROBE", "PRIOR_PREFIX", "PRIOR_TIE"))


def verify_nomination(candidate):
    nominate = candidate.probe_retained_window_shift_263
    nominate.argtypes = (c_char_p, c_char_p, c_uint)
    nominate.restype = c_uint
    pack = MODEL["ROW"].pack
    fixed = tuple(row for start, width in FIXED for row in range(start, start + width))
    original = [pack(index, index, index) for index in range(PERIOD)]
    body = (original[PHASE:] + original[:PHASE])[:257]
    encoded_body = b"".join(body)
    tied = original.copy()

    def alias(reference, phase, rows):
        for row in rows:
            reference[(phase + row) % PERIOD] = body[row]

    for rival in (0, THIRD):
        alias(tied, rival, fixed)
    alias(tied, THIRD, INTERIOR[:1])
    for position in (1, 3):
        if position == 3:
            alias(tied, 0, INTERIOR[:2])
            alias(tied, THIRD, INTERIOR[:3])
        for rotation in range(PERIOD):
            failed = rotation
            expected = (PHASE + rotation) % PERIOD
            rotated = b"".join(tied[-rotation:] + tied[:-rotation])
            assert nominate(rotated, encoded_body, failed) == expected, (position, rotation)
            assert nominate(rotated, encoded_body, expected) == PERIOD, (position, rotation)

    alias(tied, THIRD, INTERIOR[-1:])
    assert nominate(b"".join(tied), encoded_body, 0) == PERIOD
    neither = body.copy()
    neither[INTERIOR[-1]] = pack(PERIOD, PERIOD, PERIOD)
    assert nominate(b"".join(tied), b"".join(neither), 0) == PERIOD

    # Overlapping witness locations link rows into exact equality classes.
    phases = (0, PHASE, THIRD, 27)
    parents = list(range(PERIOD))

    def representative(index):
        while parents[index] != index:
            index = parents[index]
        return index

    for phase in phases:
        for row in fixed:
            parents[representative((phase + row) % PERIOD)] = representative((PHASE + row) % PERIOD)
    reference = [original[representative(index)] for index in range(PERIOD)]
    body = (reference[PHASE:] + reference[:PHASE])[:257]
    matching = CHECKPOINT["WINDOW"]["matching_phases"]
    fixed_matches = set.intersection(*(set(matching(reference, body, start, start + width))
                                      for start, width in FIXED))
    assert fixed_matches == set(phases)
    index = INTERIOR[0]
    assert {phase for phase in phases if reference[(phase + index) % PERIOD] == body[index]} == {PHASE}
    encoded_body = b"".join(body)
    for rotation in range(PERIOD):
        rotated = b"".join(reference[-rotation:] + reference[:-rotation])
        assert nominate(rotated, encoded_body, rotation) == PERIOD, rotation
    print("Three-phase nomination and fourth-match fallback passed all 263 rotations.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #266 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare the full historical grid")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        PREVIOUS["verify_nomination"](baseline)
        PREVIOUS["verify_nomination"](candidate, expected_third=PHASE)
        verify_nomination(candidate)
        cohorts = {name: list(CHECKPOINT["corpus"](name)) for name in CHECKPOINT["COHORTS"]}
        for cohort, streams in cohorts.items():
            CHECKPOINT["verify_geometry"](cohort, streams)
        PREVIOUS["verify_files"](baseline, candidate, {
            "first" if name == "early" else name: streams for name, streams in cohorts.items()
        })
        PREVIOUS["PREVIOUS"]["verify_length_256"](
            baseline, candidate, checkpoint=CHECKPOINT, cohorts=cohorts)
        PRIOR_PREFIX["verify_pipes"](candidate, checkpoint=CHECKPOINT, expected_decisions=36)
        PRIOR_PREFIX["verify_boundary_and_slots"](baseline, candidate)
        PRIOR_TIE["verify_cohorts"](baseline, candidate)
        if args.with_history:
            PROBE["verify_history"](baseline, candidate, study=266, counter_count=14)
