"""Check six-window phase nomination and exact replay under UBSan."""

import argparse
from ctypes import c_char_p, c_uint
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-retained-six-window-checkpoint.py"))
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-later-window-probes.py"))
PROBE, PRIOR_PREFIX, PRIOR_TIE = (PREVIOUS[key] for key in ("PROBE", "PRIOR_PREFIX", "PRIOR_TIE"))


def verify_window_offsets(candidate):
    nominate = candidate.probe_retained_window_shift_263
    nominate.argtypes = (c_char_p, c_char_p, c_uint)
    nominate.restype = c_uint
    pack = CHECKPOINT["MODEL"]["ROW"].pack
    period = 263
    reference = [pack(row, row, row) for row in range(period)]
    encoded = b"".join(reference)
    absent = pack(period, period, 0)
    for phase in range(period):
        body = (reference[phase:] + reference[:phase])[:114]
        encoded_body = b"".join(body)
        failed = (phase + 1) % period
        assert nominate(encoded, encoded_body, failed) == phase
        assert nominate(encoded, encoded_body, phase) == period
        for index in (9, 23, 48, 73, 99, 113):
            different = body.copy()
            different[index] = absent
            assert nominate(encoded, b"".join(different), failed) == period

    body = reference[9:123]
    encoded_body = b"".join(body)
    rivals = (0, 18, 118, 128, 138, 148)
    for start, omitted in zip((6, 20, 45, 70, 96, 110), (18, 118, 128, 138, 148, 0), strict=True):
        for rival in rivals:
            if rival == omitted:
                continue
            offset = start + rival
            reference[offset:offset + 4] = body[start:start + 4]
    for failed in rivals:
        assert nominate(b"".join(reference), encoded_body, failed) == 9
    disjoint = reference.copy()
    disjoint[122] = absent
    assert nominate(b"".join(disjoint), encoded_body, 0) == period
    reference[110:114] = body[110:114]
    assert nominate(b"".join(reference), encoded_body, 0) == period
    assert nominate(b"".join(reference), encoded_body, 18) == period
    print("All 263 phases, six wrapped windows, missing witnesses, and ambiguous intersections passed.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #262 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare the complete historical stream grid")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        verify_window_offsets(candidate)
        PREVIOUS["verify_cohorts"](baseline, candidate, checkpoint=CHECKPOINT)
        PRIOR_PREFIX["verify_pipes"](candidate, checkpoint=CHECKPOINT, expected_decisions=36)
        PRIOR_PREFIX["verify_boundary_and_slots"](baseline, candidate)
        PRIOR_TIE["verify_cohorts"](baseline, candidate)
        if args.with_history:
            PROBE["verify_history"](baseline, candidate, study=262, counter_count=14)
