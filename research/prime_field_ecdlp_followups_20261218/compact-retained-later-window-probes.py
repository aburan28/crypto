"""Check the single later-window nomination and exact replay under UBSan."""

import argparse
from ctypes import c_char_p, c_uint
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-retained-later-window-checkpoint.py"))
PRIOR_TIE = runpy.run_path(str(HERE / "compact-retained-phase-tie-probes.py"))
PRIOR_PREFIX = PRIOR_TIE["PREVIOUS"]
MODEL, PROBE = CHECKPOINT["MODEL"], PRIOR_TIE["PROBE"]


def verify_window_offsets(candidate, *, rows=3):
    nominate = candidate.probe_retained_window_shift_263
    nominate.argtypes = (c_char_p, c_char_p, c_uint)
    nominate.restype = c_uint
    period = 263
    first = 6
    reference = [MODEL["ROW"].pack(row, row, row) for row in range(period)]
    encoded = b"".join(reference)
    for phase in range(period):
        body = (reference[phase:] + reference[:phase])[:first + rows]
        encoded_body = b"".join(body)
        failed = (phase + 1) % period
        assert nominate(encoded, encoded_body, failed) == phase
        assert nominate(encoded, encoded_body, phase) == period
        body[-1] = MODEL["ROW"].pack(period, period, 0)
        assert nominate(encoded, b"".join(body), failed) == period
    body = reference[9:9 + first + rows]
    reference[24:24 + rows] = body[first:]
    assert nominate(b"".join(reference), b"".join(body), 0) == period
    print("All 263 window offsets, wrapped rows, and absent or non-unique matches passed.", flush=True)


def verify_cohorts(baseline, candidate, *, checkpoint=CHECKPOINT, final_row_witness=False):
    readers = tuple(PROBE["reader"](library) for library in (baseline, candidate))
    expected_paths = {
        # Later-window attempts, full alternative comparisons, and retained-prefix replays.
        "unique": (11, 11, 11),
        "changed": (11, 11, 0),
        "ambiguous": (11, 0, 0),
        "invalid": (1, 1, 0),
    }
    checked = attempts = comparisons = replays = 0
    with TemporaryFile(buffering=0) as stream:
        for cohort in checkpoint["COHORTS"]:
            streams = list(checkpoint["corpus"](cohort))
            checkpoint["verify_geometry"](streams, cohort)
            for prime, seed, table, identity, name, records in streams:
                frames = [MODEL["certificate"](identity, record) for record in records]
                payload = b"".join(frames)
                cases = [(payload, len(records), cohort != "invalid", expected_paths[cohort])]
                if cohort == "unique":
                    wrong_tail = records[-1].copy()
                    left, right, result = wrong_tail[-1]
                    wrong_tail[-1] = left, right, 1 if result != 1 else 2
                    cases.extend((
                        (frames[3], 1, True, (0, 0, 0)),
                        (payload[:-1], len(records), False, (10, 10, 10)),
                        (b"".join(frames[:3]) + frames[3][:MODEL["HEADER"].size - 1], 4, False, (0, 0, 0)),
                        (b"".join(frames[:-1]) + MODEL["certificate"](identity, wrong_tail),
                         len(records), False, (11, 10 if final_row_witness else 11, 10)),
                    ))
                for data, count, accepted, expected in cases:
                    for cap in PROBE["CAPS"]:
                        context = name, prime.bit_length(), seed, count, len(data), cap
                        PROBE["replace_stream"](stream, data)
                        baseline.reset_probes()
                        assert readers[0](table, stream.fileno(), count, prime, cap) == accepted, context
                        assert baseline.read_probe(11) == 0, context
                        stream.seek(0)
                        candidate.reset_probes()
                        assert readers[1](table, stream.fileno(), count, prime, cap) == accepted, context
                        actual = tuple(candidate.read_probe(index) for index in (12, 13, 11))
                        assert actual == expected, (context, actual, expected)
                        assert candidate.read_probe(10) == actual[0], context
                        attempted, compared, replayed = actual
                        attempts += attempted
                        comparisons += compared
                        replays += replayed
                        checked += 1
    # The invalid last row bypasses the full comparison in three fields, three seeds, and four caps.
    expected_comparisons = 1584 - 36 * final_row_witness
    assert (checked, attempts, comparisons, replays) == (288, 1980, expected_comparisons, 1116)
    print(f"{checked} file decisions matched with {attempts} later-window attempts, "
          f"{comparisons} complete alternative comparisons, and {replays} replays.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #255 native source directory")
    parser.add_argument("--with-history", action="store_true", help="compare the complete historical stream grid")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        baseline = PROBE["compile_probe"](args.baseline, work / "baseline")
        candidate = PROBE["compile_probe"](HERE, work / "candidate")
        verify_window_offsets(candidate)
        verify_cohorts(baseline, candidate)
        PRIOR_PREFIX["verify_pipes"](candidate, checkpoint=CHECKPOINT, expected_decisions=36)
        PRIOR_PREFIX["verify_boundary_and_slots"](baseline, candidate)
        PRIOR_TIE["verify_cohorts"](baseline, candidate)
        if args.with_history:
            PROBE["verify_history"](baseline, candidate, study=255, counter_count=13)
