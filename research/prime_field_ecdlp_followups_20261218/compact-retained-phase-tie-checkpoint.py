"""Verify warm phase-tie fixtures and the frozen PR #254 native baseline."""

import argparse
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-retained-prefix-checkpoint.py"))
MODEL, LAYOUT = PREVIOUS["MODEL"], PREVIOUS["LAYOUT"]
COHORTS = {"unique": (9,), "changed": (), "multiple": (0, 9), "invalid": ()}


def corpus(cohort="unique"):
    variant = "" if cohort == "unique" else cohort
    for prime, seed, table, identity, name, _ in PREVIOUS["corpus"]():
        if name.endswith("-offset"):
            workload = f"compactretainedphasetie{variant}257263-offset"
            records = MODEL["periodic_records"](table, seed, prime, workload)
            yield prime, seed, table, identity, workload, records


def verify_geometry(streams, cohort):
    checked = prefixes = 0
    for prime, seed, table, identity, name, records in streams:
        context = name, prime.bit_length(), seed
        reference = records[0][:263]
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if short:
                assert len(record) == 257 and record[:4] == reference[:4] == reference[9:13], context
                phases = tuple(phase for phase in range(263)
                               if all(value == reference[(phase + row) % 263] for row, value in enumerate(record)))
                assert phases == COHORTS[cohort], (context, phases)
                prefixes += 1
            else:
                assert len(record) == 264 and record[263] == record[0] != record[257], context
                reference = record[:263]
                if cohort == "multiple":
                    assert len(set(reference)) == 6, context
            payload = MODEL["certificate"](identity, record)
            expected = not short or cohort != "invalid"
            assert MODEL["replay"](table, payload, 1, prime, MODEL["affine"], layout=LAYOUT) == expected, context
            checked += 1
    assert (len(streams), checked, prefixes) == (9, 144, 99)
    print(f"Verified {prefixes} {cohort} phase sets and {checked} affine decisions in {len(streams)} streams.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #254 native source directory")
    args = parser.parse_args()
    cohorts = {name: list(corpus(name)) for name in COHORTS}
    for name, streams in cohorts.items():
        verify_geometry(streams, name)
    if args.baseline:
        native = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
        native["measure_native_baseline"](cohorts["unique"], args.baseline)
