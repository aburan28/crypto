"""Verify the length-268 target and visible-first control against PR #242."""

import argparse
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-absent-second-checkpoint.py"))
MODEL, LAYOUT, EARLIER = PREVIOUS["MODEL"], PREVIOUS["LAYOUT"], PREVIOUS["EARLIER"]


def corpus(*, first_agrees=True):
    prefix = "compactthirdasymmetric" if first_agrees else "compactthirdasymmetricfirstmiss"
    for prime, seed in product(LAYOUT.primes, EARLIER["TIMING"]["SEEDS"]):
        table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
        identity = MODEL["fingerprint"](table, prime, LAYOUT)
        for held, placement in product((257, 263), ("start", "offset")):
            name = f"{prefix}268{held}-{placement}"
            yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, *, first_agrees=True):
    records_checked = short_records = 0
    first, predecessor = set(range(4)), set(range(1, 5))
    assert first & predecessor == {1, 2, 3}
    assert first | predecessor == set(range(268 - 263))
    assert first | predecessor | set(range(4, 8)) == set(range(8))
    for prime, seed, table, identity, name, records in streams:
        held = int(name.split("-")[0][-3:])
        cold = records[0]
        cold_distinct = len(set(cold[:held]))
        context = name, prime.bit_length(), seed
        if held == 263:
            assert cold[1:5] == cold[264:268], context
            assert not any(cold[4:8] == cold[stride + 4:stride + 8]
                           for stride in range(257, 263)), context
            assert sum(head != tail for head, tail in zip(cold, cold[263:])) <= 4, context
        payload = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT), context
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            assert len(record) == 268, context
            if not short:
                continue
            assert [stride for stride in range(257, 264)
                    if record[4:8] == record[stride + 4:stride + 8]] == [257], context
            visible = record[267:271]
            assert len(visible) == 1 and (visible == record[4:5]) == first_agrees, context
            assert not record[269:273] and not record[275:279], context
            for stride in (257, 263):
                changed = tuple(i for i, (head, tail) in enumerate(zip(record, record[stride:])) if head != tail)
                assert len(changed) == (3 if stride == 257 else 4), context
                if first_agrees:
                    assert changed == ((8, 9, 10) if stride == 257 else (0, 1, 2, 3)), context
                for offset in (0, 1):
                    window = record[stride + offset:stride + offset + 4]
                    assert len(window) == 4 and (window == record[offset:offset + 4]) == (stride == 257), context
            assert len(record[132:260]) == 128, context
            assert sum(row != record[132 + (i - 132) % 128] for i, row in enumerate(record)) > 2, context
            assert len(set(record[:held])) < cold_distinct, context
            short_records += 1
        records_checked += len(records)
    assert (len(streams), records_checked, short_records) == (36, 576, 396)
    label = "targets" if first_agrees else "visible-first disagreement controls"
    print(f"Verified {short_records} {label} across {records_checked} affine records in {len(streams)} streams.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #242 native source directory")
    args = parser.parse_args()
    targets = list(corpus())
    controls = list(corpus(first_agrees=False))
    verify_geometry(targets)
    verify_geometry(controls, first_agrees=False)
    if args.baseline:
        probe = PREVIOUS["PREVIOUS"]["OVERLAP"]["DISJOINT"]["verify_frozen_nominations"]
        probe(targets + controls, args.baseline, expected=792, baseline_pr=242)
        EARLIER["measure_baseline"](MODEL, targets, args.baseline)
