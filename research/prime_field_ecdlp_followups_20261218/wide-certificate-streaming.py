"""Measure bounded streaming replay of local synthetic wide certificates."""

import argparse
from functools import partial
from itertools import product
from pathlib import Path
from random import Random
import runpy
from sys import maxsize
from tempfile import TemporaryDirectory, TemporaryFile


KERNELS = runpy.run_path(str(Path(__file__).with_name("native-packed-batches.py")))
WIDE, HEADER, ROW = (KERNELS[name] for name in ("WIDE", "HEADER", "ROW"))
affine, replay = KERNELS["affine"], KERNELS["python_replay"]
certificate, fingerprint = KERNELS["certificate"], KERNELS["fingerprint"]
MAX_ROWS = 512


def certify_framing(stream, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    record = certificate(identity, [(0, 1, 1), (0, 2, 2)])
    smaller = certificate(identity, [(0, 1, 1)])
    pair = record + smaller
    wrong_sum = smaller[:-ROW.size] + ROW.pack(0, 1, 2)
    bad_index = smaller[:-ROW.size] + ROW.pack(0, 1, len(table) // WIDE.point.size)
    wrong_id = bytes(32) + smaller[32:]
    maximum = certificate(identity, [(0, 1, 1)] * MAX_ROWS)
    oversized = certificate(identity, [(0, 1, 1)] * (MAX_ROWS + 1))
    cases = [(pair, 2, True), (record * 2, 2, True), (maximum + smaller, 2, True),
             (record + wrong_id, 2, False), (record + wrong_sum, 2, False),
             (record + bad_index, 2, False), (pair, 1, False), (pair, 3, False),
             (pair + b"x", 2, False), (pair + smaller, 2, False),
             (record + HEADER.pack(identity, 0), 2, False),
             (record + HEADER.pack(identity, 0xffffffff), 2, False)]
    cases.extend((pair[:end], 2, False) for end in range(len(pair)))
    for data, count, expected in cases:
        assert replay(table, data, count, p, affine, layout=WIDE) == expected
        assert packed(table, data, count, p) == expected
        for cap in (0, 1, 2, 5, 11, 12, 13, 31, 35, 36, 37, 127, 4093, 6179):
            assert stream(table, data, count, p, cap) == expected, (len(data), cap)
    # The packed and affine controls accept this true record. The bounded
    # transport explicitly excludes it even when the entire payload exists.
    assert replay(table, oversized, 1, p, affine, layout=WIDE)
    assert packed(table, oversized, 1, p)
    assert not stream(table, oversized, 1, p, 1)
    print(f"{p.bit_length()}-bit framing passed {len(cases) * 14 + 1} split and size checks")


def certify_refills(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    window_size = 4 * (HEADER.size + ROW.size * MAX_ROWS)
    counts = (511, 1, 17, 512, 509, 2, 512, 19) * 3
    records = [certificate(identity, [(0, 1, 1)] * n) for n in counts]
    stream = b"".join(records)
    count = len(records)
    assert len(stream) > 3 * window_size // 2
    bad_sum = stream[:-ROW.size] + ROW.pack(0, 1, 2)
    wrong_id = b"".join(records[:-1]) + bytes(32) + records[-1][32:]
    edges = [boundary + delta for boundary in range(window_size, len(stream), window_size)
             for delta in (-1, 0, 1)]
    edges.append(len(stream) - 1)
    cases = [(stream, True), (stream + b"x", False), (bad_sum, False), (wrong_id, False)]
    cases.extend((stream[:end], False) for end in edges)
    for data, expected in cases:
        assert replay(table, data, count, p, affine, layout=WIDE) == expected
        assert packed(table, data, count, p) == expected
        for cap in (0, 37, 4093, window_size - 1, window_size + 1):
            assert reader(table, data, count, p, cap) == expected, (len(data), cap)
    print(f"{p.bit_length()}-bit uneven-record refills passed {len(cases) * 5} checks")


def certify_reference(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    rows = [(0, 1, 1)] * MAX_ROWS
    good = certificate(identity, rows)
    bad = certificate(identity, rows[:-1] + [(0, 1, 2)])
    for index in (1, 3, 4, 7, 8):
        # Same-length invalid data can occupy either a fresh or a recycled offset.
        data = good * index + bad + good * (8 - index)
        assert not replay(table, data, 9, p, affine, layout=WIDE)
        assert not packed(table, data, 9, p)
        for cap in (0, 4093, 6180, 24719):
            assert not reader(table, data, 9, p, cap)


def certify_rotations(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    # Distinct triples with the same left index collide in the anchor probe.
    cycle = [(1, right, right + 1) for right in range(2, 130)]
    reference = certificate(identity, cycle * 4)
    for shift in (9, 51, 127):
        rotated = cycle[shift:] + cycle[:shift]
        target = rotated * 2 + rotated[:1]
        changed = target.copy()
        changed[-1] = (1, 131, 132)
        wrong_tail = target.copy()
        left, right, result = wrong_tail[-1]
        wrong_tail[-1] = left, right, result + 1
        wrong_first_block = target.copy()
        left, right, result = wrong_first_block[27]
        wrong_first_block[27] = left, right, result + 1
        cases = [(target, True), (target[:128], True), (target[:121], True),
                 (changed, True), (wrong_tail, False), (wrong_first_block, False)]
        for rows, expected in cases:
            data = reference + certificate(identity, rows)
            assert replay(table, data, 2, p, affine, layout=WIDE) == expected
            assert packed(table, data, 2, p) == expected
            for cap in (0, 37, 4093, 6179, 6181):
                assert reader(table, data, 2, p, cap) == expected, (shift, len(rows), cap)
    print(f"{p.bit_length()}-bit rotating anchor, change and partial-block checks passed")


def certify_sparse_rotations(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    for period in (97, 128):
        cycle = KERNELS["record_batch"](table, 133, p, f"cycle{period}")[0][:period]
        reference = certificate(identity, (cycle * 6)[:MAX_ROWS])
        rotation = cycle[1:] + cycle[:1]
        rows = rotation * 2 + rotation[:3]
        replacement = next(row for row in KERNELS["ordinary_rows"](table) if row not in cycle)
        for index in (0, 3, period - 2, period - 1, period, len(rows) - 1):
            changed = rows.copy()
            changed[index] = replacement
            wrong = changed.copy()
            left, right, result = wrong[index]
            wrong[index] = left, right, 1 if result != 1 else 2
            wrong_after_change = changed.copy()
            other = (index + period) % len(rows)
            left, right, result = wrong_after_change[other]
            wrong_after_change[other] = left, right, 1 if result != 1 else 2
            for candidate, expected in ((changed, True), (wrong, False), (wrong_after_change, False)):
                data = reference + certificate(identity, candidate)
                assert replay(table, data, 2, p, affine, layout=WIDE) == expected
                assert packed(table, data, 2, p) == expected
                for cap in (0, 53, 6201):
                    assert reader(table, data, 2, p, cap) == expected, (period, index, cap)
    print(f"{p.bit_length()}-bit sparse rotation and second-mismatch checks passed")


def certify_prefix_recovery(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    period = 128
    cycle = [(1, right, right + 1) for right in range(2, 10)]
    cycle += [(left, left + 1, 2 * left + 1) for left in range(9, 129)]
    # Matching pairs can point to two phases with different following rows.
    cycle[10:12] = cycle[:2]
    reference = certificate(identity, cycle * 4)
    for shift in (1, 10, period - 3, period - 1):
        rotation = cycle[shift:] + cycle[:shift]
        rows = rotation * 2 + rotation[:3]
        for index in (0, 1, 2, 3):
            changed = rows.copy()
            changed[index] = (1, 131, 132)
            wrong = changed.copy()
            wrong[index] = (1, 131, 133)
            two_changes = changed.copy()
            other = 3 - index
            two_changes[other] = (1, 132, 133)
            two_wrong = two_changes.copy()
            two_wrong[other] = (1, 132, 134)
            for candidate, expected in ((changed, True), (wrong, False),
                                        (two_changes, True), (two_wrong, False)):
                data = reference + certificate(identity, candidate)
                assert replay(table, data, 2, p, affine, layout=WIDE) == expected
                assert packed(table, data, 2, p) == expected
                for cap in (0, 37, 6201):
                    assert reader(table, data, 2, p, cap) == expected, (shift, index, cap)
    print(f"{p.bit_length()}-bit prefix pair, wrap and collision checks passed")


def certify_two_changes(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    for period in (97, 128):
        cycle = KERNELS["record_batch"](table, 133, p, f"cycle{period}")[0][:period]
        reference = certificate(identity, (cycle * 6)[:MAX_ROWS])
        replacements = [row for row in ((1, right, right + 1) for right in range(130, 140))
                        if row not in cycle][:3]
        assert len(replacements) == 3
        for shift in (1, 3):
            rotation = cycle[shift:] + cycle[:shift]
            rows = rotation * 2 + rotation[:2]
            for indices in ((period - 2, period - 1), (period - 1, len(rows) - 1)):
                changed = rows.copy()
                for index, replacement in zip(indices, replacements):
                    changed[index] = replacement
                cases = [(changed, True)]
                third_index = period
                three_changes = changed.copy()
                three_changes[third_index] = replacements[2]
                cases.append((three_changes, True))
                for index in (*indices, third_index):
                    wrong = (changed if index != third_index else three_changes).copy()
                    left, right, result = wrong[index]
                    wrong[index] = left, right, 1 if result != 1 else 2
                    cases.append((wrong, False))
                for candidate, expected in cases:
                    data = reference + certificate(identity, candidate)
                    assert replay(table, data, 2, p, affine, layout=WIDE) == expected
                    assert packed(table, data, 2, p) == expected
                    for cap in (0, 37, 6201):
                        assert reader(table, data, 2, p, cap) == expected, (period, shift, indices, cap)
    print(f"{p.bit_length()}-bit two-row validation and third-mismatch fallbacks passed")


def certify_third_pair(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    for period in (97, 128):
        cycle = [(left, left + 1, 2 * left + 1) for left in range(1, period + 1)]
        # At shift nine the third pair also matches at the wrong predicted offset.
        cycle[13:15] = cycle[4:6]
        reference = certificate(identity, (cycle * 6)[:MAX_ROWS])
        for shift in (1, 9, period - 5, period - 4):
            rotation = cycle[shift:] + cycle[:shift]
            rows = rotation * 2 + rotation[:1]
            for first, second in ((0, 3), (1, 2)):
                changed = rows.copy()
                changed[first], changed[second] = (1, 341, 342), (1, 342, 343)
                three_changes = changed.copy()
                three_changes[-1] = (1, 343, 344)
                cases = [(changed, True), (three_changes, True)]
                for index in (first, second, len(rows) - 1):
                    wrong = (changed if index != len(rows) - 1 else three_changes).copy()
                    left, right, result = wrong[index]
                    wrong[index] = left, right, result + 1
                    cases.append((wrong, False))
                for candidate, expected in cases:
                    data = reference + certificate(identity, candidate)
                    assert replay(table, data, 2, p, affine, layout=WIDE) == expected
                    assert packed(table, data, 2, p) == expected
                    for cap in (0, 37, 6201):
                        assert reader(table, data, 2, p, cap) == expected, (period, shift, cap)
    print(f"{p.bit_length()}-bit third-pair wrap, collisions and fallback checks passed")


def certify_late_reference(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    cases = []
    for period in (97, 128):
        cycle = [(left, left + 1, 2 * left + 1) for left in range(1, period + 1)]
        reference = (cycle * 6)[:MAX_ROWS]
        reference[0], reference[3] = (1, 340, 341), (1, 341, 342)
        rotation = cycle[-1:] + cycle[:-1]
        candidate = rotation * 2 + rotation[:1]
        candidate[0], candidate[3] = (1, 342, 343), (1, 343, 344)
        late_edit = reference.copy()
        late_edit[period + 2] = (1, 344, 345)
        invalid_reference = late_edit.copy()
        invalid_reference[period + 2] = (1, 344, 346)
        invalid_candidate = candidate.copy()
        invalid_candidate[-1] = (1, 345, 347)
        cases += [(reference, candidate, True), (late_edit, candidate, True),
                  (invalid_reference, candidate, False), (reference, invalid_candidate, False),
                  (reference[:period + 8], candidate, True)]

    # A repeated four-row suffix seed proposes eight, although the record has
    # no whole period. Only independently verified rows may become a reference.
    pool = list(KERNELS["ordinary_rows"](table))
    impostor = Random(p + 17).sample(pool, MAX_ROWS)
    impostor[12:16] = impostor[4:8]
    candidate = impostor[8:16] * 3
    wrong = candidate.copy()
    left, right, result = wrong[-1]
    wrong[-1] = left, right, 1 if result != 1 else 2
    cases += [(impostor, candidate, True), (impostor, wrong, False)]

    for reference, candidate, expected in cases:
        data = certificate(identity, reference) + certificate(identity, candidate)
        assert replay(table, data, 2, p, affine, layout=WIDE) == expected
        assert packed(table, data, 2, p) == expected
        for cap in (0, 37, 6201):
            assert reader(table, data, 2, p, cap) == expected, (len(reference), cap)
    print(f"{p.bit_length()}-bit displaced hints and later verified references passed")


def certify_window_seed(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    for period in (97, 128):
        cycle = [(left, left + 1, 2 * left + 1) for left in range(1, period + 1)]
        seed = cycle * 2 + cycle[:1]
        seed[0], seed[3] = (1, 340, 341), (1, 341, 342)
        three_changes = seed.copy()
        three_changes[-1] = (1, 342, 343)
        cases = [(seed, True), (three_changes, True), (seed[:-2], True)]
        for index in (0, period + 1, len(seed) - 1):
            wrong = seed.copy()
            left, right, result = wrong[index]
            wrong[index] = left, right, result + 1
            cases.append((wrong, False))
        valid = certificate(identity, seed)
        for rows, expected in cases:
            record = certificate(identity, rows)
            for prefix, count in ((b"", 1), (valid, 2)):
                data = prefix + record
                assert replay(table, data, count, p, affine, layout=WIDE) == expected
                assert packed(table, data, count, p) == expected
                for cap in (0, 37, len(valid) + HEADER.size // 2):
                    assert reader(table, data, count, p, cap) == expected, (period, cap, count)
    print(f"{p.bit_length()}-bit seed verification, short spans and post-refill rejection passed")


def certify_agreeing_period(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    for period in (97, 128):
        cycle = [(left, left + 1, 2 * left + 1) for left in range(1, period + 1)]
        seed = (cycle * 5)[:min(MAX_ROWS, 4 * period + 1)]
        seed[0], seed[period + 3] = (1, 340, 341), (1, 341, 342)
        misleading = seed.copy()
        misleading[2 * period + 7] = misleading[3 * period + 7] = (1, 342, 343)
        invalid_period = misleading.copy()
        invalid_period[2 * period + 7] = invalid_period[3 * period + 7] = (1, 342, 344)
        invalid_outside = seed.copy()
        invalid_outside[0] = (1, 340, 342)
        disagreement = seed.copy()
        disagreement[3 * period + 9] = (1, 343, 344)
        short = seed[:4 * period - 1]
        cases = [(seed, True), (misleading, True), (invalid_period, False),
                 (invalid_outside, False), (disagreement, True), (short, True)]
        valid = certificate(identity, seed)
        for rows, expected in cases:
            record = certificate(identity, rows)
            for prefix, count in ((b"", 1), (valid, 2)):
                data = prefix + record
                assert replay(table, data, count, p, affine, layout=WIDE) == expected
                assert packed(table, data, count, p) == expected
                for cap in (0, 37, len(valid) + HEADER.size // 2):
                    assert reader(table, data, count, p, cap) == expected, (period, cap, count)
    print(f"{p.bit_length()}-bit agreeing-period hints and exact fallback checks passed")


def certify_period_switch(reader, packed, table, p, warm_records=4):
    identity = fingerprint(table, p, WIDE)
    seeds = {}
    for period in (97, 128):
        cycle = [(left, left + 1, 2 * left + 1) for left in range(1, period + 1)]
        rows = (cycle * 6)[:MAX_ROWS]
        rows[0], rows[period + 3] = (1, 340, 341), (1, 341, 342)
        seeds[period] = rows
    for original, replacement in ((97, 128), (128, 97)):
        prefix = certificate(identity, seeds[original]) * warm_records
        seed = seeds[replacement]
        false_hint = seed.copy()
        false_hint[20:24] = seed[4:8]
        invalid_seed = seed.copy()
        for index in (2 * replacement + 7, 3 * replacement + 7):
            left, right, result = seed[index]
            invalid_seed[index] = left, right, result + 1
        invalid_first = seed.copy()
        invalid_first[0] = (1, 340, 342)
        cases = [(seed, True), (false_hint, True), (seed[:2 * replacement - 1], True),
                 (invalid_seed, False), (invalid_first, False)]
        for rows, expected in cases:
            data = prefix + certificate(identity, rows)
            count = warm_records + 1
            assert replay(table, data, count, p, affine, layout=WIDE) == expected
            assert packed(table, data, count, p) == expected
            for cap in (0, 37, len(prefix) - HEADER.size // 2):
                assert reader(table, data, count, p, cap) == expected, (original, replacement, cap)
    print(f"{p.bit_length()}-bit switches after {warm_records} records and fallback cases passed")


def linked_period_template(rows, period, changes, matches, pool):
    # Give each connected component of the required equalities a distinct valid row.
    parents = list(range(rows))

    def root(row):
        while parents[row] != row:
            row = parents[row]
        return row

    for row in range(rows - period):
        if row not in changes:
            parents[root(row + period)] = root(row)
    for rival, matching_rows in matches:
        for row in matching_rows:
            parents[root(row + rival)] = root(row)
    roots = [root(row) for row in range(rows)]
    values = {group: next(pool) for group in dict.fromkeys(roots)}
    return [values[group] for group in roots]


def vary_linked_templates(templates, schedule, pool):
    records = []
    for template in schedule:
        base, changes = templates[template]
        record = base.copy()
        for row in changes:
            record[row] = next(pool)
        records.append(record)
    return records


def short_overlap_records(table, rng, rows, first, variant, schedule, *, later_rival=False,
                          shared_intervening=False, scan_followup_rows=0):
    overlap = rows - 263
    middle, earlier, end = overlap // 2, overlap * 3 // 4, overlap - 4
    deciding, later = overlap * 13 // 16, overlap * 7 // 8
    witness = later if later_rival else earlier
    shared = {row for start in (4, 12, middle, end) for row in range(start, start + 4)}
    if shared_intervening:
        for start in (overlap * 11 // 16, deciding):
            shared.update(range(start, start + 4))
    # Give the later rival the first two scan votes and the intended period the last.
    scan = (middle + 12, middle + 24, middle + 36) if scan_followup_rows else ()
    rival_matches = shared | {row for start in (witness, *scan[:-1]) for row in range(start, start + 4)}
    if scan_followup_rows == 10:
        # One rival vote survives extension and ties the intended vote.
        rival_matches.update(range(scan[0] + 4, scan[0] + 8))
    intended_matches = shared.copy()
    if later_rival:
        intended_matches.update(range(earlier, earlier + 4))
        if earlier + 4 <= deciding and deciding + 4 <= later:
            intended_matches.update(range(deciding, deciding + 4))
    if scan_followup_rows:
        intended_matches.update(range(scan[-1], scan[-1] + scan_followup_rows))
    rival_matches = sorted(rival_matches)
    pool = iter(rng.sample(list(KERNELS["ordinary_rows"](table)), 2 * rows + 4 * len(schedule)))
    templates = []
    for period, rival in ((first, 520 - first), (520 - first, first)):
        occupied = {rival + row for row in rival_matches}
        changes = {next(row for row in range(start, start + 4)
                        if period + row not in occupied and row not in intended_matches)
                   for start in (witness, *scan[:-1])}
        available = [row for row in range(rows - period)
                     if row not in intended_matches and not witness <= row < witness + 4
                     and row not in changes and period + row not in occupied]
        offset = 0 if variant == "all-leading-periods-start" else 3
        spare_changes = 4 - len(changes)
        changes.update(available[offset:offset + spare_changes])
        base = linked_period_template(rows, period, changes, ((rival, rival_matches),), pool)
        templates.append((base, tuple(period + row for row in sorted(changes))))
    return vary_linked_templates(templates, schedule, pool)


def ambiguous_later_records(table, rng, rows, first, variant, schedule):
    overlap = rows - 263
    middle, end = overlap // 2, overlap - 4
    earlier, later = overlap * 3 // 4, overlap * 7 // 8
    shared = {row for start in (4, 12, middle, end) for row in range(start, start + 4)}
    earlier_rows = set(range(earlier, earlier + 4))
    later_rows = set(range(later, later + 4))
    early_matches = sorted(shared | earlier_rows)
    late_matches = sorted(shared | later_rows)
    pool = iter(rng.sample(list(KERNELS["ordinary_rows"](table)), 2 * rows + 4 * len(schedule)))
    templates = []
    offset = 0 if variant == "all-leading-periods-start" else 3
    for period, rival in ((first, 520 - first), (520 - first, first)):
        matches = ((rival, early_matches), (260, late_matches))
        occupied = {other + row for other, matching_rows in matches for row in matching_rows}
        witness_change = next(row for row in range(earlier, earlier + 4) if period + row not in occupied)
        # Break the short stride at the end of the middle corroboration window.
        middle_change = middle + 4
        protected = shared | earlier_rows | later_rows | {middle_change}
        available = [row for row in range(rows - period) if row not in protected and period + row not in occupied]
        tail_changes = [witness_change, *available[offset:offset + 2]]
        changes = {*tail_changes, middle_change}
        base = linked_period_template(rows, period, changes, matches, pool)
        templates.append((base, (middle_change, *(period + row for row in sorted(tail_changes)))))
    return vary_linked_templates(templates, schedule, pool)


def corroborated_short_stride_records(table, rng, rows, first, short, schedule):
    overlap = rows - 263
    middle, end = overlap // 2, overlap - 4
    earlier, later = overlap * 3 // 4, overlap * 7 // 8
    long_matches = sorted({row for start in (4, 12, middle, end) for row in range(start, start + 4)})
    short_matches = sorted({row for start in (4, middle, end) for row in range(start, start + 4)})
    protected = set(long_matches) | set(range(earlier, earlier + 4)) | set(range(later, later + 4))
    pool = iter(rng.sample(list(KERNELS["ordinary_rows"](table)), 2 * rows + 4 * len(schedule)))
    templates = []
    for period, rival in ((first, 520 - first), (520 - first, first)):
        matches = ((rival, long_matches), (short, short_matches))
        occupied = {other + row for other, matching in matches for row in matching}
        available = [row for row in range(rows - period) if row not in protected and period + row not in occupied]
        changes = available[:4]
        base = linked_period_template(rows, period, changes, matches, pool)
        templates.append((base, tuple(period + row for row in changes)))
    return vary_linked_templates(templates, schedule, pool)


def short_proof_seed_records(table, rng, rows, first, variant, schedule):
    short = 128
    pool = iter(rng.sample(list(KERNELS["ordinary_rows"](table)), 4 + 2 * len(schedule)))
    # Shifts of one and seven modulo 128 give different long-overlap counts.
    seed_rows = (224, 229) if variant == "start" else (232, 237)
    templates = []
    for _ in range(2):
        ordinary, run = next(pool), next(pool)
        seed = [ordinary] * short
        seed[4:17] = [run] * 13
        base = (seed * ((rows + short - 1) // short))[:rows]
        templates.append((base, seed_rows))
    if first:
        templates.reverse()
    return vary_linked_templates(templates, schedule, pool)


def near_limit_aligned_seed_records(table, rng, rows, short, first, changes, schedule):
    pool = iter(rng.sample(list(KERNELS["ordinary_rows"](table)), 8 + 2 * len(schedule)))
    templates = []
    for _ in range(2):
        ordinary, anchor, alternate, separator = (next(pool) for _ in range(4))
        seed = [ordinary] * 257
        if short == 255:
            # The alternating anchor matches at shifts -2 and 6 and differs at shift -1.
            seed[2:8] = [anchor, alternate] * 3
            seed[10:14] = [anchor, alternate] * 2
        else:
            seed[3:8] = [anchor] * 5
            seed[10:14] = [anchor] * 4
        seed[40:45] = [separator] * 5
        templates.append(((seed * 2)[:rows], changes))
    if first:
        templates.reverse()
    return vary_linked_templates(templates, schedule, pool)


def held_long_budget_records(table, rng, rows, held, changes, schedule, *,
                             short_overlap=False, long_rival=False, held_anchor_miss=False):
    pool = iter(rng.sample(list(KERNELS["ordinary_rows"](table)), held + 4 + 2 * len(schedule)))
    long_seed = [next(pool) for _ in range(held)]
    ordinary, anchor, alternate, separator = (next(pool) for _ in range(4))
    short_seed = [ordinary] * 128
    if long_rival or held_anchor_miss:
        for start, end in ((4, 9), (11, 17), (19, 23)):
            short_seed[start:end] = [anchor] * (end - start)
        short_seed[48] = separator
    elif held == 257:
        short_seed[4:9] = [anchor] * 5
        short_seed[12:17] = [alternate] * 5
    else:
        for start, end in ((4, 8), (11, 15), (19, 22)):
            short_seed[start:end] = [anchor] * (end - start)
    if not (long_rival or held_anchor_miss):
        if short_overlap and held == 263:
            short_seed[1:4] = [separator] * 3
        else:
            short_seed[20 if short_overlap else 48] = separator
    long_changes = (held, held + 2) if short_overlap else (held + 20, held + 23)
    short_rows = (short_seed * 3)[:rows]
    if held_anchor_miss:
        rival = 520 - held
        short_rows = fitting_compact_rival_control(short_rows, rival)
        missing, repair = (271, 272) if held == 257 else (276, 275)
        short_rows[missing] = alternate
        short_rows[repair] = short_rows[repair - rival]
    templates = (((long_seed * 2)[:rows], long_changes), (short_rows, changes))
    return vary_linked_templates(templates, schedule, pool)


COMPACT_MIXED_SCHEDULE = (0, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1)
COMPACT_EARLIER_WINDOW_SWAPS = {
    271: (0, 1, 10, 12, 257, 258, 265, 266),
    272: (0, 1, 10, 11, 257, 258, 266, 271),
    273: (0, 1, 10, 11, 257, 258, 271, 272),
    274: (0, 11, 257, 271, 272, 273),
    275: (8, 265, 271, 272, 273, 274),
}
COMPACT_OVERLAP_AGREEMENT_SWAPS = (0, 1, 10, 11, 257, 258, 265, 266)
COMPACT_TWO_PARTIAL_WINDOW_SWAPS = {
    "compactthirdtwopartial": COMPACT_EARLIER_WINDOW_SWAPS[271],
    "compactthirdtwopartialagree": COMPACT_OVERLAP_AGREEMENT_SWAPS,
    "compactthirdtwopartialfirstmiss": (0, 1, 10, 12, 257, 258, 265, 268),
}
COMPACT_ABSENT_SECOND_SWAPS = {
    "compactthirdabsentsecond": COMPACT_OVERLAP_AGREEMENT_SWAPS,
    "compactthirdabsentsecondfirstmiss": (1, 4, 10, 11, 258, 261, 265, 266),
}
COMPACT_ASYMMETRIC_BUDGET_SWAPS = {
    "compactthirdasymmetric": COMPACT_OVERLAP_AGREEMENT_SWAPS,
    "compactthirdasymmetricfirstmiss": (1, 4, 10, 258, 261, 265, 266),
}
COMPACT_ONE_COMMON_WINDOW_SWAPS = {
    "compactthirdonecommon": COMPACT_OVERLAP_AGREEMENT_SWAPS,
    "compactthirdonecommonoffsetmiss": (0, 1, 8, 10, 11, 258, 265, 266),
    "compactthirdonecommonbudgetmiss": (1, 10, 11, 258, 265, 266),
}
COMPACT_THREE_ROW_OVERLAP_SWAPS = {
    "compactthirdthreeoverlap": (0, 1, 10, 11, 257, 258, 265),
    "compactthirdthreeoverlapoffsetmiss": (0, 1, 8, 10, 11, 258, 265),
    "compactthirdthreeoverlapbudgetmiss": (1, 10, 11, 258, 265),
}
COMPACT_ZERO_SHORTER_CHANGES_SWAPS = {
    "compactthirdzerochange": (0, 1, 10, 11, 257, 258),
    "compactthirdzerochangeoffsetmiss": (0, 1, 10, 11, 258),
    "compactthirdzerochangebudgetmiss": (1, 10, 11, 258),
}
COMPACT_ONE_ROW_OVERLAP_SWAPS = {
    "compactthirdonerow": COMPACT_ZERO_SHORTER_CHANGES_SWAPS["compactthirdzerochange"],
    "compactthirdonerowoffsetmiss": COMPACT_ZERO_SHORTER_CHANGES_SWAPS["compactthirdzerochangeoffsetmiss"],
    "compactthirdonerowbudgetmiss": COMPACT_ZERO_SHORTER_CHANGES_SWAPS["compactthirdzerochangebudgetmiss"],
}
COMPACT_WARM_NO_OVERLAP_SWAPS = {
    "compactthirdwarmzero": COMPACT_ONE_ROW_OVERLAP_SWAPS["compactthirdonerow"],
    "compactthirdwarmzerooffsetmiss": COMPACT_ONE_ROW_OVERLAP_SWAPS["compactthirdonerowoffsetmiss"],
    "compactthirdwarmzerofirstmiss": (0, 1, 10, 11, 257, 258, 262),
}
COMPACT_WARM_FINAL_ROW_SWAPS = {
    "compactthirdwarmone": COMPACT_WARM_NO_OVERLAP_SWAPS["compactthirdwarmzero"],
    "compactthirdwarmoneoffsetmiss": COMPACT_WARM_NO_OVERLAP_SWAPS["compactthirdwarmzerooffsetmiss"],
    "compactthirdwarmonelastmiss": (0, 1, 10, 11, 257, 258, 261),
}
COMPACT_WARM_COMPLETE_WINDOW_SWAPS = {
    "compactthirdwarmwindow": COMPACT_WARM_FINAL_ROW_SWAPS["compactthirdwarmone"],
    "compactthirdwarmwindowoffsetmiss": COMPACT_WARM_FINAL_ROW_SWAPS["compactthirdwarmoneoffsetmiss"],
    "compactthirdwarmwindowshortfits": None,
}
COMPACT_WARM_PARTIAL_WINDOW_SWAPS = {
    "compactthirdwarmpartial": COMPACT_WARM_COMPLETE_WINDOW_SWAPS["compactthirdwarmwindow"],
    "compactthirdwarmpartialoffsetmiss": COMPACT_WARM_COMPLETE_WINDOW_SWAPS["compactthirdwarmwindowoffsetmiss"],
    "compactthirdwarmpartialshortfits": None,
}
COMPACT_WARM_SHIFTED_SEED_SWAPS = {
    "compactthirdwarmshifted": COMPACT_WARM_PARTIAL_WINDOW_SWAPS["compactthirdwarmpartial"],
    "compactthirdwarmshiftedoffsetmiss": COMPACT_WARM_PARTIAL_WINDOW_SWAPS["compactthirdwarmpartialoffsetmiss"],
    "compactthirdwarmshiftedshortfits": None,
}
COMPACT_WARM_SINGLE_ROW_SWAPS = {
    "compactthirdwarmsingle": (0, 1, 10, 11, 257),
    "compactthirdwarmsingleoffsetmiss": (0, 1, 10, 11),
    "compactthirdwarmsingleshortfits": None,
}
COMPACT_PARTIAL_SECOND_CHANGES = {
    (276, 257): (271, 272, 273, 275),
    (277, 257): (265, 271, 272, 276),
    (278, 257): (265, 266, 272, 275),
    (276, 263): (0, 1, 12, 265),
    (277, 263): (265, 266, 271, 276),
    (278, 263): (10, 16, 20, 265, 266, 271, 273, 277),
}


def compact_earlier_window_record(source, rows, swaps):
    record = source[:rows]
    alternate = {record[0]: record[2], record[2]: record[0]}
    record[257:] = record[:rows - 257]
    for offset in swaps:
        record[offset] = alternate[record[offset]]
    return record


def compact_retained_prefix_records(records, phase, control, *, control_row=112):
    batch = []
    reference = records[0][:263]
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if short:
            record = (reference[phase:] + reference[:phase])[:257]
            if control == "changed":
                record[control_row] = next(row for row in reference if row != record[control_row])
            elif control == "invalid":
                left, right, result = record[control_row]
                record[control_row] = left, right, 1 if result != 1 else 2
        else:
            reference = record[:263]
        batch.append(record)
    return batch


def retained_phase_components():
    parents = list(range(263))

    def root(index):
        while parents[index] != index:
            index = parents[index]
        return index

    for index in range(257):
        parents[root((index + 9) % 263)] = root(index)
    return tuple(root(index) for index in range(263))


def compact_retained_phase_tie_records(records, control):
    references = []
    components = retained_phase_components() if control == "multiple" else ()
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if not short:
            if components:
                reference = [record[index] for index in components]
            else:
                reference = record[:263]
                reference[9:13] = reference[:4]
            record = reference + reference[:1]
        references.append(record)
    return compact_retained_prefix_records(references, 9, control)


def compact_retained_later_window_records(records, control):
    width = 3 if control == "ambiguous" else 2
    references = []
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if not short:
            reference = record[:263]
            reference[15:15 + width] = reference[6:6 + width]
            record = reference + reference[:1]
        references.append(record)
    return compact_retained_prefix_records(references, 9, control)


def compact_retained_joint_window_records(records, control):
    references = []
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if not short:
            reference = record[:263]
            reference[51:55] = reference[29:33]
            if control == "ambiguous":
                reference[20:24] = reference[29:33]
            record = reference + reference[:1]
        references.append(record)
    return compact_retained_prefix_records(references, 9, control)


def compact_retained_three_window_records(records, control):
    references = []
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if not short:
            reference = record[:263]
            reference[37:41] = reference[15:19]
            reference[20:24] = reference[29:33]
            reference[87:91] = reference[29:33]
            reference[76:80] = reference[54:58]
            reference[112:116] = reference[54:58]
            if control == "ambiguous":
                reference[45:49] = reference[54:58]
            record = reference + reference[:1]
        references.append(record)
    return compact_retained_prefix_records(references, 9, control)


def compact_retained_four_window_records(records, control):
    references = []
    rivals = {0, 90, 121, 180}
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if not short:
            reference = record[:263]
            for start, missing in ((6, 90), (20, 121), (45, 180), (70, 0)):
                supported = rivals if control == "ambiguous" and start == 70 else rivals - {missing}
                template = reference[start + 9:start + 13]
                for rival in supported:
                    offset = start + rival
                    reference[offset:offset + 4] = template
            record = reference + reference[:1]
        references.append(record)
    return compact_retained_prefix_records(references, 9, control)


def compact_retained_five_window_records(records, control):
    references = []
    rivals = {0, 30, 110, 114, 144}
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if not short:
            reference = record[:263]
            for start, omitted in ((6, 30), (20, 110), (45, 114), (70, 144), (96, 0)):
                matches = rivals if control == "ambiguous" and start == 96 else rivals - {omitted}
                template = reference[start + 9:start + 13]
                for rival in matches:
                    offset = start + rival
                    if offset == 6:
                        assert template[-1] == reference[9]
                    reference[offset:offset + 4] = template
            record = reference + reference[:1]
        references.append(record)
    return compact_retained_prefix_records(references, 9, control)


def compact_retained_six_window_records(records, control):
    references = []
    rivals = {0, 18, 118, 128, 138, 148}
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if not short:
            reference = record[:263]
            for start, omitted in ((6, 18), (20, 118), (45, 128), (70, 138), (96, 148), (110, 0)):
                matches = rivals if control == "ambiguous" and start == 110 else rivals - {omitted}
                template = reference[start + 9:start + 13]
                for rival in matches:
                    offset = start + rival
                    if offset == 6:
                        assert template[-1] == reference[9]
                    reference[offset:offset + 4] = template
            record = reference + reference[:1]
        references.append(record)
    return compact_retained_prefix_records(references, 9, control, control_row=120)


def compact_retained_tail_row_records(records, control):
    references = []
    rivals = {0, 19, 54, 129, 134, 138, 148}
    witnesses = ((6, 4, 148), (20, 4, 129), (45, 4, 54), (70, 4, 138),
                 (96, 4, 19), (110, 4, 134), (243, 1, 0))
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if not short:
            reference = record[:263]
            for start, width, omitted in witnesses:
                matches = rivals if control == "ambiguous" and start == 243 else rivals - {omitted}
                template = reference[start + 9:start + 9 + width]
                for rival in matches:
                    for index, row in enumerate(template):
                        destination = (rival + start + index) % 263
                        if destination == 9:
                            assert row == reference[9]
                        reference[destination] = row
            record = reference + reference[:1]
        references.append(record)
    return compact_retained_prefix_records(references, 9, control, control_row=120)


def compact_retained_final_row_records(records, control):
    if control == "ambiguous":
        references = []
        for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
            if not short:
                reference = record[:263]
                reference[256] = reference[2]
                record = reference + reference[:1]
            references.append(record)
        records = references
    return compact_retained_prefix_records(records, 9, control, control_row=120)


COMPACT_RETAINED_INTERIOR_ROWS = (133, 162, 192, 224)


def compact_retained_interior_records(records, cohort):
    aliases = COMPACT_RETAINED_INTERIOR_ROWS
    if cohort != "ambiguous":
        aliases = aliases[:-1]
    references = []
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if not short and cohort != "first":
            reference = record[:263]
            for index in aliases:
                reference[index] = reference[index + 9]
            record = reference + reference[:1]
        references.append(record)
    control = cohort if cohort in ("changed", "invalid") else ""
    records = compact_retained_prefix_records(references, 9, control, control_row=120)
    if cohort == "neither":
        last = COMPACT_RETAINED_INTERIOR_ROWS[-1]
        for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
            if not short:
                reference = record[:263]
                continue
            rivals = (reference[last], reference[last + 9])
            record[last] = next(row for row in reference if row not in rivals)
    return records


COMPACT_THREE_PHASE_ALIASES = {
    "early": (0, 1), "last": (2, 3), "ambiguous": (3, 4),
    "changed": (2, 3), "invalid": (2, 3), "neither": (2, 3),
}


def compact_retained_three_phase_records(records, cohort):
    first_count, third_count = COMPACT_THREE_PHASE_ALIASES[cohort]
    interior = COMPACT_RETAINED_INTERIOR_ROWS
    fixed = tuple(row for start, width in ((6, 4), (20, 4), (45, 4), (70, 4),
                                           (96, 4), (110, 4), (243, 1), (256, 1))
                  for row in range(start, start + width))
    references = []
    for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
        if not short:
            reference = record[:263]
            for offset, aliases in ((0, interior[:first_count]), (18, (*fixed, *interior[:third_count]))):
                for row in aliases:
                    reference[(offset + row) % 263] = reference[(9 + row) % 263]
            record = reference + reference[:1]
        references.append(record)
    control = cohort if cohort in ("changed", "invalid") else ""
    records = compact_retained_prefix_records(references, 9, control, control_row=120)
    if cohort == "neither":
        last = interior[-1]
        for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
            if not short:
                reference = record[:263]
                continue
            rivals = (reference[last + 9], reference[last + 18])
            record[last] = next(row for row in reference if row not in rivals)
    return records


def periodic_records(table, seed, p, workload):
    kind, _, variant = workload.partition("-")
    if not variant:
        return KERNELS["record_batch"](table, seed, p, kind)

    if kind.startswith("compactretainedthreephasetie"):
        source = periodic_records(table, seed, p, f"compactretainedinteriortiefirst257263-{variant}")
        cohort = kind[len("compactretainedthreephasetie"):-6]
        return compact_retained_three_phase_records(source, cohort)
    if kind.startswith("compactretainedinteriortie"):
        source = periodic_records(table, seed, p, f"compactretainedfinalrowtieambiguous257263-{variant}")
        cohort = kind[len("compactretainedinteriortie"):-6]
        return compact_retained_interior_records(source, cohort)
    if kind.startswith("compactretainedfinalrowtie"):
        source = periodic_records(table, seed, p, f"compactretainedtailrowtieambiguous257263-{variant}")
        control = kind[len("compactretainedfinalrowtie"):-6]
        return compact_retained_final_row_records(source, control)
    if kind.startswith("compactretainedtailrowtie"):
        source = periodic_records(table, seed, p, f"compactretainedfourrowtieambiguous257263-{variant}")
        control = kind[len("compactretainedtailrowtie"):-6]
        return compact_retained_tail_row_records(source, control)
    if kind.startswith("compactretainedsixwindowtie"):
        source = periodic_records(table, seed, p, f"compactretainedfourrowtieambiguous257263-{variant}")
        control = kind[len("compactretainedsixwindowtie"):-6]
        return compact_retained_six_window_records(source, control)
    if kind.startswith("compactretainedfivewindowtie"):
        source = periodic_records(table, seed, p, f"compactretainedfourrowtieambiguous257263-{variant}")
        control = kind[len("compactretainedfivewindowtie"):-6]
        return compact_retained_five_window_records(source, control)
    if kind.startswith("compactretainedfourwindowtie"):
        source = periodic_records(table, seed, p, f"compactretainedfourrowtieambiguous257263-{variant}")
        control = kind[len("compactretainedfourwindowtie"):-6]
        return compact_retained_four_window_records(source, control)
    if kind.startswith("compactretainedthreewindowtie"):
        source = periodic_records(table, seed, p, f"compactretainedfourrowtieambiguous257263-{variant}")
        control = kind[len("compactretainedthreewindowtie"):-6]
        return compact_retained_three_window_records(source, control)
    if kind.startswith("compactretainedjointtie"):
        source = periodic_records(table, seed, p, f"compactretainedfourrowtieambiguous257263-{variant}")
        control = kind[len("compactretainedjointtie"):-6]
        return compact_retained_joint_window_records(source, control)
    if kind.startswith("compactretainedfourrowtie"):
        source = periodic_records(table, seed, p, f"compactretainedwindowtieambiguous257263-{variant}")
        control = kind[len("compactretainedfourrowtie"):-6]
        if control == "ambiguous":
            source = [record if short else record[:18] + record[9:10] + record[19:]
                      for short, record in zip(COMPACT_MIXED_SCHEDULE, source, strict=True)]
        return compact_retained_prefix_records(source, 9, control)
    if kind.startswith("compactretainedwindowtie"):
        source = periodic_records(table, seed, p, f"compactretainedphasetie257263-{variant}")
        control = kind[len("compactretainedwindowtie"):-6]
        return compact_retained_later_window_records(source, control)
    if kind.startswith("compactretainedphasetie"):
        source = periodic_records(table, seed, p, f"compactretainedprefix257263-{variant}")
        control = kind[len("compactretainedphasetie"):-6]
        return compact_retained_phase_tie_records(source, control)
    if kind.startswith("compactretainedprefix"):
        source = periodic_records(table, seed, p, f"compactthirdwarmsingle258263-{variant}")
        control = kind[len("compactretainedprefix"):-6]
        phase = 9 if variant == "offset" else 0
        return compact_retained_prefix_records(source, phase, control)

    cold_schedule = (0, 0, 0, 1) * 2 + (0, 1) * 4
    if kind.startswith(("compactthirddisjoint", "compactthirdshortersecond", "compactthirdoverlap",
                        "compactthirdtwopartial", "compactthirdabsentsecond", "compactthirdasymmetric",
                        "compactthirdonecommon", "compactthirdthreeoverlap", "compactthirdzerochange",
                        "compactthirdonerow", "compactthirdwarmzero", "compactthirdwarmone",
                        "compactthirdwarmwindow", "compactthirdwarmpartial", "compactthirdwarmshifted",
                        "compactthirdwarmsingle")):
        rows, held = int(kind[-6:-3]), int(kind[-3:])
        source = periodic_records(table, seed, p, f"compactthirdearly285{held}-{variant}")
        if rows == 258:
            swaps = COMPACT_WARM_SINGLE_ROW_SWAPS[kind[:-6]]
        elif rows == 259:
            swaps = COMPACT_WARM_SHIFTED_SEED_SWAPS[kind[:-6]]
        elif rows == 260:
            swaps = COMPACT_WARM_PARTIAL_WINDOW_SWAPS[kind[:-6]]
        elif rows == 261:
            swaps = COMPACT_WARM_COMPLETE_WINDOW_SWAPS[kind[:-6]]
        elif rows == 262:
            swaps = COMPACT_WARM_FINAL_ROW_SWAPS[kind[:-6]]
        elif rows == 263:
            swaps = COMPACT_WARM_NO_OVERLAP_SWAPS[kind[:-6]]
        elif rows == 264:
            swaps = COMPACT_ONE_ROW_OVERLAP_SWAPS[kind[:-6]]
        elif rows == 265:
            swaps = COMPACT_ZERO_SHORTER_CHANGES_SWAPS[kind[:-6]]
        elif rows == 266:
            swaps = COMPACT_THREE_ROW_OVERLAP_SWAPS[kind[:-6]]
        elif rows == 267:
            swaps = COMPACT_ONE_COMMON_WINDOW_SWAPS[kind[:-6]]
        elif rows == 268:
            swaps = COMPACT_ASYMMETRIC_BUDGET_SWAPS[kind[:-6]]
        elif rows == 269:
            swaps = COMPACT_ABSENT_SECOND_SWAPS[kind[:-6]]
        elif rows == 270:
            swaps = COMPACT_TWO_PARTIAL_WINDOW_SWAPS[kind[:-6]]
        elif kind.startswith("compactthirdoverlapagree"):
            swaps = COMPACT_OVERLAP_AGREEMENT_SWAPS
        else:
            swaps = COMPACT_EARLIER_WINDOW_SWAPS[rows]
        records = []
        for short, original in zip(COMPACT_MIXED_SCHEDULE, source, strict=True):
            if short:
                record = (compact_short_proof_within_budget(original, rows) if swaps is None
                          else compact_earlier_window_record(original, rows, swaps))
            else:
                record = original[:max(rows, 264)]
            if not short and held == 263:
                if rows in (258, 259, 260, 261, 262, 263, 264, 265, 266, 267):
                    record[263:] = record[:len(record) - 263]
                elif rows in (268, 269):
                    record[265] = record[2]
            records.append(record)
        return records
    if kind.startswith("compactthirdpartial"):
        geometry = kind.removeprefix("compactthirdpartial")
        rows, held, winner = (int(geometry[index:index + 3]) for index in (0, 3, 6))
        source = periodic_records(table, seed, p, f"compactthirdearly285{held}-{variant}")
        records = [record[:rows] for record in source]
        for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
            if not short:
                continue
            replacement = record[271]
            record[257:] = record[:rows - 257]
            for offset in COMPACT_PARTIAL_SECOND_CHANGES[rows, winner]:
                record[offset] = replacement
        return records
    if kind.startswith("compactthirdboundary"):
        held, winner = int(kind[-6:-3]), int(kind[-3:])
        source = periodic_records(table, seed, p, f"compactthirdearly285{held}-{variant}")
        records = [record[:279] for record in source]
        changes = (265, 266, 272, 275) if winner == 257 else (265, 266, 271, 278)
        for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
            if not short:
                continue
            replacement = record[271]
            record[257:] = record[:22]
            for offset in changes:
                record[offset] = replacement
        return records
    if kind.startswith("compactthirdlatest"):
        geometry = kind.removeprefix("compactthirdlatest")
        rows, held, winner = (int(geometry[index:index + 3]) for index in (0, 3, 6))
        source_rows = max(285, rows + 4)
        source = periodic_records(table, seed, p, f"compactthirdearly{source_rows}{held}-{variant}")
        records = [record[:rows] for record in source]
        for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
            if not short:
                continue
            replacement = record[271]
            record[257:] = record[:rows - 257]
            record[12] = replacement
            if winner == 257:
                tail_changes = range(rows - 3, rows)
            else:
                start = 257 + rows - 263 - 4
                tail_changes = [index for index in range(start, start + 4)
                                if index > 270 and index != 275][:3]
            for index in tail_changes:
                record[index] = replacement
        return records
    if kind.startswith("compactthirdearly"):
        rows, held = int(kind[-6:-3]), int(kind[-3:])
        source = periodic_records(table, seed, p, f"compactthirdtie{rows + 4}{held}-{variant}")
        records = [record[:rows] for record in source]
        for short, record in zip(COMPACT_MIXED_SCHEDULE, records, strict=True):
            if not short:
                continue
            changed = record[283]
            record[257:] = record[:rows - 257]
            for offset in (271, 274, 277, 280):
                record[offset] = changed
        return records
    if kind.startswith(("compactthirdtie", "compactthirdheld")):
        rows, held = int(kind[-6:-3]), int(kind[-3:])
        records = periodic_records(table, seed, p, f"compactsoleheld{rows}{held}-{variant}")
        overlap = rows - 257
        changes = (271, 277, 280, 283) if held == 257 else (271, 277, 283, 286)
        for short, record in zip(COMPACT_MIXED_SCHEDULE, records):
            if not short:
                continue
            ordinary, anchor = record[168], record[132]
            pattern = (ordinary, ordinary, anchor, ordinary, anchor, anchor)
            prefix = [pattern[index % len(pattern)] for index in range(overlap)]
            changed = next(row for row in KERNELS["ordinary_rows"](table) if row not in record)
            # The six-row recurrence agrees at both strides throughout their common overlap.
            record[:overlap] = prefix
            record[128:128 + overlap] = prefix
            record[257:] = prefix
            for index in changes:
                record[index] = changed
            if kind.startswith("compactthirdheld"):
                restore, move = (280, 286) if held == 257 else (286, 280)
                record[restore] = record[restore - held]
                record[move] = changed
        return records
    if kind.startswith("compactsoleheld"):
        rows, held = int(kind[-6:-3]), int(kind[-3:])
        records = tuple(periodic_records(table, seed, p, f"compactbothmiss{rows}{period}-{variant}")
                        for period in (held, 520 - held))
        return [records[order][index] for index, order in enumerate(COMPACT_MIXED_SCHEDULE)]
    if kind.startswith(("heldlongbudget", "compactheldbudget", "compactrivalbudget",
                        "compactanchorbudget", "compactbothmiss")):
        rows, held = int(kind[-6:-3]), int(kind[-3:])
        changes = {"start": (112, 116), "offset": (120, 124)}[variant]
        schedule = COMPACT_MIXED_SCHEDULE
        records = held_long_budget_records(
            table, Random(p + seed + rows + held + sum(changes)), rows, held, changes, schedule,
            short_overlap=kind.startswith("compact"), long_rival=kind.startswith("compactrivalbudget"),
            held_anchor_miss=kind.startswith(("compactanchorbudget", "compactbothmiss")))
        if kind.startswith("compactbothmiss"):
            rival = 520 - held
            restore, miss = (271, 275) if held == 257 else (276, 271)
            for record, short in zip(records, schedule):
                if short:
                    # Move one aligned difference into the surviving rival anchor.
                    changed = record[restore]
                    record[restore] = record[restore - rival]
                    record[miss] = changed
        return records
    if kind.startswith(("alignedseed", "budgetaligned")):
        dimensions = kind[-7:]
        rows, short, first = int(dimensions[:3]), int(dimensions[3:6]), int(dimensions[6])
        positions = {"incomplete": (248, 249), "start": (64, 81), "offset": (193, 208)}[variant]
        salt = sum(positions) if kind.startswith("budgetaligned") else 0
        return near_limit_aligned_seed_records(
            table, Random(p + seed + rows + short + salt), rows, short, first, positions, cold_schedule)
    if kind.startswith("shortseedmismatch"):
        rows, first = int(kind[-4:-1]), int(kind[-1])
        return short_proof_seed_records(table, Random(p + seed + rows), rows, first, variant, cold_schedule)
    if kind.startswith("longbehindshort"):
        rows, first, short = int(kind[-6:-3]), int(kind[-3:]), int(variant)
        return corroborated_short_stride_records(table, Random(p + seed + rows + first + short),
                                                 rows, first, short, cold_schedule)
    if kind.startswith("ambiguouslater"):
        rows, first = int(kind[-6:-3]), int(kind[-3:])
        return ambiguous_later_records(table, Random(p + seed + rows + first), rows, first, variant, cold_schedule)
    if kind.startswith(("shortoverlap", "shortdeciding", "shortscan")):
        sizes = kind[-6:]
        rows, first = int(sizes[:3]), int(sizes[3:])
        followup_rows = {"shortscanextend": 8, "shortscancontinue": 10}.get(kind[:-6], 0)
        return short_overlap_records(table, Random(p + seed + rows + first), rows, first, variant,
                                     cold_schedule, later_rival=not kind.startswith("shortoverlap"),
                                     shared_intervening=kind.startswith("shortscan"),
                                     scan_followup_rows=followup_rows)
    cold_periods = {"cold257": (257, 263), "cold263": (263, 257)}
    if kind in cold_periods:
        batches = [periodic_records(table, seed, p, f"cycle{period}-{variant}")
                   for period in cold_periods[kind]]
        return [batches[pool][index] for index, pool in enumerate(cold_schedule)]
    alias_periods = {"alias257": (257, 263), "alias263": (263, 257),
                     "tie257": (257, 263), "tie263": (263, 257),
                     "masked257": (257, 263), "masked263": (263, 257),
                     "conflict257": (257, 263), "conflict263": (263, 257),
                     "reverse257": (257, 263), "reverse263": (263, 257),
                     "both257": (257, 263), "both263": (263, 257),
                     "neither257": (257, 263), "neither263": (263, 257)}
    scan_windows = (136, 148, 160)
    alias_periods.update({f"{family}{row}{period}": (period, 520 - period)
                          for family in ("scan", "vote", "wide", "span", "full", "none", "drop", "only", "lose", "dual", "zero", "sweep", "share", "miss", "agree", "absent", "clean", "other", "splitmatch", "splitmiss")
                          for row in scan_windows for period in (257, 263)})
    alias_periods.update({f"neutral{''.join(votes)}{period}": (period, 520 - period)
                          for votes in product(("match", "miss"), repeat=3)
                          for period in (257, 263)})
    alias_periods.update({f"positive{''.join(votes)}{period}": (period, 520 - period)
                          for votes in product(("early", "late", "match", "miss"), repeat=3)
                          if votes.count("early") > votes.count("late")
                          for period in (257, 263)})
    alias_periods.update({f"rescue{later}{deciding}{period}": (period, 520 - period)
                          for later, deciding in product(("match", "miss"), repeat=2)
                          for period in (257, 263)})
    alias_periods.update({f"later{window}{shared}{period}": (period, 520 - period)
                          for window, shared in product(("decision", "extra"), ("match", "miss"))
                          for period in (257, 263)})
    alias_periods.update({f"fittinglater{deciding}{extra}{period}": (period, 520 - period)
                          for deciding, extra in product(("match", "miss"), repeat=2)
                          for period in (257, 263)})
    alias_periods.update({f"agreedrival{deciding}{extra}{period}": (period, 520 - period)
                          for deciding, extra in product(("match", "miss"), repeat=2)
                          for period in (257, 263)})
    alias_periods.update({f"laterrival{early}{deciding}{period}": (period, 520 - period)
                          for early, deciding in product(("match", "miss"), repeat=2)
                          for period in (257, 263)})
    alias_periods.update({f"witness{early}{late}{period}": (period, 520 - period)
                          for early, late in product(("match", "miss"), repeat=2)
                          for period in (257, 263)})
    alias_periods.update({f"{window}{shared}{period}": (period, 520 - period)
                          for window, shared in product(("decision", "extra"), ("match", "miss"))
                          for period in (257, 263)})
    if kind in alias_periods:
        periods = alias_periods[kind]
        overlap = MAX_ROWS - max(periods)
        rng = Random(p + seed + periods[0])
        motif_repeats = 16
        shared_rows = 6 * motif_repeats
        tail_lengths = [period - shared_rows for period in periods]
        moving_witness = kind.startswith("scan")
        misleading_scan = kind.startswith("vote")
        empty_extension = kind.startswith("none")
        empty_continuation = kind.startswith("drop")
        rival_continuation = kind.startswith("only")
        lost_extension = kind.startswith(("lose", "zero"))
        scan_pattern = kind.rstrip("0123456789")
        one_rival_vote = scan_pattern in ("agree", "absent", "clean", "other")
        split_vote = scan_pattern in ("splitmatch", "splitmiss")
        neutral_scan = scan_pattern.startswith("neutral")
        earlier_wins = scan_pattern.startswith("positive")
        fitting_later_witness = scan_pattern.startswith("fittinglater")
        agreeing_rival = scan_pattern.startswith("agreedrival")
        misleading_later_witness = scan_pattern.startswith("laterrival")
        unresolved_witnesses = scan_pattern.startswith("witness")
        unresolved_rescue = scan_pattern.startswith("rescue")
        misleading_intervening = scan_pattern.startswith(("decision", "extra"))
        misleading_intervening_later = scan_pattern.startswith(("laterdecision", "laterextra"))
        shared_scan = kind.startswith("share")
        missed_scan = kind.startswith("miss")
        copy_all_scan_windows = kind.startswith("sweep") or shared_scan or missed_scan or one_rival_vote or split_vote or neutral_scan or earlier_wins
        dual_rival_extension = kind.startswith(("dual", "zero")) or copy_all_scan_windows
        extended_scan = kind.startswith("wide") or empty_extension
        full_overlap = kind.startswith("full") or rival_continuation or lost_extension or dual_rival_extension
        tied_extension = kind.startswith("span") or full_overlap or empty_continuation
        scan_fixture = moving_witness or misleading_scan or extended_scan or tied_extension
        independent_witness_changes = (unresolved_rescue or unresolved_witnesses
                                       or misleading_later_witness or fitting_later_witness or misleading_intervening
                                       or misleading_intervening_later or agreeing_rival)
        early_witness = earlier_wins or (independent_witness_changes and not misleading_intervening_later)
        misleading_later = scan_fixture or independent_witness_changes or kind.startswith(("reverse", "both", "neither"))
        mask_independent = kind.startswith("neither")
        copied_scan_windows = ()
        if scan_fixture:
            special_row = 0 if neutral_scan or earlier_wins else int(kind[len(scan_pattern):len(scan_pattern) + 3])
            copied_scan_windows = ((special_row,) if misleading_scan else
                                   tuple(row for row in scan_windows if row != special_row))
        scan_decoys = copied_scan_windows if misleading_scan or extended_scan or tied_extension else ()
        if copy_all_scan_windows:
            scan_decoys = scan_windows
        extended_decoy = max(scan_decoys) if tied_extension else None
        shared_rows = {special_row} if shared_scan else set()
        missed_rows = {special_row} if missed_scan else set()
        if one_rival_vote:
            second_row = min(row for row in scan_windows if row != special_row)
            shared_rows = {
                "agree": {special_row, second_row},
                "absent": set(),
                "clean": {special_row},
                "other": {second_row},
            }[scan_pattern]
            missed_rows = {special_row, second_row} - shared_rows
        if split_vote:
            neutral_row = min(row for row in scan_windows if row != special_row)
            shared_rows = {neutral_row} if scan_pattern == "splitmatch" else set()
            missed_rows = {neutral_row} - shared_rows
        if neutral_scan:
            votes = scan_pattern.removeprefix("neutral").replace("match", "+").replace("miss", "-")
            shared_rows = {row for row, vote in zip(scan_windows, votes) if vote == "+"}
            missed_rows = set(scan_windows) - shared_rows
        if earlier_wins:
            votes = (scan_pattern.removeprefix("positive").replace("early", "E").replace("late", "L")
                     .replace("match", "M").replace("miss", "N"))
            later_only = {row for row, vote in zip(scan_windows, votes) if vote == "L"}
            shared_rows = {row for row, vote in zip(scan_windows, votes) if vote == "M"}
            missed_rows = {row for row, vote in zip(scan_windows, votes) if vote == "N"}
        start_pattern = variant == "all-leading-periods-start"
        changes_per_record = 2 + int(mask_independent) + len(scan_decoys) - int(copy_all_scan_windows) + 2 * int(independent_witness_changes)
        sampled = rng.sample(list(KERNELS["ordinary_rows"](table)),
                             6 + sum(tail_lengths) + changes_per_record * len(cold_schedule))
        motif = sampled[:6] * motif_repeats
        cursor = 6
        cycles = []
        for index, length in enumerate(tail_lengths):
            cycle = motif + sampled[cursor:cursor + length]
            phase = 18 + 18 * index
            rotated = cycle[phase:] + cycle[:phase]
            if misleading_later or kind.startswith(("tie", "masked", "conflict")):
                windows = (overlap // 2, overlap - 4)
                if kind.startswith("conflict"):
                    windows += (overlap * 3 // 4,)
                if misleading_later:
                    witness = overlap * 3 // 4 if early_witness else overlap * 7 // 8
                    windows += (witness,)
                if unresolved_rescue or unresolved_witnesses or misleading_later_witness or agreeing_rival:
                    windows += (overlap * 7 // 8, overlap * 13 // 16, overlap * 11 // 16)
                if fitting_later_witness:
                    windows += (overlap * 13 // 16, overlap * 11 // 16)
                if misleading_intervening or misleading_intervening_later:
                    windows += (overlap * 13 // 16, overlap * 11 // 16)
                if kind.startswith("both"):
                    windows += (overlap * 13 // 16,)
                if scan_fixture:
                    windows += (overlap * 13 // 16, overlap * 11 // 16)
                    windows += copied_scan_windows
                if dual_rival_extension:
                    # Copy each rival window as a six-row recurrence, joining
                    # the intervals when adjacent windows share overlap rows.
                    spacing = abs(periods[0] - periods[1])
                    extra = overlap * 11 // 16
                    slices = []
                    copied_windows = [(row, 4 if row == special_row else 8) for row in scan_decoys]
                    copied_windows.append((extra, 4))
                    for row, width in copied_windows:
                        rival = (row + periods[index ^ 1]) % periods[index]
                        start, end = min(row, rival), max(row, rival) + width
                        if slices and start < slices[-1][1]:
                            slices[-1] = slices[-1][0], max(slices[-1][1], end)
                        else:
                            slices.append((start, end))
                    for start, end in slices:
                        span = end - start
                        motif_rows = rotated[start:start + spacing]
                        rotated[start:end] = (motif_rows * ((span + spacing - 1) // spacing))[:span]
                for row in windows:
                    if dual_rival_extension and row in scan_decoys:
                        continue
                    rival = (row + periods[index ^ 1]) % periods[index]
                    if row == extended_decoy:
                        # Repeat across the two overlapping extended windows.
                        spacing = abs(rival - row)
                        start = min(row, rival)
                        span_length = spacing + (10 if full_overlap else 8)
                        motif_rows = rotated[row:row + spacing]
                        rotated[start:start + span_length] = (motif_rows * 3)[:span_length]
                        if full_overlap and rival < row:
                            shift = 2 if start_pattern else 3
                            changed = rotated[row + shift + 1]
                            rotated[row + shift] = rotated[rival + shift] = changed
                    else:
                        rotated[rival:rival + 4] = rotated[row:row + 4]
                if tied_extension:
                    extra = overlap * 11 // 16
                    rival = (extra + periods[index ^ 1]) % periods[index]
                    low, high = sorted((extra, rival))
                    rotated[high:high + 4] = rotated[low:low + 4]
            cycles.append(rotated)
            cursor += length
        replacements = iter(sampled[cursor:])
        changed_offset = 17 if start_pattern else 22
        if kind.startswith(("masked", "conflict")):
            changed_offset = overlap * 3 // 4 + (0 if start_pattern else 2)
        if misleading_later:
            witness = overlap * 3 // 4 if early_witness else overlap * 7 // 8
            changed_offset = witness + (0 if start_pattern else 2)
        if unresolved_witnesses or fitting_later_witness:
            changed_offset = 70 if start_pattern else 72
        if misleading_later_witness:
            changed_offset = overlap * 7 // 8 + (2 if start_pattern else 3)
        independent_offset = overlap * 13 // 16 + (0 if start_pattern else 2)
        decoy_shift = 0 if start_pattern else 2
        records = []
        for template in cold_schedule:
            record = (cycles[template] * 2)[:MAX_ROWS]
            changed_row = periods[template] + special_row + 4 if empty_extension else 0
            if empty_continuation or rival_continuation:
                changed_row = special_row + 8
            elif lost_extension:
                changed_row = special_row + 4
            if independent_witness_changes:
                changed_row = periods[template] + (62 if start_pattern else 66)
            if agreeing_rival:
                changed_row = periods[template] + overlap * 7 // 8 + (2 if start_pattern else 3)
            if not copy_all_scan_windows:
                record[changed_row] = next(replacements)
            record[periods[template] + changed_offset] = next(replacements)
            if unresolved_rescue:
                rescue_misses = scan_pattern.startswith("rescuemiss")
                deciding_misses = scan_pattern.endswith("miss")
                offset = 2 if start_pattern else 3
                rescue_change = overlap * 7 // 8 + offset if rescue_misses else periods[template] + 76 + offset
                deciding_change = overlap * 13 // 16 + offset if deciding_misses else periods[template] + 94 + offset
                record[rescue_change] = next(replacements)
                record[deciding_change] = next(replacements)
            if fitting_later_witness or agreeing_rival:
                offset = 2 if start_pattern else 3
                deciding_misses = scan_pattern.startswith(("fittinglatermiss", "agreedrivalmiss"))
                extra_misses = scan_pattern.endswith("miss")
                deciding_change = overlap * 13 // 16 + offset if deciding_misses else periods[template] + 84 + offset
                extra_change = overlap * 11 // 16 + offset if extra_misses else periods[template] + 94 + offset
                record[deciding_change] = next(replacements)
                record[extra_change] = next(replacements)
            if misleading_later_witness:
                offset = 2 if start_pattern else 3
                earlier_misses = scan_pattern.startswith("laterrivalmiss")
                deciding_misses = scan_pattern.endswith("miss")
                earlier_change = witness + offset if earlier_misses else periods[template] + 84 + offset
                deciding_change = overlap * 13 // 16 + offset if deciding_misses else periods[template] + 94 + offset
                record[earlier_change] = next(replacements)
                record[deciding_change] = next(replacements)
            if unresolved_witnesses:
                offset = 2 if start_pattern else 3
                earlier_misses = scan_pattern.startswith("witnessmiss")
                later_misses = scan_pattern.endswith("miss")
                earlier_change = witness + offset if earlier_misses else periods[template] + 84 + offset
                later_change = overlap * 7 // 8 + offset if later_misses else periods[template] + 94 + offset
                record[earlier_change] = next(replacements)
                record[later_change] = next(replacements)
            if misleading_intervening or misleading_intervening_later:
                deciding = overlap * 13 // 16
                extra = overlap * 11 // 16
                decisive, shared = (deciding, extra) if scan_pattern.startswith(("decision", "laterdecision")) else (extra, deciding)
                offset = 2 if start_pattern else 3
                record[periods[template] + decisive + offset] = next(replacements)
                neutral_change = shared + offset if scan_pattern.endswith("miss") else periods[template] + 94 + offset
                record[neutral_change] = next(replacements)
            if mask_independent:
                record[periods[template] + independent_offset] = next(replacements)
            shift = decoy_shift
            if dual_rival_extension or (tied_extension and periods[template] > periods[template ^ 1]):
                # Keep the valid change outside the overlapping rival window.
                shift = 2 if start_pattern else 3
            for row in scan_decoys:
                replacement = next(replacements)
                if full_overlap and not dual_rival_extension and row == extended_decoy and periods[template] > periods[template ^ 1]:
                    # The true-period change is inside the rival's ten-row copy.
                    spacing = periods[template] - periods[template ^ 1]
                    replacement = record[row + spacing + shift]
                change = periods[template] + row + shift
                if (split_vote and row == special_row) or (earlier_wins and row in later_only):
                    change = periods[template ^ 1] + row + shift
                elif row in shared_rows:
                    change = periods[template] + row + 4
                elif row in missed_rows:
                    change = row + shift
                record[change] = replacement
            records.append(record)
        return records
    if kind in ("same257", "same263", "anchor257", "anchor263",
                "repeat257", "repeat263", "pair257", "pair263", "six257", "six263",
                "neighbor257", "neighbor263", "eight257", "eight263", "twelve257", "twelve263"):
        family = kind.rstrip("0123456789")
        period = int(kind.removeprefix(family))
        rng = Random(p + seed + period)
        rows = list(KERNELS["ordinary_rows"](table))
        change_count = 2 * len(cold_schedule)
        step = 1
        leading_row = 0
        offset_change = 3
        repeated_prefixes = {"six": (6, 36), "neighbor": (7, 32),
                             "eight": (8, 28), "twelve": (12, 19)}
        if family in repeated_prefixes:
            shared_count, repeats = repeated_prefixes[family]
            shared = rng.sample(rows, shared_count)
            distinct = period - len(shared) * repeats
            sampled = rng.sample([row for row in rows if row not in shared], 2 * distinct + change_count)
            templates = []
            for unique in (sampled[:distinct], sampled[distinct:2 * distinct]):
                block = []
                for separator in unique[:repeats]:
                    block.extend(shared)
                    block.append(separator)
                templates.append(block + unique[repeats:])
            replacements = iter(sampled[2 * distinct:])
            leading_row = 2 * shared_count + 1
            offset_change = leading_row + (3 if family == "six" else 2)
        elif family == "pair":
            shared = rng.sample(rows, 4)
            repeats = 40
            distinct = period - len(shared) * repeats
            sampled = rng.sample([row for row in rows if row not in shared], 2 * distinct + change_count)
            templates = []
            for unique in (sampled[:distinct], sampled[distinct:2 * distinct]):
                block = []
                for separator in range(0, 2 * repeats, 2):
                    block.extend(shared)
                    block.extend(unique[separator:separator + 2])
                templates.append(block + unique[2 * repeats:])
            replacements = iter(sampled[2 * distinct:])
            leading_row = 8
            offset_change = 11
        elif family == "repeat":
            repeated = rng.choice(rows)
            repeated_count = 96
            distinct = period - repeated_count
            sampled = rng.sample([row for row in rows if row != repeated], 2 * distinct + change_count)
            templates = []
            for unique in (sampled[:distinct], sampled[distinct:2 * distinct]):
                pairs = [row for neighbor in unique[:repeated_count] for row in (repeated, neighbor)]
                templates.append(pairs + unique[repeated_count:])
            replacements = iter(sampled[2 * distinct:])
            leading_row = 1
        elif family == "anchor":
            # Both templates and the changed leading rows share the crowded first index.
            common = [row for row in rows if row[0] == 1]
            rng.shuffle(common)
            replacements = iter(common[:change_count])
            templates = tuple(
                rng.sample(common[change_count:], 192) +
                rng.sample([row for row in rows if row[0] == index], period - 192)
                for index in (2, 3)
            )
            step = 47
        else:
            sampled = rng.sample(rows, 2 * period + change_count)
            templates = (sampled[:period], sampled[period:2 * period])
            replacements = iter(sampled[2 * period:])
        changed_row = period + (leading_row if variant == "all-leading-periods-start" else offset_change)
        records = []
        for index, template in enumerate(cold_schedule):
            cycle = templates[template]
            if family in repeated_prefixes:
                shift = (shared_count + 1) * ((repeats - 1) * index % repeats)
            elif family == "pair":
                shift = 6 * (37 * index % 40)
            elif family == "repeat":
                shift = 2 * (43 * index % 94)
            else:
                shift = step * index % period
            rotated = cycle[shift:] + cycle[:shift]
            record = (rotated * 2)[:MAX_ROWS]
            record[leading_row], record[changed_row] = next(replacements), next(replacements)
            records.append(record)
        return records

    period_patterns = {
        "alternating": (0, 0, 0, 0, 1, 1, 1, 1),
        "within": (0, 0, 1, 1),
        "interleaved": (0, 1),
        "fourth": (0, 0, 0, 1),
    }
    refresh_periods = {
        "refresh": 173, "half255first": 255, "half256first": 256,
        "long257first": 257, "long263first": 263,
    }
    paired_periods = {"paired257first": (257, 263), "paired263first": (263, 257)}
    pattern = kind.rstrip("0123456789")
    if kind[len(pattern):] in ("97", "128") and (
        pattern in period_patterns or pattern in refresh_periods or pattern in paired_periods
    ):
        periods = (97, 128) if kind.endswith("97") else (128, 97)
        if pattern in paired_periods:
            periods += paired_periods[pattern]
            schedule = (0, 0, 0, 1, 0, 0, 0, 1, 0, 2, 2, 3, 2, 3, 2, 3)
        elif pattern in refresh_periods:
            periods += (refresh_periods[pattern],)
            schedule = (0, 0, 0, 1, 0, 0, 0, 1, 0, 2, 0, 2, 0, 2, 0, 2)
        else:
            schedule = period_patterns[pattern]
        batches = [periodic_records(table, seed, p, f"cycle{period}-{variant}")
                   for period in periods]
        return [batches[schedule[index % len(schedule)]][index] for index in range(16)]

    period = int(kind.removeprefix("cycle"))
    if variant != "unrelated":
        cycle = KERNELS["record_batch"](table, seed, p, kind)[0][:period]
        step = 47 if variant == "spread" else 1
        shifts = ((step * index) % period for index in range(16))
        cycles = [cycle[shift:] + cycle[:shift] for shift in shifts]
    else:
        # Draw without replacement across records, then repeat within each record.
        rows = Random(p + seed).sample(list(KERNELS["ordinary_rows"](table)), 16 * period)
        cycles = [rows[start:start + period] for start in range(0, len(rows), period)]
    records = [[cycle[row % period] for row in range(MAX_ROWS)] for cycle in cycles]
    changed_positions = {
        "prefix-first": (0,),
        "prefix-fourth": (3,),
        "sparse-first": (period - 1,),
        "sparse-later": (MAX_ROWS - 1,),
        "two-adjacent": (period - 2, period - 1),
        "two-split": (period - 1, MAX_ROWS - 1),
        "two-prefix-outer": (0, 3),
        "two-prefix-inner": (1, 2),
        "all-prefix-one": (0,),
        "all-prefix-two": (0, 3),
        "all-leading-periods-start": (0, period),
        "all-leading-periods-offset": (0, period + 3),
        "seed-prefix-one": (0,),
        "seed-prefix-two": (0, 3),
        "three-split": (period - 1, 2 * period - 1, MAX_ROWS - 1),
        "dense": range(1, MAX_ROWS, 2),
    }.get(variant)
    if changed_positions:
        cycle_rows = set(cycles[0])
        candidates = [row for row in KERNELS["ordinary_rows"](table) if row not in cycle_rows]
        if variant.startswith("all-"):
            changed_records = records
        else:
            change_seed = variant.startswith("seed-")
            changed_records = [record for index, record in enumerate(records)
                               if (index % 4 == 0) == change_seed]
        replacements = iter(Random(p + seed).sample(
            candidates, len(changed_records) * len(changed_positions),
        ))
        for record in changed_records:
            for pos in changed_positions:
                record[pos] = next(replacements)
    return records


def certify_saved_period(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    for first in (97, 128):
        records = periodic_records(table, 133, p, f"interleaved{first}-all-leading-periods-offset")
        prefix = certificate(identity, records[0]) + certificate(identity, records[1])
        returned = records[2]
        wrong = returned.copy()
        left, right, result = wrong[first + 5]
        wrong[first + 5] = left, right, 2 if result == 1 else 1
        tail = certificate(identity, records[3])
        for rows, expected in ((returned, True), (returned[:2 * first - 1], True), (wrong, False)):
            data = prefix + certificate(identity, rows) + tail
            assert replay(table, data, 4, p, affine, layout=WIDE) == expected
            assert packed(table, data, 4, p) == expected
            for cap in (0, 37, len(prefix) - HEADER.size // 2):
                assert reader(table, data, 4, p, cap) == expected, (first, cap, expected)
    print(f"{p.bit_length()}-bit saved-period, short record and refill checks passed")


def certify_retained_periods(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    third = periodic_records(table, 133, p, "cycle173-all-leading-periods-offset")[6]
    false_hint = third.copy()
    false_hint[20:24] = third[4:8]
    for first in (97, 128):
        records = periodic_records(table, 133, p, f"interleaved{first}-all-leading-periods-offset")
        prefix = b"".join(certificate(identity, rows) for rows in records[:6])
        tail = b"".join(certificate(identity, rows) for rows in records[7:12])
        replaced = prefix + certificate(identity, third) + tail
        changed = prefix + certificate(identity, false_hint) + tail
        short = prefix + certificate(identity, records[6][:first - 1]) + tail
        bad_row = bytearray(replaced)
        row_offset = 7 * (HEADER.size + MAX_ROWS * ROW.size) + HEADER.size + (MAX_ROWS - 1) * ROW.size
        left, right, result = ROW.unpack_from(bad_row, row_offset)
        ROW.pack_into(bad_row, row_offset, left, right, 2 if result == 1 else 1)
        bad_header = bytearray(replaced)
        record_bytes = HEADER.size + MAX_ROWS * ROW.size
        bad_header[8 * record_bytes] ^= 1
        # Shortening the first record leaves part of the fifth header at the refill.
        uneven = certificate(identity, records[0][:-1]) + replaced[record_bytes:]
        bad_first_after_refill = bytearray(replaced)
        row_offset = 5 * record_bytes - ROW.size
        left, right, result = ROW.unpack_from(bad_first_after_refill, row_offset)
        ROW.pack_into(bad_first_after_refill, row_offset, left, right, 2 if result == 1 else 1)
        # The fourth record body starts at the future reserve, so its seed is ineligible for copying.
        late_seed = certificate(identity, records[0]) * 3 + certificate(identity, records[1])
        late_seed += replaced[4 * record_bytes:]
        bad_after_late_seed = late_seed[:4 * record_bytes] + bad_first_after_refill[4 * record_bytes:]
        cases = ((replaced, True), (changed, True), (short, True), (uneven, True),
                 (late_seed, True), (bytes(bad_row), False), (bytes(bad_header), False),
                 (bytes(bad_first_after_refill), False), (bytes(bad_after_late_seed), False),
                 (replaced[:-1], False), (replaced + b"x", False))
        for data, expected in cases:
            assert replay(table, data, 12, p, affine, layout=WIDE) == expected
            assert packed(table, data, 12, p) == expected
            for cap in (0, 37, 12378, 18558, 18576, 18577):
                assert reader(table, data, 12, p, cap) == expected, (first, cap, expected)
    print(f"{p.bit_length()}-bit retained-period eviction, framing and refill checks passed")


def certify_late_retention(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    record_bytes = HEADER.size + MAX_ROWS * ROW.size
    for first, second in ((97, 128), (128, 97)):
        records = periodic_records(table, 133, p, f"fourth{first}-all-leading-periods-offset")
        encoded = [certificate(identity, rows) for rows in records]
        batch = b"".join(encoded)
        cases = [(batch, True), (batch[:-1], False)]
        # Force a partial header at the first refill, and a valid shorter final body.
        cases.append((certificate(identity, records[0][:-1]) + b"".join(encoded[1:]), True))
        cases.append((b"".join(encoded[:-1]) + certificate(identity, records[-1][:-13]), True))
        # Corrupt a proposed seed in the fourth record and a row after the first copy.
        for index in (3 * record_bytes + HEADER.size + (2 * second + 7) * ROW.size,
                      5 * record_bytes - ROW.size):
            invalid = bytearray(batch)
            left, right, result = ROW.unpack_from(invalid, index)
            ROW.pack_into(invalid, index, left, right, 2 if result == 1 else 1)
            cases.append((bytes(invalid), False))
        for data, expected in cases:
            assert replay(table, data, 16, p, affine, layout=WIDE) == expected
            assert packed(table, data, 16, p) == expected
            for cap in (0, 37, 12378, 18558):
                assert reader(table, data, 16, p, cap) == expected, (first, cap, expected)
    print(f"{p.bit_length()}-bit late-retention seed, refill, and partial-tail checks passed")


def certify_retained_refresh(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    record_bytes = HEADER.size + MAX_ROWS * ROW.size
    for first in (97, 128):
        records = periodic_records(table, 133, p, f"refresh{first}-all-leading-periods-offset")
        encoded = [certificate(identity, rows) for rows in records]
        batch = b"".join(encoded)
        candidate = records[9].copy()
        candidate[20:24] = candidate[4:8]
        false_hint = b"".join(encoded[:9] + [certificate(identity, candidate)] + encoded[10:])
        short_seed = b"".join(encoded[:9] + [certificate(identity, records[9][:349])] + encoded[10:])
        cases = [(batch, True), (false_hint, True), (short_seed, True), (batch[:-1], False)]
        # Corrupt a row in the rotated seed and one in a later record using its period.
        for index in (9 * record_bytes + HEADER.size + (173 + 17) * ROW.size,
                      14 * record_bytes - ROW.size):
            invalid = bytearray(batch)
            left, right, result = ROW.unpack_from(invalid, index)
            ROW.pack_into(invalid, index, left, right, 2 if result == 1 else 1)
            cases.append((bytes(invalid), False))
        for data, expected in cases:
            assert replay(table, data, 16, p, affine, layout=WIDE) == expected
            assert packed(table, data, 16, p) == expected
            for cap in (0, 37, 12378, 18558):
                assert reader(table, data, 16, p, cap) == expected, (first, cap, expected)
    print(f"{p.bit_length()}-bit retained refresh, rejected candidate, and short seed checks passed")


def certify_half_record_refresh(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    record_bytes = HEADER.size + MAX_ROWS * ROW.size
    for first in (97, 128):
        for period in (255, 256):
            records = periodic_records(table, 133, p, f"half{period}first{first}-all-leading-periods-offset")
            encoded = [certificate(identity, rows) for rows in records]
            batch = b"".join(encoded)
            cases = [(batch, True), (batch[:-1], False)]
            for count in range(2 * period - 1, min(2 * period + 1, MAX_ROWS)):
                short_seed = certificate(identity, records[9][:count])
                cases.append((b"".join(encoded[:9] + [short_seed] + encoded[10:]), True))
            # Check the aligned seed and the last row of a later record using it.
            for index in (9 * record_bytes + HEADER.size + (period + 17) * ROW.size,
                          14 * record_bytes - ROW.size):
                invalid = bytearray(batch)
                left, right, result = ROW.unpack_from(invalid, index)
                ROW.pack_into(invalid, index, left, right, 2 if result == 1 else 1)
                cases.append((bytes(invalid), False))
            for data, expected in cases:
                assert replay(table, data, 16, p, affine, layout=WIDE) == expected
                assert packed(table, data, 16, p) == expected
                for cap in (0, 37, 12378, 18558):
                    assert reader(table, data, 16, p, cap) == expected, (first, period, cap, expected)
    print(f"{p.bit_length()}-bit aligned refresh, seed boundary, and invalid-row checks passed")


def certify_packed_record_refresh(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    record_bytes = HEADER.size + MAX_ROWS * ROW.size
    for first, second in ((97, 128), (128, 97)):
        for period in (257, 263):
            for pattern in ("start", "offset"):
                variant = f"all-leading-periods-{pattern}"
                records = periodic_records(table, 133, p, f"long{period}first{first}-{variant}")
                encoded = [certificate(identity, rows) for rows in records]
                batch = b"".join(encoded)
                cases = [(batch, True), (batch[:-1], False), (batch + b"x", False)]
                # The second original period can be the most recently matched partner.
                partner = periodic_records(table, 133, p, f"cycle{second}-{variant}")
                moved = [certificate(identity, partner[index]) if index >= 8 and index % 2 == 0
                         else data for index, data in enumerate(encoded)]
                cases.append((b"".join(moved), True))
                # Try another long period on a new refill while the first is most recent.
                other_period = 263 if period == 257 else 257
                other = periodic_records(table, 133, p, f"cycle{other_period}-{variant}")
                same = periodic_records(table, 133, p, f"cycle{period}-{variant}")
                over_capacity = encoded.copy()
                over_capacity[10] = certificate(identity, same[10])
                over_capacity[11] = certificate(identity, other[11])
                cases.append((b"".join(over_capacity), True))
                # The scan needs a matching prefix at both offsets. Test that boundary.
                for count in (period - 1, period + 7, period + 8):
                    short_seed = certificate(identity, records[9][:count])
                    cases.append((b"".join(encoded[:9] + [short_seed] + encoded[10:]), True))
                for row in (0, period - 1, period + 5, period + 17, MAX_ROWS - 1):
                    invalid = bytearray(batch)
                    index = 9 * record_bytes + HEADER.size + row * ROW.size
                    left, right, result = ROW.unpack_from(invalid, index)
                    ROW.pack_into(invalid, index, left, right, 2 if result == 1 else 1)
                    cases.append((bytes(invalid), False))
                for data, expected in cases:
                    assert replay(table, data, 16, p, affine, layout=WIDE) == expected
                    assert packed(table, data, 16, p) == expected
                    for cap in (0, 37, 12378, 18558):
                        assert reader(table, data, 16, p, cap) == expected, (
                            first, period, pattern, cap, expected)
    print(f"{p.bit_length()}-bit packed refresh, capacity, short seed, and framing checks passed")


def certify_repartitioned_periods(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    record_bytes = HEADER.size + MAX_ROWS * ROW.size
    for first in (97, 128):
        for period, alternate in ((257, 263), (263, 257)):
            for pattern in ("start", "offset"):
                variant = f"all-leading-periods-{pattern}"
                records = periodic_records(table, 133, p, f"paired{period}first{first}-{variant}")
                encoded = [certificate(identity, rows) for rows in records]
                batch = b"".join(encoded)
                short_seed = certificate(identity, records[11][:alternate + 8])
                short_tail = certificate(identity, records[-1][:-13])
                false_handoff = records[9].copy()
                false_handoff[20:25] = false_handoff[40:45]
                cases = [(batch, True), (batch + b"x", False),
                         (b"".join(encoded[:9] + [certificate(identity, false_handoff)] + encoded[10:]), True),
                         (b"".join(encoded[:11] + [short_seed] + encoded[12:]), True),
                         (b"".join(encoded[:-1]) + short_tail, True)]
                for end in (15 * record_bytes + HEADER.size - 1,
                            15 * record_bytes + HEADER.size + ROW.size - 1, len(batch) - 1):
                    cases.append((batch[:end], False))
                for record, row in ((9, period + 17), (11, 0), (11, alternate + 17), (14, MAX_ROWS - 1)):
                    invalid = bytearray(batch)
                    offset = record * record_bytes + HEADER.size + row * ROW.size
                    left, right, result = ROW.unpack_from(invalid, offset)
                    ROW.pack_into(invalid, offset, left, right, 2 if result == 1 else 1)
                    cases.append((bytes(invalid), False))
                if period == 257:
                    # A scan can find 262 and 263, but the short second seed and
                    # unread suffix together exceed the proposed input span.
                    wider = periodic_records(table, 133, p, f"cycle262-{variant}")
                    candidate = periodic_records(table, 133, p, f"cycle263-{variant}")
                    tight = encoded.copy()
                    for index in (9, 12, 14):
                        tight[index] = certificate(identity, wider[index])
                    tight[10] = certificate(identity, candidate[10][:alternate + 8])
                    cases.append((b"".join(tight), True))
                    # On the 18,558-byte cap the next refill starts with this short record.
                    tight = encoded.copy()
                    for index in (9, 10, 11, 14):
                        tight[index] = certificate(identity, wider[index])
                    tight[12] = certificate(identity, candidate[12][:alternate + 8])
                    cases.append((b"".join(tight), True))
                for data, expected in cases:
                    assert replay(table, data, 16, p, affine, layout=WIDE) == expected
                    assert packed(table, data, 16, p) == expected
                    for cap in (0, 37, 12378, 18558):
                        assert reader(table, data, 16, p, cap) == expected, (
                            first, period, pattern, cap, expected)
    print(f"{p.bit_length()}-bit repartition, exact fallback, and unread-tail checks passed")


def certify_cold_bootstrap(reader, packed, table, p):
    identity = fingerprint(table, p, WIDE)
    record_bytes = HEADER.size + MAX_ROWS * ROW.size
    for period in (257, 263):
        for pattern in ("start", "offset"):
            records = periodic_records(table, 133, p, f"cold{period}-all-leading-periods-{pattern}")
            encoded = [certificate(identity, rows) for rows in records]
            batch = b"".join(encoded)
            tail = b"".join(encoded[1:])
            false_start = records[0].copy()
            false_start[20:25] = false_start[40:45]
            false_second = records[1].copy()
            false_second[20:25] = false_second[40:45]
            cases = [(batch, True), (certificate(identity, false_start) + tail, True),
                     (encoded[0] + certificate(identity, false_second) + b"".join(encoded[2:]), True)]
            for rows in (1, period - 1, period + 7, period + 8):
                cases.append((certificate(identity, records[0][:rows]) + tail, True))
            for record, row in ((0, 17), (0, period + 17), (1, period + 17),
                                (3, 17), (14, MAX_ROWS - 1)):
                invalid = bytearray(batch)
                offset = record * record_bytes + HEADER.size + row * ROW.size
                left, right, result = ROW.unpack_from(invalid, offset)
                ROW.pack_into(invalid, offset, left, right, 2 if result == 1 else 1)
                cases.append((bytes(invalid), False))
            for record in (0, 15):
                for end in (HEADER.size - 1, HEADER.size + ROW.size - 1):
                    cases.append((batch[:record * record_bytes + end], False))
            # At the larger cap these fragments are staged when the second long slot is proved.
            cases.append((batch[:6 * record_bytes + HEADER.size - 1], False))
            shortened = certificate(identity, records[5][:-1])
            partial_body = encoded[6][:HEADER.size + ROW.size - 1]
            cases.append((b"".join(encoded[:5]) + shortened + partial_body, False))
            # The uncapped handoff compacts these fragments after a short first record.
            prefix = certificate(identity, records[0][:-12]) + b"".join(encoded[1:4])
            for end in (HEADER.size - 1, HEADER.size + ROW.size - 1):
                cases.append((prefix + encoded[4][:end], False))
            cases.append((batch[:-1], False))
            for data, expected in cases:
                assert replay(table, data, 16, p, affine, layout=WIDE) == expected
                assert packed(table, data, 16, p) == expected
                for cap in (0, 37, 12378, 18558):
                    assert reader(table, data, 16, p, cap) == expected, (period, pattern, cap, expected)
    print(f"{p.bit_length()}-bit cold bootstrap, rejected first proof, and framing checks passed")


def certify_same_period_templates(reader, packed, table, p, family="same"):
    identity = fingerprint(table, p, WIDE)
    record_bytes = HEADER.size + MAX_ROWS * ROW.size
    ambiguous_blocks = {"anchor": (1, 72), "repeat": (2, 48), "pair": (6, 40),
                        "six": (7, 36), "neighbor": (8, 32), "eight": (9, 28), "twelve": (13, 19)}
    for period in (257, 263):
        for pattern in ("start", "offset"):
            records = periodic_records(table, 133, p, f"{family}{period}-all-leading-periods-{pattern}")
            encoded = [certificate(identity, record) for record in records]
            batch = b"".join(encoded)
            cases = [(batch, True), (batch[:-1], False)]
            for rows in (period - 1, period + 8):
                cases.append((certificate(identity, records[0][:rows]) + b"".join(encoded[1:]), True))
            if period == 263:
                # The short second template can leave too much staged input at the larger cap.
                short_second = certificate(identity, records[3][:period + 8])
                cases.append((b"".join(encoded[:3] + [short_second] + encoded[4:]), True))
            false_hint = records[3].copy()
            if family == "repeat":
                # Leave the repeated rows alone and change five distinct neighbors.
                false_hint[21:30:2] = records[0][21:30:2]
            elif family == "pair":
                for row in (10, 11, 16, 17, 22):
                    false_hint[row] = records[0][row]
            elif family == "six":
                for row in (20, 27, 34, 41, 48):
                    false_hint[row] = records[0][row]
            elif family == "neighbor":
                for row in (23, 31, 39, 47, 55):
                    false_hint[row] = records[0][row]
            elif family in ("eight", "twelve"):
                distinct = [row for row in records[0][:period] if row not in records[3][:period]]
                false_hint[20:25] = distinct[:5]
            else:
                false_hint[20:25] = false_hint[40:45]
            cases.append((b"".join(encoded[:3]) + certificate(identity, false_hint) + b"".join(encoded[4:]),
                          True))
            seed = records[0][:period]
            phase = {"same": 17, "anchor": 47, "repeat": 86,
                     "pair": 222, "six": 245, "neighbor": 248, "eight": 243, "twelve": 234}[family]
            rotated = seed[phase:] + seed[:phase]
            duplicate = (rotated * 2)[:MAX_ROWS]
            if family == "pair":
                duplicate[period + 16:period + 21] = [records[3][i] for i in (4, 5, 10, 11, 16)]
            elif family in ("six", "neighbor", "eight", "twelve"):
                distinct = [row for row in records[3][:period] if row not in seed]
                duplicate[period + 16:period + 21] = distinct[:5]
            else:
                alternate = 17 if family == "repeat" else 16
                duplicate[period + 16:period + 21] = records[3][alternate:alternate + 5]
            duplicate_prefix = encoded[0] * 3 + certificate(identity, duplicate)
            cases.append((duplicate_prefix + b"".join(encoded[4:]), True))
            if family in ambiguous_blocks:
                # A true phase can follow dozens of equivalent anchor matches.
                width, repeats = ambiguous_blocks[family]
                repeated = seed[:width] * repeats + seed[width * repeats:]
                rotated = repeated[phase:] + repeated[:phase]
                first = certificate(identity, (repeated * 2)[:MAX_ROWS])
                recurrence = (rotated * 2)[:MAX_ROWS]
                tail = b"".join(encoded[4:])
                cases.append((first * 3 + certificate(identity, recurrence) + tail, True))
                left, right, result = recurrence[-1]
                recurrence[-1] = left, right, 2 if result == 1 else 1
                cases.append((first * 3 + certificate(identity, recurrence) + tail, False))
            for index in (3, 7):
                for row in (17, period + 17):
                    invalid = bytearray(batch)
                    offset = index * record_bytes + HEADER.size + row * ROW.size
                    left, right, result = ROW.unpack_from(invalid, offset)
                    ROW.pack_into(invalid, offset, left, right, 2 if result == 1 else 1)
                    cases.append((bytes(invalid), False))
            for offset in (HEADER.size - 1, HEADER.size + ROW.size - 1):
                cases.append((batch[:15 * record_bytes + offset], False))
            for data, expected in cases:
                assert replay(table, data, 16, p, affine, layout=WIDE) == expected
                assert packed(table, data, 16, p) == expected
                for cap in (0, 37, 12378, 18558):
                    assert reader(table, data, 16, p, cap) == expected, (period, pattern, cap, expected)
    print(f"{p.bit_length()}-bit {family} template reuse, distinct proofs, and exact fallback checks passed")


def certify_overlapping_period_hints(reader, packed, table, p, family="alias"):
    identity = fingerprint(table, p, WIDE)
    record_bytes = HEADER.size + MAX_ROWS * ROW.size

    def matches(record, period, row, width=4):
        return record[row:row + width] == record[period + row:period + row + width]

    def overlap_changes(record, period):
        return sum(left != right for left, right in zip(record, record[period:]))

    for first in (257, 263):
        for pattern in ("start", "offset"):
            records = periodic_records(table, 133, p, f"{family}{first}-all-leading-periods-{pattern}")
            encoded = [certificate(identity, record) for record in records]
            batch = b"".join(encoded)
            assert all(matches(record, period, row) for record in records
                       for period in (257, 263) for row in (4, 12))
            overlap = MAX_ROWS - 263
            late_windows = (overlap // 2, overlap - 4)
            witness = overlap * 3 // 4
            rescue = overlap * 7 // 8
            late_matches = 1 if family == "alias" else 2
            witness_matches = 0 if family == "masked" else 1
            moving_witness = family.startswith("scan")
            misleading_scan = family.startswith("vote")
            extended_scan = family.startswith("wide")
            empty_extension = family.startswith("none")
            empty_continuation = family.startswith("drop")
            rival_continuation = family.startswith("only")
            lost_extension = family.startswith(("lose", "zero"))
            rival_sweep = family.startswith("sweep")
            shared_match = family.startswith("share")
            shared_miss = family.startswith("miss")
            shared_window = shared_match or shared_miss
            scan_pattern = family.rstrip("0123456789")
            single_rival_vote = scan_pattern in ("agree", "absent", "clean", "other")
            split_vote = scan_pattern in ("splitmatch", "splitmiss")
            neutral_scan = scan_pattern.startswith("neutral")
            earlier_wins = scan_pattern.startswith("positive")
            unresolved_witnesses = family.startswith("witness")
            misleading_sole_later = family.startswith("laterrival")
            fitting_sole_later = family.startswith("fittinglater")
            agreeing_rival = family.startswith("agreedrival")
            unresolved_rescue = family.startswith("rescue")
            misleading_intervening_later = family.startswith(("laterdecision", "laterextra"))
            misleading_intervening = misleading_intervening_later or family.startswith(("decision", "extra"))
            short_vote_filter = rival_sweep or shared_window or single_rival_vote or split_vote or neutral_scan or earlier_wins
            dual_rival_extension = family.startswith(("dual", "zero")) or short_vote_filter
            rival_extension = lost_extension or dual_rival_extension
            full_overlap = family.startswith("full") or rival_continuation
            tied_scan = family.startswith("span") or full_overlap or empty_continuation
            check_overlap = (full_overlap or empty_extension or empty_continuation or rival_extension
                             or unresolved_rescue or misleading_intervening or unresolved_witnesses
                             or misleading_sole_later or fitting_sole_later or agreeing_rival)
            extending_scan = extended_scan or tied_scan or empty_extension or rival_extension
            scan_fixture = moving_witness or misleading_scan or extending_scan
            unresolved_third = scan_fixture or family in ("both", "neither")
            conflicts = unresolved_third or family in ("conflict", "reverse")
            compare_rescue = conflicts or family == "masked"
            deciding = overlap * 13 // 16
            extra = overlap * 11 // 16
            if unresolved_witnesses or misleading_sole_later:
                witness_matches = 2 if family.startswith(("witnessmatch", "laterrivalmatch")) else 0
            if fitting_sole_later or agreeing_rival:
                witness_matches = 1 if agreeing_rival else 2
                deciding_window_matches = family.startswith(("fittinglatermatch", "agreedrivalmatch"))
                extra_window_matches = family.endswith("match")
            if unresolved_witnesses:
                rescue_witness_matches = family.endswith("match")
            exclusive_row, shared_row = (extra, deciding) if family.startswith(("extra", "laterextra")) else (deciding, extra)
            shared_intervening_match = family.endswith("match")
            last_window = deciding if family == "reverse" else rescue
            if scan_fixture and not (neutral_scan or earlier_wins):
                last_window = int(family[len(scan_pattern):])
            elif unresolved_third and not (neutral_scan or earlier_wins):
                last_window = extra
            assert all(sum(all(matches(record, period, row) for row in late_windows)
                           for period in (257, 263)) == late_matches for record in records)
            assert all(sum(matches(record, period, witness) for period in (257, 263)) == witness_matches
                       for record in records)
            if compare_rescue:
                assert all(sum(matches(record, period, rescue) for period in (257, 263)) == 1
                           for record in records)
            if unresolved_witnesses:
                schedule = (first, first, first, 520 - first) * 2 + (first, 520 - first) * 4
                for record, period in zip(records, schedule):
                    assert overlap_changes(record, period) == 4
                    assert overlap_changes(record, 520 - period) > 4
                    for candidate in (257, 263):
                        assert matches(record, candidate, rescue) == rescue_witness_matches
                        assert all(matches(record, candidate, row) for row in (deciding, extra))
            if misleading_sole_later:
                schedule = (first, first, first, 520 - first) * 2 + (first, 520 - first) * 4
                for record, period in zip(records, schedule):
                    rival = 520 - period
                    assert overlap_changes(record, period) == 4
                    assert overlap_changes(record, rival) > 4
                    assert matches(record, rival, rescue) and not matches(record, period, rescue)
                    for candidate in (period, rival):
                        assert matches(record, candidate, deciding) == shared_intervening_match
                        assert matches(record, candidate, extra)
            if fitting_sole_later or agreeing_rival:
                schedule = (first, first, first, 520 - first) * 2 + (first, 520 - first) * 4
                for record, period in zip(records, schedule):
                    rival = 520 - period
                    assert overlap_changes(record, period) == 4
                    assert overlap_changes(record, rival) > 4
                    for candidate in (period, rival):
                        assert matches(record, candidate, witness) == (fitting_sole_later or candidate == rival)
                        assert matches(record, candidate, rescue) == (agreeing_rival == (candidate == rival))
                        assert matches(record, candidate, deciding) == deciding_window_matches
                        assert matches(record, candidate, extra) == extra_window_matches
            if unresolved_rescue:
                rescue_matches = family.startswith("rescuematch")
                deciding_matches = family.endswith("match")
                for record in records:
                    for period in (257, 263):
                        assert matches(record, period, rescue) == rescue_matches
                        assert matches(record, period, deciding) == deciding_matches
                        assert matches(record, period, extra)
                        differences = overlap_changes(record, period)
                        assert differences > 4 if matches(record, period, witness) else differences == 4
            if misleading_intervening:
                for record in records:
                    for period in (257, 263):
                        earlier = matches(record, period, witness)
                        assert matches(record, period, rescue) != earlier
                        assert matches(record, period, exclusive_row) == (earlier != misleading_intervening_later)
                        assert matches(record, period, shared_row) == shared_intervening_match
                        if earlier == misleading_intervening_later:
                            assert overlap_changes(record, period) == 4
                        else:
                            assert overlap_changes(record, period) > 4
            if conflicts:
                assert all(matches(record, period, witness) != matches(record, period, rescue)
                           for record in records for period in (257, 263))
            if (family == "reverse" or unresolved_third) and not (misleading_scan or short_vote_filter):
                assert all(matches(record, period, last_window) == matches(record, period, witness)
                           for record in records for period in (257, 263))
            if unresolved_third:
                assert all(matches(record, period, deciding) == (family != "neither")
                           for record in records for period in (257, 263))
            scan_windows = tuple(overlap // 2 + offset for offset in (12, 24, 36))
            if moving_witness:
                assert all(matches(record, period, row) for record in records
                           for period in (257, 263) for row in (extra, *scan_windows) if row != last_window)
            if misleading_scan:
                for record in records:
                    for period in (257, 263):
                        assert matches(record, period, extra)
                        expected = {last_window}
                        if matches(record, period, witness):
                            expected = set(scan_windows) - expected
                        assert {row for row in scan_windows if matches(record, period, row)} == expected
            if extending_scan:
                decoys = set(scan_windows) - {last_window}
                extended_decoy = max(decoys)
                early_votes = set() if rival_sweep or shared_miss else {last_window}
                rival_votes = set(scan_windows) if rival_sweep or shared_match else decoys
                if single_rival_vote:
                    other_window = min(decoys)
                    early_votes = {
                        "agree": {last_window, other_window},
                        "absent": set(),
                        "clean": {last_window},
                        "other": {other_window},
                    }[scan_pattern]
                    rival_votes = early_votes | {extended_decoy}
                if split_vote:
                    neutral = {min(decoys)} if scan_pattern == "splitmatch" else set()
                    early_votes = neutral | {last_window}
                    rival_votes = neutral | {extended_decoy}
                if neutral_scan:
                    choices = family.removeprefix("neutral").replace("match", "+").replace("miss", "-")
                    early_votes = rival_votes = {row for row, choice in zip(scan_windows, choices)
                                                 if choice == "+"}
                if earlier_wins:
                    votes = (family.removeprefix("positive").replace("early", "E").replace("late", "L")
                             .replace("match", "M").replace("miss", "N"))
                    early_votes = {row for row, vote in zip(scan_windows, votes) if vote in ("E", "M")}
                    rival_votes = {row for row, vote in zip(scan_windows, votes) if vote in ("L", "M")}
                true_votes, other_votes = (rival_votes, early_votes) if earlier_wins else (early_votes, rival_votes)
                early_extensions = set() if (empty_extension or lost_extension) else early_votes
                rival_extensions = set()
                if dual_rival_extension:
                    rival_extensions = decoys
                elif tied_scan or lost_extension:
                    rival_extensions = {extended_decoy}
                for record in records:
                    for period in (257, 263):
                        assert matches(record, period, extra)
                        early = matches(record, period, witness)
                        if not (shared_window or single_rival_vote or split_vote or neutral_scan or earlier_wins):
                            expected = early_extensions if early else rival_extensions
                            assert {row for row in scan_windows if matches(record, period, row, 8)} == expected
                        expected = early_votes if early else rival_votes
                        assert {row for row in scan_windows if matches(record, period, row)} == expected
                        if tied_scan:
                            expected = set()
                            if early and not (empty_continuation or rival_continuation):
                                expected = {last_window}
                            elif not early and full_overlap:
                                expected = {extended_decoy}
                            assert {row for row in scan_windows if matches(record, period, row, 10)} == expected
                        if check_overlap:
                            changes = overlap_changes(record, period)
                            assert changes == 4 if early != earlier_wins else changes > 4

            # Tie the last comparison reached by each fixture family.
            unresolved = records[0].copy()
            for row in (last_window,) if compare_rescue else (*late_windows, witness):
                for period in (257, 263):
                    unresolved[period + row:period + row + 4] = unresolved[row:row + 4]
                    assert matches(unresolved, period, row)
            false_hint = records[0].copy()
            false_hint[first + 40:first + 45] = records[3][112:117]

            # Both long strides match the early plateau of this exact short cycle.
            short_seed = records[3][112:240]
            short_seed[4:23] = [short_seed[4]] * 19
            shorter = short_seed * 4
            assert all(matches(shorter, period, row) for period in (257, 263) for row in (4, 12))
            short_record = certificate(identity, records[0][:first + 8])

            late_invalid = false_hint.copy()
            left, right, result = late_invalid[-1]
            late_invalid[-1] = left, right, 1 if result != 1 else 2
            cases = [(batch, True), (batch[:-1], False),
                     (batch[:15 * record_bytes + HEADER.size - 1], False),
                     (short_record + b"".join(encoded[1:]), True)]
            if unresolved_witnesses and rescue_witness_matches:
                exclusive_rescue = records[0].copy()
                offset = 2 if pattern == "start" else 3
                spare = (84 if witness_matches else 94) + offset
                exclusive_rescue[first + spare] = exclusive_rescue[spare]
                exclusive_rescue[520 - first + rescue + offset] = records[3][112]
                assert overlap_changes(exclusive_rescue, first) == 4
                assert overlap_changes(exclusive_rescue, 520 - first) > 4
                assert sum(matches(exclusive_rescue, period, witness) for period in (257, 263)) == witness_matches
                assert matches(exclusive_rescue, first, rescue) and not matches(exclusive_rescue, 520 - first, rescue)
                cases.append((certificate(identity, exclusive_rescue) + b"".join(encoded[1:]), True))
            if misleading_sole_later:
                fitting_later = records[0].copy()
                offset = 2 if pattern == "start" else 3
                row = rescue + offset
                fitting_later[first + row] = fitting_later[row]
                fitting_later[520 - first + row] = records[3][112]
                assert overlap_changes(fitting_later, first) == 4
                assert overlap_changes(fitting_later, 520 - first) > 4
                assert matches(fitting_later, first, rescue) and not matches(fitting_later, 520 - first, rescue)
                cases.append((certificate(identity, fitting_later) + b"".join(encoded[1:]), True))
            if unresolved_rescue and rescue_matches:
                earlier_only = records[0].copy()
                offset = 2 if pattern == "start" else 3
                earlier_only[first + 76 + offset] = earlier_only[76 + offset]
                earlier_only[first + rescue + offset] = records[3][112]
                assert overlap_changes(earlier_only, first) == 4
                assert not matches(earlier_only, first, rescue)
                assert matches(earlier_only, 520 - first, rescue)
                cases.append((certificate(identity, earlier_only) + b"".join(encoded[1:]), True))
            if scan_pattern in ("absent", "neutralmissmissmiss"):
                differences = [row for row, result in enumerate(records[1])
                               if result != records[0][row % first]]
                assert len(differences) == (7 if neutral_scan else 6)
                invalid_replay = records[1].copy()
                last_change = differences[-1]
                left, right, result = invalid_replay[last_change]
                invalid_replay[last_change] = left, right, 1 if result != 1 else 2
                cases.append((encoded[0] + certificate(identity, invalid_replay)
                              + b"".join(encoded[2:]), False))
            if conflicts:
                no_match = records[0].copy()
                for row in scan_windows if scan_fixture else (last_window,):
                    for period in (257, 263):
                        offset = period + row
                        no_match[offset:offset + 4] = records[3][112:116]
                        assert not matches(no_match, period, row)
                cases.append((certificate(identity, no_match) + b"".join(encoded[1:]), True))
            if unresolved_third and not (misleading_scan or extending_scan):
                misleading = records[0].copy()
                true_offset = first + last_window
                rival_offset = 520 - first + last_window
                misleading[true_offset:true_offset + 4] = records[3][112:116]
                misleading[rival_offset:rival_offset + 4] = misleading[last_window:last_window + 4]
                assert not matches(misleading, first, last_window)
                assert matches(misleading, 520 - first, last_window)
                cases.append((certificate(identity, misleading) + b"".join(encoded[1:]), True))
            if moving_witness:
                competing = records[0].copy()
                row = scan_windows[(scan_windows.index(last_window) + 1) % len(scan_windows)]
                offset = first + row
                competing[offset:offset + 4] = records[3][112:116]
                assert not matches(competing, first, row)
                assert matches(competing, 520 - first, row)
                cases.append((certificate(identity, competing) + b"".join(encoded[1:]), True))
            if misleading_scan:
                row = next(row for row in scan_windows if row != last_window)
                rival = 520 - first
                tied_votes = records[0].copy()
                tied_votes[rival + row:rival + row + 4] = tied_votes[row:row + 4]
                assert all(matches(tied_votes, period, row) for period in (first, rival))
                wrong_majority = tied_votes.copy()
                wrong_majority[first + row:first + row + 4] = records[3][112:116]
                assert not matches(wrong_majority, first, row)
                assert matches(wrong_majority, rival, row)
                for record in (tied_votes, wrong_majority):
                    cases.append((certificate(identity, record) + b"".join(encoded[1:]), True))
            if extended_scan:
                rival = 520 - first
                decoy = scan_windows[-1] if last_window != scan_windows[-1] else scan_windows[0]
                absent_extension = records[0].copy()
                start = first + last_window + 4
                absent_extension[start] = records[3][112]
                assert matches(absent_extension, first, last_window)
                assert not matches(absent_extension, first, last_window, 8)
                tied_extension = records[0].copy()
                start = rival + decoy + 4
                tied_extension[start:start + 4] = tied_extension[decoy + 4:decoy + 8]
                assert matches(tied_extension, first, last_window, 8)
                assert matches(tied_extension, rival, decoy, 8)
                misleading_extension = absent_extension.copy()
                misleading_extension[start:start + 4] = tied_extension[start:start + 4]
                assert matches(misleading_extension, rival, decoy, 8)
                for record, extends_first, extends_rival in (
                    (absent_extension, False, False), (tied_extension, True, True),
                    (misleading_extension, False, True)
                ):
                    if not all(matches(record, period, extra) for period in (first, rival)):
                        # A shifted suffix can touch the earlier tied comparison.
                        record[extra:extra + 4] = record[first + extra:first + extra + 4]
                        record[rival + extra:rival + extra + 4] = record[extra:extra + 4]
                    assert all(matches(record, period, extra) for period in (first, rival))
                    assert matches(record, first, last_window, 8) == extends_first
                    assert matches(record, rival, decoy, 8) == extends_rival
                    cases.append((certificate(identity, record) + b"".join(encoded[1:]), True))
            if family.startswith("span"):
                rival = 520 - first
                for true_survives, rival_survives in ((False, False), (True, True), (False, True)):
                    record = records[0].copy()
                    if rival_survives:
                        start = extended_decoy + 8
                        record[rival + start:rival + start + 2] = record[start:start + 2]
                        # The shifted suffix can reach the true period's short copy.
                        record[last_window:last_window + 10] = record[first + last_window:first + last_window + 10]
                    if not true_survives:
                        record[last_window + 8] = records[3][112]
                    low, high = sorted((first, rival))
                    record[extra:extra + 4] = record[low + extra:low + extra + 4]
                    record[high + extra:high + extra + 4] = record[extra:extra + 4]
                    assert all(matches(record, period, extra) for period in (first, rival))
                    assert {row for row in scan_windows if matches(record, first, row, 8)} == {last_window}
                    assert {row for row in scan_windows if matches(record, rival, row, 8)} == {extended_decoy}
                    assert matches(record, first, last_window, 10) == true_survives
                    assert matches(record, rival, extended_decoy, 10) == rival_survives
                    cases.append((certificate(identity, record) + b"".join(encoded[1:]), True))
            if check_overlap:
                rival = 520 - first
                short_decoy = min(row for row in scan_windows if row != last_window)
                # With both long strides, the equality edges form paths. Give each
                # component a distinct valid row so omissions are exact mismatches.
                parents = list(range(MAX_ROWS))

                def root(row):
                    while parents[row] != row:
                        row = parents[row]
                    return row

                if unresolved_rescue:
                    shared_misses = {row for row, matched in ((rescue, rescue_matches), (deciding, deciding_matches))
                                     if not matched}
                    spare_rows = (0, 40, 80, 100)
                    first_missing = shared_misses | {witness, *spare_rows[:3 - len(shared_misses)]}
                    rival_missing = shared_misses | set(spare_rows[:4 - len(shared_misses)])
                elif unresolved_witnesses:
                    shared_misses = {row for row, matched in ((witness, witness_matches), (rescue, rescue_witness_matches))
                                     if not matched}
                    spare_rows = (0, 40, 80, 100)
                    first_missing = rival_missing = shared_misses | set(spare_rows[:4 - len(shared_misses)])
                elif misleading_sole_later:
                    shared_misses = {row for row, matched in ((witness, witness_matches), (deciding, shared_intervening_match))
                                     if not matched}
                    spare_rows = (0, 40, 80, 100)
                    first_missing = shared_misses | {rescue, *spare_rows[:3 - len(shared_misses)]}
                    rival_missing = shared_misses | set(spare_rows[:4 - len(shared_misses)])
                elif fitting_sole_later or agreeing_rival:
                    shared_misses = {row for row, matched in ((deciding, deciding_window_matches), (extra, extra_window_matches))
                                     if not matched}
                    spare_rows = (0, 40, 80, 100)
                    if agreeing_rival:
                        first_missing = shared_misses | {witness, rescue, *spare_rows[:2 - len(shared_misses)]}
                        rival_missing = shared_misses | set(spare_rows[:4 - len(shared_misses)])
                    else:
                        first_missing = shared_misses | set(spare_rows[:4 - len(shared_misses)])
                        rival_missing = shared_misses | {rescue, *spare_rows[:3 - len(shared_misses)]}
                elif misleading_intervening:
                    shared_misses = set() if shared_intervening_match else {shared_row}
                    spare_rows = (0, 40, 80)
                    first_witness, rival_witness = (rescue, witness) if misleading_intervening_later else (witness, rescue)
                    first_missing = shared_misses | {first_witness, exclusive_row, *spare_rows[:2 - len(shared_misses)]}
                    rival_missing = shared_misses | {rival_witness, *spare_rows[:3 - len(shared_misses)]}
                else:
                    first_extra = last_window + 4 if (empty_extension or lost_extension) else 0
                    rival_extra = extended_decoy + 4 if empty_extension else 0
                    if empty_continuation or rival_continuation:
                        first_extra = last_window + 8
                    if empty_continuation:
                        rival_extra = extended_decoy + 8
                    rival_short_change = 40 if dual_rival_extension else short_decoy + 4
                    first_missing = {first_extra, short_decoy, extended_decoy, rescue}
                    rival_missing = {rival_extra, last_window, rival_short_change, witness}
                    if rival_sweep:
                        first_missing = {*scan_windows, rescue}
                        rival_missing = {0, 40, 80, witness}
                    elif shared_match:
                        first_missing = {last_window + 4, short_decoy, extended_decoy, rescue}
                        rival_missing = {0, 40, 80, witness}
                    elif shared_miss:
                        first_missing = {*scan_windows, rescue}
                        rival_missing = {0, 40, last_window, witness}
                    elif single_rival_vote or split_vote or neutral_scan or earlier_wins:
                        first_missing = {row + 4 if row in true_votes else row for row in scan_windows}
                        first_missing.add(witness if earlier_wins else rescue)
                        rival_missing = set(scan_windows) - other_votes
                        spare_rows = (0, 40, 80)[:3 - len(rival_missing)]
                        rival_missing.update((rescue if earlier_wins else witness, *spare_rows))
                for period, missing in ((first, first_missing), (rival, rival_missing)):
                    for row in range(MAX_ROWS - period):
                        if row not in missing:
                            parents[root(row + period)] = root(row)
                roots = [root(row) for row in range(MAX_ROWS)]
                values = dict(zip(dict.fromkeys(roots), dict.fromkeys(records[3])))
                compatible = [values[group] for group in roots]
                assert all(overlap_changes(compatible, period) == 4 for period in (first, rival))

                incompatible = records[0].copy()
                incompatible[first + 40] = records[3][112]
                assert overlap_changes(incompatible, first) == 5
                assert overlap_changes(incompatible, rival) > 4
                invalid = records[0].copy()
                changed_witness = witness if earlier_wins or unresolved_rescue or misleading_intervening else rescue
                changed_row = first + (last_window + 4 if empty_extension else changed_witness + (2 if pattern == "offset" else 0))
                if unresolved_witnesses or misleading_sole_later or fitting_sole_later:
                    changed_row = first + (62 if pattern == "start" else 66)
                if misleading_intervening_later:
                    changed_row = first + exclusive_row + (2 if pattern == "start" else 3)
                if agreeing_rival:
                    changed_row = first + rescue + (2 if pattern == "start" else 3)
                left, right, result = invalid[changed_row]
                invalid[changed_row] = left, right, 1 if result != 1 else 2
                assert overlap_changes(invalid, first) == 4
                overlap_cases = [(compatible, True), (incompatible, True), (invalid, False)]
                preserve_overlap = (short_vote_filter or unresolved_rescue or misleading_intervening
                                    or unresolved_witnesses or misleading_sole_later or fitting_sole_later or agreeing_rival)
                if empty_continuation or rival_continuation or rival_extension or preserve_overlap:
                    invalid_seed = records[0].copy()
                    seed_row = 30 if preserve_overlap else first_extra
                    left, right, result = invalid_seed[seed_row]
                    invalid_seed[seed_row] = left, right, 1 if result != 1 else 2
                    if preserve_overlap:
                        # Corrupt both copies to preserve the true overlap count.
                        invalid_seed[first + seed_row] = invalid_seed[seed_row]
                    assert overlap_changes(invalid_seed, first) == 4
                    overlap_cases.append((invalid_seed, False))
                for record, valid in overlap_cases:
                    if unresolved_rescue:
                        assert not matches(record, first, witness) and matches(record, rival, witness)
                        for period in (first, rival):
                            assert matches(record, period, rescue) == rescue_matches
                            assert matches(record, period, deciding) == deciding_matches
                    elif unresolved_witnesses:
                        for period in (first, rival):
                            assert matches(record, period, witness) == bool(witness_matches)
                            assert matches(record, period, rescue) == rescue_witness_matches
                            assert all(matches(record, period, row) for row in (deciding, extra))
                    elif misleading_sole_later:
                        assert matches(record, rival, rescue) and not matches(record, first, rescue)
                        for period in (first, rival):
                            assert matches(record, period, witness) == bool(witness_matches)
                            assert matches(record, period, deciding) == shared_intervening_match
                            assert matches(record, period, extra)
                    elif fitting_sole_later or agreeing_rival:
                        for period in (first, rival):
                            assert matches(record, period, witness) == (fitting_sole_later or period == rival)
                            assert matches(record, period, rescue) == (agreeing_rival == (period == rival))
                            assert matches(record, period, deciding) == deciding_window_matches
                            assert matches(record, period, extra) == extra_window_matches
                    elif misleading_intervening:
                        for period in (first, rival):
                            earlier = (period == first) == misleading_intervening_later
                            assert matches(record, period, witness) == earlier
                            assert matches(record, period, rescue) != earlier
                            assert matches(record, period, exclusive_row) == (earlier != misleading_intervening_later)
                            assert matches(record, period, shared_row) == shared_intervening_match
                    elif short_vote_filter:
                        for period, expected in ((first, true_votes), (rival, other_votes)):
                            assert {row for row in scan_windows if matches(record, period, row)} == expected
                    elif rival_extension:
                        for period, expected in ((first, early_extensions), (rival, rival_extensions)):
                            assert {row for row in scan_windows if matches(record, period, row, 8)} == expected
                    elif empty_extension:
                        for period in (first, rival):
                            expected = {last_window} if period == first else set(scan_windows) - {last_window}
                            assert {row for row in scan_windows if matches(record, period, row)} == expected
                            assert not any(matches(record, period, row, 8) for row in scan_windows)
                    elif empty_continuation or rival_continuation:
                        for period, eight_row_vote in ((first, last_window), (rival, extended_decoy)):
                            assert {row for row in scan_windows if matches(record, period, row, 8)} == {eight_row_vote}
                            ten_row_votes = {extended_decoy} if rival_continuation and period == rival else set()
                            assert {row for row in scan_windows if matches(record, period, row, 10)} == ten_row_votes
                    else:
                        assert matches(record, first, last_window, 10)
                        assert matches(record, rival, extended_decoy, 10)
                    changed = certificate(identity, record)
                    cases.append((changed + b"".join(encoded[1:]), valid))
                    cases.append((encoded[0] + changed + b"".join(encoded[2:]), valid))
            for record, expected in ((unresolved, True), (false_hint, True), (late_invalid, False)):
                changed = certificate(identity, record)
                cases.append((changed + b"".join(encoded[1:]), expected))
                cases.append((encoded[0] + changed + b"".join(encoded[2:]), expected))
            short_batch = certificate(identity, shorter)
            for warm in (3, 7):
                cases.append((b"".join(encoded[:warm]) + short_batch + b"".join(encoded[warm + 1:]), True))

            for data, expected in cases:
                assert replay(table, data, 16, p, affine, layout=WIDE) == expected
                assert packed(table, data, 16, p) == expected
                for cap in (0, 37, 12378, 18558):
                    assert reader(table, data, 16, p, cap) == expected, (first, pattern, cap, expected)
    print(f"{p.bit_length()}-bit {family} period hints, shorter recurrences, and exact fallback passed")


def certify_short_overlap_hints(reader, packed, table, p, family):
    identity = fingerprint(table, p, WIDE)
    sizes = {"shortoverlap": (307, 311, 315, 319, 320),
             "shortdeciding": (320, 321, 322, 323, 324),
             "shortscan": (471, 472, 473, 474, 475, 476),
             "shortscanextend": (474, 480, 486, 490, 496, 498),
             "shortscancontinue": (496, 498, 502, 503, 506, 508),
             "ambiguouslater": (399, 411, 423, 435),
             "longbehindshort": (399, 411, 423, 435),
             "shortseedmismatch": (399, 401, 423, 435)}[family]
    first_choices, variants = {
        "longbehindshort": ((257, 263), ("97", "128")),
        "shortseedmismatch": ((0, 1), ("start", "offset")),
    }.get(family, ((257, 263), ("all-leading-periods-start", "all-leading-periods-offset")))
    for size, first, variant in product(sizes, first_choices, variants):
        records = periodic_records(table, 133, p, f"{family}{size}{first}-{variant}")
        encoded = [certificate(identity, record) for record in records]
        stream = b"".join(encoded)
        cases = [(stream, True), (stream[:-1], False)]
        seed_mismatch = family == "shortseedmismatch"
        first_period = 257 if seed_mismatch else first
        cases.append((certificate(identity, records[0][:first_period + 8]) + b"".join(encoded[1:]), True))
        if seed_mismatch:
            reference_row = 224 if variant == "start" else 232
            controls = [record.copy() for record in records]
            for control in controls:
                control[reference_row] = control[reference_row - 128]
            cases.append((b"".join(certificate(identity, record) for record in controls), True))
            rejected = records[0].copy()
            replacements = (row for row in KERNELS["ordinary_rows"](table) if row not in rejected)
            # Keep the leading hint and exceed every long overlap budget with valid rows.
            for row in (20, 23, 26, 29, 33):
                rejected[row] = next(replacements)
            cases.append((certificate(identity, rejected) * 4 + b"".join(encoded[4:]), True))
        for index in (0, 3):
            period = first_period if seed_mismatch or index == 0 else 520 - first
            record = records[index]
            overlap = size - 263
            witness = overlap * 3 // 4 if family in ("shortoverlap", "ambiguouslater") else overlap * 7 // 8
            changed_range = (range(size - period) if family in ("longbehindshort", "shortseedmismatch")
                             else range(witness, witness + 4))
            changed = next(period + row for row in changed_range
                           if record[row] != record[period + row])
            for row, mirror in ((30, True), (changed, False)):
                invalid = record.copy()
                left, right, result = invalid[row]
                invalid[row] = left, right, 1 if result != 1 else 2
                if mirror:
                    invalid[period + row] = invalid[row]
                corrupted = certificate(identity, invalid)
                cases.append((b"".join((*encoded[:index], corrupted, *encoded[index + 1:])), False))
        for data, expected in cases:
            assert replay(table, data, 16, p, affine, layout=WIDE) == expected
            assert packed(table, data, 16, p) == expected
            for cap in (0, 37, 12378, 18558):
                assert reader(table, data, 16, p, cap) == expected, (size, first, variant, cap, expected)
    print(f"{p.bit_length()}-bit {family} and its boundary controls passed exact replay checks")


def complete_aligned_seed_control(table, rng, short):
    ordinary, anchor, alternate, *changes = rng.sample(list(KERNELS["ordinary_rows"](table)), 8)
    seed = [ordinary] * short
    if short == 255:
        seed[4:18] = [anchor, alternate] * 7
    else:
        seed[4:18] = [anchor] * 14
    record = seed * 2
    if short == 255:
        # Break the early stride-eight alias while preserving the held long anchor.
        record[14] = record[271] = changes[0]
        record[30], record[33] = changes[1:3]
    else:
        for index, value in zip((25, 28, 30, 33), changes):
            record[index] = value
    return record


def certify_aligned_seed_nomination(reader, packed, table, p, *, over_budget=False):
    identity = fingerprint(table, p, WIDE)
    if over_budget:
        pairs = ((510, 255), (511, 255), (512, 255), (512, 256))
        family, variants = "budgetaligned", ("start", "offset")
    else:
        pairs = tuple(product((499, 503, 507, 509), (255, 256)))
        family, variants = "alignedseed", ("incomplete",)
    for (size, short), first, variant in product(pairs, (0, 1), variants):
        name = f"{family}{size}{short}{first}-{variant}"
        records = periodic_records(table, 133, p, name)
        encoded = [certificate(identity, record) for record in records]
        stream = b"".join(encoded)
        record = records[0]
        boundary = complete_aligned_seed_control(table, Random(p + 133 + 2 * short + first), short)
        if over_budget:
            boundary.extend(boundary[short:size - short])
        damaged_seed = record.copy()
        left, right, result = damaged_seed[30]
        damaged_seed[30] = damaged_seed[287] = (left, right, 1 if result != 1 else 2)
        damaged_tail = record.copy()
        left, right, result = damaged_tail[-1]
        damaged_tail[-1] = left, right, 1 if result != 1 else 2
        rejected = record.copy()
        replacements = (row for row in KERNELS["ordinary_rows"](table) if row not in rejected)
        for index in (20, 23, 26, 29, 33):
            rejected[index] = next(replacements)
        cases = (
            (stream, True),
            (stream[:-1], False),
            (b"".join(encoded[:-1]) + encoded[-1][:HEADER.size - 1], False),
            (certificate(identity, record[:265]) + b"".join(encoded[1:]), True),
            (b"".join(encoded[:3]) + certificate(identity, boundary) + b"".join(encoded[4:]), True),
            (certificate(identity, damaged_seed) + b"".join(encoded[1:]), False),
            (certificate(identity, damaged_tail) + b"".join(encoded[1:]), False),
            (certificate(identity, rejected) * 4 + b"".join(encoded[4:]), True),
        )
        for data, expected in cases:
            assert replay(table, data, 16, p, affine, layout=WIDE) == expected
            assert packed(table, data, 16, p) == expected
            for cap in (0, 37, 12378, 18558):
                assert reader(table, data, 16, p, cap) == expected, (name, cap, expected)
    print(f"{p.bit_length()}-bit {family} and its boundary controls passed exact replay checks")


def fitting_held_long_control(record, held, *, short_overlap=False):
    seed = record[128:256]
    if short_overlap and held == 263:
        end = 2 if len(record) == 280 else 4
        seed[1:end] = [seed[0]] * (end - 1)
    else:
        seed[20 if short_overlap else 48] = seed[0]
    control = (seed * 3)[:len(record)]
    if held == 263 and (not short_overlap or len(record) >= 290):
        index = next(i for i in range(held, len(record)) if control[i] != control[i - held])
        control[index] = control[index - held]
    return control


def fitting_compact_rival_control(record, period):
    seed = record[128:256]
    if period == 257:
        repairs = (260, 273)
    elif len(record) == 280:
        repairs = (274,)
    else:
        seed[0] = seed[4]
        if len(record) >= 290:
            seed[1] = seed[26] = seed[33] = seed[4]
        repairs = (274, 279)
    control = (seed * 3)[:len(record)]
    for row in repairs:
        control[row] = control[row - period]
    return control


def fitting_short_after_held_anchor_miss(record, held):
    ordinary, anchor = record[168], record[132]
    seed = [ordinary] * 128
    for start, end in ((4, 9), (11, 17), (19, 23)):
        seed[start:end] = [anchor] * (end - start)
    seed[48] = record[176]
    if held == 263:
        seed[19] = ordinary
        repairs = (260, 273)
    else:
        seed[16] = ordinary
        if len(record) == 280:
            seed[2] = anchor
            repairs = ()
        elif len(record) == 284:
            repairs = (274,)
        else:
            seed[0] = anchor
            repairs = (274, 282)
    control = (seed * 3)[:len(record)]
    rival = 520 - held
    for row in repairs:
        control[row] = control[row - rival]
    return control


def certify_held_long_budget(reader, packed, table, p, *, short_overlap=False,
                             long_rival=False, held_anchor_miss=False):
    identity = fingerprint(table, p, WIDE)
    sizes = (280, 284, 290, 294) if short_overlap else (317, 329, 343, 359)
    family = "compactheldbudget" if short_overlap else "heldlongbudget"
    if long_rival:
        family = "compactrivalbudget"
    if held_anchor_miss:
        family = "compactanchorbudget"
    for rows, held, placement in product(sizes, (257, 263), ("start", "offset")):
        name = f"{family}{rows}{held}-{placement}"
        records = periodic_records(table, 133, p, name)
        encoded = [certificate(identity, record) for record in records]
        data = b"".join(encoded)
        record = records[3]
        prefix, tail = b"".join(encoded[:3]), b"".join(encoded[4:])
        if held_anchor_miss:
            rival = 520 - held
            sole = record.copy()
            fresh = next(row for row in KERNELS["ordinary_rows"](table) if row not in record)
            sole[rival + 4] = fresh
            fitting_short = fitting_short_after_held_anchor_miss(record, held)
            fitting_rival = fitting_compact_rival_control(record, rival)
            controls = [(prefix + certificate(identity, item) + tail, True)
                        for item in (sole, fitting_short, fitting_rival)]
            for index in (4, 12):
                repeated = records[index].copy()
                row = 112 if placement == "start" else 120
                left, right, result = repeated[row]
                repeated[row] = (left, right, 1 if result != 1 else 2)
                controls.append((b"".join(encoded[:index]) + certificate(identity, repeated) +
                                 b"".join(encoded[index + 1:]), False))
        elif long_rival:
            controls = []
            for period in (held, 520 - held):
                control = fitting_compact_rival_control(record, period)
                assert sum(a != b for a, b in zip(control, control[period:])) == 4
                controls.append((prefix + certificate(identity, control) + tail, True))
            repeated = records[4].copy()
            left, right, result = repeated[-1]
            repeated[-1] = (left, right, 1 if result != 1 else 2)
            controls.append((b"".join(encoded[:4]) + certificate(identity, repeated) +
                             b"".join(encoded[5:]), False))
        else:
            control = fitting_held_long_control(record, held, short_overlap=short_overlap)
            assert sum(a != b for a, b in zip(control, control[held:])) == 4
            controls = [(prefix + certificate(identity, control) + tail, True)]
        rejected = record.copy()
        rejected_row = 96
        if held_anchor_miss:
            anchors = {anchor + offset for anchor in (257, 263) for start in (4, 12)
                       for offset in range(start, start + 4)}
            rejected_row = next(i for i in range(rival, rows)
                                if i not in anchors and record[i] == record[i - rival])
        rejected[rejected_row] = next(row for row in KERNELS["ordinary_rows"](table) if row not in record)
        bad_seed = record.copy()
        left, right, result = bad_seed[165]
        bad_seed[37] = bad_seed[165] = (left, right, 1 if result != 1 else 2)
        bad_tail = record.copy()
        left, right, result = bad_tail[-1]
        bad_tail[-1] = (left, right, 1 if result != 1 else 2)
        cases = (
            (data, True),
            *controls,
            (prefix + certificate(identity, rejected) + tail, True),
            (prefix + certificate(identity, record[:259]) + tail, True),
            (prefix + certificate(identity, bad_seed) + tail, False),
            (prefix + certificate(identity, bad_tail) + tail, False),
            (b"".join(encoded[:-1]) + encoded[-1][:HEADER.size - 1], False),
            (data[:-1], False),
        )
        for payload, expected in cases:
            assert replay(table, payload, 16, p, affine, layout=WIDE) == expected
            assert packed(table, payload, 16, p) == expected
            for cap in (0, 37, 12378, 18558):
                assert reader(table, payload, 16, p, cap) == expected, (name, cap, expected)
    print(f"{p.bit_length()}-bit {family} proofs passed exact replay checks")


def compact_both_miss_controls(table, seed, p, rows, held, placement, record):
    rival = 520 - held
    opposite = periodic_records(table, seed, p, f"compactbothmiss{rows}{rival}-{placement}")[3]
    ordinary, anchor = record[168], record[132]
    short_seed = [ordinary] * 128
    for start, end in ((4, 9), (11, 16), (20, 23)):
        short_seed[start:end] = [anchor] * (end - start)
    fitting_short = (short_seed * 3)[:rows]
    corroborated = periodic_records(table, seed, p, f"compactanchorbudget{rows}{held}-{placement}")[3]
    sole_prefix = record.copy()
    sole_prefix[rival + 4] = next(row for row in KERNELS["ordinary_rows"](table) if row not in record)
    controls = [
        ("sole fitting held", opposite, 128),
        ("fitting short", fitting_short, 128),
        ("corroborated rival", corroborated, rival),
        ("sole held prefix", sole_prefix, 128),
    ]
    if held == 257:
        controls.append(("partial rival anchor", record[:278], 128))
    if rows == 280 and held == 263:
        ambiguous = record.copy()
        for index in (271, 274, 279):
            ambiguous[index] = anchor
        ambiguous[272] = ordinary
        controls.append(("two fitting long strides", ambiguous, 128))
    return controls


def compact_both_miss_cases(table, seed, p, rows, held, placement):
    identity = fingerprint(table, p, WIDE)
    name = f"compactbothmiss{rows}{held}-{placement}"
    records = periodic_records(table, seed, p, name)
    encoded = [certificate(identity, record) for record in records]
    data = b"".join(encoded)
    record = records[3]
    prefix = b"".join(encoded[:3])
    tail = b"".join(encoded[4:])
    controls = compact_both_miss_controls(table, seed, p, rows, held, placement, record)
    cases = [(label, prefix + certificate(identity, item) + tail, True)
             for label, item, _ in controls]
    rival = 520 - held
    over_budget = record.copy()
    changed = next(i for i in range(rival, rows)
                   if i not in {j + k for j in (held, rival) for k in range(4, 8)}
                   and record[i] == record[i - rival])
    over_budget[changed] = next(row for row in KERNELS["ordinary_rows"](table) if row not in record)
    cases.extend((
        ("target", data, True),
        ("both over budget", prefix + certificate(identity, over_budget) + tail, True),
        ("shortened refresh", prefix + certificate(identity, record[:259]) + tail, True),
        ("partial header", b"".join(encoded[:-1]) + encoded[-1][:HEADER.size - 1], False),
        ("partial body", data[:-1], False),
    ))
    for index, row in ((3, 37), (3, rows - 1), (4, 112), (12, 120)):
        malformed = records[index].copy()
        left, right, result = malformed[row]
        malformed[row] = (left, right, 1 if result != 1 else 2)
        wire = (b"".join(encoded[:index]) + certificate(identity, malformed)
                + b"".join(encoded[index + 1:]))
        cases.append((f"malformed record {index} row {row}", wire, False))
    return cases


def compact_sole_held_cases(table, seed, p, rows, held, placement):
    identity = fingerprint(table, p, WIDE)
    name = f"compactsoleheld{rows}{held}-{placement}"
    records = periodic_records(table, seed, p, name)
    encoded = [certificate(identity, record) for record in records]
    data = b"".join(encoded)
    record = records[3]
    prefix = b"".join(encoded[:3])
    tail = b"".join(encoded[4:])
    anchors = {period + start + offset for period in (held, 520 - held)
               for start in (4, 12) for offset in range(4)}
    changed = next(i for i in range(held, rows)
                   if i not in anchors and record[i] == record[i - held])
    over_budget = record.copy()
    over_budget[changed] = next(row for row in KERNELS["ordinary_rows"](table) if row not in record)
    cold_seed = records[0][:held]
    rotated = certificate(identity, ((cold_seed[7:] + cold_seed[:7]) * 2)[:rows])
    cases = [
        ("target", data, True),
        ("both over budget", prefix + certificate(identity, over_budget) + tail, True),
        ("rotation equivalent", encoded[0] + rotated * 15, True),
        ("shortened refresh", prefix + certificate(identity, record[:259]) + tail, True),
        ("partial header", b"".join(encoded[:-1]) + encoded[-1][:HEADER.size - 1], False),
        ("partial body", data[:-1], False),
    ]
    if held == 257:
        cases.append(("partial rival anchor", prefix + certificate(identity, record[:278]) + tail, True))
    for index, row in ((3, 37), (3, rows - 1), (4, 112), (8, held + 2)):
        malformed = records[index].copy()
        left, right, result = malformed[row]
        malformed[row] = (left, right, 1 if result != 1 else 2)
        wire = (b"".join(encoded[:index]) + certificate(identity, malformed)
                + b"".join(encoded[index + 1:]))
        cases.append((f"malformed record {index} row {row}", wire, False))
    return cases


def certify_compact_both_miss(reader, packed, table, p, *, sole_held=False):
    fixture = "compactsoleheld" if sole_held else "compactbothmiss"
    cases = compact_sole_held_cases if sole_held else compact_both_miss_cases
    for rows, held, placement in product((280, 284, 290, 294), (257, 263), ("start", "offset")):
        name = f"{fixture}{rows}{held}-{placement}"
        for label, payload, expected in cases(table, 133, p, rows, held, placement):
            assert replay(table, payload, 16, p, affine, layout=WIDE) == expected, (name, label)
            assert packed(table, payload, 16, p) == expected, (name, label)
            for cap in (0, 37, 12378, 18558):
                assert reader(table, payload, 16, p, cap) == expected, (name, label, cap)
    family = "sole-held both-anchor-miss" if sole_held else "both-anchor-miss"
    print(f"{p.bit_length()}-bit {family} proofs and controls passed exact replay checks")


def compact_third_tie_controls(record, held):
    held_change, rival_change = (280, 286) if held == 257 else (286, 280)
    changed = record[283]
    both = record.copy()
    both[held_change], both[284] = record[held_change - held], changed
    neither = record.copy()
    neither[283], neither[rival_change] = record[283 - held], changed
    held_only = both.copy()
    held_only[284], held_only[rival_change] = record[284], changed
    below_budget = record.copy()
    below_budget[283] = record[283 - held]
    over_budget = record.copy()
    over_budget[284] = changed
    return (
        ("both third anchors", both),
        ("neither third anchor", neither),
        ("held third anchor only", held_only),
        ("partial third anchor", record[:288]),
        ("both below four changes", below_budget),
        ("both over budget", over_budget),
    )


def compact_earlier_window_controls(record):
    shared = record.copy()
    shared[20] = shared[283] = record[277]
    neither = record.copy()
    neither[283], neither[274] = record[274], record[274 - 257]
    below_budget = record.copy()
    below_budget[274] = record[274 - 257]
    over_budget = record.copy()
    over_budget[272] = record[271]
    return (
        ("both earlier anchors", shared),
        ("neither earlier anchor", neither),
        ("partial earlier anchor", record[:284]),
        ("earlier below four changes", below_budget),
        ("earlier over budget", over_budget),
    )


def compact_latest_window_controls(record):
    replacement = record[12]
    aligned = record.copy()
    aligned[257:] = record[:len(record) - 257]
    aligned[269] = record[6]
    offset = len(record) - 263 - 4
    anchors = tuple(range(stride + offset, stride + offset + 4) for stride in (257, 263))
    usable = (265, 266, *(index for index in range(271, len(record)) if index != 275))
    outside = [index for index in usable if not any(index in anchor for anchor in anchors)]
    inside = [next(index for index in usable if index in anchor) for anchor in anchors]

    def with_changes(positions, rows=len(record)):
        changed = aligned[:rows]
        for index in positions:
            changed[index] = replacement
        return changed

    return (
        ("shared latest anchor", with_changes(outside[:3])),
        ("no latest anchor match", with_changes((outside[0], *inside))),
        ("length-279 boundary", with_changes((265, 266, 274), 279)),
        ("both below four changes", with_changes(outside[:2])),
        ("both over budget", with_changes((*outside[:3], inside[0]))),
    )


def compact_boundary_window_controls(record):
    replacement = record[265]
    aligned = record.copy()
    aligned[257:] = record[:22]

    def with_changes(positions, rows=279):
        changed = aligned[:rows]
        for position in positions:
            changed[position] = replacement
        return changed

    over_budget = record.copy()
    over_budget[273] = replacement
    return (
        ("shared offset-11 anchor", with_changes((265, 266, 272, 278))),
        ("no offset-11 anchor match", with_changes((265, 266, 271, 275))),
        ("incomplete second window", with_changes((265, 266, 272, 275), 278)),
        ("incomplete offset-11 window", with_changes((265, 266, 272, 275), 277)),
        ("both below four changes", with_changes((265, 272, 278))),
        ("both over budget", over_budget),
    )


def compact_partial_second_controls(record):
    replacement = record[271]
    cases = (
        ("shared predecessor", 278, (265, 266, 271, 277)),
        ("absent predecessor", 276, (265, 266, 271, 275)),
        ("visible second rows agree", 278, (265, 266, 271, 273)),
        ("no visible rows and incomplete predecessor", 275, (271, 272, 273, 274)),
        ("both below four changes", 276, (271, 272, 275)),
        ("both over budget", 276, (271, 272, 273, 274, 275)),
    )
    for label, rows, positions in cases:
        control = record[:rows]
        control[257:] = record[:rows - 257]
        for position in positions:
            control[position] = replacement
        yield label, control


def compact_disjoint_controls(record):
    cases = (
        ("first window absent", 273, (0, 1, 2, 10, 11, 257, 258, 272)),
        ("latest window absent", 273, (0, 1, 8, 10, 11, 257, 258, 272)),
        ("latest window shared", 273, (0, 1, 8, 9, 10, 11, 257, 258, 265, 266, 271, 272)),
        ("first window shared", 275, (271, 272, 273, 274)),
        ("latest window incomplete", 272, (0, 1, 2, 10, 11, 12, 257, 258, 259, 271)),
        ("both below four changes", 273, (0, 1, 10, 11, 257, 258, 272)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)


def compact_shorter_second_controls(record):
    cases = (
        ("visible shorter second rows agree", 272, (0, 1, 10, 11, 14, 257, 258, 266, 271)),
        ("first window absent", 272, (0, 1, 2, 10, 11, 257, 258, 271)),
        ("latest window absent", 272, (0, 1, 10, 11, 257, 258, 265, 271)),
        ("latest window shared", 272, (0, 1, 8, 10, 11, 257, 258, 265, 266, 271)),
        ("first window shared", 272, (9, 10, 11, 271)),
        ("latest window incomplete", 271, (0, 1, 2, 10, 11, 12, 257, 258, 259, 266)),
        ("both below four changes", 272, (0, 1, 10, 11, 257, 258, 271)),
        ("both over budget", 272, (0, 1, 2, 10, 11, 12, 257, 258, 259, 266, 271)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)


def compact_overlapping_window_controls(record):
    target_swaps = COMPACT_EARLIER_WINDOW_SWAPS[271]
    cases = (
        ("visible shorter second rows agree", 271, COMPACT_OVERLAP_AGREEMENT_SWAPS),
        ("first window absent", 271, (0, 1, 2, 10, 12, 257, 258, 266)),
        ("both earlier windows absent", 271, (0, 1, 3, 10, 12, 257, 258, 265)),
        ("offset-3 window shared", 271, (0, 1, 3, 10, 12, 257, 258, 260, 265, 266)),
        ("both earlier windows shared", 271, (8, 9, 10, 12)),
        ("incomplete first prefix", 270, target_swaps),
        ("incomplete offset-3 window", 269, target_swaps),
        ("both below four changes", 271, (0, 1, 10, 12, 257, 258, 266)),
        ("stride 257 over budget", 271, (0, 1, 10, 11, 12, 257, 258, 265, 266)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)


def compact_two_partial_window_controls(record):
    cases = (
        ("visible shorter second row agrees", 270, COMPACT_OVERLAP_AGREEMENT_SWAPS),
        ("visible longer first prefix misses", 270, COMPACT_TWO_PARTIAL_WINDOW_SWAPS["compactthirdtwopartialfirstmiss"]),
        ("first window absent", 270, (0, 1, 2, 10, 12, 257, 258, 266)),
        ("both earlier windows absent", 270, (0, 1, 3, 10, 12, 257, 258, 265)),
        ("incomplete offset-3 window", 269, COMPACT_EARLIER_WINDOW_SWAPS[271]),
        ("both below four changes", 270, (0, 1, 10, 12, 257, 258, 266)),
        ("stride 257 over budget", 270, (0, 1, 10, 11, 12, 257, 258, 265, 266)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)


def compact_absent_second_controls(record):
    cases = (
        ("visible longer first prefix misses", 269, COMPACT_ABSENT_SECOND_SWAPS["compactthirdabsentsecondfirstmiss"]),
        ("first window absent", 269, (0, 1, 8, 10, 11, 258, 265, 266)),
        ("both earlier windows absent", 269, (0, 1, 2, 10, 11, 257, 258, 266)),
        ("incomplete offset-2 window", 268, COMPACT_OVERLAP_AGREEMENT_SWAPS),
        ("both below four changes", 269, (0, 1, 10, 11, 257, 258, 266)),
        ("stride 263 below four changes", 269, (1, 10, 11, 258, 265, 266)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)


def compact_asymmetric_budget_controls(record):
    cases = (
        ("visible longer first prefix misses", 268, COMPACT_ASYMMETRIC_BUDGET_SWAPS["compactthirdasymmetricfirstmiss"]),
        ("first window absent", 268, (0, 1, 10, 11, 258, 265, 266)),
        ("both earlier windows absent", 268, (0, 1, 10, 11, 257, 265, 266)),
        ("incomplete offset-1 window", 267, COMPACT_OVERLAP_AGREEMENT_SWAPS),
        ("stride 257 below three changes", 268, (0, 1, 11, 257, 258, 265, 266)),
        ("stride 263 below four changes", 268, (1, 10, 11, 258, 265, 266)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)


def compact_one_common_window_controls(record):
    cases = (
        ("offset-0 match absent", 267, COMPACT_ONE_COMMON_WINDOW_SWAPS["compactthirdonecommonoffsetmiss"]),
        ("stride 263 below four changes", 267, COMPACT_ONE_COMMON_WINDOW_SWAPS["compactthirdonecommonbudgetmiss"]),
        ("both earlier matches absent", 267, (0, 1, 10, 11, 257, 265, 266)),
        ("incomplete offset-0 window", 266, (0, 1, 10, 11, 257, 258, 265)),
        ("stride 257 below two changes", 267, (0, 1, 10, 11, 257, 258, 266)),
        ("stride 257 first prefix misses", 267, (0, 1, 10, 11, 257, 258, 261, 265, 266)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)


def compact_three_row_overlap_controls(record):
    cases = (
        ("offset-0 match absent", 266, COMPACT_THREE_ROW_OVERLAP_SWAPS["compactthirdthreeoverlapoffsetmiss"]),
        ("stride 263 below three changes", 266, COMPACT_THREE_ROW_OVERLAP_SWAPS["compactthirdthreeoverlapbudgetmiss"]),
        ("both earlier matches absent", 266, (0, 1, 10, 11, 257, 265)),
        ("incomplete three-row overlap", 265, (0, 1, 10, 11, 257, 258)),
        ("stride 257 has zero changes", 266, (0, 1, 8, 10, 11, 257, 258, 265)),
        ("stride 257 first prefix misses", 266, (0, 1, 10, 11, 257, 258, 261, 265)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)


def compact_zero_shorter_changes_controls(record):
    cases = (
        ("offset-0 match absent", 265, COMPACT_ZERO_SHORTER_CHANGES_SWAPS["compactthirdzerochangeoffsetmiss"]),
        ("stride 263 below two changes", 265, COMPACT_ZERO_SHORTER_CHANGES_SWAPS["compactthirdzerochangebudgetmiss"]),
        ("both earlier matches absent", 265, (0, 1, 10, 11, 257)),
        ("incomplete two-row overlap and first prefix", 264, COMPACT_ZERO_SHORTER_CHANGES_SWAPS["compactthirdzerochange"]),
        ("stride 263 has zero changes", 265, (10, 11)),
        ("stride 257 first prefix misses", 265, (0, 1, 10, 11, 257, 258, 261)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)


def compact_one_row_overlap_controls(record):
    cases = (
        ("offset-0 match absent", 264, COMPACT_ONE_ROW_OVERLAP_SWAPS["compactthirdonerowoffsetmiss"]),
        ("sole stride-263 row agrees", 264, COMPACT_ONE_ROW_OVERLAP_SWAPS["compactthirdonerowbudgetmiss"]),
        ("both earlier matches absent", 264, (0, 1, 10, 11, 257)),
        ("rival overlap absent and first prefix further truncated", 263, COMPACT_ONE_ROW_OVERLAP_SWAPS["compactthirdonerow"]),
        ("visible first prefix misses with offset-1 match", 264, (0, 1, 10, 11, 257, 258, 262)),
        ("visible first prefix and offset-1 miss", 264, (0, 1, 10, 11, 257, 258, 261)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)


def compact_short_proof_within_budget(record, rows):
    short_seed = record[:128]
    short_seed[:7] = [short_seed[0]] * 7
    return (short_seed * 3)[:rows]


def compact_warm_no_overlap_controls(record):
    cases = (
        ("offset-0 match absent", 263, COMPACT_WARM_NO_OVERLAP_SWAPS["compactthirdwarmzerooffsetmiss"]),
        ("visible first-prefix row differs", 263, COMPACT_WARM_NO_OVERLAP_SWAPS["compactthirdwarmzerofirstmiss"]),
        ("only one visible first-prefix row", 262, COMPACT_WARM_NO_OVERLAP_SWAPS["compactthirdwarmzero"]),
        ("offset-1 match absent", 263, (0, 1, 10, 11, 257, 258, 261)),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)
    yield "short proof within budget", compact_short_proof_within_budget(record, 263)


def compact_warm_final_row_controls(record):
    cases = (
        ("offset-0 match absent", 262, COMPACT_WARM_FINAL_ROW_SWAPS["compactthirdwarmoneoffsetmiss"]),
        ("final overlap row differs", 262, COMPACT_WARM_FINAL_ROW_SWAPS["compactthirdwarmonelastmiss"]),
        ("offset-1 window is incomplete", 261, COMPACT_WARM_FINAL_ROW_SWAPS["compactthirdwarmone"]),
    )
    for label, rows, swaps in cases:
        yield label, compact_earlier_window_record(record, rows, swaps)
    yield "short proof within budget", compact_short_proof_within_budget(record, 262)


def compact_warm_complete_window_controls(record):
    yield "offset-0 match absent", compact_earlier_window_record(
        record, 261, COMPACT_WARM_COMPLETE_WINDOW_SWAPS["compactthirdwarmwindowoffsetmiss"])
    yield "offset-0 window is incomplete", compact_earlier_window_record(
        record, 260, COMPACT_WARM_COMPLETE_WINDOW_SWAPS["compactthirdwarmwindow"])
    yield "short proof within budget", compact_short_proof_within_budget(record, 261)


def compact_warm_partial_window_controls(record):
    yield "visible offset-0 row differs", compact_earlier_window_record(
        record, 260, COMPACT_WARM_PARTIAL_WINDOW_SWAPS["compactthirdwarmpartialoffsetmiss"])
    yield "short seed lacks its final row", compact_earlier_window_record(
        record, 259, COMPACT_WARM_PARTIAL_WINDOW_SWAPS["compactthirdwarmpartial"])
    yield "short proof within budget", compact_short_proof_within_budget(record, 260)


def compact_warm_shifted_seed_controls(record):
    yield "visible offset-0 row differs", compact_earlier_window_record(
        record, 259, COMPACT_WARM_SHIFTED_SEED_SWAPS["compactthirdwarmshiftedoffsetmiss"])
    yield "shifted seed lacks its final row", compact_earlier_window_record(
        record, 259, COMPACT_WARM_SHIFTED_SEED_SWAPS["compactthirdwarmshifted"])[:258]
    yield "short proof within budget", compact_short_proof_within_budget(record, 259)


def compact_warm_single_row_controls(record):
    yield "sole overlap row differs", compact_earlier_window_record(
        record, 258, COMPACT_WARM_SINGLE_ROW_SWAPS["compactthirdwarmsingleoffsetmiss"])
    yield "overlap and final seed row are absent", compact_earlier_window_record(
        record, 258, COMPACT_WARM_SINGLE_ROW_SWAPS["compactthirdwarmsingle"])[:257]
    yield "short proof within budget", compact_short_proof_within_budget(record, 258)


def compact_third_tie_cases(table, seed, p, rows, held, placement, *,
                            held_third=False, earlier_window=False, latest_winner=None,
                            boundary_winner=None, partial_winner=None, disjoint_window=False,
                            shorter_second=False, overlapping_window=False, two_partial_windows=False,
                            absent_second=False, asymmetric_budget=False, one_common_window=False,
                            three_row_overlap=False, zero_shorter_changes=False, one_row_overlap=False,
                            warm_no_overlap=False, warm_final_row=False, warm_complete_window=False,
                            warm_partial_window=False, warm_shifted_seed=False, warm_single_row=False):
    identity = fingerprint(table, p, WIDE)
    earlier_witnesses = (shorter_second or disjoint_window or overlapping_window or two_partial_windows or
                         absent_second or asymmetric_budget or one_common_window or three_row_overlap or
                         zero_shorter_changes or one_row_overlap or warm_no_overlap or warm_final_row or
                         warm_complete_window or warm_partial_window or warm_shifted_seed or warm_single_row)
    if warm_single_row:
        name = f"compactthirdwarmsingle{rows}{held}-{placement}"
    elif warm_shifted_seed:
        name = f"compactthirdwarmshifted{rows}{held}-{placement}"
    elif warm_partial_window:
        name = f"compactthirdwarmpartial{rows}{held}-{placement}"
    elif warm_complete_window:
        name = f"compactthirdwarmwindow{rows}{held}-{placement}"
    elif warm_final_row:
        name = f"compactthirdwarmone{rows}{held}-{placement}"
    elif warm_no_overlap:
        name = f"compactthirdwarmzero{rows}{held}-{placement}"
    elif one_row_overlap:
        name = f"compactthirdonerow{rows}{held}-{placement}"
    elif zero_shorter_changes:
        name = f"compactthirdzerochange{rows}{held}-{placement}"
    elif three_row_overlap:
        name = f"compactthirdthreeoverlap{rows}{held}-{placement}"
    elif one_common_window:
        name = f"compactthirdonecommon{rows}{held}-{placement}"
    elif asymmetric_budget:
        name = f"compactthirdasymmetric{rows}{held}-{placement}"
    elif absent_second:
        name = f"compactthirdabsentsecond{rows}{held}-{placement}"
    elif two_partial_windows:
        name = f"compactthirdtwopartial{rows}{held}-{placement}"
    elif overlapping_window:
        name = f"compactthirdoverlap{rows}{held}-{placement}"
    elif shorter_second:
        name = f"compactthirdshortersecond{rows}{held}-{placement}"
    elif disjoint_window:
        name = f"compactthirddisjoint{rows}{held}-{placement}"
    elif partial_winner is not None:
        name = f"compactthirdpartial{rows}{held}{partial_winner}-{placement}"
    elif boundary_winner is not None:
        name = f"compactthirdboundary{rows}{held}{boundary_winner}-{placement}"
    elif latest_winner is not None:
        name = f"compactthirdlatest{rows}{held}{latest_winner}-{placement}"
    else:
        family = ("compactthirdearly" if earlier_window else
                  "compactthirdheld" if held_third else "compactthirdtie")
        name = f"{family}{rows}{held}-{placement}"
    records = periodic_records(table, seed, p, name)
    encoded = [certificate(identity, record) for record in records]
    data = b"".join(encoded)
    prefix, tail = b"".join(encoded[:3]), b"".join(encoded[4:])
    cases = []
    if earlier_witnesses or partial_winner is not None:
        source = periodic_records(table, seed, p, f"compactthirdearly285{held}-{placement}")[3]
        if warm_single_row:
            controls = compact_warm_single_row_controls(source)
        elif warm_shifted_seed:
            controls = compact_warm_shifted_seed_controls(source)
        elif warm_partial_window:
            controls = compact_warm_partial_window_controls(source)
        elif warm_complete_window:
            controls = compact_warm_complete_window_controls(source)
        elif warm_final_row:
            controls = compact_warm_final_row_controls(source)
        elif warm_no_overlap:
            controls = compact_warm_no_overlap_controls(source)
        elif one_row_overlap:
            controls = compact_one_row_overlap_controls(source)
        elif zero_shorter_changes:
            controls = compact_zero_shorter_changes_controls(source)
        elif three_row_overlap:
            controls = compact_three_row_overlap_controls(source)
        elif one_common_window:
            controls = compact_one_common_window_controls(source)
        elif asymmetric_budget:
            controls = compact_asymmetric_budget_controls(source)
        elif absent_second:
            controls = compact_absent_second_controls(source)
        elif two_partial_windows:
            controls = compact_two_partial_window_controls(source)
        elif overlapping_window:
            controls = compact_overlapping_window_controls(source)
        elif shorter_second:
            controls = compact_shorter_second_controls(source)
        elif disjoint_window:
            controls = compact_disjoint_controls(source)
        else:
            controls = compact_partial_second_controls(source)
        cases.extend((label, prefix + certificate(identity, record) + tail, True)
                     for label, record in controls)
    elif boundary_winner is not None:
        cases.extend((label, prefix + certificate(identity, record) + tail, True)
                     for label, record in compact_boundary_window_controls(records[3]))
    elif latest_winner is not None:
        cases.extend((label, prefix + certificate(identity, record) + tail, True)
                     for label, record in compact_latest_window_controls(records[3]))
    elif earlier_window:
        cases.extend((label, prefix + certificate(identity, record) + tail, True)
                     for label, record in compact_earlier_window_controls(records[3]))
    elif not held_third:
        cases.extend((label, prefix + certificate(identity, record) + tail, True)
                     for label, record in compact_third_tie_controls(records[3], held))
    shortened_rows = 257 if warm_single_row else 258 if warm_shifted_seed else 259
    cases.extend((
        ("target", data, True),
        ("shortened refresh", prefix + certificate(identity, records[3][:shortened_rows]) + tail, True),
        ("partial header", b"".join(encoded[:-1]) + encoded[-1][:HEADER.size - 1], False),
        ("partial body", data[:-1], False),
    ))
    positions = [(f"malformed record {index} row {row}", index, row)
                 for index, row in ((3, 37), (3, rows - 1), (4, 112), (8, min(held + 2, rows - 1)))
                 if not (three_row_overlap and index == 3 and row == rows - 1)]
    if earlier_window:
        positions.extend((("malformed record 3 row 112", 3, 112), ("malformed record 3 row 271", 3, 271)))
    if boundary_winner is not None:
        positions.extend((("malformed proof seed", 3, 112), ("malformed changed tail", 3, 265),
                          ("malformed row 257", 3, 257)))
    if earlier_witnesses or partial_winner is not None:
        winner = 257 if earlier_witnesses else partial_winner
        first = records[3]
        changed = [index for index in range(winner, rows) if first[index] != first[index - winner]]
        positions.append(("malformed proof seed", 3, 112))
        if changed:
            positions.append(("malformed changed tail", 3, changed[0]))
            if changed[-1] != changed[0] or not three_row_overlap:
                positions.append(("malformed final change", 3, changed[-1]))
    if latest_winner is not None:
        first = records[3]
        change = next(index for index in range(latest_winner, rows)
                      if index != latest_winner + 12 and first[index] != first[index - latest_winner])
        positions.extend((("malformed proof seed", 3, 112), ("malformed changed tail", 3, change),
                          ("malformed proof anchor row", 3, 12), ("malformed row 257", 3, 257)))
    for label, index, row in positions:
        malformed = records[index].copy()
        left, right, result = malformed[row]
        malformed[row] = (left, right, 1 if result != 1 else 2)
        wire = (b"".join(encoded[:index]) + certificate(identity, malformed)
                + b"".join(encoded[index + 1:]))
        cases.append((label, wire, False))
    if disjoint_window and rows == 275:
        malformed = records[3].copy()
        left, right, result = malformed[8]
        malformed[8] = malformed[265] = (left, right, 1 if result != 1 else 2)
        cases.append(("malformed displaced row and witness copy",
                      prefix + certificate(identity, malformed) + tail, False))
    if (overlapping_window or two_partial_windows or absent_second or asymmetric_budget or one_common_window or
            three_row_overlap or zero_shorter_changes or one_row_overlap or warm_no_overlap or warm_final_row or
            warm_complete_window or warm_partial_window or warm_shifted_seed or warm_single_row):
        offset = (0 if one_common_window or three_row_overlap or zero_shorter_changes or one_row_overlap or
                  warm_no_overlap or warm_final_row or warm_complete_window or warm_partial_window or
                  warm_shifted_seed or warm_single_row
                  else 1 if asymmetric_budget else 2 if absent_second else 3)
        malformed = records[3].copy()
        left, right, result = malformed[offset]
        malformed[offset] = malformed[257 + offset] = (left, right, 1 if result != 1 else 2)
        cases.append((f"malformed offset-{offset} row and witness copy",
                      prefix + certificate(identity, malformed) + tail, False))
    return cases


def certify_compact_third_tie(reader, packed, table, p):
    families = (("compactthirdtie", (289, 290, 292, 294)),
                ("compactthirdheld", (289, 290, 292, 294)),
                ("compactthirdearly", (285, 286, 287, 288)))
    for family, lengths in families:
        for rows, held, placement in product(lengths, (257, 263), ("start", "offset")):
            name = f"{family}{rows}{held}-{placement}"
            cases = compact_third_tie_cases(table, 133, p, rows, held, placement,
                                           held_third=family == "compactthirdheld",
                                           earlier_window=family == "compactthirdearly")
            for label, payload, expected in cases:
                assert replay(table, payload, 16, p, affine, layout=WIDE) == expected, (name, label)
                assert packed(table, payload, 16, p) == expected, (name, label)
                for cap in (0, 37, 12378, 18558):
                    assert reader(table, payload, 16, p, cap) == expected, (name, label, cap)
    print(f"{p.bit_length()}-bit compact third-anchor proofs and controls passed exact replay checks")

    for rows, held, winner, placement in product(range(280, 285), (257, 263), (257, 263), ("start", "offset")):
        name = f"compactthirdlatest{rows}{held}{winner}-{placement}"
        for label, payload, expected in compact_third_tie_cases(table, 133, p, rows, held, placement,
                                                               latest_winner=winner):
            assert replay(table, payload, 16, p, affine, layout=WIDE) == expected, (name, label)
            assert packed(table, payload, 16, p) == expected, (name, label)
            for cap in (0, 37, 12378, 18558):
                assert reader(table, payload, 16, p, cap) == expected, (name, label, cap)
    print(f"{p.bit_length()}-bit latest common anchor proofs and controls passed exact replay checks")

    for held, winner, placement in product((257, 263), (257, 263), ("start", "offset")):
        name = f"compactthirdboundary279{held}{winner}-{placement}"
        for label, payload, expected in compact_third_tie_cases(table, 133, p, 279, held, placement,
                                                               boundary_winner=winner):
            assert replay(table, payload, 16, p, affine, layout=WIDE) == expected, (name, label)
            assert packed(table, payload, 16, p) == expected, (name, label)
            for cap in (0, 37, 12378, 18558):
                assert reader(table, payload, 16, p, cap) == expected, (name, label, cap)
    print(f"{p.bit_length()}-bit offset-11 boundary proofs and controls passed exact replay checks")


def run(directory, packed, decoded, stream, checks_only, read_ahead=(), *, timing_chunk_cap=0):
    with TemporaryFile(buffering=0, dir=directory) as scratch:
        def verify_bytes(reader, table, data, count, p, chunk_cap=0):
            scratch.seek(0)
            scratch.truncate()
            scratch.write(data)
            scratch.seek(0)
            return reader(table, scratch.fileno(), count, p, chunk_cap)

        def verify_file(reader, table, path, count, p):
            with path.open("rb", buffering=0) as source:
                return reader(table, source.fileno(), count, p, timing_chunk_cap)

        def verify_batch_file(table, path, count, p):
            with path.open("rb", buffering=0) as source:
                return packed(table, source.read(), count, p)

        readers = (stream, *read_ahead)
        byte_readers = tuple(partial(verify_bytes, reader) for reader in readers)
        file_readers = tuple(partial(verify_file, reader) for reader in readers)
        fixture_readers = tuple(partial(verify_bytes, reader, chunk_cap=timing_chunk_cap)
                                for reader in readers)
        methods = (packed, decoded, *byte_readers)
        KERNELS["certify"](methods, WIDE)
        names = ("resident", "read_batch", "stream")
        if read_ahead:
            names += ("read_ahead", "window_reuse", "rotated_reuse", "sparse_rotated",
                      "prefix_rotated", "two_change", "three_pair", "late_reference", "seed_reuse",
                      "agreeing_period", "adaptive_period", "in_window_period", "dual_window_period",
                      "persistent_window_period", "full_window_period", "late_window_period",
                      "refresh_window_period", "half_window_period", "packed_window_period",
                      "repartitioned_window_period", "capped_long_window_period",
                      "bootstrapped_long_window_period", "full_bootstrap_period")
        print("workload bits seed", *(f"{name}_us" for name in names),
              *(f"{name}_peak" for name in names))
        path = Path(directory) / "certificates.bin"
        for p in WIDE.primes:
            KERNELS["certify_wide_boundary"](methods, p)
            KERNELS["certify_row_cache"]((packed, *byte_readers), p)
            for seed in (133, 134, 135):
                table, _ = KERNELS["fixture"](p, seed, WIDE)
                identity = fingerprint(table, p, WIDE)
                if seed == 133:
                    for reader in byte_readers:
                        certify_framing(reader, packed, table, p)
                    if read_ahead:
                        for reader in byte_readers[1:]:
                            certify_refills(reader, packed, table, p)
                        for reader in byte_readers[2:]:
                            certify_reference(reader, packed, table, p)
                        for reader in byte_readers[3:]:
                            certify_rotations(reader, packed, table, p)
                        for reader in byte_readers[4:]:
                            certify_sparse_rotations(reader, packed, table, p)
                        for reader in byte_readers[5:]:
                            certify_prefix_recovery(reader, packed, table, p)
                        for reader in byte_readers[6:]:
                            certify_two_changes(reader, packed, table, p)
                        for reader in byte_readers[7:]:
                            certify_third_pair(reader, packed, table, p)
                        for reader in byte_readers[8:]:
                            certify_late_reference(reader, packed, table, p)
                        for reader in byte_readers[9:]:
                            certify_window_seed(reader, packed, table, p)
                        for reader in byte_readers[10:]:
                            certify_agreeing_period(reader, packed, table, p)
                        for reader in byte_readers[11:]:
                            certify_period_switch(reader, packed, table, p)
                        for reader in byte_readers[12:]:
                            certify_period_switch(reader, packed, table, p, warm_records=2)
                        for reader in byte_readers[13:]:
                            certify_period_switch(reader, packed, table, p, warm_records=1)
                            certify_saved_period(reader, packed, table, p)
                        for reader in byte_readers[14:]:
                            certify_retained_periods(reader, packed, table, p)
                        for reader in byte_readers[16:]:
                            certify_late_retention(reader, packed, table, p)
                        for reader in byte_readers[17:]:
                            certify_retained_refresh(reader, packed, table, p)
                        for reader in byte_readers[18:]:
                            certify_half_record_refresh(reader, packed, table, p)
                        for reader in byte_readers[19:]:
                            certify_packed_record_refresh(reader, packed, table, p)
                        for reader in byte_readers[20:]:
                            certify_repartitioned_periods(reader, packed, table, p)
                        for reader in byte_readers[22:]:
                            certify_cold_bootstrap(reader, packed, table, p)
                        certify_same_period_templates(byte_readers[-1], packed, table, p)
                        certify_same_period_templates(byte_readers[-1], packed, table, p, family="anchor")
                        certify_same_period_templates(byte_readers[-1], packed, table, p, family="repeat")
                        certify_same_period_templates(byte_readers[-1], packed, table, p, family="pair")
                        certify_same_period_templates(byte_readers[-1], packed, table, p, family="six")
                        certify_same_period_templates(byte_readers[-1], packed, table, p, family="neighbor")
                        certify_same_period_templates(byte_readers[-1], packed, table, p, family="eight")
                        certify_same_period_templates(byte_readers[-1], packed, table, p, family="twelve")
                        certify_overlapping_period_hints(byte_readers[-1], packed, table, p)
                        certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family="tie")
                        certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family="masked")
                        certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family="conflict")
                        certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family="reverse")
                        certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family="both")
                        certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family="neither")
                        for family in ("shortoverlap", "shortdeciding", "shortscan", "shortscanextend",
                                       "shortscancontinue", "ambiguouslater", "longbehindshort",
                                       "shortseedmismatch"):
                            certify_short_overlap_hints(byte_readers[-1], packed, table, p, family)
                        certify_aligned_seed_nomination(byte_readers[-1], packed, table, p)
                        certify_aligned_seed_nomination(byte_readers[-1], packed, table, p, over_budget=True)
                        certify_held_long_budget(byte_readers[-1], packed, table, p)
                        certify_held_long_budget(byte_readers[-1], packed, table, p, short_overlap=True)
                        certify_held_long_budget(byte_readers[-1], packed, table, p,
                                                 short_overlap=True, long_rival=True)
                        certify_held_long_budget(byte_readers[-1], packed, table, p,
                                                 short_overlap=True, held_anchor_miss=True)
                        certify_compact_both_miss(byte_readers[-1], packed, table, p)
                        certify_compact_both_miss(byte_readers[-1], packed, table, p, sole_held=True)
                        certify_compact_third_tie(byte_readers[-1], packed, table, p)
                        for family in ("scan136", "scan148", "scan160"):
                            certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family=family)
                        for family in ("vote136", "vote148", "vote160"):
                            certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family=family)
                        for family in ("wide136", "wide148", "wide160"):
                            certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family=family)
                        for family in ("span136", "span148", "span160", "full136", "full148", "full160",
                                       "none136", "none148", "none160", "drop136", "drop148", "drop160",
                                       "only136", "only148", "only160", "lose136", "lose148", "lose160",
                                       "dual136", "dual148", "dual160", "zero136", "zero148", "zero160",
                                       "sweep136", "sweep148", "sweep160",
                                       "share136", "share148", "share160",
                                       "miss136", "miss148", "miss160",
                                       "agree136", "agree148", "agree160",
                                       "absent136", "absent148", "absent160",
                                       "clean136", "clean148", "clean160",
                                       "other136", "other148", "other160",
                                       "splitmatch136", "splitmatch148", "splitmatch160",
                                       "splitmiss136", "splitmiss148", "splitmiss160",
                                       *("neutral" + "".join(votes)
                                         for votes in product(("match", "miss"), repeat=3)),
                                       *("positive" + "".join(votes)
                                         for votes in product(("early", "late", "match", "miss"), repeat=3)
                                         if votes.count("early") > votes.count("late")),
                                       "rescuematchmatch", "rescuematchmiss", "rescuemissmatch", "rescuemissmiss",
                                       "decisionmatch", "decisionmiss", "extramatch", "extramiss",
                                       "laterdecisionmatch", "laterdecisionmiss", "laterextramatch", "laterextramiss",
                                       "agreedrivalmatchmatch", "agreedrivalmatchmiss", "agreedrivalmissmatch", "agreedrivalmissmiss",
                                       "witnessmatchmatch", "witnessmatchmiss", "witnessmissmatch", "witnessmissmiss",
                                       "laterrivalmatchmatch", "laterrivalmatchmiss", "laterrivalmissmatch", "laterrivalmissmiss",
                                       "fittinglatermatchmatch", "fittinglatermatchmiss", "fittinglatermissmatch", "fittinglatermissmiss"):
                            certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family=family)
                    with TemporaryFile(dir=directory) as closed_file:
                        closed_fd = closed_file.fileno()
                    assert all(not reader(table, closed_fd, 1, p) for reader in readers)
                workloads = ("unique", "cycle97", "cycle128")
                if read_ahead:
                    workloads += ("cycle97-distinct", "cycle128-distinct",
                                  "cycle97-unrelated", "cycle128-unrelated",
                                  "cycle97-spread", "cycle128-spread",
                                  "cycle97-sparse-first", "cycle128-sparse-first",
                                  "cycle97-sparse-later", "cycle128-sparse-later",
                                  "cycle97-prefix-first", "cycle128-prefix-first",
                                  "cycle97-prefix-fourth", "cycle128-prefix-fourth",
                                  "cycle97-two-adjacent", "cycle128-two-adjacent",
                                  "cycle97-two-split", "cycle128-two-split",
                                  "cycle97-two-prefix-outer", "cycle128-two-prefix-outer",
                                  "cycle97-two-prefix-inner", "cycle128-two-prefix-inner",
                                  "cycle97-all-prefix-one", "cycle128-all-prefix-one",
                                  "cycle97-all-prefix-two", "cycle128-all-prefix-two",
                                  "cycle97-all-leading-periods-start", "cycle128-all-leading-periods-start",
                                  "cycle97-all-leading-periods-offset", "cycle128-all-leading-periods-offset",
                                  "alternating97-all-leading-periods-start",
                                  "alternating128-all-leading-periods-start",
                                  "alternating97-all-leading-periods-offset",
                                  "alternating128-all-leading-periods-offset",
                                  "within97-all-leading-periods-start",
                                  "within128-all-leading-periods-start",
                                  "within97-all-leading-periods-offset",
                                  "within128-all-leading-periods-offset",
                                  "interleaved97-all-leading-periods-start",
                                  "interleaved128-all-leading-periods-start",
                                  "interleaved97-all-leading-periods-offset",
                                  "interleaved128-all-leading-periods-offset",
                                  "fourth97-all-leading-periods-start",
                                  "fourth128-all-leading-periods-start",
                                  "fourth97-all-leading-periods-offset",
                                  "fourth128-all-leading-periods-offset",
                                  "refresh97-all-leading-periods-start",
                                  "refresh128-all-leading-periods-start",
                                  "refresh97-all-leading-periods-offset",
                                  "refresh128-all-leading-periods-offset",
                                  "half255first97-all-leading-periods-start",
                                  "half255first97-all-leading-periods-offset",
                                  "half255first128-all-leading-periods-start",
                                  "half255first128-all-leading-periods-offset",
                                  "half256first97-all-leading-periods-start",
                                  "half256first97-all-leading-periods-offset",
                                  "half256first128-all-leading-periods-start",
                                  "half256first128-all-leading-periods-offset",
                                  "long257first97-all-leading-periods-start",
                                  "long257first97-all-leading-periods-offset",
                                  "long257first128-all-leading-periods-start",
                                  "long257first128-all-leading-periods-offset",
                                  "long263first97-all-leading-periods-start",
                                  "long263first97-all-leading-periods-offset",
                                  "long263first128-all-leading-periods-start",
                                  "long263first128-all-leading-periods-offset",
                                  "paired257first97-all-leading-periods-start",
                                  "paired257first97-all-leading-periods-offset",
                                  "paired257first128-all-leading-periods-start",
                                  "paired257first128-all-leading-periods-offset",
                                  "paired263first97-all-leading-periods-start",
                                  "paired263first97-all-leading-periods-offset",
                                  "paired263first128-all-leading-periods-start",
                                  "paired263first128-all-leading-periods-offset",
                                  "cold257-all-leading-periods-start",
                                  "cold257-all-leading-periods-offset",
                                  "cold263-all-leading-periods-start",
                                  "cold263-all-leading-periods-offset",
                                  "same257-all-leading-periods-start",
                                  "same257-all-leading-periods-offset",
                                  "same263-all-leading-periods-start",
                                  "same263-all-leading-periods-offset",
                                  "anchor257-all-leading-periods-start",
                                  "anchor257-all-leading-periods-offset",
                                  "anchor263-all-leading-periods-start",
                                  "anchor263-all-leading-periods-offset",
                                  "repeat257-all-leading-periods-start",
                                  "repeat257-all-leading-periods-offset",
                                  "repeat263-all-leading-periods-start",
                                  "repeat263-all-leading-periods-offset",
                                  "pair257-all-leading-periods-start",
                                  "pair257-all-leading-periods-offset",
                                  "pair263-all-leading-periods-start",
                                  "pair263-all-leading-periods-offset",
                                  "six257-all-leading-periods-start",
                                  "six257-all-leading-periods-offset",
                                  "six263-all-leading-periods-start",
                                  "six263-all-leading-periods-offset",
                                  "neighbor257-all-leading-periods-start",
                                  "neighbor257-all-leading-periods-offset",
                                  "neighbor263-all-leading-periods-start",
                                  "neighbor263-all-leading-periods-offset",
                                  "eight257-all-leading-periods-start",
                                  "eight257-all-leading-periods-offset",
                                  "eight263-all-leading-periods-start",
                                  "eight263-all-leading-periods-offset",
                                  "twelve257-all-leading-periods-start",
                                  "twelve257-all-leading-periods-offset",
                                  "twelve263-all-leading-periods-start",
                                  "twelve263-all-leading-periods-offset",
                                  "alias257-all-leading-periods-start",
                                  "alias257-all-leading-periods-offset",
                                  "alias263-all-leading-periods-start",
                                  "alias263-all-leading-periods-offset",
                                  "tie257-all-leading-periods-start",
                                  "tie257-all-leading-periods-offset",
                                  "tie263-all-leading-periods-start",
                                  "tie263-all-leading-periods-offset",
                                  "masked257-all-leading-periods-start",
                                  "masked257-all-leading-periods-offset",
                                  "masked263-all-leading-periods-start",
                                  "masked263-all-leading-periods-offset",
                                  "conflict257-all-leading-periods-start",
                                  "conflict257-all-leading-periods-offset",
                                  "conflict263-all-leading-periods-start",
                                  "conflict263-all-leading-periods-offset",
                                  "reverse257-all-leading-periods-start",
                                  "reverse257-all-leading-periods-offset",
                                  "reverse263-all-leading-periods-start",
                                  "reverse263-all-leading-periods-offset",
                                  "both257-all-leading-periods-start",
                                  "both257-all-leading-periods-offset",
                                  "both263-all-leading-periods-start",
                                  "both263-all-leading-periods-offset",
                                  "neither257-all-leading-periods-start",
                                  "neither257-all-leading-periods-offset",
                                  "neither263-all-leading-periods-start",
                                  "neither263-all-leading-periods-offset",
                                  "scan136257-all-leading-periods-start",
                                  "scan136257-all-leading-periods-offset",
                                  "scan136263-all-leading-periods-start",
                                  "scan136263-all-leading-periods-offset",
                                  "scan148257-all-leading-periods-start",
                                  "scan148257-all-leading-periods-offset",
                                  "scan148263-all-leading-periods-start",
                                  "scan148263-all-leading-periods-offset",
                                  "scan160257-all-leading-periods-start",
                                  "scan160257-all-leading-periods-offset",
                                  "scan160263-all-leading-periods-start",
                                  "scan160263-all-leading-periods-offset",
                                  "vote136257-all-leading-periods-start",
                                  "vote136257-all-leading-periods-offset",
                                  "vote136263-all-leading-periods-start",
                                  "vote136263-all-leading-periods-offset",
                                  "vote148257-all-leading-periods-start",
                                  "vote148257-all-leading-periods-offset",
                                  "vote148263-all-leading-periods-start",
                                  "vote148263-all-leading-periods-offset",
                                  "vote160257-all-leading-periods-start",
                                  "vote160257-all-leading-periods-offset",
                                  "vote160263-all-leading-periods-start",
                                  "vote160263-all-leading-periods-offset",
                                  "wide136257-all-leading-periods-start",
                                  "wide136257-all-leading-periods-offset",
                                  "wide136263-all-leading-periods-start",
                                  "wide136263-all-leading-periods-offset",
                                  "wide148257-all-leading-periods-start",
                                  "wide148257-all-leading-periods-offset",
                                  "wide148263-all-leading-periods-start",
                                  "wide148263-all-leading-periods-offset",
                                  "wide160257-all-leading-periods-start",
                                  "wide160257-all-leading-periods-offset",
                                  "wide160263-all-leading-periods-start",
                                  "wide160263-all-leading-periods-offset",
                                  "span136257-all-leading-periods-start",
                                  "span136257-all-leading-periods-offset",
                                  "span136263-all-leading-periods-start",
                                  "span136263-all-leading-periods-offset",
                                  "span148257-all-leading-periods-start",
                                  "span148257-all-leading-periods-offset",
                                  "span148263-all-leading-periods-start",
                                  "span148263-all-leading-periods-offset",
                                  "span160257-all-leading-periods-start",
                                  "span160257-all-leading-periods-offset",
                                  "span160263-all-leading-periods-start",
                                  "span160263-all-leading-periods-offset",
                                  "full136257-all-leading-periods-start",
                                  "full136257-all-leading-periods-offset",
                                  "full136263-all-leading-periods-start",
                                  "full136263-all-leading-periods-offset",
                                  "full148257-all-leading-periods-start",
                                  "full148257-all-leading-periods-offset",
                                  "full148263-all-leading-periods-start",
                                  "full148263-all-leading-periods-offset",
                                  "full160257-all-leading-periods-start",
                                  "full160257-all-leading-periods-offset",
                                  "full160263-all-leading-periods-start",
                                  "full160263-all-leading-periods-offset",
                                  "none136257-all-leading-periods-start",
                                  "none136257-all-leading-periods-offset",
                                  "none136263-all-leading-periods-start",
                                  "none136263-all-leading-periods-offset",
                                  "none148257-all-leading-periods-start",
                                  "none148257-all-leading-periods-offset",
                                  "none148263-all-leading-periods-start",
                                  "none148263-all-leading-periods-offset",
                                  "none160257-all-leading-periods-start",
                                  "none160257-all-leading-periods-offset",
                                  "none160263-all-leading-periods-start",
                                  "none160263-all-leading-periods-offset",
                                  "drop136257-all-leading-periods-start",
                                  "drop136257-all-leading-periods-offset",
                                  "drop136263-all-leading-periods-start",
                                  "drop136263-all-leading-periods-offset",
                                  "drop148257-all-leading-periods-start",
                                  "drop148257-all-leading-periods-offset",
                                  "drop148263-all-leading-periods-start",
                                  "drop148263-all-leading-periods-offset",
                                  "drop160257-all-leading-periods-start",
                                  "drop160257-all-leading-periods-offset",
                                  "drop160263-all-leading-periods-start",
                                  "drop160263-all-leading-periods-offset",
                                  "only136257-all-leading-periods-start",
                                  "only136257-all-leading-periods-offset",
                                  "only136263-all-leading-periods-start",
                                  "only136263-all-leading-periods-offset",
                                  "only148257-all-leading-periods-start",
                                  "only148257-all-leading-periods-offset",
                                  "only148263-all-leading-periods-start",
                                  "only148263-all-leading-periods-offset",
                                  "only160257-all-leading-periods-start",
                                  "only160257-all-leading-periods-offset",
                                  "only160263-all-leading-periods-start",
                                  "only160263-all-leading-periods-offset",
                                  "lose136257-all-leading-periods-start",
                                  "lose136257-all-leading-periods-offset",
                                  "lose136263-all-leading-periods-start",
                                  "lose136263-all-leading-periods-offset",
                                  "lose148257-all-leading-periods-start",
                                  "lose148257-all-leading-periods-offset",
                                  "lose148263-all-leading-periods-start",
                                  "lose148263-all-leading-periods-offset",
                                  "lose160257-all-leading-periods-start",
                                  "lose160257-all-leading-periods-offset",
                                  "lose160263-all-leading-periods-start",
                                  "lose160263-all-leading-periods-offset",
                                  "dual136257-all-leading-periods-start",
                                  "dual136257-all-leading-periods-offset",
                                  "dual136263-all-leading-periods-start",
                                  "dual136263-all-leading-periods-offset",
                                  "dual148257-all-leading-periods-start",
                                  "dual148257-all-leading-periods-offset",
                                  "dual148263-all-leading-periods-start",
                                  "dual148263-all-leading-periods-offset",
                                  "dual160257-all-leading-periods-start",
                                  "dual160257-all-leading-periods-offset",
                                  "dual160263-all-leading-periods-start",
                                  "dual160263-all-leading-periods-offset",
                                  "zero136257-all-leading-periods-start",
                                  "zero136257-all-leading-periods-offset",
                                  "zero136263-all-leading-periods-start",
                                  "zero136263-all-leading-periods-offset",
                                  "zero148257-all-leading-periods-start",
                                  "zero148257-all-leading-periods-offset",
                                  "zero148263-all-leading-periods-start",
                                  "zero148263-all-leading-periods-offset",
                                  "zero160257-all-leading-periods-start",
                                  "zero160257-all-leading-periods-offset",
                                  "zero160263-all-leading-periods-start",
                                  "zero160263-all-leading-periods-offset",
                                  "sweep136257-all-leading-periods-start",
                                  "sweep136257-all-leading-periods-offset",
                                  "sweep136263-all-leading-periods-start",
                                  "sweep136263-all-leading-periods-offset",
                                  "sweep148257-all-leading-periods-start",
                                  "sweep148257-all-leading-periods-offset",
                                  "sweep148263-all-leading-periods-start",
                                  "sweep148263-all-leading-periods-offset",
                                  "sweep160257-all-leading-periods-start",
                                  "sweep160257-all-leading-periods-offset",
                                  "sweep160263-all-leading-periods-start",
                                  "sweep160263-all-leading-periods-offset",
                                  "share136257-all-leading-periods-start",
                                  "share136257-all-leading-periods-offset",
                                  "share136263-all-leading-periods-start",
                                  "share136263-all-leading-periods-offset",
                                  "share148257-all-leading-periods-start",
                                  "share148257-all-leading-periods-offset",
                                  "share148263-all-leading-periods-start",
                                  "share148263-all-leading-periods-offset",
                                  "share160257-all-leading-periods-start",
                                  "share160257-all-leading-periods-offset",
                                  "share160263-all-leading-periods-start",
                                  "share160263-all-leading-periods-offset",
                                  "miss136257-all-leading-periods-start",
                                  "miss136257-all-leading-periods-offset",
                                  "miss136263-all-leading-periods-start",
                                  "miss136263-all-leading-periods-offset",
                                  "miss148257-all-leading-periods-start",
                                  "miss148257-all-leading-periods-offset",
                                  "miss148263-all-leading-periods-start",
                                  "miss148263-all-leading-periods-offset",
                                  "miss160257-all-leading-periods-start",
                                  "miss160257-all-leading-periods-offset",
                                  "miss160263-all-leading-periods-start",
                                  "miss160263-all-leading-periods-offset",
                                  "agree136257-all-leading-periods-start",
                                  "agree136257-all-leading-periods-offset",
                                  "agree136263-all-leading-periods-start",
                                  "agree136263-all-leading-periods-offset",
                                  "agree148257-all-leading-periods-start",
                                  "agree148257-all-leading-periods-offset",
                                  "agree148263-all-leading-periods-start",
                                  "agree148263-all-leading-periods-offset",
                                  "agree160257-all-leading-periods-start",
                                  "agree160257-all-leading-periods-offset",
                                  "agree160263-all-leading-periods-start",
                                  "agree160263-all-leading-periods-offset",
                                  "absent136257-all-leading-periods-start",
                                  "absent136257-all-leading-periods-offset",
                                  "absent136263-all-leading-periods-start",
                                  "absent136263-all-leading-periods-offset",
                                  "absent148257-all-leading-periods-start",
                                  "absent148257-all-leading-periods-offset",
                                  "absent148263-all-leading-periods-start",
                                  "absent148263-all-leading-periods-offset",
                                  "absent160257-all-leading-periods-start",
                                  "absent160257-all-leading-periods-offset",
                                  "absent160263-all-leading-periods-start",
                                  "absent160263-all-leading-periods-offset",
                                  "clean136257-all-leading-periods-start",
                                  "clean136257-all-leading-periods-offset",
                                  "clean136263-all-leading-periods-start",
                                  "clean136263-all-leading-periods-offset",
                                  "clean148257-all-leading-periods-start",
                                  "clean148257-all-leading-periods-offset",
                                  "clean148263-all-leading-periods-start",
                                  "clean148263-all-leading-periods-offset",
                                  "clean160257-all-leading-periods-start",
                                  "clean160257-all-leading-periods-offset",
                                  "clean160263-all-leading-periods-start",
                                  "clean160263-all-leading-periods-offset",
                                  "other136257-all-leading-periods-start",
                                  "other136257-all-leading-periods-offset",
                                  "other136263-all-leading-periods-start",
                                  "other136263-all-leading-periods-offset",
                                  "other148257-all-leading-periods-start",
                                  "other148257-all-leading-periods-offset",
                                  "other148263-all-leading-periods-start",
                                  "other148263-all-leading-periods-offset",
                                  "other160257-all-leading-periods-start",
                                  "other160257-all-leading-periods-offset",
                                  "other160263-all-leading-periods-start",
                                  "other160263-all-leading-periods-offset",
                                  "splitmatch136257-all-leading-periods-start",
                                  "splitmatch136257-all-leading-periods-offset",
                                  "splitmatch136263-all-leading-periods-start",
                                  "splitmatch136263-all-leading-periods-offset",
                                  "splitmatch148257-all-leading-periods-start",
                                  "splitmatch148257-all-leading-periods-offset",
                                  "splitmatch148263-all-leading-periods-start",
                                  "splitmatch148263-all-leading-periods-offset",
                                  "splitmatch160257-all-leading-periods-start",
                                  "splitmatch160257-all-leading-periods-offset",
                                  "splitmatch160263-all-leading-periods-start",
                                  "splitmatch160263-all-leading-periods-offset",
                                  "splitmiss136257-all-leading-periods-start",
                                  "splitmiss136257-all-leading-periods-offset",
                                  "splitmiss136263-all-leading-periods-start",
                                  "splitmiss136263-all-leading-periods-offset",
                                  "splitmiss148257-all-leading-periods-start",
                                  "splitmiss148257-all-leading-periods-offset",
                                  "splitmiss148263-all-leading-periods-start",
                                  "splitmiss148263-all-leading-periods-offset",
                                  "splitmiss160257-all-leading-periods-start",
                                  "splitmiss160257-all-leading-periods-offset",
                                  "splitmiss160263-all-leading-periods-start",
                                  "splitmiss160263-all-leading-periods-offset",
                                  "neutralmatchmatchmatch257-all-leading-periods-start",
                                  "neutralmatchmatchmatch257-all-leading-periods-offset",
                                  "neutralmatchmatchmatch263-all-leading-periods-start",
                                  "neutralmatchmatchmatch263-all-leading-periods-offset",
                                  "neutralmatchmatchmiss257-all-leading-periods-start",
                                  "neutralmatchmatchmiss257-all-leading-periods-offset",
                                  "neutralmatchmatchmiss263-all-leading-periods-start",
                                  "neutralmatchmatchmiss263-all-leading-periods-offset",
                                  "neutralmatchmissmatch257-all-leading-periods-start",
                                  "neutralmatchmissmatch257-all-leading-periods-offset",
                                  "neutralmatchmissmatch263-all-leading-periods-start",
                                  "neutralmatchmissmatch263-all-leading-periods-offset",
                                  "neutralmatchmissmiss257-all-leading-periods-start",
                                  "neutralmatchmissmiss257-all-leading-periods-offset",
                                  "neutralmatchmissmiss263-all-leading-periods-start",
                                  "neutralmatchmissmiss263-all-leading-periods-offset",
                                  "neutralmissmatchmatch257-all-leading-periods-start",
                                  "neutralmissmatchmatch257-all-leading-periods-offset",
                                  "neutralmissmatchmatch263-all-leading-periods-start",
                                  "neutralmissmatchmatch263-all-leading-periods-offset",
                                  "neutralmissmatchmiss257-all-leading-periods-start",
                                  "neutralmissmatchmiss257-all-leading-periods-offset",
                                  "neutralmissmatchmiss263-all-leading-periods-start",
                                  "neutralmissmatchmiss263-all-leading-periods-offset",
                                  "neutralmissmissmatch257-all-leading-periods-start",
                                  "neutralmissmissmatch257-all-leading-periods-offset",
                                  "neutralmissmissmatch263-all-leading-periods-start",
                                  "neutralmissmissmatch263-all-leading-periods-offset",
                                  "neutralmissmissmiss257-all-leading-periods-start",
                                  "neutralmissmissmiss257-all-leading-periods-offset",
                                  "neutralmissmissmiss263-all-leading-periods-start",
                                  "neutralmissmissmiss263-all-leading-periods-offset",
                                  "positiveearlyearlyearly257-all-leading-periods-start",
                                  "positiveearlyearlyearly257-all-leading-periods-offset",
                                  "positiveearlyearlyearly263-all-leading-periods-start",
                                  "positiveearlyearlyearly263-all-leading-periods-offset",
                                  "positiveearlyearlylate257-all-leading-periods-start",
                                  "positiveearlyearlylate257-all-leading-periods-offset",
                                  "positiveearlyearlylate263-all-leading-periods-start",
                                  "positiveearlyearlylate263-all-leading-periods-offset",
                                  "positiveearlyearlymatch257-all-leading-periods-start",
                                  "positiveearlyearlymatch257-all-leading-periods-offset",
                                  "positiveearlyearlymatch263-all-leading-periods-start",
                                  "positiveearlyearlymatch263-all-leading-periods-offset",
                                  "positiveearlyearlymiss257-all-leading-periods-start",
                                  "positiveearlyearlymiss257-all-leading-periods-offset",
                                  "positiveearlyearlymiss263-all-leading-periods-start",
                                  "positiveearlyearlymiss263-all-leading-periods-offset",
                                  "positiveearlylateearly257-all-leading-periods-start",
                                  "positiveearlylateearly257-all-leading-periods-offset",
                                  "positiveearlylateearly263-all-leading-periods-start",
                                  "positiveearlylateearly263-all-leading-periods-offset",
                                  "positiveearlymatchearly257-all-leading-periods-start",
                                  "positiveearlymatchearly257-all-leading-periods-offset",
                                  "positiveearlymatchearly263-all-leading-periods-start",
                                  "positiveearlymatchearly263-all-leading-periods-offset",
                                  "positiveearlymatchmatch257-all-leading-periods-start",
                                  "positiveearlymatchmatch257-all-leading-periods-offset",
                                  "positiveearlymatchmatch263-all-leading-periods-start",
                                  "positiveearlymatchmatch263-all-leading-periods-offset",
                                  "positiveearlymatchmiss257-all-leading-periods-start",
                                  "positiveearlymatchmiss257-all-leading-periods-offset",
                                  "positiveearlymatchmiss263-all-leading-periods-start",
                                  "positiveearlymatchmiss263-all-leading-periods-offset",
                                  "positiveearlymissearly257-all-leading-periods-start",
                                  "positiveearlymissearly257-all-leading-periods-offset",
                                  "positiveearlymissearly263-all-leading-periods-start",
                                  "positiveearlymissearly263-all-leading-periods-offset",
                                  "positiveearlymissmatch257-all-leading-periods-start",
                                  "positiveearlymissmatch257-all-leading-periods-offset",
                                  "positiveearlymissmatch263-all-leading-periods-start",
                                  "positiveearlymissmatch263-all-leading-periods-offset",
                                  "positiveearlymissmiss257-all-leading-periods-start",
                                  "positiveearlymissmiss257-all-leading-periods-offset",
                                  "positiveearlymissmiss263-all-leading-periods-start",
                                  "positiveearlymissmiss263-all-leading-periods-offset",
                                  "positivelateearlyearly257-all-leading-periods-start",
                                  "positivelateearlyearly257-all-leading-periods-offset",
                                  "positivelateearlyearly263-all-leading-periods-start",
                                  "positivelateearlyearly263-all-leading-periods-offset",
                                  "positivematchearlyearly257-all-leading-periods-start",
                                  "positivematchearlyearly257-all-leading-periods-offset",
                                  "positivematchearlyearly263-all-leading-periods-start",
                                  "positivematchearlyearly263-all-leading-periods-offset",
                                  "positivematchearlymatch257-all-leading-periods-start",
                                  "positivematchearlymatch257-all-leading-periods-offset",
                                  "positivematchearlymatch263-all-leading-periods-start",
                                  "positivematchearlymatch263-all-leading-periods-offset",
                                  "positivematchearlymiss257-all-leading-periods-start",
                                  "positivematchearlymiss257-all-leading-periods-offset",
                                  "positivematchearlymiss263-all-leading-periods-start",
                                  "positivematchearlymiss263-all-leading-periods-offset",
                                  "positivematchmatchearly257-all-leading-periods-start",
                                  "positivematchmatchearly257-all-leading-periods-offset",
                                  "positivematchmatchearly263-all-leading-periods-start",
                                  "positivematchmatchearly263-all-leading-periods-offset",
                                  "positivematchmissearly257-all-leading-periods-start",
                                  "positivematchmissearly257-all-leading-periods-offset",
                                  "positivematchmissearly263-all-leading-periods-start",
                                  "positivematchmissearly263-all-leading-periods-offset",
                                  "positivemissearlyearly257-all-leading-periods-start",
                                  "positivemissearlyearly257-all-leading-periods-offset",
                                  "positivemissearlyearly263-all-leading-periods-start",
                                  "positivemissearlyearly263-all-leading-periods-offset",
                                  "positivemissearlymatch257-all-leading-periods-start",
                                  "positivemissearlymatch257-all-leading-periods-offset",
                                  "positivemissearlymatch263-all-leading-periods-start",
                                  "positivemissearlymatch263-all-leading-periods-offset",
                                  "positivemissearlymiss257-all-leading-periods-start",
                                  "positivemissearlymiss257-all-leading-periods-offset",
                                  "positivemissearlymiss263-all-leading-periods-start",
                                  "positivemissearlymiss263-all-leading-periods-offset",
                                  "positivemissmatchearly257-all-leading-periods-start",
                                  "positivemissmatchearly257-all-leading-periods-offset",
                                  "positivemissmatchearly263-all-leading-periods-start",
                                  "positivemissmatchearly263-all-leading-periods-offset",
                                  "positivemissmissearly257-all-leading-periods-start",
                                  "positivemissmissearly257-all-leading-periods-offset",
                                  "positivemissmissearly263-all-leading-periods-start",
                                  "positivemissmissearly263-all-leading-periods-offset",
                                  "rescuematchmatch257-all-leading-periods-start",
                                  "rescuematchmatch257-all-leading-periods-offset",
                                  "rescuematchmatch263-all-leading-periods-start",
                                  "rescuematchmatch263-all-leading-periods-offset",
                                  "rescuematchmiss257-all-leading-periods-start",
                                  "rescuematchmiss257-all-leading-periods-offset",
                                  "rescuematchmiss263-all-leading-periods-start",
                                  "rescuematchmiss263-all-leading-periods-offset",
                                  "rescuemissmatch257-all-leading-periods-start",
                                  "rescuemissmatch257-all-leading-periods-offset",
                                  "rescuemissmatch263-all-leading-periods-start",
                                  "rescuemissmatch263-all-leading-periods-offset",
                                  "rescuemissmiss257-all-leading-periods-start",
                                  "rescuemissmiss257-all-leading-periods-offset",
                                  "rescuemissmiss263-all-leading-periods-start",
                                  "rescuemissmiss263-all-leading-periods-offset",
                                  "decisionmatch257-all-leading-periods-start",
                                  "decisionmatch257-all-leading-periods-offset",
                                  "decisionmatch263-all-leading-periods-start",
                                  "decisionmatch263-all-leading-periods-offset",
                                  "decisionmiss257-all-leading-periods-start",
                                  "decisionmiss257-all-leading-periods-offset",
                                  "decisionmiss263-all-leading-periods-start",
                                  "decisionmiss263-all-leading-periods-offset",
                                  "extramatch257-all-leading-periods-start",
                                  "extramatch257-all-leading-periods-offset",
                                  "extramatch263-all-leading-periods-start",
                                  "extramatch263-all-leading-periods-offset",
                                  "extramiss257-all-leading-periods-start",
                                  "extramiss257-all-leading-periods-offset",
                                  "extramiss263-all-leading-periods-start",
                                  "extramiss263-all-leading-periods-offset",
                                  "witnessmatchmatch257-all-leading-periods-start",
                                  "witnessmatchmatch257-all-leading-periods-offset",
                                  "witnessmatchmatch263-all-leading-periods-start",
                                  "witnessmatchmatch263-all-leading-periods-offset",
                                  "witnessmatchmiss257-all-leading-periods-start",
                                  "witnessmatchmiss257-all-leading-periods-offset",
                                  "witnessmatchmiss263-all-leading-periods-start",
                                  "witnessmatchmiss263-all-leading-periods-offset",
                                  "witnessmissmatch257-all-leading-periods-start",
                                  "witnessmissmatch257-all-leading-periods-offset",
                                  "witnessmissmatch263-all-leading-periods-start",
                                  "witnessmissmatch263-all-leading-periods-offset",
                                  "witnessmissmiss257-all-leading-periods-start",
                                  "witnessmissmiss257-all-leading-periods-offset",
                                  "witnessmissmiss263-all-leading-periods-start",
                                  "witnessmissmiss263-all-leading-periods-offset",
                                  "laterrivalmatchmatch257-all-leading-periods-start",
                                  "laterrivalmatchmatch257-all-leading-periods-offset",
                                  "laterrivalmatchmatch263-all-leading-periods-start",
                                  "laterrivalmatchmatch263-all-leading-periods-offset",
                                  "laterrivalmatchmiss257-all-leading-periods-start",
                                  "laterrivalmatchmiss257-all-leading-periods-offset",
                                  "laterrivalmatchmiss263-all-leading-periods-start",
                                  "laterrivalmatchmiss263-all-leading-periods-offset",
                                  "laterrivalmissmatch257-all-leading-periods-start",
                                  "laterrivalmissmatch257-all-leading-periods-offset",
                                  "laterrivalmissmatch263-all-leading-periods-start",
                                  "laterrivalmissmatch263-all-leading-periods-offset",
                                  "laterrivalmissmiss257-all-leading-periods-start",
                                  "laterrivalmissmiss257-all-leading-periods-offset",
                                  "laterrivalmissmiss263-all-leading-periods-start",
                                  "laterrivalmissmiss263-all-leading-periods-offset",
                                  "fittinglatermatchmatch257-all-leading-periods-start",
                                  "fittinglatermatchmatch257-all-leading-periods-offset",
                                  "fittinglatermatchmatch263-all-leading-periods-start",
                                  "fittinglatermatchmatch263-all-leading-periods-offset",
                                  "fittinglatermatchmiss257-all-leading-periods-start",
                                  "fittinglatermatchmiss257-all-leading-periods-offset",
                                  "fittinglatermatchmiss263-all-leading-periods-start",
                                  "fittinglatermatchmiss263-all-leading-periods-offset",
                                  "fittinglatermissmatch257-all-leading-periods-start",
                                  "fittinglatermissmatch257-all-leading-periods-offset",
                                  "fittinglatermissmatch263-all-leading-periods-start",
                                  "fittinglatermissmatch263-all-leading-periods-offset",
                                  "fittinglatermissmiss257-all-leading-periods-start",
                                  "fittinglatermissmiss257-all-leading-periods-offset",
                                  "fittinglatermissmiss263-all-leading-periods-start",
                                  "fittinglatermissmiss263-all-leading-periods-offset",
                                  "laterdecisionmatch257-all-leading-periods-start",
                                  "laterdecisionmatch257-all-leading-periods-offset",
                                  "laterdecisionmatch263-all-leading-periods-start",
                                  "laterdecisionmatch263-all-leading-periods-offset",
                                  "laterdecisionmiss257-all-leading-periods-start",
                                  "laterdecisionmiss257-all-leading-periods-offset",
                                  "laterdecisionmiss263-all-leading-periods-start",
                                  "laterdecisionmiss263-all-leading-periods-offset",
                                  "laterextramatch257-all-leading-periods-start",
                                  "laterextramatch257-all-leading-periods-offset",
                                  "laterextramatch263-all-leading-periods-start",
                                  "laterextramatch263-all-leading-periods-offset",
                                  "laterextramiss257-all-leading-periods-start",
                                  "laterextramiss257-all-leading-periods-offset",
                                  "laterextramiss263-all-leading-periods-start",
                                  "laterextramiss263-all-leading-periods-offset",
                                  "agreedrivalmatchmatch257-all-leading-periods-start",
                                  "agreedrivalmatchmatch257-all-leading-periods-offset",
                                  "agreedrivalmatchmatch263-all-leading-periods-start",
                                  "agreedrivalmatchmatch263-all-leading-periods-offset",
                                  "agreedrivalmatchmiss257-all-leading-periods-start",
                                  "agreedrivalmatchmiss257-all-leading-periods-offset",
                                  "agreedrivalmatchmiss263-all-leading-periods-start",
                                  "agreedrivalmatchmiss263-all-leading-periods-offset",
                                  "agreedrivalmissmatch257-all-leading-periods-start",
                                  "agreedrivalmissmatch257-all-leading-periods-offset",
                                  "agreedrivalmissmatch263-all-leading-periods-start",
                                  "agreedrivalmissmatch263-all-leading-periods-offset",
                                  "agreedrivalmissmiss257-all-leading-periods-start",
                                  "agreedrivalmissmiss257-all-leading-periods-offset",
                                  "agreedrivalmissmiss263-all-leading-periods-start",
                                  "agreedrivalmissmiss263-all-leading-periods-offset",
                                  "shortoverlap307257-all-leading-periods-start",
                                  "shortoverlap307257-all-leading-periods-offset",
                                  "shortoverlap307263-all-leading-periods-start",
                                  "shortoverlap307263-all-leading-periods-offset",
                                  "shortoverlap311257-all-leading-periods-start",
                                  "shortoverlap311257-all-leading-periods-offset",
                                  "shortoverlap311263-all-leading-periods-start",
                                  "shortoverlap311263-all-leading-periods-offset",
                                  "shortoverlap315257-all-leading-periods-start",
                                  "shortoverlap315257-all-leading-periods-offset",
                                  "shortoverlap315263-all-leading-periods-start",
                                  "shortoverlap315263-all-leading-periods-offset",
                                  "shortoverlap319257-all-leading-periods-start",
                                  "shortoverlap319257-all-leading-periods-offset",
                                  "shortoverlap319263-all-leading-periods-start",
                                  "shortoverlap319263-all-leading-periods-offset",
                                  "shortdeciding320257-all-leading-periods-start",
                                  "shortdeciding320257-all-leading-periods-offset",
                                  "shortdeciding320263-all-leading-periods-start",
                                  "shortdeciding320263-all-leading-periods-offset",
                                  "shortdeciding321257-all-leading-periods-start",
                                  "shortdeciding321257-all-leading-periods-offset",
                                  "shortdeciding321263-all-leading-periods-start",
                                  "shortdeciding321263-all-leading-periods-offset",
                                  "shortdeciding322257-all-leading-periods-start",
                                  "shortdeciding322257-all-leading-periods-offset",
                                  "shortdeciding322263-all-leading-periods-start",
                                  "shortdeciding322263-all-leading-periods-offset",
                                  "shortdeciding323257-all-leading-periods-start",
                                  "shortdeciding323257-all-leading-periods-offset",
                                  "shortdeciding323263-all-leading-periods-start",
                                  "shortdeciding323263-all-leading-periods-offset",
                                  "shortscan471257-all-leading-periods-start",
                                  "shortscan471257-all-leading-periods-offset",
                                  "shortscan471263-all-leading-periods-start",
                                  "shortscan471263-all-leading-periods-offset",
                                  "shortscan472257-all-leading-periods-start",
                                  "shortscan472257-all-leading-periods-offset",
                                  "shortscan472263-all-leading-periods-start",
                                  "shortscan472263-all-leading-periods-offset",
                                  "shortscan473257-all-leading-periods-start",
                                  "shortscan473257-all-leading-periods-offset",
                                  "shortscan473263-all-leading-periods-start",
                                  "shortscan473263-all-leading-periods-offset",
                                  "shortscan475257-all-leading-periods-start",
                                  "shortscan475257-all-leading-periods-offset",
                                  "shortscan475263-all-leading-periods-start",
                                  "shortscan475263-all-leading-periods-offset",
                                  "shortscanextend474257-all-leading-periods-start",
                                  "shortscanextend474257-all-leading-periods-offset",
                                  "shortscanextend474263-all-leading-periods-start",
                                  "shortscanextend474263-all-leading-periods-offset",
                                  "shortscanextend480257-all-leading-periods-start",
                                  "shortscanextend480257-all-leading-periods-offset",
                                  "shortscanextend480263-all-leading-periods-start",
                                  "shortscanextend480263-all-leading-periods-offset",
                                  "shortscanextend486257-all-leading-periods-start",
                                  "shortscanextend486257-all-leading-periods-offset",
                                  "shortscanextend486263-all-leading-periods-start",
                                  "shortscanextend486263-all-leading-periods-offset",
                                  "shortscanextend490257-all-leading-periods-start",
                                  "shortscanextend490257-all-leading-periods-offset",
                                  "shortscanextend490263-all-leading-periods-start",
                                  "shortscanextend490263-all-leading-periods-offset",
                                  "shortscancontinue496257-all-leading-periods-start",
                                  "shortscancontinue496257-all-leading-periods-offset",
                                  "shortscancontinue496263-all-leading-periods-start",
                                  "shortscancontinue496263-all-leading-periods-offset",
                                  "shortscancontinue498257-all-leading-periods-start",
                                  "shortscancontinue498257-all-leading-periods-offset",
                                  "shortscancontinue498263-all-leading-periods-start",
                                  "shortscancontinue498263-all-leading-periods-offset",
                                  "shortscancontinue502257-all-leading-periods-start",
                                  "shortscancontinue502257-all-leading-periods-offset",
                                  "shortscancontinue502263-all-leading-periods-start",
                                  "shortscancontinue502263-all-leading-periods-offset",
                                  "shortscancontinue503257-all-leading-periods-start",
                                  "shortscancontinue503257-all-leading-periods-offset",
                                  "shortscancontinue503263-all-leading-periods-start",
                                  "shortscancontinue503263-all-leading-periods-offset",
                                  "ambiguouslater399257-all-leading-periods-start",
                                  "ambiguouslater399257-all-leading-periods-offset",
                                  "ambiguouslater399263-all-leading-periods-start",
                                  "ambiguouslater399263-all-leading-periods-offset",
                                  "ambiguouslater411257-all-leading-periods-start",
                                  "ambiguouslater411257-all-leading-periods-offset",
                                  "ambiguouslater411263-all-leading-periods-start",
                                  "ambiguouslater411263-all-leading-periods-offset",
                                  "ambiguouslater423257-all-leading-periods-start",
                                  "ambiguouslater423257-all-leading-periods-offset",
                                  "ambiguouslater423263-all-leading-periods-start",
                                  "ambiguouslater423263-all-leading-periods-offset",
                                  "ambiguouslater435257-all-leading-periods-start",
                                  "ambiguouslater435257-all-leading-periods-offset",
                                  "ambiguouslater435263-all-leading-periods-start",
                                  "ambiguouslater435263-all-leading-periods-offset",
                                  "longbehindshort399257-97",
                                  "longbehindshort399257-128",
                                  "longbehindshort399263-97",
                                  "longbehindshort399263-128",
                                  "longbehindshort411257-97",
                                  "longbehindshort411257-128",
                                  "longbehindshort411263-97",
                                  "longbehindshort411263-128",
                                  "longbehindshort423257-97",
                                  "longbehindshort423257-128",
                                  "longbehindshort423263-97",
                                  "longbehindshort423263-128",
                                  "longbehindshort435257-97",
                                  "longbehindshort435257-128",
                                  "longbehindshort435263-97",
                                  "longbehindshort435263-128",
                                  "shortseedmismatch3990-start", "shortseedmismatch3990-offset",
                                  "shortseedmismatch3991-start", "shortseedmismatch3991-offset",
                                  "shortseedmismatch4010-start", "shortseedmismatch4010-offset",
                                  "shortseedmismatch4011-start", "shortseedmismatch4011-offset",
                                  "shortseedmismatch4230-start", "shortseedmismatch4230-offset",
                                  "shortseedmismatch4231-start", "shortseedmismatch4231-offset",
                                  "shortseedmismatch4350-start", "shortseedmismatch4350-offset",
                                  "shortseedmismatch4351-start", "shortseedmismatch4351-offset",
                                  "alignedseed4992550-incomplete", "alignedseed4992551-incomplete",
                                  "alignedseed4992560-incomplete", "alignedseed4992561-incomplete",
                                  "alignedseed5032550-incomplete", "alignedseed5032551-incomplete",
                                  "alignedseed5032560-incomplete", "alignedseed5032561-incomplete",
                                  "alignedseed5072550-incomplete", "alignedseed5072551-incomplete",
                                  "alignedseed5072560-incomplete", "alignedseed5072561-incomplete",
                                  "alignedseed5092550-incomplete", "alignedseed5092551-incomplete",
                                  "alignedseed5092560-incomplete", "alignedseed5092561-incomplete",
                                  "budgetaligned5102550-start", "budgetaligned5102550-offset",
                                  "budgetaligned5102551-start", "budgetaligned5102551-offset",
                                  "budgetaligned5112550-start", "budgetaligned5112550-offset",
                                  "budgetaligned5112551-start", "budgetaligned5112551-offset",
                                  "budgetaligned5122550-start", "budgetaligned5122550-offset",
                                  "budgetaligned5122551-start", "budgetaligned5122551-offset",
                                  "budgetaligned5122560-start", "budgetaligned5122560-offset",
                                  "budgetaligned5122561-start", "budgetaligned5122561-offset",
                                  "heldlongbudget317257-start", "heldlongbudget317257-offset",
                                  "heldlongbudget317263-start", "heldlongbudget317263-offset",
                                  "heldlongbudget329257-start", "heldlongbudget329257-offset",
                                  "heldlongbudget329263-start", "heldlongbudget329263-offset",
                                  "heldlongbudget343257-start", "heldlongbudget343257-offset",
                                  "heldlongbudget343263-start", "heldlongbudget343263-offset",
                                  "heldlongbudget359257-start", "heldlongbudget359257-offset",
                                  "heldlongbudget359263-start", "heldlongbudget359263-offset",
                                  "compactheldbudget280257-start", "compactheldbudget280257-offset",
                                  "compactheldbudget280263-start", "compactheldbudget280263-offset",
                                  "compactheldbudget284257-start", "compactheldbudget284257-offset",
                                  "compactheldbudget284263-start", "compactheldbudget284263-offset",
                                  "compactheldbudget290257-start", "compactheldbudget290257-offset",
                                  "compactheldbudget290263-start", "compactheldbudget290263-offset",
                                  "compactheldbudget294257-start", "compactheldbudget294257-offset",
                                  "compactheldbudget294263-start", "compactheldbudget294263-offset",
                                  "compactrivalbudget280257-start", "compactrivalbudget280257-offset",
                                  "compactrivalbudget280263-start", "compactrivalbudget280263-offset",
                                  "compactrivalbudget284257-start", "compactrivalbudget284257-offset",
                                  "compactrivalbudget284263-start", "compactrivalbudget284263-offset",
                                  "compactrivalbudget290257-start", "compactrivalbudget290257-offset",
                                  "compactrivalbudget290263-start", "compactrivalbudget290263-offset",
                                  "compactrivalbudget294257-start", "compactrivalbudget294257-offset",
                                  "compactrivalbudget294263-start", "compactrivalbudget294263-offset",
                                  "compactanchorbudget280257-start", "compactanchorbudget280257-offset",
                                  "compactanchorbudget280263-start", "compactanchorbudget280263-offset",
                                  "compactanchorbudget284257-start", "compactanchorbudget284257-offset",
                                  "compactanchorbudget284263-start", "compactanchorbudget284263-offset",
                                  "compactanchorbudget290257-start", "compactanchorbudget290257-offset",
                                  "compactanchorbudget290263-start", "compactanchorbudget290263-offset",
                                  "compactanchorbudget294257-start", "compactanchorbudget294257-offset",
                                  "compactanchorbudget294263-start", "compactanchorbudget294263-offset",
                                  "compactbothmiss280257-start", "compactbothmiss280257-offset",
                                  "compactbothmiss280263-start", "compactbothmiss280263-offset",
                                  "compactbothmiss284257-start", "compactbothmiss284257-offset",
                                  "compactbothmiss284263-start", "compactbothmiss284263-offset",
                                  "compactbothmiss290257-start", "compactbothmiss290257-offset",
                                  "compactbothmiss290263-start", "compactbothmiss290263-offset",
                                  "compactbothmiss294257-start", "compactbothmiss294257-offset",
                                  "compactbothmiss294263-start", "compactbothmiss294263-offset",
                                  "compactsoleheld280257-start", "compactsoleheld280257-offset",
                                  "compactsoleheld280263-start", "compactsoleheld280263-offset",
                                  "compactsoleheld284257-start", "compactsoleheld284257-offset",
                                  "compactsoleheld284263-start", "compactsoleheld284263-offset",
                                  "compactsoleheld290257-start", "compactsoleheld290257-offset",
                                  "compactsoleheld290263-start", "compactsoleheld290263-offset",
                                  "compactsoleheld294257-start", "compactsoleheld294257-offset",
                                  "compactsoleheld294263-start", "compactsoleheld294263-offset",
                                  "compactthirdtie289257-start", "compactthirdtie289257-offset",
                                  "compactthirdtie289263-start", "compactthirdtie289263-offset",
                                  "compactthirdtie290257-start", "compactthirdtie290257-offset",
                                  "compactthirdtie290263-start", "compactthirdtie290263-offset",
                                  "compactthirdtie292257-start", "compactthirdtie292257-offset",
                                  "compactthirdtie292263-start", "compactthirdtie292263-offset",
                                  "compactthirdtie294257-start", "compactthirdtie294257-offset",
                                  "compactthirdtie294263-start", "compactthirdtie294263-offset",
                                  "compactthirdheld289257-start", "compactthirdheld289257-offset",
                                  "compactthirdheld289263-start", "compactthirdheld289263-offset",
                                  "compactthirdheld290257-start", "compactthirdheld290257-offset",
                                  "compactthirdheld290263-start", "compactthirdheld290263-offset",
                                  "compactthirdheld292257-start", "compactthirdheld292257-offset",
                                  "compactthirdheld292263-start", "compactthirdheld292263-offset",
                                  "compactthirdheld294257-start", "compactthirdheld294257-offset",
                                  "compactthirdheld294263-start", "compactthirdheld294263-offset",
                                  "compactthirdearly285257-start", "compactthirdearly285257-offset",
                                  "compactthirdearly285263-start", "compactthirdearly285263-offset",
                                  "compactthirdearly286257-start", "compactthirdearly286257-offset",
                                  "compactthirdearly286263-start", "compactthirdearly286263-offset",
                                  "compactthirdearly287257-start", "compactthirdearly287257-offset",
                                  "compactthirdearly287263-start", "compactthirdearly287263-offset",
                                  "compactthirdearly288257-start", "compactthirdearly288257-offset",
                                  "compactthirdearly288263-start", "compactthirdearly288263-offset",
                                  "cycle97-seed-prefix-one", "cycle128-seed-prefix-one",
                                  "cycle97-seed-prefix-two", "cycle128-seed-prefix-two",
                                  "cycle97-three-split", "cycle128-three-split",
                                  "cycle97-dense", "cycle128-dense")
                for workload in workloads:
                    records = periodic_records(table, seed, p, workload)
                    batch = b"".join(certificate(identity, rows) for rows in records)
                    assert replay(table, batch, 16, p, affine, layout=WIDE)
                    path.write_bytes(batch)
                    assert all(reader(table, path, 16, p) for reader in file_readers)
                    assert verify_batch_file(table, path, 16, p)
                    if workload != "unique":
                        # Change a result in the last block of the last record,
                        # beyond any verified reference or discovery prefix.
                        left, right, result = records[-1][-1]
                        wrong = batch[:-ROW.size] + ROW.pack(left, right, 1 if result != 1 else 2)
                        KERNELS["compare"]((packed, *fixture_readers), table, wrong, 16, p, False, WIDE)
                    if not checks_only:
                        def verify_resident(table, _path, count, p):
                            return packed(table, batch, count, p)

                        timed = (verify_resident, verify_batch_file, *file_readers)
                        times, peaks = KERNELS["measure"](timed, table, path, p)
                        print(workload, p.bit_length(), seed, *(f"{t:.3f}" for t in times), *peaks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sanitize", action="store_true")
    parser.add_argument("--checks-only", action="store_true")
    parser.add_argument("--read-ahead", action="store_true")
    parser.add_argument("--timing-chunk-cap", type=int, default=0,
                        help="cap stream read requests at this many bytes during fixture timing")
    args = parser.parse_args()
    if not 0 <= args.timing_chunk_cap <= maxsize:
        parser.error("--timing-chunk-cap must be a nonnegative platform-sized integer")
    with TemporaryDirectory() as directory:
        packed, decoded, stream, *read_ahead = KERNELS["compile_checks"](
            directory, args.sanitize, WIDE, reciprocal=True, membership=True,
            exceptional_reciprocal=True, tangent_cache=True, row_policy="segment", stream=True,
            read_ahead=args.read_ahead,
        )
        run(directory, packed, decoded, stream, args.checks_only, read_ahead,
            timing_chunk_cap=args.timing_chunk_cap)
