"""Measure bounded streaming replay of local synthetic wide certificates."""

import argparse
from functools import partial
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


def periodic_records(table, seed, p, workload):
    kind, _, variant = workload.partition("-")
    if not variant:
        return KERNELS["record_batch"](table, seed, p, kind)

    cold_schedule = (0, 0, 0, 1) * 2 + (0, 1) * 4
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
                          for family in ("scan", "vote", "wide", "span", "full", "none")
                          for row in scan_windows for period in (257, 263)})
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
        extended_scan = kind.startswith("wide") or empty_extension
        full_overlap = kind.startswith("full")
        tied_extension = kind.startswith("span") or full_overlap
        scan_fixture = moving_witness or misleading_scan or extended_scan or tied_extension
        misleading_later = scan_fixture or kind.startswith(("reverse", "both", "neither"))
        mask_independent = kind.startswith("neither")
        copied_scan_windows = ()
        if scan_fixture:
            special_row = int(kind[4:7])
            copied_scan_windows = ((special_row,) if misleading_scan else
                                   tuple(row for row in scan_windows if row != special_row))
        scan_decoys = copied_scan_windows if misleading_scan or extended_scan or tied_extension else ()
        extended_decoy = max(scan_decoys) if tied_extension else None
        start_pattern = variant == "all-leading-periods-start"
        changes_per_record = 2 + int(mask_independent) + len(scan_decoys)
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
                    windows += (overlap * 7 // 8,)
                if kind.startswith("both"):
                    windows += (overlap * 13 // 16,)
                if scan_fixture:
                    windows += (overlap * 13 // 16, overlap * 11 // 16)
                    windows += copied_scan_windows
                for row in windows:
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
            changed_offset = overlap * 7 // 8 + (0 if start_pattern else 2)
        independent_offset = overlap * 13 // 16 + (0 if start_pattern else 2)
        decoy_shift = 0 if start_pattern else 2
        records = []
        for template in cold_schedule:
            record = (cycles[template] * 2)[:MAX_ROWS]
            changed_row = periods[template] + special_row + 4 if empty_extension else 0
            record[changed_row] = next(replacements)
            record[periods[template] + changed_offset] = next(replacements)
            if mask_independent:
                record[periods[template] + independent_offset] = next(replacements)
            shift = decoy_shift
            if tied_extension and periods[template] > periods[template ^ 1]:
                # Keep the valid change outside the overlapping rival window.
                shift = 2 if start_pattern else 3
            for row in scan_decoys:
                replacement = next(replacements)
                if full_overlap and row == extended_decoy and periods[template] > periods[template ^ 1]:
                    # The true-period change is inside the rival's ten-row copy.
                    spacing = periods[template] - periods[template ^ 1]
                    replacement = record[row + spacing + shift]
                record[periods[template] + row + shift] = replacement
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
            full_overlap = family.startswith("full")
            tied_scan = family.startswith("span") or full_overlap
            check_overlap = full_overlap or empty_extension
            extending_scan = extended_scan or tied_scan or empty_extension
            scan_fixture = moving_witness or misleading_scan or extending_scan
            unresolved_third = scan_fixture or family in ("both", "neither")
            conflicts = unresolved_third or family in ("conflict", "reverse")
            compare_rescue = conflicts or family == "masked"
            deciding = overlap * 13 // 16
            extra = overlap * 11 // 16
            last_window = deciding if family == "reverse" else rescue
            if unresolved_third:
                last_window = int(family[4:]) if scan_fixture else extra
            assert all(sum(all(matches(record, period, row) for row in late_windows)
                           for period in (257, 263)) == late_matches for record in records)
            assert all(sum(matches(record, period, witness) for period in (257, 263)) == witness_matches
                       for record in records)
            if compare_rescue:
                assert all(sum(matches(record, period, rescue) for period in (257, 263)) == 1
                           for record in records)
            if conflicts:
                assert all(matches(record, period, witness) != matches(record, period, rescue)
                           for record in records for period in (257, 263))
            if (family == "reverse" or unresolved_third) and not misleading_scan:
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
                extended_decoy = max(row for row in scan_windows if row != last_window)
                for record in records:
                    for period in (257, 263):
                        assert matches(record, period, extra)
                        early = matches(record, period, witness)
                        expected = set()
                        if early and not empty_extension:
                            expected = {last_window}
                        elif not early and tied_scan:
                            expected = {extended_decoy}
                        assert {row for row in scan_windows if matches(record, period, row, 8)} == expected
                        expected = {last_window} if early else set(scan_windows) - {last_window}
                        assert {row for row in scan_windows if matches(record, period, row)} == expected
                        if tied_scan:
                            expected = {last_window} if early else {extended_decoy} if full_overlap else set()
                            assert {row for row in scan_windows if matches(record, period, row, 10)} == expected
                        if check_overlap:
                            changes = overlap_changes(record, period)
                            assert changes == 4 if early else changes > 4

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
            if tied_scan and not full_overlap:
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

                first_extra = last_window + 4 if empty_extension else 0
                rival_extra = extended_decoy + 4 if empty_extension else 0
                for period, missing in ((first, {first_extra, short_decoy, extended_decoy, rescue}),
                                        (rival, {rival_extra, last_window, short_decoy + 4, witness})):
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
                changed_row = first + (last_window + 4 if empty_extension else rescue + (2 if pattern == "offset" else 0))
                left, right, result = invalid[changed_row]
                invalid[changed_row] = left, right, 1 if result != 1 else 2
                assert overlap_changes(invalid, first) == 4
                for record, valid in ((compatible, True), (incompatible, True), (invalid, False)):
                    if empty_extension:
                        for period in (first, rival):
                            expected = {last_window} if period == first else set(scan_windows) - {last_window}
                            assert {row for row in scan_windows if matches(record, period, row)} == expected
                            assert not any(matches(record, period, row, 8) for row in scan_windows)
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
                        for family in ("scan136", "scan148", "scan160"):
                            certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family=family)
                        for family in ("vote136", "vote148", "vote160"):
                            certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family=family)
                        for family in ("wide136", "wide148", "wide160"):
                            certify_overlapping_period_hints(byte_readers[-1], packed, table, p, family=family)
                        for family in ("span136", "span148", "span160", "full136", "full148", "full160",
                                       "none136", "none148", "none160"):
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
