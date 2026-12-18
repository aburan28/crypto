"""Reproduce the paired timing grid for the compact third-anchor study."""

import argparse
import ast
from collections import defaultdict
from ctypes import CDLL, POINTER, c_char_p, c_int, c_int64, c_size_t, c_uint, c_uint32, c_uint64, c_void_p
from fractions import Fraction
from functools import cache
from itertools import product
from math import isfinite
from os import fsencode
from pathlib import Path
from random import Random
import runpy
from statistics import median
from subprocess import run as run_command
from tempfile import TemporaryDirectory
from time import perf_counter_ns

CAPS = (0, 12378, 18558)
SEEDS = (133, 134, 135)
STREAMING = Path(__file__).with_name("wide-certificate-streaming.py")
KERNELS = STREAMING.with_name("native-packed-batches.py")
CAPPED_EXCLUSIONS = ("unique", "cycle97", "cycle128", "alternating", "fourth",
                     "half", "long", "refresh", "within")
STUDY_PREFIXES = {230: "compactsoleheld", 231: "compactthirdtie", 232: "compactthirdheld",
                  233: "compactthirdearly", 234: "compactthirdlatest", 235: "compactthirdboundary",
                  236: "compactthirdpartial", 237: "compactthirddisjoint", 238: "compactthirdshortersecond",
                  239: "compactthirdoverlap", 241: "compactthirdtwopartial", 242: "compactthirdabsentsecond",
                  243: "compactthirdasymmetric", 244: "compactthirdonecommon", 245: "compactthirdthreeoverlap",
                  246: "compactthirdzerochange", 247: "compactthirdonerow", 248: "compactthirdwarmzero",
                  249: "compactthirdwarmone", 250: "compactthirdwarmwindow", 251: "compactthirdwarmpartial",
                  252: "compactthirdwarmshifted", 253: "compactthirdwarmsingle", 254: "compactretainedprefix",
                  255: "compactretainedphasetie", 256: "compactretainedwindowtie",
                  258: "compactretainedfourrowtie", 259: "compactretainedjointtie",
                  260: "compactretainedthreewindowtie", 261: "compactretainedfourwindowtie",
                  262: "compactretainedfivewindowtie", 263: "compactretainedsixwindowtie",
                  264: "compactretainedtailrowtie", 265: "compactretainedfinalrowtie",
                  266: "compactretainedinteriortie", 268: "compactretainedthreephasetie"}
LATEST_WORKLOADS = tuple(f"{STUDY_PREFIXES[234]}{rows}{held}{winner}-{placement}"
                         for rows, held, winner, placement in
                         product(range(280, 285), (257, 263), (257, 263), ("start", "offset")))
BOUNDARY_WORKLOADS = tuple(f"{STUDY_PREFIXES[235]}279{held}{winner}-{placement}"
                           for held, winner, placement in product((257, 263), (257, 263), ("start", "offset")))
PARTIAL_SECOND_WORKLOADS = tuple(f"{STUDY_PREFIXES[236]}{rows}{held}{winner}-{placement}"
                                 for rows, held, winner, placement in
                                 product(range(276, 279), (257, 263), (257, 263), ("start", "offset")))
DISJOINT_WINDOW_WORKLOADS = tuple(f"{STUDY_PREFIXES[237]}{rows}{held}-{placement}"
                                  for rows, held, placement in
                                  product(range(273, 276), (257, 263), ("start", "offset")))
SHORTER_SECOND_WORKLOADS = tuple(f"{STUDY_PREFIXES[238]}272{held}-{placement}"
                                 for held, placement in product((257, 263), ("start", "offset")))
OVERLAPPING_WINDOW_WORKLOADS = tuple(f"{STUDY_PREFIXES[239]}271{held}-{placement}"
                                    for held, placement in product((257, 263), ("start", "offset")))
TWO_PARTIAL_WINDOW_WORKLOADS = tuple(f"{STUDY_PREFIXES[241]}270{held}-{placement}"
                                    for held, placement in product((257, 263), ("start", "offset")))
ABSENT_SECOND_WORKLOADS = tuple(f"{STUDY_PREFIXES[242]}269{held}-{placement}"
                               for held, placement in product((257, 263), ("start", "offset")))
ASYMMETRIC_BUDGET_WORKLOADS = tuple(f"{STUDY_PREFIXES[243]}268{held}-{placement}"
                                  for held, placement in product((257, 263), ("start", "offset")))
ONE_COMMON_WINDOW_WORKLOADS = tuple(f"{STUDY_PREFIXES[244]}267{held}-{placement}"
                                   for held, placement in product((257, 263), ("start", "offset")))
THREE_ROW_OVERLAP_WORKLOADS = tuple(f"{STUDY_PREFIXES[245]}266{held}-{placement}"
                                   for held, placement in product((257, 263), ("start", "offset")))
ZERO_SHORTER_CHANGES_WORKLOADS = tuple(f"{STUDY_PREFIXES[246]}265{held}-{placement}"
                                      for held, placement in product((257, 263), ("start", "offset")))
ONE_ROW_OVERLAP_WORKLOADS = tuple(f"{STUDY_PREFIXES[247]}264{held}-{placement}"
                                 for held, placement in product((257, 263), ("start", "offset")))
WARM_NO_OVERLAP_WORKLOADS = tuple(f"{STUDY_PREFIXES[248]}263{held}-{placement}"
                                 for held, placement in product((257, 263), ("start", "offset")))
WARM_FINAL_ROW_WORKLOADS = tuple(f"{STUDY_PREFIXES[249]}262{held}-{placement}"
                                for held, placement in product((257, 263), ("start", "offset")))
WARM_COMPLETE_WINDOW_WORKLOADS = tuple(f"{STUDY_PREFIXES[250]}261{held}-{placement}"
                                      for held, placement in product((257, 263), ("start", "offset")))
WARM_PARTIAL_WINDOW_WORKLOADS = tuple(f"{STUDY_PREFIXES[251]}260{held}-{placement}"
                                     for held, placement in product((257, 263), ("start", "offset")))
WARM_SHIFTED_SEED_WORKLOADS = tuple(f"{STUDY_PREFIXES[252]}259{held}-{placement}"
                                   for held, placement in product((257, 263), ("start", "offset")))
WARM_SINGLE_ROW_WORKLOADS = tuple(f"{STUDY_PREFIXES[253]}258{held}-{placement}"
                                 for held, placement in product((257, 263), ("start", "offset")))
RETAINED_PREFIX_WORKLOADS = tuple(f"{STUDY_PREFIXES[254]}257263-{placement}"
                                  for placement in ("start", "offset"))
RETAINED_PHASE_TIE_WORKLOADS = (f"{STUDY_PREFIXES[255]}257263-offset",)
RETAINED_LATER_WINDOW_WORKLOADS = (f"{STUDY_PREFIXES[256]}257263-offset",)
RETAINED_FOUR_ROW_WORKLOADS = (f"{STUDY_PREFIXES[258]}257263-offset",)
RETAINED_JOINT_WINDOW_WORKLOADS = (f"{STUDY_PREFIXES[259]}257263-offset",)
RETAINED_THREE_WINDOW_WORKLOADS = (f"{STUDY_PREFIXES[260]}257263-offset",)
RETAINED_FOUR_WINDOW_WORKLOADS = (f"{STUDY_PREFIXES[261]}257263-offset",)
RETAINED_FIVE_WINDOW_WORKLOADS = (f"{STUDY_PREFIXES[262]}257263-offset",)
RETAINED_SIX_WINDOW_WORKLOADS = (f"{STUDY_PREFIXES[263]}257263-offset",)
RETAINED_TAIL_ROW_WORKLOADS = (f"{STUDY_PREFIXES[264]}257263-offset",)
RETAINED_FINAL_ROW_WORKLOADS = (f"{STUDY_PREFIXES[265]}257263-offset",)
RETAINED_INTERIOR_WORKLOADS = tuple(f"{STUDY_PREFIXES[266]}{cohort}257263-offset"
                                   for cohort in ("first", "last"))
RETAINED_THREE_PHASE_WORKLOADS = tuple(f"{STUDY_PREFIXES[268]}{cohort}257263-offset"
                                      for cohort in ("early", "last"))


def grid(cap, *, include_held_third=False, include_earlier_window=False, include_latest_window=False,
         include_boundary_window=False, include_partial_second=False, include_disjoint_window=False,
         include_shorter_second=False, include_overlapping_window=False, include_two_partial_windows=False,
         include_absent_second=False, include_asymmetric_budget=False, include_one_common_window=False,
         include_three_row_overlap=False, include_zero_shorter_changes=False, include_one_row_overlap=False,
         include_warm_no_overlap=False, include_warm_final_row=False, include_warm_complete_window=False,
         include_warm_partial_window=False, include_warm_shifted_seed=False, include_warm_single_row=False,
         include_retained_prefix=False, include_retained_phase_tie=False, include_retained_later_window=False,
         include_retained_four_row=False, include_retained_joint_window=False,
         include_retained_three_window=False, include_retained_four_window=False,
         include_retained_five_window=False, include_retained_six_window=False,
         include_retained_tail_row=False, include_retained_final_row=False, include_retained_interior=False,
         include_retained_three_phase=False):
    syntax = ast.parse(STREAMING.read_text())
    declared, = [ast.literal_eval(node.value) for node in ast.walk(syntax)
                 if isinstance(node, ast.AugAssign) and isinstance(node.target, ast.Name)
                 and node.target.id == "workloads"]
    workloads = ("unique", "cycle97", "cycle128",
                 *(name for name in declared
                   if (include_held_third or not name.startswith("compactthirdheld"))
                   and (include_earlier_window or not name.startswith("compactthirdearly"))))
    if cap:
        workloads = tuple(name for name in workloads if name.startswith("longbehindshort")
                          or not name.startswith(CAPPED_EXCLUSIONS))
    expected = (820 if cap else 893) + 16 * (include_held_third + include_earlier_window)
    if include_latest_window:
        workloads += LATEST_WORKLOADS
        expected += len(LATEST_WORKLOADS)
    if include_boundary_window:
        workloads += BOUNDARY_WORKLOADS
        expected += len(BOUNDARY_WORKLOADS)
    if include_partial_second:
        workloads += PARTIAL_SECOND_WORKLOADS
        expected += len(PARTIAL_SECOND_WORKLOADS)
    if include_disjoint_window:
        workloads += DISJOINT_WINDOW_WORKLOADS
        expected += len(DISJOINT_WINDOW_WORKLOADS)
    if include_shorter_second:
        workloads += SHORTER_SECOND_WORKLOADS
        expected += len(SHORTER_SECOND_WORKLOADS)
    if include_overlapping_window:
        workloads += OVERLAPPING_WINDOW_WORKLOADS
        expected += len(OVERLAPPING_WINDOW_WORKLOADS)
    if include_two_partial_windows:
        workloads += TWO_PARTIAL_WINDOW_WORKLOADS
        expected += len(TWO_PARTIAL_WINDOW_WORKLOADS)
    if include_absent_second:
        workloads += ABSENT_SECOND_WORKLOADS
        expected += len(ABSENT_SECOND_WORKLOADS)
    if include_asymmetric_budget:
        workloads += ASYMMETRIC_BUDGET_WORKLOADS
        expected += len(ASYMMETRIC_BUDGET_WORKLOADS)
    if include_one_common_window:
        workloads += ONE_COMMON_WINDOW_WORKLOADS
        expected += len(ONE_COMMON_WINDOW_WORKLOADS)
    if include_three_row_overlap:
        workloads += THREE_ROW_OVERLAP_WORKLOADS
        expected += len(THREE_ROW_OVERLAP_WORKLOADS)
    if include_zero_shorter_changes:
        workloads += ZERO_SHORTER_CHANGES_WORKLOADS
        expected += len(ZERO_SHORTER_CHANGES_WORKLOADS)
    if include_one_row_overlap:
        workloads += ONE_ROW_OVERLAP_WORKLOADS
        expected += len(ONE_ROW_OVERLAP_WORKLOADS)
    if include_warm_no_overlap:
        workloads += WARM_NO_OVERLAP_WORKLOADS
        expected += len(WARM_NO_OVERLAP_WORKLOADS)
    if include_warm_final_row:
        workloads += WARM_FINAL_ROW_WORKLOADS
        expected += len(WARM_FINAL_ROW_WORKLOADS)
    if include_warm_complete_window:
        workloads += WARM_COMPLETE_WINDOW_WORKLOADS
        expected += len(WARM_COMPLETE_WINDOW_WORKLOADS)
    if include_warm_partial_window:
        workloads += WARM_PARTIAL_WINDOW_WORKLOADS
        expected += len(WARM_PARTIAL_WINDOW_WORKLOADS)
    if include_warm_shifted_seed:
        workloads += WARM_SHIFTED_SEED_WORKLOADS
        expected += len(WARM_SHIFTED_SEED_WORKLOADS)
    if include_warm_single_row:
        workloads += WARM_SINGLE_ROW_WORKLOADS
        expected += len(WARM_SINGLE_ROW_WORKLOADS)
    if include_retained_prefix:
        workloads += RETAINED_PREFIX_WORKLOADS
        expected += len(RETAINED_PREFIX_WORKLOADS)
    if include_retained_phase_tie:
        workloads += RETAINED_PHASE_TIE_WORKLOADS
        expected += len(RETAINED_PHASE_TIE_WORKLOADS)
    if include_retained_later_window:
        workloads += RETAINED_LATER_WINDOW_WORKLOADS
        expected += len(RETAINED_LATER_WINDOW_WORKLOADS)
    if include_retained_four_row:
        workloads += RETAINED_FOUR_ROW_WORKLOADS
        expected += len(RETAINED_FOUR_ROW_WORKLOADS)
    if include_retained_joint_window:
        workloads += RETAINED_JOINT_WINDOW_WORKLOADS
        expected += len(RETAINED_JOINT_WINDOW_WORKLOADS)
    if include_retained_three_window:
        workloads += RETAINED_THREE_WINDOW_WORKLOADS
        expected += len(RETAINED_THREE_WINDOW_WORKLOADS)
    if include_retained_four_window:
        workloads += RETAINED_FOUR_WINDOW_WORKLOADS
        expected += len(RETAINED_FOUR_WINDOW_WORKLOADS)
    if include_retained_five_window:
        workloads += RETAINED_FIVE_WINDOW_WORKLOADS
        expected += len(RETAINED_FIVE_WINDOW_WORKLOADS)
    if include_retained_six_window:
        workloads += RETAINED_SIX_WINDOW_WORKLOADS
        expected += len(RETAINED_SIX_WINDOW_WORKLOADS)
    if include_retained_tail_row:
        workloads += RETAINED_TAIL_ROW_WORKLOADS
        expected += len(RETAINED_TAIL_ROW_WORKLOADS)
    if include_retained_final_row:
        workloads += RETAINED_FINAL_ROW_WORKLOADS
        expected += len(RETAINED_FINAL_ROW_WORKLOADS)
    if include_retained_interior:
        workloads += RETAINED_INTERIOR_WORKLOADS
        expected += len(RETAINED_INTERIOR_WORKLOADS)
    if include_retained_three_phase:
        workloads += RETAINED_THREE_PHASE_WORKLOADS
        expected += len(RETAINED_THREE_PHASE_WORKLOADS)
    if len(set(workloads)) != expected or len(workloads) != expected:
        raise ValueError(f"Expected {expected} distinct workloads at cap {cap}")
    return workloads


def study_grid(cap, study):
    return grid(cap, include_held_third=study >= 232, include_earlier_window=study >= 233,
                include_latest_window=study >= 234, include_boundary_window=study >= 235,
                include_partial_second=study >= 236, include_disjoint_window=study >= 237,
                include_shorter_second=study >= 238, include_overlapping_window=study >= 239,
                include_two_partial_windows=study >= 241, include_absent_second=study >= 242,
                include_asymmetric_budget=study >= 243, include_one_common_window=study >= 244,
                include_three_row_overlap=study >= 245, include_zero_shorter_changes=study >= 246,
                include_one_row_overlap=study >= 247, include_warm_no_overlap=study >= 248,
                include_warm_final_row=study >= 249, include_warm_complete_window=study >= 250,
                include_warm_partial_window=study >= 251, include_warm_shifted_seed=study >= 252,
                include_warm_single_row=study >= 253, include_retained_prefix=study >= 254,
                include_retained_phase_tie=study >= 255, include_retained_later_window=study >= 256,
                include_retained_four_row=study >= 258, include_retained_joint_window=study >= 259,
                include_retained_three_window=study >= 260, include_retained_four_window=study >= 261,
                include_retained_five_window=study >= 262, include_retained_six_window=study >= 263,
                include_retained_tail_row=study >= 264, include_retained_final_row=study >= 265,
                include_retained_interior=study >= 266, include_retained_three_phase=study >= 268)


def compile_reader(kernels, directory):
    return kernels["compile_checks"](
        directory, False, kernels["WIDE"], reciprocal=True, membership=True,
        exceptional_reciprocal=True, tangent_cache=True, row_policy="segment",
        stream=True, read_ahead=True)[-1]


def compile_native_clock(directory, *, paired_groups=False):
    source = Path(__file__).with_name("compact-third-anchor-clock.c")
    shared = Path(directory) / "compact-third-anchor-clock.so"
    run_command(["cc", "-O3", "-std=c11", "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC",
                 str(source), "-o", str(shared)], check=True)
    clock = CDLL(str(shared))
    if paired_groups:
        measure = clock.time_paired_file_groups
        measure.argtypes = (c_void_p, c_void_p, c_char_p, c_char_p, c_size_t, c_uint32,
                            c_char_p, c_uint64, c_size_t, c_uint, c_uint, c_uint, POINTER(c_int64))
        measure.restype = c_int
        return measure
    measure = clock.time_file_decisions
    measure.argtypes = (c_void_p, c_char_p, c_char_p, c_size_t, c_uint32, c_char_p,
                        c_uint64, c_size_t, c_uint)
    measure.restype = c_int64
    return measure


def verify(reader, cap, table, p, path):
    with path.open("rb", buffering=0) as source:
        return reader(table, source.fileno(), 16, p, cap)


def paired_medians(readers, cap, table, p, path, identity, *,
                   long_target, balanced_blocks, measure_native, standard_groups=15):
    groups, repetitions = (45, 48) if long_target else (standard_groups, 24)
    block_size = 4 if balanced_blocks else repetitions
    path_bytes = fsencode(path)
    samples = ([], [])
    for group in range(groups):
        totals = [0, 0]
        for block in range(repetitions // block_size):
            first = (group + block) % 2
            for index in (first, 1 - first):
                if measure_native:
                    elapsed = measure_native(readers[index], path_bytes, table, len(table),
                                             16, identity, p, cap, block_size)
                    if elapsed < 0:
                        raise ValueError(f"Native reader {index} failed on a valid {cap}-byte fixture")
                    totals[index] += elapsed
                    continue
                start = perf_counter_ns()
                for _ in range(block_size):
                    if not verify(readers[index], cap, table, p, path):
                        raise ValueError(f"Reader {index} rejected a valid {cap}-byte fixture")
                totals[index] += perf_counter_ns() - start
        for index, total in enumerate(totals):
            samples[index].append(total / repetitions)
    return (median(values) / 1000 for values in samples)


def paired_group_medians(readers, cap, table, p, path, identity, *,
                         long_target, balanced_blocks, measure_native, standard_groups=15):
    groups, repetitions = (45, 48) if long_target else (standard_groups, 24)
    block_size = 4 if balanced_blocks else repetitions
    elapsed = (c_int64 * (2 * groups))()
    status = measure_native(*readers, fsencode(path), table, len(table), 16, identity,
                            p, cap, groups, repetitions, block_size, elapsed)
    if status:
        raise ValueError(f"Paired native readers could not time a valid {cap}-byte fixture")
    pairs = zip(elapsed[::2], elapsed[1::2], strict=True)
    baseline, candidate = sorted(pairs, key=lambda pair: Fraction(*pair))[groups // 2]
    return baseline / (repetitions * 1000), candidate / (repetitions * 1000)


def collect(baseline_path, output, label, caps, *,
            long_targets, balanced_blocks, native_blocks, study=231, standard_groups=15,
            paired_groups=False):
    fixture = runpy.run_path(str(STREAMING))
    candidate = fixture["KERNELS"]
    baseline = runpy.run_path(str(baseline_path.resolve() / KERNELS.name))
    layout = candidate["WIDE"]
    target_prefix = STUDY_PREFIXES[study]
    paired_measurement = paired_group_medians if paired_groups else paired_medians
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as base_build, TemporaryDirectory() as candidate_build:
        readers = compile_reader(baseline, base_build), compile_reader(candidate, candidate_build)
        measure_native = None
        if native_blocks:
            measure_native = compile_native_clock(candidate_build, paired_groups=paired_groups)
            library = "verify-row-cache-segment-stream-read-ahead.so"
            readers = tuple(CDLL(str(Path(directory) / library)).verify_full_bootstrap_period_reuse
                            for directory in (base_build, candidate_build))
        certificate_path = Path(candidate_build) / "certificate.bin"
        tables = {}
        for p, seed in product(layout.primes, SEEDS):
            table, _ = candidate["fixture"](p, seed, layout)
            tables[p, seed] = table, fixture["fingerprint"](table, p, layout)

        @cache
        def encoded_fixture(p, seed, workload):
            table, identity = tables[p, seed]
            records = fixture["periodic_records"](table, seed, p, workload)
            return b"".join(fixture["certificate"](identity, record) for record in records)

        for cap in caps:
            log = output / f"cap{cap}-{label}.log"
            workloads = study_grid(cap, study)
            rng = Random(1000 * study + 31 * sum(map(ord, label)) + cap)
            pairs = list(tables)
            if balanced_blocks:
                rng.shuffle(pairs)
            with log.open("x", buffering=1) as sink:
                print(f"fixture bits seed cap{cap}_legacy_us cap{cap}_candidate_us", file=sink)
                for p, seed in pairs:
                    table, identity = tables[p, seed]
                    order = list(workloads)
                    if balanced_blocks:
                        rng.shuffle(order)
                    for workload in order:
                        certificate_path.write_bytes(encoded_fixture(p, seed, workload))
                        times = paired_measurement(
                            readers, cap, table, p, certificate_path, identity,
                            long_target=long_targets and workload.startswith(target_prefix),
                            balanced_blocks=balanced_blocks, measure_native=measure_native,
                            standard_groups=standard_groups)
                        print(workload, p.bit_length(), seed, *(f"{t:.3f}" for t in times), file=sink)


def verify_geometry():
    fixture = runpy.run_path(str(STREAMING))
    kernels, layout = fixture["KERNELS"], fixture["WIDE"]
    workloads = tuple(name for name in grid(0) if name.startswith("compactthirdtie"))
    streams = short_records = records = 0
    for p, seed in product(layout.primes, SEEDS):
        table, _ = kernels["fixture"](p, seed, layout)
        identity = fixture["fingerprint"](table, p, layout)
        for name in workloads:
            held = int(name.split("-")[0][-3:])
            rival = 520 - held
            batch = fixture["periodic_records"](table, seed, p, name)
            wire = b"".join(fixture["certificate"](identity, record) for record in batch)
            assert fixture["replay"](table, wire, 16, p, fixture["affine"], layout=layout)
            streams += 1
            records += len(batch)
            for short, record in zip(fixture["COMPACT_MIXED_SCHEDULE"], batch, strict=True):
                if not short:
                    continue
                leads = [stride for stride in range(257, 264)
                         if record[4:8] == record[stride + 4:stride + 8]]
                assert leads == [257, 263], name
                for stride in leads:
                    second = record[stride + 12:stride + 16]
                    assert len(second) == 4 and second != record[12:16], name
                    assert sum(x != y for x, y in zip(record, record[stride:])) == 4, name
                assert len(record[132:260]) == 128, name
                assert sum(row != record[132 + (index - 132) % 128]
                           for index, row in enumerate(record)) > 2, name
                held_third, rival_third = (record[stride + 22:stride + 26]
                                           for stride in (held, rival))
                assert len(held_third) == len(rival_third) == 4, name
                assert record[22:26] == rival_third and record[22:26] != held_third, name
                short_records += 1
    assert (streams, records, short_records) == (144, 2304, 1584)
    print(f"Affine replay accepted {records} records in {streams} streams. "
          f"All {short_records} short records satisfied the independent geometry.")


def summarize(cap, files, *, study=231):
    workloads = study_grid(cap, study)
    expected = set(product(workloads, (61, 62, 63), SEEDS))
    if len({path.resolve() for path in files}) != len(files):
        raise ValueError("Each pass must contribute a separate log")
    pooled = defaultdict(list)
    for path in files:
        header, *lines = path.read_text().splitlines()
        if header != f"fixture bits seed cap{cap}_legacy_us cap{cap}_candidate_us":
            raise ValueError(f"Unexpected header in {path}")
        observed = set()
        for line in lines:
            kind, bits, seed, before, after = line.split()
            key = (kind, int(bits), int(seed))
            before, after = float(before), float(after)
            if (key in observed or key not in expected or not isfinite(before)
                    or not isfinite(after) or before <= 0.0005 or after <= 0):
                raise ValueError(f"Invalid sample {line!r} in {path}")
            observed.add(key)
            pooled[key[:2]].append((before - 0.0005) / (after + 0.0005))
        if observed != expected:
            raise ValueError(f"Missing {len(expected - observed)} samples from {path}")
    cells = {cell: median(ratios) for cell, ratios in pooled.items()}
    previous_number = max(number for number in STUDY_PREFIXES if number < study)
    target_prefix = STUDY_PREFIXES[study]
    previous_prefix = STUDY_PREFIXES[previous_number]
    targets = {cell: ratio for cell, ratio in cells.items() if cell[0].startswith(target_prefix)}
    historical = {cell: ratio for cell, ratio in cells.items() if cell not in targets}
    previous = {cell: ratio for cell, ratio in historical.items()
                if cell[0].startswith(previous_prefix)}
    passed = True
    for name, group, threshold in (("target", targets, 1.25), ("historical", historical, .95),
                                   (f"PR #{previous_number} target", previous, .95)):
        slowest = min(group, key=group.get)
        failures = sorted((ratio, cell) for cell, ratio in group.items() if ratio < threshold)
        print(f"{cap} {name} minimum {group[slowest]:.6f} at {slowest}, "
              f"{len(failures)} of {len(group)} below {threshold:.2f}")
        for ratio, (workload, bits) in failures:
            print(f"  {ratio:.6f} {workload} {bits}")
        passed &= not failures
    return passed


def add_study_flags(command):
    command.set_defaults(study=231)
    studies = command.add_mutually_exclusive_group()
    studies.add_argument("--held-third", dest="study", action="store_const", const=232,
                         help="use the held-only third-anchor grid")
    studies.add_argument("--earlier-window", dest="study", action="store_const", const=233,
                         help="use the earlier-window grid")
    studies.add_argument("--latest-window", dest="study", action="store_const", const=234,
                         help="use the latest complete common window grid")
    studies.add_argument("--boundary-window", dest="study", action="store_const", const=235,
                         help="use the length-279 offset-11 window grid")
    studies.add_argument("--partial-second", dest="study", action="store_const", const=236,
                         help="use the length-276 to length-278 partial second-window grid")
    studies.add_argument("--disjoint-windows", dest="study", action="store_const", const=237,
                         help="use the length-273 to length-275 disjoint earlier-window grid")
    studies.add_argument("--shorter-second", dest="study", action="store_const", const=238,
                         help="use the length-272 partial shorter second-window grid")
    studies.add_argument("--overlapping-windows", dest="study", action="store_const", const=239,
                         help="use the length-271 overlapping earlier-window grid")
    studies.add_argument("--two-partial-windows", dest="study", action="store_const", const=241,
                         help="use the length-270 two-partial-window grid")
    studies.add_argument("--absent-second", dest="study", action="store_const", const=242,
                         help="use the length-269 absent-second-window grid")
    studies.add_argument("--asymmetric-budget", dest="study", action="store_const", const=243,
                         help="use the length-268 asymmetric change budget grid")
    studies.add_argument("--one-common-window", dest="study", action="store_const", const=244,
                         help="use the length-267 complete common window grid")
    studies.add_argument("--three-row-overlap", dest="study", action="store_const", const=245,
                         help="use the length-266 three-row rival overlap grid")
    studies.add_argument("--zero-shorter-changes", dest="study", action="store_const", const=246,
                         help="use the length-265 zero stride-257 change grid")
    studies.add_argument("--one-row-overlap", dest="study", action="store_const", const=247,
                         help="use the length-264 one-row rival overlap grid")
    studies.add_argument("--warm-no-overlap", dest="study", action="store_const", const=248,
                         help="use the length-263 warm grid without rival overlap")
    studies.add_argument("--warm-final-row", dest="study", action="store_const", const=249,
                         help="use the length-262 warm grid with one visible first-prefix row")
    studies.add_argument("--warm-complete-window", dest="study", action="store_const", const=250,
                         help="use the length-261 warm grid with one complete overlap window")
    studies.add_argument("--warm-partial-window", dest="study", action="store_const", const=251,
                         help="use the length-260 warm grid with three visible overlap rows")
    studies.add_argument("--warm-shifted-seed", dest="study", action="store_const", const=252,
                         help="use the length-259 warm grid with an earlier short seed")
    studies.add_argument("--warm-single-row", dest="study", action="store_const", const=253,
                         help="use the length-258 warm grid with one visible overlap row")
    studies.add_argument("--retained-prefix", dest="study", action="store_const", const=254,
                         help="use the length-257 warm grid with a verified retained prefix")
    studies.add_argument("--retained-phase-tie", dest="study", action="store_const", const=255,
                         help="use the length-257 retained-prefix phase-tie grid")
    studies.add_argument("--retained-later-window", dest="study", action="store_const", const=256,
                         help="use the length-257 retained-prefix grid with a tied later pair")
    studies.add_argument("--retained-four-row", dest="study", action="store_const", const=258,
                         help="use the length-257 retained-prefix grid with a tied three-row window")
    studies.add_argument("--retained-joint-window", dest="study", action="store_const", const=259,
                         help="use the length-257 retained-prefix grid with two individually tied windows")
    studies.add_argument("--retained-three-window", dest="study", action="store_const", const=260,
                         help="use the length-257 retained-prefix grid with three pairwise tied windows")
    studies.add_argument("--retained-four-window", dest="study", action="store_const", const=261,
                         help="use the length-257 retained-prefix grid with four triple-tied windows")
    studies.add_argument("--retained-five-window", dest="study", action="store_const", const=262,
                         help="use the length-257 retained-prefix grid with five four-way-tied windows")
    studies.add_argument("--retained-six-window", dest="study", action="store_const", const=263,
                         help="use the length-257 retained-prefix grid with six five-way-tied windows")
    studies.add_argument("--retained-tail-row", dest="study", action="store_const", const=264,
                         help="use the length-257 retained-prefix grid with a tail-row witness")
    studies.add_argument("--retained-final-row", dest="study", action="store_const", const=265,
                         help="use the length-257 retained-prefix grid with a final-row witness")
    studies.add_argument("--retained-interior", dest="study", action="store_const", const=266,
                         help="use the length-257 retained-prefix grid with bounded interior witnesses")
    studies.add_argument("--retained-three-phase", dest="study", action="store_const", const=268,
                         help="use the length-257 retained-prefix grid with three matching phases")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("collect")
    run.add_argument("baseline", type=Path, help="Baseline directory with native-packed-batches.py")
    run.add_argument("output", type=Path)
    run.add_argument("label")
    run.add_argument("--cap", type=int, choices=CAPS, action="append")
    run.add_argument("--long-targets", action="store_true",
                     help="use 45 groups of 48 decisions for each new target observation")
    run.add_argument("--standard-groups", type=int, default=15,
                     help="groups of 24 decisions per standard observation (default 15)")
    run.add_argument("--balanced-blocks", action="store_true",
                     help="alternate four-decision blocks and permute fixtures per pass")
    run.add_argument("--native-blocks", action="store_true",
                     help="time open, native verification, and close inside each block")
    run.add_argument("--paired-group-median", action="store_true",
                     help="select the native group with the median paired ratio")
    add_study_flags(run)
    commands.add_parser("verify-geometry")
    summary = commands.add_parser("summarize")
    summary.add_argument("cap", type=int, choices=CAPS)
    summary.add_argument("logs", type=Path, nargs="+")
    add_study_flags(summary)
    args = parser.parse_args()
    if args.command == "collect":
        if args.standard_groups < 1:
            run.error("--standard-groups must be positive")
        if args.paired_group_median and not (args.native_blocks and args.standard_groups % 2):
            run.error("--paired-group-median needs --native-blocks and an odd group count")
        collect(args.baseline, args.output, args.label, args.cap or CAPS, long_targets=args.long_targets,
                balanced_blocks=args.balanced_blocks, native_blocks=args.native_blocks, study=args.study,
                standard_groups=args.standard_groups, paired_groups=args.paired_group_median)
    elif args.command == "verify-geometry":
        verify_geometry()
    elif not summarize(args.cap, args.logs, study=args.study):
        raise SystemExit(1)
