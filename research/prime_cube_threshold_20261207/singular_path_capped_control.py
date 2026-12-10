#!/usr/bin/env python3
"""Bounded-retry verified Wiedemann detector on the forced row-sum block.

The forced system is the 42x42 0/1 multiplicity matrix with row sum 7,
shifted by 7.  Every shifted row sums to zero, while the ordinary-row
right-hand side sums to -7 mod 7057, so no solution exists.  The uncapped
upstream toy retries forever on this system (the earlier control timed out).
This variant caps verified attempts at K and reports failure, which is the
detector behavior the preprint's Algorithm H'' step (iii) attributes to the
solver.

The Berlekamp-Massey routine and sparse operator are imported from the
pinned upstream `wied.py`; only the attempt cap is local.

Scope: an abstract small-field control, not a curve transcript and not a
proof of the preprint's probability theorem.
"""
import hashlib
import importlib.util
import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
UPSTREAM = HERE / 'upstream_fast_ecdlp' / 'scripts' / 'index_calculus' / 'theorem1_planted' / 'impl_b'
N, Q, M, SEED, MAX_ATTEMPTS = 42, 7057, 7, 7, 3


def matrices(shift):
    unshifted = [[int((j - i) % N < M) for j in range(N)] for i in range(N)]
    shifted = [[(unshifted[i][j] - (shift if i == j else 0)) % Q
                for j in range(N)] for i in range(N)]
    return unshifted, shifted


def load_module(name, filename):
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location(name, UPSTREAM / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def wied_solve_capped(A, b, l, rng, max_attempts, bm):
    n = A.n
    for attempt in range(1, max_attempts + 1):
        u = [rng.randrange(l) for _ in range(n)]
        seq = []; v = b[:]
        for _ in range(2 * n):
            seq.append(sum(x * y for x, y in zip(u, v)) % l)
            v = A.mul(v, l)
        C, Ls = bm(seq, l)
        if Ls == 0 or C[Ls] == 0:
            continue
        acc = [0] * n; v = b[:]
        for k in range(Ls):
            c = C[Ls - 1 - k]
            acc = [(a + c * y) % l for a, y in zip(acc, v)]
            if k < Ls - 1:
                v = A.mul(v, l)
        iv = pow(C[Ls], -1, l)
        x = [(-iv * a) % l for a in acc]
        if A.mul(x, l) == [bb % l for bb in b]:
            return {'status': 'solved', 'attempts': attempt, 'x': x, 'matvecs': A.mv}
    return {'status': 'failed', 'attempts': max_attempts, 'matvecs': A.mv}


def case(shift, rhs, seed, upstream, check_dense=False):
    _, mat = matrices(shift)
    A = upstream.Sparse([[(i, mat[i][j]) for i in range(N) if mat[i][j]]
                         for j in range(N)], N)
    start = time.monotonic()
    result = wied_solve_capped(A, rhs, Q, random.Random(seed), MAX_ATTEMPTS, upstream.BM)
    elapsed = time.monotonic() - start
    out = {k: v for k, v in result.items() if k != 'x'}
    out['elapsed_seconds'] = round(elapsed, 6)
    if result['status'] == 'solved':
        out['solution_verified'] = A.mul(result['x'], Q) == [v % Q for v in rhs]
    if check_dense:
        out['dense_reports_nonsingular'] = load_module('upstream_pl', 'pl.py').inv_mat_lv(mat, Q, 1) is not None
    return out


def main():
    upstream = load_module('upstream_wied', 'wied.py')
    unshifted, forced = matrices(M)
    rhs = [(-1) % Q if i < M else 0 for i in range(N)]
    forced_case = case(M, rhs, SEED, upstream)
    nonsing_case = case(2, rhs, SEED, upstream, check_dense=True)

    sweep = {'seeds': 200, 'solved': 0, 'failed': 0, 'attempt_histogram': {}}
    for seed in range(sweep['seeds']):
        res = case(2, rhs, seed, upstream)
        if res['status'] == 'solved':
            sweep['solved'] += 1
            sweep['attempt_histogram'][res['attempts']] = sweep['attempt_histogram'].get(res['attempts'], 0) + 1
        else:
            sweep['failed'] += 1

    slack = Fraction(497301, 1024000) - Fraction(7, 16)
    extra_false_failure = Fraction(1, 216)  # (C/(4f))^3 at C=8, f=12
    receipt = {
        'dimension': N, 'field_order': Q, 'row_sum_and_shift_m': M,
        'max_attempts': MAX_ATTEMPTS, 'seed': SEED,
        'algebra_certificate': {
            'all_unshifted_row_sums_m': all(sum(row) == M for row in unshifted),
            'all_shifted_row_sums_zero': all(sum(row) % Q == 0 for row in forced),
            'all_ones_in_right_kernel': all(sum(row) % Q == 0 for row in forced),
            'rhs_sum_mod_q': sum(rhs) % Q,
            'rhs_sum_nonzero': sum(rhs) % Q != 0,
        },
        'repair_arithmetic': {
            'condition': 'f>=12, C<=8, K=3, ell>4f^2',
            'paper_chain': '497301/1024000',
            'claimed_constant': '7/16',
            'slack': str(slack),
            'slack_float': float(slack),
            'extra_false_failure_bound': str(extra_false_failure),
            'extra_below_slack': extra_false_failure <= slack,
        },
        'forced_shift_m': forced_case,
        'nonsingular_shift_2': nonsing_case,
        'nonsingular_sweep': sweep,
        'cost_model': {
            'krylov_matvecs_per_attempt': 2 * N,
            'candidate_matvecs_per_attempt_max': N - 1,
            'verification_matvecs': 1,
            'attempt_cap': MAX_ATTEMPTS,
            'time': 'O(K * (n^2 + n*w)) field operations for sparsity w',
            'memory': 'O(n) field elements for the Krylov sequence, BM polynomials and candidate vector',
        },
        'source_sha256': {
            'pl.py': hashlib.sha256((UPSTREAM / 'pl.py').read_bytes()).hexdigest(),
            'wied.py': hashlib.sha256((UPSTREAM / 'wied.py').read_bytes()).hexdigest(),
        },
    }
    print(json.dumps(receipt, indent=2))
    ok = (receipt['algebra_certificate']['all_unshifted_row_sums_m']
          and receipt['algebra_certificate']['all_shifted_row_sums_zero']
          and receipt['algebra_certificate']['rhs_sum_nonzero']
          and receipt['repair_arithmetic']['extra_below_slack']
          and forced_case['status'] == 'failed'
          and forced_case['attempts'] == MAX_ATTEMPTS
          and nonsing_case['dense_reports_nonsingular']
          and nonsing_case['status'] == 'solved'
          and nonsing_case.get('solution_verified')
          and sweep['failed'] == 0)
    raise SystemExit(0 if ok else 1)


if __name__ == '__main__':
    main()
