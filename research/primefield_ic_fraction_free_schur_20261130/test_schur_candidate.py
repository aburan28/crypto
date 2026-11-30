#!/usr/bin/env python3

import importlib.util
import random
import unittest
from pathlib import Path

import sympy as S


PATH = Path(__file__).with_name("schur_candidate.py")
SPEC = importlib.util.spec_from_file_location("schur_candidate_under_test", PATH)
CANDIDATE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CANDIDATE)

VERIFY_PATH = Path(__file__).with_name("verify_curve_structure.py")
VERIFY_SPEC = importlib.util.spec_from_file_location("schur_curve_verifier_under_test", VERIFY_PATH)
VERIFY = importlib.util.module_from_spec(VERIFY_SPEC)
VERIFY_SPEC.loader.exec_module(VERIFY)


class SchurCandidateTests(unittest.TestCase):
    def test_preconditioners_are_invertible_and_domain_separated(self):
        for p, d in ((7, 6), (11, 8), (31, 10)):
            rows = []
            for chart in (0, 1, 15):
                for side in ("left", "right"):
                    matrix = CANDIDATE.chart_preconditioner(p, d, chart, side)
                    self.assertEqual(CANDIDATE.matrix_rank(matrix, p), d)
                    rows.append(CANDIDATE.digest_json(matrix))
            self.assertEqual(len(rows), len(set(rows)))

    def test_bareiss_matches_sympy_with_pivoting(self):
        rng = random.Random(20261130018)
        variables = S.symbols("x y z")
        for size in (1, 2, 3, 4):
            for _ in range(8):
                matrix = []
                for _row in range(size):
                    matrix.append([
                        sum(rng.randrange(31) * variable for variable in (1,) + variables)
                        for _column in range(size)
                    ])
                value, _ = CANDIDATE.bareiss_det(matrix, variables, 31)
                expected = CANDIDATE.reduce_expr(S.det(S.Matrix(matrix)), variables, 31)
                self.assertTrue(S.Poly(value - expected, *variables, modulus=31).is_zero)

    def test_curve_pencil_is_affine(self):
        coefficients, _a, _b, target, _planted, _seed, _base, valid_x = (
            CANDIDATE.curve_pencil(31, 5, "fresh")
        )
        for triple in ((0, 0, 0), (1, 2, 3), (30, 29, 28), (7, 0, 11)):
            direct = CANDIDATE.multiplication_matrix(31, 5, 10, valid_x, target, triple)
            self.assertEqual(CANDIDATE.evaluate_pencil(coefficients, triple, 31), direct)

    def test_independent_curve_reconstruction_primitives_match(self):
        produced = CANDIDATE.curve_pencil(31, 5, "fresh")
        verified = VERIFY.curve_pencil(31, 5, "fresh")
        self.assertEqual(produced, verified)
        coefficients, a, _b, target, _planted, _seed, base, _valid_x = produced
        direct = CANDIDATE.GEOMETRY.generic_witnesses(base, target, 31, a)
        self.assertEqual(direct, VERIFY.generic_witnesses(base, target, 31, a))
        for ids in direct:
            self.assertEqual(
                CANDIDATE.witness_parameters(base, ids, target, 31),
                VERIFY.witness_parameters(base, ids, target, 31),
            )
        for chart in (0, 15):
            self.assertEqual(
                CANDIDATE.transform_pencil(coefficients, 31, chart)[0],
                VERIFY.transform(coefficients, 31, chart),
            )
        self.assertEqual(
            CANDIDATE.matched_random_pencil(coefficients, 31, 5, "fresh"),
            VERIFY.matched_random_pencil(coefficients, 31, 5, "fresh"),
        )

    def test_forced_singular_chart_refuses_zero_numerators(self):
        result = CANDIDATE.singular_chart_control()
        self.assertTrue(result["valid"]["accept"])
        self.assertFalse(result["forced_singular"]["accept"])
        self.assertEqual(result["forced_singular"]["determinant"], 0)
        self.assertFalse(any(result["forced_singular"]["numerators"]))


if __name__ == "__main__":
    unittest.main()
