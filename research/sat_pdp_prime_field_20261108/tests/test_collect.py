"""Batched encoding against brute force, and the collection modes end to end (12-bit curve with ell = 6 for the batch; 10-bit with ell = 5 for collection)."""

import unittest

from pysat.solvers import Solver

from pdpsat.batch import encode_batch
from pdpsat.collect import collect
from pdpsat.ecc import random_prime_order_curve
from pdpsat.rng import Rng
from pdpsat.truth import decompositions, signed_decomposition

BITS, ELL = 12, 6
CBITS, CELL = 10, 5  # collection tests use a smaller curve: a full run is ~100 SAT calls


def enumerate_batch(enc) -> set:
    """Every (j, xs) the formula admits, by blocking and continuing."""
    found = set()
    with Solver(name="cadical195", bootstrap_with=enc.cnf.clauses) as s:
        while s.solve():
            sol = enc.decode({lit for lit in s.get_model() if lit > 0})
            assert sol not in found
            found.add(sol)
            s.add_clause(enc.block(*sol))
    return found


class BatchTest(unittest.TestCase):
    def setUp(self) -> None:
        rng = Rng("test/collect")
        self.E, self.N, self.G = random_prime_order_curve(BITS, rng)
        self.k = rng.between(2, self.N - 1)
        self.Q = self.E.mul(self.k, self.G)
        self.good, self.bad = [], []
        while len(self.good) < 3 or len(self.bad) < 3:
            R = self.E.mul(rng.between(1, self.N - 1), self.G)
            if R[1] == 0:
                continue
            (self.good if decompositions(self.E, R, ELL, 2) else self.bad).append(R)

    def test_union_of_decomposition_sets(self) -> None:
        Rs = [self.good[0], self.bad[0], self.good[1]]
        enc = encode_batch(self.E, Rs, ELL)
        expected = {(j, xs) for j, R in enumerate(Rs) for xs in decompositions(self.E, R, ELL, 2)}
        self.assertTrue(expected)
        found = enumerate_batch(enc)
        self.assertEqual(found, expected)
        for j, xs in found:
            self.assertIsNotNone(signed_decomposition(self.E, Rs[j], xs))

    def test_unsat_iff_no_target_decomposes(self) -> None:
        self.assertEqual(enumerate_batch(encode_batch(self.E, self.bad[:3], ELL)), set())

    def test_options_agree(self) -> None:
        from pdpsat.encode import Options

        Rs = self.good[:2] + self.bad[:1]
        expected = {(j, xs) for j, R in enumerate(Rs) for xs in decompositions(self.E, R, ELL, 2)}
        for opts in (Options(table=True), Options(symmetric=False), Options(modular="restoring")):
            self.assertEqual(enumerate_batch(encode_batch(self.E, Rs, ELL, opts)), expected, opts)


class CollectTest(unittest.TestCase):
    def setUp(self) -> None:
        rng = Rng("test/collect")
        self.E, self.N, self.G = random_prime_order_curve(CBITS, rng)
        self.k = rng.between(2, self.N - 1)
        self.Q = self.E.mul(self.k, self.G)

    def run_mode(self, mode: str, **kw) -> dict:
        r = collect(self.E, self.N, self.G, self.Q, CELL, mode=mode, rng=Rng("test/collect-walk"), **kw)
        print(mode, {key: (round(v, 3) if isinstance(v, float) else v) for key, v in r.items()
                     if key in ("relations", "attempts", "solver_calls", "abandoned", "total_conflicts",
                                "decomposition_time", "k_verified")})
        self.assertTrue(r["k_verified"])
        self.assertEqual(r["k"], self.k)
        return r

    def test_baseline(self) -> None:
        r = self.run_mode("baseline")
        self.assertGreaterEqual(r["relations"], r["factor_base_size"] + 9)

    def test_early_stop(self) -> None:
        r = self.run_mode("early-stop")
        base = self.run_mode("baseline")
        self.assertLessEqual(r["relations"], base["relations"])

    def test_harvest(self) -> None:
        r = self.run_mode("harvest")
        self.assertGreater(r["harvest_extra_relations"], 0)

    def test_batch4(self) -> None:
        r = self.run_mode("batch4")
        self.assertLessEqual(r["solver_calls"], r["attempts"] // 4 + 1)

    def test_time_budget_child_process(self) -> None:
        r = self.run_mode("custom", early_stop=True, harvest_all=True, batch_size=2, time_budget=30.0)
        self.assertEqual(r["abandoned"], 0)

    def test_tiny_time_budget_abandons(self) -> None:
        r = collect(self.E, self.N, self.G, self.Q, CELL, mode="custom", rng=Rng("test/collect-walk"),
                    time_budget=1e-4, max_attempts=3)
        self.assertEqual(r["abandoned"], 3)
        self.assertFalse(r["k_verified"])

    def test_conflict_budget(self) -> None:
        r = self.run_mode("budget", conflict_budget=10_000)
        self.assertEqual(r["solver"], "glucose4")


if __name__ == "__main__":
    unittest.main()
