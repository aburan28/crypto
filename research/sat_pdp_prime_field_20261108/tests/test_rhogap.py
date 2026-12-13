"""The rho-gap harness: every registered decomposer recovers k and yields a gap."""

import unittest

from pdpsat.rhogap import DECOMPOSERS, one


class TestRhoGap(unittest.TestCase):
    def test_every_decomposer_reports_a_gap(self):
        cells = {"cnf": (10, 4, 2, None), "cnf-direct-s4": (10, 3, 3, None), "prop-enum": (12, 4, 3, None),
                 "prop-mitm": (12, 4, 3, 2), "py-mitm": (12, 4, 3, 2),
                 "prop-mitm-v2": (12, 4, 3, 2), "py-mitm-v2": (12, 4, 3, 2),
                 "ic-baseline": (12, 4, 3, None), "rr-mk": (12, 4, 3, 2)}
        self.assertEqual(set(cells), set(DECOMPOSERS))
        for name, (bits, ell, m, k) in cells.items():
            r = one(name, bits, ell, m, k)
            self.assertEqual(r["status"], "done")
            self.assertGreater(r["gap_adds"], 0)
            self.assertGreater(r["gap_time"], 0)


if __name__ == "__main__":
    unittest.main()
