"""Exercise the real subprocess boundary with deterministic executable fixtures.

Run without libcryptanalysis or CUDA:
    python3 -m unittest discover -s . -p test_runner.py -v
"""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

MODULE = Path(__file__).resolve().parent / "runner.py"
SPEC = importlib.util.spec_from_file_location("rckangaroo_standalone", MODULE)
rc = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = rc
SPEC.loader.exec_module(rc)

G_KEY = "0279be667ef9dcbbac55a06295ce870b07029bfcdb2dce28d959f2815b16f81798"
TWO_G_KEY = "02c6047f9441ed7d6d3045406e95c07cd85c778e4b8cef3ca7abac09b95c709ee5"


class RCKangarooTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.binary = self.root / "fake-rckangaroo"

    def backend(self, body):
        # A Python shebang keeps this fixture portable across developer hosts.
        self.binary.write_text(f"#!{sys.executable}\n" + body + "\n")
        self.binary.chmod(0o755)
        return str(self.binary)

    def solve(self, body, **kwargs):
        options = {
            "executable": self.backend(body),
            "artifact_dir": str(self.root / "run"),
            "timeout": 5.0,
        }
        options.update(kwargs)
        return rc.rckangaroo_solve(G_KEY, 1, 32, **options)

    def test_reference_vectors(self):
        self.assertEqual(rc.secp256k1_public_key(1), G_KEY)
        self.assertEqual(rc.secp256k1_public_key(2), TWO_G_KEY)
        self.assertEqual(rc.secp256k1_public_key(rc.SUBGROUP_R - 1), "03" + G_KEY[2:])

    def test_full_width_scalar(self):
        # Frozen independently with cryptography/OpenSSL's SECP256K1 backend.
        scalar = (1 << 139) + 1234567
        key = "036cdcbcbe62ef6296010efd2b4c80b65764a22d2c4b3f6a781eb73781463fccc3"
        binary = self.backend(f"print('PRIVATE KEY: {scalar:x}')")
        result = rc.rckangaroo_solve(
            key, 1 << 139, 139, executable=binary, artifact_dir=str(self.root / "wide")
        )
        self.assertEqual(result.status, "solved")
        self.assertEqual(int(result.scalar_hex, 16), scalar)

    @unittest.skipUnless(os.environ.get("RCKANGAROO_TEST_BIN"), "requires an NVIDIA CUDA host")
    def test_live_gpu_known_scalar(self):
        # Keep actual device evidence, including capped/failed executions.
        artifacts = Path(tempfile.mkdtemp(prefix="ca-rckangaroo-live-")) / "run"
        result = rc.rckangaroo_solve(
            rc.secp256k1_public_key(0x123456789),
            0x100000000,
            32,
            executable=os.environ["RCKANGAROO_TEST_BIN"],
            artifact_dir=str(artifacts),
            gpu=os.environ.get("RCKANGAROO_TEST_GPU", "0"),
            dp_bits=14,
            timeout=300,
        )
        print(f"RCKangaroo GPU artifacts: {artifacts}")
        self.assertEqual(result.status, "solved", result)
        self.assertEqual(int(result.scalar_hex, 16), 0x123456789)

    def test_verified_result_and_request(self):
        (self.root / "kernel_sm89.cubin").write_bytes(b"fixture resource")
        result = self.solve("print('PRIVATE KEY: 01')", gpu="03")
        self.assertEqual(result.status, "solved")
        self.assertTrue(result.verified)
        self.assertEqual(int(result.scalar_hex, 16), 1)
        self.assertIsNone(result.online_seconds)
        request = json.loads((self.root / "run/request.json").read_text())
        self.assertEqual(request["command"][1:3], ["-gpu", "03"])
        self.assertEqual(request["command"][7:9], ["-start", "1"])
        self.assertIn("kernel_sm89.cubin", request["resources_sha256"])
        self.assertTrue((self.root / "run/result.json").is_file())

    def test_results_file(self):
        result = self.solve(
            "from pathlib import Path\nPath('RESULTS.TXT').write_text('PRIVATE KEY: 1\\n')"
        )
        self.assertEqual(result.status, "solved")

    def test_wrong_scalar(self):
        result = self.solve("print('PRIVATE KEY: 2')")
        self.assertEqual(result.status, "invalid_result")
        self.assertFalse(result.verified)

    def test_out_of_interval(self):
        result = self.solve("print('PRIVATE KEY: 100000001')")
        self.assertEqual(result.status, "invalid_result")

    def test_conflicting_answers(self):
        result = self.solve("print('PRIVATE KEY: 1\\nPRIVATE KEY: 2')")
        self.assertEqual(result.status, "invalid_result")

    def test_upstream_zero_exit_failures(self):
        for message, status in [
            ("No supported GPUs detected, exit", "unavailable"),
            ("Operations limit reached", "operation_limit"),
            ("FATAL ERROR: SolvePoint failed", "backend_error"),
        ]:
            with self.subTest(status=status):
                result = self.solve(f"print({message!r})", artifact_dir=str(self.root / status))
                self.assertEqual(result.status, status)
                self.assertEqual(result.returncode, 0)

    def test_nonzero_exit(self):
        result = self.solve("import sys\nprint('PRIVATE KEY: 1')\nsys.exit(2)")
        self.assertNotEqual(result.status, "solved")

    def test_timeout(self):
        result = self.solve("import time\ntime.sleep(30)", timeout=0.1)
        self.assertEqual(result.status, "timeout")
        self.assertFalse(result.verified)
        self.assertTrue((self.root / "run/result.json").is_file())

    def test_stale_results_directory_rejected(self):
        directory = self.root / "run"
        directory.mkdir()
        (directory / "RESULTS.TXT").write_text("PRIVATE KEY: 1\n")
        with self.assertRaises(FileExistsError):
            self.solve("print('No supported GPUs detected')")

    def test_invalid_inputs(self):
        binary = self.backend("raise RuntimeError('must not execute')")
        base = {
            "public_key": G_KEY,
            "start": 1,
            "range_bits": 32,
            "executable": binary,
            "artifact_dir": str(self.root / "run"),
        }
        for changes in [
            {"public_key": "1PWo3JeB9jrGwfHDNpdGK54CRas7fsVzXU"},
            {"public_key": "02" + "ff" * 32},
            {"range_bits": 31},
            {"range_bits": 171},
            {"start": 0},
            {"start": rc.SUBGROUP_R - 1},
            {"dp_bits": 33},
            {"gpu": "0,1"},
            {"timeout": 0},
            {"max_multiplier": float("nan")},
        ]:
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                rc.rckangaroo_solve(**dict(base, **changes))
        self.assertFalse((self.root / "run").exists())

    def test_uncompressed_key(self):
        key = "04" + f"{rc.GENERATOR[0]:064x}{rc.GENERATOR[1]:064x}"
        self.assertEqual(rc._public_key(key), G_KEY)
        with self.assertRaises(ValueError):
            rc._public_key(key[:-1] + "9")

    def test_cli(self):
        binary = self.backend("print('PRIVATE KEY: 1')")
        process = subprocess.run(
            [
                sys.executable,
                str(MODULE),
                "--pubkey",
                G_KEY,
                "--start",
                "1",
                "--range-bits",
                "32",
                "--artifacts",
                str(self.root / "cli"),
                "--executable",
                binary,
            ],
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertEqual(json.loads(process.stdout)["status"], "solved")


if __name__ == "__main__":
    unittest.main()
