"""Local fixtures for the CT209 non-authoritative sparse checkout checker."""

import tempfile
import unittest
from pathlib import Path

from ct209_native_source_preflight import check


class TestSourcePreflight(unittest.TestCase):
    def fixture(self, temp: Path, code: str) -> None:
        (temp / "Cargo.toml").write_text('[[bin]]\nname = "driver"\npath = "src/bin/driver.rs"\n')
        path = temp / "src/bin/driver.rs"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(code)

    def test_missing_manifest_bin_detected(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "Cargo.toml").write_text('[[bin]]\nname="driver"\npath="src/bin/driver.rs"\n')
            bins, includes, paths, missing = check(root)
            self.assertEqual((bins, includes, paths), (1, 0, 0))
            self.assertEqual(len(missing), 1)
            self.assertIn("missing registered source", missing[0])

    def test_missing_literal_include_detected_before_compilation(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, 'const TEXT: &str = include_str!("../../execution/PROTOCOL.md");\n')
            bins, includes, paths, missing = check(root)
            self.assertEqual((bins, includes, paths), (1, 1, 0))
            self.assertEqual(len(missing), 1)
            self.assertIn("missing include input", missing[0])

    def test_valid_literal_include(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, 'const TEXT: &str = include_str!("../../execution/PROTOCOL.md");\n')
            (root / "execution").mkdir()
            (root / "execution/PROTOCOL.md").write_text("fixture")
            self.assertEqual(check(root), (1, 1, 0, []))

    def test_line_comment_ignored(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, '// include_str!("../../missing.txt")\nfn main() {}\n')
            self.assertEqual(check(root), (1, 0, 0, []))

    def test_include_bytes_and_build_rs(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, 'const X: &[u8] = include_bytes!("../../bytes.dat");\n')
            (root / "bytes.dat").write_bytes(b"hi")
            (root / "build.rs").write_text('include!("generated.rs");\n')
            bins, includes, paths, missing = check(root)
            self.assertEqual((bins, includes, paths), (1, 2, 0))
            self.assertEqual(len(missing), 1)
            self.assertIn("build.rs", missing[0])


    def test_implicit_autobin_multiline_include_missing(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, "fn main() {}")
            implicit = root / "src/bin/n83_jacobian_projector_audit.rs"
            implicit.write_text(
                'const C: &str = include_str!(\n'
                '"../../research/n83_jacobian_projector_20261031/prym-factorization.identity.json"\n'
                ');\n'
            )
            bins, includes, paths, missing = check(root)
            self.assertEqual((bins, includes, paths), (2, 1, 0))
            self.assertEqual(len(missing), 1)
            self.assertIn("n83_jacobian_projector", missing[0])

    def test_implicit_nested_main_detected(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, "fn main() {}")
            nested = root / "src/bin/subcommand/main.rs"
            nested.parent.mkdir(parents=True)
            nested.write_text('const D: &[u8] = include_bytes!("../../../missing.dat");')
            bins, includes, paths, missing = check(root)
            self.assertEqual((bins, includes, paths), (2, 1, 0))
            self.assertEqual(len(missing), 1)

    def test_autobins_false_disables_implicit_roots(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, "fn main() {}")
            (root / "Cargo.toml").write_text(
                '[package]\nname="fixture"\nversion="0.1.0"\nautobins=false\n'
                '[[bin]]\nname="driver"\npath="src/bin/driver.rs"\n'
            )
            (root / "src/bin/implicit.rs").write_text(
                'const S: &str = include_str!("../../missing");'
            )
            self.assertEqual(check(root), (1, 0, 0, []))

    def test_explicit_root_not_double_counted(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, 'const X: &str = include_str!("../../missing");')
            bins, includes, paths, missing = check(root)
            self.assertEqual((bins, includes, paths, len(missing)), (1, 1, 0, 1))

    def test_missing_literal_path_detected_before_compilation(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, '#[path = "../../research/module.rs"]\nmod module;\n')
            bins, includes, paths, missing = check(root, check_paths=True)
            self.assertEqual((bins, includes, paths), (1, 0, 1))
            self.assertEqual(len(missing), 1)
            self.assertIn("missing path module", missing[0])

    def test_valid_literal_path_and_recursive_sibling(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, '#[path = "../../research/module.rs"]\nmod module;\n')
            research = root / "research"
            research.mkdir()
            (research / "module.rs").write_text(
                '#[path = "sibling.rs"]\nmod sibling;\n'
            )
            (research / "sibling.rs").write_text("pub fn fixture() {}\n")
            self.assertEqual(check(root, check_paths=True), (1, 0, 2, []))

    def test_recursive_literal_path_missing(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, '#[path = "../../research/module.rs"]\nmod module;\n')
            research = root / "research"
            research.mkdir()
            (research / "module.rs").write_text(
                '#[path = "sibling.rs"]\nmod sibling;\n'
            )
            bins, includes, paths, missing = check(root, check_paths=True)
            self.assertEqual((bins, includes, paths), (1, 0, 2))
            self.assertEqual(len(missing), 1)
            self.assertIn("research/module.rs", missing[0])

    def test_nested_library_source_path_is_scanned(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, "fn main() {}\n")
            nested = root / "src/cryptanalysis/solver.rs"
            nested.parent.mkdir()
            nested.write_text(
                '#[path = "../../research/backend.rs"]\nmod backend;\n'
            )
            bins, includes, paths, missing = check(root, check_paths=True)
            self.assertEqual((bins, includes, paths), (1, 0, 1))
            self.assertEqual(len(missing), 1)
            self.assertIn("src/cryptanalysis/solver.rs", missing[0])

    def test_default_disabled_feature_path_is_skipped(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(
                root,
                '#[cfg(all(test, feature = "contracts"))]\n'
                '#[path = "../../tests/contracts.rs"]\n'
                'mod contracts;\n',
            )
            (root / "Cargo.toml").write_text(
                '[features]\ndefault=[]\ncontracts=[]\n'
                '[[bin]]\nname="driver"\npath="src/bin/driver.rs"\n'
            )
            self.assertEqual(check(root, check_paths=True), (1, 0, 0, []))

    def test_default_enabled_feature_path_is_checked(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(
                root,
                '#[cfg(all(test, feature = "contracts"))]\n'
                '#[path = "../../tests/contracts.rs"]\n'
                'mod contracts;\n',
            )
            (root / "Cargo.toml").write_text(
                '[features]\ndefault=["contracts"]\ncontracts=[]\n'
                '[[bin]]\nname="driver"\npath="src/bin/driver.rs"\n'
            )
            bins, includes, paths, missing = check(root, check_paths=True)
            self.assertEqual((bins, includes, paths), (1, 0, 1))
            self.assertEqual(len(missing), 1)

    def test_dependency_feature_forward_does_not_enable_local_feature(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(
                root,
                '#[cfg(not(feature = "redis"))]\n'
                '#[path = "../../research/backend.rs"]\n'
                'mod backend;\n',
            )
            (root / "Cargo.toml").write_text(
                '[features]\ndefault=["tls"]\ntls=["redis/tls-native-tls"]\n'
                '[[bin]]\nname="driver"\npath="src/bin/driver.rs"\n'
            )
            bins, includes, paths, missing = check(root, check_paths=True)
            self.assertEqual((bins, includes, paths), (1, 0, 1))
            self.assertEqual(len(missing), 1)

    def test_escaped_cfg_feature_remains_fail_closed(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(
                root,
                '#[cfg(feature = "f\\\\u{6f}o")]\n'
                '#[path = "../../research/backend.rs"]\n'
                'mod backend;\n',
            )
            bins, includes, paths, missing = check(root, check_paths=True)
            self.assertEqual((bins, includes, paths), (1, 0, 1))
            self.assertEqual(len(missing), 1)

    def test_unknown_cfg_remains_fail_closed(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(
                root,
                '#[cfg(target_os = "linux")]\n'
                '#[path = "../../research/platform.rs"]\n'
                'mod platform;\n',
            )
            bins, includes, paths, missing = check(root, check_paths=True)
            self.assertEqual((bins, includes, paths), (1, 0, 1))
            self.assertEqual(len(missing), 1)

    def test_literal_path_scan_is_opt_in(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            self.fixture(root, '#[path = "../../research/module.rs"]\nmod module;\n')
            self.assertEqual(check(root), (1, 0, 0, []))


if __name__ == "__main__":
    unittest.main()
