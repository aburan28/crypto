#!/usr/bin/env python3
"""Fast, offline Cargo source-custody check for CT204 CI.

This is a sparse-checkout scope check, not a Rust compile or correctness proof.
String-literal include!, include_str!, include_bytes! in manifest bin roots and
build.rs are checked. When ``--check-literal-paths`` is requested, literal
``#[path = "..."]`` module attributes are also checked in all materialized
``src/**/*.rs`` files and recursively in their present targets. A path is
skipped only when its adjacent ``cfg`` attributes are provably false under
Cargo's default feature closure; unknown predicates remain in scope. Dynamic
macros, generated paths, and full Rust cfg/module semantics must still be
checked by the actual compiler.
"""

from __future__ import annotations

import re
import sys
import tomllib
from argparse import ArgumentParser
from pathlib import Path

_INCLUDE = re.compile(r'\binclude(?:_str|_bytes)?!\s*\(\s*"([^"\\]+)"\s*\)')
_PATH = re.compile(
    r'(?P<attrs>(?:^[ \t]*#\[[^\]]*\][ \t]*\r?\n)*)'
    r'^[ \t]*#\[\s*path\s*=\s*"(?P<path>[^"\\]+)"\s*\]',
    re.MULTILINE,
)
_CFG = re.compile(r'#\s*\[\s*cfg\s*\((.*?)\)\s*\]', re.DOTALL)
_CFG_TOKEN = re.compile(
    r'\s*(?:([A-Za-z_][A-Za-z0-9_-]*)|("(?:\\.|[^"\\])*")|([(),=]))'
)


def _default_features(manifest: dict) -> set[str]:
    """Return local Cargo features enabled by the manifest's default closure."""

    features = manifest.get("features", {})
    pending = list(features.get("default", []))
    active: set[str] = set()
    while pending:
        item = pending.pop()
        if (
            not isinstance(item, str)
            or item.startswith("dep:")
            or "/" in item
        ):
            continue
        name = item
        if not name or name in active:
            continue
        active.add(name)
        expansion = features.get(name, [])
        if isinstance(expansion, list):
            pending.extend(expansion)
    return active


class _CfgParser:
    """Tiny three-valued parser for the cfg feature forms needed here."""

    def __init__(self, expression: str, active_features: set[str]):
        self.tokens: list[tuple[str, str]] = []
        self.active_features = active_features
        position = 0
        while position < len(expression):
            match = _CFG_TOKEN.match(expression, position)
            if match is None:
                self.tokens = []
                return
            if match.group(1) is not None:
                self.tokens.append(("ident", match.group(1)))
            elif match.group(2) is not None:
                self.tokens.append(("string", match.group(2)[1:-1]))
            else:
                self.tokens.append(("punct", match.group(3)))
            position = match.end()
        self.position = 0

    def _take(self, kind: str, value: str | None = None) -> tuple[str, str] | None:
        if self.position >= len(self.tokens):
            return None
        token = self.tokens[self.position]
        if token[0] != kind or (value is not None and token[1] != value):
            return None
        self.position += 1
        return token

    def parse(self) -> bool | None:
        if not self.tokens:
            return None
        value = self._expression()
        return value if self.position == len(self.tokens) else None

    def _expression(self) -> bool | None:
        identifier = self._take("ident")
        if identifier is None:
            return None
        name = identifier[1]
        if self._take("punct", "=") is not None:
            value = self._take("string")
            if value is None:
                return None
            # Decoding Rust string escapes is outside this lightweight parser.
            # Treat them as unknown so custody remains fail-closed.
            if "\\" in value[1]:
                return None
            return value[1] in self.active_features if name == "feature" else None
        if self._take("punct", "(") is None:
            # Platform flags and `test` are deliberately unknown: the same
            # sparse checkout can be compiled for more than one target kind.
            return None
        arguments: list[bool | None] = []
        if self._take("punct", ")") is None:
            while True:
                arguments.append(self._expression())
                if self._take("punct", ")") is not None:
                    break
                if self._take("punct", ",") is None:
                    return None
        if name == "all":
            if any(value is False for value in arguments):
                return False
            return True if all(value is True for value in arguments) else None
        if name == "any":
            if any(value is True for value in arguments):
                return True
            return False if all(value is False for value in arguments) else None
        if name == "not" and len(arguments) == 1:
            return None if arguments[0] is None else not arguments[0]
        return None


def _inactive_path(attrs: str, active_features: set[str]) -> bool:
    """Whether adjacent cfg attributes prove that a path item is inactive."""

    return any(
        _CfgParser(expression, active_features).parse() is False
        for expression in _CFG.findall(attrs)
    )


def _display(root: Path, path: Path) -> str:
    try:
        return str(path.relative_to(root))
    except ValueError:
        return str(path)


def check(root: Path, *, check_paths: bool = False) -> tuple[int, int, int, list[str]]:
    root = root.resolve()
    manifest = tomllib.loads((root / "Cargo.toml").read_text(encoding="utf-8"))
    bins = manifest.get("bin", [])
    sources = {root / b["path"] for b in bins}
    # Cargo (edition 2021) also auto-discovers src/bin/*.rs and
    # src/bin/*/main.rs even when some [[bin]] entries are registered.
    # The prior guard omitted these and missed n83_jacobian_projector_audit.
    if manifest.get("package", {}).get("autobins", True):
        if (root / "src/main.rs").is_file():
            sources.add(root / "src/main.rs")
        sources.update((root / "src/bin").glob("*.rs"))
        sources.update((root / "src/bin").glob("*/main.rs"))
    sources = sorted(sources)
    bin_count = len(sources)
    # Cargo runs build.rs independently of the target graph.
    if (root / "build.rs").is_file():
        sources.append(root / "build.rs")
    missing: list[str] = []
    scanned = 0
    for source in sources:
        if not source.is_file():
            missing.append(f"missing registered source: {source.relative_to(root)}")
            continue
        contents = source.read_text(encoding="utf-8")
        for match in _INCLUDE.finditer(contents):
            # Avoid a common false-positive form in line comments. This is
            # not a complete Rust lexer; the compiler remains authoritative.
            line = contents[contents.rfind("\n", 0, match.start()) + 1 : match.start()]
            if line.lstrip().startswith("//"):
                continue
            scanned += 1
            reference = source.parent / match.group(1)
            if not reference.is_file():
                missing.append(
                    f"missing include input: {source.relative_to(root)} -> {match.group(1)}"
                )
    path_scanned = 0
    if not check_paths:
        return bin_count, scanned, path_scanned, missing
    active_features = _default_features(manifest)
    # The workflow materializes all of src/. Scanning it directly catches
    # literal paths nested under the library module graph without attempting
    # to reimplement Rust's complete `mod` resolver. Present path targets are
    # queued recursively because an external module can name sibling modules.
    queue = sorted((root / "src").rglob("*.rs"))
    queue.extend(source for source in sources if source.suffix == ".rs")
    seen: set[Path] = set()
    while queue:
        source = queue.pop()
        source = source.resolve()
        if source in seen or not source.is_file():
            continue
        seen.add(source)
        contents = source.read_text(encoding="utf-8")
        for match in _PATH.finditer(contents):
            if _inactive_path(match.group("attrs"), active_features):
                continue
            path_scanned += 1
            reference = (source.parent / match.group("path")).resolve()
            if not reference.is_file():
                missing.append(
                    f"missing path module: {_display(root, source)} -> {match.group('path')}"
                )
            elif reference.suffix == ".rs" and reference not in seen:
                queue.append(reference)
    return bin_count, scanned, path_scanned, missing


def main() -> int:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check-literal-paths",
        action="store_true",
        help="also validate literal Rust #[path] module attributes",
    )
    parser.add_argument("root", nargs="?", default=".")
    args = parser.parse_args()
    bins, includes, paths, missing = check(
        Path(args.root), check_paths=args.check_literal_paths
    )
    print(
        f"CT211 preflight: {bins} explicit/auto-discovered Cargo binaries, "
        f"{includes} literal includes and {paths} active literal path modules checked"
    )
    for item in missing:
        print(f"ERROR: {item}", file=sys.stderr)
    if missing:
        print("CT211: sparse checkout incomplete; Rust test not invoked", file=sys.stderr)
    else:
        print("CT211: checkout source preflight passed (not Rust compilation)")
    return 1 if missing else 0


if __name__ == "__main__":
    raise SystemExit(main())
