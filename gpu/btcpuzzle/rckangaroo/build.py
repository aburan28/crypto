#!/usr/bin/env python3
"""Build the pinned local RCKangaroo sources, including host database optimizations."""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def materialize(destination, variant="optimized"):
    """Copy verified sources, optionally restoring a reference with reverse patches."""
    manifest = json.loads((ROOT / "upstream.json").read_text())
    for name, expected in manifest["vendor_sha256"].items():
        if sha256(ROOT / "vendor" / name) != expected:
            raise ValueError(f"vendored source hash mismatch: {name}")
    shutil.copytree(ROOT / "vendor", destination)
    if variant in ("reference", "upstream"):
        subprocess.run(
            ["patch", "--batch", "-R", "-p1", "-i", str(ROOT / "patches/sparse-db.patch")],
            cwd=destination,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
    if variant == "upstream":
        subprocess.run(
            ["patch", "--batch", "-R", "-p1", "-i", str(ROOT / "patches/portable-host.patch")],
            cwd=destination,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        # Upstream uses CRLF in these files; patch operates on normalized text.
        for name, expected in manifest["original_sha256"].items():
            path = destination / name
            if sha256(path) != expected:
                crlf = path.read_bytes().replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
                if hashlib.sha256(crlf).hexdigest() != expected:
                    raise ValueError(f"restored upstream hash mismatch: {name}")
                path.write_bytes(crlf)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination", required=True, type=Path, help="new build directory")
    parser.add_argument("--variant", choices=("optimized", "upstream"), default="optimized")
    parser.add_argument("--cuda-root", type=Path, default=Path("/usr/local/cuda-12.8"))
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--fetch-only", "--source-only", dest="source_only", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    output = args.destination.resolve()
    output.mkdir(parents=True, exist_ok=False)
    receipt = {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "variant": args.variant,
        "commands": [],
        "status": "preparing",
    }

    def run(command):
        receipt["commands"].append(command)
        with (output / "build.log").open("a") as log:
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)

    try:
        manifest = materialize(output / "source", args.variant)
        receipt.update(
            upstream=manifest["url"], commit=manifest["commit"], license=manifest["license"]
        )
        receipt["source_sha256"] = {p.name: sha256(p) for p in (output / "source").iterdir()}
        receipt["patches_sha256"] = {p.name: sha256(p) for p in (ROOT / "patches").glob("*.patch")}
        receipt["status"] = "sources_ready"
        if not args.source_only:
            if platform.system() != "Linux" or platform.machine() not in ("x86_64", "AMD64"):
                raise RuntimeError("full upstream solver requires x86-64 Linux and NVIDIA CUDA")
            cuda = args.cuda_root.resolve()
            if not (cuda / "bin/nvcc").is_file():
                raise RuntimeError("nvcc missing under --cuda-root")
            run([str(cuda / "bin/nvcc"), "--version"])
            run(
                [
                    "cmake",
                    "-S",
                    str(output / "source"),
                    "-B",
                    str(output / "build"),
                    "-DCMAKE_BUILD_TYPE=Release",
                    f"-DCUDAToolkit_ROOT={cuda}",
                    f"-DCMAKE_CUDA_COMPILER={cuda / 'bin/nvcc'}",
                ]
            )
            run(["cmake", "--build", str(output / "build"), "--parallel", str(args.jobs)])
            binary = output / "build/bin/rckangaroo"
            if not binary.is_file():
                raise RuntimeError("build did not produce bin/rckangaroo")
            for name in ("kernel_sm89.cubin", "kernel_sm120.cubin", "LICENSE.TXT"):
                shutil.copyfile(output / "source" / name, binary.parent / name)
            receipt.update(status="built", executable=str(binary), executable_sha256=sha256(binary))
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        receipt.update(status="failed", error=str(error))
    (output / "build-receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(
        json.dumps(
            {k: v for k, v in receipt.items() if k not in ("source_sha256", "commands")}, indent=2
        )
    )
    return 1 if receipt["status"] == "failed" else 0


if __name__ == "__main__":
    raise SystemExit(main())
