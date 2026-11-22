"""Optional RCKangaroo subprocess backend for secp256k1 interval logarithms.

This module also runs directly, without loading the 64-bit C library.
Execution records contain process wall time; upstream does not expose the
single-target online timing boundary required for a paired speed comparison.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Optional, Tuple

UPSTREAM_URL = "https://github.com/RetiredC/RCKangaroo"
UPSTREAM_COMMIT = "618473acd7f5e696be5ec4f8377c18cc55c1361c"
FIELD_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
SUBGROUP_R = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
GENERATOR = (
    0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
    0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
)
Point = Tuple[int, int]


def _add(a: Optional[Point], b: Optional[Point]) -> Optional[Point]:
    if a is None:
        return b
    if b is None:
        return a
    x, y = a
    u, v = b
    if x == u and (y + v) % FIELD_P == 0:
        return None
    slope = (
        (3 * x * x) * pow(2 * y, -1, FIELD_P) if a == b else (v - y) * pow(u - x, -1, FIELD_P)
    ) % FIELD_P
    nx = (slope * slope - x - u) % FIELD_P
    return nx, (slope * (x - nx) - y) % FIELD_P


def secp256k1_public_key(scalar: int) -> str:
    """Derive a compressed public key for independent result replay.

    Variable-time reference arithmetic for public research fixtures/results.
    """
    if type(scalar) is not int or not 1 <= scalar < SUBGROUP_R:
        raise ValueError("scalar must be in [1, secp256k1 subgroup order)")
    result = None
    point = GENERATOR
    while scalar:
        if scalar & 1:
            result = _add(result, point)
        point = _add(point, point)
        scalar >>= 1
    assert result is not None
    return f"{2 + (result[1] & 1):02x}{result[0]:064x}"


def _public_key(text: str) -> str:
    if not isinstance(text, str) or not re.fullmatch(r"[0-9a-fA-F]+", text):
        raise ValueError("public_key must be a SEC1 hexadecimal public key")
    raw = bytes.fromhex(text) if len(text) in (66, 130) else b""
    if len(raw) == 33 and raw[0] in (2, 3):
        x = int.from_bytes(raw[1:], "big")
        rhs = (x**3 + 7) % FIELD_P
        y = pow(rhs, (FIELD_P + 1) // 4, FIELD_P)
        if y % 2 != raw[0] % 2:
            y = FIELD_P - y
    elif len(raw) == 65 and raw[0] == 4:
        x = int.from_bytes(raw[1:33], "big")
        y = int.from_bytes(raw[33:], "big")
    else:
        raise ValueError("expected a compressed or uncompressed SEC1 public key")
    if not (0 <= x < FIELD_P and 0 <= y < FIELD_P and y * y % FIELD_P == (x**3 + 7) % FIELD_P):
        raise ValueError("public key is not on secp256k1")
    return f"{2 + (y & 1):02x}{x:064x}"


@dataclass(frozen=True)
class RCKangarooResult:
    """Verified answer or explicit execution failure, with retained artifacts."""

    status: str
    scalar_hex: Optional[str]
    verified: bool
    public_key: str
    start_hex: str
    range_bits: int
    command: tuple[str, ...]
    returncode: Optional[int]
    process_seconds: float
    verification_seconds: float
    online_seconds: Optional[float]
    executable_sha256: str
    artifact_dir: str


def rckangaroo_solve(
    public_key: str,
    start: int,
    range_bits: int,
    *,
    artifact_dir: str,
    executable: Optional[str] = None,
    gpu: str = "0",
    dp_bits: int = 16,
    max_multiplier: float = 5.0,
    timeout: float = 300.0,
) -> RCKangarooResult:
    """Solve one target in ``[start, start + 2**range_bits)`` with RCKangaroo.

    The artifact directory must be new. A bounded upstream process runs in it,
    with fresh RESULTS.TXT and its cubin resources copied beside the logs.
    ``max_multiplier`` is upstream's multiplier on its estimated operation
    count, including its empirical DP-overhead correction. ``timeout`` also
    bounds startup, search and worker drain. Every answer is replayed here.
    """
    key = _public_key(public_key)
    if type(range_bits) is not int or not 32 <= range_bits <= 170:
        raise ValueError("range_bits must be an integer in [32, 170]")
    if type(start) is not int or not 1 <= start < start + (1 << range_bits) <= SUBGROUP_R:
        raise ValueError("interval must lie within [1, secp256k1 subgroup order)")
    if type(dp_bits) is not int or not 14 <= dp_bits <= 32:
        raise ValueError("dp_bits must be an integer in [14, 32]")
    if not isinstance(gpu, str) or not re.fullmatch(r"[0-9]+", gpu):
        raise ValueError("gpu must be upstream's device digit list, e.g. '0' or '035'")
    if not math.isfinite(max_multiplier) or max_multiplier < 0.001:
        raise ValueError("max_multiplier must be finite and at least 0.001")
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("timeout must be finite and positive")
    binary = executable or os.environ.get("RCKANGAROO_BIN", "rckangaroo")
    found = shutil.which(binary)
    if found is None:
        raise FileNotFoundError("RCKangaroo executable not found; set RCKANGAROO_BIN")
    binary_path = Path(found).resolve()
    work = Path(artifact_dir).resolve()
    work.mkdir(parents=True, exist_ok=False)
    # Upstream loads these by relative name, including on Windows.
    resources = {}
    for name in ("kernel_sm89.cubin", "kernel_sm120.cubin"):
        source = binary_path.parent / name
        if source.is_file():
            shutil.copyfile(source, work / name)
            resources[name] = hashlib.sha256(source.read_bytes()).hexdigest()
    digest = hashlib.sha256(binary_path.read_bytes()).hexdigest()
    command = (
        str(binary_path),
        "-gpu",
        gpu,
        "-dp",
        str(dp_bits),
        "-range",
        str(range_bits),
        "-start",
        f"{start:x}",
        "-pubkey",
        key,
        "-max",
        str(max_multiplier),
    )
    request = {
        "backend": "rckangaroo",
        "curve": "secp256k1",
        "public_key": key,
        "start_hex": f"{start:x}",
        "range_bits": range_bits,
        "command": command,
        "timeout_seconds": timeout,
        "executable_sha256": digest,
        "resources_sha256": resources,
        "adapter_upstream_commit": UPSTREAM_COMMIT,
        "timing_boundary": "process launch through exit; verification recorded separately",
    }
    (work / "request.json").write_text(json.dumps(request, indent=2) + "\n")
    status = "backend_error"
    returncode = None
    began = time.perf_counter()
    with (work / "stdout.log").open("w") as log:
        try:
            process = subprocess.run(
                command,
                cwd=work,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=timeout,
                check=False,
            )
            returncode = process.returncode
        except subprocess.TimeoutExpired:
            status = "timeout"
        except OSError as error:
            log.write(f"\nProcess launch failed: {error}\n")
    elapsed = time.perf_counter() - began
    output = (work / "stdout.log").read_text(errors="replace")
    verified = False
    scalar_hex = None
    verification_start = time.perf_counter()
    if status != "timeout":
        answers = re.findall(r"^PRIVATE KEY:\s*([0-9a-fA-F]{1,64})\s*$", output, re.MULTILINE)
        result_file = work / "RESULTS.TXT"
        if result_file.is_file():
            answers += re.findall(
                r"^PRIVATE KEY:\s*([0-9a-fA-F]{1,64})\s*$",
                result_file.read_text(errors="replace"),
                re.MULTILINE,
            )
        if answers:
            values = {int(answer, 16) for answer in answers}
            if len(values) == 1:
                scalar = values.pop()
                verified = (
                    start <= scalar < start + (1 << range_bits)
                    and secp256k1_public_key(scalar) == key
                )
                if verified:
                    scalar_hex = f"{scalar:064x}"
            status = "solved" if verified and returncode == 0 else "invalid_result"
        elif "No supported GPUs detected" in output:
            status = "unavailable"
        elif "Operations limit reached" in output:
            status = "operation_limit"
    result = RCKangarooResult(
        status,
        scalar_hex,
        verified,
        key,
        f"{start:x}",
        range_bits,
        command,
        returncode,
        elapsed,
        time.perf_counter() - verification_start,
        None,
        digest,
        str(work),
    )
    (work / "result.json").write_text(json.dumps(asdict(result), indent=2) + "\n")
    return result


def main() -> int:
    """Run the standalone JSON CLI, including on hosts without the C library."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pubkey", required=True)
    parser.add_argument(
        "--start", required=True, type=lambda text: int(text, 16), help="hex scalar"
    )
    parser.add_argument("--range-bits", required=True, type=int)
    parser.add_argument("--artifacts", required=True)
    parser.add_argument("--executable")
    parser.add_argument("--gpu", default="0")
    parser.add_argument("--dp-bits", type=int, default=16)
    parser.add_argument("--max-multiplier", type=float, default=5.0)
    parser.add_argument("--timeout", type=float, default=300.0)
    args = parser.parse_args()
    try:
        result = rckangaroo_solve(
            args.pubkey,
            args.start,
            args.range_bits,
            artifact_dir=args.artifacts,
            executable=args.executable,
            gpu=args.gpu,
            dp_bits=args.dp_bits,
            max_multiplier=args.max_multiplier,
            timeout=args.timeout,
        )
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print(json.dumps(asdict(result)))
    return 0 if result.status == "solved" else 1


if __name__ == "__main__":
    raise SystemExit(main())
