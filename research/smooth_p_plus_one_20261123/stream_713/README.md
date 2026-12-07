# Retained stream: 713 records

This directory publishes the existing smooth-p-plus-one native stream captured
in November 2026. It contains **713 JSON object records**, in their original
order, occupying **3,054,832 bytes** when restored. The transfer preserves
duplicates, failed attempts and incomplete outputs. It does not run or
reinterpret the experiments.

Original SHA-256:
`36e8a74c2d05500a191b49c01560b47c453602cd6d10400db7a1577fc7b36e0b`.

From the repository root, restore and check the file:

```sh
python3 tools/artifacts/artifacts.py pull research/smooth_p_plus_one_20261123/stream_713 --source git
python3 tools/artifacts/artifacts.py verify research/smooth_p_plus_one_20261123/stream_713
cd research/smooth_p_plus_one_20261123/stream_713
sha256sum -c SHA256SUMS
wc -l live-native.jsonl
```

The final command prints `713`. The artifact reader checks the original byte
count and SHA-256 before installing `live-native.jsonl`. The hydrated file is
ignored by Git; `.artifacts.json` preserves its original identity.

For a direct download, use the
[gzip payload](../../../.artifacts/recovery/36e8a74c2d05500a191b49c01560b47c453602cd6d10400db7a1577fc7b36e0b-smooth-p-plus-one-713.jsonl.gz)
and decompress it with `gzip -dc PAYLOAD.jsonl.gz > live-native.jsonl`.
The payload uses the repository's established
[Git recovery format](../../../.artifacts/recovery/README.md), with gzip time
set to zero. It is a retained copy in Git; no external-store upload is implied.

The records have several schemas and include attempt, summary, accounting,
replay, fiber-audit and retained solver-input diagnostics. Their original
scientific scope and limitations remain in the
[study reports](../README.md). This publication checks file integrity and
retrievability; it adds no research sample or performance claim.

Sources checked for the packaging approach: [artifact policy](../../../docs/artifacts.md),
[recovery documentation](../../../.artifacts/recovery/README.md), and
[maintained reader](../../../tools/artifacts/artifacts.py), at base
`7df64e11d21c47c06963898063e5b78b9346389c`.
