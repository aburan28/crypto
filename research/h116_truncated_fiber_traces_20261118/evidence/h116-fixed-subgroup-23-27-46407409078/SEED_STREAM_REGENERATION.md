# Seed-stream regeneration receipt

The qualified scorer deterministically derives every seed-receipt row from
its frozen source constants, the curve slug, the replicate or feature index,
and the reconstructed model ledger. The original retained GitHub artifacts
contain `seed-streams.tsv`; its exact receipt is:

```text
rows     20520
bytes    1410106
sha256   bc051fe6cb5375608155ae9a999ea1a049452139b1d7b391aebd47fa71621c0a
schema   h116-fixed-subgroup-23-27-seed-streams/v1
```

The original file is not duplicated inline because the repository artifact
policy assigns its compressed representation to the content-addressed store,
whose configured AWS credential was invalid during PR publication. The
original artifact manifest, result receipt and replay receipt remain tracked.
The complete TSV is reproducible without fitting or choosing any value after
the result:

```bash
pkg=research/h116_truncated_fiber_traces_20261118/evidence/h116-fixed-subgroup-23-27-46407409078
xz -dc "$pkg/models.bin.xz" > /tmp/h116-models.bin
python3 research/h116_truncated_fiber_traces_20261118/h116_ledger_columnar.py \
  unpack /tmp/h116-models.bin /tmp/h116-models.tsv
rustc +1.100.0 --edition=2021 -O -D warnings \
  research/h116_truncated_fiber_traces_20261118/h116_fixed_subgroup_23_27.rs \
  -o /tmp/h116-fixed-subgroup-scorer
/tmp/h116-fixed-subgroup-scorer --run /tmp/h116-result.json \
  /tmp/h116-models.tsv /tmp/h116-seed-streams.tsv
cmp /tmp/h116-result.json "$pkg/result.json"
printf '%s  %s\n' \
  bc051fe6cb5375608155ae9a999ea1a049452139b1d7b391aebd47fa71621c0a \
  /tmp/h116-seed-streams.tsv | sha256sum -c -
```

During custody import, the retained build artifact's scorer regenerated both
`result.json` and the 1,410,106-byte seed stream byte for byte from the tracked
model ledger. This local replay is not signed PCC verification.
[pcc:unverified]
