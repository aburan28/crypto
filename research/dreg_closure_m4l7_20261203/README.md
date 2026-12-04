# The B1 (m = 4, ℓ = 7) unsat panel exists (2026-12-03)

**Kind.** draw generation + panel record; no closure measurement yet.
**Supersedes** the "no draws exist" premise in
`research/next_leads_20261202/notes/m4_l7_closure.md`.

## Generation

The pre-registered stream was generated with the repository's `dreg_ladder`:

```text
dreg_ladder --cells 17:7:3 --m 4 --unsat 4 --ffd-max 3 \
  --max-draws 4096 --seed 20261018 --shard I/8
```

with `F4_F2_MAX_ROWS=350000 F4_F2_MAX_COLS=350000`, eight shards. The eight shard
outputs concatenated (in draw order) are the 4,096-draw stream; the shard files are
in `/Volumes/SSD990/llm/tmp/opencode/m4l7/` (not committed).

**Cost correction.** Sampling a draw and counting its solutions costs **0.3 s/draw**
(`secs` in the JSON), not the 70–150 s/draw quoted in the scope note; that figure is the
closure *measurement* cost, which only runs on unsatisfiable draws. The 4,096-draw stream
finishes in minutes on eight shards.

## Result: 12 unsat draws

The 4,096-draw stream contains **12 unsatisfiable draws** (rate 0.293%):

```text
433 514 839 1175 1419 1521 2535 2539 3039 3455 3530 3957
```

All twelve have `solutions = 0`, `outcome = at_least degree 4`, `ffd = 3`: the degree-3
measurement does not refute them, so the solving degree is ≥ 4. The four-unsat quota stops
the *sequential* run at draw 1175; the shard mode does not stop, which is why the full
stream has twelve.

The panel is `draws/b1_17_7_unsat.jsonl` (12 lines, one per unsat draw, with `v_basis`
and `x_r`), sha256
`541e60cbb092f7e997e6fd2ebaf438004a117cf4f49b4ede80bf2e0635a0ad91`.

## Next: the degree-4 closure

Measure one or two of these draws with `pe_closure` at `--degree 4` (`--order low
--restrict`), as scoped in the m4_l7 note. The B1 memory estimates are 31–45 GB (pe) and
19–25 GB (restricted); the 48 GiB host currently has about 18 GiB available and 5.8 GB
disk, so the run needs either a freed host or the ≥200 GB host. The generation blocker is
gone; the remaining blocker is the closure memory.
