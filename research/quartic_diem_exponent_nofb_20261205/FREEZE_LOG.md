# Freeze log

- Freeze 1: 2026-12-06T00:18:51Z. frozen.sha256 written over PROTOCOL.md analyze.py render.py run_panelA.sh run_search.sh seeds.json.
  Binary hash in binary.sha256 and source state in source_state.txt were written before this. No Panel A, search or 262147 run existed.
- 2026-12-06T00:18:51Z: run_search.sh started (3 workers). 00:18:53Z: run_panelA.sh started (1 thread). Contention: only these (ctx files in raw/).
- 2026-12-06T00:39:41Z: Panel A finished (160 runs). `analyze.py stage1`: **C0 FAILED, 0 of 160 rows identical** (cantor_mul differs on all 160, cantor_inv on 34; see c0.json, c0_diff.md).
  Per PROTOCOL.md section 3: no PREDICTION.md, no freeze 2, no Panel B, no q = 262147 run. The search was left running (admission only, no solver rows); it ends by 04:18:51Z.
