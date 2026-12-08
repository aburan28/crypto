# Freeze log

- Freeze 1: 2026-12-06T00:18:51Z. frozen.sha256 written over PROTOCOL.md analyze.py render.py run_panelA.sh run_search.sh seeds.json.
  Binary hash in binary.sha256 and source state in source_state.txt were written before this. No Panel A, search or 262147 run existed.
- 2026-12-06T00:18:51Z: run_search.sh started (3 workers). 00:18:53Z: run_panelA.sh started (1 thread). Contention: only these (ctx files in raw/).
- 2026-12-06T00:39:41Z: Panel A finished (160 runs). `analyze.py stage1`: **C0 FAILED, 0 of 160 rows identical** (cantor_mul differs on all 160, cantor_inv on 34; see c0.json, c0_diff.md).
  Per PROTOCOL.md section 3: no PREDICTION.md, no freeze 2, no Panel B, no q = 262147 run. The search was left running (admission only, no solver rows); it ends by 04:18:51Z.
- Freeze 1 files committed to git by the coordinator: commit 276883eb02 (R14 freeze 1; the coordinator first reported 0b8bbf3926, which is no longer on the branch after it was restarted from main).
- 2026-12-06T00:47:23Z: search stopped by me (pkill of run_search.sh, PIDs 9389 9399 9400 9402, and its genus_ladder children). Chunks 0..26 (seeds 93..173) completed with exit 0; chunks 27, 28, 29 (seeds 174/175/176, 177/178/179, 180/181/182) were killed mid-way: their tested range is unknown, they emitted no instance. Admitted: 103, 113, 155 (plus known 92). Rejected seeds 1..91 known from the earlier search; 93..173 minus those three rejected.
- Freeze 1b: 2026-12-06T00:47:54Z. AMENDMENT1.md written (C0 re-defined, fpm added); amended analyze.py and AMENDMENT1.md hashes appended to frozen.sha256 (the earlier analyze.py line there is the superseded freeze-1 version). Order slip: stage 1 was run once before AMENDMENT1.md was written; no 262147 data existed.
- Freeze 2: 2026-12-06T00:48:13Z. PREDICTION.md, prediction.json, run_panelB.sh, seeds_panelB.json hashed into frozen.sha256. Panel B follows; no 262147 solver run existed before this line.
