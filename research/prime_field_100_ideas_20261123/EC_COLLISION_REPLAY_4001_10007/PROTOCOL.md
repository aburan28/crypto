# Frozen direct-collision audit of F4001/F10007 #75/#76 panels

Frozen 2026-11-28 before audit compilation/execution. Conductor conflict check was clear; T-13375 claimed this unique directory. The 12-case [F4001 panel](../WS68_LP_SCALE_075_076_084/PROTOCOL.md) and 12-case [F10007 panel](../WS68_LP_INDEPENDENT_075_076_084/PROTOCOL.md) are present in the integrated worktree `/Volumes/SSD990-2/crypto-ec100-next-experiments-20261128` at head `7444f09391de457b6f0687a6596c5d511c21d468`; no candidate, case, or source file is changed. `INPUT_SHA256SUMS` contains SHA-256 for exactly 48 frozen candidate/case stdout files and has SHA-256 `7bd70a966def9b1f087cc9e6030fa53cd926bd81cfd5469a509d03c786fe377f`. The F4001 and F10007 prior verifier arithmetic sources have SHA-256 `05a68b65b120b6eacb478f55b9e5c85fe4e6a5d43554c95ff2858528254baf22` and `221411fa4b9080b0b7fe701687b90b2db24b5f863c9594dc83ee66b68a5617f3` respectively.

The two field-specific audit sources copy the respective independent verifier's EC arithmetic, source parser and large-column filter, then include one common frozen audit tail. SHA-256: `audit4001.rs` `b6be4fed92d0d0c5f9237e3a888874ab625cedbaec4c39289a0569c997126070`; `audit10007.rs` `5b5c86f6bab0ba1e4cdae18c473d1b1d87fc7b13a1c645391600e857099778ce`; `audit_tail.rs` `39151a6d1badc1003a8e5107abd5280909fac127a271ce6c89f5664aa2a6e611`. Their only input path argument is the integrated research directory; the 48 file hashes and content are frozen independently of that path.

For each case, parse every one of the 768 recorded `(a,b,P)` candidates, check the original point identity `P=[a]G+[b]Q` over the exact prime-order curve, and compare all accepted full-only/partial source rows to deterministic pair-table lookups on those same ordered points. Recheck each source point and every completed EC identity, recompute final base/augmented ranks and target pins. Scan the same ordered candidates for the first repeated point and first collision with `b2-b1` invertible modulo subgroup order; derive `log_G Q=(a1-a2)/(b2-b1)` and require `[log]G=Q`. Record zero-based earlier/later trials, coefficient pairs, common point and scalar. After every accepted source prefix in each arm, rerun large-column elimination, add the known generator anchor, recompute ranks, and record the first target pin and first full base/augmented rank. Censored full-only arms remain censored; no outcome-dependent row or target choice is permitted. The post-run collision hash and repeated prefix work are additional baseline costs absent from original panel cost vectors.

The repository checkpoint gate is unavailable due missing `.resume/RESUME.md`; the user's explicit bounded local bypass applies. Public synthetic curves only, no cloud spend. Compile each native Rust 2021 source once, run each once under a 60-second cap, preserve stdout/stderr/exit and any failures. Run from this isolated repo root with the integrated research directory as the sole argument:

`rustc --edition=2021 -O research/prime_field_100_ideas_20261123/EC_COLLISION_REPLAY_4001_10007/audit4001.rs -o /tmp/ec_collision_4001_20261128.bin`

`rustc --edition=2021 -O research/prime_field_100_ideas_20261123/EC_COLLISION_REPLAY_4001_10007/audit10007.rs -o /tmp/ec_collision_10007_20261128.bin`

`timeout 60 /tmp/ec_collision_4001_20261128.bin /Volumes/SSD990-2/crypto-ec100-next-experiments-20261128/research/prime_field_100_ideas_20261123`

`timeout 60 /tmp/ec_collision_10007_20261128.bin /Volumes/SSD990-2/crypto-ec100-next-experiments-20261128/research/prime_field_100_ideas_20261123`

Capture each command's stdout/stderr/exit in this directory. No outcome is admitted at this freeze point.

## V1 compile failure, preserved

The first frozen F4001 compile exited 1 before any audit run. Rust E0282 requires an explicit `HashMap<Pt,Candidate>` type in `first_collision`; `compile4001.stderr` preserves the diagnostic and `compile4001.exit` contains `1`. The frozen V1 source and inputs are unchanged. No F10007 compile or either run occurred under V1. A separate V2 parser/type-inference repair will state and hash its source before any V2 invocation.
