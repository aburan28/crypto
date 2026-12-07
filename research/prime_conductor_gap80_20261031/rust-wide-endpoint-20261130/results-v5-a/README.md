# Full-width Rust cofactor projector qualified

[pcc:unverified] The new Rust binary and independent PARI replay pass3,040 full scalar products over four models/three prime fields, plus the corresponding low64/low128 control outputs. All304 actual-cofactor/q-membership checks and40 identity cases pass. The actual80-bit source cofactor is130 bits. All1,487 narrow products match the legacy routine's exact coordinates and counters.

| Model | Field bits | Deliberate low64 results differing from full | Deliberate low128 results differing from full |
|---|---:|---:|---:|
| Complete order205 finite control | 8 | 816 | 408 |
| Actual source44 | 90 | 160 | 128 |
| Actual target44 | 90 | 160 | 128 |
| Actual source80 | 161 | 192 | 160 |

These are expected rejections of incorrect truncated implementations; the full Rust products all match independent GP. The panel includes ambient points before subgroup projection, identity, actual h and high-bit scalars through251 bits. No reduction of an ambient scalar modulo the subgroup order is used.

The complete finite solver control also passes: all40 nonzero order41 targets recovered with each of rho, cold BSGS and bounded signed-two-sum IC,120 recoveries total. All160 scalar outputs and relation/rank witnesses pass505 independent GP checks. No main80-bit endpoint ECDLP or timing comparison is claimed. Raw correctness clocks remain unused. [pcc:unverified]

Two failed builds and two failed fixture/interface trials remain preserved. Missing frozen source/data dependencies were repaired with an exact transitive f13 Git copier. GP infinity and native decimal/hex interfaces were corrected explicitly without changing the compiled arithmetic, points, scalars, cohort or acceptance conditions. The successful trial uses the unchanged binary from build-c; its seven positive stages and wrapper exit0 with empty positive-stage stderr.

Whole [raw archive](../qualify-v5-a.tar.xz),94444B,SHA256 2036c35ead4a154da0685b4fac6265f98d417a7db69c62df00d28f01aa2f89a2, retains all input representations, native partial rows, full/truncated coordinates/counters, finite solver outputs/witnesses, commands/statuses/hashes/UTC/environment and GP certificates. Internal manifest, extraction and exact deterministic repack pass. Archive exceeds64KiB; the owner's existing task-scoped Git custody fallback preserves the whole payload, with no splitting/raw rewriting/localS3upload claim. Shared CI mirror access remains unresolved; no full-root-green claim.

[Additive evidence](evidence.json), [success hashes](../qualified-wide.sha256), [build receipt](../build-c-outcome.json), [actual report](report.pdf), [frozen source protocol](../protocol.pdf). Native SHA256 1e65e0ef6925193274bb645be725ce3181bf08a1eb78716a22c6a20b431c9be3, compiled1305c7fd19 from exactf13 production backend. Actual qualification checkpoint00492e23e4. Every actual report page is visually inspected. Historical native pending flags remain unchanged snapshots. [pcc:unverified]

This completes full-width cofactor qualification. Compact-point membership/projection integration, global quotient/End certification, conventional80-bit Weierstrass coordinates and matched80-bit endpoint ECDLP remain open. Full conventional crossing plus endpoint measurements remains44 bits. No timing/speed/novelty/world-record/full-bit-cost claim.
