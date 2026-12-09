# BTMS1 payload-relocation rescue result

Verdict: **RESOURCE_NEIGHBORHOOD_EXHAUSTED**. Every frozen single-edge
relocation was generated and scored. Of 27,889 unique orders, 22,551 beat the
immutable baseline structural score and received exact resource screens. None
met the 4,680-bit peak-payload ceiling, so no order reached rank certification
and no champion exists.

## Complete finite census

| Stage | Orders |
|---|---:|
| raw ordered relocation moves | 28,056 |
| unique non-anchor orders | 27,889 |
| width-12 orders | 23,558 |
| structurally eligible orders | 22,551 |
| non-rank resource survivors | 0 |
| rank-certified / qualified orders | 0 |

The unique-order stream digest is
`5585ec5940164af330f71964d9ebbfbe4cec0c66e8689b4c75844229f18ec6e2`;
the complete eligible resource stream digest is
`0a22cda147e78d83819566a02173a79fc2e199dd3788cfeddd08f5bd4c45784d`.

Payload is the universal blocker:

| Exact regression set | Orders |
|---|---:|
| payload only | 21,816 |
| entries and payload | 733 |
| multiplications and payload | 2 |

All 22,551 candidates pass the addition and coefficient-bit ceilings; 22,549
pass multiplication and 21,818 pass live entries. Zero pass payload. Eligible
payload ranges from 5,823 to 7,103 bits against the frozen 4,680-bit ceiling.

## Closest payload miss

Thirteen orders attain the 5,823-bit minimum. The deterministic first moves
edge 121 from anchor index 153 to index 155, after edges 25 and 18. It retains
width 12 and 57,640 operations, 56,684 additions, 91,618 multiplications, nine
maximum coefficient bits and 6,343 peak entries.

That relocation reduces the failed anchor payload by 320 bits (5.209181%) but
remains 1,143 bits (24.423077%) above baseline. Thus a single relocation can
move the load-bearing precision peak, but not enough to satisfy the frozen
componentwise gate.

The strongest structural order reaches 56,904 operations, saving 15,638
(21.557167%) versus baseline, but retains the anchor's 6,143-bit payload and
also fails.

## Controls and replay

- Both authorized calls exit zero in 99.566 and 101.192 seconds.
- Baseline, candidate, mutation, report and stdout bytes are identical across
  calls; both stderr files are empty.
- Frozen W4 circuit, canonical, 4,096-restart order and full resource hashes
  replay exactly before enumeration.
- The rank-off candidate-anchor screen equals its full audit exactly.
- Tiny full/screen equality passes; a malformed order is rejected; changing
  one exact initial coefficient changes the final count from 16 to 32.
- All reported candidate final counts are 256.

The primary report SHA-256 is
`835be5c6c4a62c9431ede2b40ccf5f999b938e3fcc1eef99ccc9298cb786afc6`.
`SUMMARY.json` is the compact machine-readable result; complete deterministic
rows remain in both raw reports. Runs were local, evidence is stored in Git,
and S3 was not used.

## Claim boundary

This result closes the frozen one-relocation neighborhood only. It does not
prove that all elimination orders fail, does not reopen width five, and does
not establish a multiplier family or complete index-calculus advantage.

The closest-miss structure supports one bounded successor test: freeze a
two-relocation search restricted to the late suffix containing the precision
peak, with width four explicitly treated as training data and every original
resource ceiling unchanged. Such a test needs a separate outcome-free
protocol before implementation or execution. `[pcc:unverified]`
