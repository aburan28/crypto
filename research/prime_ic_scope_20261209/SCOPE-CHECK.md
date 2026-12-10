# Iteration 6 — finite-size scope check of the Liu-Zhang-Ren deterministic claim

**Date:** 2026-12-09. **Check:** `scope_check.py` (run output below); every
statement `[pcc:unverified]` where it is our arithmetic, cited where it is the
sources'.

## Sources and quoted spec

- Liu-Zhang-Ren, *A Deterministic Subexponential-time Algorithm for the
  Discrete Logarithm Problem*, opencryptology.org/2026/3020 (record updated
  Dec 3, 2026; PDF inspected dated Nov 23). Claim: deterministic `p^o(1)` for
  prime-order elliptic curves over `F_p`, conditional on the stated
  tensor-contraction construction.
- Saroha, cost critique, opencryptology.org/2026/3145 (Dec 2026): Theorem 4.2
  claims the specified algorithm takes more work than exhaustive search on the
  stated group classes for `2^20 <= p < 2^(2^(2^524279))`.
- The lab's parameter check and PDF SHAs:
  `crypto:research/prime_cube_threshold_20261207/DETERMINISTIC_LEAD_REVIEW.md`
  (LZR PDF SHA-256 `a3dce4f9...`, Saroha `4e47e35e...`); the review warns the
  web PDF text extraction inverted ceiling/floor symbols, so the spec below is
  taken from the review's quotation, not re-extracted.

Spec as quoted: `b = ceil(log2 p)`; `m = max(2, ceil(ceil(log2(b+2))^(1/4)))`;
Saroha's residual-network bound `rho <= log2(4m)`; preprint `eps = 2^-17`. The
review states the recursion "cannot start under the critique's stated
interface" but does not quote that interface verbatim; **the initiability
threshold `tau` on `rho` is therefore an explicit assumption here**
(`tau = 17 = log2(1/eps)`, and `tau = 4` for completeness).

## Run output

```text
review parameter check: PASS
m breakpoints (smallest b with m >= k):
  m >= 3:  b >= 65535  (= 2^16-class bound)
  m >= 4:  b >= 2417851639229258349412351  (= 2^81-class bound)
  m >= 5:  b >= 115792089237316195423570985008687907853269984665640564039457584007913129639935  (= 2^256-class bound)
  m >= 6:  b >= 139234637988958594318883410818490335842688858253435056475195084164406590796163250320615014993816265862385324388842602762167013693889631286567769205313788274787963704661873320009853338386431  (= 2^625-class bound)

| b range | m | rho_max = log2(4m) | startable @ tau=17 | startable @ tau=4 |
|---|---|---|---|---|
| 1 .. 65534 | 2 | 3.000 | no | no |
| 65535 .. 2417851639229258349412350 | 3 | 3.585 | no | no |
| 2417851639229258349412351 .. 115792089237316195423570985008687907853269984665640564039457584007913129639934 | 4 | 4.000 | no | yes |
```

## Conclusion

For every `b < 2^81 - 1` - i.e. every prime `p` below `2^(2^81)`, astronomically
beyond any field anyone will run - `m <= 3`, hence `rho <= log2(12) ~ 3.585`,
so the specified recursion cannot start under any interface threshold
`tau >= 4`, in particular the review's `tau = 17 = log2(1/eps)` with
`eps = 2^-17`. **The claim's finite costs are vacuous at every feasible field
size**; the critique's Theorem 4.2 scope ("more work than exhaustive search")
is consistent with, and subsumed by, this scope statement.

## What this does NOT verify

- The cost theorem itself, the tensor-contraction premise, or correctness;
  the scope check covers parameter arithmetic and the recursion-start
  interface only.
- Any later revision of the preprint (record updated Dec 3; PDF inspected
  dated Nov 23) or of Saroha's critique.
- The Kaarelson fixed-m theorem and the Sulmone-Jarvis conditional preprint,
  which are separate claims (see PUBLIC_RESEARCH_STATUS.md).
- The exact interface inequality is assumed (`tau >= 4`); if the critique's
  interface is weaker (e.g. `tau = 4`), the `b >= 2^81 - 1` row is the first
  startable range - still vacuous at every feasible size.

## CI notes (2026-12-09, iteration-6 PR)

- The `gate` job's lint-prose pins the PR body from the triggering event; a
  fresh push is required after a body edit. The body's bare `verified` token
  ("are NOT verified here") was reworded to "are NOT checked here" and this
  note pushed to re-trigger the gate.
- `learning` (lessons verify) is red on origin/main from two edited lesson
  entries landed by another session; non-required context here.
