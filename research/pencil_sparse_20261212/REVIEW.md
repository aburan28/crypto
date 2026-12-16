# Claim map and self-review

[Manuscript](../../papers/pencil-sparse/sparse.pdf) · [Protocol at freeze](https://github.com/isogeny-labs/crypto/blob/ab9f0092ec8d9e04b68d7f6e4db943e9c0bd4fad/research/pencil_sparse_20261212/PROTOCOL.md) · [Lean scope](proof/README.md) · [Replay](proof/checks.txt)

## Map

| Sections | Claim or step | Check |
|---|---|---|
| 1–3 | Prices, success conditions, deadline and endpoint budget | Fix one pair, buy three colors in order. The converse has no mean constraint. Every failure counts. |
| 4–4a | Faithful patch and physical paths | Stretch width and compress height while retaining area. Place the target using every remainder, then exclude opposite-side aliases by the independent translation. |
| 5–6 | Directed cut and disjoint strip selection | Face cancellation gives balance in writing. Lean derives the simple trail, localized starts and at least a twelfth of the trail in charged steps using disjoint strips given the finite hypotheses. |
| 6a–7 | Two probability laws and linear visibility | Joint avoidance under a full or restricted alphabet. Sum over causes and then trails. Two crossings, one forced east step and the terminal remainder suffice. |
| 8 | Narrow blocks | Select canonical accepted paths on a fixed record and count prescribed occupied positions on extended tapes. |
| 9–10 | Decisions and wide blocks | Count current states at the first p draws. Couple each ambiguous hit to a potentially different past. Bound the second moment of missed marks before selection. |
| 11–15 | Combined peak and verification | Recorder, separate sampler guard, copies, clearing, full proposal, checker and output. Adapted from [#8009](https://github.com/isogeny-labs/crypto/pull/8009) and [#8001](https://github.com/isogeny-labs/crypto/pull/8001). |
| 16–16a | Limits | A geometric component bound applies even when one color is complete. The resulting control also bounds adaptive success within both stated limits. |
| 17–24 | Reference, tail, local search | Earlier analytic argument restated here. Set the deterministic third suffix test to 1000p. |
| 25–34 | Minima, actual work and reliability | The prior collector with larger first third-color check, rounded horizon and all aborts. No claim of independent replication. |

## Attempts to break the argument

- **Only mesh targets.** A grid restricted to multiples of r would lose a factor r. The remainder adds fewer than r horizontal moves and the last strip is inside the patch.
- **Mark skipped by a rise.** A rising step can leave the lower row early. The prescribed east step visits every marked departure. Its endpoints are the respective corners of the two crossing rectangles. Direction monotonicity and patch injectivity prevent cycle deletion.
- **Shared failures.** A failed directed crossing has reverse steps which may cost nothing. A charged rise can fail if a dense coupon is missing on either strip or all r third coupons are missing. Class selection depends only on the trail. Disjoint strips justify adding counts of distinct products. Occupancies on a single tape are dependent.
- **Changing the alphabet.** In the decision proof keep the hit already paid for. Only its future occurrences are excluded. The H−p fresh draws still pay a factor at most exp(1−D)/r per other dense absence. Conditioning on all missed marks at once would not justify this substitution.
- **Adaptive stopping.** The policy cannot preview future sums. Fixing them for analysis does not reveal them. Neither the current state partition nor the fixed-prefix event tests the eventual peak. Nonreaching words fail. A shared future exposing a disagreement prevents success regardless of erasure rights.
- **Shorter samples.** With the third tape at Q and r growing, a dense tape shortened below p log r by a diverging multiple of p gives vanishing connectivity probability. With one dense tape at H, o(p/r) third draws also fail. The other dense color may be complete. These statements do not cover selection over arbitrary pairs of limits.
- **Price audit.** The rounded baselines dominate H/p uniformly since log r≤A/2. The two timeout allocations eventually leave enough room. No rounding oracle for log r is required. The 1001p third minimum in this construction changes an additive constant in mean work. The actual third count can be larger. All masks, witness copies and guard aborts remain in the bill.

## Independent checks requested

Check the translated strip indices at boundary sites, the conversion
from the formal selection to joint missing probabilities, adaptive
transfer and the composition with the earlier circuit bounds.
The component estimate is a written strengthening of the planned
sparse controls. The Lean gate checks the specified finite implication,
not the entire paper. No empirical or cryptographic conclusion follows.
