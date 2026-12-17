# Sparse third matching for a single synthetic index-calculus target

[Draft #8011](https://github.com/isogeny-labs/crypto/pull/8011).
Frozen before proof. Written mathematics, Lean checking and typesetting only.

## Fixed boundary and prices

Keep #8009's odd prime field and distinct s,t fixed before sampling.
Pay h per independent uniform installation b without preview, choice
or return. Pay g per sequential X²−bX+u with fresh independent uniform u.
Only distinct roots give signed incidence rows. Require one checked
combination for e_s−e_t. Allow arbitrary prefix decisions, coins, early
success and terminal abort. Fix D=1000 and a public integer
1≤r≤√L. Require successful minima of H=⌈p(log r + D)⌉ draws on
each of the first two colors and Q=⌈Dp/r⌉ on the third.
These are lower bounds. Report actual work even if it buys more.

Use #8009's word prices and exact price comparisons. Set q=h/(gp)→∞,
q=o(log p), L=log q, A=log L, fixed rational β>1, η=q^(−β),
T=βL+log 2, δ=η^(1/3), gδ/L→∞ and fixed rational 0<C<6/2^(4/3).
Require failure ≤η and work ≤3h+gp(T+Cδ) on every history.
No mean cap in the converses.

Isolate the trusted recorder. No input reread, sampler access,
feedback or prefix queries. Abort may erase. Freeze before submission.
Require exact independent verification of any one proposed simple
s-to-t path through #8009's public cap P* (§§20,33) by one paid
sequential scan. Require all rows observed. No repeated labels,
cancellations or other probes. Compare bare decisions and, on acceptance,
any genuine occupied local block per term for integer width 1≤w≤p.
Charge the entire sampler, recorder, archive, list, checker, channels,
copies, positions, working output and transients. Bill every operation,
including clearing, transmission and failed histories.

## Predictions and tests

At independent fixed H,H,Q prefixes seek, uniformly in r, probability
at least c of cp first-color rows each on some simple path of length
≤C₀√(pr) within the public cap, for absolute c,C₀>0. Try a stretched
injective patch and two directed crossings with a compulsory horizontal
step. Include target remainders. Check overlap of failed steps, reverse
arcs, boundaries, projection and the price of one future exclusion.
Compare a mesh-only target, no third tape and loss of either dense color.

Test sharp expected and worst reachable combined peak orders p for
bare acceptance and p(1+log(p/w)) with occupied blocks. Try a terminal
count for witnesses and a coupled continuation after p first draws
for decisions. Check adaptive stopping, second moments and erasure.
A failure of injectivity, loss of uniform mass or cap violation
defeats the proposed proof. A cheaper admissible policy or unavoidable
larger order refutes the corresponding frontier.

Require the construction to keep unconditional mean work at most
3h+gp(2A−1.5 log A+O(1)), expected length O(√p), length cap
O(√(p/(ηδ))) and tail O(p/x²) above √p. Recheck rounded minima,
early switches, aborts and verification on the whole budget.
No performance claim from a reused proof.

## Sources checked (KB)

KB unavailable. No KB tool and scripts/research-kb status reported
no executable. Read [#8009 at daab42bc](https://github.com/isogeny-labs/crypto/blob/daab42bcdf8a0e9101dbcde6e0a0c3fab66d1b7c/research/pencil_visibility_20261212/LEADS.md)
on the sparse third sample, its protocol and directed obstruction.
[Duminil-Copin (1.1)](https://www.ihes.fr/~duminil/publi/2017percolation.pdf)
uses a contour count for independent edges.
[Roughgarden, proof of Theorem 1.10](https://arxiv.org/abs/1509.06257)
passes a streaming state to another party. Here shared coarse failure
causes and selected stopping times require separate accounting.
No novelty or cryptographic claim.
