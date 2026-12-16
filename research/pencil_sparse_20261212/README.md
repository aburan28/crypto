# Can a sparse third sample expose a linear number of rows?

[Illustrated paper](../../papers/pencil-sparse/sparse.pdf) · [Frozen protocol](PROTOCOL.md) · [Claim map and review](REVIEW.md) · [Lean](proof/README.md) · [Open leads](LEADS.md)

This follows [#8009](https://github.com/isogeny-labs/crypto/pull/8009)
for a single pair fixed before sampling. Let 1≤r≤√L, H=⌈p(log r+1000)⌉
and Q=⌈1000p/r⌉. At fixed H,H,Q prefixes, the paper derives a positive
probability, bounded below uniformly, of a linear number of first-color
rows each on some simple path of length at most √(pr) for that pair.
This includes Q=o(p) when r grows.

Under the protocol's prices and successful minima, the draft obtains
the following optimal orders in bits for both expected and worst
reachable combined peak. Only one path is submitted. The verifier
has to be correct on any admissible alternative at freeze.

| Evidence | Order |
|---|---|
| Bare acceptance | p |
| Occupied local blocks of width 1≤w≤p | p (1+log(p/w)) |
| Exact receipt positions | p log p |

**The sparse prefix is a minimum.** The construction takes at least
1001p third draws on success and charges them all. A hard ceiling of Q
would pose a different reliability problem. Section 16 bounds the
chance of even one route if a dense or sparse prefix is too short.
There is no unconditional storage theorem without successful exposure.

Written mathematics with partial Lean verification. External review
pending. No new sampling experiments, generic comparison, priority or
cryptographic performance claim.
