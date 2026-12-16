# Audit of free orbit-relation rank

The Isogeny Labs research catalog indexes the internal proposal
`IDEA-20260807-61049d` at `crypto-autoresearcher` commit
`504a02a599dc8deca84b6fdc96f597bbf3c844af`, path
`ledger/proposals/IDEA-20260807-61049d.yaml`. It asserts that appending all
`B/3` free orbit-sum rows to an existing relation matrix increases its raw
rank by exactly `B/3`. That conclusion does not follow merely because the
new rows are independent among themselves.

Let `U` be the row space of the pre-existing matrix `M` and `W` the span of
the new rows. On disjoint full three-element orbits the orbit-sum rows are
indeed independent, so `dim W=B/3`. The exact increase is

`rank([M; F]) - rank(M) = B/3 - dim(U ∩ W)`.

It can be anything from zero to `B/3`; equality with `B/3` requires
`U ∩ W = {0}`. A concrete control over `F_7` takes
`F = {(1,1,1,0,0,0), (0,0,0,1,1,1)}` and lets `M` already contain the first
row. Then `rank M=1`, `rank F=2`, and `rank([M;F])=2`: the gain is one,
not two. This counterexample permits the pre-existing row to be a valid
orbit relation, so it is not excluded by relation validity. It does not
contradict the independent-row assertion for `F` itself.

The proposal's distinct folded-row observation remains correct under its
stated eigenvalue assumptions: for `λ=2 mod 7`, `1+λ+λ²=0`, so each free
row folds to zero, and appending those rows cannot raise folded rank. More
generally this follows whenever `1+λ+λ²=0` in the coefficient field. It
does not establish the proposal's numerical predictions about an empirical
searches-per-informative-rank ratio; those require separate measurements.

Likewise, checking that all listed orbit sums vanish is a necessary check for
those listed triples, not by itself a certificate that the entire factor base
is complete or that each intended lift was used: dropping a whole orbit can
leave every remaining listed sum valid. Orbit completeness and any intended
canonical lift require their own checks.

The finite counterexample was checked by enumerating the spans of these tiny
public vectors, yielding cardinalities `7`, `49`, and `49`, and verifying the
folded coefficient modulo 7. This is an audit of the indexed historical
proposal, not a claim about later versions or a practical ECDLP speedup.
