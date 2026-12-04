# Item 16: multiplicative coordinate-character obstruction

`[pcc:unverified]` Exact algebraic screen and public finite-field control.
The original #16 suggests supersingular-isogeny paths as a source of
multiplicative relations among target-point coordinates. The frozen
[protocol](PROTOCOL.md) isolates the literal path-induced x-coordinate
product law. Existing [one-edge evidence](../EC_ISOGENY_016_PROTOCOL.md)
already certified a nonidentity isogeny and one failed product identity.

**General obstruction for the literal law.** Let `H` be an odd-order EC
subgroup, and let `ψ:H→E'(F_p)` be any injective homomorphism obtained by composing
isogenies and EC isomorphisms. Assume every nonidentity image has nonzero
abscissa, and define `f(O)=1`, `f(T)=x(ψ(T))`. If
`f(U+V)=f(U)f(V)` held for all `U,V∈H`, then
`f(-T)=f(T)^{-1}`. But `ψ(-T)=-ψ(T)` and EC negation preserves `x`, so
`f(-T)=f(T)` and `f(T)^2=1`. Since `T` has odd order `m`, the same law gives
`f(T)^m=1`; hence `f(T)=1`. Thus any such multiplicative x-coordinate
character is trivial. If an image has abscissa zero, the proposed value is
outside `F_p×` and the multiplicative-character construction does not apply.
This statement concerns a two-input homomorphism law; it does not rule out
specified multi-point rational-function identities or auxiliary pairings.

The fixed E/F1019 control used the rational degree-two quotient with kernel
`(0,0)` and order-17 subgroup generator `G=(115,547)`. Its image generator
was `(434,155)`, so the would-be character is already nonconstant.
The [producer](PRODUCER.gp) checked the rational isogeny map against all
16 codomain scalar multiples and exact additivity for every tested pair.
For all 240 ordered nonzero pairs with nonzero sum, the literal x-product
law failed; the first was `x(φ(2G))=255` versus
`x(φ(G))²=860 (mod 1019)`. A separately frozen
[codomain-only replay](REPLAY.gp) used `E':y²=x³−4x` and image scalar
multiplication, without calling `ellisogeny` or the producer map. It matched
the 16 abscissae and all 240 failure labels. Both GP invocations exited `0`,
had empty stderr, and printed their sentinels; see [producer raw](PRODUCER.stdout.txt)
and [replay raw](REPLAY.stdout.txt).

On this subgroup, `gcd(17,1018)=1`, so every abstract homomorphism from the
order-17 group to `F_1019×` is trivial even without x-coordinate parity.
The parity argument also covers odd subgroups where the prime order divides
`p−1`. An executable version of the remaining proposal needs an explicit
non-homomorphic path-specific identity, a rule that converts it to checked
EC point relations without an unknown scalar, and measured relation yield
after path/map/collection/rank costs against the same target and a generic
baseline. No such rule is supplied by the attachment or these controls.

SHA-256: producer source
`2c34a3015ef254ebc2b3bff15a800be4eec4f76d57e071f4d8cbd3ee9baf3dbd`,
producer stdout `40bba9fb4581fe8222d56dfcc8e4f549052aa8ebc25eb61d4deb50d83bdd6d1c`,
replay source `82dd46392d82195fab60792732e30b35b783a81141af7ff8d0e2dbee5b683e91`,
replay stdout `a08560907a67be2cda82d3ef594af6fb53b45a7186d38c30e5dbb0db7641f7f8`.
The checkpoint gate exited `2` for missing `.resume/RESUME.md`; the prior
user-authorized local bypass applied. No S3 checkpoint or target-solving
measurement is represented.
