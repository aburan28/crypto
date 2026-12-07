# Conditional implicit supersingular map derivation

Frozen 2026-12-04 before publishing the derivation. This is a mathematical and source analysis, not a benchmark or a claim about the full PDP oracle. Work on a prime `p>3` for which a directly specified supersingular auxiliary curve `E'/F_p` has known order `N=p+1`, cyclic 2-Sylow of order `2^v`, and `v≥t`, where `n=2^t≈p^{1/4}`. The target curve `E/F_p` may be ordinary and unrelated to `E'`. State extra conditions needed for a distinct-abscissa coset. [pcc:unverified]

Derive, without enumerating `n` elements: (1) expected cold sampling of `Q` of order `n` and a coset point `R'`; (2) a length-`t` Vélu 2-isogeny chain and its x-map; (3) membership and a unique exponent label for an algebraic leaf `x`; (4) the field/group operation bounds and all randomized assumptions. Check the derivation against `src/cryptanalysis/ic_framework/prime_tower.rs:285–365,932–1060,1085–1244` and the existing implicit Kummer component. Do not run a new scientific cell under this protocol. [pcc:unverified]

Separate this conditional *map/label* component from F4 search, signed target-curve lifting, relation yield, failed attempts and actual-row rank. A finite source inspection cannot establish a growing-family `p^{o(1)}` relation oracle or a required-rank collector. [pcc:unverified]
