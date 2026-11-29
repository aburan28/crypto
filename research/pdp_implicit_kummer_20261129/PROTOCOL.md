# Implicit Kummer labels: deterministic parity and cost protocol

Frozen 2026-11-29 before the native checker run. This tests public-toy column naming only; it is not a relation-oracle, F4, rank, or full-curve benchmark. [pcc:unverified]

## Source basis

`src/cryptanalysis/ic_framework/prime_tower.rs` explicitly enumerates `g·μ_(2^t)` and lifts all abscissas to make sorted factor-base columns. Petit–Kosters–Messeng, *Algebraic Approaches for the Elliptic Curve Discrete Logarithm Problem over Prime Fields*, PKC 2016 §§3.2–3.3, https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf, uses such smooth multiplicative subgroups/cosets but keeps Gröbner cost open. Pohlig–Hellman, *An Improved Algorithm for Computing Logarithms over GF(p)*, IEEE TIT 1978, https://ee.stanford.edu/~hellman/publications/28.pdf, and FLINT's Pohlig–Hellman documentation, https://flintlib.org/doc/algorithms/number-theory/discrete-log.html, give the multiplicative-log method. The KB wrapper had no executable; no KB MCP tool was loaded. No novelty claim is made.

## Implicit name and exact test

For `n=2^t | p−1`, nonzero `g`, and a verified `ζ` of exact order `n`, name a Kummer abscissa by its unique exponent `j∈[0,n)`: `x=gζ^j`. To decode `x`, check `w=x/g`, `w^n=1`, then recover bits of `j` from low to high by repeatedly raising the residual to `2^(t−k−1)`, comparing with `±1`, and subtracting `ζ^(2^k)` when the bit is one. Verify `ζ^j=w` before accepting. A leaf point `(x,y)` uses the same `j` and a sign relative to the smaller ordinate among `y` and `−y`; if `y=0`, there is only one sign.

Use the fixed public toy cells `(p,a,b,t,g)`:

- `(769,2,5,3,1)`, `(769,2,5,5,2)`;
- `(12289,2,28,4,1)`, `(12289,2,28,7,2)`.

The native Rust checker deterministically chooses the first `h≥2` giving `ζ=h^((p−1)/n)` of exact order `n`. This finite control scans and charges its trial count; it is **not** a polylogarithmic worst-case generator algorithm. For each cell, independently enumerate/sort the explicit coset and curve lifts, then test all `x∈F_p`: implicit membership and `j` must agree with the explicit coset; every curve point sign must map to the correct explicit column after a permutation. Count nonmembers, off-curve coset roots, columns, signs, trials and decode field products. The script has no randomness. Save stdout JSON and checksums, exit nonzero on any mismatch, and retain failures without fixture substitution.

## Cost and rank gate

Analyze a separate cold generator selection from uniformly sampled `h∈F_p*`: each trial costs one exponentiation and has success probability exactly `1/2` for an exact-order `2^t` root, so expected trials are two, assuming unbiased sampling is charged. Distinguish this expected randomized bound from the deterministic toy scan. Price membership, bit decoding, root lifting/sign, sparse-row storage, and the growing number of columns. State exactly which existing explicit-base costs can be removed, and whether a solver-uncensored full-rank relation set has been produced. Do not infer solver or rank success from label parity.
