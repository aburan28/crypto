# P-256 seed selection: which candidate rule picked 1842?

Date: 2026-12-06. Scope: NIST P-256 / ANSI prime256v1. Follow-up to
Anthropic's 2026-10-16 note "Claude reveals ECDSA curve origins"
(<https://anthropic.com/research/ecdsa-curve-origins>) and to this
repository's `src/cryptanalysis/nist_seed_provenance.rs`.

## Question

Anthropic recovered the provenance of the NIST seeds: each published seed is
one 20-byte block of `srand48(t)` output (`t` a 1997-98 UNIX time, 8 bits per
`lrand48` step, 20 steps per candidate). For P-256, `t = 871696354`
(1997-08-16 01:52:34 UTC) and the published seed is **candidate 1842**. The
note also reports that **candidate 876** of the same run "also gives a
prime-order curve", and leaves open what criterion was used.

So: which acceptance rule makes 1842 the published curve while 876 (also
prime order) is skipped?

## What is already fixed by the standard

IEEE 1363 A.12.4 (quoted in Solinas' RFC 4753) derives the curve from the
seed and tests the order. ANSI X9.62 A.3.3.1 fixes the derivation for a
`t`-bit prime field:

* `r = W0 || W1 || ...` with `W0` the low `v = t - 160*floor((t-1)/160)` bits
  of `SHA-1(seed)` with the top bit cleared, and `W_i = SHA-1(seed + i)`;
* the curve is `y^2 = x^3 - 3x + b` with `r b^2 = -27 (mod p)`, so `j` is a
  function of `r` and `b` is one of two square roots;
* the published `b` is the **principal root** `b = (b^2)^((p+1)/4)` for
  `p = 3 mod 4` (nine curves), and the negated Tonelli-Shanks root otherwise
  (P-224). This reproduces all ten published `b` values
  (`nist_seed_provenance::the_1997_root_rule_gives_every_published_prime_b`).

Call the resulting single-root rule

> **R:** from the seed, compute `r`; if `-27/r` is not a square mod `p`, skip;
> set `b` to the principal root; compute `#E`; accept iff `#E` is prime.

`R` is the only natural reading of the standard, and it is the rule under
which every published curve is a *first* accepted candidate for the runs
where that is testable (below).

## Census of the P-256 run

Two native binaries (`src/bin/p256_seed_selection.rs`,
`src/bin/p256_seed_census.rs`) regenerate the stream and the candidate
curves; PARI/GP `ellcard` (SEA, the point-counting reference in AGENTS.md
section 15) counts the orders. Full pipeline: `census.sh`.

* 1842 candidates, 960 have a square `b^2`.
* **Exactly two have prime order**: candidates **876** and **1842**.
* Four more have a **prime twist** order: 81, 276, 1049, 1383.
* `viable_candidates.tsv` lists all six.

So the P-256 run contains exactly two prime-order curves and NIST published
the second. `R` would have stopped at 876.

Candidate 876 is not a numerical artefact: `n876 =
115792089210356248762697446949407573529980276179566407717841077783673421468943`
is prime with 256 bits, and PARI `ellorder` on a random point returns exactly
`n876`, so the curve has cofactor 1.

### Control: P-192

The P-192 run (`t = 863966734`, 139 candidates) is small enough to census
completely: 74 candidates have a square `b^2`, **exactly one** has prime
order (candidate 139, the published one) and **none** has a prime twist.
`R` reproduces the P-192 choice exactly.

## 876 versus 1842: no separating security property

| feature | 876 (skipped) | 1842 (published) | published set |
|---|---|---|---|
| `n` | prime, 256 bits | prime, 256 bits | all prime |
| cofactor `h` | 1 | 1 | 1 |
| `n mod 4` | 3 | 1 | {3,1,1,3,1} |
| `v2(n-1)` | 1 | 4 | {4,2,4,1,3} |
| `n mod 8` | 7 | 1 | {1,5,1,3,1} |
| `|t|` bits | 127 | 127 | 95,112,127,190,259 |
| `t/(2 sqrt p)` | 0.1556 | 0.1311 | — |
| `legendre(n)` | +1 | -1 | {+1,-1,-1,-1,+1} |
| `legendre(b)` | +1 | +1 | mixed (P-224 is -1) |
| `legendre(twist)` | +1 | -1 | {+1,-1,-1,-1,-1} |
| `j` | generic | generic | 0/1728 excluded |
| small `|d|` with `4p - t^2 = d f^2`, `d <= 10^5` | none | none | none |
| twist order | 3·11·37·8081·C | 3·5·13·179·C' | — |
| `n - 1` small part | 2·3·7·11·43 | 2^4·3·71·131·373·3407·17449·38189 | — |

Every cheap invariant either matches some published curve or is shared by
876 and 1842. No row is a security criterion that would justify skipping
876: both curves have prime order, cofactor 1, a 258-bit CM discriminant with
no small square class, generic `j`, and an embedding degree far beyond any
MOV range (the order depends only on `n`, which is a 256-bit prime).

## What actually explains P-256

The recovered seed fixes `b`; it does not fix the field or `a`. The
deliberate structure of P-256 is entirely in those two parameters:

* `p = 2^256 - 2^224 + 2^192 + 2^96 - 1`, a generalized Mersenne (Solinas)
  prime whose nonzero signed exponents `{256, 224, 192, 96, 0}` are all
  multiples of 32, i.e. aligned to the 32-bit words of the 1997-2000 target
  machines. Reduction is shifts and adds, and `p + 1 = 2^96 (2^160 - 2^128 +
  2^96 + 1)` with `v2(p+1) = 96` exactly.
* `a = -3`, the coefficient with the cheapest doubling formula.
* `p = 3 mod 4`, so the generator's square root is one exponentiation and
  the principal-root rule is well defined.
* The published curve then has prime order and cofactor 1; `b` follows from
  the clock-seeded `lrand48` block. There is no room for a structured `b`,
  which is the reassuring half of the Anthropic finding, and no hidden
  structure in the curve itself beyond the field shape: `j` is generic,
  `|D_K| > 10^6` (so no cheap non-scalar endomorphism), and there is exactly
  one rational 3-isogeny, which is a bijection on the DLP group
  (`research/p256_cm_structure_20261206/`).

## What this does not show

* It does not identify the criterion that skipped 876. With exactly two
  prime-order candidates in the run the evidence is one binary event; every
  candidate criterion tested above is either contradicted by a published
  curve or satisfied by 876.
* It makes no claim about intent. A program that accepted only `R` would
  have published 876; a program with an extra undocumented test, a
  time-out, or a manual choice would publish 1842. The data cannot separate
  those readings, which matches Anthropic's own wording ("we do not know what
  criteria may have been used, or whether this was an unintentional
  artifact").
* The census covers `#E` and its twist for every candidate; it does not
  enumerate primality-test variants, order-counting failures, or base-point
  generation, none of which are observable from the published seed.

## Reproduction

```sh
# candidate stream + canonical b, all 1842 candidates
cargo run --release --bin p256_seed_selection -- \
    table 871696354 1 1842 ffffffff00000001000000000000000000000000ffffffffffffffffffffffff

# order census (PARI ellcard; ~25 min on one core, split over cores in census.sh)
bash research/p256_seed_selection_20261206/census.sh

# feature table over the census
cargo run --release --bin p256_seed_census -- /tmp/p256_census.txt
```

`[pcc:unverified]` for every number in this note until the census artifact is
committed and independently replayed.
