# Protocol: p+1 as a source of smoothness for prime-field ECDLP index calculus

Frozen 2026-12-13 before any census record was taken (smoke run at p = 9791 on
2026-12-06 was a development check, not data, and is not cited). Policy
`isogeny-labs/experiment-seeds/v1`; skill `controlled-experiment`. Every number
in this study is `[pcc:unverified]` until a validator replays it.

## Question

Does the multiplicative structure of p+1 (the norm-one torus mu_{p+1} in F_{p^2},
its Dickson coset and subgroup fibres, their smooth-order unions) give a factor
base on an ordinary prime-order curve E/F_p whose m-fold sums cover the group
differently from a random base of the same size? Reading R1 ("density") of the
owner's question; readings R2 (cheap decomposition test) and R3 (homomorphic
transfer) are audited from the record and the lemmas in NOTE.md, not re-run.

## Instrument

`native/pplus1-census` (Rust, no dependencies, exact arithmetic, 5 unit tests).
For each prime p it builds one ordinary curve E: y^2 = x^3 + a x + b with prime
order N, N not in {p, p+1}, gcd(N, p-1) = gcd(N, p+1) = 1, chosen by the seeded
stream `curve` (first (a, b) satisfying the checks), and the full log table of
E(F_p). Each arm is a set V of abscissae; its points are the canonical lifts
(root <= p - root). The census counts, exactly and for every m in {2, 3, 4}, the
unordered m-tuples of distinct base points, the number of distinct nonzero sums,
the multiplicity histogram, the maximum multiplicity and the fraction of sums
whose abscissa lies in the p+1 half (x^2 - 4 a non-square). m = 4 is counted
only for arms with n <= 260 points (`--m4-max-n 260`).

## Arms

Structured (treatment) arms, per prime p with smooth p+1:

| arm | definition |
|---|---|
| `dickson_coset_d{d}_{a,b}` | V = {Tr(w h) : h in mu_d}, w = g (and w = g^e, e = `--second-e` = 3), d \| p+1; D_d(x) constant on V |
| `dickson_subgroup_d{d}` | V = Tr(mu_d), size d/2 + 1 |
| `smooth_order_union_B{B}` | V = union of Tr(mu_d) over d \| p+1, d <= B |

Matched controls, for every structured size L >= 8 and every L in `--extra-ls`:

| arm | role |
|---|---|
| `interval_L{L}` | abscissae 1..L that lift: structured but p+1-blind; negative control |
| `arith_progression_L{L}` | points [k]G, k = 1..L: planted concentration; positive control for the detector (few distinct sums) |
| 20 `random_L{L}` arms | matched random abscissa sets; give mean, standard deviation and the z-score of every other arm |

Positive control for the torus structure itself (`--no-nodal` absent): the nodal
cubic y^2 = x^3 + nu x^2 (nu the least non-square), whose nonsingular points are
isomorphic to mu_{p+1} by phi(x, y) = (y + s x)/(y - s x); the isomorphism is
checked on all p+1 points. The same Dickson coset and subgroup sets, mapped by
x = 4 nu/(tau - 2), are censused there (`nodal_dickson_coset_d{d}`,
`nodal_dickson_subgroup_d{d}`): on the nodal cubic the torus structure IS the
group structure, so the sums must stay in the coset (residue check) and the
distinct-sum count must collapse to at most d (coset) or d/2 + 1 (subgroup).

## Fixtures (deterministic rule, no choice after the fact)

Smooth p+1: the first prime p >= 2^k with D \| p+1.

| p | p+1 | k, D | coset d | subgroup d | union B |
|---|---|---|---|---|---|
| 69119 | 2^9 3^3 5 | 16, 2^8 3^3 | 128,144,216,256,270,288 | 256,512 | 128,256 |
| 1866239 | 2^9 3^6 5 | 20, 2^9 3^4 | 256,288,486,512,540,576 | 512,972 | 256,512 |

Rough p+1 (control primes): the first prime p >= 2^k with (p+1)/2 prime. No
Dickson arm exists below size p/2; only interval, arithmetic-progression and
random arms run, at L in {64, 128, 256} (and 512 at the larger prime).

| p | p+1 |
|---|---|
| 65557 | 2 x 32779 |
| 1048681 | 2 x 524341 |

Seeds: master `0x0000000020261206` (primary) and `0x0000000020261207` (A/A
replicate; fresh curve, fresh random arms). Streams are SplitMix64 keyed by
FNV-1a(domain) xor master; domains `curve`, `random_arm/{p}/{L}/{i}`.

## Preregistered predictions

- **P1 (null, R1).** On E, every Dickson coset, subgroup and union arm and every
  interval arm has its distinct-sum count and its p+1-half fraction within
  |z| <= 3 of the 20 matched random arms, for every m. Rationale: Lemma 2 of
  NOTE.md (hit probability of a set is bounded by its tuple count; structure
  invisible to the group law cannot raise coverage above a random set's).
- **P2 (detector).** Every arithmetic-progression arm has |z| > 10 on the
  distinct-sum count at m = 2 (about 2L distinct sums against ~L^2/2).
- **P3 (torus positive control).** Every nodal Dickson coset arm has distinct
  2-sum count <= d and residue check true; every nodal subgroup arm <= d/2 + 1.
- **P4 (A/A).** The classification of every arm under P1 agrees between the two
  master seeds. An isolated |z| > 3 cell at one seed only is a multiple-
  comparison event (about 240 cells per seed; expect < 1 at |z| > 3) and is
  reported, not interpreted.

## Decision rule

- P1, P2, P3, P4 all hold: "p+1 structure is invisible to the m-sum census on
  an ordinary prime-order curve; consistent with Lemma 2 and with the lab's
  `KN-FIND-007`/`EV-FBG-001` closure." No speed claim follows either way.
- P2 or P3 fails: the instrument is at fault; nothing is concluded about E.
- P1 fails in the same cell at both seeds: "structure signal"; report the cell
  and escalate to a larger prime and a `lead-sweep` arm. Not a result by itself.

## Commands (exactly these; outputs to `records/`)

```
B=native/pplus1-census/target/release/pplus1-census
$B census --primes 69119 --seed 0000000020261206 --random-arms 20 --m-max 4 --m4-max-n 260 \
   --coset-ds 128,144,216,256,270,288 --subgroup-ds 256,512 --union-bounds 128,256 --second-e 3 \
   --extra-ls 64 > records/census_p69119_s20261206.json
$B census --primes 1866239 --seed 0000000020261206 --random-arms 20 --m-max 4 --m4-max-n 260 \
   --coset-ds 256,288,486,512,540,576 --subgroup-ds 512,972 --union-bounds 256,512 --second-e 3 \
   --extra-ls 64,128 > records/census_p1866239_s20261206.json
$B census --primes 65557 --seed 0000000020261206 --random-arms 20 --m-max 4 --m4-max-n 260 \
   --extra-ls 64,128,256 > records/census_p65557_s20261206.json
$B census --primes 1048681 --seed 0000000020261206 --random-arms 20 --m-max 4 --m4-max-n 260 \
   --extra-ls 64,128,256,512 > records/census_p1048681_s20261206.json
```
and the same four with seed `0000000020261207`. `sha256sum records/*.json >
records/SHA256SUMS`. Wall time is recorded as a side note only; this is not a
benchmark and no `bench.record` is created (no performance claim).

## Not measured here

Solving degree or F4 cost of Dickson towers (R2; record audited in NOTE.md),
any pairing or isogeny transfer (R3; closed by Lemma 1), any curve with
non-prime order, any p above 2^21.
