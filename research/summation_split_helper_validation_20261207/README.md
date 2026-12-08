# Rust helper arithmetic validation

The earlier summation-polynomial instruction comparisons used a prebuilt
`crypto_lib` whose complete source revision is not independently pinned. This
producer-written Rust check tests its observable helper arithmetic against
separate references; it cannot identify the library's source revision or
replace a source-pinned build and isolated timing. The fresh 40-case S4 panel
is not used. [pcc:unverified]

## Frozen inputs and checks

Before the run, fix the deterministic xorshift seed `c7298f3146da50b7` and
the following checks:

- Compare primality results for every integer from 0 through 100,000 with an
  independently constructed sieve, and check the six declared prime fields.
- Compare modular inverses with an independent signed extended-Euclidean
  reference for moduli 0, 1, 2, 3, 4099, 65519, 2147483647, 4294967291 and
  4294967294. Per modulus, check six boundary inputs and 10,000 deterministic
  full-width inputs.
- Compare lexicographic polynomial normalization with a `BTreeMap`-based
  independent merge and `u128` arithmetic on 4,096 deterministic polynomials
  per field for fields 2, 3, 4099, 65519, 2147483647 and 4294967291. Terms
  include duplicates and coefficients 0, 1, `p-1`, `p`, `u64::MAX` and
  deterministic full-width values.

Any mismatch or crash fails the run. A separate invocation deliberately
changes one nonempty expected normalization result and must fail. Preserve the
success output, failure control, commands and binary hashes. These are sampled
checks for the helper APIs, not a proof for every possible input or an
independent signed review. [pcc:unverified]

The Rust source SHA-256 is
`5dc4f8d72d30f69756283e54f41cde2189c83440f919f555b7baf796151bad3b`.
The optimized overflow-checked binary SHA-256 is
`5a34913984013440706eb9fc1cbe1ae6d4cf3c8f1df90d6560157e27cdc397fa`;
the prebuilt helper library SHA-256 is
`ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a`.
It was compiled with `rustc 1.100.1`, `-C opt-level=3`, and overflow checks.
Two pure reference unit tests and direct Clippy passed before this run. The
check does not measure performance or consume the reserved S4 holdout.
