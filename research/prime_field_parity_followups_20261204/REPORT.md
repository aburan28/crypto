# Prime-field parity recovery follow-ups

The Rust control recovered all 11 public toy targets in each of five
configurations. Enabling all three changes cut oracle queries from 15,830
to 760 (20.83×), trial residuals from 1,702 to 432 (3.94×), and accepted
rows from 439 to 132 (3.33×).

| Configuration | Verified | Rounds | Trial residuals | Oracle queries | Accepted rows | XOR fallbacks | Nonunit denominators |
|---|---:|---:|---:|---:|---:|---:|---:|
| Prefix, full auxiliary tuple, deferred elimination | 11/11 | 11 | 1702 | 15830 | 439 | 0 | 0 |
| XOR with prefix fallback | 11/11 | 11 | 1702 | 2658 | 439 | 29 | 1 |
| Three ambient generators | 11/11 | 11 | 612 | 6140 | 172 | 0 | 0 |
| Online elimination | 11/11 | 11 | 1599 | 14695 | 406 | 0 | 0 |
| All three changes | 11/11 | 11 | 432 | 760 | 132 | 10 | 0 |

Run the regression from the repository root.

```sh
cargo test --locked --manifest-path crates/ecdl-tensor-ic/Cargo.toml \
  --example parity_followups -- --nocapture
```

The comparison holds fixtures, planted residues, round seeds and caps fixed.
Changing the auxiliary dimension changes how many random draws each trial
consumes. Verification uses both the public group equation and the planted
scalar residue in the test harness. The toy implementation enumerates
ambient points for sampling and uses a pair table. These work counters
do not price table construction, peak memory or arithmetic time.

## XOR witness

Each pair-sum bucket stores the parity of its multiplicity and XOR of its
packed witness labels. Across complements, a left label contributes exactly
when the corresponding right bucket has odd size. A singleton gives back
its witness. An odd multiple can produce an invalid label, so the code
checks membership in all four slots and replays the sum before accepting.
A failure triggers deterministic parity-prefix search. A direct Rust
enumerator checks all residual counts and XORs for 32 F17 base seeds.

An earlier independent C++ control checked 11,488 residuals. It verified
3,238 of the 3,780 odd cases from XOR alone, including all 3,235 singleton
cases. After 542 fallback searches, it verified all 3,780 using 30,728
oracle queries versus 140,884 for prefix search alone.

## Three ambient generators

For a finite elliptic-curve group of rank at most two, generating the
group is equivalent to spanning every primary quotient modulo its prime.
Each rank-two quotient over a prime field of size $q$ is spanned by
three independent uniform samples with probability
$(1-q^{-3})(1-q^{-2})$. Rank-one quotients have the larger probability
$1-q^{-3}$. The primary projections are independent under uniform ambient
sampling, giving a generation probability at least
$1/(\zeta(2)\zeta(3))>0.50$. Conditional on generation, uniform coefficients
modulo the ambient order map uniformly onto the ambient group because all
fibers of a surjective homomorphism have the same size. The Rust control
samples the tuples without certifying generation.

Independent counting controls checked generation on F5, F17, F101 and
F211. On 4,096 paired setups per curve, the earlier implementation recorded
roughly 2.67×, 6.65×, 9.34× and 10.65× lower coefficient group work with
three samples. The sampling statement assumes independently uniform
ambient points. An end-to-end implementation must charge for that sampler.

## Online elimination

The stream keeps one pivot per occupied factor column and carries the two
relation labels through determinant-one Bézout row operations modulo the
ambient order. It tests each emitted zero-factor row for a unit denominator
and stops on the first verified answer it emits. For a fixed public row
stream, with pivot choices independent of the hidden labels, the formal
transform extends by one identity coordinate per arrival and stays
invertible. Frozen output coordinates therefore have independent uniform
denominators under independent uniform input labels. The next emitted
denominator retains unit probability `phi(N)/N` after earlier failures
under those conditions.

An independent C++ control reproduced 128/128 logs while reducing consumed
rows from 855 to 665 and modular cell updates from 11,048 to 8,682.
A composite-order regression shows the limit of the plain streaming
algorithm. Over modulus 25, a usable dependence already exists on a
three-row prefix that emits no zero row. Annihilator saturation found it in
the separate control at the cost of extra updates. The integrated Rust arm
uses the cheaper plain algorithm, with no earliest-prefix claim. Extending
saturation to arbitrary composite moduli must also account for unit
combinations of individual nonunit denominators.

## Remaining measurement

The cold comparison against the previous fast pipeline still needs to
charge sampling, base setup, relation collection, elimination, verification,
retries and memory. The S3 resume checkpoint could not be uploaded from
this environment. The current evidence does not establish a further
1,000× reduction or wall-clock speedup. A stronger follow-up is to test
whether batched residuals can reuse the same pair-complement lookups across
trials, with explicit memory and cache costs, since the combined arm still
makes 760 oracle calls.
