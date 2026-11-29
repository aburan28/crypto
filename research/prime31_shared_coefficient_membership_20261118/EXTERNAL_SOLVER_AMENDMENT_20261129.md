# Prime31 selector-SAT external-solver amendment

Frozen 2026-11-29 after the native-CNF and native-XNF B4 stop decisions, but
before the external wrapper reads any Prime31 relation or formula. The original
selector protocol already preregistered CryptoMiniSat on CNF-XOR and CNF and
CaDiCaL on CNF. This amendment restores those previously unavailable arms; it
does not add an arm after seeing an external-solver outcome.

## Evidence boundary

External rows remain in owner-authorized Git-only custody with
`registered=false` and `checkpoint_s3_admitted=false`. The exact local wrapper,
dependency lock, source patches, toy controls, candidate, protocols, runner,
resource meter, relations, and Git head are hash-bound before the first row.
The default S3 path is unchanged.

The native outcomes stay final under their frozen stop rules: two native-CNF
B4 timeouts and one native-XNF B4 OOM. External results cannot erase, pool
with, or cause retries of those rows.

## Source-pinned local rebuild

The repository already contained the 2026-11-20 external build recipe and
receipt. The historical source inputs were recovered exactly:

- crates.io `cryptominisat/5.8.0` archive SHA-256
  `7a49589484de3ec90c080df2c415d816e16712502fdb080920a01b3866bab997`;
- committed dependency lock SHA-256
  `0fba351bf02f17423d7a2f269145c9437219d1e286fd9096415c15c2acb104e8`;
- repository counter/limit patch SHA-256
  `a37bfcc1380b8cb8ad10e19cf4c78680a9797f6a5291d3b04bf5a56f5c58defd`;
- scoped single-process MPI-disable patch SHA-256
  `d44bed6744b0a740eacb8015dac8f7ef215744cdb79e0d40e1804c30417f2d7f`.

The build uses the historically recorded Rust 1.99.1, GNU C++ 14.2.0, and
CMake 3.31.8 versions. The first current-session build attempt used a newly
resolved prerelease crate before the historical toolchain receipt was found;
it read no Prime31 input and was discarded. The exact historical source build
then succeeded.

The rebuilt bytes do not equal the old receipt's binary digest. CryptoMiniSat
compiles absolute source paths, enclosing Git state, and `__DATE__/__TIME__`
into its library, so byte identity is not promised across workspace paths and
build times. The old expected digest
`b5886f7704fba39190c28944a07282796ba72fda4499f06ddab6653235dbd46c`
is retained in the new receipt. The exact binary admitted for these rows is
instead rebound before data with SHA-256
`239acd6bfea299359b2ed5b30fefc887ac55de6a4d98f8cec2683391910bb3e9`
and ELF Build ID `fbedbc56796f0d52668cd713d3333037a8e9a0b9`.

Toy controls passed on that exact binary for both backends: CNF SAT/UNSAT,
CryptoMiniSat XOR SAT/UNSAT with exact two-bit model prefixes, counter and
forbidden-field presence, and CaDiCaL rejection of XNF with exit 3. No B4
relation or formula was supplied to those controls.

## External smoke order and stops

Run fresh, one-threaded processes with the unchanged 900-second, 16-GiB and
1,000,000,000-conflict caps in this order:

1. CryptoMiniSat XNF: planted-00, then natural-00;
2. CryptoMiniSat CNF: planted-00, then natural-00;
3. CaDiCaL CNF: planted-00, then natural-00.

For each arm, stop after one OOM or two consecutive selected-row timeouts. Do
not run its B6/B8 rows unless both B4 selected controls finish with the frozen
labels, every SAT model independently replays, all forbidden counters are
zero, and the arm has not hit a stop. No same-row retry or solver-option tuning
is authorized. Missing counters are null, never inferred as zero.

F4/RR9 remains a separate common-support predicate and result table. It is not
an external backend for this weighted selector panel. All standing remains
`[pcc:unverified]`.
