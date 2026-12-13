# Resume: crypto @ claude/p-plus-1-ecdlp-smoothness-od82cf (p+1 as a source of smoothness, PR #6978)

<!-- Written for a fresh session with none of this conversation. The inherited
     note of another lane (wave-7 E' engine check, PR #6956) was moved to the
     session scratchpad; it is not this effort. -->

## Goal
Owner request (2026-12-06): investigate p+1 as a source of smoothness for ECDLP over prime
fields in index calculus. Deliverable: a research note that maps every place p+1 enters
(norm-one torus mu_{p+1} and its Dickson fibres, supersingular auxiliary curves of order p+1,
the quadratic twist, Cheon's d | n+1, Williams-style p+1 smoothness), audits the lab's record
against each, states the obstruction lemmas, and runs one exact native controlled census
(research/pplus1_smoothness_fp_ic_20261206/). No speed or breakthrough claim.

## Lead / hypothesis
Reading 1 (density): a base cut out by the p+1 structure has no more distinct m-fold sums on
an ordinary prime-order E than a random base of the same size (upper bound C(n, m)); measured
prediction: random-like within |z| <= 3 of 20 matched random arms. Reading 2 (cheap test):
the PKM Dickson tower; its F4 record is saturated (torus = split Dickson, odd/mixed radix
measured); standing recorded from the repository, nothing re-run. Reading 3 (homomorphic
transfer): Lemma 1, gcd(N, p+1) = 1 kills every homomorphism to a p+1-structured group.
Positive control: the same Dickson abscissa sets lifted to the nodal cubic y^2 = x^3 + nu x^2,
whose group IS the torus, must show |F+F| <= d.

## Spec
research/pplus1_smoothness_fp_ic_20261206/PROTOCOL.md (frozen before the census run;
records/seed-manifest.json). Instrument native/pplus1-census (Rust, no dependencies);
primes 69119, 1866239 (smooth p+1) and 65557, 1048681 (p+1 = 2q controls); master seeds
0x0000000020261206 and 0x0000000020261207 (A/A).

## State
Draft PR #6978 open (ACTIVE line committed alone first). Instrument built and unit-tested;
smoke run at p = 9791 (development check, not data). Next: freeze PROTOCOL.md, run the census
(foreground, direct binary, ~minutes), write NOTE.md, figures, REPORT.pdf, session log,
workspace results record (workspace PR #424).

## Runs in flight
None. The census is run in the foreground from the built binary
(`native/pplus1-census/target/release/pplus1-census census ...`), output to records/.

## Stop and success conditions
Done when: records for both seeds committed with SHA256SUMS, every exact check passes (or a
failure is recorded), NOTE.md + figures + REPORT.pdf committed, PR #6978 ready for review with
the run report, session log entry, workspace results record. Blocker to record: S3 checkpoint
push impossible here (no AWS identity or upload token in the container).

## Next steps
1. Freeze PROTOCOL.md and seed manifest; commit.
2. Run census for the four primes at both seeds; sha256 the records.
3. NOTE.md, figures (make_figures.py), REPORT.typ/pdf (make_report.py), README.md.
4. Session log, ACTIVE.md tick, PR ready + auto-merge, workspace record + bin/ws check.
