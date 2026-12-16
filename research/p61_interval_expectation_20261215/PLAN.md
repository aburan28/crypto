# What carries the expected upper bound?

15 December 2026 · [PR #8397](https://github.com/isogeny-labs/crypto/pull/8397) · [pcc:unverified]

[The interval argument](../p61_interval_m7_20261215/REPORT.md) cites a fixed-arity counting proof. The [literal finite dispatch](../p61_interval_cost_20261215/REPORT.md) has prohibitive constants. Prior formal evidence for counting does not verify the composition of expected setup, unsuccessful work, retries and all subsequent phases. [pcc:unverified]

- Check the mathematical accounting in Lean 4.35.0. Use nonnegative masses and charges of finite prefixes. Include setup, unsuccessful draws, hit work, row checks, all linear algebra attempts, retries and final verification. Avoid independence assumptions between cost and success in a trial. Supply a counterexample to omitting failure costs. [pcc:unverified]
- Prove the discrete exponent comparison at fixed arity, keeping the encoded length, fixed constants and polynomial factors visible. Name external counting, geometric, algebraic and machine assumptions wherever the proof needs them. Check exact constants or finite inequalities against the existing P-61 ledgers. [pcc:unverified]
- Pin tools and inputs. Compile each module, inspect axioms, use the repository gate and attempt independent checking. Record which implications are checked and which statements still require proof. No sampling, new solver, timing run, PCC claim or S3. [pcc:unverified]
