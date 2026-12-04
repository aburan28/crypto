# Prime-field target-first summation polynomials

**Status** Anonymous research draft. Review and formalization remain open.

The manuscript studies two ways of imposing the target before eliminating a
projective summation tree. It gives model-specific work bounds for explicit
half supports, opaque affine operations, and degree-bounded coordinate tests.
For the signed four-digit base, it computes the sizes of the half supports
and bounds the specialized fibers. General shared arithmetic circuits remain
outside these models.

- [Manuscript PDF](prime-field-summation-barrier.pdf)
- [Proof map](PROOF_MAP.md)
- [Toy-curve output](evidence/replay.txt)
- [Rust interval-hint decoder](rust-decoder/README.md)
- [Rust rational-height and exact norm-lattice controls](rational-height-rust/README.md)

The Rust companion implements exact two-dimensional lattice decoding with
false interval hints, bounded retries, and retained work counters. Its tests
recover every target on the order-83 and order-479 control curves and check
2,075 wrapping/distractor cases. The coordinate guard catalog is evaluated
exhaustively on three curves. A guard establishing a general sub-rho
algorithm remains open.

The native cost-control continuation compares 96 cases on fresh public toy
curves against a same-arithmetic rho reference. It also extends the written
proof with rational slope-tag graph and thin determinant-band bounds.
The general wide-band construction remains open. [pcc:unverified]

The coefficient-norm result excludes a separate integer ideal-power lattice
class built from the fully cleared summation equation. It allows arbitrary
polynomial shifts and target-adaptive origin-centered rectangular bounds,
and includes all failed targets. Its lifting extension covers a generic
leaf hypersurface with auxiliary weights at least p, including admissible
affine S3 trees. Smaller auxiliary bounds, finite-domain constraints, and
other certificate rules remain separate. The exact Rust prototype
checks unimodular transforms and two resultants before charged grid extraction.
It recovers one of seven nonempty cases in the fixed 72-case control.
The split-tree control computes ranks 240/239/1 in all 24 cases and retains
each row witness and independent resultant.
[pcc:unverified]

The common-height left-chain refinement also excludes the constant-factor
escape obtained by centering full-field intermediate coordinates. Its
condition is H^(2D)*C^(D-2)>=p^D, with D=m*2^(m-1) and 1<=C<=p.
The smaller-domain Rust control counts relations across every nonidentity
root, compares ordered mass with an exact shared-mask baseline, and
uses the sum of per-target row ranks for its necessary collection budget.
Some small domains preserve full global rank; an efficient bounded-root
solver remains the next algorithmic obligation. [pcc:unverified]

The sequential Rust prototype isolates bounded integer intermediates by
exact Sturm bisection, then uses the existing two-leaf norm solver. Its
288-case frozen corpus misses all 46 nonempty three-leaf cases; a separate
positive regression exercises both stages. A coefficient-minor proof
excludes a sub-rho exponent for that fixed-base full-column prototype,
without a linear-algebra lower-bound assumption. A separate exact
81-column joint window is excluded by its support-norm bound. Larger
joint modules and other extraction certificates remain open.
[pcc:unverified]

The shifted-module continuation exhaustively enumerates every strict
certificate in a 16-column slice on 52 targets, including 29 with actual
bounded decompositions. Every list is empty. A separate 72-case control
certifies higher-power integral bases by mutual containment, with exact
invariant factors and necessary coefficient-rank bounds. These are scoped
absence and module results, with no general solving-degree or speedup claim.
[pcc:unverified]

## Reproduction

From this directory, run:

    make check
    (cd rational-height-rust && cargo test)
    (cd rational-height-rust && cargo run --release --bin norm-lattice-audit)
    (cd rational-height-rust && cargo run --release --bin split-tree-audit)
    (cd rational-height-rust && cargo run --release --bin centered-domain-audit)
    (cd rational-height-rust && cargo run --release --bin sequential-split-audit)
    (cd rational-height-rust && cargo run --release --bin shifted-module-audit)

The historical reference replay is also retained:

    python3 evidence/reproduce.py
    python3 evidence/reproduce.py --field 101 --all-gcd-targets

The companion script is the supplied standard-library reference replay.
It compares signed witnesses against scalar enumeration, checks
fixed-target polynomial gcds, and checks a target-first batch norm in the
evaluation basis. All curves are synthetic finite controls. The replay
reports exact counts and uses no timing or resource-exponent estimates.

## Research and review

This is an advance in model-specific analysis with a separate correctness
replay. The related repository treatments cover prime-field resultants and
bounded norm-rootfinding. A broader novelty review and independent proof
review are pending. The proof map records the missing formalization. The
draft remains pending publication review.
[Prime-field resultant treatment](https://github.com/isogeny-labs/crypto/pull/4979) ·
[Bounded norm-rootfinding paper](../norm-rootfinding/README.md)
