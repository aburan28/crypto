# Independent Lean replay of a prime-field decomposition claim

2026-11-29 · Source `kaarelkaarelson/fast-ecdlp@d1deb5abe008e981206ed58cbd83012b6afc3740` · formal component check, not a complete ECDLP speed measurement

## Why this matters for the ordinary-curve graph solver

Kaarelson's [version 2 paper](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/paper.pdf), Theorems 1–3, proposes a `p^{o(1)}` decomposition oracle and a `p^{2/m+o(1)}` expected ECDLP algorithm for every nonsingular curve over `F_p` when `m` is fixed. Thus the stated scope includes ordinary prime-field curves with no exceptional automorphisms. At `m=5` the claimed full exponent is `2/5`, below rho's `1/2`. The source is a counting network for **five-term** relations. It does not turn those rows into edges for the repository's two-term gain graph, and it supplies no usable runtime constant for a cryptographic-size curve. The author's [version notes](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/README.md) and the existing [assessment](../../docs/leads/2026-11-18/fast-ecdlp-v2-assessment/REPORT.md) distinguish this asymptotic claim from practical performance.

This replay checks the formal decomposition component that the complete-cost argument requires. The repository's [ordinary graph transfer](../ordinary_prime_matroid_transfer_20261129/REPORT.md) already checks graph-row correctness on a generic `E(F_p)` control; its two-term relation source remains the limiting cost.

## Source and reproduction

The external repository was cloned at the exact `HEAD` above. Its `lean/lean-toolchain` pins Lean `v4.35.0`; `lean/lake-manifest.json` pins Mathlib at `56a005855ea17e0b0958f73ec801ae140b0a1679`. The paper PDF downloaded from the same GitHub revision has SHA-256 `eacf5acb66cedbd7eb656580322c9770d72f47ad6d95412e3d4e5c87309f696d`. Source review included `lean/Challenge.lean`, `lean/ECDLP/L35_Challenge.lean`, `lean/Solution.lean`, `lean/Verify.lean`, `v2/lean/ECDLPv2/L109_CountChallenge.lean`, `v2/lean/ECDLPv2/L132_Final.lean`, and `v2/lean/Verify.lean`. The root challenge and proof-side `L35` definitions agree textually apart from comments; the challenge states the same expression as a theorem with a deliberate `sorry`, whereas `L35` names it as a proposition. The external Comparator and second-kernel `nanoda` check were **not** run.

```sh
git clone --depth=1 https://github.com/kaarelkaarelson/fast-ecdlp.git
cd fast-ecdlp/lean
lake update
lake exe cache get
LEAN_NUM_THREADS=1 lake build Solution
cd ../v2/lean
LEAN_NUM_THREADS=1 lake build Verify
```

The successful builds ran in a local 17 GiB, 32 GiB-filesystem container. `lake update` first failed because Mathlib tried to write under a read-only home cache; setting `XDG_CACHE_HOME` to a writable temporary directory resolved that. `lake build -j 2` is not a supported Lake 5 option. An unconstrained parallel build approached the 17 GiB limit, so it was stopped; the single-worker replay reused completed artifacts and finished. Neither successful build reported an out-of-memory event or a proof error. The uncompressed raw outputs are 579,692 and 595,991 bytes; exact compressed copies are attached.

| Formal check | Observed result |
| --- | --- |
| `lean/Solution.lean`, `ECDLP.subexponentialRate` (Theorem 2(ii), search) | `Build completed successfully (9581 jobs)`; axioms `[propext, Classical.choice, Quot.sound]` |
| `v2/lean/Verify.lean`, `ECDLP.L132.countingRate_all` (Theorem 2(i), counting) | `Build completed successfully (9644 jobs)`; same three axioms |
| v2 relation lattice, recovery, CRT, planted kernel, row and Chernoff statements printed by `Verify.lean` | Each listed statement printed the same three axioms |

The first result is in [`SEARCH_BUILD.log.xz`](SEARCH_BUILD.log.xz); the v2 axiom output is in [`V2_VERIFY.log.xz`](V2_VERIFY.log.xz). `rg 'info: Solution.lean:|Build completed'` and `rg 'info: Verify.lean:|Build completed'` reproduce the condensed checks after decompression. Their SHA-256 values are listed in [`SHA256SUMS`](SHA256SUMS).

## Interpretation and next dependency

This is independent compilation of the author's fixed-source formal **search and counting statements**, with no `sorryAx` in those theorem dependencies. It is substantial evidence for the proposed decomposition oracle. The external Comparator was not run, and this replay did not independently prove the paper's Theorem 3 coverage estimate, the complete Theorem 1 expected-time bound, or an executable small-constant implementation. Those are still separate checks before calling a below-rho ECDLP result established end to end. No cold ECDLP run, rho comparison, `PCC-*` claim, or security-size solve is implied by this replay.

For the seeded graph solver, the practical next step remains a fully charged ordinary-prime relation source that produces enough independent higher-arity rows and completes target descent. The existing generic five-sum meet-in-the-middle table has a `p^{3/5}` cold table cost at factor-base size `p^{1/5}`; the formal oracle does not supply a practical replacement at present.

Sources checked (KB): the repository KB MCP tool was not loaded, and `/workspace/cryptanalysis/scripts/research-kb status` reported `no executable found`; primary external source and the repository reports linked above were used instead.
