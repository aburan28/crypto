# Independent Lean replay of a prime-field decomposition claim

2026-11-29 · Source `kaarelkaarelson/fast-ecdlp@d1deb5abe008e981206ed58cbd83012b6afc3740` · formal component check, not a complete ECDLP speed measurement

## Why this matters for the ordinary-curve graph solver

Kaarelson's [version 2 paper](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/paper.pdf), Theorems 1–3, proposes a `p^{o(1)}` decomposition oracle and a `p^{2/m+o(1)}` expected ECDLP algorithm for every nonsingular curve over `F_p` when `m` is fixed. Thus the stated scope includes ordinary prime-field curves with no exceptional automorphisms. At `m=5` the claimed full exponent is `2/5`, below rho's `1/2`. The source is a counting network for **five-term** relations. It does not turn those rows into edges for the repository's two-term gain graph, and it supplies no usable runtime constant for a cryptographic-size curve. The author's [version notes](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/README.md) and the existing [assessment](../../docs/leads/2026-11-18/fast-ecdlp-v2-assessment/REPORT.md) distinguish this asymptotic claim from practical performance.

This replay checks the formal decomposition component that the complete-cost argument requires. The repository's [ordinary graph transfer](../ordinary_prime_matroid_transfer_20261129/REPORT.md) already checks graph-row correctness on a generic `E(F_p)` control; its two-term relation source remains the limiting cost.

## Source and reproduction

The external repository was cloned at the exact `HEAD` above. Its `lean/lean-toolchain` pins Lean `v4.35.0`; `lean/lake-manifest.json` pins Mathlib at `56a005855ea17e0b0958f73ec801ae140b0a1679`. The paper PDF downloaded from the same GitHub revision has SHA-256 `eacf5acb66cedbd7eb656580322c9770d72f47ad6d95412e3d4e5c87309f696d`. Source review included `lean/Challenge.lean`, `lean/ECDLP/L35_Challenge.lean`, `lean/Solution.lean`, `lean/Verify.lean`, `v2/lean/ECDLPv2/L109_CountChallenge.lean`, `v2/lean/ECDLPv2/L132_Final.lean`, and `v2/lean/Verify.lean`. The root challenge and proof-side `L35` definitions agree textually apart from comments; the challenge states the same expression as a theorem with a deliberate `sorry`, whereas `L35` names it as a proposition.

```sh
git clone --depth=1 https://github.com/kaarelkaarelson/fast-ecdlp.git
cd fast-ecdlp/lean
lake update
lake exe cache get
LEAN_NUM_THREADS=1 lake build Solution
cd ../v2/lean
LEAN_NUM_THREADS=1 lake build Verify
cd ../../lean
LEAN_NUM_THREADS=1 lake comparator --config comparator.json --inadvisably-no-sandbox
```

The successful builds ran in a local 17 GiB, 32 GiB-filesystem container. `lake update` first failed because Mathlib tried to write under a read-only home cache; setting `XDG_CACHE_HOME` to a writable temporary directory resolved that. `lake build -j 2` is not a supported Lake 5 option. An unconstrained parallel build approached the 17 GiB limit, so it was stopped; the single-worker replay reused completed artifacts and finished. Neither successful build reported an out-of-memory event or a proof error. The uncompressed build outputs are 579,692 and 595,991 bytes; exact compressed copies are attached.

Lean 4.35 bundles Comparator. Its default `bwrap` sandbox failed here with `setting up uid map: Read-only file system`; the documented unsandboxed mode was run on this already compiled public source. This retains the observed statement and kernel checks but weakens Comparator's process-isolation assurance. The successful uncompressed Comparator log is 577,557 bytes, SHA-256 `8d5ed62b896b3c1503a23e8d97e294ad822a64c1ca5be04575db3764daeb7306`.

| Formal check | Observed result |
| --- | --- |
| `lean/Solution.lean`, `ECDLP.subexponentialRate` (Theorem 2(ii), search) | `Build completed successfully (9581 jobs)`; axioms `[propext, Classical.choice, Quot.sound]` |
| `v2/lean/Verify.lean`, `ECDLP.L132.countingRate_all` (Theorem 2(i), counting) | `Build completed successfully (9644 jobs)`; same three axioms; a compiled `example` uses that proof at the imported counting challenge's declared type for every `m` |
| v2 relation lattice, recovery, CRT, planted kernel, row and Chernoff statements printed by `Verify.lean` | Each listed statement printed the same three axioms |
| Root `lean/comparator.json`, search challenge versus `Solution` | Exit 0; `nanoda kernel accepts the solution`; `Lean default kernel accepts the solution`; `Your solution is okay!` |

The root build is in [`SEARCH_BUILD.log.xz`](SEARCH_BUILD.log.xz), the v2 axiom output in [`V2_VERIFY.log.xz`](V2_VERIFY.log.xz), and the completed interface check in [`COMPARATOR_UNSANDBOXED.log.xz`](COMPARATOR_UNSANDBOXED.log.xz). `rg 'info: Solution.lean:|Build completed'`, `rg 'info: Verify.lean:|Build completed'`, and `rg 'kernel accepts|Your solution is okay'` reproduce the condensed checks after decompression. The compressed files' SHA-256 values are in [`SHA256SUMS`](SHA256SUMS).

## Interpretation and next dependency

This is independent compilation of the author's fixed-source formal **search and counting statements**, with no `sorryAx` in those theorem dependencies. The root search challenge/proof interface additionally passed Comparator and two kernels, with the isolation caveat above. I also inspected the pinned v2 challenge, final theorem and `Verify.lean`: the compiled `example` above uses the final proof at the challenge theorem's exact declared type. This closes the statement-match question for counting at Lean's type-checking level; no separate Comparator or second-kernel run was made for v2. This is substantial evidence for the proposed decomposition oracle. This replay did not independently prove the paper's Theorem 3 coverage estimate, the complete Theorem 1 expected-time bound, or an executable small-constant implementation. No cold ECDLP run, rho comparison, `PCC-*` claim, or security-size solve is implied by this replay.

## Ordinary prime-order bridge

The paper's Theorem 4 gives a particularly clear path for an ordinary, nonweak curve whose full `E(F_p)` has prime order `q`. Let `P` generate it and `Q=dP`. On a randomly chosen isomorphic model, put the target directly into each sampled point `R_i=alpha_i P+beta_i Q`. The proposed oracle returns a signed `m`-point decomposition over a factor base of size `B=O(p^{1/m})`. With `B+1` successful rows, the `(B+1) x B` relation matrix `M` has a nonzero left-kernel vector `lambda` modulo `q`. All factor-base points lie in the group, so

`0 = (sum lambda_i alpha_i) P + (sum lambda_i beta_i) Q`.

Conditional on the sampled `R_i`, the `beta_i` remain independent uniform elements of `F_q`; choosing `lambda` from `M` leaves `sum lambda_i beta_i` nonzero with probability `1-1/q` (paper Lemma 5.1). Thus `d=-(sum lambda_i alpha_i)/(sum lambda_i beta_i) mod q`, followed by the public check `dP=Q`. **This route needs no separate target descent or full column rank.** It consumes higher-arity matrix rows, not the current two-term graph edges.

Theorem 3's paper-only coverage bound supplies a constant success fraction on a constant fraction of random isomorphic models when `X=floor(p^{1/m})` exceeds its threshold. For generic `A != 0`, its chain uses the nonvanishing of each nontrivial dilation polynomial, a degree bound, an average-energy bound, a Weil-bound factor-base variance estimate, and Cauchy–Schwarz. The final arithmetic gives good-model probability at least `3/4 - 52/X` with `kappa=4`. At `m=5`, `X>=300`, its stated constants are `c'_5=8,045,568` and `c_5(4)=1/269,964,464,357,376`, about `3.70e-15`. I checked this dependency and arithmetic against the primary PDF; the nonvanishing and character-sum proofs are not formalized by the replay.

Theorem 4 then charges `O(p^{1/m+o(1)})` oracle work and `O~(m p^{2/m})` sparse linear algebra, giving the paper's `p^{2/m+o(1)}` expected cold cost. At `m=5` this is the claimed `p^{2/5+o(1)}` bound. This derivation checks the prime-order algebra and cost dependency; it is not an independent verification of Theorem 3, the sparse linear-algebra implementation, or the complete arbitrary-order Theorem 1. The paper itself says the proved decomposition engine does not apply at deployed key sizes; its Lean engine's constants and crossover are not extracted.

## Operational branch of the formal search machine

A source-bound [`branch_audit.py`](branch_audit.py) records the exact pinned Lean-file hashes and its calculation in [`BRANCH_AUDIT.json`](BRANCH_AUDIT.json); a separate Lean `#eval` of the pinned definitions returned the same numbers ([output](BRANCH_AUDIT_LEAN.txt)). The `m=5` proof instantiates `engFullH` with `r=4`. In `L65_Fam`, `Uc(4)=1,544,832·5=7,724,160`; `L92_Hr3` defines `T1(4)=max(T0of(4),4·Uc(4)^4)`, whose exact value exceeds `10^28`. `L92_Br` sends every reduced input shorter than `T1` to `lookCmd`, rather than the asymptotic counting engine. The exact `EdgeInp.len` formula, including the maximum five-term prefix, is at most **195** on the public B677 curve (154 for its fixed target with no prefix), and at most **1,546** for any 256-bit prime-field input. Both are strictly below `T1`.

`lookCmd` is a decision tree whose leaf `tabAns` is defined **noncomputably** by the decomposition count `Zc`; the source does not ship a materialized table or a callable fast-oracle executable for B677 or deployed sizes. The author's toy index-calculus scripts explicitly substitute a brute-force oracle. This code-path finding explains the practical gap without refuting the formal asymptotic existence theorem: a fixed finite lookup tree can be absorbed into its enormous constants. The reported [B677 MITM solve](../ordinary_k5_b677_mitm_20261129/RESULTS.md) therefore remains a test of relation algebra and charged conventional search, not an execution of the Lean engine.

## Manual check of generic coverage

I traced the `A != 0` portion of Theorem 3 through the primary PDF's Lemmas 5.2–5.5, N', F, and Proposition 5.6. This is a check of the argument and its hypotheses, not another machine proof. It uses the standard summation-polynomial vanishing theorem **over the algebraic closure** and the Weil bound for quadratic character sums as external results.

1. For distinct `t_i,t_j` in `I=[1,X]`, `X<p/2`, the cubic `ell(x)=x^3+Ax+B` is separable. If `ell(x)ell(r x)` is a constant times a square for `r=t_j/t_i`, the root sets of the cubics coincide, so `ell(r x)=r^3 ell(x)`. Since `A != 0`, `r=-1` is the only possibility besides `r=1`; `r=1` means equal `t`, while `r=-1` would require `t_i+t_j=p>2X`. Thus the quadratic characters of the distinct `ell(s t_i)` are nontrivial and distinct over `K=algebraic_closure(F_p)(s)`.
2. Suppose the dilation polynomial `g_t(s)=f_{2m}(s t_1,...,s t_{2m};A,B)` were zero for a nontrivial tuple `t` (some value occurs an odd number of times). Semaev's algebraic-closure implication gives signs of the points `P_i=(s t_i,sqrt(ell(s t_i)))` whose signed sum is zero. In the multiquadratic field generated by these roots, project the relation onto the distinct quadratic character for an odd-multiplicity `t_i`. It forces a nonzero integer multiple of `P_i` to be torsion. Torsion of the constant curve over this one-variable function field is constant over the algebraically closed base, contradicting `x(P_i)=s t_i`. Hence `g_t` is nonzero. The weighted degree bound gives `deg g_t <= D'_{2m}=(2m-1)2^{2m-2}`.
3. A nontrivial collision tuple therefore occurs for at most `2D'_{2m}` dilations `u`, since `s=u^{-2}`. Counting the trivial tuples and at most `4^m` sign choices per tuple gives the paper's average-energy bound `mean_u E_m(F^(u)) <= Theta_m X^m + 2*4^m*D'_{2m}*X^{2m}/(p-1)`, where `Theta_m=(2m-1)!!*4^m`.
4. For `A != 0`, the factor-base variance calculation expands `f(u)-X` into quadratic characters. The off-diagonal products `ell(x)ell(r x)` and `x ell(x)ell(r x)` are not constant times squares; the cited Weil bound gives `mean_u (f(u)-X)^2 <= 13X` for `X<=sqrt(p)`, `p>=100`. Chebyshev gives `Pr[f(u)<X/2] <= 52/X`. Markov on the energy with `kappa=4`, then a union bound, gives good-model probability at least `3/4-52/X`.
5. At a good model, at most `(3m-2)f^{m-1}` of the `f^m` tuples are nongeneric; `f>=X/2>=6m` leaves at least `f^m/2`. Cauchy–Schwarz yields at least `f^{2m}/(4E_m)` covered group points. With `X^m<=p`, `X>=p^{1/m}/2`, and `#E(F_p)<=2p`, this gives the stated `c_m(4)`.

I found no field-of-definition or arithmetic mismatch in this `A != 0` chain. The result still depends on the cited external theorems and the paper's proof of each lemma; it does not supply a practical oracle or verify the `A=0` repair. The `F_101` example in the session log is not a counterexample: the primary PDF's Theorem S correctly allows summands over the algebraic closure.

For the existing seeded graph solver, the practical next step remains a fully charged ordinary-prime relation source. The generic five-sum meet-in-the-middle table has a `p^{3/5}` cold table cost at factor-base size `p^{1/5}`; the formal oracle does not supply an executable practical replacement at present.

Sources checked (KB): the repository KB MCP tool was not loaded, and `/workspace/cryptanalysis/scripts/research-kb status` reported `no executable found`; primary external source and the repository reports linked above were used instead.
