# Balanced projective S3 auxiliary split — frozen study

Date: 2026-11-29. Draft PR #5495. Producer diagnostic [pcc:unverified].

## Question and prior work

For four summands compare the normalized projective left chain with
the balanced equations

`S3(x1,x2,u) = S3(x3,x4,v) = S3(u,v,xR) = 0`,

where each of `u,v` is `(X:Z)` with `Z²=Z` and `(1-Z)(X-1)=0`.
The balanced split changes equation incidence, not the number of auxiliary
variables or the factor base. Test whether it reduces the dense reducer block
that stopped all tested `t=3` left-chain F4 calls at the one-million-entry cap.
Predictions are conditional: if incidence matters, the balanced arm has a
smaller aborted or completed dense block; if the bottleneck is invariant to
topology, it retains similar size and censoring. Any F4 completion must also
match direct group-law truth. No first-fall-degree or smoothness assumption.

Sources checked before implementation: Semaev, *Summation polynomials and the
discrete logarithm problem on elliptic curves* (2004), Theorem 1,
https://eprint.iacr.org/2004/031.pdf (arbitrary resultant split); Petit,
Kosters and Messeng, *Algebraic Approaches for the Elliptic Curve Discrete
Logarithm Problem over Prime Fields*, PKC 2016 §§2–4,
https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf (low-degree
map and relation system, without an F4 guarantee); repository
`src/cryptanalysis/semaev_projection.rs` (an exact but table-based balanced
four-sum projection), `src/cryptanalysis/semaev_leading_form.rs` (balanced
resultant split), and the raw left-chain panel in
`research/projective_chain_f4_20261128/`. This projective system is a
separate solver hypothesis, not a new summation identity.

## Exactness before measurements

Accept `tree=balanced` only for `m=4,mode=projective`; unsupported tree names
and sizes must fail closed. Check the polynomial system at a witness with one
pair at identity and one finite pair, at `(0:0)` invalid charts, and at two
identity pairs against a finite target. Compare cold oracle outcomes and
returned signed witnesses to an independent group-law reachable set.

## Frozen cold panel

- Public toy curves `(p,a,b,r)=(769,2,5,751)` and `(12289,2,28,12373)`;
  check primality and order before each case. Kummer bases `t in {2,3}`,
  `g=1`, `m=4`.
- Compare `mode=projective` with default left chain and with
  `tree=balanced`. Targets are the same `cancel` target `[2]P` from the
  first base point and fixed `scalar` target
  `[(20261129 mod (r-1))+1]G`. Degree cap 8 for `t=2`, 12 for `t=3`.
  `engine=f4,descent=1,grid_crossover=0,max_nnz=1000000`, solver budget
  250 ms. There are 16 paired arm attempts, no replacement or reroll.
- Rank panel: `p=769,t=3,m=4`, balanced arm, degree 12, scalar targets
  `[k]G` for `k=1..64`, 64 more fresh processes. Replay signed witnesses
  and coefficient rows separately, and compute rank over `F_751` among
  accepted relations. Report F4-generated and fallback-assisted counts
  distinctly; a fallback row does not show F4 relation collection.
- Every attempt constructs its base and prepared oracle in its own process.
  One CPU, 4 GiB address-space cap and 30-second wall deadline. Retain
  source/binary hashes, stdout, stderr, exits, wall and RSS when available,
  including failures and timeouts. Store raw SHA-256 checksums. Charge
  construction, F4 elimination, descent/extraction and fallback separately.
  Local timings are diagnostics, not an admitted EKS performance claim.

Report input degree, matrix dimensions, nonzeros, dense reducer entries,
operation counts, exactness, censoring and rank. A finite sweep cannot prove
`p^{o(1)}` per attempt; an asymptotic argument and independent replay remain
separate obligations even if the balanced panel improves.
