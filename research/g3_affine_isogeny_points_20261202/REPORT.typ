#set document(title: "Genus-3 affine-(2,2,2) transfer: round-1 report")
#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1 / 1")
#set text(size: 10pt)
#set par(justify: true)
#show link: set text(fill: rgb("#1c4587"))

= Genus-3 affine-(2,2,2) transfer: round-1 report

*Study:* `research/g3_affine_isogeny_points_20261202` (isogeny-labs/crypto). *Date:* 2026-12-02.
*Standing:* every number below is `[pcc:unverified]` unless a pcc claim id with verified standing is given.
*Scope:* one public toy instance at $p = 47$ and one group-theoretic lemma; no cryptographic-size statement and no measured speed.

== 1. What round 1 established

#table(
  columns: (22%, 1fr, 30%),
  inset: 5pt,
  align: (left, left, left),
  table.header([*Component*], [*Result*], [*Evidence*]),
  [P1 point counts (exact computation)],
  [For the lab's published $p = 47$ example (hyperelliptic $C: y^2 = f(x)$ of genus 3 and the plane quartic $X$ built from an affine-type $(2,2,2)$ kernel): $N_k = 41, 2267, 103469$ for $k = 1, 2, 3$ on both curves; L-key $(-7, 53, -375)$; $\#J(C)(FF_47) = \#"Jac"(X)(FF_47) = 90523$, prime. So $P_X = P_J$ and the transfer target is a prime-order plane-quartic Jacobian.],
  [`data/verify_p47.json`, `reports/run_p47.log`; independent native replay in §4],
  [Two-point reduction (Prop 1), kernel-checked],
  [If the kernel of $phi: A -> B$ lies in the 2-torsion and $\#G$ is odd, then $d_2 = k d_1 <=> phi(d_2) = k phi(d_1)$ for $d_1, d_2 in G$, and $\#phi(G) = \#G$. The discrete logarithm therefore transfers given $phi$ at the two classes $d_1, d_2$ only.],
  [`lean/TwoPointReduction.lean`; proof gate PASS, 7 theorems, axioms `propext`, `Classical.choice`, `Quot.sound` only (`lean/RECEIPT.md`)],
  [pcc claim],
  [Claim `PCC-20261202-e9c501` (kind `theorem`) binds the two genus-3 endpoints by statement hash and pins `lean/PROOF_MAP.md`, `lean/RECEIPT.md`. Local `pcc verify`: exit 0. Standing: not verified, because the `sign` job on `main` has no `PCC_SIGNING_KEY` and signs no verdicts.],
  [`pcc/claims/PCC-20261202-e9c501.json`; crypto PRs \#6521, \#6529],
  [Library upstream],
  [The generic laws (kernel $m$-torsion, element orders coprime to $m$) as `CryptoLean.Group.KernelTransport` in crypto-lean, beside the reverse-map `CoprimeTransport.dlog_transport_iff`; `ker_torsion_of_dual` shows the old hypothesis implies the new one.],
  [aburan28/crypto-lean PR \#49 (open); local library gate PASS, 1835 theorems, 0 failing],
)

== 2. Point counts (Figure 1)

#figure(
  image("figures/p1_point_counts.svg", width: 100%),
  caption: [P1 at $p = 47$, one curve pair. (a) Recorded projective point counts $N_k$ of $C$ and $X$ over $FF_(47^k)$, log scale, with $p^k + 1$ as reference. (b) Derived power sums $s_k = p^k + 1 - N_k = 7, -57, 355$, identical for both curves, inside the derived Weil bound $plus.minus 6 p^(k\/2)$. Values: `figures/p1_point_counts.data.json` from `data/verify_p47.json` (run verify_p47, 2026-12-02). Exact counts, so no sampling interval applies.],
)

== 3. Pipeline status (Figure 2)

#figure(
  image("figures/pipeline.svg", width: 100%),
  caption: [Status of each step of the genus-3 transfer after round 1. Green: exact computation (P1). Blue: kernel-checked in Lean. Grey: literature (Diem's line sieve on plane quartics, heuristic exponent 1, asymptotic in $q >> d$). Dashed orange: open. The evaluation of $Phi$ on points (P2) is open and was not pursued in this session.],
)

== 4. Independent replay of P1

*Verdict: REPRODUCED* `[pcc:unverified]`. The lab's `validator` agent wrote a standalone Rust binary with no dependencies (`validation/p1-native-replay/`, `src/main.rs` SHA-256 `7f0e2d46…e50c`). It did not read the producer's `src/*.py`, and it read its inputs from commit `84f87b88d1` with `git show`. It ran 50 checks: 50 PASS, 0 FAIL, 49.8 s wall on 4 threads. The producer rebuilt and reran the same binary: again REPRODUCED, the same 50 checks passing, 47.5 s.

#table(
  columns: (auto, 1fr, 1fr),
  inset: 4pt,
  table.header([$k$], [$\#C(FF_(47^k))$ (method A / B)], [$\#X(FF_(47^k))$ (method A / B)]),
  [1], [41 / 41], [41 / 41],
  [2], [2267 / 2267], [2267 / 2267],
  [3], [103469 / 103469], [103469 / 103469],
  [4 (extra)], [4881515 / 4881515], [4881515 / --],
)

- *Methods, both different from the producer's.* $FF_(47^k)$ built on the lexicographically last irreducible modulus, with arithmetic in discrete-log (Zech) form; the log table covering every nonzero element once also proves the modulus irreducible. For $C$, method A uses a square-root-count table and method B the parity of the discrete log. For $X$, method A counts fibres over $y$ by $deg gcd(h, x^q - x)$ and method B enumerates every affine point (about $1.08 times 10^10$ at $k = 3$) plus the line $z = 0$.
- *Frobenius data.* $s = (7, -57, 355)$; both Newton divisions exact; L-key $(-7, 53, -375)$; $\#J = \#"Jac"(X) = 90523$, prime by trial division (coreutils `factor` agrees). The characteristic polynomial equals the published $P_J$; the Weil bound holds, and every eigenvalue has absolute value $sqrt(47)$. The $k = 4$ counts equal the value the L-polynomial predicts.
- *Premises.* $f$ is squarefree over $FF_47$. $X$ is smooth: no singular point over $FF_(47^k)$ for $k <= 4$, and a planted singular quartic is detected at every $k$ (positive control).
- *Negative controls.* Changing $f$'s constant term $33 -> 34$ gives counts $36, 2222, 103254$. Changing $X$'s $y^4$ coefficient $8 -> 9$ gives $51, 2237, 102780$. Both methods agree on each.
- *Finding F1 (provenance).* The committed log and JSON of the producer's run disagree on one flag, because the JSON's `checks` block was edited after the run. No value is affected; see `ERRATA.md`, entry E1.

Not covered: the isogeny $J(C) -> "Jac"(X)$ itself and its kernel (P2).

== 5. Scope, assumptions and limits

- *One instance.* P1 is one curve pair at $p = 47$, taken from `research/g3_affine_isogeny_20261123`. The 75.8% coverage figure in `THEORY.md` is that earlier study's measurement at $p <= 47$ and is not re-measured here.
- *Hypotheses of the Lean statement.* That $Phi$ is an $FF_p$-isogeny of Jacobians, maps $J(FF_p)$ into $B(FF_p)$, and has kernel inside $J[2]$ is assumed, not formalized (fidelity table in `lean/PROOF_MAP.md`).
- *No speed or exponent measurement.* The exponent comparison (rho $3\/2$, GTTD $4\/3$, plane-quartic line sieve $1$) is literature, asymptotic, and not measured at toy size.
- *Implementation language.* The producer's P1 harness (`src/*.py`) is pure Python, which AGENTS.md "Implementation language: no Python" does not allow for research results. It is kept unchanged as historical evidence; the native replay of §4 is the record of reference for P1.

== 6. Remaining dependency and next step

The transfer is usable on an instance only once $Phi$ can be evaluated on the two target classes as effective divisors on $X$ (P2, gates G3/G4 in `PROTOCOL.md`); that step is open. Separately, claim `PCC-20261202-e9c501` reaches verified standing once `PCC_SIGNING_KEY` is configured for the `sign` job, and crypto-lean PR \#49 lands once CI can run on that account.

== Evidence index

`THEORY.md`, `PROTOCOL.md`, `README.md`, `ERRATA.md`, `data/verify_p47.json`, `reports/run_p47.log`, `lean/` (proof, proof map, receipt), `validation/` (native replay), `figures/` (plotting source, data, SVG, PNG), `pcc/claims/PCC-20261202-e9c501.json`; crypto PRs \#6501, \#6504, \#6519, \#6521, \#6526, \#6529; crypto-lean PR \#49.
