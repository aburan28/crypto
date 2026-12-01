# Vacant slots collapse into already-measured objects

**Report:** representations of Semaev's summation polynomials and alternatives to them for the point decomposition step (PDP) of elliptic-curve index calculus. **Date:** 2026-11-30. **Status:** literature-and-ledger survey; no new measurement; nothing promoted. **Inputs:** the seven research notes in [`notes/`](notes/); where notes disagree, [`notes/recorded_native_results.md`](notes/recorded_native_results.md) governs. Prior program reports are cited, not re-summarised: the *Beyond Semaev* design and empirical reports of 5 Nov 2026 (18 encodings at tier 0) and the final verdicts of the same date (local reports, not in this repository), and the October report [`reports/Index calculus leads next steps.md`](../../reports/Index%20calculus%20leads%20next%20steps.md), whose "unexecuted" list is out of date (§6.1). **Repository convention:** the Conductor conflict check for this study's paths returned HTTP 500 (`conductor status`, `conductor check` and the MCP check alike), so the paths are not cleared; `.conductor/` is not initialised in this checkout.

**Tags.** Every number and claim carries one of these.

| Tag | Meaning |
|:--|:--|
| RECORDED | committed study output with path and run id, from checked-in Rust tools (`recorded_native_results.md`) |
| FT | primary source read in full, or the cited sections of a full text |
| ABS | abstract or landing page only |
| SNIP | search-engine excerpt of a PDF that could not be fetched (the notes' "FT-x", "PDF excerpt read") |
| SCRATCH-UNCERTIFIED | one-off CAS or script computation in this survey (the notes' "COMP") |
| DERIVED-UNCERTIFIED | worked out in this survey by an agent, not verified (the notes' "DERIVED") |
| INT | internal ledger record: repo file, knowledge-base chunk, session log, prior program report |
| REC | recalled, not re-verified |

"Title only" is weaker than ABS. NATIVE-DOC marks a command taken from a tool's doc header and not executed. A conclusion rests on RECORDED or FT evidence or says where only DERIVED, SCRATCH or INT evidence exists; §8.4 names the native check for each uncertified number.

**Conventions.** $S_n$ is Semaev's polynomial in $n$ variables; the PDP with $m$ free summands uses $S_{m+1}(x_1,\dots,x_m,x_R)$, of per-variable degree $2^{m-1}$ [FT]. "Sectioned" means $x_R$ is specialised, leaving $m$ unknowns. Every count states polynomial, variables, sectioning and field. $\delta=\log_p B$ for roots below $B$; $\delta^*$ is the asymptotic lattice reach; $d_{\mathrm{reg}}$ is the degree of regularity; tier 0 is the toy tier ($p\in\{1009,1021,10007\}$, $m\le4$, $B\le12$). FGHR's and the campaign's $n$ is this report's $m$.

## 2. Bottom line

[pcc:unverified] - **Nothing found is both a new encoding and an advantage.** Every representation of the $m$-sum condition, in the literature and in the ledger, is $S_{m+1}$ in a Möbius frame, an expansion that eliminates back to it, a torsion or automorphism quotient, or a different solver or factor base for the same system. [FT: FHJRV Prop. 5, FGHR Thm 4.1] [INT: Beyond-Semaev C3, C8]
- **Unique, as no external counterpart found:** support data for the sectioned polynomial (dense: 9, 125, 6,561 monomials at $m=2,3,4$; $e$-encoding 6, 35, 495) [RECORDED]; the W10 and item-05 lattice closure ($\delta^*=1/6,\,1/24,\,1/80$; best shared-target reach 0.01398) [RECORDED]; the isogeny-pullback factorisation (Theorem 4.2) and transport-conservation lemma [INT]; the $u=x/y$ ring-form quotient on double-odd curves, tying the Kummer class at $D=2^{(m-1)^2}$ for $m=3,4$ [INT]. Each is bookkeeping, a constant factor, or a closure.
- **No alternative to $S_m$ both dispenses with it and beats rho where $S_m$-index calculus does not.** The only polynomial-free PDP in the literature is McGuire–Mueller Algorithm 4.1, cost $O(p)$, the mechanism of the program's pair-table oracle [SNIP] [INT]. Transfers and the trace-zero variety cover small curve classes; Gorla–Massierer's decomposition system is Semaev-based [SNIP].
- **Slot 1, theta/Kummer:** not an opening at any level on any of the four curve classes. Level 2 is $S_{m+1}$ up to a Möbius map and its torsion quotient is FGHR and FHJRV; level 3 is the complete-addition family (760× slower at tier 0); level 4 has no rational structure on any class, and its structure-free $\lvert4O\rvert$ embedding is that family again [INT]. The one untested system is the $\lvert4O\rvert$ biquadratic embedding.
- **Slot 2, Coppersmith:** recorded verdict NEGATIVE. The full-rank triangular single-polynomial family is closed in both encodings at $1/6,1/24,1/80$ against the $1/5$ needed at $m=4$; the best shared-target system gains 1.12×; the shared-target window is empty; curve equations give exactly no gain. Open per the recorded study's own scope: Gröbner-optimal shifts, non-top-corner leading monomials, unravelled linearisation [RECORDED].
- **Slot 3, GLV:** real (nothing published) and closed by structure on prime fields. An endomorphism of a prime-order subgroup is a scalar, so it relabels, adds coefficient relations, inflates degree under pullback, or folds columns by the eigenvalue order (12, 4, 3 measured; "S ÷ 3.0 with the count on its floor" over $\mathbb{F}_{p^3}$) [INT]. GLV-lattice coefficients fail on the degree of $x\circ\alpha$ [DERIVED-UNCERTIFIED]. On subfield curves Frobenius changes the number of systems, not the encoding [SNIP] [INT].
- **Other leads:** all ten "unexecuted" October items were run on 2026-10-14 [RECORDED]. What remains: the campaign's five "what to build on" items (§6.1), residuals inside the slots (§6.2), the owner's open items (§6.3), and external under-explored items with unchecked ones marked (§6.4).
- **How far the numbers can be trusted:** RECORDED numbers are committed outputs of checked-in Rust tools with run ids, unit tests and controls; none of that code was read or re-run here (both volumes about 99% full), so this report certifies no code. No scratch number is certified; three scratch scripts had defects (§8.2); one internal figure ($1/9$) and several monomial counts are superseded (§7).

## 3. The question, and what "unique" can mean

"Unique" splits into six senses, and the survey answers each. A **new hypersurface** for the $m$-sum locus is excluded by universality: every $x$-only polynomial vanishing on the locus is a multiple of $S_{m+1}$ [INT: Beyond-Semaev Barrier 1, proof sketch not formalised]. A **new coordinate** is $x$ up to a homography and a translation, since every degree-2 map $E\to\mathbb{P}^1$ is $h\circ x\circ\tau_{-Q}$ ([FHJRV, Prop. 5](https://link.springer.com/chapter/10.1007/978-3-642-55220-5_3)) [FT]; only the monomial support moves, and coordinates of degree $n\ge3$ lose by the degree law $\deg_t S^f\ge n^{m-1}$ [INT]. A **new symmetry quotient** needs a new group: torsion translations give FGHR and FHJRV [FT]; the CM automorphism moves the target and is not a symmetry of the fixed-target system [INT]; quotients by $E[3]$ and by a genus-2 Kummer or theta group are unmeasured [INT]. A **new circuit** (chain, tree, chart) eliminates to $S_{m+1}$, measured exactly for the $S_3$-chain [INT]. A **new solver or factor base** keeps $S_{m+1}$. That leaves **new exact data** as the only sense with items lacking an external counterpart.

| Axis | Choices found | Equivalence class |
|:--|:--|:--|
| Kummer-line coordinate, $E/\langle\pm1\rangle\cong\mathbb{P}^1$ | Weierstrass $x$, Montgomery $x$, Edwards $y$, Jacobi $y$ or $z$, Hessian $X+Y$, Legendre, level-2 theta, $u=x/y$ | K1: one hypersurface up to a Möbius map per variable [FT] |
| Curve model | Weierstrass, Edwards, Montgomery, Hessian, Jacobi | K1: $d_{\mathrm{reg}}$ invariant at $m=2,3$ on toy curves [INT] |
| Degree-$n$ coordinate, $n\ge3$ | Hessian abscissa | degree $n^{m-1}$; factor-2 loss at fixed $B$ [INT] |
| Symmetry quotient | $S_{m+1}$-invariants; $D_m$-invariants $K[s_1,\dots,s_{m-1},e_m]$; $G_4$-invariant field; char-2 $P_{\phi,k}$; $D_4$ on $E(\mathbb{F}_{p^4})$; CM $u=x^t$ | K3: torsion quotients are FGHR and FHJRV, factor $2^{\omega(m-1)}$, ideal degree $2^{(m-1)^2}$ [FT]; the CM quotient folds columns only [INT] |
| Field of definition | base; extension (level-4 theta); subfield (Frobenius-collapsed form, invariant bases) | K6: extension embedding is a loss for fixed $k$ [INT]; the collapsed form is trace-zero membership, and the system stays Semaev plus descent [SNIP] |
| Structural encoding | $S_{m+1}$; Riemann–Roch determinant; elliptic nets; singular-curve products | K7: nets equivalent to $S_n$ [SNIP]; the determinant is exact and 74–87× slower [INT] |
| Circuit or evaluation | $S_3$-chains; addition trees; guarded charts; Veronese; evaluation without materialisation | K2: expansions eliminate to $S_{m+1}$ (measured: exactly $S_5$) [INT]; evaluation changes the solver only [SNIP] |
| Solver and membership | F4, XL, SAT/ANF/SMT, MITM, tensor trains, lattices; product, tower, subspace, algebraic, Frobenius-stable bases | same system; MITM ahead by $2\times10^4$–$2\times10^5$ at tier 0 [INT]; yield conserved at equal base size [RECORDED item 2] |

A proposal is new only if it leaves the Kummer line, uses a group that is not a torsion-translation group, or changes the solver or membership rather than the polynomial.

## 4. Known representations and alternatives

### 4.1 Monomial counts, with the object stated

| Count | Object | Field and instance | Tag |
|:--|:--|:--|:--|
| 13 | $S_3$, 3 variables, unsectioned, short Weierstrass | over $\mathbb{Z}[a,b]$ | SCRATCH-UNCERTIFIED; FT for the form [S1] |
| 439 | $S_4$, 4 variables, unsectioned | prime field | SCRATCH-UNCERTIFIED; INT |
| 54,777 of 59,049 | $S_5$, 5 variables, unsectioned | prime field | INT |
| 9 of 9 | $S_3(\cdot,\cdot,x_R)$, 2 unknowns, sectioned, dense on $[0,2]^2$ | one 61-bit prime, random $a,b,x_R$ | RECORDED |
| 125 of 125 | $S_4(\cdot,\cdot,\cdot,x_R)$, 3 unknowns, sectioned, dense on $[0,4]^3$ | same | RECORDED; SCRATCH over $\mathbb{F}_{1009}$ agrees |
| 6,561 of 6,561 | $S_5(\cdot,\cdot,\cdot,\cdot,x_R)$, 4 unknowns, sectioned, dense on $[0,8]^4$ | same | RECORDED |
| 6,491 | "S_5", Beyond-Semaev empirical report (Sage) | prime field | INT, superseded |
| 5,193 | "buggy S_5", design-report pilot, withdrawn | prime field | INT, withdrawn |
| 6, 35, 495 | $G(e_1,\dots,e_m)$ of the sectioned polynomial, $m=2,3,4$; full simplex | as W10 | RECORDED |
| 5, 43, 1100 | $g_n(e_1,\dots,e_n)$, $n=3,4,5$ variables, unsectioned; per-$e$ degrees $(1,2,1)$, $(4,3,4,3)$, $(6,8,6,8,6)$ | $\mathbb{Q}(a,b)$, $\mathbb{F}_{2^{31}-1}$, one generic curve | SCRATCH-UNCERTIFIED; total degree $2^{n-2}$ FT |
| 5, 36, 940 | "Semaev polynomials" in FHJRV Table 2 (odd characteristic, twisted Legendre) and on Vitse's slides | extension field | FT, SNIP; not reconciled with 5, 43, 1100 |
| 5, 13, 182, 4,125; 3, 6, 32, 396 | FHJRV $P'_{k}$, $Q'_{k}$, $k=3,\dots,6$ (one, full 2-torsion) | odd characteristic | FT |
| 2, 3, 9, 50, 247, 470,369 | FHJRV $P_{\phi,n}$, $n=3,\dots,8$ | characteristic 2 | FT |
| 9 | FGHR $f_3$ in Edwards $y$, as implemented in ml-cryptanalysis | over $\mathbb{Z}[r]$ | INT |

The recorded tool finds every sectioned polynomial dense on its Newton box, so 6,491 is the Sage run's own object or an artifact [RECORDED]. The internal conflict "5193 / 6491 / 54777" [INT] resolves by object: withdrawn, superseded, unsectioned.

### 4.2 External representations of the summation condition

| # | Representation | Key data | Status | Tag |
|:--|:--|:--|:--|:--|
| R1 | Semaev $S_n$ in Weierstrass $x$, $n$ variables; $S_3$ as the differential-addition quadratic (R1, R19) | degree $2^{n-2}$ per variable; total $(n-1)2^{n-2}$; $S_3$ has 13 monomials | defining object | FT [S1, S2, S7, S25] |
| R2 | General-Weierstrass form, any characteristic; char-2 form $S_3=e_2^2+e_3+a_6$ (R2, R10) | same recursion; curve-free on Koblitz curves; descended $S_3$ has first fall degree 2 | proven | FT [S2, S6, S16] |
| R3 | $S_n$ in elementary symmetric functions (R3) | total degree $2^{n-2}$ in $e$; regular after descent; change of order divided by $(m!)^{\omega}$ | proven; regularity observed | FT [S3, S7]; counts SCRATCH |
| R4 | Power-sum coordinates (R4) | not regular; degree 12 against 8 | measured, negative | FT [S3] |
| R5 | $S_3$-chains with auxiliary abscissae (R5) | lowers degree, adds variables; $d_{\mathrm{reg}}=3$ ($n\le16$), 4 ($n=17$–$30$), $\ge5$ ($n=40$) | heuristic, measured | FT [S1, S2]; ABS, SNIP [S15] |
| R6 | Curve-model-native $f_n$ in Edwards $y$, Jacobi $y$ or $z$ (R6, R7) | degree $2^{n-2}$ per variable; invariant under even sign changes ($D_n$) | proven | FT [S3] |
| R7 | Dihedral-Coxeter invariants $K[s_1,\dots,s_{m-1},e_m]$, weights $(2,\dots,2,1)$ (R8) | ideal degree $2^{(m-1)^2}$; $\tilde O(m\,2^{3(m-1)^2})$ proven, $\tilde O(m^2 2^{\omega(m-1)^2})$ heuristic; about 400× at $m=4$ | proven (conditional), measured | FT [S3] |
| R8 | Torsion-symmetrised $P_{\phi,k}$, $Q_{\phi,k}$ (R9) | terms in §4.1; 8th symmetrised polynomial in about 40.5 CPU-hours | proven | FT [S4] |
| R9 | Binary-Edwards invariant variables (R11) | same per-variable bound; lower Boolean degree; SAT solvers | measured, negative | ABS, SNIP [S5] |
| R10 | Frobenius-collapsed form $\tilde f_n$; Frobenius-invariant factor base (R12, R13) | $\tilde f_5$ of degree 32 is trace-zero membership, not a PDP encoding; the base divides systems by $n$ and linear algebra by $n^2$ | proven, experiments | FT [S6, S7]; SNIP [S9] |
| R11 | Rational-map-tower factor base; divisor (Riemann–Roch) route (R14, R15) | tiny instances, 4,975 s per Gröbner basis; a route to symmetrised $S_n$ | heuristic; practical | FT [S3, S13, S15] |
| R12 | Elliptic-net polynomials $\Psi_v$; degenerate nodal and cuspidal polynomials (R16, R17) | nets give the same index calculus as $S_n$; singular forms yield NP-completeness | proven | SNIP [S11]; FT [S2] |
| R13 | Evaluation without materialisation (McGuire–Mueller) (R18) | evaluates $S_9$, $S_{10}$; $O(p\log^2 p)$; below rho | measured (small $p$), heuristic | ABS, SNIP; §3 not read [S10] |
| R14 | Not found externally: theta or Kummer coordinates; CM-invariant coordinates; isogeny pullbacks (R20–R22) | one opaque abstract for the CM case | not found | ABS [S19, S20] |
| R15 | Decomposition without summation polynomials: Diem's toric method (R23) | $e^{O(\max(\log q,\,n\sqrt{\log q},\,n^{3/2}))}$; nothing for prime fields | existence result | KB summary [S23] |

Parenthetical numbers are the row numbers of `external_representations.md`.

### 4.3 External alternatives to $S_m$

| Family | Alternative | Key data | Verdict and scope | Tag |
|:--|:--|:--|:--|:--|
| nets | Elliptic-net encoding; EDS association and residue (Saito et al. 2011; Lauter–Stange; Shipsey–Swart) | equivalence theorems; $q-1$ case only | closed: the same attack as via $S_n$ | SNIP [S11]; INT |
| Weil restriction | Gaudry's abelian-variety PDP (2009); trace-zero variety (Gorla–Massierer 2015) | Gaudry uses $f_{n+1}$ for $E$; the trace-zero system has $2n-1$ equations in $2(n-1)$ unknowns, Semaev-based | $S_m$-free only for general abelian varieties | SNIP [S9, S12] |
| factor base | Diem's refined base; PKM 2016; Amadori–Pintore–Sala 2018 | APS needs one relation | $S_m$ central | ABS, SNIP, INT |
| chain | Chained $S_3$ (Karabina; Semaev 2015) | $2^{c\sqrt{n\ln n}}$, $c\approx1.69$, under the first-fall-degree assumption | re-parametrisation; eliminates to $S_5$ [INT] | ABS, INT |
| group law | McGuire–Mueller Alg. 3.1 and 4.1 | 4.1 uses no Gröbner basis and no summation polynomial; $O(p)$ per internal notes, not re-verified | the only polynomial-free PDP found; no advantage over rho; the internal pair-table oracle | SNIP, INT [S10] |
| lists | Delaplace–May 4-list representation (2019) | $p^{1.314}$ for some $\mathbb{F}_{p^2}$ curves; lists of size $p^{3/4}$ too costly | slower than rho; under-explored | ABS [S32] |
| group law | Mahalanobis zero-minor encoding (2017–2026) | complexity not extracted | unverified | ABS [S35] |
| lifting | Xedni calculus (1998, 2000) | no successful instance | ruled out by its authors | INT, REC |
| solver | Boolean, SAT, ANF, SMT; Courtois dense systems | FPPR $O(2^{c n^{2/3}\log n})$, $c<2$, heuristic | solver-level; $S_m$ central | INT |
| geometry | Di Tullio–Pal quadrics; QUBO and annealing | F4 below prime 500,000; toy sizes | no asymptotic claim | ABS; INT |
| Jacobian | Nagao Mumford representation; Faugère–Wallet summation ideals; GHS; Joux–Vitse cover (2012); Tian transfer (2023) | Joux–Vitse: 149-bit subgroup of $E(\mathbb{F}_{p^6})$, about 110,000 CPU-hours (KB-relayed); Tian: $\tilde O(q)$ for some prime-order $E(\mathbb{F}_{q^3})$; GHS at $n=131$: genus 1, $2^{130}-1$ or $2^{130}$ [INT] | small classified classes; $S_m$-equivalent at $g=1$ | ABS, INT [S13, S31, S33] |
| factor base | GGMP; Tsakou–Ionica endomorphism-reduced bases | relation count and linear algebra only | $S_m$ central | FT [S6]; SNIP [S37] |
| absent | Theta or Kummer addition laws as encoding; Lemaire's abelian-variety polynomials | none found; paper not located | §5.1 | search result |

[pcc:unverified] No decomposition encoding was found that both dispenses with $S_m$ and beats rho where $S_m$-index calculus does not already do so [ABS, SNIP, INT throughout].

### 4.4 Internal results: every negative result with its scope

| Item (scope) | Result | Tag |
|:--|:--|:--|
| Native Edwards against Weierstrass Semaev (toy, cofactor 4) | $d_{\mathrm{reg}}=2$ flat on both at $m=2,3$ | INT |
| Edwards $D_3$ system over $\mathbb{F}_{p^3}$ (cofactor 4, one runner) | 1/56 per attempt; pipeline 58×; $D$ 9 against 10; yield 1/24; $S_{\mathrm{IC}}/S_\rho$ 822–2030 | INT |
| Edwards 2-torsion quotient in tree gluing (cofactor 4); $u=x/y$ class on double-odd curves (toy) | $D$ 5,5,5,6 against 6,6,7,$\ge7$; the two classes tie at $D=2^{(m-1)^2}$ (16, 512 at $m=3,4$) | INT |
| CM coordinates at $j=0$ (tier 0); $D_4$ $Y$-line on $E(\mathbb{F}_{p^4})$ | $S_3$: 9 against 13 monomials, cost-invisible; 47.5–48.4× less per decomposition; fitted exponents above one half | INT; RECORDED item 1 (18.2×, later MEASURED-UNMATCHED) |
| Mixed volume | equals the box Bézout number $(m-1)!\,2^{(m-1)(m-2)}$, exact at $m=3,4,5$ | INT (certificate; the leads report says proved) |
| Riemann–Roch determinant, Veronese, complete-addition tree, chained $S_3$ (tier 0) | 74–87× slower; 440×; 760×; the chain's $d_{\mathrm{reg}}=3$ is an artifact: its elimination ideal is exactly $S_5$ | INT |
| Lifted determinant; quotient-algebra solver; map families; DFT ring; isogeny class; algebraic bases (tier 0) | not zero-dimensional; 280× slower than MITM with a free GB; no family effect; constants only; yield 1.000000 over 288/288 cells | INT; RECORDED item 2 (0.93–1.03×) |
| Tower membership | lowers degree (7 against 13 at $B=13$) without bounding it; slope undecided; decisive cells need 130–380 GB | INT; RECORDED item 3 (plateau at 7 breaks with msolve) |
| Pair-table oracle; MITM baseline; residual walks; elliptic nets; tensor trains | 383× and 1,535× against Gröbner (subroutine only); algebraic solvers $2\times10^4$–$2\times10^5$ behind MITM; every residual-walk variant 528×–4,000× rho; charged exponent 1.97–2.80 against BSGS 1.17–1.32; bond ranks near full | INT |
| edclp lattice and hybrid ideas (toy, $p\le96$ bits); isogeny pullback; covers; $n=131$ | 3-dim LLL threshold 0.085–0.105 against 0.083: no gain; MINLP 0/3; pullback $d\times$ larger; isogeny as a map gives $\Omega(\sqrt r)$; stable subspaces only in dimensions 0, 1, 130, 131 | INT; RECORDED items 5, 8 |
| November 2026 lanes (Prime31, $n=83$, one runner each; no F4 evidence) | RR9 certificates 70/70; BSGS 170.113 ms against mixed IC 2,221.474 ms; lex barrier $2^{m-1}$ abscissae; charts 568 variables at $m=3$; exterior-4 compression killed; one Krylov extraction in 30.3 s; genus 2 and 3 sibling refuted (12×, 98×); $n=83$ fibres 13.5 bits above rho | INT (producer logs) |

The program's summary over $\mathbb{F}_p$: "no end-to-end IC gain from Edwards/Montgomery/Hessian models over $\mathbb{F}_p$, constant column folds only (2 on NIST P-curves, 6 on secp256k1, 4 on Curve25519)" [INT: session log 2026-10-31; underlying note not read].

## 5. The three slots

### 5.1 Theta and Kummer addition laws: $S_{m+1}$ in disguise

[pcc:unverified] **External status.** No index-calculus use of theta or Kummer addition laws was found; the Kummer papers located are about arithmetic [ABS, SNIP]. The primary sources close the slot. The Kummer line is $\mathbb{P}^1$ with the abscissa (Gaudry–Lubicz §6.2) [SNIP]. Every degree-2 map to $\mathbb{P}^1$ is a homography of $x$ composed with a translation (FHJRV Prop. 5), 2-torsion translation is a homography of any degree-2 coordinate (Lemma 6), a linearising frame needs a 4-torsion abscissa (Prop. 8), and the torsion groups that can act on a coordinate line are $E[2]$, cyclic groups and $E[\mathrm{char}]$ (Prop. 4) ([FHJRV](https://link.springer.com/chapter/10.1007/978-3-642-55220-5_3)) [FT]. The 2-torsion quotient has invariant ring $K[s_1,\dots,s_{m-1},e_m]$; the full-2-torsion quotient has only an invariant field (Prop. 7, 12, 13, 14) [FT]. FGHR prove the PDP solvable in $\tilde O(m\,2^{3(m-1)^2})$, heuristically $\tilde O(m^2 2^{\omega(m-1)^2})$, under regularity, with about 400× measured at $m=4$; adding 4-torsion does not lower the ideal degree ([FGHR, Thm 4.1, §4.2](https://link.springer.com/article/10.1007/s00145-013-9158-5)) [FT]. Hessian summation polynomials are $S_n$ in the Kummer coordinate $X+Y$ [SNIP]. Barbulescu–Robert–Sarkis classify Kummer models as "symmetric" or "anti-symmetric" about a 2-torsion point [ABS].

**Internal status.** The Kummer line is "the terminal" model, with $\mathrm{disc}_T S_3=16 f(x_1)f(x_2)$ checked natively on 10,000 pairs [INT]. Level-4 theta is closed structurally for prime order [INT]. The FGHR symmetry was measured as a constant factor in three repos (§4.4) [INT]. Genus-2 Kummer and theta quotients are specified and not run [INT].

**Analysis.** At level 2 the theta addition law is the $x$-only differential-addition law and the level-2 theta coordinates are homogeneous coordinates on that $\mathbb{P}^1$ [DERIVED-UNCERTIFIED; SCRATCH numerics], so "$S$ in theta coordinates" is $S_{m+1}$ after a Möbius map per variable: same zero set, degree and solution count [DERIVED-UNCERTIFIED]. The only non-degree-1 content is the torsion quotient, FGHR and FHJRV. A level-2 theta structure is rational only with full rational 2-torsion; with one 2-torsion point the FGHR and FHJRV setting is all that is rational; with prime order, nothing beyond the bare line [DERIVED-UNCERTIFIED]. At level 3 the embedding is the plane cubic $\lvert3O\rvert$, so the encoding is the complete-addition tree in a $\mathbb{P}^2$ model. At level 4 a theta structure needs $E[4]$ rational, which requires 16 dividing the group order, whereas the $\lvert4O\rvert$ embedding $(1,x,x^2,y)$ is rational for every curve and its biquadratic law is again the complete-addition family [DERIVED-UNCERTIFIED].

| Level and class | Verdict | Data | Basis |
|:--|:--|:--|:--|
| 2, prime order | equivalent to $S_{m+1}$; the chain eliminates to it | 6,561 terms, ratio 1.000 | FT, SNIP, INT |
| 2, cofactor 2 | equivalent; the extra is the $D_m$ quotient | $D$ = 16, 512, $2^{16}$ at $m$ = 3, 4, 5 | FT, INT |
| 2, cofactor 4, cyclic 4-Sylow | equivalent; 4-torsion only linearises the involution | about 400× at $m=4$ | FT, INT |
| 2, full rational 2-torsion | equivalent; the quotient is an invariant field | 6.66 s per decomposition at $m=5$ | FT |
| 2, binary Koblitz | equivalent; the quotient is FHJRV's char-2 $P_{\phi,k}$ | 3, 9, 50 terms at $m$ = 3, 4, 5 | FT, SNIP |
| 3, any class | equivalent to the complete-addition tree; only an $E[3]$-symmetrised system (9 dividing the order) is unmeasured | 760× at $m=3$; 3-torsion frame "does not pay" | INT, SNIP |
| 4, prime order and cofactor 2 | closed as a structure (no rational $E[4]$ over the base field); the $\lvert4O\rvert$ embedding is complete-addition-like | 760× (tree), 440× (Veronese) | INT, FT |
| 4, cofactor 4 and binary Koblitz | equivalent; 4-torsion adds nothing to the solve | slower despite lower $d_{\max}$; rho still faster | FT, ABS |

**Verdict.** Empty in the literature; not an opening as an object. Its only non-trivial content is the torsion quotient: a constant factor $2^{\omega(m-1)}$, exponent unchanged [FT, INT]. Two inaccuracies in the internal closure text do not change its verdict (§7). The residue is a constant factor, the $m=5$ quotient in the $u$ class [INT]. A Möbius frame with fewer monomials than 13, 439, 54,777 is not excluded and would be a support effect only [INT].

**Cheapest falsifier** [DERIVED-UNCERTIFIED as a design]. Build the one system never built, the $\lvert4O\rvert$ biquadratic system, on three curves over $\mathbb{F}_{1009}$ (prime order; double-odd with no 4-torsion abscissa; one with a 4-torsion abscissa): coordinates $(x^2:x:y:1)$, two Riemann quadrics, a biquadratic addition law per node of a balanced tree; $m\in\{3,4\}$, $B\in\{4,8,12\}$, 30 targets including unsatisfiable ones. Measure the elimination ideal in the $x_i$ (it must be $(S_{m+1})$ exactly), the solution count, $d_{\mathrm{reg}}$, the rank profile, and on the torsion classes the same for the $D_m$-invariant and flat systems; controls are a support-matched random system, the $\lvert3O\rvert$ tree and a random $\mathrm{PGL}_4$ frame change. Expected: the ideal is $(S_{m+1})$ and the solver profile is at or above the tree's, which closes the level-4 addition-law encoding on every class; a proper multiple would be an instrument defect. Native route: `gb_cas_export`, `identity_certificate.rs` (§8.4).

### 5.2 Lattice and Coppersmith methods on bounded roots: recorded verdict negative

[pcc:unverified] **External status.** No published work applies Coppersmith's method to the PDP form, all $x_i$ small and the target fixed [search result]. Semaev poses the bounded-solution problem as open and names no lattice method [FT, via a search-engine mirror; KB chunks]. Galbraith's textbook: "Coppersmith's method … seems not to be useful for this task", with no bound or citation ([§15.8.1](https://www.math.auckland.ac.nz/~sgal018/crypto-book/main.pdf)) [FT]. The full text of Petit–Kosters–Messeng has no lattice analysis ([PKC 2016](https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf)) [FT]. The one paper combining Coppersmith with $S_3$ is adjacent, not PDP: Mefenza–Vergnaud prove reach $p^{1/8}$ for $S_3$ with two bounded unknowns and $p^{n/(4(n+1))}$, tending to $p^{1/4}$, for chains of shared-unknown $S_3$ equations, for a generator with known high bits ([TCS 2020](https://hal.science/hal-02568170/document)) [FT]; their cost is "prohibitive because of large dimension" [SNIP]. The 2024–2026 automated-Coppersmith line supplies what the recorded study did not use: Ryan's Gröbner strategy that "provably computes an optimal set of shift polynomials", heuristic overall, with `cuso` ([ePrint 2024/1577](https://eprint.iacr.org/2024/1577), [cuso](https://github.com/keeganryan/cuso)) [SNIP, ABS], and the multi-polynomial linear program of Ding et al. ([ePrint 2026/1027](https://eprint.iacr.org/2026/1027)) [SNIP via a third-party note]. No published lower bound covers an oracle using the coordinate representation: Shoup and CGK quantify over random encodings, and the 2026 structured generic-group model captures a different structure [ABS; slides FT; REC for Shoup].

**Internal status: the recorded study governs.** W10 (`research/lit2026_w10_s5_coppersmith_20261011/README.md`, run `reports/run-20261011T2118Z/`): $\delta^*(S_3)=1/6$, $\delta^*(S_4)=1/24$, $\delta^*(S_5)=1/80$ for the sectioned polynomial in $m=2,3,4$ unknowns; family ceiling $1/(md)$ of $1/4$, $1/12$, $1/32$; closed for full-rank triangular single-polynomial lattices in both the $x$- and the $e$-encoding; the optimum over all monomial sets equals the best box in 70 of 70 cells [RECORDED]. Arity $m=4$ needs $\delta\approx1/5$; $\delta^*(S_5)$ is short by 16×. The $1/80$ is a derived Jochemsz–May limit; only $S_3$ was measured: Howgrave–Graham holds to $\delta=0.10$, the heuristic criterion fades between 0.12 and 0.16 [RECORDED]. Item 05 (`research/ic_next10_20261014/05-multipoly-lattice/README.md`, run `reports/run-20261014T1905Z/`), verdict NEGATIVE [RECORDED]: best $S_5$ variant, three targets sharing two summands, $\delta^*\approx0.01398$, 1.12× the single-polynomial $1/80$; best two-target variants 0.01361 ($s=3$) and 0.01313 ($s=1$); every variant with top-corner leading monomials stays below $1/32$, "for every monomial set, every multiplicity $\ell$ and every sublattice"; at $m=4$ every sharing pattern leaves the shared-target window empty; curve equations give "exactly no gain"; the $S_3$ chain with large intermediates admits no lattice; a planted root on a shared $S_3$ pair was recovered in 7/12 against 2/12 trials at 56 bits and 17/24 against 11/24 at 40 bits, Fisher $p=0.09$ and 0.14 [RECORDED]. The positive control reproduces W10 exactly and the null control gives the single-$S_3$ rational at every $\ell=1,\dots,6$ [RECORDED].

**Analysis.** The scratch derivations in `slot_coppersmith.md` stand only as superseded or uncertified.

| Family | Recorded (governs) | Scratch |
|:--|:--|:--|
| Single polynomial, triangular, any monomial set | $1/6$, $1/24$, $1/80$; ceiling $1/(md)$ [RECORDED] | $e$-encoding reach equals the $x$-form, as the orbit quotient of one lattice [DERIVED-UNCERTIFIED] |
| Two $S_3$ sharing one unknown | ratio about 1.082 at $\ell=10$–12; LLL gain not significant [RECORDED] | limit $17/96\approx0.177$, a 1.06× gain [DERIVED-UNCERTIFIED] |
| $S_5$ shared targets | 0.01398 best; 0.01361, 0.01313 two-target [RECORDED] | 0.013607 for one shared point; best gain 1.09×; three-target best absent [superseded] |
| Sublattices | ceiling $1/32$ for top-corner leading monomials [RECORDED] | "unresolved" (superseded for top corners) |
| Curve equations; chain with large intermediates | exactly no gain; no lattice [RECORDED] | same conclusions [DERIVED-UNCERTIFIED] |
| Open | Gröbner-optimal shifts; non-top-corner leading monomials; unravelled linearisation [RECORDED scope] | adds Boneh–Durfee sublattices and a suspicion that Mefenza–Vergnaud's chain bound over-counts (unestablished) [DERIVED-UNCERTIFIED] |

For unravelled linearisation the scratch analysis finds the only linearisation of $S_3$ in $(e_1,e_2)$, namely $u=x_Re_1-e_2$, to be full-size, so it is the symmetric encoding and nothing more [DERIVED-UNCERTIFIED]. Cost is an independent wall on uncertified figures: the $\ell=1$ $S_5$ lattice has dimension 6,561, entries near 1,894 bits at $\delta=1/5$ with a 256-bit $p$, and a modelled LLL cost of $2^{55.6}$ word operations against a budget of about $2^{25.6}$ field multiplications; fitting it would need $\delta\ge0.2396$ [DERIVED-UNCERTIFIED]. No measured LLL timing on an $S_4$ or $S_5$ shape exists [INT].

**Verdict.** Real (no published PDP analysis) and closed for the recorded family and shared-target systems; not an opening for an $m=4$ oracle [RECORDED]. The internal numbers $1/6,1/24,1/80$ have no published counterpart and agree with every external bound that could be checked [FT; DERIVED-UNCERTIFIED for the comparison]. One internal figure is superseded: the $1/9$ of programme note §4.6 (§7).

**Cheapest falsifier.** Run `cuso`'s symbolic asymptotic bound on $S_3(x_1,x_2,t)$ with box $[0,2]^2$, then $S_4$, $S_5$, both encodings; no lattice reduction is needed [DERIVED-UNCERTIFIED estimate: about a day]. Prediction from the recorded closure: at most $1/6$, $1/24$, $1/80$. Outcome A, above $1/6$ on $S_3$: the closure is beaten by Gröbner-optimal shifts, and the next step is to find where the charging argument fails. Outcome B: the strongest published non-triangular strategy closes, and the open list shrinks to non-top-corner leading monomials and sublattices. The slot note's proposed positive control for multi-polynomial machinery has already been run as item 05's `--part lll`, with a non-significant gain [RECORDED].

### 5.3 A GLV-endomorphism decomposition mechanism: unpublished, closed by structure

**External status.** No paper uses an endomorphism to replace or restructure the decomposition step [search result, ten queries]. GGMP keep "the summation polynomials → Weil descent → Gröbner", cut the number of systems by at most $1/n$ and the linear algebra by $n^2$ ([ePrint 2020/1315](https://eprint.iacr.org/2020/1315), §3.2, Thm 3.5) [SNIP]. Tsakou–Ionica rewrite relations with eigenvalue-power coefficients and state the obstruction: for a GLV endomorphism with $x^2+ax+b$, $b\ne\pm1$, "the eigenvalues do not have small order modulo #E" ([ePrint 2021/721](https://eprint.iacr.org/2021/721), §3) [SNIP]. Summation polynomials for any morphism $E\to\mathbb{P}^1$ (FHJRV Def. 1, Prop. 2; FGHR Remark 1) absorb any endomorphism-twisted encoding while the per-variable degree grows with $\deg\phi$ [FT, SNIP]. The trace-zero identity $f_n(X,X^q,\dots,X^{q^{n-1}})=0$ is Gorla–Massierer's, and their decomposition system is the Weil descent of the $n$-th Semaev polynomial ([arXiv:1405.1059](https://arxiv.org/abs/1405.1059), [arXiv:1403.0126](https://arxiv.org/abs/1403.0126)) [SNIP]. Galbraith–Gebregiyorgis's binary Edwards variables are invariant under torsion translations, not endomorphisms [SNIP].

**Internal status.** Transport conservation: decompositions of $\phi(R)$ over a pulled-back base and of $R$ over the base are in bijection up to $\kappa^{m-1}$; an isogeny loop on a prime-order subgroup is "a known-log multiplier" [INT]. Theorem 4.2: the pullback of $S_m$ along a degree-$d$ map contains $S_m$ as a factor and a cofactor of degree $(d-1)2^{m-2}$ per variable, so lifted polynomials are larger [INT]. Theorem 15.1: an isogeny as a map gives $\Omega(\sqrt r)$ [INT]. The fold by any finite group of endomorphisms is the order of the subgroup its eigenvalues generate: "12 on the $j=0$ GLS twist, 4 … on the $j=1728$ twist, 3 … on the $j=0$ subfield curve"; degree-2 and degree-3 CM endomorphisms "keep zero base points in the base at eigenvalue orders of $10^2$–$10^8$"; "Nothing here moves a ratio to a floor" [INT]. An orbit fold helps only if $t>r^{1/4}$, and $B\ge t$ pins the optimum on the $\sqrt r$ line [INT]. The automorphism "is not a symmetry of that system" [INT]. The $j=0$ quotient was measured over $\mathbb{F}_{p^3}$ with the algebraic $S_4$ oracle: "S ÷ 3.0 with the count on its floor" [INT]. Frobenius-stable $\mathbb{F}_2$-subspaces at $n=131$ and 163 have dimensions in $\{0,1,n-1,n\}$, "computed and tested"; whole-orbit bases with $S_3$ root tables are the best measured Koblitz construction and still lose (best cell 1.566 [0.992, 2.347] of rho at $n=83$) [INT].

**Analysis.** On a prime-order subgroup every endomorphism with $\phi(G)\subseteq G$ acts as a known scalar $\lambda$ [SNIP, INT]. Replacing $R$ by $\phi(R)$ is a bijection of PDP instances. Twisted summands $R=\sum[\lambda^{a_i}]P_i$ are bounded-coefficient relations over the same base, with $x$-system $S_{m+1}(h^{a_1}(x_1),\dots,h^{a_m}(x_m),x_R)=0$ of per-variable degree $d^{a_i}2^{m-1}$; across an isogeny they become the pulled-back system of Theorem 4.2. A $\phi$-stable base is a closure condition on the base, not a mechanism. The CM automorphism survives only as the diagonal grading $S_{m+1}(\zeta x_1,\dots,\zeta x_m,\zeta x_R)=S_{m+1}(x)$; the norm to $u_i=x_i^t$ has $u$-degree $t^{m-1}2^{m-2}$ [DERIVED-UNCERTIFIED for general $m$; the $m=2$ degrees are INT]. GLV-lattice coefficients fail on degree: $x\circ\alpha$ has degree $N(\alpha)$, of order $r$ for short GLV vectors, so the small set does not exist [DERIVED-UNCERTIFIED, not run]. The one-unknown Frobenius decomposition is on $G$ a membership test [DERIVED-UNCERTIFIED]. On subfield curves Frobenius acts through the field, not the endomorphism ring: it gives a descent and a size-$q$ base inside a group of order about $q^{n-1}$, nothing more [SNIP, INT].

| Mechanism | Decomosition condition becomes | Status | Tag |
|:--|:--|:--|:--|
| $\phi$-invariant base, eigenvalue-power coefficients | unchanged $S_{m+1}$; columns divided by $t$ | published; measured, "engineering" | SNIP, INT |
| Decompose $\phi(R)$; twisted summands within $E$ or across an isogeny | identical PDP; coefficient relations; pulled-back system | closed by structure | INT |
| Invariant coordinate $u=x^t$ with norm form | $u$-degree $t^{m-1}2^{m-2}$; columns divided by $t$ | measured at the fold over $\mathbb{F}_{p^3}$; prime field unrun end to end | INT, DERIVED-UNCERTIFIED |
| GLV-lattice coefficients; endomorphism-image base | plain PDP over a larger base; membership degree of order $r$ | closed by structure; not literally run | DERIVED-UNCERTIFIED, INT |
| Frobenius-stable subspace base (GGMP §4.1) | $S_{m+1}$ plus linear membership; systems divided by $n$ | dead at $n=131$, 163; $n=83$ same shape (derived) | SNIP, INT, DERIVED-UNCERTIFIED |
| Frobenius-stable weight-bounded base with Hamming-ideal membership | descended $S_3$ plus Hamming ideal | negative at $n\le19$, $m=2$, $w=2$; open at $m\ge3$, $w\ge3$, $n=83$ | INT |
| Frobenius-equivariant solving; Frobenius sectors over $\mathbb{F}_{p^2}$ | same system; solver-level; guarded charts of degree at most 4 | contested, not implemented; open, no F4 evidence | INT |
| Trace-zero variety decomposition; whole-orbit base with $S_3$ root tables | $n$ descended Semaev equations plus membership; a table oracle | published (Semaev-based); measured, negative | SNIP, INT |

**Verdict.** Prime fields: real, nothing published, closed by structure, with the one non-relabelling reformulation measured at the fold [INT, FT]. Extension fields: no published mechanism changes the encoding; the linear route is dead at the target sizes by exact classification; one narrow item stays open [INT]. The owner's four-step argument holds with three refinements: the hypothesis needed is $\phi(G)\subseteq G$, not rationality over $\mathbb{F}_p$; stability of a base is a closure condition as much as an intersection; the automorphism does not symmetrise the fixed-target system [INT, DERIVED-UNCERTIFIED].

**Cheapest falsifiers**, all not attempted [DERIVED-UNCERTIFIED as designs]. F-A, endomorphism-image base: a $j=0$ prime-order curve with $\log_2 p\in\{20,24,28\}$ and a $D=-7$ cofactor-4 curve, base $B\in\{2^8,2^{10},2^{12}\}$, extended base $\bigcup_{N(\alpha)\le C}\alpha(F)$ with $C\in\{1,3,7\}$ (or $\{1,2,4\}$); measure the size ratio, the degree of the vanishing polynomial of the image, and the msolve solving degree and ideal degree at $m=2,3$ against a random set of equal size. A degree below the control by at least one at two sizes escalates to the algebraic-base census; equal degree closes the mechanism by measurement. F-B, GLV coefficients: the same curves, $A=\{a+b\lambda$ with $\lvert a\rvert,\lvert b\rvert\le c\}$, $c\in\{1,2,3\}$; measure decomposition probability against $\lvert A\rvert^mB^m/(m!\,r)$ and the symbolic degree of $x\circ\alpha$ (expected $N(\alpha)$: 1, 3, 7). F-C, the open item's own falsifier: a Koblitz curve over $\mathbb{F}_{2^{31}}$ (2 has order 5 modulo 31, so a dimension-5 stable subspace is a positive control), normal basis, base of points of weight at most 3, $m=3$, descended $S_3$ plus the Hamming ideal in two copies, 20 targets, against a subspace base of equal size and an exhaustive pair table. Refutation only at depth about $n-1$ closes the orbit-union route at a second point; constant-degree refutation reopens $n=131$. Baselines for all three: the plain system with a random-membership control, MITM at equal base size, matched folded rho.

## 6. Other leads

### 6.1 The recorded campaign: all ten October items were executed

`research/ic_next10_20261014/` holds a frozen protocol, README, graph and PDF per item; figures are the campaign's own [RECORDED].

| Item | Component | Result |
|:--|:--|:--|
| 7 | genus-3 index calculus after cubic GHS transfer, whole solve | double large primes: exponent −0.35 (−0.27 at larger sizes); 24/24 and 18/18 solves verified, $q=2^8$–$2^{15}$ |
| 6 | $m=4$ Weil-descent oracle, solving degree | msolve F4 degree 4 against XL refutation degree 5, 6, 7, $\ge7$; $n=131$ cost model +21 or +112 bits to +7.6 bits (conversion factor unmeasured) |
| 1 | $k=4$ index calculus on $E(\mathbb{F}_{p^4})$ | $D_4$-symmetrised 18.2× [16.4, 20.8], later MEASURED-UNMATCHED; double large primes: linear algebra −0.075 in the exponent, whole solve a 2.31× regression, winning only from about $2^{219}$ |
| 3 | PKM tower F4 engine | msolve within 5 GB where the in-house engine needs over 14 GB at $N=20$; the degree plateau at 7 breaks ($D\ge8$) |
| 9 | relation collection, Koblitz $n=61$ | 49 independent free relations at $K=600$, 8.2% of the 599 needed |
| 8 | binary decomposition oracle, $m=2$; factor base | trace-zero pre-filter refutes about 50% of targets at degree 2 (gain not costed); quasi-subfield bases yield 0.214 against 0.204–0.230 (none) |
| 5 | Coppersmith reach | NEGATIVE (§5.2) |
| 2 | decompositions per target | Kummer, subgroup, Dickson, torus, small-$x$ bases: 0.93–1.03× (none) |
| 4 | decomposition predictability | any character of the exponent group: none above the null (0/31 cells); planted bias detected |

[pcc:unverified] Item 10 (a toy Torelli ladder) measured no improvement and found Weil-restriction carriers at $n=7$ [RECORDED]. Campaign caveats: shared 4-vCPU, 15 GB container under load up to about 25, isolation L0; all sizes toy or small; exponent fits on 5–8 sizes; "items 4, 5, 7 and 10 compute results in Python, which AGENTS.md disallows for research results" (item 5's optimiser and LLL runs are Rust); Conductor control plane unreachable [RECORDED].

**What to build on, in the campaign's words** [RECORDED]: double large primes in genus-3 index calculus (item 7), the largest measured exponent gain; F4 instead of XL for Weil descent (item 6): measure the conversion factor, then cells (4,5) and (4,6) on a host with at least 32 GB; wire the equivariant pass into `koblitz_groebner::reduce_system` and measure in ecbench; $D_4$ with double large primes (the stacked arm was not run); integrate the trace-zero pre-filter and free relations (items 8, 9) with a paired ecbench spec.

### 6.2 Residuals inside the three slots

Theta/Kummer: the $\lvert4O\rvert$ system is unbuilt; the $m=5$ quotient in the $u$ class, with per-system cost at $D=2^{16}$ [INT]; an $E[3]$-symmetrised system when 9 divides the order, unpublished [SNIP, INT]; a sparser Möbius frame (support only) [INT]; genus-2 Kummer and theta quotients [INT]; the solution count of the full-2-torsion system, unpublished [FT].

Coppersmith: Gröbner-optimal shifts, non-top-corner leading monomials, unravelled linearisation [RECORDED scope]; the Mefenza–Vergnaud accounting [DERIVED-UNCERTIFIED]; unequal or non-box bounds, finite-$p$ effects [INT]; measured LLL cost on $S_4$ and $S_5$ shapes [INT: "not run"].

GLV: a Frobenius-stable orbit-union base with algebraic membership at $m\ge3$, $w\ge3$, $n=83$ [INT: KN-OPEN-5e3dd0]; an explicit Galois-invariant base description at $n=131$ [INT: KN-OPEN-095df5]; Frobenius-equivariant F4, "not an opportunity, measured" against "the one symmetry lead with measured upside and no measured ceiling" [INT: unresolved]; the End(E)-image base and GLV-coefficient relations, not literally run; the normed $u=x^t$ system on a prime field; nonlinear $\mathbb{Z}[\tau]$ constructions and the $n=83$ inverse-fibre analysis (lanes of 2026-11-09 and 2026-11-29) [INT].

### 6.3 The owner's open items, checked against the recorded campaign

| Open item | Status after this survey | Evidence |
|:--|:--|:--|
| KN-OPEN-003: does curve model or symmetry lower decomposition cost over prime fields | open; $d_{\mathrm{reg}}$ invariant at toy scale, constant folds only | INT |
| LEAD-EXO-curve-model-representation | open_next_step; revisit on a coordinate below the degree-2 law | INT |
| Edwards $y$-only $S_3$ panel; Montgomery, Hessian, basis-invariance proposals; genus-2 theta (H-ECDLP-e26a57) | proposed or specified, unrun in the autoresearcher ledger; the Edwards object measured elsewhere | INT |
| KN-OPEN-c52f07: $m=5$ $u$ cell; per-system cost at $D=2^{16}$; block-Wiedemann finish | open; the degree law itself is published | INT, FT |
| Tensor-train growth law; universal algebraic-factor-base no-go | open | INT |
| Leads report ranks 1–10 ("unexecuted") | all executed on 2026-10-14 | RECORDED |
| Ranks 2 (factor-base census), 3 (tower degree at $N$ = 21–27), 4 (full spectrum), 6 (equivariant F4, $m=4$ cells) | executed at the campaign's sizes: 0.93–1.03×; plateau at 7 breaks at $N=20$ ($N$ = 21–27 not run); none above the null; msolve degree 4, equivariant pass not wired into `reduce_system` | RECORDED items 2, 3, 4, 6 |
| Barrier map: a solver whose working degree on the tower stays bounded; radix-versus-levels discriminator | the plateau at 7 is broken by a stronger engine; boundedness higher up is unmeasured; the discriminator needs an engine extension (`f4_fp_tower.rs` has only `SquareRule`) | RECORDED item 3; INT |
| Tree-gluing round 7: E1Q at $m=5$; RR on the Edwards quotient; $m5$ cells on a 32 GiB host; "a node relation of degree < 4 (not available x-only), or leave the summation-polynomial framework" | open | INT |
| Beyond-Semaev "what would change the answer": bounded last-fall-degree theorem (contradicted at $B=13$); $\sigma\ge1-\omega/(m-1)$ for every constant-degree encoding; membership degree $o(N^{1/m})$; Lean gaps | open except the first | INT |
| November Prime31 lanes: matched F4 for charts; nonenumerative RR9 extraction; common slicing protocol; encoding-growth gate; sign-lift integration | open; no November representation has F4 evidence | INT (producer logs) |
| ml-cryptanalysis $D_3$ pipeline (F5 or Koszul reduction, yield, large primes, $n=4$); edclp proof programmes without falsifier | open | INT |

### 6.4 Externally under-explored items

"Unchecked" means no note cross-checked the item against the ledger.

| Item | What is shown | Open part | Ledger check |
|:--|:--|:--|:--|
| Batched or sieved membership test for the polynomial-free PDP | McGuire–Mueller Alg. 4.1 stops at $O(p)$ [SNIP] | multi-point addition, product-tree matching of abscissae | checked: pair-table oracle exists [INT] |
| 4-list representation (Delaplace–May 2019; 2020) | $p^{1.314}$ for some $\mathbb{F}_{p^2}$ curves [ABS] | lists from evaluating the addition condition | unchecked |
| Tian's isogeny transfer | $\tilde O(q)$ for some prime-order $E(\mathbb{F}_{q^3})$ [ABS] | which curves; other degrees; cheaper Jacobian-side decomposition | unchecked |
| Trace-zero encoding; CM coordinates; isogeny pullbacks; theta structures over an extension | Semaev-based [SNIP]; nothing published [ABS] | encoding cost against $S_m$ on one curve; the $m=5$ constant factor; the summation ideal | checked (§5) |
| Cover-dependent summation ideals (Faugère–Wallet); zero-minor encoding (Mahalanobis) | abstracts only [ABS] | genus 2 or more; translation into solving degree; claimed complexity | unchecked (one note names an internal "initial minors" study) |
| Net recurrences as faster evaluation; characteristic-set solvers; other invariant generating sets; straight-line evaluation inside a solver | nets equivalent to $S_n$ [SNIP]; one title-level report; power sums worse [FT]; evaluation reaches $S_{10}$ [SNIP] | the combination with symmetrisation and descent | unchecked |
| Xedni calculus; partial lifting; dense systems; QUBO and annealing; 2020–2026 title-level items | negative or toy | none with an advantage on prime fields | unchecked |

## 7. Corrections to the owner's own records and citations

| Record | What it says | What the evidence says | Source | Tag |
|:--|:--|:--|:--|:--|
| Beyond-Semaev empirical report, C1 closure | "Level-4 theta requires full 2-torsion and lives over $\mathbb{F}_{p^2}$ at best" | for prime order above 3 the 2-division polynomial is an irreducible cubic and Frobenius has order 3 modulo 2, so $E[4]$ is rational first over $\mathbb{F}_{p^k}$, $k\in\{3,6,12\}$; no native tool covers it | `slot_theta_kummer.md` Q6 | DERIVED-UNCERTIFIED |
| Same text | "Level-2 theta is the Kummer line, rational only when a rational 2-torsion point exists" | the Kummer line is rational for every curve; a level-2 theta structure needs one rational 2-torsion point, and all three to be defined over the base field | Gaudry–Lubicz §6.2 | SNIP, DERIVED-UNCERTIFIED |
| IDEA-20260807-78eafe | "THE EDWARDS y-ONLY SUMMATION POLYNOMIAL WAS NEVER MEASURED"; predicted support at most 14, all of even total degree | ledger-local: the FGHR object was measured over $\mathbb{F}_{p^3}$ and in tree gluing; the implemented $f_3$ has 9 monomials, one of odd total degree, so the pre-registered rule would read "Outcome 2" | `internal_prior_art.md` A2 | INT (parity remark not run) |
| Programme note §4.6 | symmetric $S_3$ form has asymptotic reach $1/9$ | inconsistent with the recorded $e$-encoding optimum 0.136111 at $\ell=3$ (above $1/9$), with the closure in both encodings and with the campaign's positive control; the slot note derives $1/6$; Probe C measured the same threshold for every variant | W10 README; item 05; `slot_coppersmith.md` | RECORDED (closure); DERIVED-UNCERTIFIED ($1/6$); INT (Probe C) |
| KN-OPEN-02200b | 125 monomials for "$S_4(x_1,x_2,x_3,x_R)$" against 439 elsewhere | different objects: 125 is the sectioned 3-unknown $S_4$; 439 the unsectioned 4-variable $S_4$ | §4.1 | RECORDED; SCRATCH-UNCERTIFIED |
| Beyond-Semaev empirical report | "6491 monomials and total degree 32" for $S_5$ | the recorded tool finds the sectioned $S_5$ dense on $[0,8]^4$: 6,561 | W10 support | RECORDED |
| October leads report; `internal_prior_art.md` item 12; `slot_coppersmith.md` §2 | ten experiments "unexecuted"; multi-polynomial LP open | all ten ran on 2026-10-14 | `research/ic_next10_20261014/README.md` | RECORDED |
| Citation: ePrint 2017/1262 | Kosters–Yeo | McGuire–Mueller, "A new index calculus algorithm for the ECDLP and summation polynomial evaluation" (posted 31 Dec 2017 under another title) | [ePrint 2017/1262](https://eprint.iacr.org/2017/1262) | ABS, SNIP |
| Citation: trace-zero identity | GGMP's; Gorla–Massierer is $S_m$-free | the identity is Gorla–Massierer's (Prop. 4; eq. (2)); GGMP change the factor base; the Gorla–Massierer system is Semaev-based | [arXiv:1405.1059](https://arxiv.org/abs/1405.1059), [arXiv:1403.0126](https://arxiv.org/abs/1403.0126) | SNIP; FT (Massierer thesis) |
| Citation: Joux–Vitse | "ePrint 2009/310" | that ID is an RFID distance-bounding paper (Kim–Avoine); the Joux–Vitse papers are J. Cryptology 26 (2013) 119–143 (ePrint 2010/157) and EUROCRYPT 2012, LNCS 7237, 9–26 (ePrint 2011/020); no "ElGamal schemes over $\mathbb{F}_{p^4}$" paper found | `external_alternatives.md` | ABS |
| Citation: 4-torsion symmetrisation; torsion requirements; ecGFp5 | FHJRV's; "Montgomery/Legendre" for cofactor 2; FHJRV's setting is ecGFp5 (Pornin, ePrint 2022/274) | FHJRV treats 2-torsion only, the 4-torsion analysis is FGHR §4.2 and §5; Legendre needs full rational 2-torsion, Montgomery one point; FHJRV (2014) predates ecGFp5 and says only "degree 5 extension fields" | FGHR §4.2; FHJRV Lemma 6, Prop. 8, abstract | FT, ABS, SNIP |
| Brief | "$S_m$ does not depend on the curve parameter" in characteristic 2 | for ordinary binary curves $S_3=e_2^2+e_3+a_6$ is independent of $a_2$; on Koblitz curves it is curve-free; no such sentence in the Galbraith–Gebregiyorgis excerpts | GGMP Thm 2.1; Galbraith–Gaudry §8 | FT |
| Later papers; largest computed polynomial | total degree $(n-1)2^{n-2}$; FGHR computed up to $m=6$, or the 8th | Semaev's 2004 Theorem 1 states only the per-variable degree and his Oberwolfach report gives $(n-1)2^{n-2}\le d_n\le n\,2^{n-2}$; FGHR, Kosters–Yeo and FHJRV disagree on the largest computed (sixth plain, eighth symmetrised) | [S1, S2, S3, S4, S7, S10, S18] | FT, SCRATCH-UNCERTIFIED |
| FGHR timings at $m=4$; "Semaev polynomials" counts; two finite-$\ell$ columns under the W10 name | 4/531/535 s or 5/423/428 s at 16 bits; 5, 36, 940 or 5, 43, 1100; 1/18, 1/10, 0.1190 or 9/100, 13/112, 29/225 | three unreconciled disagreements, each pair from a different table, object or lattice choice | §4.1; `slot_coppersmith.md`; item 05 | FT, SNIP, SCRATCH, RECORDED |
| Design report table; IDEA-20260815-b751cf; KN-OPEN-004 | "C1 not run"; "No record measures the solving degree … across models" (August); status "open" | the empirical report closes C1 structurally; EV-REP-001 and 002 measured it in July; the ledger proved mixed volume equals box Bézout | Beyond-Semaev; `internal_prior_art.md` A4, B1 | INT (stale) |
| Programme note §2.4; requirements note §6.4 | gate "$T_{\mathrm{dec}}\ll p^{1/4}$" at $m=4$ | corrected gate: beat $p^{1/2}$ iff $\delta<1/4$ and $e<(m-1)-1/(2\delta)$; at $m=4$, $B=p^{1/5}$: $T<p^{1/10}$; "0.5 too generous at every arity" | `edclp-experiments-20261105/FINAL-VERDICTS.md` | INT |
| IDEA-20260905-d0fee4; IDEA-20260807-d329e2; KN-OPEN-9b4a2b | Kummer line optimal among all coordinates; "NO RECORD … CONSTRUCTS A SUMMATION POLYNOMIAL IN AN AUTOMORPHISM-QUOTIENT COORDINATE"; quotient ideal degree at $m=5$ open | step (C2) fails for coordinates factoring through an isogeny (corrected 2026-11-02); the automorphism quotient was built and measured in crypto in September; the degree law is FGHR's and an unmerged audit measured $2^{16}$ at $m=5$, 1.72–1.97× whole-solve | CORR-20261102-7e3a91; `slot_glv_decomposition.md` §2; FGHR Thm 4.1 | INT; FT; INT second-hand |
| Elliptic-net lead; tensor-train review; `external_representations.md` items 1 and 6 | lead `open_next_step` against Beyond-Semaev "closed"; scoped negative against a review calling the bond ranks very low; theta coordinates "a genuine gap"; Frobenius-symmetrised decomposition "unexplored" | externally closed as an alternative by the equivalence theorem (nonlinear locator open); both tensor-train statements recorded; level 2 is a non-gap; the single-orbit decomposition reduces to a membership test | [S11]; `internal_prior_art.md` E4, E5; the two slot notes | SNIP, INT, FT, DERIVED-UNCERTIFIED |
| Citation guesses | "Semaev 2018"; Lemaire's abelian-variety paper; ePrint 2023/032 as Meers–Nowakowski; lattice content in PKM; "Kummer tower" as a PKM name | not found; not located; it is the Surin–Cohney tutorial; the snippet belongs to another abstract; the PKM slides say "a coset of a subgroup of smooth order" | the two external notes; `slot_coppersmith.md` | ABS, SNIP, FT |

## 8. Evidence quality, and the case record for a new rule

### 8.1 What was read, and what was not

Read in full or in cited sections [FT]: Kosters–Yeo; FGHR; FHJRV (a local retrieved copy of the HAL text; the two external notes had abstract and snippets only); Semaev 2004 and 2015, Joux–Vitse 2010/157, GGMP, Massierer's thesis (KB chunks); Galbraith's textbook §15.8.1 and §19.2; PKM 2016; Mefenza–Vergnaud; the structured-generic-group, Vitse, Galbraith 2015 and PKC 2016 slides. Substantial excerpts [SNIP]: Gaudry–Lubicz; Gorla–Massierer (complexity section not read); Tsakou–Ionica; Galbraith–Gaudry; Galbraith–Gebregiyorgis; Cheng–Kodera–Miyaji's 2020 chapter. Abstracts only [ABS]: Barbulescu–Robert–Sarkis; Lubicz–Robert; Cheng–Kodera–Miyaji 2019 (paywalled); Tian; Delaplace–May; Nagao 2015; Joux–Vitse 2011; Faugère–Wallet; Mahalanobis; Di Tullio–Pal; Ryan (README); Ding 2026/423; Corrigan-Gibbs–Kogan; Corrigan-Gibbs–Henzinger–Wu; Surin–Cohney. Snippets only: McGuire–Mueller (the evaluation mechanism in §3 was not read); Saito et al.; Stange; Gaudry 2009; Karabina; Amadori–Pintore–Sala; Yokoyama et al.; Huang and coauthors; Petit–Quisquater. A KB summary, not the paper: Diem 2013. No primary PDF was read end-to-end by the author of `external_alternatives.md`.

Not retrieved: the ePrint PDFs 2026/1027, 2024/1577, 2026/384, 2015/310 and 2004/031 (HTTP 403); the Cheng–Kodera–Miyaji IEICE paper; the Galbraith–Gebregiyorgis "number of terms" table; Lemaire's paper; the Trimoska–Ionica–Dequen WDSat line; Pornin's ecGFp5 note; Shoup 1997 (garbled). Internal records not readable: the prime-field barrier map (KB chunks only); the WDSat Riemann–Roch round; tree-gluing `round7/`; the ecGFp5 representation audit (unmerged branch); the autoresearcher summary `semaev-alternatives-20261105/SUMMARY.md`; the ROADMAP and lead-atlas tooling; `trace_linearized_fibers_20261124`; the treatise's "trace pull-back" entry; the W10 engine source and `run.json` (README only); the `summation_split/` package and every `research/...` path named in the November logs. Daily session logs were grepped, never read (the 2026-11-17 log alone has 6,960,697 lines). The KB's `crypto` origin is pinned at `d390e84ab29` (2026-11-05), 12,752 commits behind `main` on 2026-11-30; November items are producer logs marked `[pcc:unverified]`.

### 8.2 Scratch checks and their known defects

No scratch number in this report is certified.

| Scratch item | What it computed | Defect |
|:--|:--|:--|
| sympy, $\mathbb{Q}(a,b)$ and $\mathbb{F}_{2^{31}-1}$ (`external_representations.md`) | 13, 439; $g_n$ counts 5, 43, 1100; per-$e$ degrees | one generic curve; 13, 439 and the sectioned counts duplicate recorded values; 43 and 1100 have no recorded counterpart |
| mpmath and Sage (`slot_theta_kummer.md`) | theta identities; $S_3$ 13 monomials; sectioned $S_4$ over $\mathbb{F}_{1009}$, 125 | the Legendre $S_3$ in $e$-functions, the char-2 Koblitz $x$-only law ($x(2P)=x^2+x^{-2}$, $x(P+T)=1/x$) and two further checks; the first run hung for about 90 minutes in an infinite loop (a sampler bug), was killed, fixed and rerun in 4.4 s: the Legendre $S_3$ in $e$-functions has 5 terms and equals the general $b$-invariant form; the Koblitz laws hold 40/40 and 380/380 over $\mathbb{F}_{2^{13}}$ for $a\in\{0,1\}$ (`scratch/sage_check.log`) |
| `reach_checks.js` v1 (`slot_coppersmith.md`) | finite-$\ell$ reach | two errors, corrected in v2: a per-monomial "best vertex" choice counting one shift twice, and a spurious upper constraint on the shared variable |
| `reach_checks_v2.js` section D | $S_5$ star families | the void star formula: it used $k\,m_3$ where shared-variable constraints cap multiplicity at $m_3$; its rising values and overflow rows at $k=64$, 128 are void; corrected in `star_fix.js` |
| two-target values | 0.013607 for two $S_5$ targets sharing one point; families at most 0.0136 | attach to other shared-summand counts than the recorded 0.01361 ($s=3$), 0.01313 ($s=1$); the recorded three-target best 0.01398 is absent; superseded |

Agents who derived rather than computed tagged their work "my derivation, not run"; those figures are DERIVED-UNCERTIFIED throughout.

### 8.3 Outage and disk

The Conductor conflict check returned HTTP 500 throughout the survey (the GLV note: "control plane timed out"; the campaign README: control plane unreachable on 2026-10-14) and again for this report's path at write time. No check was cleared. No native tool was re-run: both local volumes are about 99% full (16 GiB and 33 GiB free) and a cold release build of the crate is about 8 GB.

### 8.4 Native commands that would certify each remaining uncertified number

| Uncertified number (tag) | Certifying route |
|:--|:--|
| 13, 439 (unsectioned $S_3$, $S_4$; SCRATCH, INT) | `semaev_higher_demo` (6 unit tests) |
| 125, 6,561 (SCRATCH; already RECORDED) | `lit2026_w10_coppersmith_bound`, part `support` |
| 5, 43, 1100 and per-$e$ degrees of unsectioned $g_n$ (SCRATCH) | `symmetrized_semaev.rs` (`decompose_symmetric`); no recorded counterpart for 43, 1100 |
| $e$-encoding asymptote $1/6$ (DERIVED; $1/9$ superseded) | `lit2026_w10_coppersmith_bound`, part `closure` |
| path-chain reach, curve equations, unequal bounds (DERIVED) | `ic_next10_05_multipoly_lattice`, part `lp` (shared targets recorded in `reports/run-20261014T1905Z/`); the other families need an extension |
| LLL cost for $S_4$, $S_5$ lattices (DERIVED) | `ic_next10_05_multipoly_lattice`, part `lll`; the doc header covers the $S_3$ pair only |
| theta identities, Legendre $S_3$, char-2 $x$-only law (SCRATCH; rerun complete) | `lit2026_w8_summation_models`; `semaev_leading_form.rs`, `semaev_symbolic_cost.rs` (16 unit tests); `identity_certificate.rs` (9 unit tests) |
| field of definition of $E[4]$; degree of $x\circ\alpha$; norm degree (DERIVED) | no listed tool; a proof or a certificate via `examples/identity_certificate_*.rs` |
| $n=83$ stable-subspace dimensions (DERIVED) | the script behind the tested $n=131$, 163 table; not in the list of native tools |
| full-2-torsion solution count (DERIVED) | `gb_cas_export`, then msolve or Magma for the ideal degree at $m=3$ |
| Mefenza–Vergnaud chain accounting (DERIVED suspicion) | `coppersmith_s3_theta2_falsifier.rs` covers single $S_3$; a two-$S_3$ chain needs an extension |
| Koblitz symmetrised degrees (INT) | `koblitz_symmetrised.rs`, `koblitz_symmetrised_gate` (17 unit tests) |
| November producer-log numbers (INT) | each names its protocol under `research/prime31_ic_20261115/rr9/` and similar paths; none in the sparse checkout |

Verbatim doc-header commands, all NATIVE-DOC, none executed in this survey:

```
cargo run --release --example semaev_higher_demo
cargo run --release --example lit2026_w10_coppersmith_bound -- \
    [--part known|support|families|closure|lattice|all] [--json out.json] [--max-ell N]
cargo run --release --example ic_next10_05_multipoly_lattice -- --part lp --json lp.json
cargo run --release --example ic_next10_05_multipoly_lattice -- --part lll --bits 40 --ell 1 --json lll.json
cargo run --release --example lit2026_w8_summation_models -- \
    {eg|wu|frob|lucas} --rounds 5 --out X.json
cargo run --release --example koblitz_symmetrised_gate -- …
cargo run --release --example degree_reduction_symmetrise [seed]
cargo run --release --example gb_cas_export -- fp <outdir> [repeats]
```

Also on record: `examples/coppersmith_s3_theta2_falsifier.rs` (`research/coppersmith_s3_theta2_20261023/`), `src/cryptanalysis/identity_certificate.rs` with `docs/identity-certificates/README.md`, `scripts/curve_id.py`, `src/cryptanalysis/curve_id.rs`, `scripts/check_curve_names.py` (`tests/curve-id.rs` pins Rust to Python vectors).

### 8.5 Case record: reuse verified tooling before scratch arithmetic

Three agents wrote fresh scratch code for quantities the repository had already recorded with tested Rust. The representations agent computed 13, 439 and the $e$-encoding counts in sympy; `semaev_higher_demo` covers the $x$-counts and the W10 support tool the sectioned counts. The theta agent recomputed 125 for the sectioned $S_4$, already recorded as 125 of 125, and its Sage run hung in an infinite loop for about 90 minutes (a sampler bug) before a fixed rerun of 4.4 s gave the Legendre $S_3$ in $e$-functions (5 terms) and the binary Koblitz $x$-only laws. The Coppersmith agent wrote node finite-sum scripts, one version with two errors, a corrected version, and a fix for the void star formula, for two-target and star reach values that `ic_next10_05_multipoly_lattice --part lp` had recorded on 2026-10-14 with a positive control reproducing W10 and a null control. The scratch table reached different statements from the recorded study on three points: sublattices "unresolved" against a $1/32$ ceiling for top-corner leading monomials; a best $S_5$ gain of 1.09× against the recorded 1.12×; and a two-target attachment that the recorded values do not confirm.

An executed ten-item campaign was reported as unexecuted because an October index was trusted. The internal-ledger note repeated the October leads report's "unexecuted" labels and the Coppersmith note treated the multi-polynomial LP as open on the same basis; the knowledge base did not correct them: its `crypto` origin is pinned at commit `d390e84ab29` (2026-11-05), 12,752 commits behind `main` on 2026-11-30 although `last_refresh` reads 2026-11-25, and the campaign README is inside that snapshot, but natural queries for it and for the W10 README did not return either among their top eight results, with every hit scoring 1. A `git show origin/main:` read on 2026-11-30 (commit `0758d84bcb3`) found all ten items executed with frozen protocols.

The Conductor conflict check returned HTTP 500 throughout (§8.3), so no agent could confirm or clear a path before writing.

What it changed in this report: the Coppersmith slot's numbers and open-item list follow the recorded study, and the scratch derivations appear only as superseded or uncertified; every monomial count is stated per object with the recorded value governing; the "unexecuted" list is replaced by the campaign table and its "what to build on" list; every uncertified number is paired with the native command that would certify it (§8.4); and nothing was promoted, because no native tool could be re-run.

### 8.6 Is the code legitimate and error free?

For the repository's Rust tools: not audited and not re-run in this survey, so no one here can certify it. What can be said is indirect. The recorded outputs come from checked-in examples with unit tests (6 in `semaev_higher`, 17 in `koblitz_symmetrised`, 16 in `semaev_leading_form`, 9 in `identity_certificate`, plus curve-name vectors pinned between Rust and Python). The W10 support computation checks its interpolant against the direct resultant at 8 of 8 off-grid points, finds it vanishing on 8 of 8 genuine relations and 4 of 4 planted decompositions, and ends its symmetric reduction with zero remainder. Item 05 reproduces W10's rationals and box limits to $10^{-12}$ from a different tool, and its null control returns the single-$S_3$ rational at every level tested [RECORDED]. Those controls support the LP and support numbers. They do not cover the campaign's wider figures, which the campaign itself qualifies (§6.1), and the LLL part of item 05 is not statistically significant (Fisher $p=0.09$ and 0.14) [RECORDED].

For the scratch code: not trusted (§8.2). For the November producer logs: Python and SymPy mirrors, self-marked unverified, with an independent replay only where a log records one (70/70 and 1,024/1,024) [INT].

The trust order used here is RECORDED, then FT for what a source states, then INT, then DERIVED and SCRATCH, then ABS and SNIP, then REC. A RECORDED number is trusted as what the tool printed on that run, with the campaign's caveats attached; it is not a claim that the tool is error free.

## 9. Requirement status

| Requested item | Status | Evidence or exact gap |
|:--|:--|:--|
| Catalogue of external representations | verified complete at the reading levels marked | §4.2; gaps: FHJRV Table 2 objects, the Galbraith–Gebregiyorgis term table, McGuire–Mueller §3, Cheng–Kodera–Miyaji's full text |
| Catalogue of external alternatives | partial | §4.3; no primary PDF read end-to-end by that agent; the Gorla–Massierer row corrected by a later note |
| Internal ledger inventory | partial | §4.4, §6.3; KB `crypto` origin at `d390e84ab29` (2026-11-05), 12,752 commits behind `main`, and its queries did not surface the campaign; daily logs grepped only; files in §8.1 not readable |
| Recorded native results | verified complete as a transcription | `recorded_native_results.md` from `git show origin/main:` at `0758d84bcb3`; tools not re-run |
| Slot 1 analysis | verified complete | §5.1: FT (FHJRV, FGHR), SNIP (Gaudry–Lubicz), INT measurements |
| Slot 1 falsifier, the $\lvert4O\rvert$ system | not attempted | no native tool builds it; protocol in §5.1 |
| Slot 2 analysis | recorded verdict governs; scratch superseded | §5.2: RECORDED (W10, item 05) |
| Slot 2 falsifier with `cuso`; LP extension to further families | not attempted; partial | needs Sage and `cuso`; shared targets recorded, path chains and curve equations only in scratch |
| Slot 3 analysis | verified complete at theorem level | §5.3: INT theorems and measurements; SNIP, FT external |
| Slot 3 falsifiers F-A, F-B, F-C | not attempted | protocols in §5.3 |
| "What other leads remain"; "how far can the numbers be trusted" | compiled; done | §6; §8 |
| Corrections to records and citations; case record for the new rule | compiled; included | §7; §8.5 |
| Native re-run to certify uncertified numbers | blocked | volumes about 99% full; cold build about 8 GB |
| Conductor conflict check | blocked | HTTP 500 at write time; not cleared |

## 10. Sources

External, at the level the notes read them.

| Key | Source | Locator | Level |
|:--|:--|:--|:--|
| S1 | Semaev, ePrint 2004/031; ePrint 2015/310 | https://eprint.iacr.org/2004/031 | FT (chunks; mirror); FT (chunks), ABS |
| S2 | Kosters, Yeo, *Notes on summation polynomials* | https://arxiv.org/html/1503.08001v3 | FT |
| S3 | Faugère, Gaudry, Huot, Renault, J. Cryptology 27 (2014) 595–635 | https://link.springer.com/article/10.1007/s00145-013-9158-5 | FT |
| S4 | Faugère, Huot, Joux, Renault, Vitse, EUROCRYPT 2014, LNCS 8441, 40–57 | https://link.springer.com/chapter/10.1007/978-3-642-55220-5_3 | FT (local copy); ABS |
| S5 | Galbraith, Gebregiyorgis, INDOCRYPT 2014; ePrint 2014/806 | https://eprint.iacr.org/2014/806 | ABS, SNIP |
| S6 | Galbraith, Granger, Merz, Petit, SAC 2020; ePrint 2020/1315 | https://eprint.iacr.org/2020/1315 | FT (chunks), SNIP |
| S7 | Massierer, PhD thesis, Basel 2014 | KB `research-pdfs/files/phdthesis.pdf` | FT (chunks) |
| S9 | Gorla, Massierer, Adv. Math. Commun. 9 (2015); DCC 2014 | https://arxiv.org/abs/1405.1059 | SNIP |
| S10 | McGuire, Mueller, ePrint 2017/1262 | https://eprint.iacr.org/2017/1262 | ABS, SNIP |
| S11 | Saito, Kobayashi, Yamamoto, Yokoyama, J. Math-for-Industry 3 (2011A-9) 89–92 | https://catalog.lib.kyushu-u.ac.jp/opac_download_md/19584/JMI2011A-9.pdf | SNIP |
| S12 | Gaudry, J. Symbolic Comput. 44 (2009) 1690–1702 | HAL inria-00337631 | SNIP |
| S13 | Joux, Vitse, J. Cryptology 26 (2013) 119–143 (ePrint 2010/157); EUROCRYPT 2012 (ePrint 2011/020) | https://eprint.iacr.org/2011/020 | FT (chunks), ABS |
| S15 | Petit, Kosters, Messeng, PKC 2016, LNCS 9615, 3–18 | https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf | FT |
| S16 | Galbraith, Gaudry, Des. Codes Cryptogr. 78 (2016) 51–72 | https://eprint.iacr.org/2015/1022 | SNIP |
| S17 | Galbraith, *Mathematics of Public Key Cryptography*, v2.0, §15.8.1, §19.2 | https://www.math.auckland.ac.nz/~sgal018/crypto-book/main.pdf | FT |
| S18 | Yokoyama, Yasuda, Takahashi, Kogure, J. Math. Cryptol. 14 (2020) | doi 10.1515/jmc-2019-0029 | SNIP |
| S19 | Cheng, Kodera, Miyaji, IEICE Trans. Fundam. E102.A(9) (2019); Hessian chapter, Springer 2020 | doi 10.1007/978-981-15-3654-0_2 | ABS; SNIP |
| S20 | Barbulescu, Robert, Sarkis, ePrint 2025/543; Gaudry–Lubicz, FFA 15 (2009); Lubicz–Robert, ePrint 2014/493 | https://eprint.iacr.org/2025/543 | ABS; SNIP |
| S23 | Diem, Algebra & Number Theory 7 (2013) | KB summary | not full text |
| S25 | Bernstein, De Feo, Leroux, Smith | KB `research-pdfs/files/obs-v4-n1-p04-s.pdf` | FT (chunk) |
| S26 | Mefenza, Vergnaud, Theor. Comput. Sci. 830–831 (2020) 20–42 | https://hal.science/hal-02568170/document | FT; SNIP |
| S27 | Ryan, EUROCRYPT 2025; ePrint 2024/1577; tool `cuso`; Ding et al., ePrint 2026/1027 | https://github.com/keeganryan/cuso | SNIP; ABS |
| S29 | Corrigan-Gibbs, Henzinger, Wu, EUROCRYPT 2026; ePrint 2026/384; Corrigan-Gibbs, Kogan, ePrint 2017/1113; Shoup 1997 | https://eprint.iacr.org/2026/384 | ABS; slides FT; REC |
| S31 | Tian, J. Cryptology 36 (2023) | https://arxiv.org/abs/2012.07173 | ABS |
| S32 | Delaplace, May, ePrint 2019/800; Delaplace, Fouque, Kirchner, May, HAL hal-02427655 | https://eprint.iacr.org/2019/800 | ABS; title, SNIP |
| S33 | Faugère–Wallet, DCC 86 (2018) 2279–2314; Nagao, ePrint 2015/984 | https://link.springer.com/article/10.1007/s10623-017-0449-y | ABS |
| S35 | Mahalanobis, arXiv:2607.09814; arXiv:2005.05039; Experimental Mathematics 2025 | https://arxiv.org/abs/2607.09814 | ABS; title |
| S37 | Tsakou, Ionica, ePrint 2021/721 | https://eprint.iacr.org/2021/721 | ABS, SNIP |
| S38 | Galbraith, *Algorithms for the ECDLP*, slides 2015; Vitse slides (DLP14, Fuku13); PKC 2016 slides; Park et al., doi 10.1007/3-540-36492-7_3; Smith, doi 10.1090/conm/637/12753; Green et al. bibliography (discovery index only) | https://www.math.auckland.ac.nz/~sgal018/ecc2015.pdf | FT (slides); SNIP |

Internal [INT]. `isogeny-labs/crypto` at `0758d84bcb3`: `research/ic_next10_20261014/README.md` and `05-multipoly-lattice/README.md` (run `reports/run-20261014T1905Z/`), `research/lit2026_w10_s5_coppersmith_20261011/README.md` (run `reports/run-20261011T2118Z/`) [RECORDED]; `docs/session-logs/` dated 2026-11-04, 11-17, 11-19, 11-23, 11-29 (daily logs grepped only); `research/notes/index-calculus/RESEARCH_{GLV_INVARIANT_FACTOR_BASES,GLV_INDEX_CALCULUS,KOBLITZ_INDEX_CALCULUS,RESIDUAL_WALKS,EXOTIC_COORDINATES,SEMAEV_ROOTFIND_VS_GROEBNER}.md`; `research/notes/ecdlp-general/RESEARCH_{PRIME_FIELD_LEADS_20261031,LATTICE_ECDLP_ROUTES,PKM_TOWER_ORACLE}.md`; `docs/ic/RESEARCH_TRANSFER_AWARE_IC_20261010.md`. `crypto-autoresearcher`: `ledger/proposals/IDEA-20260807-*.yaml`, `IDEA-20260815-b751cf.yaml`, `IDEA-20260905-d0fee4.yaml`, `IDEA-20260913-11d3cb.yaml`, `IDEA-20260922-99294c.yaml`, `experiments/EXP-BKKMV-001`, `EXP-MODEL-{4159eb,f9e9e0}`, `knowledge/open-problems/KN-OPEN-{003,004,007,020,5e3dd0,095df5,c52f07}.md`, and the `LEAD-EXO`, `LEAD-ICP`, `LEAD-STR`, `EV-REP` and `KN-FIND` records named in §6 and §7. Local: `RESEARCH_ISOGENY_FIBERS_ECDLP.md` (repository root), `RESEARCH_ISOGENY_LOOP_GLV.md`, `AGENTS.md` §8; `ml-cryptanalysis` `experiments/ic-fp3-sym-20261114/README.md`; the three prior reports named in the banner. Survey notes: the seven files in `notes/`, of which `recorded_native_results.md` is the authority for recorded values.
