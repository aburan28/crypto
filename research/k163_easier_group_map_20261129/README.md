# K-163: is there a map from ⟨G⟩ to an easier group?

Owner goal, pinned 2026-11-29 (`docs/ACTIVE.md`, PR #5614). Target: the
public standard curve sect163k1, `E: y² + xy = x³ + x² + 1` over
`F_q`, `q = 2^163`, with `#E(F_q) = 2n` and `n` prime (≈ 2^162). We want a
computable homomorphism `ψ: ⟨G⟩ → H` such that
`cost(ψ) + DLP_H(order-n image) < matched rho on ⟨G⟩`. The matched rho uses
the negation and Frobenius orbits: about `√(πn/4) / √163` group operations.

Status: **no such map is known. Every catalogued class is killed by an exact
test (§2).** The statements below are producer assertions
[pcc:unverified], except where a replayable script is named.

## 1. Exact facts (replayable)

`embedding_degree_check.py` is pure Python, does not use sympy, and exits 0
only if every check holds. Run it with `python3 -I`.

| fact | value |
|---|---|
| `n` prime | Lucas/Pocklington witness `a = 3` over the full factorisation of `n−1` |
| `n − 1` | `2 · 3 · 7 · 89 · 163 · 1141450141721 · 8405730267419952240402658413113` |
| embedding degree `k = ord_n(2^163)` | `(n−1)/326`, `log₂ k = 153.65` |
| `163 \| n−1` | yes, as forced: `τ^163 = 1` on `⟨G⟩`, so `λ^163 ≡ 1 (mod n)` |
| `τ` on `⟨G⟩` | `[λ]`, where `λ` is a root of `x² − x + 2 (mod n)` (checked) |

A separate check gives `ℓ = 45641`: it is prime, its τ-eigenvalues
`19683` and `25959` both have order 6520, `ℓ ∤ n` (`n mod ℓ = 28386`), and
`ℓ ∤ #E(F_{2^163})`, `ℓ ∤ #E(F_{2^3260})`, `ℓ² | #E(F_{2^6520})`.

## 2. Classification of maps out of a prime-order subgroup of E(F_{2^163})

| class | target H | applicability test for ⟨G⟩ | K-163 | status |
|---|---|---|---|---|
| Weil/Tate pairing (MOV, Frey–Rück) | `μ_n ⊂ F_{q^k}^*` | `k` small | `k ≈ 2^153.65` | **killed**: exact certificate (§1) |
| Any embedding into `F_{2^m}^*` (quasi-polynomial DLP) | `F_{2^m}^*` | `n \| 2^m − 1`, i.e. `ord_n(2) \| m` | `ord_n(2) = (n−1)/2 ≈ 2^161` | **killed**: no field of feasible size contains `μ_n` |
| Additive transfer (Semaev–Smart–Satoh–Araki) | `(F_q, +)` | `n = char = 2` | `n` is an odd prime | **killed** |
| Isogeny `E → E'`, any degree, including the ℓ = 45641 τ-complement pair | `E'(F_q)[n]` | needs `E'` in a weak class | `#E'`, `k` and the field are isogeny invariant; no subfield exists between `F_2` and `F_{2^163}` because 163 is prime | **killed** (the audit records ≥ 0 bits) |
| Weil restriction / GHS to a curve over a subfield | `Jac(C)` over `F_{2^d}`, `d \| 163` | proper `d > 1` | only `d = 1`. For `b ∈ F_2` the magic number is 1, so GHS returns E itself | **killed** (audit: `ghs:l=1` refuted, `ghs:proper_subfield` not applicable) |
| Trace-zero variety `T = ker(Tr: Res E → E)` over `F_2` | `T(F_2)`, dimension 162 | `⟨G⟩ ⊂ T(F_2)` holds, since `n ∤ #E(F_2) = 4` | this is the subfield index calculus of GGMP (SAC 2020, ePrint 2020/1315), already implemented here | **killed at deployed sizes**: it gains ≈ n in relations and ≈ n² in linear algebra but is still worse than rho (`research/notes/ecc2k130/RESEARCH_KOBLITZ_INDEX_CALCULUS.md`) |
| Higher-genus covers (`C → E`, Diem plane-quartic, binary g3 deg3) | `Jac(C)` | cheaper index calculus after the transfer | best carried route +5.1 bits over rho | **killed in scope** (audit 2026-10-11) |
| Canonical lift / Xedni lifting to characteristic 0 | `Ẽ(Q_2^{ur})` or `Ẽ(Q)` | needs a height-bounded lift of the relation | Jacobson–Koblitz–Silverman–Stein–Teske (2000): fails | **killed** (literature) |
| Endomorphisms `Z[τ] = O_{Q(√−7)}` | `⟨G⟩` itself | each acts as a scalar `[λ^i]` | gives the √163 orbit speed-up | **already priced** in matched rho |

**Structural observation.** Any homomorphism out of `⟨G⟩` is either zero or
injective, because `⟨G⟩` is cyclic of prime order. So any useful map
carries the whole n-structure. The only τ-data that touches `⟨G⟩` is
`λ mod n`. Torsion at any `ℓ ≠ n` (45641 included) lives in a different
factor of `E(F̄_2)` and can never be part of such a map.

## 3. What would count as new

A new map class would have to be something outside the table: a
homomorphism, computable in time below `2^{77}` operations, from `⟨G⟩` into
a group with sub-√n DLP. No candidate is known in the literature or in the
lab's records checked below. Reaching one would be a result about all prime-order
binary Koblitz curves, not about K-163 alone. The remaining non-map route,
index calculus with summation polynomials over `F_{2^163}`, is covered by
the GGMP thread and by the binary first-fall-degree record. It is not a
transfer.

## Sources checked

### 2026-11-30 follow-up: knowledge base and lead atlas (both blocked)

Three parallel checks were run after PR #5615 merged.

- **Results index**: done. Record `RES-k163-easier-group-map-20261129`
  in `isogeny-labs/workspace` `docs/results/index.json` (workspace PR #241,
  merged 2026-11-30; `kind: negative`, `standing: measured-unverified`).
- **research-kb**: still blocked. `isogeny-labs/crypto-autoresearcher`
  (cloned read-only at commit `4323c6398`) is an encrypted vault: every
  tracked file except `VAULT.md` starts with the ciphertext marker `VLT1`
  (AES-256-SIV, per `VAULT.md`), including `research-kb/README.md`,
  `Makefile`, `pyproject.toml` and `src/crypto_kb/*.py`. The CLI is not on
  PyPI (`pip download research-kb`: no matching distribution), no
  `catalog.sqlite` or `sources.toml` exists on disk, and `KEY` is not set in
  this environment. Catalog coverage checked: 0 sources, 0 passages. No
  query was run; no hit confirms or contradicts the table in §2.
- **Lead atlas** (`knowledge/leads/ecdlp/`, 196 `.yaml` leads): same vault,
  same block. `tools/lead_atlas.py --brief` fails (`SyntaxError: Non-UTF-8`
  on the ciphertext). Only file names are readable. By name alone, the
  leads map onto the classes in §2 (MOV / small embedding degree, pairing
  target-field recost, prime-field isogeny-to-weak, Teske secret-isogeny
  trapdoor, GHS binary composite, Weil-restriction Jacobian class,
  Frobenius-orbit factor base, cover catalogue, anomalous p-adic lift, CM
  canonical-lift heights, function-field Xedni lift). Six names do not
  obviously fit any row of §2 and must be read once the vault is unlocked:
  `transfer/LEAD-TRF-kernel-of-reduction-lemma`,
  `transfer/LEAD-TRF-second-torsion-direction`,
  `transfer/LEAD-TRF-signature-calculus-euler-system`,
  `transfer/LEAD-TRF-curve-parameter-transfer-audits`,
  `ic-binary/LEAD-ICB-cofactor-torsion-quotients`,
  `ic-binary/LEAD-ICB-cofactor-projected-ladder-base`.
  This is an inference from file names; no lead's status, verdict or
  content was read. The atlas's `REVIEW_STATE.json` and `coverage.tsv` are
  also ciphertext.

Until both are read, the completeness of the nine-class table in §2 is a
producer assertion [pcc:unverified] against the lab's own records as well
as against the literature. To unblock: the owner sets `KEY` in the cloud
environment, then `python3 tools/vault/vaultctl.py setup --codex && python3
tools/vault/vaultctl.py unlock` in the crypto-autoresearcher checkout
(needs `cryptography>=46` on OpenSSL 3.5+), build the `research-kb/.venv`
per its README, and rerun the five queries below.

### Original (2026-11-29)

- `research-kb` MCP and CLI: not reachable from this runtime (no MCP tool is
  exposed; `scripts/research-kb` says `no executable found`). Recorded per
  AGENTS.md; queries to run when it is available: "Koblitz curve
  homomorphism transfer", "trace zero variety index calculus F_2",
  "no transfer for prime extension degree binary curve".
- Lead atlas (crypto-autoresearcher): not checked out in this session (see the 2026-11-30 follow-up above: now checked out, but encrypted).
- Repo records read: `research/transfer_audit_20261011/RESULTS_SUMMARY.md`,
  `RESULTS_TABLE.md` (K-163 rows);
  `research/notes/ecc2k130/RESEARCH_KOBLITZ_INDEX_CALCULUS.md` (GGMP);
  `research/ecc2k_trace_homomorphism_20261109/README.md` (the trace
  homomorphism `δ(P) = Tr(x + a)` has rank ≤ 1 and is identically zero on
  the odd-order subgroup, so it is not a transfer).
