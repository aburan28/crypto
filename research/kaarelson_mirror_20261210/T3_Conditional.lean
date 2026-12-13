import ECDLP.L61_Main

/-!
# T3 obligation 5: the conditional subexponential engine-route theorem

The preregistered obligations are in
`research/prime_ic_parallel_20261209/T3-SUBEXPONENTIAL.md` §3 (named
heuristics H1-H3) and §5 (obligations 1-7). This file formalizes obligation
5: the conditional complexity theorem with the heuristics' CONSEQUENCES as
explicit hypotheses, built on the landed Lean chain
(`ECDLP.L61_Main.driver_subexp`, `driver_time_poly`, `driver_machine`).

**Hypotheses (explicit):**

- `hT` — the consequence of **H1** (executable-source correspondence): the
  oracle command `c` (a `ZSpec` for the decomposition oracle at the chosen
  arity `m`) has per-call source cost `T` that is subexponential in the input
  length `L`: `T L ≤ C_k * 2^(L/k)` for every `k ≥ 1`. (The H1 gap itself —
  extracting/running `ccCmd`/`cntTop` and binding `srcCost` to the formal
  theorem on bounded inputs — is NOT formalized here; the topology mirror is
  a different object, per the preregistration.)
- `hNd` — the consequence of **H2** (relation yield vs the Theorem-3
  coverage constant `c_m`; tested at the measured sizes in iterations 49-50,
  `research/kaarelson_mirror_20261210/coverage_gen.rs`) **and H3** (the
  reference topology proxy remains small; finitely tested, iteration 32):
  the engine route's draw count is subexponential,
  `Nd L ≤ C_N * 2^(L/k)` for every `k ≥ 1`. This is the call-structure model
  of iteration 34 (`tm2_call_structure.rs`: `Nd = 2*(f+s)/c` with
  `m* ~ sqrt(L/log L)`, `log2 Nd(m*) ~ 2*sqrt(L*log L) = o(L)`), paper-derived.

**Conclusion:** the total engine-route time `Nd(L) * (per-call TM2 time L)`
is subexponential: for every `k ≥ 1` there is `C'` with
`Nd L * M.time L ≤ C' * 2^(L/k)`, where `M` is the `TM2ComputableInTime`
machine for `lexLeast m` from `driver_subexp`.

**What is NOT in this theorem (reported as partial, per the preregistration):**

- The **uniformity-in-m requirement** (obligation 3): at fixed `m` the
  composition is unconditional given `hT`/`hNd`; the growing-m family
  (`m = m*(L) ~ sqrt(L/log L)`) needs uniform bounds on the source program /
  machine size and the `Q`, `k0`, `cc`, `C_k` dependencies when `m` grows
  with `L` — not formalized here (open obligation 3).
- The **fixed-m reading**: at fixed `m` the draw count is
  `Nd(m) = 2^(L/m + O(1))` (positive exponent `L/m`; the paper's m ≥ 5
  rho-beating reading), NOT `2^(o(L))` — the subexponential conclusion needs
  the growing-m call-structure model `hNd`.
- The H1/H2/H3 tests themselves (finite, native, in the research directory).

Toy/audit tier: this is a formal statement + checked proof of the CONDITIONAL
composition; the hypotheses are paper-derived / measured elsewhere.
[pcc:unverified][SCRATCH-UNCERTIFIED] until the pcc gate signs it.
-/

open ECDLP Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib Turing Computability

namespace ECDLP.L61

/-- **Conditional subexponential engine-route theorem (T3 obligation 5).**
Given the H1 consequence `hT` (per-call oracle cost `T L ≤ C_k 2^(L/k)` for
every `k ≥ 1`) and the H2+H3 consequence `hNd` (engine-route draw count
`Nd L ≤ C_N 2^(L/k)` for every `k ≥ 1`), the total engine-route time
`Nd(L) * (per-call TM2 time L)` is subexponential: for every `k ≥ 1` there
is `C'` with `Nd L * M.time L ≤ C' * 2^(L/k)`. See the module docstring for
the explicit-hypothesis mapping and what is partial. -/
theorem engine_route_subexp (m : ℕ) (c : Cmd) (T : ℕ → ℕ) (h : ZSpec m c T)
    (hT : ∀ k : ℕ, 1 ≤ k → ∃ C : ℕ, ∀ L, T L ≤ C * 2 ^ (L / k))
    (Nd : ℕ → ℕ)
    (hNd : ∀ k : ℕ, 1 ≤ k → ∃ C : ℕ, ∀ L, Nd L ≤ C * 2 ^ (L / k)) :
    ∃ M : TM2ComputableInTime encB encOut (lexLeast m),
      (∀ (k : M.tm.K), Finite (M.tm.Γ k)) ∧
      ∀ k : ℕ, 1 ≤ k → ∃ C' : ℕ, ∀ L, Nd L * M.time L ≤ C' * 2 ^ (L / k) := by
  obtain ⟨M, hfin, htime⟩ := driver_subexp m c T h hT
  refine ⟨M, hfin, fun k hk => ?_⟩
  -- Per-call time at 2k and draw count at 2k: both ≤ C·2^(L/(2k)).
  obtain ⟨CT, hCT⟩ := htime (2 * k) (by omega)
  obtain ⟨CN, hCN⟩ := hNd (2 * k) (by omega)
  refine ⟨CN * CT, fun L => ?_⟩
  have h1 : M.time L ≤ CT * 2 ^ (L / (2 * k)) := hCT L
  have h2 : Nd L ≤ CN * 2 ^ (L / (2 * k)) := hCN L
  -- L/(2k) + L/(2k) ≤ L/k  (floor arithmetic: 2*⌊L/(2k)⌋ ≤ ⌊L/k⌋).
  have hexp : L / (2 * k) + L / (2 * k) ≤ L / k := by
    rw [Nat.le_div_iff_mul_le (by omega : 0 < k)]
    have hdm := Nat.div_add_mod L (2 * k)
    nlinarith [Nat.zero_le (L % (2 * k))]
  calc Nd L * M.time L
      ≤ (CN * 2 ^ (L / (2 * k))) * (CT * 2 ^ (L / (2 * k))) := Nat.mul_le_mul h2 h1
    _ = CN * CT * (2 ^ (L / (2 * k)) * 2 ^ (L / (2 * k))) := by ring
    _ = CN * CT * 2 ^ (L / (2 * k) + L / (2 * k)) := by rw [← pow_add]
    _ ≤ CN * CT * 2 ^ (L / k) :=
        Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by norm_num) hexp)

#print axioms engine_route_subexp
#print axioms driver_subexp

end ECDLP.L61
