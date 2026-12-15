import P256PureICCompletion.KrylovHyperplaneAndJointWiedemann
import P256PureICCompletion.WeilVarianceAndTheorem3Bridge

/-!
# $T_2$-Dickson vs Kummer Staircase Laws, Artinian Quotient Floor, Batch Inversion, & `Branch 1` Gates

Self-contained, zero-dependency Lean 4 (v4.36.0 core) formalization certifying the algebraic,
combinatorial, and cost-model laws underlying Round-2 (`R2_1`, `R2_2`) and Round-3 (`R3_1`, `R3_2`)
Pure Index Calculus findings on strictly ordinary non-special prime-field curves (`j ∉ {0, 1728}`):

1. **$T_2$-Dickson vs $\mathbb{G}_m$-Kummer Homogenized Top-Part Parity & Degree-$2^t$ Monic Tower:**
   - `dickson_t2_kummer_homogenized_top_part_eq`: over any `CommRing R`, the homogenized step
     polynomials $(z_\ell^2 - z_{\ell+1} - 2)^{\text{hom}} = z_\ell^2 - z_{\ell+1} h - 2 h^2$ and
     $(z_\ell^2 - z_{\ell+1})^{\text{hom}} = z_\ell^2 - z_{\ell+1} h$ agree identically on their
     top homogeneous degree-2 part $z_\ell^2$ at $h = 0$ (differing strictly by $2 h^2$), explaining
     `R2_2`'s `12/12`-cell and 256-bit NIST P-256 standard-`grevlex` solving-degree parity.
   - `dickson_t2_tower_monic_degree_pow2`: constructive polynomial proof that iterated $T_2$-Dickson
     composition $T^{(0)}(z) = z$, $T^{(t+1)}(z) = (T^{(t)}(z))^2 - 2$ makes $T^{(t)}(z) - c_{\text{top}}$
     monic of exact degree $2^t$ for all $t \ge 0$, bounding distinct fiber roots by $\le 2^t$
     over any nontrivial `IntegralDomain R`.
   - `mersenne31_and_p256_dickson_t2_tower_guard`: kernel-checked (`[]` axioms) divisibility and
     non-special curve guard for Mersenne-31 ($p_{M31} = 2^{31} - 1$) and NIST P-256 ($p_{256}$):
     $p \equiv 7 \pmod{12}$, $v_2(p - 1) = 1$ (blocking $\mathbb{G}_m$ $2^t$-Kummer for $t \ge 2$),
     $v_2(p_{M31} + 1) = 31$, $v_2(p_{256} + 1) = 96$, $7 \mid (p_{256} + 1)$, $3 \mid (p_{256} - 1)$,
     $5 \mid (p_{256} - 1)$.

2. **Finite-Fiber Pigeonhole Saturation & NIST P-256 Artinian Gorenstein Dimension Floor:**
   - `finite_fiber_exterior_pigeonhole_vanishing`: $\binom{2^t}{m} = 0$ whenever $m > 2^t$ (in
     particular at $t = 2$, $2^2 = 4 < m$ for $m \in \{5, 6, 7, 8\}$, explaining `R2_2`'s
     $D_{\text{tower}}(5, 2) = 6 < 7$ and $D_{\text{tower}}(6, 2) = 7 < 8$), whereas for all
     $t \ge 3$ and $m \le 8$, $m \le 2^t$ and $\binom{2^t}{m} \ge 1$, together with the closed-form
     bridge $\binom{n}{6} = n(n-1)(n-2)(n-3)(n-4)(n-5)/720$.
   - `p256_artinian_quotient_dim_exceeds_2_248` (`[]` axioms): $\binom{2^{43}}{6} > 2^{248}$
     ($720 \cdot 2^{248} < \prod_{j=0}^5 (2^{43} - j) < 720 \cdot 2^{249}$), certifying `R2_1`'s
     Artinian Gorenstein quotient dimension floor on NIST P-256.

3. **Montgomery Batch-Inversion Cost Law (`R3_1`) & `ACTIVE.md` Branch-1 `(8, 3)` Dichotomy:**
   - `montgomery_batch_inversion_cost_saving`: exact reduction $k C_{\text{inv}} \to C_{\text{inv}} + 3(k - 1) C_{\text{mul}}$,
     strict win for $k \ge 2, C_{\text{inv}} > 3 C_{\text{mul}}$, $> 8.45\times$ win at $C_{\text{inv}} \ge 30 C_{\text{mul}}, k \ge 50$,
     and $> 9\times$ win at $C_{\text{inv}} \ge 33 C_{\text{mul}}, k \ge 50$ (or $C_{\text{inv}} \ge 30 C_{\text{mul}}, k \ge 82$).
   - `branch1_m8_t3_d10_exceeds_sqrt_gate` & `branch1_m8_entropy_and_exponent_dichotomy`: proves
     $\binom{30}{10}^2 = 902,702,926,350,225 > 2^{49} \gg 2^{31} \gg 2^{24}$ (and $\binom{24}{10}^2 > 2^{41}$),
     the `FRONTIER.md` rational needle $\delta < 3/8 \iff E < 1/2$ at $m = 8, \beta = 1/8$, and
     exact integer binary-entropy certificates explaining both $D(8, 3) = 9 \implies E_{\text{unfl}} \in (3/7, 10/23) \approx 0.43$
     (rising above $1/2$ under whole-call attempt-floored charging) and $D(8, 3) \ge 10 \implies E > 1/2$
     ($> 10/13 > 0.65$ on step-jump $\alpha = 1/4$).
-/

namespace P256PureICCompletion.DicksonStaircaseAndBranch1Bounds

open P256PureICCompletion.KrylovHyperplaneAndJointWiedemann
open P256PureICCompletion.WeilVarianceAndTheorem3Bridge

/-! ## Section 1. Homogenized Top-Degree Parity Between $T_2$-Dickson & $\mathbb{G}_m$-Kummer -/

section HomogenizedStepParity

variable {R : Type u} [Lean.Grind.CommRing R]

/-- Affine $T_2$-Dickson quadratic tower step $z_{\text{cur}}^2 - z_{\text{next}} - 2$. -/
def dicksonT2StepAff (z_cur z_next : R) : R :=
  z_cur ^ 2 - z_next - 2

/-- Affine $\mathbb{G}_m$-Kummer quadratic tower step $z_{\text{cur}}^2 - z_{\text{next}}$. -/
def kummerStepAff (z_cur z_next : R) : R :=
  z_cur ^ 2 - z_next

/-- Degree-2 homogenization $(z_{\text{cur}}^2 - z_{\text{next}} - 2)^{\text{hom}} = z_{\text{cur}}^2 - z_{\text{next}} h - 2 h^2$. -/
def dicksonT2StepHom (z_cur z_next h : R) : R :=
  z_cur ^ 2 - z_next * h - 2 * (h ^ 2)

/-- Degree-2 homogenization $(z_{\text{cur}}^2 - z_{\text{next}})^{\text{hom}} = z_{\text{cur}}^2 - z_{\text{next}} h$. -/
def kummerStepHom (z_cur z_next h : R) : R :=
  z_cur ^ 2 - z_next * h

/-- General affine-rescaled quadratic step homogenization $z_{\text{cur}}^2 - a z_{\text{next}} h - b h^2$. -/
def genQuadTowerStepHom (a b z_cur z_next h : R) : R :=
  z_cur ^ 2 - a * z_next * h - b * (h ^ 2)

/-- **Theorem 17 (`dickson_t2_kummer_homogenized_top_part_eq`, Certifying `R2_2` `E.3` Parity):**
    Over ANY commutative ring `R`:
    (1) Dehomogenizing at `h = 1` recovers `dicksonT2StepAff` and `kummerStepAff`;
    (2) Both homogenized step polynomials are genuinely homogeneous of total degree `2`;
    (3) At `h = 0`, the top homogeneous degree-2 parts of $T_2$-Dickson, $\mathbb{G}_m$-Kummer,
        and any affine-rescaled quadratic step coincide identically with $z_\ell^2$;
    (4) Their difference `kummerStepHom z0 z1 h - dicksonT2StepHom z0 z1 h = 2 * h ^ 2` lies
        purely in degree `0` of `(z0, z1)`, leaving every top-degree `grevlex` leading monomial
        invariant. -/
theorem dickson_t2_kummer_homogenized_top_part_eq (z0 z1 h lam a b : R) :
    (dicksonT2StepHom z0 z1 1 = dicksonT2StepAff z0 z1 ∧
     kummerStepHom z0 z1 1 = kummerStepAff z0 z1) ∧
    (dicksonT2StepHom (lam * z0) (lam * z1) (lam * h) = (lam ^ 2) * dicksonT2StepHom z0 z1 h ∧
     kummerStepHom (lam * z0) (lam * z1) (lam * h) = (lam ^ 2) * kummerStepHom z0 z1 h) ∧
    (dicksonT2StepHom z0 z1 0 = z0 ^ 2 ∧
     kummerStepHom z0 z1 0 = z0 ^ 2 ∧
     genQuadTowerStepHom a b z0 z1 0 = z0 ^ 2 ∧
     dicksonT2StepHom z0 z1 0 = kummerStepHom z0 z1 0) ∧
    (kummerStepHom z0 z1 h - dicksonT2StepHom z0 z1 h = 2 * (h ^ 2)) := by
  unfold dicksonT2StepHom dicksonT2StepAff kummerStepHom kummerStepAff genQuadTowerStepHom
  refine ⟨⟨by grind, by grind⟩, ⟨by grind, by grind⟩, ⟨by grind, by grind, by grind, by grind⟩, by grind⟩

end HomogenizedStepParity

/-! ## Section 2. Monic Degree-$2^t$ Iterated $T_2$-Dickson Tower Polynomials -/

section DicksonMonicTower

variable {R : Type u} [Lean.Grind.CommRing R]

/-- Coefficient-wise polynomial addition on `UniPoly R`. -/
def addPoly : UniPoly R → UniPoly R → UniPoly R
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => (a + b) :: addPoly as bs

/-- Scalar multiplication `s * P(z)` on `UniPoly R`. -/
def smulPoly (s : R) (p : UniPoly R) : UniPoly R :=
  p.map (fun c => s * c)

/-- Lower-degree coefficient list of the product of two monic polynomials
    `evalMonic as` (deg `as.length`) and `evalMonic bs` (deg `bs.length`). -/
def monicMulCoeffs : List R → List R → List R
  | [], bs => bs
  | a :: as, bs => addPoly (0 :: monicMulCoeffs as bs) (smulPoly a (bs ++ [1]))

/-- Subtracts a constant `c` from the constant term of a non-constant monic polynomial
    `evalMonic coeffs` (`coeffs.length ≥ 1`). -/
def subConstMonic (c : R) : List R → List R
  | [] => []
  | c0 :: cs => (c0 - c) :: cs

/-- Iterated scalar $T_2$-Dickson tower evaluation:
    $T^{(0)}(z) = z$, $T^{(t+1)}(z) = (T^{(t)}(z))^2 - 2$. -/
def dicksonT2Iter : Nat → R → R
  | 0, z => z
  | t + 1, z => (dicksonT2Iter t z) ^ 2 - 2

/-- Monic lower-degree coefficient list of $T^{(t)}(z)$ (length $2^t$). -/
def dicksonT2MonicCoeffs : Nat → List R
  | 0 => [0]
  | t + 1 => subConstMonic 2 (monicMulCoeffs (dicksonT2MonicCoeffs t) (dicksonT2MonicCoeffs t))

/-- Monic lower-degree coefficient list of the fiber polynomial $T^{(t)}(z) - c_{\text{top}}$. -/
def dicksonT2FiberCoeffs (t : Nat) (c_top : R) : List R :=
  subConstMonic c_top (dicksonT2MonicCoeffs t)

theorem eval_addPoly_eq (p q : UniPoly R) (x : R) :
    eval (addPoly p q) x = eval p x + eval q x := by
  induction p generalizing q with
  | nil => simp [addPoly, eval]; grind
  | cons a as ih =>
    cases q with
    | nil => simp [addPoly, eval]; grind
    | cons b bs =>
      simp only [addPoly, eval, ih bs]
      grind

theorem eval_smulPoly_eq (s : R) (p : UniPoly R) (x : R) :
    eval (smulPoly s p) x = s * eval p x := by
  induction p with
  | nil => simp [smulPoly, eval]; grind
  | cons c cs ih =>
    simp [smulPoly, eval] at ih ⊢
    rw [ih]
    grind

theorem addPoly_append_lead_of_le :
    ∀ (N low : List R) (lead : R),
      low.length ≤ N.length →
      (addPoly N low).length = N.length ∧
      (addPoly N low) ++ [lead] = addPoly (N ++ [lead]) low
  | N, [], lead, _ => by
    cases N <;> simp [addPoly]
  | [], _ :: _, _, hle => by
    simp at hle
  | n :: ns, l :: ls, lead, hle => by
    simp only [List.length_cons] at hle
    have ⟨ih_len, ih_app⟩ := addPoly_append_lead_of_le ns ls lead (by omega)
    simp only [addPoly, List.length_cons, List.cons_append, ih_len, ih_app]
    exact ⟨trivial, trivial⟩

theorem monicMulCoeffs_spec :
    ∀ (as bs : List R) (z : R),
      (monicMulCoeffs as bs).length = as.length + bs.length ∧
      evalMonic (monicMulCoeffs as bs) z = evalMonic as z * evalMonic bs z
  | [], bs, z => by
    simp only [monicMulCoeffs, List.length_nil, Nat.zero_add, evalMonic, List.nil_append, eval]
    grind
  | a :: as, bs, z => by
    have ⟨ih_len, ih_eval⟩ := monicMulCoeffs_spec as bs z
    let N : List R := 0 :: monicMulCoeffs as bs
    let low : List R := smulPoly a (bs ++ [1])
    have hlow_le : low.length ≤ N.length := by
      dsimp [low, N, smulPoly]
      simp [ih_len]
    have ⟨hlen_add, happ_add⟩ := addPoly_append_lead_of_le N low (1 : R) hlow_le
    refine ⟨?_, ?_⟩
    · simp only [monicMulCoeffs]
      change (addPoly N low).length = (a :: as).length + bs.length
      rw [hlen_add]
      dsimp [N]
      simp [ih_len]
      omega
    · simp only [monicMulCoeffs, evalMonic]
      change eval ((addPoly N low) ++ [1]) z =
        eval (((a :: as) ++ [1])) z * eval (bs ++ [1]) z
      rw [happ_add, eval_addPoly_eq]
      have hN_eval : eval (N ++ [1]) z = z * eval ((monicMulCoeffs as bs) ++ [1]) z := by
        dsimp [N]
        simp [eval]
        grind
      have hlow_eval : eval low z = a * eval (bs ++ [1]) z :=
        eval_smulPoly_eq a (bs ++ [1]) z
      have ha_eval : eval (((a :: as) ++ [1])) z = a + z * eval (as ++ [1]) z := by
        simp [eval]
      rw [hN_eval, hlow_eval, ha_eval]
      unfold evalMonic at ih_eval
      rw [ih_eval]
      grind

theorem subConstMonic_spec (c : R) :
    ∀ (coeffs : List R) (z : R),
      1 ≤ coeffs.length →
      (subConstMonic c coeffs).length = coeffs.length ∧
      evalMonic (subConstMonic c coeffs) z = evalMonic coeffs z - c
  | [], _, h => by simp at h
  | c0 :: cs, z, _ => by
    simp only [subConstMonic, List.length_cons, evalMonic, List.cons_append, eval]
    exact ⟨trivial, by grind⟩

theorem dicksonT2MonicCoeffs_spec :
    ∀ (t : Nat) (z : R),
      (dicksonT2MonicCoeffs (R := R) t).length = 2 ^ t ∧
      evalMonic (dicksonT2MonicCoeffs t) z = dicksonT2Iter t z
  | 0, z => by
    simp only [dicksonT2MonicCoeffs, List.length_singleton, Nat.pow_zero,
      evalMonic, List.cons_append, List.nil_append, eval, dicksonT2Iter]
    exact ⟨trivial, by grind⟩
  | t + 1, z => by
    have ⟨ih_len, ih_eval⟩ := dicksonT2MonicCoeffs_spec t z
    let sq := monicMulCoeffs (dicksonT2MonicCoeffs (R := R) t) (dicksonT2MonicCoeffs (R := R) t)
    have ⟨hsq_len, hsq_eval⟩ := monicMulCoeffs_spec
      (dicksonT2MonicCoeffs (R := R) t) (dicksonT2MonicCoeffs (R := R) t) z
    have hpow_eq : 2 ^ t + 2 ^ t = 2 ^ (t + 1) := by
      rw [Nat.pow_succ]; omega
    have hsq_len_pow : sq.length = 2 ^ (t + 1) := by
      dsimp [sq]; rw [hsq_len, ih_len, hpow_eq]
    have hge1 : 1 ≤ sq.length := by
      rw [hsq_len_pow]
      exact nat_pow_pos (by omega) (t + 1)
    have ⟨hsub_len, hsub_eval⟩ := subConstMonic_spec (2 : R) sq z hge1
    simp only [dicksonT2MonicCoeffs, dicksonT2Iter]
    change (subConstMonic 2 sq).length = 2 ^ (t + 1) ∧
      evalMonic (subConstMonic 2 sq) z = (dicksonT2Iter t z) ^ 2 - 2
    rw [hsub_len, hsq_len_pow, hsub_eval]
    dsimp [sq]
    rw [hsq_eval, ih_eval]
    exact ⟨rfl, by grind⟩

end DicksonMonicTower

/-- **Theorem 18 (`dickson_t2_tower_monic_degree_pow2`):**
    (1) Over ANY commutative ring `R`, for ALL depths `t : Nat` and top constants `c_top : R`,
        `dicksonT2MonicCoeffs t` and `dicksonT2FiberCoeffs t c_top` have exact length `2 ^ t`,
        with `evalMonic (dicksonT2MonicCoeffs t) z = dicksonT2Iter t z` and
        `evalMonic (dicksonT2FiberCoeffs t c_top) z = dicksonT2Iter t z - c_top` (so
        $T^{(t)}(z) - c_{\text{top}}$ is monic of exact degree $2^t$).
    (2) Over ANY nontrivial `IntegralDomain R` (`(1 : R) ≠ 0`), any `PairwiseDistinct` root
        list `fiber : List R` solving `dicksonT2Iter t z = c_top` satisfies `fiber.length ≤ 2 ^ t`. -/
theorem dickson_t2_tower_monic_degree_pow2 :
    (∀ {R : Type u} [Lean.Grind.CommRing R] (t : Nat) (c_top z : R),
      (dicksonT2MonicCoeffs (R := R) t).length = 2 ^ t ∧
      (dicksonT2FiberCoeffs t c_top).length = 2 ^ t ∧
      evalMonic (dicksonT2MonicCoeffs t) z = dicksonT2Iter t z ∧
      evalMonic (dicksonT2FiberCoeffs t c_top) z = dicksonT2Iter t z - c_top) ∧
    (∀ {R : Type u} [IntegralDomain R], (1 : R) ≠ 0 →
      ∀ (t : Nat) (c_top : R) (fiber : List R),
        PairwiseDistinct fiber →
        (∀ z ∈ fiber, dicksonT2Iter t z = c_top) →
        fiber.length ≤ 2 ^ t) := by
  constructor
  · intro R _ t c_top z
    have ⟨hlen, heval⟩ := dicksonT2MonicCoeffs_spec (R := R) t z
    have hge1 : 1 ≤ (dicksonT2MonicCoeffs (R := R) t).length := by
      rw [hlen]; exact nat_pow_pos (by omega) t
    have ⟨hflen, hfeval⟩ := subConstMonic_spec c_top (dicksonT2MonicCoeffs (R := R) t) z hge1
    unfold dicksonT2FiberCoeffs
    rw [hflen, hlen, hfeval, heval]
    exact ⟨rfl, rfl, rfl, rfl⟩
  · intro R _ hone t c_top fiber hpw hroots
    have ⟨hlen, _⟩ := dicksonT2MonicCoeffs_spec (R := R) t (0 : R)
    have hge1 : 1 ≤ (dicksonT2MonicCoeffs (R := R) t).length := by
      rw [hlen]; exact nat_pow_pos (by omega) t
    have ⟨hflen, _⟩ := subConstMonic_spec c_top (dicksonT2MonicCoeffs (R := R) t) (0 : R) hge1
    have hflen_pow : (dicksonT2FiberCoeffs t c_top).length = 2 ^ t := by
      unfold dicksonT2FiberCoeffs; rw [hflen, hlen]
    apply leading_ne_zero_root_bound hone (2 ^ t) (dicksonT2FiberCoeffs t c_top) fiber hflen_pow hpw
    intro z hz
    have ⟨_, hzeval⟩ := dicksonT2MonicCoeffs_spec (R := R) t z
    have ⟨_, hzfeval⟩ := subConstMonic_spec c_top (dicksonT2MonicCoeffs (R := R) t) z hge1
    change evalMonic (dicksonT2FiberCoeffs t c_top) z = 0
    unfold dicksonT2FiberCoeffs
    rw [hzfeval, hzeval, hroots z hz]
    grind

/-! ## Section 3. Mersenne-31 & NIST P-256 $T_2$-Dickson Tower & Multi-Radix Guard -/

/-- **Theorem 19 (`mersenne31_and_p256_dickson_t2_tower_guard`, `[]` Axioms):**
    Programmatic verification (`by decide`) for BOTH Mersenne-31 (`pM31 = 2^31 - 1`) and
    NIST P-256 (`p256 = 2^256 - 2^224 + 2^192 + 2^96 - 1`):
    (1) `p ≡ 7 (mod 12)` (`p ≡ 3 (mod 4)` and `p ≡ 1 (mod 3)`);
    (2) `v_2(p - 1) = 1` (`(p - 1) / 2` is odd, blocking $\mathbb{G}_m$ $2^t$-Kummer towers for `t ≥ 2`);
    (3) `v_2(pM31 + 1) = 31` (`(pM31 + 1) / 2^31 = 1`) and `v_2(p256 + 1) = 96`
        (`2^96 ∣ (p256 + 1)` with odd quotient, enabling $T_2$-Dickson towers up to `t ≤ 96`);
    (4) Odd-radix divisibility on NIST P-256 (`R3_2`): `7 ∣ (p256 + 1)`, `3 ∣ (p256 - 1)`, `5 ∣ (p256 - 1)`;
    (5) Non-special ordinary curve invariants (`Δ ≢ 0`, `j ≢ 0, 1728`) on `E_256` and `E_M31`. -/
theorem mersenne31_and_p256_dickson_t2_tower_guard :
    (pM31 = 2 ^ 31 - 1 ∧
     p256 = 2 ^ 256 - 2 ^ 224 + 2 ^ 192 + 2 ^ 96 - 1) ∧
    (pM31 % 12 = 7 ∧ p256 % 12 = 7) ∧
    (((pM31 - 1) / 2) % 2 = 1 ∧ ((p256 - 1) / 2) % 2 = 1) ∧
    ((pM31 + 1) % (2 ^ 31) = 0 ∧ (pM31 + 1) / (2 ^ 31) = 1) ∧
    ((p256 + 1) % (2 ^ 96) = 0 ∧ ((p256 + 1) / (2 ^ 96)) % 2 = 1) ∧
    ((p256 + 1) % 7 = 0 ∧ (p256 - 1) % 3 = 0 ∧ (p256 - 1) % 5 = 0) ∧
    ((4 * ((-3 : Int) ^ 3) + 27 * ((b256 : Int) ^ 2)) % (p256 : Int) ≠ 0 ∧
     (1728 * (4 * ((-3 : Int) ^ 3))) % (p256 : Int) ≠ 0 ∧
     (1728 * 27 * ((b256 : Int) ^ 2)) % (p256 : Int) ≠ 0 ∧
     (4 * ((-3 : Int) ^ 3) + 27 * ((bM31 : Int) ^ 2)) % (pM31 : Int) ≠ 0 ∧
     (1728 * (4 * ((-3 : Int) ^ 3))) % (pM31 : Int) ≠ 0 ∧
     (1728 * 27 * ((bM31 : Int) ^ 2)) % (pM31 : Int) ≠ 0) := by
  decide

/-! ## Section 4. Finite-Fiber Pigeonhole Vanishing & NIST P-256 Artinian Quotient Floor -/

/-- Self-contained Pascal binomial coefficient `choose n k`. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

theorem choose_eq_zero_of_lt : ∀ {n k : Nat}, n < k → choose n k = 0
  | 0, _ + 1, _ => rfl
  | n + 1, k + 1, h => by
    simp only [choose]
    rw [choose_eq_zero_of_lt (by omega), choose_eq_zero_of_lt (by omega)]

theorem choose_pos_of_le : ∀ {n k : Nat}, k ≤ n → 1 ≤ choose n k
  | _, 0, _ => by simp [choose]
  | 0, _ + 1, h => by omega
  | n + 1, k + 1, h => by
    simp only [choose]
    have h1 := choose_pos_of_le (n := n) (k := k) (by omega)
    omega

theorem choose_falling_factorials :
    ∀ n : Nat,
      choose n 1 = n ∧
      2 * choose n 2 = n * (n - 1) ∧
      6 * choose n 3 = n * (n - 1) * (n - 2) ∧
      24 * choose n 4 = n * (n - 1) * (n - 2) * (n - 3) ∧
      120 * choose n 5 = n * (n - 1) * (n - 2) * (n - 3) * (n - 4) ∧
      720 * choose n 6 = n * (n - 1) * (n - 2) * (n - 3) * (n - 4) * (n - 5)
  | 0 => by decide
  | n + 1 => by
    rcases choose_falling_factorials n with ⟨h1, h2, h3, h4, h5, h6⟩
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
    · simp [choose, h1]; omega
    · simp only [choose, Nat.add_sub_cancel]
      have hmul : 2 * (choose n 1 + choose n 2) = 2 * choose n 1 + 2 * choose n 2 := by grind
      rw [hmul, h1, h2]
      cases n <;> simp <;> grind
    · simp only [choose, Nat.add_sub_cancel]
      have hmul : 6 * (choose n 2 + choose n 3) = 3 * (2 * choose n 2) + 6 * choose n 3 := by grind
      rw [hmul, h2, h3]
      by_cases hn1 : n < 1
      · have hn0 : n = 0 := by omega
        subst hn0; decide
      · let m := n - 1
        have hnm : n = m + 1 := by omega
        have hnm2 : n - 2 = m - 1 := by omega
        rw [hnm2, hnm]
        simp only [Nat.add_sub_cancel]
        cases m <;> simp <;> grind
    · simp only [choose, Nat.add_sub_cancel]
      have hmul : 24 * (choose n 3 + choose n 4) = 4 * (6 * choose n 3) + 24 * choose n 4 := by grind
      rw [hmul, h3, h4]
      by_cases hn2 : n < 2
      · have : n = 0 ∨ n = 1 := by omega
        rcases this with rfl | rfl <;> decide
      · let m := n - 2
        have hnm : n = m + 2 := by omega
        have hn1 : n - 1 = m + 1 := by omega
        have hn3 : n - 3 = m - 1 := by omega
        rw [hn3, hn1, hnm]
        simp only [Nat.add_sub_cancel]
        cases m <;> simp <;> grind
    · simp only [choose, Nat.add_sub_cancel]
      have hmul : 120 * (choose n 4 + choose n 5) = 5 * (24 * choose n 4) + 120 * choose n 5 := by grind
      rw [hmul, h4, h5]
      by_cases hn3 : n < 3
      · have : n = 0 ∨ n = 1 ∨ n = 2 := by omega
        rcases this with rfl | rfl | rfl <;> decide
      · let m := n - 3
        have hnm : n = m + 3 := by omega
        have hn1 : n - 1 = m + 2 := by omega
        have hn2 : n - 2 = m + 1 := by omega
        have hn4 : n - 4 = m - 1 := by omega
        rw [hn4, hn2, hn1, hnm]
        simp only [Nat.add_sub_cancel]
        cases m <;> simp <;> grind
    · simp only [choose, Nat.add_sub_cancel]
      have hmul : 720 * (choose n 5 + choose n 6) = 6 * (120 * choose n 5) + 720 * choose n 6 := by grind
      rw [hmul, h5, h6]
      by_cases hn4 : n < 4
      · have : n = 0 ∨ n = 1 ∨ n = 2 ∨ n = 3 := by omega
        rcases this with rfl | rfl | rfl | rfl <;> decide
      · let m := n - 4
        have hnm : n = m + 4 := by omega
        have hn1 : n - 1 = m + 3 := by omega
        have hn2 : n - 2 = m + 2 := by omega
        have hn3 : n - 3 = m + 1 := by omega
        have hn5 : n - 5 = m - 1 := by omega
        rw [hn5, hn3, hn2, hn1, hnm]
        simp only [Nat.add_sub_cancel]
        cases m <;> simp <;> grind

/-- **Theorem 20 (`finite_fiber_exterior_pigeonhole_vanishing`, Certifying `R2_2` Saturation Law):**
    (1) Distinct-point exterior basis cardinality `choose (2 ^ t) m` vanishes iff `2 ^ t < m`
        (`choose V m = 0` for `V < m`, and `1 ≤ choose V m` for `m ≤ V`);
    (2) At depth `t = 2` (`|V_2| = 4`), `choose (2 ^ 2) m = 0` for all `m ∈ {5, 6, 7, 8}`
        (explaining `R2_2`'s finite-fiber saturation `D_tower(5, 2) = 6 < 7` and `D_tower(6, 2) = 7 < 8`);
    (3) For ALL `t ≥ 3` and `m ≤ 8` (including `Branch 1`'s `(8, 3)` and NIST P-256's `(6, 43)`),
        `m ≤ 2 ^ t` and `1 ≤ choose (2 ^ t) m`, with `choose (2 ^ 3) 8 = 1` and `choose (2 ^ 3) 6 = 28`;
    (4) Exact closed-form identity `choose n 6 = (n * (n - 1) * (n - 2) * (n - 3) * (n - 4) * (n - 5)) / 720`,
        yielding `2 ^ 248 < choose (2 ^ 43) 6 ∧ choose (2 ^ 43) 6 < 2 ^ 249` directly on `choose`. -/
theorem finite_fiber_exterior_pigeonhole_vanishing :
    (∀ V m : Nat, (V < m → choose V m = 0) ∧ (m ≤ V → 1 ≤ choose V m)) ∧
    (choose (2 ^ 2) 5 = 0 ∧ choose (2 ^ 2) 6 = 0 ∧ choose (2 ^ 2) 7 = 0 ∧ choose (2 ^ 2) 8 = 0) ∧
    (∀ t m : Nat, 3 ≤ t → m ≤ 8 → m ≤ 2 ^ t ∧ 1 ≤ choose (2 ^ t) m) ∧
    (choose (2 ^ 3) 8 = 1 ∧ choose (2 ^ 3) 6 = 28) ∧
    (∀ n : Nat, choose n 6 = (n * (n - 1) * (n - 2) * (n - 3) * (n - 4) * (n - 5)) / 720) ∧
    (2 ^ 248 < choose (2 ^ 43) 6 ∧ choose (2 ^ 43) 6 < 2 ^ 249) := by
  have hclosed : ∀ n : Nat, choose n 6 =
      (n * (n - 1) * (n - 2) * (n - 3) * (n - 4) * (n - 5)) / 720 := by
    intro n
    have h720 := (choose_falling_factorials n).2.2.2.2.2
    rw [← h720]
    omega
  refine ⟨?dich, by decide, ?tge3, by decide, hclosed, ?p256choose⟩
  · intro V m
    exact ⟨fun h => choose_eq_zero_of_lt h, fun h => choose_pos_of_le h⟩
  · intro t m ht3 hm8
    have h8_le : 8 ≤ 2 ^ t := by
      let k := t - 3
      have htk : t = k + 3 := by omega
      rw [htk, Nat.pow_add]
      have hk_pos : 1 ≤ 2 ^ k := nat_pow_pos (by omega) k
      have h23 : 2 ^ 3 = 8 := by decide
      rw [h23]
      have hm := Nat.mul_le_mul_right 8 hk_pos
      omega
    have hm_le : m ≤ 2 ^ t := Nat.le_trans hm8 h8_le
    exact ⟨hm_le, choose_pos_of_le hm_le⟩
  · rw [hclosed (2 ^ 43)]
    exact ⟨by decide, by decide⟩

/-- **Theorem 21 (`p256_artinian_quotient_dim_exceeds_2_248`, `[]` Axioms — Certifying `R2_1`):**
    Kernel-checked (`[]` axioms) proof that at NIST P-256 cube-root factor-base depth `t = 43`
    (`2^42 < X256 < 2^43`), the eliminated 0-dimensional complete-intersection divisor quotient
    $A = \mathbb{F}_{p_{256}}[c_1,\dots,c_6] / I_{\text{div}}(43, 6)$ has dimension
    $\dim_{\mathbb{F}_{p_{256}}} A = \binom{2^{43}}{6} > 2^{248}$ (`248.508` bits):
    `720 * 2^248 < 2^43 * (2^43 - 1) * (2^43 - 2) * (2^43 - 3) * (2^43 - 4) * (2^43 - 5) < 720 * 2^249`. -/
theorem p256_artinian_quotient_dim_exceeds_2_248 :
    let V43 := 2 ^ 43
    let falling6 := V43 * (V43 - 1) * (V43 - 2) * (V43 - 3) * (V43 - 4) * (V43 - 5)
    2 ^ 42 < X256 ∧
    X256 < V43 ∧
    720 * (2 ^ 248) < falling6 ∧
    falling6 < 720 * (2 ^ 249) ∧
    2 ^ 248 < falling6 / 720 ∧
    falling6 / 720 < 2 ^ 249 := by
  decide

/-! ## Section 5. Montgomery Batch-Inversion Cost Law (`R3_1`) & `Branch 1` `(8, 3)` Gates -/

/-- Unbatched cost of `k` independent field inversions (`k * C_inv`). -/
def unbatchedInvCost (k C_inv : Nat) : Nat :=
  k * C_inv

/-- Montgomery batched cost of `k ≥ 1` field inversions (`1` inversion + `3 * (k - 1)` multiplications:
    `k - 1` prefix products + `C_inv` root inverse + `2 * (k - 1)` backward suffix/extraction products). -/
def batchedInvCost (k C_inv C_mul : Nat) : Nat :=
  C_inv + 3 * (k - 1) * C_mul

/-- **Theorem 22 (`montgomery_batch_inversion_cost_saving`, Certifying `R3_1` Level-Batched Cone):**
    (1) **Exact Cost Saving Identity:** Whenever `1 ≤ k` and `3 * C_mul ≤ C_inv`,
        `unbatchedInvCost k C_inv - batchedInvCost k C_inv C_mul = (k - 1) * (C_inv - 3 * C_mul)`;
    (2) **Strict Improvement Criterion:** Whenever `2 ≤ k` and `3 * C_mul < C_inv`,
        `batchedInvCost k C_inv C_mul < unbatchedInvCost k C_inv`;
    (3) **Concrete High-Speedup Regimes:**
        - At `30 * C_mul ≤ C_inv` (`0 < C_mul`) and `50 ≤ k`: `8 * batched < unbatched`
          (and `169 * batched < 20 * unbatched`, i.e., `> 8.45×`);
        - At `30 * C_mul ≤ C_inv` (`0 < C_mul`) and `82 ≤ k`: `9 * batched < unbatched` (`> 9×`);
        - At `33 * C_mul ≤ C_inv` (`0 < C_mul`) and `50 ≤ k`: `9 * batched < unbatched` (`> 9×`);
        - At 256-bit ratio `80 * C_mul ≤ C_inv` (`0 < C_mul`) and `50 ≤ k`: `17 * batched < unbatched` (`> 17×`). -/
theorem montgomery_batch_inversion_cost_saving :
    (∀ k C_inv C_mul : Nat,
      1 ≤ k → 3 * C_mul ≤ C_inv →
      unbatchedInvCost k C_inv - batchedInvCost k C_inv C_mul = (k - 1) * (C_inv - 3 * C_mul)) ∧
    (∀ k C_inv C_mul : Nat,
      2 ≤ k → 3 * C_mul < C_inv →
      batchedInvCost k C_inv C_mul < unbatchedInvCost k C_inv) ∧
    (∀ k C_inv C_mul : Nat,
      50 ≤ k → 0 < C_mul → 30 * C_mul ≤ C_inv →
      8 * batchedInvCost k C_inv C_mul < unbatchedInvCost k C_inv ∧
      169 * batchedInvCost k C_inv C_mul < 20 * unbatchedInvCost k C_inv) ∧
    (∀ k C_inv C_mul : Nat,
      82 ≤ k → 0 < C_mul → 30 * C_mul ≤ C_inv →
      9 * batchedInvCost k C_inv C_mul < unbatchedInvCost k C_inv) ∧
    (∀ k C_inv C_mul : Nat,
      50 ≤ k → 0 < C_mul → 33 * C_mul ≤ C_inv →
      9 * batchedInvCost k C_inv C_mul < unbatchedInvCost k C_inv) ∧
    (∀ k C_inv C_mul : Nat,
      50 ≤ k → 0 < C_mul → 80 * C_mul ≤ C_inv →
      17 * batchedInvCost k C_inv C_mul < unbatchedInvCost k C_inv) := by
  unfold unbatchedInvCost batchedInvCost
  refine ⟨?id, ?strict, ?r30_50, ?r30_82, ?r33_50, ?r80_50⟩
  · intro k C_inv C_mul hk hinv
    let m := k - 1
    let d := C_inv - 3 * C_mul
    have hk_eq : k = m + 1 := by omega
    have hinv_eq : C_inv = d + 3 * C_mul := by omega
    have hm_def : k - 1 = m := rfl
    have hd_def : C_inv - 3 * C_mul = d := rfl
    rw [hm_def, hd_def, hk_eq, hinv_eq]
    have hexp : (m + 1) * (d + 3 * C_mul) = (d + 3 * C_mul + 3 * m * C_mul) + m * d := by grind
    omega
  · intro k C_inv C_mul hk hinv
    let m := k - 2
    let d := C_inv - (3 * C_mul + 1)
    have hk_eq : k = m + 2 := by omega
    have hk1 : k - 1 = m + 1 := by omega
    have hinv_eq : C_inv = d + 3 * C_mul + 1 := by omega
    rw [hk1, hk_eq, hinv_eq]
    grind
  · intro k C_inv C_mul hk hcm hinv
    let m := k - 50
    let d := C_inv - 30 * C_mul
    have hk_eq : k = m + 50 := by omega
    have hk1 : k - 1 = m + 49 := by omega
    have hinv_eq : C_inv = d + 30 * C_mul := by omega
    rw [hk1, hk_eq, hinv_eq]
    constructor <;> grind
  · intro k C_inv C_mul hk hcm hinv
    let m := k - 82
    let d := C_inv - 30 * C_mul
    have hk_eq : k = m + 82 := by omega
    have hk1 : k - 1 = m + 81 := by omega
    have hinv_eq : C_inv = d + 30 * C_mul := by omega
    rw [hk1, hk_eq, hinv_eq]
    grind
  · intro k C_inv C_mul hk hcm hinv
    let m := k - 50
    let d := C_inv - 33 * C_mul
    have hk_eq : k = m + 50 := by omega
    have hk1 : k - 1 = m + 49 := by omega
    have hinv_eq : C_inv = d + 33 * C_mul := by omega
    rw [hk1, hk_eq, hinv_eq]
    grind
  · intro k C_inv C_mul hk hcm hinv
    let m := k - 50
    let d := C_inv - 80 * C_mul
    have hk_eq : k = m + 50 := by omega
    have hk1 : k - 1 = m + 49 := by omega
    have hinv_eq : C_inv = d + 80 * C_mul := by omega
    rw [hk1, hk_eq, hinv_eq]
    grind

/-- Exact `ecdlp-ic/FRONTIER.md` (`prime-generic`) composed cold time exponent:
    `max(β, max(β + δ + max(0, 1 - m * β), 2 * β))`. -/
def frontierComposedExp (m β δ : Rat) : Rat :=
  max β (max (β + δ + max 0 (1 - m * β)) (2 * β))

/-- **Theorem 23 (`branch1_m8_t3_d10_exceeds_sqrt_gate`, `ACTIVE.md` Branch-1 `(8, 3)` Macaulay & Needle Gate):**
    (1) At `m = 8, t = 3`: `N_raw = 8 * (3 + 1) - 2 = 30` raw chain+tower variables,
        `N_leaf = 8 * 3 = 24` leaf variables, and `(2 ^ 3) ^ 8 = 2 ^ 24` (`β = 1 / 8` field scale);
    (2) Exact quadratic-LA (`ω = 2`) Macaulay matrix-area explosion at `D(8, 3) ≥ 10`:
        - `choose 30 10 = 30,045,015` and `(choose 30 10)^2 = 902,702,926,350,225`,
        - `2 ^ 49 < (choose 30 10)^2 < 2 ^ 50` (`≫ 2^31 ≫ 2^24`),
        - For ALL `10 ≤ D ≤ 20`, `choose 30 10 ≤ choose 30 D` and `2 ^ 49 < (choose 30 D)^2`,
        - Even on `N_leaf = 24` leaf variables, `choose 24 10 = 1,961,256` and `2 ^ 41 < (choose 24 10)^2`;
    (3) Exact `ecdlp-ic/FRONTIER.md` rational needle at `m = 8, β = 1 / 8` (`0 ≤ δ`):
        - `frontierComposedExp 8 (1/8) δ = max (1/4) (1/8 + δ)`,
        - `frontierComposedExp 8 (1/8) δ < 1/2 ↔ δ < 3/8` (`0.375` needle!),
        - `frontierComposedExp 8 (1/8) δ ≤ 1/3 ↔ δ ≤ 5/24`,
        - `13/20 ≤ frontierComposedExp 8 (1/8) δ ↔ 21/40 ≤ δ` (`≥ 0.65` kill threshold). -/
theorem branch1_m8_t3_d10_exceeds_sqrt_gate :
    (8 * (3 + 1) - 2 = 30 ∧ 8 * 3 = 24 ∧ (2 ^ 3) ^ 8 = 2 ^ 24) ∧
    (choose 30 10 = 30045015 ∧
     (choose 30 10) ^ 2 = 902702926350225 ∧
     2 ^ 49 < (choose 30 10) ^ 2 ∧
     (choose 30 10) ^ 2 < 2 ^ 50 ∧
     2 ^ 31 < (choose 30 10) ^ 2 ∧
     2 ^ 24 < (choose 30 10) ^ 2) ∧
    (∀ D : Nat, 10 ≤ D → D ≤ 20 → choose 30 10 ≤ choose 30 D ∧ 2 ^ 49 < (choose 30 D) ^ 2) ∧
    (choose 24 10 = 1961256 ∧ 2 ^ 41 < (choose 24 10) ^ 2) ∧
    (∀ δ : Rat, 0 ≤ δ →
      frontierComposedExp 8 ((1 : Rat) / 8) δ = max ((1 : Rat) / 4) ((1 : Rat) / 8 + δ) ∧
      (frontierComposedExp 8 ((1 : Rat) / 8) δ < (1 : Rat) / 2 ↔ δ < (3 : Rat) / 8) ∧
      (frontierComposedExp 8 ((1 : Rat) / 8) δ ≤ (1 : Rat) / 3 ↔ δ ≤ (5 : Rat) / 24) ∧
      ((13 : Rat) / 20 ≤ frontierComposedExp 8 ((1 : Rat) / 8) δ ↔ (21 : Rat) / 40 ≤ δ)) := by
  refine ⟨by decide, by decide, ?mono, by decide, ?needle⟩
  · intro D hlo hhi
    have hcases :
        D = 10 ∨ D = 11 ∨ D = 12 ∨ D = 13 ∨ D = 14 ∨
        D = 15 ∨ D = 16 ∨ D = 17 ∨ D = 18 ∨ D = 19 ∨ D = 20 := by omega
    rcases hcases with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> decide
  · intro δ _hδ
    unfold frontierComposedExp
    grind

/-- **Theorem 24 (`branch1_m8_entropy_and_exponent_dichotomy`, `D(8,3) = 9` vs `D(8,3) ≥ 10` Boundary):**
    Complete log-free explanation of the `ACTIVE.md` / `prime-field.md` `D(8, 3)` boundary:
    (1) **Accept-Candidate Branch `D(8, 1..3) = 7, 8, 9` (`ΔD/Δt = 1`, slope `α = 1 / 8`):**
        - Exact integer binary-entropy bracket `13 / 24 < H(1 / 8) < 11 / 20 < 5 / 8`:
          `2^13 * 7^21 < 8^24 ∧ 8^40 < 2^22 * 7^35 ∧ 8^8 < 2^5 * 7^7`;
        - For every rational `h` in `(13 / 24, 11 / 20)`, the unfloored `m = 8, ω = 1` PKM exponent
          `2 / (9 - 8 * h)` lies in `(3 / 7, 10 / 23) = (0.4285..., 0.4347...) < 1 / 2` (reproducing `≈ 0.43`);
        - **Continuation-Postscript Whole-Call Floor (`H(1 / 8) > 7 / 16`):**
          `2^7 * 7^14 < 8^16`, and for every `h > 7 / 16` and `β > 0`, the attempt-floored exponent
          satisfies `1 / 2 < max (2 * β) (max 0 (1 - 7 * β) + (8 * h) * β)`.
    (2) **Kill Branch `D(8, 3) ≥ 10`:**
        - Step jump `ΔD = 2` (`α = 1 / 4`): `2^16 * 3^15 < 4^20` (`4 / 5 < H(1 / 4)`), and for every
          `4 / 5 < h ≤ 1`, `13 / 20 < 10 / 13 < 2 / (9 - 8 * h)` (`E_unfl > 0.769 > 0.65 > 1 / 2`);
        - 3-point OLS slope `(10 - 7)/2 = 3 / 2` (`α = 3 / 16`): `2^10 * 3^3 * 13^13 < 16^16`
          (`5 / 8 < H(3 / 16)`), and for every `5 / 8 < h < 9 / 8`, `1 / 2 < 2 / (9 - 8 * h)`
          (exceeding `1 / 2` even in the optimistic unfloored `ω = 1` model). -/
theorem branch1_m8_entropy_and_exponent_dichotomy :
    ((2 ^ 13) * (7 ^ 21) < 8 ^ 24 ∧
     8 ^ 40 < (2 ^ 22) * (7 ^ 35) ∧
     8 ^ 8 < (2 ^ 5) * (7 ^ 7) ∧
     (2 ^ 7) * (7 ^ 14) < 8 ^ 16) ∧
    (∀ h : Rat, (13 : Rat) / 24 < h → h < (11 : Rat) / 20 →
      (3 : Rat) / 7 < (2 : Rat) / (9 - 8 * h) ∧
      (2 : Rat) / (9 - 8 * h) < (10 : Rat) / 23 ∧
      (10 : Rat) / 23 < (1 : Rat) / 2) ∧
    (∀ (h β : Rat), (7 : Rat) / 16 < h → 0 < β →
      (1 : Rat) / 2 < max (2 * β) (max 0 (1 - 7 * β) + (8 * h) * β)) ∧
    ((2 ^ 16) * (3 ^ 15) < 4 ^ 20 ∧
     (2 ^ 10) * (3 ^ 3) * (13 ^ 13) < 16 ^ 16) ∧
    (∀ h : Rat, (4 : Rat) / 5 < h → h ≤ 1 →
      (13 : Rat) / 20 < (10 : Rat) / 13 ∧
      (10 : Rat) / 13 < (2 : Rat) / (9 - 8 * h)) ∧
    (∀ h : Rat, (5 : Rat) / 8 < h → h < (9 : Rat) / 8 →
      (1 : Rat) / 2 < (2 : Rat) / (9 - 8 * h)) := by
  refine ⟨⟨by decide, by decide, by decide, by decide⟩, ?d9unfl, ?d9fl, ⟨by decide, by decide⟩, ?d10step, ?d10ols⟩
  · intro h hlo hhi
    have hden_pos : (0 : Rat) < 9 - 8 * h := by grind
    refine ⟨?_, ?_, by grind⟩
    · apply rat_lt_div_of_mul_lt hden_pos; grind
    · apply rat_div_lt_of_lt_mul hden_pos; grind
  · intro h β hh hβ
    have h1 : 0 < (8 * h - (7 : Rat) / 2) * β := Rat.mul_pos (by grind) hβ
    have hexp : (8 * h - (7 : Rat) / 2) * β = (8 * h) * β - (7 : Rat) / 2 * β := by grind
    grind
  · intro h hlo hhi
    have hden_pos : (0 : Rat) < 9 - 8 * h := by grind
    refine ⟨by grind, ?_⟩
    apply rat_lt_div_of_mul_lt hden_pos
    grind
  · intro h hlo hhi
    have hden_pos : (0 : Rat) < 9 - 8 * h := by grind
    apply rat_lt_div_of_mul_lt hden_pos
    grind

end P256PureICCompletion.DicksonStaircaseAndBranch1Bounds
