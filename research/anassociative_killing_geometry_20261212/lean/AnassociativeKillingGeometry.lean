/-
  AnassociativeKillingGeometry.lean
  Machine-checked Lean 4.35.0 formalization (0 external dependencies, 0 sorry, 0 native_decide)
  of the foundational theorems of Anassociative Killing Geometry (2D Chiral Defect Algebras):
    1. Canonical trace, chirality, seed-closure, and iso-determinantal axioms
    2. Rank-1 symplectic commutator defect [u, w]_★ ∈ K e₀
    3. Killing–Symplectic determinant balance ⇔ short Weierstrass cubic Y² = X³ + aX + b
    4. Opposite-algebra inversion isomorphism (A_{(X,Y)})^{op} ≅ A_{(X,-Y)}
    5. 2-torsion anti-self-duality (Y = 0 ⇒ A_{(X,0)}^{op} ≅ A_{(X,0)})
    6. Exact coincidence of the 1D subalgebra cubic and 3-power-associative horizon cubic
    7. Cubic self-associator conservation along collinear point triples P + Q + R = O
    8. Symplectic–Killing Clifford spin-sphere S_P ∈ sl₂ and (2 S_P)² = 4 b I₂
    9. Clifford spin-sphere chord-addition determinant law -det(2 S_P - 2 S_Q) = 4(X₁ - X₂)² X_{P+Q}
   10. Exact gl₂-coboundary generator identity d¹(E_{r,c}) = R_{2r+c}(X, Y)
   11. Universal trace-chirality gauge anomaly orthogonality Im(d¹_P) ⊂ W₇ ⊂ K⁸
   12. Universal involution Θ² = id, W₇-invariance, and Θ-equivariance on coboundary planes
   13. Triple-plane Grassmannian collinearity witness v_{P,Q} ∈ Π_P ∩ Π_Q ∩ Π_R
   14. Dual associative-horizon discriminant curve Δ_hor = -16(11 X³ + 27 a X + 27 b)
-/

namespace AnassociativeKillingGeometry

/-- A 2-vector over Int. -/
abbrev Vec2 := Int × Int

/-- A 2x2 matrix over Int ((m00, m01), (m10, m11)). -/
abbrev Mat2 := (Int × Int) × (Int × Int)

/-- An 8-vector over Int representing Hom(V ⊗ V, V) in basis (e_i ★ e_j)_k. -/
structure Vec8 where
  c000 : Int
  c001 : Int
  c010 : Int
  c011 : Int
  c100 : Int
  c101 : Int
  c110 : Int
  c111 : Int
  deriving DecidableEq, Repr

def vec2Sub (u w : Vec2) : Vec2 := (u.1 - w.1, u.2 - w.2)
def vec2Scale (s : Int) (u : Vec2) : Vec2 := (s * u.1, s * u.2)
def vec2Det (u w : Vec2) : Int := u.1 * w.2 - u.2 * w.1

def matTr (M : Mat2) : Int := M.1.1 + M.2.2
def matDet (M : Mat2) : Int := M.1.1 * M.2.2 - M.1.2 * M.2.1

def matMul (A B : Mat2) : Mat2 :=
  ((A.1.1 * B.1.1 + A.1.2 * B.2.1, A.1.1 * B.1.2 + A.1.2 * B.2.2),
   (A.2.1 * B.1.1 + A.2.2 * B.2.1, A.2.1 * B.1.2 + A.2.2 * B.2.2))

def matSub (A B : Mat2) : Mat2 :=
  ((A.1.1 - B.1.1, A.1.2 - B.1.2), (A.2.1 - B.2.1, A.2.2 - B.2.2))

/-- 2-scaled multiplication u ★₂ w := 2 (u ★ w) of the Chiral Defect Algebra A_{(X,Y)}
    in canonical frame (e₀, v_χ):
      e₀ ★₂ e₀ = (0, Y),  e₀ ★₂ v_χ = (2, X),  v_χ ★₂ e₀ = (-2, X),  v_χ ★₂ v_χ = (2, 0). -/
def mul2 (X Y : Int) (u w : Vec2) : Vec2 :=
  ( 2 * u.1 * w.2 - 2 * u.2 * w.1 + 2 * u.2 * w.2,
    Y * u.1 * w.1 + X * u.1 * w.2 + X * u.2 * w.1 )

/-- Opposite 2-scaled multiplication u ★₂^{op} w := w ★₂ u. -/
def mul2Op (X Y : Int) (u w : Vec2) : Vec2 := mul2 X Y w u

/-- Left multiplication matrix L₂(u) for ★₂. -/
def L2 (X Y : Int) (u : Vec2) : Mat2 :=
  let c0 := mul2 X Y u (1, 0)
  let c1 := mul2 X Y u (0, 1)
  ((c0.1, c1.1), (c0.2, c1.2))

/-- Right multiplication matrix R₂(u) for ★₂. -/
def R2 (X Y : Int) (u : Vec2) : Mat2 :=
  let c0 := mul2 X Y (1, 0) u
  let c1 := mul2 X Y (0, 1) u
  ((c0.1, c1.1), (c0.2, c1.2))

/-- Unscaled symmetrized operator S₂(u) := L_u + R_u = (L₂(u) + R₂(u)) / 2 over Int. -/
def symOp2 (X Y : Int) (u : Vec2) : Mat2 :=
  ((0, 2 * u.2), (Y * u.1 + X * u.2, X * u.1))

def e0 : Vec2 := (1, 0)
def vChi : Vec2 := (0, 1)
def tauVec (u : Vec2) : Vec2 := (u.1, -u.2)

/-- 4-scaled deformed Killing matrix 4 K_a(X, Y) in canonical frame (e₀, v_χ). -/
def killing4 (a X Y : Int) : Mat2 :=
  let s0 := symOp2 X Y e0
  let s1 := symOp2 X Y vChi
  ((matTr (matMul s0 s0) + a, matTr (matMul s0 s1)),
   (matTr (matMul s1 s0),     matTr (matMul s1 s1)))

/-- 2-scaled symplectic chirality matrix 2 Ω in canonical frame (e₀, v_χ). -/
def omega2 : Mat2 := ((0, -1), (1, 0))

/-- 2-scaled Symplectic–Killing Clifford operator 2 S_P := (2 Ω)⁻¹ (4 K_a). -/
def clifford2 (a X Y : Int) : Mat2 :=
  let K := killing4 a X Y
  ((K.2.1, K.2.2), (-K.1.1, -K.1.2))

/-! ### Theorem 1: Canonical Trace, Chirality, Seed-Closure, and Iso-Determinantal Axioms -/
theorem trace_chirality_canonical (X Y : Int) :
    matTr (L2 X Y e0) - matTr (R2 X Y e0) = 0 ∧
    matTr (L2 X Y vChi) - matTr (R2 X Y vChi) = -4 ∧
    matTr (L2 X Y vChi) + matTr (R2 X Y vChi) = 0 ∧
    matTr (L2 X Y e0) + matTr (R2 X Y e0) = 2 * X ∧
    matDet (L2 X Y vChi) = matDet (R2 X Y vChi) ∧
    mul2 X Y vChi vChi = vec2Scale 2 e0 := by
  unfold matTr matDet L2 R2 mul2 e0 vChi vec2Scale
  dsimp
  grind

/-! ### Theorem 2: Rank-1 Symplectic Commutator Defect -/
theorem commutator_chiral_defect (X Y : Int) (u w : Vec2) :
    vec2Sub (mul2 X Y u w) (mul2 X Y w u) = vec2Scale (4 * vec2Det u w) e0 := by
  rcases u with ⟨u1, u2⟩
  rcases w with ⟨w1, w2⟩
  unfold vec2Sub mul2 vec2Scale vec2Det e0
  dsimp
  ext <;> grind

/-! ### Theorem 3: Killing–Symplectic Determinant Balance ⇔ Short Weierstrass Cubic -/
theorem killing_symplectic_weierstrass_locus (a b X Y : Int) :
    matDet (killing4 a X Y) + 4 * b * matDet omega2 = 4 * (X * X * X + a * X + b - Y * Y) := by
  unfold killing4 omega2 symOp2 matDet matTr matMul e0 vChi
  dsimp
  grind

/-! ### Theorem 4: Opposite-Algebra Group-Inversion Isomorphism (A_P)^{op} ≅ A_{-P} -/
theorem opposite_algebra_inversion (X Y : Int) (u w : Vec2) :
    tauVec (mul2Op X Y u w) = mul2 X (-Y) (tauVec u) (tauVec w) := by
  rcases u with ⟨u1, u2⟩
  rcases w with ⟨w1, w2⟩
  unfold tauVec mul2Op mul2
  dsimp
  ext <;> grind

/-! ### Theorem 5: 2-Torsion Anti-Self-Duality (Y = 0 ⇒ A_P^{op} ≅ A_P) -/
theorem two_torsion_anti_self_dual (X : Int) (u w : Vec2) :
    tauVec (mul2Op X 0 u w) = mul2 X 0 (tauVec u) (tauVec w) := by
  simpa using opposite_algebra_inversion X 0 u w

/-! ### Theorem 6: Coincidence of 1D Subalgebra Cubic and 3-Power-Associative Horizon Cubic -/
def assoc2 (X Y : Int) (u : Vec2) : Vec2 :=
  vec2Sub (mul2 X Y (mul2 X Y u u) u) (mul2 X Y u (mul2 X Y u u))

theorem subalgebra_associator_coincidence (X Y t : Int) :
    let u : Vec2 := (2, t)
    vec2Det u (mul2 X Y u u) = -2 * (t * t * t - 4 * X * t - 4 * Y) ∧
    assoc2 X Y u = vec2Scale (8 * (t * t * t - 4 * X * t - 4 * Y)) e0 := by
  dsimp
  unfold assoc2 vec2Det vec2Sub mul2 vec2Scale e0
  dsimp
  constructor
  · grind
  · ext <;> grind

/-! ### Theorem 7: Cubic Self-Associator Conservation Along Collinear Triples -/
theorem collinear_associator_conservation
    (X1 Y1 X2 Y2 X3 Y3 lam nu : Int)
    (h1 : Y1 = lam * X1 + nu)
    (h2 : Y2 = lam * X2 + nu)
    (h3 : Y3 = lam * X3 + nu) :
    let uL : Vec2 := (2, -lam)
    let alpha := -8 * (lam * lam * lam + 4 * nu)
    assoc2 X1 Y1 uL = vec2Scale alpha e0 ∧
    assoc2 X2 Y2 uL = vec2Scale alpha e0 ∧
    assoc2 X3 Y3 uL = vec2Scale alpha e0 := by
  dsimp
  unfold assoc2 vec2Sub mul2 vec2Scale e0
  dsimp
  refine ⟨?_, ?_, ?_⟩
  · ext <;> grind
  · ext <;> grind
  · ext <;> grind

/-! ### Theorem 8: Symplectic–Killing Clifford Spin-Sphere (S_P ∈ sl₂, (2 S_P)² = 4 b I₂) -/
theorem clifford_spin_sphere (a b X Y : Int) (hCurve : Y * Y = X * X * X + a * X + b) :
    let S := clifford2 a X Y
    matTr S = 0 ∧ matMul S S = ((4 * b, 0), (0, 4 * b)) := by
  dsimp
  unfold clifford2 killing4 symOp2 matTr matMul e0 vChi
  dsimp
  constructor
  · grind
  · ext <;> dsimp <;> grind

/-! ### Theorem 9: Clifford Spin-Sphere Chord-Addition Determinant Law -/
theorem clifford_chord_addition_law
    (a b X1 Y1 X2 Y2 X3 : Int)
    (_hC1 : Y1 * Y1 = X1 * X1 * X1 + a * X1 + b)
    (_hC2 : Y2 * Y2 = X2 * X2 * X2 + a * X2 + b)
    (hChord : (X1 - X2) * (X1 - X2) * (X1 + X2 + X3) = (Y1 - Y2) * (Y1 - Y2)) :
    -matDet (matSub (clifford2 a X1 Y1) (clifford2 a X2 Y2)) =
      4 * (X1 - X2) * (X1 - X2) * X3 := by
  unfold clifford2 killing4 symOp2 matDet matSub matTr matMul e0 vChi
  dsimp
  grind

/-! ### Theorem 10: Exact gl₂-Coboundary Generator Evaluation in Hom(V ⊗ V, V) ≅ Int⁸ -/
def applyMat (M : Mat2) (u : Vec2) : Vec2 :=
  (M.1.1 * u.1 + M.1.2 * u.2, M.2.1 * u.1 + M.2.2 * u.2)

/-- 2-scaled magma 1-coboundary (d¹₂ M)(u, w) := 2 M(u ★ w) - (M u) ★₂ w - u ★₂ (M w),
    evaluated on the 4 basis pairs (e₀,e₀), (e₀,v_χ), (v_χ,e₀), (v_χ,v_χ). -/
def coboundary2 (X Y : Int) (M : Mat2) : Vec8 :=
  let cell (u w : Vec2) : Vec2 :=
    vec2Sub (vec2Sub (applyMat M (mul2 X Y u w)) (mul2 X Y (applyMat M u) w))
            (mul2 X Y u (applyMat M w))
  let p00 := cell e0 e0
  let p01 := cell e0 vChi
  let p10 := cell vChi e0
  let p11 := cell vChi vChi
  { c000 := p00.1, c001 := p00.2,
    c010 := p01.1, c011 := p01.2,
    c100 := p10.1, c101 := p10.2,
    c110 := p11.1, c111 := p11.2 }

def E00 : Mat2 := ((1, 0), (0, 0))
def E01 : Mat2 := ((0, 1), (0, 0))
def E10 : Mat2 := ((0, 0), (1, 0))
def E11 : Mat2 := ((0, 0), (0, 1))

theorem coboundary_generators_explicit (X Y : Int) :
    coboundary2 X Y E00 = ⟨0, -2 * Y, 0, -X, 0, -X, 2, 0⟩ ∧
    coboundary2 X Y E01 = ⟨Y, 0, X, -Y, X, -Y, 0, -2 * X⟩ ∧
    coboundary2 X Y E10 = ⟨0, -2 * X, -2, 2, -2, -2, 0, 2⟩ ∧
    coboundary2 X Y E11 = ⟨0, Y, -2, 0, 2, 0, -4, 0⟩ := by
  unfold coboundary2 applyMat vec2Sub mul2 e0 vChi E00 E01 E10 E11
  dsimp
  refine ⟨?_, ?_, ?_, ?_⟩ <;> congr 1 <;> grind

/-! ### Theorem 11: Universal Trace-Chirality Gauge Anomaly Hyperplane W₇ ⊂ Int⁸ -/
def anomalyFunctional (v : Vec8) : Int :=
  2 * v.c010 + v.c011 + 2 * v.c100 - v.c101 + 2 * v.c111

theorem universal_gauge_anomaly_vanishes (X Y : Int) (M : Mat2) :
    anomalyFunctional (coboundary2 X Y M) = 0 := by
  rcases M with ⟨⟨m00, m01⟩, ⟨m10, m11⟩⟩
  unfold anomalyFunctional coboundary2 applyMat vec2Sub mul2 e0 vChi
  dsimp
  grind

/-! ### Theorem 12: Universal Involution Θ on Int⁸ (Θ² = id, W₇-Stability, Coboundary Equivariance) -/
def theta8 (v : Vec8) : Vec8 :=
  { c000 :=  v.c000,
    c001 := -v.c001,
    c010 := -v.c100,
    c011 :=  v.c101,
    c100 := -v.c010,
    c101 :=  v.c011,
    c110 :=  v.c110,
    c111 := -v.c111 }

def conjTauMat (M : Mat2) : Mat2 :=
  ((M.1.1, -M.1.2), (-M.2.1, M.2.2))

theorem theta8_involution_and_equivariance (X Y : Int) (v : Vec8) (M : Mat2) :
    theta8 (theta8 v) = v ∧
    anomalyFunctional (theta8 v) = -anomalyFunctional v ∧
    theta8 (coboundary2 X Y M) = coboundary2 X (-Y) (conjTauMat M) := by
  rcases v with ⟨c0, c1, c2, c3, c4, c5, c6, c7⟩
  rcases M with ⟨⟨m00, m01⟩, ⟨m10, m11⟩⟩
  unfold theta8 anomalyFunctional coboundary2 conjTauMat applyMat vec2Sub mul2 e0 vChi
  dsimp
  refine ⟨?_, ?_, ?_⟩
  · congr 1 <;> grind
  · grind
  · congr 1 <;> grind

/-! ### Theorem 13: Grassmannian Gr(4, W₇) Collinear Triple Intersection Witness -/
def chordCoboundaryWitness (lam nu : Int) : Vec8 :=
  ⟨0, 2 * nu, -4 - 2 * lam, 2 * lam, 4 - 2 * lam, -2 * lam, -8, 2 * lam⟩

theorem grassmannian_collinear_triple_witness
    (X Y lam nu : Int) (hLine : Y = lam * X + nu) :
    coboundary2 X Y ((0, 0), (lam, 2)) = chordCoboundaryWitness lam nu := by
  unfold coboundary2 chordCoboundaryWitness applyMat vec2Sub mul2 e0 vChi
  dsimp
  congr 1 <;> grind

/-! ### Theorem 14: Dual Associative-Horizon Discriminant Curve Δ_hor -/
/-- Discriminant -4 p³ - 27 q² of depressed cubic t³ + p t + q with p = -4 X, q = -4 Y. -/
def horizonCubicDiscriminant (X Y : Int) : Int :=
  -4 * (-4 * X) * (-4 * X) * (-4 * X) - 27 * (-4 * Y) * (-4 * Y)

theorem dual_horizon_discriminant_curve
    (a b X Y : Int) (hCurve : Y * Y = X * X * X + a * X + b) :
    horizonCubicDiscriminant X Y = -16 * (11 * X * X * X + 27 * a * X + 27 * b) := by
  unfold horizonCubicDiscriminant
  grind

end AnassociativeKillingGeometry
