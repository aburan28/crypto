//! # Endomorphism-invariant factor bases for index calculus.
//!
//! The binary Koblitz pipeline folds its factor base by the Frobenius:
//! a base closed under `π` needs one unknown per signed orbit, because
//! `log π(P) = λ_π · log P`.  The same identity holds for **any**
//! endomorphism `φ` of the curve — `φ` acts on the prime-order subgroup
//! as multiplication by an eigenvalue `λ_φ` — so a base closed under `φ`
//! folds the same way.  This module is that fold, written once over the
//! framework's [`CountedGroup`] so that every family below runs through
//! the same code and reports in the same unit:
//!
//! | type | example | `deg φ` | `ord_r(λ_φ)` | invariant base exists? |
//! |:--|:--|--:|:--|:--|
//! | A. automorphism | `j = 0`: `(x, y) ↦ (ζx, y)`; `j = 1728`: `(x, y) ↦ (−x, iy)`; negation | 1 | 3, 4, 2 | yes: any abscissa set closed under `x ↦ ζx` (`x ↦ −x`) |
//! | B. Frobenius-type | Koblitz `τ`; GLS `ψ = τ_u ∘ π_p ∘ τ_u⁻¹` on the twist over `F_{p²}`; `π_p` on a subfield curve over `F_{p³}` (`subfield_fp3`) | `p` | `n`; 4; 3 | yes: a `π`-stable subspace; the line `x ∈ u·s·F_p` (`gls_fp2`); the eigenline `x ∈ s^k·F_p` |
//! | A × B. composite | `ζ` and `ψ` on a `j = 0` twist over `F_{p²}`; `ι` and `ψ` on a `j = 1728` twist; `ζ` and `π` on a `j = 0` subfield curve | — | 12; 4; 3 | yes, and the fold is the **order of the subgroup of `(Z/rZ)^*` the eigenvalues generate**: 12 on the `j = 0` twist, but 4 on the `j = 1728` twist (`ι = ±ψ` on `⟨G⟩`) and 3 on the `j = 0` subfield curve (`ζ = π^{±1}` on `⟨G⟩`) |
//! | C. small-degree CM | `D = −7, −8`: degree 2 by Vélu; `1 + i` on `j = 1728`; `D = −11` and `√−3` on `j = 0`: degree 3 by Vélu | 2, 3 | large | **no** inside a prime-order subgroup (below) |
//!
//! ## The one fact the fold rests on, and its converse
//!
//! Let `F` be a factor base, `⟨G⟩` the subgroup of prime order `r`, `h`
//! the cofactor, and `φ` an endomorphism with `φ(P) = [λ]P` on `⟨G⟩`.
//! Every relation is written over `[h]P` (the relation loop multiplies
//! by `h`), and `[h]φ(P) = φ([h]P) = [λ][h]P`, so
//!
//! ```text
//!     log [h]φ(P) = λ · log [h]P          for every P ∈ F.
//! ```
//!
//! If `φ(F) ⊆ F` the unknowns of an orbit `{P, φP, φ²P, …}` are one
//! unknown times `1, λ, λ², …`, and the base has one column per orbit.
//! The orbit is finite exactly when `λ` has finite order modulo `r` on
//! the points of `F` that matter, i.e. when **`ord_r(λ)` is small**: an
//! automorphism of order `w` has `λ^w = 1`; the Frobenius of `E(F_{q^n})`
//! has `λ^n = 1`.  A degree-2 endomorphism such as the `D = −7` map has
//! `λ² − λ + 2 ≡ 0 (mod r)`, and `λ` then has order dividing `r − 1`
//! with no reason to be small; the orbit of any `[h]P ≠ O` under it has
//! `ord_r(λ)` points, so a `φ`-stable base inside `⟨G⟩` is either
//! nearly all of `⟨G⟩` or empty.  That is why type C gives no invariant
//! base, and the module *measures* it rather than asserting it:
//! [`eigenvalue_order`] reports `ord_r(λ)` and [`endomorphism_overlap`]
//! counts how many base points a type-C map keeps in the base.
//!
//! ## What is generic and what is not
//!
//! [`Endomorphism`] is the plug point: a name, a degree, the eigenvalue,
//! and the map on points.  [`fold_by_endomorphisms`] takes any list of
//! them, closes a seed set under the maps (or refuses a set that is not
//! closed), walks the orbits, checks that every two paths to one point
//! agree on the eigenvalue product, and returns a framework
//! [`FactorBase`] with one column per orbit.  It is the same function
//! for the prime-field automorphisms here, for the GLS map in
//! [`crate::cryptanalysis::gls_fp2`], and for whatever a later family
//! adds; the control (the same point set folded by negation alone) is
//! the same function with a shorter generator list.
//!
//! [`verify_endomorphism`] is what every constructor's output goes
//! through before it is used: the map sends points to points, is
//! additive, and acts as `[λ]` on `⟨G⟩`.  A constructor that gets a
//! formula wrong is caught here, not in a wrong logarithm three stages
//! later.
//!
//! ## What this module claims
//!
//! The fold is exact: a run over a folded base recovers the planted
//! logarithm or reports that it did not, and its column count is the
//! orbit count.  The instance generators produce curves whose group
//! order is certified on random points against the CM candidate orders
//! (Cornacchia), never assumed.
//!
//! ## What it does not claim
//!
//! Nothing about speed.  A fold by an automorphism group of order `w`
//! divides the columns by `w/2` against the negation fold, and the
//! relation count moves with its floor — the `j = 0` quotient of
//! `RESEARCH_GLV_INDEX_CALCULUS.md` measured exactly that (`3.0×`,
//! class *engineering*).  Rho takes the same `√w`.  The evaluation plan
//! (`RESEARCH_GLV_INVARIANT_FACTOR_BASES.md`) states the boundaries.
//!
//! Companion to `research/notes/index-calculus/RESEARCH_GLV_INVARIANT_FACTOR_BASES.md`.

use std::collections::VecDeque;

use rand::rngs::StdRng;
use rand::{Rng, RngCore, SeedableRng};
use serde::Serialize;

use crate::cryptanalysis::ic_boundary::{
    CountedGroup, FactorBase, GroupOps, PrimeCurve, PrimeInstance, PrimePoint,
};
use crate::cryptanalysis::residual_walk::{inv_mod, is_prime_u64, pow_mod, sqrt_mod};

// ── Arithmetic modulo a word-sized modulus ─────────────────────────

/// `a·b mod m` without overflow, `m < 2^63`.
pub fn mulm(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}
pub fn addm(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}
pub fn subm(a: u64, b: u64, m: u64) -> u64 {
    addm(a % m, m - b % m, m)
}
fn negm(a: u64, m: u64) -> u64 {
    subm(0, a, m)
}

/// The multiplicative order of `lambda` modulo the prime `r`, by
/// factoring `r − 1` with trial division.  `r < 2^62`.
pub fn eigenvalue_order(lambda: u64, r: u64) -> u64 {
    assert!(r > 1 && !lambda.is_multiple_of(r), "order of a non-unit");
    let lambda = lambda % r;
    let mut order = r - 1;
    let mut n = r - 1;
    let mut f = 2u64;
    let mut primes = Vec::new();
    while f * f <= n {
        if n.is_multiple_of(f) {
            primes.push(f);
            while n.is_multiple_of(f) {
                n /= f;
            }
        }
        f += if f == 2 { 1 } else { 2 };
    }
    if n > 1 {
        primes.push(n);
    }
    for q in primes {
        while order.is_multiple_of(q) && pow_mod(lambda, order / q, r) == 1 {
            order /= q;
        }
    }
    order
}

/// Trial-division factorisation, `n < 2^62`, small enough for the
/// instance generators (which need the largest prime factor of a group
/// order of at most about `2^40`).
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut f = 2u64;
    while f * f <= n {
        if n.is_multiple_of(f) {
            let mut e = 0;
            while n.is_multiple_of(f) {
                n /= f;
                e += 1;
            }
            out.push((f, e));
        }
        f += if f == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

// ── The plug point ─────────────────────────────────────────────────

/// An endomorphism of the curve as the fold sees it: the map on points
/// and the scalar it acts as on the prime-order subgroup.
///
/// `eigenvalue` must satisfy `apply(G) = [eigenvalue]G`; the fold also
/// uses it on points outside `⟨G⟩`, which is sound because relations
/// are written over `[h]P` and `φ` commutes with `[h]`.
/// [`verify_endomorphism`] checks the contract on random points.
pub trait Endomorphism<G: CountedGroup> {
    fn name(&self) -> String;
    /// The degree of the map: 1 for an automorphism, `p` for a
    /// Frobenius-type map, 2 or 3 for the small CM endomorphisms.
    fn degree(&self) -> u64;
    /// `λ` modulo `r` with `φ(P) = [λ]P` for `P ∈ ⟨G⟩`.
    fn eigenvalue(&self) -> u64;
    fn apply(&self, g: &G, p: G::Elt) -> G::Elt;
}

/// `P ↦ −P`, eigenvalue `r − 1`.  Every base is folded by it; it is a
/// generator like any other so that the control base (negation alone)
/// and the folded base (negation plus the family's maps) are the same
/// call with different generator lists.
#[derive(Clone, Copy, Debug)]
pub struct Negation {
    pub r: u64,
}

impl<G: CountedGroup> Endomorphism<G> for Negation {
    fn name(&self) -> String {
        "negation".into()
    }
    fn degree(&self) -> u64 {
        1
    }
    fn eigenvalue(&self) -> u64 {
        self.r - 1
    }
    fn apply(&self, g: &G, p: G::Elt) -> G::Elt {
        g.neg(p)
    }
}

/// What [`verify_endomorphism`] checked and found.
#[derive(Clone, Debug, Serialize)]
pub struct EndomorphismCheck {
    pub name: String,
    pub degree: u64,
    pub eigenvalue: u64,
    /// `ord_r(λ)`: the orbit length the fold would see on `⟨G⟩`.
    pub eigenvalue_order: u64,
    pub samples: u64,
    /// `φ([k]G) = [λ][k]G` on every sample.
    pub eigenvalue_holds: bool,
    /// `φ(P + Q) = φ(P) + φ(Q)` on every sample pair.
    pub additive: bool,
}

/// Check that `endo` is what it says: acts as `[λ]` on `samples` random
/// multiples of the generator and is additive on random pairs.  Any
/// failure is an error naming the check; a constructor's output goes
/// through this before it is used.
pub fn verify_endomorphism<G: CountedGroup>(
    g: &G,
    generator: G::Elt,
    r: u64,
    endo: &dyn Endomorphism<G>,
    samples: u64,
    seed: u64,
) -> Result<EndomorphismCheck, String> {
    let mut rng = StdRng::seed_from_u64(seed ^ 0x454E_444F);
    let mut ops = GroupOps::default();
    let lambda = endo.eigenvalue();
    if lambda >= r {
        return Err(format!(
            "{}: eigenvalue {lambda} is not reduced modulo r = {r}",
            endo.name()
        ));
    }
    let mut eigenvalue_holds = true;
    let mut additive = true;
    for _ in 0..samples {
        let k = rng.gen_range(1..r);
        let l = rng.gen_range(1..r);
        let p = g.mul(&mut ops, generator, k);
        let q = g.mul(&mut ops, generator, l);
        let phi_p = endo.apply(g, p);
        let expect = g.mul(&mut ops, p, lambda);
        if phi_p != expect {
            eigenvalue_holds = false;
        }
        let lhs = endo.apply(g, g.add(&mut ops, p, q));
        let rhs = g.add(&mut ops, phi_p, endo.apply(g, q));
        if lhs != rhs {
            additive = false;
        }
    }
    let check = EndomorphismCheck {
        name: endo.name(),
        degree: endo.degree(),
        eigenvalue: lambda,
        eigenvalue_order: eigenvalue_order(lambda, r),
        samples,
        eigenvalue_holds,
        additive,
    };
    if !eigenvalue_holds {
        return Err(format!(
            "{}: φ(P) ≠ [{lambda}]P on a random multiple of G",
            endo.name()
        ));
    }
    if !additive {
        return Err(format!("{}: φ is not additive", endo.name()));
    }
    Ok(check)
}

// ── The fold ───────────────────────────────────────────────────────

/// Whether a seed set that is not closed under the maps is completed
/// or refused.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Closure {
    /// Add every image until the set is closed.  This is how an
    /// invariant base is *built* from a seed (the smallest abscissae,
    /// say): the closure of `B` seeds under `⟨ζ⟩` is `3B` abscissae.
    Close,
    /// Refuse a set with an image outside it.  This is how a base that
    /// is invariant *by construction* (a `π`-stable subspace, the GLS
    /// line) is checked rather than trusted.
    Strict,
}

/// What the fold did, beside the base it built.
#[derive(Clone, Debug, Serialize)]
pub struct FoldReport {
    pub generators: Vec<String>,
    pub seed_points: usize,
    /// Points added by [`Closure::Close`]; zero under `Strict`.
    pub points_added: usize,
    pub points: usize,
    pub orbits: usize,
    pub smallest_orbit: usize,
    pub largest_orbit: usize,
    /// Points per orbit: the fold, measured.
    pub points_per_orbit: f64,
    /// Seed points dropped because `[h]P = O`: they carry no logarithm
    /// and would make the eigenvalue consistency check meaningless.
    pub torsion_dropped: usize,
    pub endomorphism_maps: u64,
}

/// Close `seed` under `gens` (or check that it is closed), walk the
/// orbits, and return a base with one column per orbit and coefficient
/// `Π λ` along the path from the orbit's representative.
///
/// Every point reached twice is checked to carry the same coefficient
/// by both paths; a disagreement means the generators do not act as
/// their eigenvalues say on this point — which is what happens when a
/// generator of infinite order on `⟨G⟩` is handed in, and also the
/// error a wrong eigenvalue produces — and is reported, not folded.  An
/// orbit that grows past `max_orbit` is the other symptom of an
/// infinite-order generator and is refused the same way.
///
/// `h` is the cofactor: seed points with `[h]P = O` are dropped (they
/// have no logarithm to fold).  The base is also required to be closed
/// under negation, which every generator list that includes
/// [`Negation`] guarantees.
#[allow(clippy::too_many_arguments)]
pub fn fold_by_endomorphisms<G: CountedGroup>(
    g: &G,
    r: u64,
    h: u64,
    seed: Vec<G::Elt>,
    gens: &[&dyn Endomorphism<G>],
    closure: Closure,
    max_orbit: usize,
    key_of: impl Fn(&G::Elt) -> u64,
    abscissa_of: impl Fn(&G::Elt) -> u64,
    description: String,
) -> Result<(FactorBase<G::Elt>, FoldReport), String> {
    use std::collections::HashMap;
    let mut ops = GroupOps::default();
    let mut points: Vec<G::Elt> = Vec::with_capacity(seed.len());
    let mut index: HashMap<u64, usize> = HashMap::with_capacity(seed.len() * 2);
    let mut torsion_dropped = 0usize;
    let seed_points = seed.len();
    for p in seed {
        if g.is_identity(&p) {
            continue;
        }
        if h > 1 && g.is_identity(&g.mul(&mut ops, p, h)) {
            torsion_dropped += 1;
            continue;
        }
        if let std::collections::hash_map::Entry::Vacant(e) = index.entry(key_of(&p)) {
            e.insert(points.len());
            points.push(p);
        }
    }
    let mut col_of: Vec<Option<usize>> = vec![None; points.len()];
    let mut coef_of: Vec<u64> = vec![0; points.len()];
    let mut orbits = 0usize;
    let mut smallest = usize::MAX;
    let mut largest = 0usize;
    let mut maps = 0u64;
    let mut points_added = 0usize;
    let mut i = 0usize;
    while i < points.len() {
        if col_of[i].is_some() {
            i += 1;
            continue;
        }
        let orbit = orbits;
        orbits += 1;
        col_of[i] = Some(orbit);
        coef_of[i] = 1;
        let mut size = 0usize;
        let mut queue = VecDeque::from([i]);
        while let Some(j) = queue.pop_front() {
            size += 1;
            if size > max_orbit {
                return Err(format!(
                    "orbit {orbit} exceeds {max_orbit} points: a generator has no finite \
                     order on this base (eigenvalue orders {:?}); it cannot fold",
                    gens.iter()
                        .map(|e| eigenvalue_order(e.eigenvalue(), r))
                        .collect::<Vec<_>>()
                ));
            }
            let pt = points[j];
            let c = coef_of[j];
            for e in gens {
                let img = e.apply(g, pt);
                maps += 1;
                if g.is_identity(&img) {
                    return Err(format!(
                        "{} maps a base point to the identity; a base point in its kernel \
                         cannot be folded",
                        e.name()
                    ));
                }
                let coef = mulm(c, e.eigenvalue(), r);
                let k = key_of(&img);
                match index.get(&k).copied() {
                    Some(t) => match col_of[t] {
                        Some(o) => {
                            if o != orbit || coef_of[t] != coef {
                                return Err(format!(
                                    "{} reaches point {t} with coefficient {coef} but it already \
                                     carries {} in orbit {o} (this orbit is {orbit}): the \
                                     generators do not act as their eigenvalues on this base",
                                    e.name(),
                                    coef_of[t]
                                ));
                            }
                        }
                        None => {
                            col_of[t] = Some(orbit);
                            coef_of[t] = coef;
                            queue.push_back(t);
                        }
                    },
                    None => match closure {
                        Closure::Strict => {
                            return Err(format!(
                                "{} maps a base point outside the base; the base is not \
                                 invariant",
                                e.name()
                            ))
                        }
                        Closure::Close => {
                            let t = points.len();
                            points.push(img);
                            index.insert(k, t);
                            col_of.push(Some(orbit));
                            coef_of.push(coef);
                            points_added += 1;
                            queue.push_back(t);
                        }
                    },
                }
            }
        }
        smallest = smallest.min(size);
        largest = largest.max(size);
        i += 1;
    }
    let col_of: Vec<usize> = col_of.into_iter().map(|c| c.expect("assigned")).collect();
    let mut fb = FactorBase::from_column_map(
        description,
        points,
        col_of,
        coef_of,
        orbits,
        &key_of,
        |p| key_of(&g.neg(*p)),
        &abscissa_of,
    )?;
    fb.cost.count("endomorphism_maps", maps);
    fb.cost.count("torsion_dropped", torsion_dropped as u64);
    fb.cost.group_ops.merge(ops);
    let report = FoldReport {
        generators: gens.iter().map(|e| e.name()).collect(),
        seed_points,
        points_added,
        points: fb.points.len(),
        orbits,
        smallest_orbit: if orbits == 0 { 0 } else { smallest },
        largest_orbit: largest,
        points_per_orbit: fb.points.len() as f64 / orbits.max(1) as f64,
        torsion_dropped,
        endomorphism_maps: maps,
    };
    Ok((fb, report))
}

/// How many points of a base an endomorphism keeps inside it, and the
/// orbit length it would need: the measurement behind "type C gives no
/// invariant base".  For an automorphism of the base every image is in
/// it; for a degree-2 CM map the count is the chance overlap of two
/// sets of size `|F|` in a group of size `#E`.
#[derive(Clone, Debug, Serialize)]
pub struct OverlapReport {
    pub name: String,
    pub degree: u64,
    pub eigenvalue: u64,
    pub eigenvalue_order: u64,
    pub base_points: usize,
    /// Base points `P` with `φ(P)` also in the base.
    pub images_in_base: usize,
    /// `images_in_base / base_points`.
    pub fraction: f64,
    /// `|F| / #E`: the fraction a random map would keep.
    pub chance_fraction: f64,
}

pub fn endomorphism_overlap<G: CountedGroup>(
    g: &G,
    fb: &FactorBase<G::Elt>,
    endo: &dyn Endomorphism<G>,
    r: u64,
    group_order: u64,
) -> OverlapReport {
    let mut inside = 0usize;
    for p in &fb.points {
        let img = endo.apply(g, *p);
        if !g.is_identity(&img) && fb.index_of_key(g.key(&img)).is_some() {
            inside += 1;
        }
    }
    OverlapReport {
        name: endo.name(),
        degree: endo.degree(),
        eigenvalue: endo.eigenvalue(),
        eigenvalue_order: eigenvalue_order(endo.eigenvalue(), r),
        base_points: fb.points.len(),
        images_in_base: inside,
        fraction: inside as f64 / fb.points.len().max(1) as f64,
        chance_fraction: fb.points.len() as f64 / group_order as f64,
    }
}

// ── Prime-field automorphisms (type A) ─────────────────────────────

/// `(x, y) ↦ (cx·x, cy·y)`: the shape of every automorphism of a short
/// Weierstrass curve over `F_p`.  `j = 0` has `cx = ζ` (order 3),
/// `j = 1728` has `(cx, cy) = (−1, i)` (order 4).
#[derive(Clone, Debug, Serialize)]
pub struct DiagonalAutomorphism {
    pub label: String,
    pub cx: u64,
    pub cy: u64,
    pub eigenvalue: u64,
    /// The order of the map on the curve.
    pub order: u32,
}

impl Endomorphism<PrimeCurve> for DiagonalAutomorphism {
    fn name(&self) -> String {
        self.label.clone()
    }
    fn degree(&self) -> u64 {
        1
    }
    fn eigenvalue(&self) -> u64 {
        self.eigenvalue
    }
    fn apply(&self, g: &PrimeCurve, p: PrimePoint) -> PrimePoint {
        if p.infinity {
            return p;
        }
        PrimePoint::affine(mulm(self.cx, p.x, g.p), mulm(self.cy, p.y, g.p))
    }
}

/// An element of exact order `n` in `F_p^*`, when `n | p − 1`.
fn root_of_unity(n: u64, p: u64) -> Option<u64> {
    if !(p - 1).is_multiple_of(n) {
        return None;
    }
    let cofactor = (p - 1) / n;
    // Check every proper divisor of n: exact order.
    let divisors: Vec<u64> = factor_u64(n).into_iter().map(|(q, _)| n / q).collect();
    (2..p)
        .map(|b| pow_mod(b, cofactor, p))
        .find(|&z| z != 1 && divisors.iter().all(|&d| pow_mod(z, d, p) != 1))
}

/// The eigenvalue on `⟨G⟩` of a diagonal map, among the roots of its
/// characteristic polynomial: `ψ(G) = [λ]G` decides between them.
fn eigenvalue_among(
    inst: &PrimeInstance,
    candidates: &[u64],
    image_of_g: PrimePoint,
) -> Option<u64> {
    let mut ops = GroupOps::default();
    let g = inst.generator_point();
    candidates
        .iter()
        .copied()
        .find(|&l| inst.curve.mul(&mut ops, g, l) == image_of_g)
}

/// `ψ(x, y) = (ζx, y)` on `y² = x³ + b`, `p ≡ 1 (mod 3)`: the order-3
/// automorphism, with `λ² + λ + 1 ≡ 0 (mod r)` decided on `G`.
pub fn j0_automorphism(inst: &PrimeInstance) -> Result<DiagonalAutomorphism, String> {
    let (p, r) = (inst.curve.p, inst.r);
    if inst.curve.a != 0 {
        return Err("not a j = 0 curve (a ≠ 0)".into());
    }
    let zeta = root_of_unity(3, p).ok_or("p ≢ 1 (mod 3): the curve is supersingular here")?;
    let s = sqrt_mod(r - 3, r).ok_or("−3 is not a square mod r; λ is undefined")?;
    let half = inv_mod(2, r);
    let cands = [
        mulm(subm(s, 1, r), half, r),
        mulm(subm(r - s, 1, r), half, r),
    ];
    let g = inst.generator_point();
    let psi_g = PrimePoint::affine(mulm(zeta, g.x, p), g.y);
    let eigenvalue = eigenvalue_among(inst, &cands, psi_g)
        .ok_or("neither root of λ² + λ + 1 is the eigenvalue of ψ on G")?;
    Ok(DiagonalAutomorphism {
        label: "zeta3".into(),
        cx: zeta,
        cy: 1,
        eigenvalue,
        order: 3,
    })
}

/// `ι(x, y) = (−x, iy)` on `y² = x³ + ax`, `p ≡ 1 (mod 4)`: the order-4
/// automorphism (`ι² = −1`), with `λ² ≡ −1 (mod r)` decided on `G`.
pub fn j1728_automorphism(inst: &PrimeInstance) -> Result<DiagonalAutomorphism, String> {
    let (p, r) = (inst.curve.p, inst.r);
    if inst.curve.b != 0 {
        return Err("not a j = 1728 curve (b ≠ 0)".into());
    }
    let i = root_of_unity(4, p).ok_or("p ≢ 1 (mod 4): the curve is supersingular here")?;
    let s = sqrt_mod(r - 1, r).ok_or("−1 is not a square mod r; λ is undefined")?;
    let g = inst.generator_point();
    let iota_g = PrimePoint::affine(negm(g.x, p), mulm(i, g.y, p));
    let eigenvalue = eigenvalue_among(inst, &[s, r - s], iota_g)
        .ok_or("neither square root of −1 is the eigenvalue of ι on G")?;
    Ok(DiagonalAutomorphism {
        label: "iota4".into(),
        cx: p - 1,
        cy: i,
        eigenvalue,
        order: 4,
    })
}

/// Which automorphism group a prime-field base is folded by.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum AutomorphismGroup {
    /// Whatever the curve has: `μ₆` on `j = 0`, `μ₄` on `j = 1728`,
    /// `{±1}` otherwise.
    Auto,
    /// `{±1}` only: the control on any curve.
    Negation,
    J0,
    J1728,
}

impl AutomorphismGroup {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "auto" => Ok(Self::Auto),
            "negation" => Ok(Self::Negation),
            "j0" => Ok(Self::J0),
            "j1728" => Ok(Self::J1728),
            other => Err(format!(
                "unknown automorphism group `{other}`; try auto, negation, j0 or j1728"
            )),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Negation => "negation",
            Self::J0 => "j0",
            Self::J1728 => "j1728",
        }
    }
}

/// The generators of the chosen automorphism group on this instance:
/// negation always, plus the curve's extra automorphism when asked for
/// and present.  `Auto` on a curve with neither is negation alone, and
/// the returned list says so.
pub fn automorphism_generators(
    inst: &PrimeInstance,
    group: AutomorphismGroup,
) -> Result<Vec<Box<dyn Endomorphism<PrimeCurve>>>, String> {
    let mut gens: Vec<Box<dyn Endomorphism<PrimeCurve>>> = vec![Box::new(Negation { r: inst.r })];
    let p = inst.curve.p;
    let want_j0 = match group {
        AutomorphismGroup::J0 => true,
        AutomorphismGroup::Auto => inst.curve.a == 0 && p % 3 == 1,
        _ => false,
    };
    let want_j1728 = match group {
        AutomorphismGroup::J1728 => true,
        AutomorphismGroup::Auto => inst.curve.b == 0 && p % 4 == 1,
        _ => false,
    };
    if want_j0 {
        gens.push(Box::new(j0_automorphism(inst)?));
    }
    if want_j1728 {
        gens.push(Box::new(j1728_automorphism(inst)?));
    }
    Ok(gens)
}

/// The `size` smallest abscissae carrying a point, both signs: the seed
/// every prime-field fold starts from (the same seed as
/// `prime-abscissa`, so the control and the folded base share it).
pub fn smallest_abscissa_points(inst: &PrimeInstance, size: usize) -> Vec<PrimePoint> {
    let curve = &inst.curve;
    let mut out = Vec::with_capacity(2 * size);
    let mut abscissae = 0usize;
    let mut x = 1u64;
    while abscissae < size && x < curve.p {
        let rhs = curve.rhs(x);
        if curve.legendre(rhs) >= 0 {
            if let Some(y) = curve.sqrt(rhs) {
                let p = PrimePoint::affine(x, y);
                out.push(p);
                let q = curve.neg(p);
                if q != p {
                    out.push(q);
                }
                abscissae += 1;
            }
        }
        x += 1;
    }
    out
}

/// A prime-field base: the closure of the `size` smallest abscissae
/// under `group`, folded by `group` (or, with `fold = false`, by
/// negation alone: the control with the same points).
pub fn glv_orbit_base(
    inst: &PrimeInstance,
    size: usize,
    group: AutomorphismGroup,
    fold: bool,
) -> Result<(FactorBase<PrimePoint>, FoldReport), String> {
    let start = std::time::Instant::now();
    let gens = automorphism_generators(inst, group)?;
    let refs: Vec<&dyn Endomorphism<PrimeCurve>> = gens.iter().map(|b| b.as_ref()).collect();
    let seed = smallest_abscissa_points(inst, size);
    let curve = &inst.curve;
    // Close under the whole group first, so that the control folds the
    // same point set.
    let (closed, _) = fold_by_endomorphisms(
        curve,
        inst.r,
        inst.cofactor,
        seed,
        &refs,
        Closure::Close,
        64,
        |p| curve.key(p),
        |p| p.x,
        String::new(),
    )?;
    let fold_refs: Vec<&dyn Endomorphism<PrimeCurve>> =
        if fold { refs.clone() } else { vec![refs[0]] };
    let names: Vec<String> = fold_refs.iter().map(|e| e.name()).collect();
    let description = format!(
        "closure of the {size} smallest abscissae under {}, folded by {}",
        refs.iter()
            .map(|e| e.name())
            .collect::<Vec<_>>()
            .join(" and "),
        names.join(" and ")
    );
    let (mut fb, report) = fold_by_endomorphisms(
        curve,
        inst.r,
        inst.cofactor,
        closed.points,
        &fold_refs,
        Closure::Strict,
        64,
        |p| curve.key(p),
        |p| p.x,
        description,
    )?;
    fb.cost.wall_ns = start.elapsed().as_nanos() as u64;
    fb.cost.count(
        "abscissae_scanned",
        fb.abscissa_list.last().copied().unwrap_or(0),
    );
    fb.cost.count("sqrt_solves", size as u64);
    Ok((fb, report))
}

// ── CM instance generation ─────────────────────────────────────────

/// The curve families the generator builds, by CM discriminant.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum CmFamily {
    /// `y² = x³ + b`, `D = −3`, `Aut = μ₆`.
    J0,
    /// `y² = x³ + ax`, `D = −4`, `Aut = μ₄`.
    J1728,
    /// `j = −3375`, `D = −7`: a degree-2 endomorphism, `φ² − φ + 2 = 0`.
    D7,
    /// `j = 8000`, `D = −8`: a degree-2 endomorphism, `φ² + 2 = 0`.
    D8,
    /// `j = −32768`, `D = −11`: a degree-3 endomorphism, `φ² − φ + 3 = 0`.
    D11,
    /// A random `(a, b)`: negation only (the control family).
    Generic,
}

impl CmFamily {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "j0" => Ok(Self::J0),
            "j1728" => Ok(Self::J1728),
            "d7" => Ok(Self::D7),
            "d8" => Ok(Self::D8),
            "d11" => Ok(Self::D11),
            "generic" => Ok(Self::Generic),
            other => Err(format!(
                "unknown family `{other}`; try j0, j1728, d7, d8, d11 or generic"
            )),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::J0 => "j0",
            Self::J1728 => "j1728",
            Self::D7 => "d7",
            Self::D8 => "d8",
            Self::D11 => "d11",
            Self::Generic => "generic",
        }
    }
}

fn random_prime(bits: u32, rng: &mut StdRng) -> u64 {
    loop {
        let c = rng.gen_range((1u64 << (bits - 1))..(1u64 << bits)) | 1;
        if is_prime_u64(c) {
            return c;
        }
    }
}

fn isqrt(n: u64) -> u64 {
    let mut s = (n as f64).sqrt() as u64;
    while s * s > n {
        s -= 1;
    }
    while (s + 1) * (s + 1) <= n {
        s += 1;
    }
    s
}

/// `(t, v)` with `4p = t² + |D| v²`, `t, v > 0`, if any: the trace of
/// the CM curves of discriminant `D` up to sign and unit.  A scan over
/// `v`, fine for `p < 2^40`.
pub fn cornacchia_4p(p: u64, abs_d: u64) -> Option<(u64, u64)> {
    let four_p = 4 * p;
    let mut v = 1u64;
    while abs_d * v * v < four_p {
        let rest = four_p - abs_d * v * v;
        let t = isqrt(rest);
        if t * t == rest && t > 0 {
            return Some((t, v));
        }
        v += 1;
    }
    None
}

/// The candidate group orders `p + 1 − t'` of the curves with the
/// family's `j`-invariant over `F_p`, from Cornacchia's `(t, v)`.
pub fn cm_candidate_orders(family: CmFamily, p: u64) -> Option<Vec<u64>> {
    let n = |t: i128| -> u64 { (p as i128 + 1 - t) as u64 };
    match family {
        CmFamily::J0 => {
            // 4p = t² + 3v²; the six traces are ±t, ±(t + 3v)/2, ±(t − 3v)/2.
            let (t, v) = cornacchia_4p(p, 3)?;
            let (t, v) = (t as i128, v as i128);
            let mut out = Vec::new();
            for tr in [t, (t + 3 * v) / 2, (t - 3 * v) / 2] {
                if (t + 3 * v) % 2 != 0 {
                    continue;
                }
                out.push(n(tr));
                out.push(n(-tr));
            }
            Some(out)
        }
        CmFamily::J1728 => {
            // p = u² + v²; the four traces are ±2u, ±2v.
            let (t, v) = cornacchia_4p(p, 4)?;
            // 4p = t² + 4v² ⇒ t even, p = (t/2)² + v².
            let (u, v) = ((t / 2) as i128, v as i128);
            Some(vec![n(2 * u), n(-2 * u), n(2 * v), n(-2 * v)])
        }
        CmFamily::D7 => {
            let (t, _) = cornacchia_4p(p, 7)?;
            Some(vec![n(t as i128), n(-(t as i128))])
        }
        CmFamily::D8 => {
            let (t, _) = cornacchia_4p(p, 8)?;
            Some(vec![n(t as i128), n(-(t as i128))])
        }
        CmFamily::D11 => {
            let (t, _) = cornacchia_4p(p, 11)?;
            Some(vec![n(t as i128), n(-(t as i128))])
        }
        CmFamily::Generic => None,
    }
}

/// The `j`-invariant's Weierstrass model `y² = x³ + 3kx + 2k`,
/// `k = j / (1728 − j)`, for `j ∉ {0, 1728}`.
fn curve_with_j(j: i64, p: u64) -> Option<(u64, u64)> {
    let jm = j.rem_euclid(p as i64) as u64;
    let denom = subm(1728 % p, jm, p);
    if denom == 0 || jm == 0 {
        return None;
    }
    let k = mulm(jm, inv_mod(denom, p), p);
    Some((mulm(3, k, p), mulm(2, k, p)))
}

/// Which of the candidate orders annihilates `points`; `None` if none
/// or more than one does.
fn certified_order(curve: &PrimeCurve, candidates: &[u64], points: &[PrimePoint]) -> Option<u64> {
    let mut ops = GroupOps::default();
    let mut found = None;
    for &n in candidates {
        if points.iter().all(|&pt| curve.mul(&mut ops, pt, n).infinity) {
            if found.is_some() && found != Some(n) {
                return None;
            }
            found = Some(n);
        }
    }
    found
}

fn random_point(curve: &PrimeCurve, rng: &mut StdRng) -> PrimePoint {
    loop {
        let x = rng.gen_range(1..curve.p);
        let rhs = curve.rhs(x);
        if curve.legendre(rhs) >= 0 {
            if let Some(y) = curve.sqrt(rhs) {
                if y != 0 {
                    return PrimePoint::affine(x, y);
                }
            }
        }
    }
}

/// **A curve of the family at about `bits` bits, with its group order
/// certified.**  The prime is random (constrained so the family's
/// endomorphism is rational), the curve is a random twist of the
/// family's model, the order is the unique CM candidate that kills
/// three random points, and `r` is its largest prime factor with the
/// cofactor at most `max_cofactor`.  Deterministic in `seed`.
///
/// `J0` is searched to prime order (`max_cofactor = 1` is
/// satisfiable); `J1728`, `D7` and `D8` always have a rational 2-torsion
/// point (the kernel of their degree-2 map), so their cofactor is at
/// least 2 and `max_cofactor` must allow it.  `Generic` counts points
/// in `O(p)` and is meant for `bits ≤ 26`.
pub fn generate_cm_instance(
    family: CmFamily,
    bits: u32,
    seed: u64,
    max_cofactor: u64,
) -> Result<PrimeInstance, String> {
    if !(10..=40).contains(&bits) {
        return Err(format!("bits = {bits} outside 10..=40"));
    }
    let mut rng = StdRng::seed_from_u64(seed ^ 0x434D_5F49_4E53_5400 ^ (bits as u64));
    for _attempt in 0..100_000u32 {
        let p = random_prime(bits, &mut rng);
        let admissible = match family {
            CmFamily::J0 => p % 3 == 1,
            CmFamily::J1728 => p % 4 == 1,
            CmFamily::D7 => pow_mod(p - 7, (p - 1) / 2, p) == 1,
            CmFamily::D8 => pow_mod(p - 8, (p - 1) / 2, p) == 1,
            CmFamily::D11 => pow_mod(p - 11, (p - 1) / 2, p) == 1,
            CmFamily::Generic => bits <= 26,
        };
        if !admissible {
            if family == CmFamily::Generic {
                return Err("generic instances count points in O(p): bits ≤ 26".into());
            }
            continue;
        }
        let (a, b) = match family {
            CmFamily::J0 => (0, rng.gen_range(1..p)),
            CmFamily::J1728 => (rng.gen_range(1..p), 0),
            CmFamily::D7 | CmFamily::D8 | CmFamily::D11 => {
                let j = match family {
                    CmFamily::D7 => -3375,
                    CmFamily::D8 => 8000,
                    _ => -32768,
                };
                let Some((a0, b0)) = curve_with_j(j, p) else {
                    continue;
                };
                let d = rng.gen_range(1..p);
                (
                    mulm(a0, mulm(d, d, p), p),
                    mulm(b0, mulm(mulm(d, d, p), d, p), p),
                )
            }
            CmFamily::Generic => (rng.gen_range(1..p), rng.gen_range(1..p)),
        };
        let curve = PrimeCurve { p, a, b };
        let disc = addm(
            mulm(4, mulm(mulm(a, a, p), a, p), p),
            mulm(27, mulm(b, b, p), p),
            p,
        );
        if disc == 0 {
            continue;
        }
        let order = match family {
            CmFamily::Generic => curve.point_count(),
            _ => {
                let Some(cands) = cm_candidate_orders(family, p) else {
                    continue;
                };
                let pts: Vec<PrimePoint> = (0..3).map(|_| random_point(&curve, &mut rng)).collect();
                let Some(n) = certified_order(&curve, &cands, &pts) else {
                    continue;
                };
                n
            }
        };
        let factors = factor_u64(order);
        let Some(&(r, _)) = factors.last() else {
            continue;
        };
        let h = order / r;
        if h > max_cofactor || r < 64 {
            continue;
        }
        // A generator of the prime-order subgroup.
        let mut ops = GroupOps::default();
        let g = loop {
            let pt = random_point(&curve, &mut rng);
            let g = curve.mul(&mut ops, pt, h);
            if !g.infinity {
                break g;
            }
        };
        if !curve.mul(&mut ops, g, r).infinity {
            return Err(format!(
                "certified order {order} is wrong on {}: [r]G ≠ O",
                curve.p
            ));
        }
        return Ok(PrimeInstance {
            name: format!("{}-{bits}bit-p{p}", family.name()),
            curve,
            group_order: order,
            r,
            cofactor: h,
            generator: (g.x, g.y),

            representation: None,
        });
    }
    Err(format!(
        "no {} instance found at {bits} bits with cofactor ≤ {max_cofactor}",
        family.name()
    ))
}

// ── Polynomials over F_p, enough to find roots of a cubic ──────────

/// Field operations performed by the shared rational-root finder.
///
/// An observer is called before each represented operation.  This lets a
/// caller refuse work without confusing that refusal with the root finder's
/// cooperative deadline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RootFieldOperation {
    Multiplication,
    Addition,
    Inversion,
}

/// Logical random-sampler events in the shared rational-root finder.
///
/// `Draw` is observed before the RNG state advances. `Rejection` is observed
/// after the rejected word has been consumed, but before another draw.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RootRandomOperation {
    Draw,
    Rejection,
}

/// Enumerated source-level control decisions in the shared rational-root
/// kernel and its private polynomial helpers.
///
/// The fallible observer runs immediately before the represented predicate or
/// match dispatch. Loop sites include the final terminating test, and the two
/// operands of a short-circuit expression have distinct sites. This model is
/// deliberately narrower than machine control flow: `Result` propagation,
/// iterator internals beyond each modeled source-loop advancement/terminal
/// test, other standard-library control, assertions and bounds checks,
/// integer/index arithmetic, unconditional backedges and transfers,
/// allocation/output/workspace policy control, sorting/deduplication
/// internals, helper call/return, and observer execution are not represented
/// here.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub(crate) enum RootControlSite {
    RandomAccept,
    TrimTrailingZero,
    MultiplyLeftEmpty,
    MultiplyRightEmpty,
    MultiplyLeftLoop,
    MultiplyLeftZero,
    MultiplyRightLoop,
    RemainderLoop,
    RemainderCoefficientNonzero,
    RemainderCoefficientLoop,
    GcdLoop,
    GcdHasLeadingCoefficient,
    GcdNormalizeLoop,
    PowerLoop,
    PowerDeadlineExpired,
    PowerMultiplyBit,
    KernelEntryDeadlineExpired,
    KernelConstantOrZero,
    KernelCharacteristicTwo,
    CharacteristicTwoValueLoop,
    CharacteristicTwoCoefficientLoop,
    CharacteristicTwoIsRoot,
    KernelLinear,
    FrobeniusCompleted,
    XpMinusXNeedsResize,
    SplitStackLoop,
    SplitDeadlineExpired,
    SplitDegree,
    SplitPowerCompleted,
    SplitPolynomialEmpty,
    SplitLeftTrivial,
    SplitUnchanged,
    DivisionDegreeLoop,
    DivisionNonempty,
    DivisionCoefficientLoop,
    KernelExitDeadlineExpired,
}

/// Cooperative deadline sites in the shared rational-root finder.
///
/// A deadline policy is called at exactly the existing polling points. The
/// site distinguishes the routed caller preflight, the kernel boundaries, and
/// the three exponentiation contexts. The separate control observer represents
/// entry to each kernel deadline predicate before policy evaluation; a control
/// refusal therefore suppresses that poll and its callback.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RootDeadlineSite {
    RoutedEntry,
    KernelEntry,
    FrobeniusPowIteration,
    SplitPowIteration,
    #[cfg(test)]
    StandalonePowIteration,
    SplitFactor,
    KernelExit,
}

/// Fallible cooperative-deadline policy for the rational-root kernel.
pub(crate) trait RootDeadlineControl<E> {
    fn try_expired(&mut self, site: RootDeadlineSite) -> Result<bool, E>;
}

impl<E, F> RootDeadlineControl<E> for F
where
    F: FnMut(RootDeadlineSite) -> Result<bool, E>,
{
    fn try_expired(&mut self, site: RootDeadlineSite) -> Result<bool, E> {
        self(site)
    }
}

/// Existing callers retain the plain `Option<Instant>` behavior. In
/// particular, an absent deadline performs no clock read.
struct PlainRootDeadlineControl {
    deadline: Option<std::time::Instant>,
}

impl PlainRootDeadlineControl {
    fn new(deadline: Option<std::time::Instant>) -> Self {
        Self { deadline }
    }
}

impl<E> RootDeadlineControl<E> for PlainRootDeadlineControl {
    fn try_expired(&mut self, _site: RootDeadlineSite) -> Result<bool, E> {
        Ok(self
            .deadline
            .is_some_and(|deadline| std::time::Instant::now() >= deadline))
    }
}

/// Sample uniformly from `0..upper` with the exact `u64` algorithm pinned by
/// rand 0.8.8, while exposing the two logical RNG events to a fallible caller.
fn root_random_below_observed<R: RngCore + ?Sized, E>(
    rng: &mut R,
    upper: u64,
    observe_random: &mut impl FnMut(RootRandomOperation) -> Result<(), E>,
    observe_control: &mut impl FnMut(RootControlSite) -> Result<(), E>,
) -> Result<u64, E> {
    assert!(upper > 0, "root random upper bound must be positive");
    let zone = (upper << upper.leading_zeros()).wrapping_sub(1);
    loop {
        observe_random(RootRandomOperation::Draw)?;
        let value = rng.next_u64();
        let product = u128::from(value) * u128::from(upper);
        let high = (product >> 64) as u64;
        let low = product as u64;
        observe_control(RootControlSite::RandomAccept)?;
        if low <= zone {
            return Ok(high);
        }
        observe_random(RootRandomOperation::Rejection)?;
    }
}

/// Heap-buffer allocation and growth roles inside the shared rational-root
/// kernel. `XpMinusX` and `SplitPolynomial` label replacement growth of an
/// existing owner; they do not imply a second logical buffer lifetime.
///
/// Roles make the storage policy explicit without promoting RNG
/// initialization, generator/refill and sampler arithmetic, deadline
/// clock/helper execution, sorting, deduplication, or implicit machine control
/// to counted operations. Logical random events, deadline-poll sites, and the
/// bounded source-level control schedule are exposed separately above.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RootWorkspaceRole {
    Input,
    Multiplication,
    Remainder,
    GcdLeft,
    GcdRight,
    PowAccumulator,
    XpMinusX,
    /// Defensive zero-capacity growth. Under the documented prime-modulus
    /// path, a degree-greater-than-one split factor has distinct roots and
    /// `x + delta` cannot vanish at all of them, so this branch is unreachable.
    SplitPolynomial,
    SplitStack,
    DivisionDividend,
    Quotient,
}

/// A fallible vector-like owner used by the rational-root workspace.
///
/// The plain implementation below is an ordinary `Vec`. The accounted F4
/// visitor supplies a lease-coupled implementation whose allocation cannot be
/// separated from its call token.
pub(crate) trait RootWorkspaceBuffer<T>: Sized {
    fn len(&self) -> usize;
    fn is_empty(&self) -> bool;
    fn as_slice(&self) -> &[T];
    fn as_mut_slice(&mut self) -> &mut [T];
    fn pop(&mut self) -> Option<T>;
}

/// Allocation policy for every heap buffer inside the rational-root kernel.
pub(crate) trait RootWorkspace<E> {
    type Buffer<T>: RootWorkspaceBuffer<T>;

    fn try_with_capacity<T>(
        &mut self,
        role: RootWorkspaceRole,
        capacity: usize,
    ) -> Result<Self::Buffer<T>, E>;

    fn try_with_len<T: Clone>(
        &mut self,
        role: RootWorkspaceRole,
        len: usize,
        value: T,
    ) -> Result<Self::Buffer<T>, E>;

    fn try_from_slice<T: Clone>(
        &mut self,
        role: RootWorkspaceRole,
        values: &[T],
    ) -> Result<Self::Buffer<T>, E>;

    fn try_single<T>(&mut self, role: RootWorkspaceRole, value: T) -> Result<Self::Buffer<T>, E>;

    fn try_push_growing<T>(
        &mut self,
        role: RootWorkspaceRole,
        buffer: &mut Self::Buffer<T>,
        value: T,
    ) -> Result<(), E>;

    fn try_resize_growing<T: Clone>(
        &mut self,
        role: RootWorkspaceRole,
        buffer: &mut Self::Buffer<T>,
        new_len: usize,
        value: T,
    ) -> Result<(), E>;
}

struct VecRootWorkspace;

impl<T> RootWorkspaceBuffer<T> for Vec<T> {
    fn len(&self) -> usize {
        Vec::len(self)
    }

    fn is_empty(&self) -> bool {
        Vec::is_empty(self)
    }

    fn as_slice(&self) -> &[T] {
        Vec::as_slice(self)
    }

    fn as_mut_slice(&mut self) -> &mut [T] {
        Vec::as_mut_slice(self)
    }

    fn pop(&mut self) -> Option<T> {
        Vec::pop(self)
    }
}

impl<E> RootWorkspace<E> for VecRootWorkspace {
    type Buffer<T> = Vec<T>;

    fn try_with_capacity<T>(
        &mut self,
        _role: RootWorkspaceRole,
        capacity: usize,
    ) -> Result<Self::Buffer<T>, E> {
        Ok(Vec::with_capacity(capacity))
    }

    fn try_with_len<T: Clone>(
        &mut self,
        _role: RootWorkspaceRole,
        len: usize,
        value: T,
    ) -> Result<Self::Buffer<T>, E> {
        Ok(vec![value; len])
    }

    fn try_from_slice<T: Clone>(
        &mut self,
        _role: RootWorkspaceRole,
        values: &[T],
    ) -> Result<Self::Buffer<T>, E> {
        Ok(values.to_vec())
    }

    fn try_single<T>(&mut self, _role: RootWorkspaceRole, value: T) -> Result<Self::Buffer<T>, E> {
        Ok(vec![value])
    }

    fn try_push_growing<T>(
        &mut self,
        _role: RootWorkspaceRole,
        buffer: &mut Self::Buffer<T>,
        value: T,
    ) -> Result<(), E> {
        buffer.push(value);
        Ok(())
    }

    fn try_resize_growing<T: Clone>(
        &mut self,
        _role: RootWorkspaceRole,
        buffer: &mut Self::Buffer<T>,
        new_len: usize,
        value: T,
    ) -> Result<(), E> {
        buffer.resize(new_len, value);
        Ok(())
    }
}

/// Coefficients low to high, no trailing zeros. Popping retains the buffer's
/// admitted capacity and therefore its storage lease.
fn poly_trim_observed<E, B: RootWorkspaceBuffer<u64>>(
    mut values: B,
    observe_control: &mut impl FnMut(RootControlSite) -> Result<(), E>,
) -> Result<B, E> {
    loop {
        observe_control(RootControlSite::TrimTrailingZero)?;
        if values.as_slice().last() != Some(&0) {
            return Ok(values);
        }
        values.pop();
    }
}

#[inline]
fn root_mul<E>(
    a: u64,
    b: u64,
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<u64, E> {
    observe(RootFieldOperation::Multiplication)?;
    Ok(mulm(a, b, p))
}

#[inline]
fn root_add<E>(
    a: u64,
    b: u64,
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<u64, E> {
    observe(RootFieldOperation::Addition)?;
    Ok(addm(a, b, p))
}

#[inline]
fn root_sub<E>(
    a: u64,
    b: u64,
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<u64, E> {
    observe(RootFieldOperation::Addition)?;
    Ok(subm(a, b, p))
}

#[inline]
fn root_neg<E>(
    a: u64,
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<u64, E> {
    observe(RootFieldOperation::Addition)?;
    Ok(negm(a, p))
}

#[inline]
fn root_inv<E>(
    a: u64,
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<u64, E> {
    observe(RootFieldOperation::Inversion)?;
    Ok(inv_mod(a, p))
}

fn poly_mul_observed_with_workspace<E, W: RootWorkspace<E>>(
    a: &[u64],
    b: &[u64],
    p: u64,
    workspace: &mut W,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
    observe_control: &mut impl FnMut(RootControlSite) -> Result<(), E>,
) -> Result<W::Buffer<u64>, E> {
    observe_control(RootControlSite::MultiplyLeftEmpty)?;
    if a.is_empty() {
        return workspace.try_with_capacity(RootWorkspaceRole::Multiplication, 0);
    }
    observe_control(RootControlSite::MultiplyRightEmpty)?;
    if b.is_empty() {
        return workspace.try_with_capacity(RootWorkspaceRole::Multiplication, 0);
    }
    let mut out = workspace.try_with_len(
        RootWorkspaceRole::Multiplication,
        a.len() + b.len() - 1,
        0u64,
    )?;
    let mut i = 0usize;
    loop {
        observe_control(RootControlSite::MultiplyLeftLoop)?;
        if i == a.len() {
            break;
        }
        let x = a[i];
        observe_control(RootControlSite::MultiplyLeftZero)?;
        if x == 0 {
            i += 1;
            continue;
        }
        let mut j = 0usize;
        loop {
            observe_control(RootControlSite::MultiplyRightLoop)?;
            if j == b.len() {
                break;
            }
            let y = b[j];
            let product = root_mul(x, y, p, observe)?;
            out.as_mut_slice()[i + j] = root_add(out.as_slice()[i + j], product, p, observe)?;
            j += 1;
        }
        i += 1;
    }
    poly_trim_observed(out, observe_control)
}

#[cfg(test)]
fn poly_mul_observed<E>(
    a: &[u64],
    b: &[u64],
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Vec<u64>, E> {
    let mut workspace = VecRootWorkspace;
    let mut ignore_control = |_: RootControlSite| Ok::<(), E>(());
    poly_mul_observed_with_workspace(a, b, p, &mut workspace, observe, &mut ignore_control)
}

fn poly_rem_observed_with_workspace<E, W: RootWorkspace<E>>(
    a: &[u64],
    m: &[u64],
    p: u64,
    workspace: &mut W,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
    observe_control: &mut impl FnMut(RootControlSite) -> Result<(), E>,
) -> Result<W::Buffer<u64>, E> {
    let mut a = workspace.try_from_slice(RootWorkspaceRole::Remainder, a)?;
    let dm = m.len() - 1;
    let inv_lead = root_inv(m[dm], p, observe)?;
    loop {
        observe_control(RootControlSite::RemainderLoop)?;
        if a.len() <= dm {
            break;
        }
        let da = a.len() - 1;
        let c = root_mul(a.as_slice()[da], inv_lead, p, observe)?;
        observe_control(RootControlSite::RemainderCoefficientNonzero)?;
        if c != 0 {
            let mut k = 0usize;
            loop {
                observe_control(RootControlSite::RemainderCoefficientLoop)?;
                if k > dm {
                    break;
                }
                let product = root_mul(c, m[k], p, observe)?;
                let index = da - dm + k;
                a.as_mut_slice()[index] = root_sub(a.as_slice()[index], product, p, observe)?;
                k += 1;
            }
        }
        a.pop();
        a = poly_trim_observed(a, observe_control)?;
    }
    Ok(a)
}

fn poly_gcd_observed_with_workspace<E, W: RootWorkspace<E>>(
    a: &[u64],
    b: &[u64],
    p: u64,
    workspace: &mut W,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
    observe_control: &mut impl FnMut(RootControlSite) -> Result<(), E>,
) -> Result<W::Buffer<u64>, E> {
    let mut a = poly_trim_observed(
        workspace.try_from_slice(RootWorkspaceRole::GcdLeft, a)?,
        observe_control,
    )?;
    let mut b = poly_trim_observed(
        workspace.try_from_slice(RootWorkspaceRole::GcdRight, b)?,
        observe_control,
    )?;
    loop {
        observe_control(RootControlSite::GcdLoop)?;
        if b.is_empty() {
            break;
        }
        let r = poly_rem_observed_with_workspace(
            a.as_slice(),
            b.as_slice(),
            p,
            workspace,
            observe,
            observe_control,
        )?;
        a = b;
        b = r;
    }
    observe_control(RootControlSite::GcdHasLeadingCoefficient)?;
    if let Some(&lead) = a.as_slice().last() {
        let inv = root_inv(lead, p, observe)?;
        let mut index = 0usize;
        loop {
            observe_control(RootControlSite::GcdNormalizeLoop)?;
            if index == a.len() {
                break;
            }
            let coefficient = a.as_slice()[index];
            a.as_mut_slice()[index] = root_mul(coefficient, inv, p, observe)?;
            index += 1;
        }
    }
    Ok(a)
}

/// `base^e mod m`.
#[cfg(test)]
fn poly_powmod_observed_with_workspace<E, W: RootWorkspace<E>>(
    base: &[u64],
    e: u64,
    m: &[u64],
    p: u64,
    deadline: Option<std::time::Instant>,
    workspace: &mut W,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Option<W::Buffer<u64>>, E> {
    let mut deadline = PlainRootDeadlineControl::new(deadline);
    let mut ignore_control = |_: RootControlSite| Ok::<(), E>(());
    poly_powmod_observed_with_workspace_and_deadline(
        base,
        e,
        m,
        p,
        &mut deadline,
        RootDeadlineSite::StandalonePowIteration,
        workspace,
        observe,
        &mut ignore_control,
    )
}

fn poly_powmod_observed_with_workspace_and_deadline<
    E,
    W: RootWorkspace<E>,
    D: RootDeadlineControl<E>,
>(
    base: &[u64],
    mut e: u64,
    m: &[u64],
    p: u64,
    deadline: &mut D,
    deadline_site: RootDeadlineSite,
    workspace: &mut W,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
    observe_control: &mut impl FnMut(RootControlSite) -> Result<(), E>,
) -> Result<Option<W::Buffer<u64>>, E> {
    let mut acc = workspace.try_single(RootWorkspaceRole::PowAccumulator, 1u64)?;
    let mut b = poly_rem_observed_with_workspace(base, m, p, workspace, observe, observe_control)?;
    loop {
        observe_control(RootControlSite::PowerLoop)?;
        if e == 0 {
            break;
        }
        observe_control(RootControlSite::PowerDeadlineExpired)?;
        if deadline.try_expired(deadline_site)? {
            return Ok(None);
        }
        observe_control(RootControlSite::PowerMultiplyBit)?;
        if e & 1 == 1 {
            let product = poly_mul_observed_with_workspace(
                acc.as_slice(),
                b.as_slice(),
                p,
                workspace,
                observe,
                observe_control,
            )?;
            acc = poly_rem_observed_with_workspace(
                product.as_slice(),
                m,
                p,
                workspace,
                observe,
                observe_control,
            )?;
        }
        let square = poly_mul_observed_with_workspace(
            b.as_slice(),
            b.as_slice(),
            p,
            workspace,
            observe,
            observe_control,
        )?;
        b = poly_rem_observed_with_workspace(
            square.as_slice(),
            m,
            p,
            workspace,
            observe,
            observe_control,
        )?;
        e >>= 1;
    }
    Ok(Some(acc))
}

#[cfg(test)]
fn poly_powmod_observed<E>(
    base: &[u64],
    e: u64,
    m: &[u64],
    p: u64,
    deadline: Option<std::time::Instant>,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Option<Vec<u64>>, E> {
    let mut workspace = VecRootWorkspace;
    poly_powmod_observed_with_workspace(base, e, m, p, deadline, &mut workspace, observe)
}

#[cfg(test)]
fn poly_mul(a: &[u64], b: &[u64], p: u64, muls: &mut u64) -> Vec<u64> {
    let mut observe = |operation| {
        if operation == RootFieldOperation::Multiplication {
            *muls += 1;
        }
        Ok::<(), std::convert::Infallible>(())
    };
    match poly_mul_observed(a, b, p, &mut observe) {
        Ok(product) => product,
        Err(never) => match never {},
    }
}

/// The roots in `F_p` of a polynomial (coefficients low to high), by
/// `gcd(x^p − x, f)` and Cantor–Zassenhaus splitting.  Deterministic
/// in `seed`.
pub fn poly_roots_fp(f: &[u64], p: u64, seed: u64) -> Vec<u64> {
    let mut muls = 0u64;
    poly_roots_fp_counted(f, p, seed, &mut muls)
}

/// [`poly_roots_fp`] with its `F_p` multiplications added to `muls`.
pub fn poly_roots_fp_counted(f: &[u64], p: u64, seed: u64, muls: &mut u64) -> Vec<u64> {
    poly_roots_fp_counted_until(f, p, seed, muls, None)
        .expect("root extraction without a deadline cannot time out")
}

/// The same exact rational roots, or `None` when the shared deadline expires.
/// In particular, an interrupted randomized split is never an empty root set.
/// Requires a prime modulus. The arithmetic and deterministic split stream are
/// shared with [`poly_roots_fp_counted`]; counts before cancellation are kept.
pub fn poly_roots_fp_counted_until(
    f: &[u64],
    p: u64,
    seed: u64,
    muls: &mut u64,
    deadline: Option<std::time::Instant>,
) -> Option<Vec<u64>> {
    let mut observe = |operation| {
        if operation == RootFieldOperation::Multiplication {
            *muls += 1;
        }
        Ok::<(), std::convert::Infallible>(())
    };
    match poly_roots_fp_observed_until(f, p, seed, deadline, &mut observe) {
        Ok(roots) => roots,
        Err(never) => match never {},
    }
}

/// The same deterministic rational-root extraction with a fallible operation
/// observer.  The observer runs immediately before every field multiplication,
/// addition/subtraction, and inversion.  Its error is returned distinctly from
/// `Ok(None)`, which means only that the cooperative deadline expired.
pub(crate) fn poly_roots_fp_observed_until<E>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: Option<std::time::Instant>,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Option<Vec<u64>>, E> {
    let mut roots = Vec::new();
    match poly_roots_fp_observed_into_until(f, p, seed, deadline, &mut roots, observe)? {
        Some(()) => Ok(Some(roots)),
        None => Ok(None),
    }
}

/// The observed root kernel with a separate fallible observer for logical RNG
/// draws and rejections. Existing callers use [`poly_roots_fp_observed_until`]
/// and therefore retain an unobserved, otherwise identical random stream.
// Retained as the source-compatible RNG-only seam; production F4 uses the
// control-aware RNG/deadline policy entry point below.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn poly_roots_fp_observed_with_random_until<E>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: Option<std::time::Instant>,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
    observe_random: &mut impl FnMut(RootRandomOperation) -> Result<(), E>,
) -> Result<Option<Vec<u64>>, E> {
    let mut deadline = PlainRootDeadlineControl::new(deadline);
    poly_roots_fp_observed_with_random_and_deadline_until(
        f,
        p,
        seed,
        &mut deadline,
        observe,
        observe_random,
    )
}

/// The observed root kernel with caller-supplied logical RNG and cooperative
/// deadline policies. The same deadline policy is threaded through every
/// nested exponentiation and split-stack poll.
pub(crate) fn poly_roots_fp_observed_with_random_and_deadline_until<
    E,
    D: RootDeadlineControl<E>,
>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: &mut D,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
    observe_random: &mut impl FnMut(RootRandomOperation) -> Result<(), E>,
) -> Result<Option<Vec<u64>>, E> {
    let mut ignore_control = |_: RootControlSite| Ok::<(), E>(());
    poly_roots_fp_observed_with_random_deadline_and_control_until(
        f,
        p,
        seed,
        deadline,
        observe,
        observe_random,
        &mut ignore_control,
    )
}

/// The observed root kernel with caller-supplied logical RNG, cooperative
/// deadline, and source-level control-decision policies.
pub(crate) fn poly_roots_fp_observed_with_random_deadline_and_control_until<
    E,
    D: RootDeadlineControl<E>,
>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: &mut D,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
    observe_random: &mut impl FnMut(RootRandomOperation) -> Result<(), E>,
    observe_control: &mut impl FnMut(RootControlSite) -> Result<(), E>,
) -> Result<Option<Vec<u64>>, E> {
    let mut roots = Vec::new();
    let mut workspace = VecRootWorkspace;
    match poly_roots_fp_observed_into_with_workspace_random_deadline_and_control_until(
        f,
        p,
        seed,
        deadline,
        &mut roots,
        &mut workspace,
        observe,
        observe_random,
        observe_control,
    )? {
        Some(()) => Ok(Some(roots)),
        None => Ok(None),
    }
}

/// Caller-owned output for the observed rational-root kernel.
///
/// The accounted F4 visitor uses this boundary to allocate the result under
/// its call token *before* the kernel writes it, and then carries the same
/// owner across filtering and traversal.  The ordinary `Vec` implementation
/// below preserves the public root APIs.  [`RootWorkspace`] independently
/// selects the storage policy and payload class for the kernel's scratch
/// buffers.
pub(crate) trait RootOutput<E> {
    fn try_push_root(&mut self, root: u64) -> Result<(), E>;
    fn try_store_only_root(&mut self, root: u64) -> Result<(), E>;
    fn try_sort_unstable_dedup(&mut self) -> Result<(), E>;
}

impl<E> RootOutput<E> for Vec<u64> {
    fn try_push_root(&mut self, root: u64) -> Result<(), E> {
        self.push(root);
        Ok(())
    }

    fn try_store_only_root(&mut self, root: u64) -> Result<(), E> {
        debug_assert!(self.is_empty());
        *self = vec![root];
        Ok(())
    }

    fn try_sort_unstable_dedup(&mut self) -> Result<(), E> {
        self.sort_unstable();
        self.dedup();
        Ok(())
    }
}

/// The observed root kernel with storage supplied by the caller for the final
/// result. `output` must be empty on entry. `Ok(None)` may leave a partial
/// output, which the caller must discard; `Err` has the same requirement.
pub(crate) fn poly_roots_fp_observed_into_until<E>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: Option<std::time::Instant>,
    output: &mut impl RootOutput<E>,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Option<()>, E> {
    let mut workspace = VecRootWorkspace;
    poly_roots_fp_observed_into_with_workspace_until(
        f,
        p,
        seed,
        deadline,
        output,
        &mut workspace,
        observe,
    )
}

/// The observed root kernel with both caller-owned result storage and an
/// explicit policy for every internal heap buffer. Internal buffers are
/// scratch; the caller retains independent control over the output class.
pub(crate) fn poly_roots_fp_observed_into_with_workspace_until<E, W: RootWorkspace<E>>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: Option<std::time::Instant>,
    output: &mut impl RootOutput<E>,
    workspace: &mut W,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Option<()>, E> {
    let mut ignore_random = |_: RootRandomOperation| Ok::<(), E>(());
    poly_roots_fp_observed_into_with_workspace_and_random_until(
        f,
        p,
        seed,
        deadline,
        output,
        workspace,
        observe,
        &mut ignore_random,
    )
}

/// The observed root kernel with caller-owned result and workspace storage,
/// plus a separate logical RNG observer. `output` must be empty on entry.
pub(crate) fn poly_roots_fp_observed_into_with_workspace_and_random_until<
    E,
    W: RootWorkspace<E>,
>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: Option<std::time::Instant>,
    output: &mut impl RootOutput<E>,
    workspace: &mut W,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
    observe_random: &mut impl FnMut(RootRandomOperation) -> Result<(), E>,
) -> Result<Option<()>, E> {
    let mut deadline = PlainRootDeadlineControl::new(deadline);
    poly_roots_fp_observed_into_with_workspace_random_and_deadline_until(
        f,
        p,
        seed,
        &mut deadline,
        output,
        workspace,
        observe,
        observe_random,
    )
}

/// The observed root kernel with caller-owned result/workspace storage and
/// caller-supplied logical RNG and cooperative-deadline policies.
pub(crate) fn poly_roots_fp_observed_into_with_workspace_random_and_deadline_until<
    E,
    W: RootWorkspace<E>,
    D: RootDeadlineControl<E>,
>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: &mut D,
    output: &mut impl RootOutput<E>,
    workspace: &mut W,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
    observe_random: &mut impl FnMut(RootRandomOperation) -> Result<(), E>,
) -> Result<Option<()>, E> {
    let mut ignore_control = |_: RootControlSite| Ok::<(), E>(());
    poly_roots_fp_observed_into_with_workspace_random_deadline_and_control_until(
        f,
        p,
        seed,
        deadline,
        output,
        workspace,
        observe,
        observe_random,
        &mut ignore_control,
    )
}

/// The observed root kernel with caller-owned result/workspace storage and
/// caller-supplied logical RNG, cooperative-deadline, and source-level
/// control-decision policies.
pub(crate) fn poly_roots_fp_observed_into_with_workspace_random_deadline_and_control_until<
    E,
    W: RootWorkspace<E>,
    D: RootDeadlineControl<E>,
>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: &mut D,
    output: &mut impl RootOutput<E>,
    workspace: &mut W,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
    observe_random: &mut impl FnMut(RootRandomOperation) -> Result<(), E>,
    observe_control: &mut impl FnMut(RootControlSite) -> Result<(), E>,
) -> Result<Option<()>, E> {
    observe_control(RootControlSite::KernelEntryDeadlineExpired)?;
    if deadline.try_expired(RootDeadlineSite::KernelEntry)? {
        return Ok(None);
    }
    let f = poly_trim_observed(
        workspace.try_from_slice(RootWorkspaceRole::Input, f)?,
        observe_control,
    )?;
    observe_control(RootControlSite::KernelConstantOrZero)?;
    if f.len() <= 1 {
        return Ok(Some(()));
    }
    observe_control(RootControlSite::KernelCharacteristicTwo)?;
    if p == 2 {
        let mut x = 0u64;
        loop {
            observe_control(RootControlSite::CharacteristicTwoValueLoop)?;
            if x == 2 {
                break;
            }
            let mut value = 0;
            let mut coefficient_index = f.len();
            loop {
                observe_control(RootControlSite::CharacteristicTwoCoefficientLoop)?;
                if coefficient_index == 0 {
                    break;
                }
                coefficient_index -= 1;
                let coefficient = f.as_slice()[coefficient_index];
                value = root_mul(value, x, p, observe)?;
                value = root_add(value, coefficient, p, observe)?;
            }
            observe_control(RootControlSite::CharacteristicTwoIsRoot)?;
            if value == 0 {
                output.try_push_root(x)?;
            }
            x += 1;
        }
        return Ok(Some(()));
    }
    observe_control(RootControlSite::KernelLinear)?;
    if f.len() == 2 {
        let inverse = root_inv(f.as_slice()[1], p, observe)?;
        let scaled = root_mul(f.as_slice()[0], inverse, p, observe)?;
        output.try_store_only_root(root_neg(scaled, p, observe)?)?;
        return Ok(Some(()));
    }
    // x^p − x mod f
    let xp = poly_powmod_observed_with_workspace_and_deadline(
        &[0, 1],
        p,
        f.as_slice(),
        p,
        deadline,
        RootDeadlineSite::FrobeniusPowIteration,
        workspace,
        observe,
        observe_control,
    )?;
    observe_control(RootControlSite::FrobeniusCompleted)?;
    let Some(xp) = xp else {
        return Ok(None);
    };
    let mut xp_minus_x = xp;
    observe_control(RootControlSite::XpMinusXNeedsResize)?;
    if xp_minus_x.len() < 2 {
        workspace.try_resize_growing(RootWorkspaceRole::XpMinusX, &mut xp_minus_x, 2, 0)?;
    }
    xp_minus_x.as_mut_slice()[1] = root_sub(xp_minus_x.as_slice()[1], 1, p, observe)?;
    let xp_minus_x = poly_trim_observed(xp_minus_x, observe_control)?;
    let g = poly_gcd_observed_with_workspace(
        f.as_slice(),
        xp_minus_x.as_slice(),
        p,
        workspace,
        observe,
        observe_control,
    )?;
    // Match the original statement-temporary lifetime: x^p-x is no longer
    // live once the initial GCD has returned.
    drop(xp_minus_x);
    let mut rng = StdRng::seed_from_u64(seed ^ 0x524F_4F54);
    let mut stack = workspace.try_single(RootWorkspaceRole::SplitStack, g)?;
    loop {
        observe_control(RootControlSite::SplitStackLoop)?;
        let Some(h) = stack.pop() else {
            break;
        };
        observe_control(RootControlSite::SplitDeadlineExpired)?;
        if deadline.try_expired(RootDeadlineSite::SplitFactor)? {
            return Ok(None);
        }
        observe_control(RootControlSite::SplitDegree)?;
        match h.len() {
            0 | 1 => {}
            2 => {
                let inverse = root_inv(h.as_slice()[1], p, observe)?;
                let scaled = root_mul(h.as_slice()[0], inverse, p, observe)?;
                output.try_push_root(root_neg(scaled, p, observe)?)?;
            }
            _ => {
                // Split h with gcd((x + δ)^((p−1)/2) − 1, h).
                let delta =
                    root_random_below_observed(&mut rng, p, observe_random, observe_control)?;
                let split = poly_powmod_observed_with_workspace_and_deadline(
                    &[delta, 1],
                    (p - 1) / 2,
                    h.as_slice(),
                    p,
                    deadline,
                    RootDeadlineSite::SplitPowIteration,
                    workspace,
                    observe,
                    observe_control,
                )?;
                observe_control(RootControlSite::SplitPowerCompleted)?;
                let Some(mut s) = split else {
                    return Ok(None);
                };
                observe_control(RootControlSite::SplitPolynomialEmpty)?;
                if s.is_empty() {
                    workspace.try_push_growing(RootWorkspaceRole::SplitPolynomial, &mut s, 0)?;
                }
                s.as_mut_slice()[0] = root_sub(s.as_slice()[0], 1, p, observe)?;
                let s = poly_trim_observed(s, observe_control)?;
                let d = poly_gcd_observed_with_workspace(
                    h.as_slice(),
                    s.as_slice(),
                    p,
                    workspace,
                    observe,
                    observe_control,
                )?;
                // The split polynomial was formerly a statement temporary and
                // must not inflate division or stack-growth peaks.
                drop(s);
                observe_control(RootControlSite::SplitLeftTrivial)?;
                if d.len() <= 1 {
                    workspace.try_push_growing(RootWorkspaceRole::SplitStack, &mut stack, h)?;
                    continue;
                }
                observe_control(RootControlSite::SplitUnchanged)?;
                if d.len() == h.len() {
                    workspace.try_push_growing(RootWorkspaceRole::SplitStack, &mut stack, h)?;
                    continue;
                }
                let mut q =
                    workspace.try_from_slice(RootWorkspaceRole::DivisionDividend, h.as_slice())?;
                // h / d by long division (exact).
                let mut quotient = workspace.try_with_len(
                    RootWorkspaceRole::Quotient,
                    h.len() - d.len() + 1,
                    0u64,
                )?;
                let inv_lead = root_inv(*d.as_slice().last().unwrap(), p, observe)?;
                loop {
                    observe_control(RootControlSite::DivisionDegreeLoop)?;
                    if q.len() < d.len() {
                        break;
                    }
                    observe_control(RootControlSite::DivisionNonempty)?;
                    if q.is_empty() {
                        break;
                    }
                    let dq = q.len() - 1;
                    let c = root_mul(q.as_slice()[dq], inv_lead, p, observe)?;
                    quotient.as_mut_slice()[dq - (d.len() - 1)] = c;
                    let mut k = 0usize;
                    loop {
                        observe_control(RootControlSite::DivisionCoefficientLoop)?;
                        if k == d.len() {
                            break;
                        }
                        let product = root_mul(c, d.as_slice()[k], p, observe)?;
                        let index = dq - (d.len() - 1) + k;
                        q.as_mut_slice()[index] =
                            root_sub(q.as_slice()[index], product, p, observe)?;
                        k += 1;
                    }
                    q.pop();
                    q = poly_trim_observed(q, observe_control)?;
                }
                workspace.try_push_growing(RootWorkspaceRole::SplitStack, &mut stack, d)?;
                workspace.try_push_growing(
                    RootWorkspaceRole::SplitStack,
                    &mut stack,
                    poly_trim_observed(quotient, observe_control)?,
                )?;
            }
        }
    }
    output.try_sort_unstable_dedup()?;
    observe_control(RootControlSite::KernelExitDeadlineExpired)?;
    if deadline.try_expired(RootDeadlineSite::KernelExit)? {
        Ok(None)
    } else {
        Ok(Some(()))
    }
}

// ── Degree-2 CM endomorphisms by Vélu (type C) ─────────────────────

/// A degree-2 endomorphism: the 2-isogeny with kernel `(x0, 0)` by
/// Vélu's formulas, composed with the isomorphism `(X, Y) ↦ (u²X, u³Y)`
/// from its codomain back to the curve.  Exists over `F_p` when the
/// codomain is `F_p`-isomorphic to the curve — on a CM curve whose
/// order has an element of norm 2 (`D = −7, −8`, and `1 + i` on
/// `D = −4`).
#[derive(Clone, Debug, Serialize)]
pub struct VeluDegree2 {
    pub x0: u64,
    /// Vélu's `t = 3x0² + a`.
    pub t: u64,
    pub u2: u64,
    pub u3: u64,
    pub eigenvalue: u64,
    /// The trace of the endomorphism: `φ² − trace·φ + 2 = 0`.
    pub trace: i64,
}

impl Endomorphism<PrimeCurve> for VeluDegree2 {
    fn name(&self) -> String {
        format!("velu2[x0={}, trace={}]", self.x0, self.trace)
    }
    fn degree(&self) -> u64 {
        2
    }
    fn eigenvalue(&self) -> u64 {
        self.eigenvalue
    }
    fn apply(&self, g: &PrimeCurve, pt: PrimePoint) -> PrimePoint {
        if pt.infinity || pt.x == self.x0 {
            return PrimePoint::INFINITY;
        }
        let p = g.p;
        let d = subm(pt.x, self.x0, p);
        let inv = inv_mod(d, p);
        let inv2 = mulm(inv, inv, p);
        let xx = addm(pt.x, mulm(self.t, inv, p), p);
        let yy = mulm(pt.y, subm(1, mulm(self.t, inv2, p), p), p);
        PrimePoint::affine(mulm(self.u2, xx, p), mulm(self.u3, yy, p))
    }
}

/// The rational isomorphisms `(X, Y) ↦ (u²X, u³Y)` from
/// `y² = x³ + a₂x + b₂` to `y² = x³ + ax + b`, as `(u², u³)` pairs:
/// none when the curves are not `F_p`-isomorphic (a twist, or a
/// different `j`), otherwise both signs of `u`.
pub fn isomorphism_scalings(p: u64, a: u64, b: u64, a2: u64, b2: u64) -> Vec<(u64, u64)> {
    let u2_candidates: Vec<u64> = if a != 0 && b != 0 {
        if a2 == 0 || b2 == 0 {
            return Vec::new();
        }
        vec![mulm(mulm(b, a2, p), inv_mod(mulm(a, b2, p), p), p)]
    } else if b == 0 {
        if a2 == 0 || b2 != 0 {
            return Vec::new();
        }
        // u⁴ = a / a₂
        poly_roots_fp(&[negm(mulm(a, inv_mod(a2, p), p), p), 0, 1], p, 3)
    } else {
        if b2 == 0 || a2 != 0 {
            return Vec::new();
        }
        // u⁶ = b / b₂
        poly_roots_fp(&[negm(mulm(b, inv_mod(b2, p), p), p), 0, 0, 1], p, 3)
    };
    let mut out = Vec::new();
    for u2 in u2_candidates {
        if mulm(mulm(u2, u2, p), a2, p) != a || mulm(mulm(mulm(u2, u2, p), u2, p), b2, p) != b {
            continue;
        }
        let Some(u) = sqrt_mod(u2, p) else {
            continue; // the isomorphism is over F_{p²}: a twist, not rational
        };
        for uu in [u, p - u] {
            out.push((u2, mulm(u2, uu, p)));
        }
    }
    out
}

/// The eigenvalue of a degree-`d` endomorphism on `⟨G⟩` from its image
/// of `G`, among the roots of `λ² − tλ + d` for `t² < 4d`: `(trace, λ)`.
fn eigenvalue_of_degree(
    inst: &PrimeInstance,
    image_of_g: PrimePoint,
    d: u64,
) -> Option<(i64, u64)> {
    let r = inst.r;
    let g = inst.generator_point();
    let mut ops = GroupOps::default();
    let half = inv_mod(2, r);
    let tmax = ((4 * d) as f64).sqrt() as i64;
    for t in -tmax..=tmax {
        if (t * t) as u64 >= 4 * d {
            continue;
        }
        let tm = t.rem_euclid(r as i64) as u64;
        let disc = subm(mulm(tm, tm, r), (4 * d) % r, r);
        let Some(sq) = sqrt_mod(disc, r) else {
            continue;
        };
        for l in [
            mulm(addm(tm, sq, r), half, r),
            mulm(subm(tm, sq, r), half, r),
        ] {
            if inst.curve.mul(&mut ops, g, l) == image_of_g {
                return Some((t, l));
            }
        }
    }
    None
}

/// Every rational degree-2 endomorphism of the instance's curve found
/// through its rational 2-torsion points, each verified on `G` with an
/// eigenvalue among the roots of `λ² − tλ + 2` for `|t| ≤ 2`.  Empty
/// on a curve with no rational 2-torsion, or whose 2-isogenous curves
/// are not isomorphic to it over `F_p` (every generic curve).
pub fn velu_degree2_endomorphisms(inst: &PrimeInstance) -> Vec<VeluDegree2> {
    let curve = &inst.curve;
    let (p, a, b) = (curve.p, curve.a, curve.b);
    let mut out = Vec::new();
    let roots = poly_roots_fp(&[b, a, 0, 1], p, 7);
    let g = inst.generator_point();
    for x0 in roots {
        let t = addm(mulm(3, mulm(x0, x0, p), p), a, p);
        let w = mulm(x0, t, p);
        let a2 = subm(a, mulm(5, t, p), p);
        let b2 = subm(b, mulm(7, w, p), p);
        for (u2, u3) in isomorphism_scalings(p, a, b, a2, b2) {
            let mut endo = VeluDegree2 {
                x0,
                t,
                u2,
                u3,
                eigenvalue: 0,
                trace: 0,
            };
            let img = endo.apply(curve, g);
            if !curve.is_on_curve(img) {
                continue;
            }
            if let Some((tr, l)) = eigenvalue_of_degree(inst, img, 2) {
                endo.eigenvalue = l;
                endo.trace = tr;
                out.push(endo);
            }
        }
    }
    out
}

// ── Degree-3 CM endomorphisms by Vélu (type C) ─────────────────────

/// A degree-3 endomorphism: the 3-isogeny with kernel `{O, ±Q}`,
/// `Q = (x0, y0)` with `x0 ∈ F_p` a root of the 3-division polynomial
/// (`y0` may lie in `F_{p²}`; only `y0²` enters the formulas), by
/// Vélu's formulas for an odd-order kernel, composed with the
/// isomorphism back to the curve.  Exists over `F_p` when the CM order
/// has an element of norm 3: `D = −11` (`φ² − φ + 3 = 0`) and `√−3` on
/// `j = 0` (`φ² + 3 = 0`, kernel `x0 = 0`).
#[derive(Clone, Debug, Serialize)]
pub struct VeluDegree3 {
    pub x0: u64,
    /// `y0² = x0³ + a x0 + b`.
    pub y0_sq: u64,
    /// Vélu's `g^x = 3x0² + a`, `t = 2g^x`, `u = 4y0²`.
    pub gx: u64,
    pub t: u64,
    pub u: u64,
    pub u2: u64,
    pub u3: u64,
    pub eigenvalue: u64,
    /// `φ² − trace·φ + 3 = 0`.
    pub trace: i64,
}

impl Endomorphism<PrimeCurve> for VeluDegree3 {
    fn name(&self) -> String {
        format!("velu3[x0={}, trace={}]", self.x0, self.trace)
    }
    fn degree(&self) -> u64 {
        3
    }
    fn eigenvalue(&self) -> u64 {
        self.eigenvalue
    }
    fn apply(&self, g: &PrimeCurve, pt: PrimePoint) -> PrimePoint {
        if pt.infinity || pt.x == self.x0 {
            return PrimePoint::INFINITY;
        }
        let p = g.p;
        let inv = inv_mod(subm(pt.x, self.x0, p), p);
        let inv2 = mulm(inv, inv, p);
        let inv3 = mulm(inv2, inv, p);
        let xx = addm(
            addm(pt.x, mulm(self.t, inv, p), p),
            mulm(self.u, inv2, p),
            p,
        );
        let factor = subm(
            subm(1, mulm(2, mulm(self.u, inv3, p), p), p),
            mulm(2, mulm(self.gx, inv2, p), p),
            p,
        );
        let yy = mulm(pt.y, factor, p);
        PrimePoint::affine(mulm(self.u2, xx, p), mulm(self.u3, yy, p))
    }
}

/// Every rational degree-3 endomorphism of the instance's curve found
/// through the `F_p`-rational roots of its 3-division polynomial
/// `3x⁴ + 6ax² + 12bx − a²`, each verified on `G`.
pub fn velu_degree3_endomorphisms(inst: &PrimeInstance) -> Vec<VeluDegree3> {
    let curve = &inst.curve;
    let (p, a, b) = (curve.p, curve.a, curve.b);
    let mut out = Vec::new();
    let psi3 = [negm(mulm(a, a, p), p), mulm(12, b, p), mulm(6, a, p), 0, 3];
    let g = inst.generator_point();
    for x0 in poly_roots_fp(&psi3, p, 11) {
        let y0_sq = curve.rhs(x0);
        let gx = addm(mulm(3, mulm(x0, x0, p), p), a, p);
        let t = mulm(2, gx, p);
        let u = mulm(4, y0_sq, p);
        let w = addm(u, mulm(x0, t, p), p);
        let a2 = subm(a, mulm(5, t, p), p);
        let b2 = subm(b, mulm(7, w, p), p);
        for (u2, u3) in isomorphism_scalings(p, a, b, a2, b2) {
            let mut endo = VeluDegree3 {
                x0,
                y0_sq,
                gx,
                t,
                u,
                u2,
                u3,
                eigenvalue: 0,
                trace: 0,
            };
            let img = endo.apply(curve, g);
            if !curve.is_on_curve(img) {
                continue;
            }
            if let Some((tr, l)) = eigenvalue_of_degree(inst, img, 3) {
                endo.eigenvalue = l;
                endo.trace = tr;
                out.push(endo);
            }
        }
    }
    out
}

// ── Rho folded by the same group (E6) ──────────────────────────────

/// Classes of a Pollard walk under the finite group generated by a
/// list of endomorphisms: the representative of a point is the
/// least-keyed point of its orbit, with the scalar `μ` (a product of
/// eigenvalues) such that `rep = [μ]P`.  This is the matched rho
/// reference for a base folded by the same generators — the `√A`
/// that AGENTS.md §1 says a generic algorithm already takes.
pub struct EndomorphismClasses<'a, G: CountedGroup> {
    pub gens: Vec<&'a dyn Endomorphism<G>>,
    pub r: u64,
    /// The orbit length of the generator: the `A` of the floor.
    pub group_order: u32,
    max_orbit: usize,
}

impl<'a, G: CountedGroup> EndomorphismClasses<'a, G> {
    /// Build the classes and measure the group's order on `generator`.
    pub fn new(
        g: &G,
        generator: G::Elt,
        r: u64,
        gens: Vec<&'a dyn Endomorphism<G>>,
    ) -> Result<Self, String> {
        let mut classes = Self {
            gens,
            r,
            group_order: 1,
            max_orbit: 256,
        };
        let orbit = classes.orbit(g, generator)?;
        classes.group_order = orbit.len() as u32;
        Ok(classes)
    }

    /// Every `(Q, μ)` with `Q = [μ]P` in the orbit of `P`.
    pub fn orbit(&self, g: &G, p: G::Elt) -> Result<Vec<(G::Elt, u64)>, String> {
        let mut out: Vec<(G::Elt, u64)> = vec![(p, 1)];
        let mut i = 0usize;
        while i < out.len() {
            let (pt, c) = out[i];
            for e in &self.gens {
                let img = e.apply(g, pt);
                let coef = mulm(c, e.eigenvalue(), self.r);
                if let Some(&(_, c2)) = out.iter().find(|(q, _)| *q == img) {
                    if c2 != coef {
                        return Err(format!(
                            "{} reaches a point with two eigenvalue products",
                            e.name()
                        ));
                    }
                } else {
                    out.push((img, coef));
                    if out.len() > self.max_orbit {
                        return Err(
                            "the orbit does not close: a generator has infinite order".into()
                        );
                    }
                }
            }
            i += 1;
        }
        Ok(out)
    }
}

impl<G: CountedGroup> crate::cryptanalysis::ic_boundary::RhoClasses<G>
    for EndomorphismClasses<'_, G>
{
    fn automorphisms(&self) -> u32 {
        self.group_order
    }
    fn canon(&self, g: &G, _ops: &mut GroupOps, p: G::Elt) -> (G::Elt, u64) {
        let orbit = match self.orbit(g, p) {
            Ok(o) => o,
            Err(_) => return (p, 1),
        };
        orbit
            .into_iter()
            .min_by_key(|(q, _)| g.key(q))
            .expect("the orbit holds p")
    }
    fn method(&self) -> &'static str {
        "endomorphism-folded r-adding walk: least-keyed orbit representative, look-ahead, short-cycle escape by doubling, distinguished points, stride starts"
    }
}

/// A counted rho whose classes are the orbits of `gens`: the matched
/// reference for a base folded by the same generators.
pub fn rho_reference_folded<G: CountedGroup>(
    g: &G,
    generator: G::Elt,
    target: G::Elt,
    r: u64,
    seed: u64,
    max_steps: u64,
    gens: &[&dyn Endomorphism<G>],
) -> Result<crate::cryptanalysis::ic_boundary::RhoResult, String> {
    let classes = EndomorphismClasses::new(g, generator, r, gens.to_vec())?;
    Ok(crate::cryptanalysis::ic_boundary::rho_walk_with(
        g,
        &classes,
        generator,
        target,
        r,
        seed,
        max_steps,
        crate::cryptanalysis::ic_boundary::RhoWalk::negation(),
    ))
}

// ── Non-ψ-invariant GLV slot-typed Kummer partitioning (j = 0) ──────

/// Non-`ψ`-invariant GLV slot-typed Kummer factor base `F_0 × ζ·F_0 × ζ²·F_0`
/// on a `j = 0` curve `E / F_p: y² = x³ + b` (`p ≡ 1 mod 3`, `2^t | (p − 1)`).
///
/// Choosing a shifted Kummer coset `F_0 = {c + z_k : z_k^(2^t) = 1}` so that
/// `F_0`, `ζ·F_0`, and `ζ²·F_0` are **pairwise disjoint** breaks the `S_3`
/// permutation stabilizer on `m = 3` Semaev queries `(x_0, x_1, x_2) ∈ F_0 × ζ·F_0 × ζ²·F_0`
/// (`qdim: 6 → 1` on generic planted 3-sums), while keeping **only `|F_0|` (`B/2`)
/// unknown discrete-log columns** because `P = ψ^s(P_0)` (`s ∈ {0, 1, 2}`, `P_0 ∈ F_0`)
/// satisfies `log_G([h]P) ≡ λ^s · log_G([h]P_0) (mod r)`.
#[derive(Clone)]
pub struct J0SlotTypedKummer {
    pub p: u64,
    pub b_curve: u64,
    pub r: u64,
    pub cofactor: u64,
    pub t: usize,
    pub zeta: u64,
    pub lambda: u64,
    pub shift_c: u64,
    pub roots_2pow_t: Vec<u64>,
    pub slot_abscissae: [Vec<u64>; 3],
    /// Shared negation-folded factor base on `F_0` (`<= 2^t` columns).
    pub base_f0: FactorBase<PrimePoint>,
}

impl J0SlotTypedKummer {
    /// Construct a pairwise-disjoint shifted Kummer slot partition
    /// `F_0 × ζ·F_0 × ζ²·F_0` on a `j = 0` [`PrimeInstance`], requiring at least
    /// `min_lifted` abscissae of `F_0` to lift to `E(F_p)`.
    pub fn build(inst: &PrimeInstance, t: usize, min_lifted: usize) -> Result<Self, String> {
        if inst.curve.a != 0 {
            return Err("J0SlotTypedKummer requires a j = 0 curve (a = 0)".into());
        }
        if !(1..=12).contains(&t) {
            return Err(format!("Kummer tower depth t={t} must be in 1..=12"));
        }
        let p = inst.curve.p;
        let order = 1u64 << t;
        let z_gen = root_of_unity(order, p)
            .ok_or_else(|| format!("2^{t} = {order} does not divide p − 1 = {}", p - 1))?;
        let aut = j0_automorphism(inst)?;
        let zeta = aut.cx;
        let zeta2 = mulm(zeta, zeta, p);
        let lambda = aut.eigenvalue;

        let roots_2pow_t: Vec<u64> = (0..(order as usize))
            .map(|k| pow_mod(z_gen, k as u64, p))
            .collect();

        for c in 1..p {
            let s0: Vec<u64> = roots_2pow_t.iter().map(|&z| addm(c, z, p)).collect();
            if s0.contains(&0) {
                continue;
            }
            let s1: Vec<u64> = s0.iter().map(|&x| mulm(zeta, x, p)).collect();
            let s2: Vec<u64> = s0.iter().map(|&x| mulm(zeta2, x, p)).collect();

            let mut all = std::collections::HashSet::with_capacity(3 * s0.len());
            all.extend(s0.iter().copied());
            all.extend(s1.iter().copied());
            all.extend(s2.iter().copied());
            if all.len() != 3 * s0.len() {
                continue;
            }

            let mut seed_pts = Vec::new();
            for &x in &s0 {
                let rhs = addm(mulm(x, mulm(x, x, p), p), inst.curve.b, p);
                if let Some(y) = sqrt_mod(rhs, p) {
                    if y != 0 {
                        seed_pts.push(PrimePoint::affine(x, y));
                        seed_pts.push(PrimePoint::affine(x, p - y));
                    } else {
                        seed_pts.push(PrimePoint::affine(x, 0));
                    }
                }
            }
            let lifted_x = seed_pts
                .iter()
                .map(|pt| pt.x)
                .collect::<std::collections::HashSet<_>>()
                .len();
            if lifted_x < min_lifted {
                continue;
            }

            let neg = Negation { r: inst.r };
            let gens: Vec<&dyn Endomorphism<PrimeCurve>> = vec![&neg];
            let curve = &inst.curve;
            let (base_f0, _) = fold_by_endomorphisms(
                curve,
                inst.r,
                inst.cofactor,
                seed_pts,
                &gens,
                Closure::Strict,
                4,
                |pt| curve.key(pt),
                |pt| pt.x,
                String::new(),
            )?;

            return Ok(Self {
                p,
                b_curve: inst.curve.b,
                r: inst.r,
                cofactor: inst.cofactor,
                t,
                zeta,
                lambda,
                shift_c: c,
                roots_2pow_t,
                slot_abscissae: [s0, s1, s2],
                base_f0,
            });
        }
        Err(format!(
            "no shift c in F_{p} yielded pairwise-disjoint F_0, ζF_0, ζ²F_0 with >= {min_lifted} lifts"
        ))
    }

    fn build_m3_tower_s3_chain(
        &self,
        slot_scales: [u64; 3],
        xr: u64,
    ) -> (
        crate::cryptanalysis::f4_fp_tower::TowerRing,
        Vec<crate::cryptanalysis::f4_fp_tower::RPoly>,
    ) {
        use crate::cryptanalysis::f4_fp_tower::{RPoly, SquareRule, TowerRing};
        use std::collections::BTreeMap;

        let m = 3usize;
        let n_free = 1usize;
        let mut rules = Vec::with_capacity(m * self.t);
        for b in 0..m {
            for j in 0..self.t {
                let top = j + 1 == self.t;
                rules.push(SquareRule {
                    next: (!top).then_some((b * self.t + j + 1) as u8),
                    a: 0,
                    b: u64::from(!top),
                    c: 0,
                    d: u64::from(top),
                });
            }
        }
        let ring = TowerRing {
            p: self.p,
            rules,
            n_free,
        };
        let n = ring.n_vars();
        let p = self.p;

        let add_p = |a: &BTreeMap<Vec<u32>, u64>, b: &BTreeMap<Vec<u32>, u64>| {
            let mut out = a.clone();
            for (e, &c) in b {
                let slot = out.entry(e.clone()).or_insert(0);
                *slot = addm(*slot, c, p);
            }
            out.retain(|_, &mut v| v != 0);
            out
        };
        let scale_p = |a: &BTreeMap<Vec<u32>, u64>, k: u64| {
            let mut out = BTreeMap::new();
            let k = k % p;
            if k == 0 {
                return out;
            }
            for (e, &c) in a {
                let v = mulm(c, k, p);
                if v != 0 {
                    out.insert(e.clone(), v);
                }
            }
            out
        };
        let mul_p = |a: &BTreeMap<Vec<u32>, u64>, b: &BTreeMap<Vec<u32>, u64>| {
            let mut out = BTreeMap::new();
            for (e1, &c1) in a {
                for (e2, &c2) in b {
                    let e: Vec<u32> = e1.iter().zip(e2).map(|(u, v)| u + v).collect();
                    let slot = out.entry(e).or_insert(0);
                    *slot = addm(*slot, mulm(c1, c2, p), p);
                }
            }
            out.retain(|_, &mut v| v != 0);
            out
        };
        let cst = |val: u64| {
            let mut mp = BTreeMap::new();
            if !val.is_multiple_of(p) {
                mp.insert(vec![0u32; n], val % p);
            }
            mp
        };
        // On j = 0 (`a = 0`): S_3(X, Y, U) = (X - Y)^2 U^2 - 2[(X + Y)(X Y) + 2b] U + (X Y)^2 - 4b(X + Y).
        let s3_j0 = |x: &BTreeMap<Vec<u32>, u64>,
                     y: &BTreeMap<Vec<u32>, u64>,
                     u: &BTreeMap<Vec<u32>, u64>| {
            let d = add_p(x, &scale_p(y, p - 1));
            let s = add_p(x, y);
            let pr = mul_p(x, y);
            let t2 = mul_p(&mul_p(&d, &d), &mul_p(u, u));
            let mid = add_p(&mul_p(&s, &pr), &cst(mulm(2, self.b_curve, p)));
            let t1 = scale_p(&mul_p(&mid, u), p - 2);
            let t0 = add_p(
                &mul_p(&pr, &pr),
                &scale_p(&s, subm(0, mulm(4, self.b_curve, p), p)),
            );
            add_p(&add_p(&t2, &t1), &t0)
        };

        let leaf_x = |slot: usize| {
            let sc = slot_scales[slot];
            let mut mp = BTreeMap::new();
            let c0 = mulm(sc, self.shift_c, p);
            if c0 != 0 {
                mp.insert(vec![0u32; n], c0);
            }
            let mut e = vec![0u32; n];
            e[slot * self.t] = 1;
            mp.insert(e, sc % p);
            mp
        };
        let mut u_free = BTreeMap::new();
        let mut eu = vec![0u32; n];
        eu[m * self.t] = 1;
        u_free.insert(eu, 1);
        let xr_cst = cst(xr);

        let eq0: Vec<(Vec<u32>, u64)> =
            s3_j0(&leaf_x(0), &leaf_x(1), &u_free).into_iter().collect();
        let eq1: Vec<(Vec<u32>, u64)> = s3_j0(&u_free, &leaf_x(2), &xr_cst).into_iter().collect();
        let polys: Vec<RPoly> = vec![ring.from_raw(&eq0), ring.from_raw(&eq1)];
        (ring, polys)
    }

    /// Homogeneous `F_0 × F_0 × F_0` `m = 3` Semaev `S_3`-chain system (`S_3` stabilizer of order 6).
    pub fn homogeneous_f4_system(
        &self,
        xr: u64,
    ) -> (
        crate::cryptanalysis::f4_fp_tower::TowerRing,
        Vec<crate::cryptanalysis::f4_fp_tower::RPoly>,
    ) {
        self.build_m3_tower_s3_chain([1, 1, 1], xr)
    }

    /// Slot-typed `F_0 × ζ·F_0 × ζ²·F_0` `m = 3` Semaev `S_3`-chain system (`qdim: 6 → 1`).
    pub fn slot_typed_f4_system(
        &self,
        xr: u64,
    ) -> (
        crate::cryptanalysis::f4_fp_tower::TowerRing,
        Vec<crate::cryptanalysis::f4_fp_tower::RPoly>,
    ) {
        let zeta2 = mulm(self.zeta, self.zeta, self.p);
        self.build_m3_tower_s3_chain([1, self.zeta, zeta2], xr)
    }

    /// Map a point `pt ∈ ψ^slot(F_0)` (`slot ∈ {0, 1, 2}`) onto the shared `|F_0|`
    /// discrete-log column `(col_index, coeff_mod_r)` using `ψ(P) = [λ]P` on `⟨G⟩`.
    pub fn slot_relation_entry(
        &self,
        curve: &PrimeCurve,
        slot: usize,
        pt: PrimePoint,
    ) -> Result<(usize, u64), String> {
        if slot >= 3 || pt.infinity {
            return Err("invalid slot index or point at infinity".into());
        }
        let inv_scale = match slot {
            0 => 1,
            1 => mulm(self.zeta, self.zeta, self.p), // ζ^{-1} = ζ^2
            2 => self.zeta,                          // ζ^{-2} = ζ
            _ => unreachable!(),
        };
        let p0 = PrimePoint::affine(mulm(inv_scale, pt.x, self.p), pt.y);
        let idx = self
            .base_f0
            .index_of_key(curve.key(&p0))
            .ok_or_else(|| format!("pullback point {p0:?} not found in shared F_0 base"))?;
        let col = self.base_f0.col_of[idx];
        let base_weight = self.base_f0.coef_of[idx];
        let slot_eig = match slot {
            0 => 1,
            1 => self.lambda,
            2 => mulm(self.lambda, self.lambda, self.r),
            _ => unreachable!(),
        };
        Ok((col, mulm(base_weight, slot_eig, self.r)))
    }
}

// ── Tests ──────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ic_boundary::{
        collect_and_solve, rho_reference, RestartPool, TargetSource,
    };
    use crate::cryptanalysis::ic_framework::plugins::SubtractOracle;
    use crate::cryptanalysis::ic_framework::stages::{DecompositionOracle, InstanceCtx, Params};

    fn ctx_for(inst: &PrimeInstance, planted: u64) -> InstanceCtx<'_, PrimeCurve> {
        let mut ops = GroupOps::default();
        let g = inst.generator_point();
        InstanceCtx {
            group: &inst.curve,
            generator: g,
            target: inst.curve.mul(&mut ops, g, planted),
            r: inst.r,
            cofactor: inst.cofactor,
            group_order: inst.group_order,
            name: inst.name.clone(),
            field_degree: None,
        }
    }

    /// Run the shared relation loop with the `subtract` oracle over a
    /// base and return the recovered logarithm.
    fn solve_over(inst: &PrimeInstance, fb: &FactorBase<PrimePoint>, planted: u64) -> Option<u64> {
        let ctx = ctx_for(inst, planted);
        let mut oracle = SubtractOracle;
        oracle
            .prepare(&ctx, fb, &Params::default(), &mut GroupOps::default())
            .unwrap();
        let out = collect_and_solve(
            &inst.curve,
            ctx.generator,
            ctx.target,
            inst.r,
            inst.cofactor,
            fb,
            11,
            4_000_000,
            TargetSource::Walk,
            RestartPool::Lazy,
            |ops, ctr, pt| oracle.decompose(&ctx, fb, ops, ctr, pt),
        );
        assert!(out.verified || out.recovered.is_none());
        out.recovered
    }

    #[test]
    fn eigenvalue_order_is_the_multiplicative_order() {
        // 2 has order 10 mod 11; 3 has order 5; 10 has order 2.
        assert_eq!(eigenvalue_order(2, 11), 10);
        assert_eq!(eigenvalue_order(3, 11), 5);
        assert_eq!(eigenvalue_order(10, 11), 2);
        assert_eq!(eigenvalue_order(1, 11), 1);
    }

    #[test]
    fn cornacchia_finds_the_cm_representation() {
        // 4·31 = 124 = 11² + 3·1² (D = −3); 4·13 = 52 = 6² + 4·2² (D = −4).
        assert_eq!(cornacchia_4p(31, 3), Some((11, 1)));
        let (t, v) = cornacchia_4p(13, 4).unwrap();
        assert_eq!(t * t + 4 * v * v, 52);
        // p ≡ 2 (mod 3) has no D = −3 representation.
        assert_eq!(cornacchia_4p(11, 3), None);
    }

    #[test]
    fn poly_roots_finds_every_root_of_a_split_cubic() {
        // (x − 2)(x − 5)(x − 9) over F_101.
        let p = 101;
        let mut muls = 0u64;
        let f = poly_mul(
            &poly_mul(&[p - 2, 1], &[p - 5, 1], p, &mut muls),
            &[p - 9, 1],
            p,
            &mut muls,
        );
        assert_eq!(poly_roots_fp(&f, p, 1), vec![2, 5, 9]);
        // x² + 1 over F_7 (7 ≡ 3 mod 4) has no root.
        assert!(poly_roots_fp(&[1, 0, 1], 7, 1).is_empty());
        // x² + 1 over F_13 has roots 5 and 8.
        assert_eq!(poly_roots_fp(&[1, 0, 1], 13, 1), vec![5, 8]);
    }

    #[test]
    fn observed_random_sampler_matches_pinned_rand_output_and_state() {
        let bounds = [
            1,
            2,
            3,
            5,
            101,
            65_535,
            65_536,
            65_537,
            1u64 << 63,
            (1u64 << 63) + 1,
            u64::MAX,
        ];
        for seed in [0, 1, 7, 0x524f_4f54, u64::MAX] {
            for upper in bounds {
                let mut reference = StdRng::seed_from_u64(seed);
                let mut observed = StdRng::seed_from_u64(seed);
                for sample in 0..64 {
                    let expected = reference.gen_range(0..upper);
                    let mut events = Vec::new();
                    let actual = root_random_below_observed(
                        &mut observed,
                        upper,
                        &mut |operation| {
                            events.push(operation);
                            Ok::<(), std::convert::Infallible>(())
                        },
                        &mut |_| Ok::<(), std::convert::Infallible>(()),
                    )
                    .unwrap();
                    assert_eq!(
                        actual, expected,
                        "seed={seed} upper={upper} sample={sample}"
                    );
                    assert_eq!(events.first(), Some(&RootRandomOperation::Draw));
                    assert_eq!(events.last(), Some(&RootRandomOperation::Draw));
                    assert_eq!(
                        events
                            .iter()
                            .filter(|event| **event == RootRandomOperation::Draw)
                            .count(),
                        events
                            .iter()
                            .filter(|event| **event == RootRandomOperation::Rejection)
                            .count()
                            + 1
                    );

                    let mut reference_probe = reference.clone();
                    let mut observed_probe = observed.clone();
                    assert_eq!(
                        observed_probe.next_u64(),
                        reference_probe.next_u64(),
                        "state seed={seed} upper={upper} sample={sample}"
                    );
                }
            }
        }
    }

    #[test]
    fn observed_cubic_random_stream_is_frozen() {
        let mut rng = StdRng::seed_from_u64(1 ^ 0x524f_4f54);
        let mut sampler_events = Vec::new();
        let mut deltas = Vec::new();
        for _ in 0..3 {
            deltas.push(
                root_random_below_observed(
                    &mut rng,
                    101,
                    &mut |operation| {
                        sampler_events.push(operation);
                        Ok::<(), std::convert::Infallible>(())
                    },
                    &mut |_| Ok::<(), std::convert::Infallible>(()),
                )
                .unwrap(),
            );
        }
        let expected_events = vec![
            RootRandomOperation::Draw,
            RootRandomOperation::Rejection,
            RootRandomOperation::Draw,
            RootRandomOperation::Draw,
            RootRandomOperation::Draw,
        ];
        assert_eq!(deltas, vec![29, 94, 24]);
        assert_eq!(sampler_events, expected_events);

        let mut kernel_events = Vec::new();
        let roots = poly_roots_fp_observed_with_random_until(
            &[11, 73, 85, 1],
            101,
            1,
            None,
            &mut |_| Ok::<(), std::convert::Infallible>(()),
            &mut |operation| {
                kernel_events.push(operation);
                Ok::<(), std::convert::Infallible>(())
            },
        )
        .unwrap()
        .unwrap();
        assert_eq!(roots, vec![2, 5, 9]);
        assert_eq!(kernel_events, expected_events);
    }

    #[test]
    fn observed_random_early_paths_emit_no_events() {
        let cases = [
            (&[][..], 101, Vec::new()),
            (&[7][..], 101, Vec::new()),
            (&[100, 1][..], 101, vec![1]),
            (&[0, 1, 1][..], 2, vec![0, 1]),
        ];
        for (index, (polynomial, p, expected_roots)) in cases.into_iter().enumerate() {
            let mut events = Vec::new();
            let roots = poly_roots_fp_observed_with_random_until(
                polynomial,
                p,
                3,
                None,
                &mut |_| Ok::<(), std::convert::Infallible>(()),
                &mut |operation| {
                    events.push(operation);
                    Ok::<(), std::convert::Infallible>(())
                },
            )
            .unwrap()
            .unwrap();
            assert_eq!(roots, expected_roots, "case {index}");
            assert!(events.is_empty(), "case {index}");
        }

        let mut events = Vec::new();
        let expired = poly_roots_fp_observed_with_random_until(
            &[11, 73, 85, 1],
            101,
            1,
            Some(std::time::Instant::now() - std::time::Duration::from_secs(1)),
            &mut |_| Ok::<(), std::convert::Infallible>(()),
            &mut |operation| {
                events.push(operation);
                Ok::<(), std::convert::Infallible>(())
            },
        )
        .unwrap();
        assert_eq!(expired, None);
        assert!(events.is_empty());
    }

    #[test]
    fn observed_random_refusals_preserve_exact_rng_prefix() {
        let seed = 1 ^ 0x524f_4f54;

        let mut draw_rng = StdRng::seed_from_u64(seed);
        let mut untouched = draw_rng.clone();
        let mut draw_events = Vec::new();
        let refused_draw = root_random_below_observed(
            &mut draw_rng,
            101,
            &mut |operation| {
                draw_events.push(operation);
                Err::<(), _>("draw refused")
            },
            &mut |_| Ok::<(), &'static str>(()),
        );
        assert_eq!(refused_draw, Err("draw refused"));
        assert_eq!(draw_events, vec![RootRandomOperation::Draw]);
        assert_eq!(draw_rng.next_u64(), untouched.next_u64());

        let mut rejection_rng = StdRng::seed_from_u64(seed);
        let mut one_word_reference = rejection_rng.clone();
        let first = one_word_reference.next_u64();
        let zone = (101u64 << 101u64.leading_zeros()).wrapping_sub(1);
        let low = (u128::from(first) * 101u128) as u64;
        assert!(low > zone, "the frozen first word must reject");
        let expected_next = one_word_reference.next_u64();
        let mut rejection_events = Vec::new();
        let refused_rejection = root_random_below_observed(
            &mut rejection_rng,
            101,
            &mut |operation| {
                rejection_events.push(operation);
                if operation == RootRandomOperation::Rejection {
                    Err("rejection refused")
                } else {
                    Ok(())
                }
            },
            &mut |_| Ok::<(), &'static str>(()),
        );
        assert_eq!(refused_rejection, Err("rejection refused"));
        assert_eq!(
            rejection_events,
            vec![RootRandomOperation::Draw, RootRandomOperation::Rejection]
        );
        assert_eq!(rejection_rng.next_u64(), expected_next);
    }

    #[test]
    fn observed_root_control_trace_is_frozen_and_fallible() {
        use sha2::{Digest, Sha256};

        const CUBIC: [u64; 4] = [11, 73, 85, 1];
        const EXPECTED_HISTOGRAM: [usize; 36] = [
            4, 115, 38, 38, 118, 80, 265, 95, 49, 217, 8, 4, 13, 29, 25, 25, 1, 1, 1, 0, 0, 0, 1,
            1, 1, 7, 6, 6, 3, 3, 3, 2, 7, 5, 15, 1,
        ];

        let run = |stop: Option<usize>| {
            let mut trace = Vec::new();
            let mut deadline_polls = 0usize;
            let mut deadline = |_| {
                deadline_polls += 1;
                Ok::<bool, &'static str>(false)
            };
            let result = poly_roots_fp_observed_with_random_deadline_and_control_until(
                &CUBIC,
                101,
                1,
                &mut deadline,
                &mut |_| Ok::<(), &'static str>(()),
                &mut |_| Ok::<(), &'static str>(()),
                &mut |site| {
                    trace.push(site);
                    if stop == Some(trace.len()) {
                        Err("control refused")
                    } else {
                        Ok(())
                    }
                },
            );
            (result, trace, deadline_polls)
        };

        let (success, expected, deadline_polls) = run(None);
        assert_eq!(success.unwrap().unwrap(), vec![2, 5, 9]);
        assert_eq!(expected.len(), 1187);
        assert_eq!(deadline_polls, 33);

        let mut histogram = [0usize; 36];
        let mut fingerprint = 0xcbf2_9ce4_8422_2325u64;
        for site in &expected {
            histogram[*site as usize] += 1;
            fingerprint ^= u64::from(*site as u8);
            fingerprint = fingerprint.wrapping_mul(0x100_0000_01b3);
        }
        assert_eq!(histogram, EXPECTED_HISTOGRAM);
        assert_eq!(fingerprint, 0xf929_9ec7_bc85_6916);
        let trace_bytes: Vec<u8> = expected.iter().map(|site| *site as u8).collect();
        assert_eq!(
            hex::encode(Sha256::digest(&trace_bytes)),
            "96153810c329af8d10a8f41d8e2f628a45dd58c0b3f0ced18a4757a27b41b555"
        );

        // Ordinal eight is the first nested power deadline predicate. Its
        // refusal retains only the earlier kernel-entry poll.
        let (nested_refusal, nested_prefix, nested_deadline_polls) = run(Some(8));
        assert_eq!(nested_refusal, Err("control refused"));
        assert_eq!(nested_prefix, expected[..8]);
        assert_eq!(nested_deadline_polls, 1);

        // Every represented decision is individually refusable. The refused
        // site is observed, but its predicate/match and all later work are not.
        for stop in 1..=expected.len() {
            let (refused, prefix, _) = run(Some(stop));
            assert_eq!(refused, Err("control refused"), "refusal ordinal {stop}");
            assert_eq!(prefix, expected[..stop], "refusal ordinal {stop}");
        }
        let (sentinel, trace, sentinel_deadline_polls) = run(Some(expected.len() + 1));
        assert_eq!(sentinel.unwrap().unwrap(), vec![2, 5, 9]);
        assert_eq!(trace, expected);
        assert_eq!(sentinel_deadline_polls, 33);

        let early_cases = [
            (
                &[][..],
                101,
                Vec::new(),
                vec![
                    RootControlSite::KernelEntryDeadlineExpired,
                    RootControlSite::TrimTrailingZero,
                    RootControlSite::KernelConstantOrZero,
                ],
            ),
            (
                &[7][..],
                101,
                Vec::new(),
                vec![
                    RootControlSite::KernelEntryDeadlineExpired,
                    RootControlSite::TrimTrailingZero,
                    RootControlSite::KernelConstantOrZero,
                ],
            ),
            (
                &[0][..],
                101,
                Vec::new(),
                vec![
                    RootControlSite::KernelEntryDeadlineExpired,
                    RootControlSite::TrimTrailingZero,
                    RootControlSite::TrimTrailingZero,
                    RootControlSite::KernelConstantOrZero,
                ],
            ),
            (
                &[100, 1][..],
                101,
                vec![1],
                vec![
                    RootControlSite::KernelEntryDeadlineExpired,
                    RootControlSite::TrimTrailingZero,
                    RootControlSite::KernelConstantOrZero,
                    RootControlSite::KernelCharacteristicTwo,
                    RootControlSite::KernelLinear,
                ],
            ),
            (
                &[0, 1, 1][..],
                2,
                vec![0, 1],
                vec![
                    RootControlSite::KernelEntryDeadlineExpired,
                    RootControlSite::TrimTrailingZero,
                    RootControlSite::KernelConstantOrZero,
                    RootControlSite::KernelCharacteristicTwo,
                    RootControlSite::CharacteristicTwoValueLoop,
                    RootControlSite::CharacteristicTwoCoefficientLoop,
                    RootControlSite::CharacteristicTwoCoefficientLoop,
                    RootControlSite::CharacteristicTwoCoefficientLoop,
                    RootControlSite::CharacteristicTwoCoefficientLoop,
                    RootControlSite::CharacteristicTwoIsRoot,
                    RootControlSite::CharacteristicTwoValueLoop,
                    RootControlSite::CharacteristicTwoCoefficientLoop,
                    RootControlSite::CharacteristicTwoCoefficientLoop,
                    RootControlSite::CharacteristicTwoCoefficientLoop,
                    RootControlSite::CharacteristicTwoCoefficientLoop,
                    RootControlSite::CharacteristicTwoIsRoot,
                    RootControlSite::CharacteristicTwoValueLoop,
                ],
            ),
        ];
        for (index, (polynomial, p, expected_roots, expected_trace)) in
            early_cases.into_iter().enumerate()
        {
            let mut trace = Vec::new();
            let mut deadline = |_| Ok::<bool, std::convert::Infallible>(false);
            let roots = poly_roots_fp_observed_with_random_deadline_and_control_until(
                polynomial,
                p,
                3,
                &mut deadline,
                &mut |_| Ok::<(), std::convert::Infallible>(()),
                &mut |_| Ok::<(), std::convert::Infallible>(()),
                &mut |site| {
                    trace.push(site);
                    Ok::<(), std::convert::Infallible>(())
                },
            )
            .unwrap()
            .unwrap();
            assert_eq!(roots, expected_roots, "early case {index}");
            assert_eq!(trace, expected_trace, "early case {index}");
        }

        // Structural refusal precedes the deadline policy at a deadline
        // predicate site, while the acceptance decision follows RNG advance.
        let mut deadline_calls = 0usize;
        let mut deadline = |_| {
            deadline_calls += 1;
            Ok::<bool, &'static str>(false)
        };
        let refused = poly_roots_fp_observed_with_random_deadline_and_control_until(
            &CUBIC,
            101,
            1,
            &mut deadline,
            &mut |_| Ok::<(), &'static str>(()),
            &mut |_| Ok::<(), &'static str>(()),
            &mut |_| Err::<(), _>("control refused"),
        );
        assert_eq!(refused, Err("control refused"));
        assert_eq!(deadline_calls, 0);

        let mut expired_trace = Vec::new();
        let mut expired_deadline = |_| Ok::<bool, std::convert::Infallible>(true);
        let expired = poly_roots_fp_observed_with_random_deadline_and_control_until(
            &CUBIC,
            101,
            1,
            &mut expired_deadline,
            &mut |_| Ok::<(), std::convert::Infallible>(()),
            &mut |_| Ok::<(), std::convert::Infallible>(()),
            &mut |site| {
                expired_trace.push(site);
                Ok::<(), std::convert::Infallible>(())
            },
        )
        .unwrap();
        assert_eq!(expired, None);
        assert_eq!(
            expired_trace,
            vec![RootControlSite::KernelEntryDeadlineExpired]
        );

        let mut rng = StdRng::seed_from_u64(1 ^ 0x524f_4f54);
        let mut one_word_reference = rng.clone();
        one_word_reference.next_u64();
        let expected_next = one_word_reference.next_u64();
        let mut random_trace = Vec::new();
        let mut control_trace = Vec::new();
        let refused_acceptance = root_random_below_observed(
            &mut rng,
            101,
            &mut |operation| {
                random_trace.push(operation);
                Ok::<(), &'static str>(())
            },
            &mut |site| {
                control_trace.push(site);
                Err::<(), _>("control refused")
            },
        );
        assert_eq!(refused_acceptance, Err("control refused"));
        assert_eq!(random_trace, vec![RootRandomOperation::Draw]);
        assert_eq!(control_trace, vec![RootControlSite::RandomAccept]);
        assert_eq!(rng.next_u64(), expected_next);

        let mut workspace = VecRootWorkspace;
        let mut short_circuit_trace = Vec::new();
        let empty = poly_mul_observed_with_workspace(
            &[],
            &[1],
            101,
            &mut workspace,
            &mut |_| Ok::<(), std::convert::Infallible>(()),
            &mut |site| {
                short_circuit_trace.push(site);
                Ok::<(), std::convert::Infallible>(())
            },
        )
        .unwrap();
        assert!(empty.is_empty());
        assert_eq!(
            short_circuit_trace,
            vec![RootControlSite::MultiplyLeftEmpty]
        );
    }

    #[test]
    fn observed_deadline_trace_is_frozen_and_fallible() {
        const CUBIC: [u64; 4] = [11, 73, 85, 1];

        let mut expected = vec![RootDeadlineSite::KernelEntry];
        expected.extend(std::iter::repeat_n(
            RootDeadlineSite::FrobeniusPowIteration,
            7,
        ));
        for _ in 0..3 {
            expected.push(RootDeadlineSite::SplitFactor);
            expected.extend(std::iter::repeat_n(RootDeadlineSite::SplitPowIteration, 6));
        }
        expected.extend(std::iter::repeat_n(RootDeadlineSite::SplitFactor, 3));
        expected.push(RootDeadlineSite::KernelExit);
        assert_eq!(expected.len(), 33);

        let run = |stop: Option<usize>, refuse: bool| {
            let mut trace = Vec::new();
            let mut ordinal = 0usize;
            let mut deadline = |site| {
                ordinal += 1;
                trace.push(site);
                if stop == Some(ordinal) {
                    if refuse {
                        Err("deadline poll refused")
                    } else {
                        Ok(true)
                    }
                } else {
                    Ok(false)
                }
            };
            let result = poly_roots_fp_observed_with_random_and_deadline_until(
                &CUBIC,
                101,
                1,
                &mut deadline,
                &mut |_| Ok::<(), &'static str>(()),
                &mut |_| Ok::<(), &'static str>(()),
            );
            (result, trace)
        };

        let (success, trace) = run(None, false);
        assert_eq!(success.unwrap().unwrap(), vec![2, 5, 9]);
        assert_eq!(trace, expected);

        for stop in 1..=expected.len() {
            let (expired, trace) = run(Some(stop), false);
            assert_eq!(expired, Ok(None), "expiration ordinal {stop}");
            assert_eq!(trace, expected[..stop], "expiration ordinal {stop}");

            let (refused, trace) = run(Some(stop), true);
            assert_eq!(
                refused,
                Err("deadline poll refused"),
                "refusal ordinal {stop}"
            );
            assert_eq!(trace, expected[..stop], "refusal ordinal {stop}");
        }

        for (index, (polynomial, p, expected_roots)) in [
            (&[][..], 101, Vec::new()),
            (&[7][..], 101, Vec::new()),
            (&[100, 1][..], 101, vec![1]),
            (&[0, 1, 1][..], 2, vec![0, 1]),
        ]
        .into_iter()
        .enumerate()
        {
            let mut trace = Vec::new();
            let mut deadline = |site| {
                trace.push(site);
                Ok::<bool, std::convert::Infallible>(false)
            };
            let roots = poly_roots_fp_observed_with_random_and_deadline_until(
                polynomial,
                p,
                3,
                &mut deadline,
                &mut |_| Ok::<(), std::convert::Infallible>(()),
                &mut |_| Ok::<(), std::convert::Infallible>(()),
            )
            .unwrap()
            .unwrap();
            assert_eq!(roots, expected_roots, "case {index}");
            assert_eq!(trace, vec![RootDeadlineSite::KernelEntry], "case {index}");
        }
    }

    #[test]
    fn observed_linear_root_has_exact_operations_and_distinct_stops() {
        // x - 1 over F_101: invert the leading coefficient, multiply the
        // constant, then negate it.
        let mut operations = Vec::new();
        let roots = poly_roots_fp_observed_until(&[100, 1], 101, 7, None, &mut |operation| {
            operations.push(operation);
            Ok::<(), &'static str>(())
        })
        .unwrap()
        .unwrap();
        assert_eq!(roots, vec![1]);
        assert_eq!(roots.capacity(), 1, "linear legacy allocation stays exact");
        assert_eq!(
            operations,
            vec![
                RootFieldOperation::Inversion,
                RootFieldOperation::Multiplication,
                RootFieldOperation::Addition,
            ]
        );

        let mut prefix = Vec::new();
        let stopped = poly_roots_fp_observed_until(&[100, 1], 101, 7, None, &mut |operation| {
            prefix.push(operation);
            if operation == RootFieldOperation::Multiplication {
                Err("multiplication refused")
            } else {
                Ok(())
            }
        });
        assert_eq!(stopped, Err("multiplication refused"));
        assert_eq!(
            prefix,
            vec![
                RootFieldOperation::Inversion,
                RootFieldOperation::Multiplication,
            ]
        );

        let mut deadline_observations = 0usize;
        let expired = poly_roots_fp_observed_until(
            &[100, 1],
            101,
            7,
            Some(std::time::Instant::now() - std::time::Duration::from_secs(1)),
            &mut |_| {
                deadline_observations += 1;
                Ok::<(), ()>(())
            },
        );
        assert_eq!(expired, Ok(None));
        assert_eq!(deadline_observations, 0);
    }

    #[test]
    fn observed_powmod_internal_deadline_and_refusal_remain_distinct() {
        let mut deadline_operations = Vec::new();
        let expired = poly_powmod_observed(
            &[0, 1],
            101,
            &[1, 0, 1],
            101,
            Some(std::time::Instant::now() - std::time::Duration::from_secs(1)),
            &mut |operation| {
                deadline_operations.push(operation);
                Ok::<(), &'static str>(())
            },
        );
        assert_eq!(expired, Ok(None));
        // The base is reduced once before the exponent loop; the expired
        // loop poll prevents every multiply/square operation after that.
        assert_eq!(deadline_operations, vec![RootFieldOperation::Inversion]);

        let refused = poly_powmod_observed(&[0, 1], 3, &[1, 0, 1], 101, None, &mut |_| {
            Err::<(), _>("operation refused")
        });
        assert_eq!(refused, Err("operation refused"));
    }

    #[test]
    fn observed_characteristic_two_quadratic_has_exact_horner_trace() {
        // x^2 + x over F_2 has roots 0 and 1.  The dedicated p=2 path
        // evaluates three coefficients at each of two points, with one
        // multiplication followed by one addition for every Horner step.
        let mut operations = Vec::new();
        let roots = poly_roots_fp_observed_until(&[0, 1, 1], 2, 3, None, &mut |operation| {
            operations.push(operation);
            Ok::<(), std::convert::Infallible>(())
        })
        .unwrap()
        .unwrap();
        assert_eq!(roots, vec![0, 1]);
        let expected: Vec<_> = (0..6)
            .flat_map(|_| {
                [
                    RootFieldOperation::Multiplication,
                    RootFieldOperation::Addition,
                ]
            })
            .collect();
        assert_eq!(operations, expected);
    }

    #[test]
    fn counted_root_multiplications_match_the_observed_core() {
        let cases = [
            (vec![100, 1], 101, 7),
            // (x - 2)(x - 5)(x - 9) over F_101.
            (vec![11, 73, 85, 1], 101, 1),
            // The characteristic-two Horner branch also represents every
            // multiplication rather than treating evaluation as free.
            (vec![0, 1], 2, 3),
        ];
        for (index, (polynomial, p, seed)) in cases.into_iter().enumerate() {
            let mut observed_multiplications = 0u64;
            let observed =
                poly_roots_fp_observed_until(&polynomial, p, seed, None, &mut |operation| {
                    if operation == RootFieldOperation::Multiplication {
                        observed_multiplications += 1;
                    }
                    Ok::<(), std::convert::Infallible>(())
                })
                .unwrap()
                .unwrap();

            let mut counted_multiplications = 0u64;
            let counted = poly_roots_fp_counted_until(
                &polynomial,
                p,
                seed,
                &mut counted_multiplications,
                None,
            )
            .unwrap();
            assert_eq!(counted, observed, "root mismatch in case {index}");
            assert_eq!(
                counted_multiplications, observed_multiplications,
                "multiplication mismatch in case {index}"
            );
            assert!(counted_multiplications > 0, "empty count in case {index}");
        }

        let mut linear_multiplications = 0u64;
        assert_eq!(
            poly_roots_fp_counted(&[100, 1], 101, 7, &mut linear_multiplications),
            vec![1]
        );
        assert_eq!(linear_multiplications, 1);
    }

    #[test]
    fn j0_instance_has_a_verified_order_three_automorphism() {
        let inst = generate_cm_instance(CmFamily::J0, 16, 1, 1).unwrap();
        assert_eq!(inst.cofactor, 1);
        assert_eq!(inst.curve.a, 0);
        assert_eq!(inst.curve.p % 3, 1);
        let psi = j0_automorphism(&inst).unwrap();
        let check =
            verify_endomorphism(&inst.curve, inst.generator_point(), inst.r, &psi, 50, 1).unwrap();
        assert_eq!(check.eigenvalue_order, 3);
        assert_eq!(
            addm(
                addm(
                    mulm(psi.eigenvalue, psi.eigenvalue, inst.r),
                    psi.eigenvalue,
                    inst.r
                ),
                1,
                inst.r
            ),
            0,
            "λ² + λ + 1 ≡ 0"
        );
    }

    #[test]
    fn j1728_instance_has_a_verified_order_four_automorphism() {
        let inst = generate_cm_instance(CmFamily::J1728, 16, 2, 4).unwrap();
        assert!(
            inst.cofactor == 2 || inst.cofactor == 4,
            "(0, 0) is rational 2-torsion"
        );
        assert_eq!(inst.curve.b, 0);
        assert_eq!(inst.curve.p % 4, 1);
        let iota = j1728_automorphism(&inst).unwrap();
        let check =
            verify_endomorphism(&inst.curve, inst.generator_point(), inst.r, &iota, 50, 2).unwrap();
        assert_eq!(check.eigenvalue_order, 4);
        assert_eq!(
            mulm(iota.eigenvalue, iota.eigenvalue, inst.r),
            inst.r - 1,
            "λ² ≡ −1"
        );
    }

    #[test]
    fn a_wrong_eigenvalue_is_caught_by_verification() {
        let inst = generate_cm_instance(CmFamily::J0, 14, 3, 1).unwrap();
        let mut psi = j0_automorphism(&inst).unwrap();
        psi.eigenvalue = addm(psi.eigenvalue, 1, inst.r);
        let err = verify_endomorphism(&inst.curve, inst.generator_point(), inst.r, &psi, 5, 3)
            .unwrap_err();
        assert!(err.contains("≠"), "{err}");
    }

    /// **The headline invariant of the fold**: `6` signed points per
    /// column on `j = 0`, `4` on `j = 1728`, `2` on a generic curve,
    /// and the control on the same points has `2` everywhere.
    #[test]
    fn the_fold_divides_the_columns_by_the_automorphism_group() {
        for (family, seed, per_column, h) in [
            (CmFamily::J0, 5, 6.0, 1),
            (CmFamily::J1728, 6, 4.0, 4),
            (CmFamily::Generic, 7, 2.0, 1),
        ] {
            let inst = generate_cm_instance(family, 14, seed, h).unwrap();
            let (folded, rep) = glv_orbit_base(&inst, 12, AutomorphismGroup::Auto, true).unwrap();
            let (control, crep) =
                glv_orbit_base(&inst, 12, AutomorphismGroup::Auto, false).unwrap();
            assert_eq!(
                folded.points.len(),
                control.points.len(),
                "{family:?}: same point set"
            );
            assert!(
                (rep.points_per_orbit - per_column).abs() < 1e-9,
                "{family:?}: {} points per column, expected {per_column}",
                rep.points_per_orbit
            );
            assert!((crep.points_per_orbit - 2.0).abs() < 1e-9);
            assert_eq!(folded.columns * (per_column as usize) / 2, control.columns);
            // Every coefficient is a unit, and every column has a
            // representative with coefficient 1.
            let mut has_rep = vec![false; folded.columns];
            for (i, &c) in folded.coef_of.iter().enumerate() {
                assert!(c != 0 && c < inst.r);
                if c == 1 {
                    has_rep[folded.col_of[i]] = true;
                }
            }
            assert!(
                has_rep.iter().all(|&b| b),
                "{family:?}: a column without representative"
            );
        }
    }

    /// A base that is not invariant is refused under `Strict`, and the
    /// error names the map.
    #[test]
    fn strict_closure_refuses_a_non_invariant_base() {
        let inst = generate_cm_instance(CmFamily::J0, 14, 8, 1).unwrap();
        let psi = j0_automorphism(&inst).unwrap();
        let neg = Negation { r: inst.r };
        let seed = smallest_abscissa_points(&inst, 10);
        let gens: Vec<&dyn Endomorphism<PrimeCurve>> = vec![&neg, &psi];
        let curve = &inst.curve;
        let err = fold_by_endomorphisms(
            curve,
            inst.r,
            1,
            seed,
            &gens,
            Closure::Strict,
            64,
            |p| curve.key(p),
            |p| p.x,
            String::new(),
        )
        .err()
        .expect("a non-invariant base is refused");
        assert!(err.contains("not invariant"), "{err}");
    }

    /// **The fold's coefficients are right**: over a folded base the
    /// shared relation loop recovers the planted logarithm on every
    /// family, and the control over the same points recovers the same
    /// one.  A wrong `λ^k` would make the matrix solve a different
    /// problem and the verification would say so.
    #[test]
    fn a_folded_base_recovers_the_planted_logarithm() {
        for (family, seed, h) in [
            (CmFamily::J0, 21, 1),
            (CmFamily::J1728, 22, 4),
            (CmFamily::Generic, 23, 1),
        ] {
            let inst = generate_cm_instance(family, 15, seed, h).unwrap();
            let planted = 12_345 % inst.r;
            let (folded, _) = glv_orbit_base(&inst, 24, AutomorphismGroup::Auto, true).unwrap();
            let (control, _) = glv_orbit_base(&inst, 24, AutomorphismGroup::Auto, false).unwrap();
            let a = solve_over(&inst, &folded, planted);
            let b = solve_over(&inst, &control, planted);
            assert_eq!(a, Some(planted), "{family:?}: folded base");
            assert_eq!(b, Some(planted), "{family:?}: control base");
        }
    }

    /// The fold works on a cofactor curve too: points of `E` outside
    /// `⟨G⟩` fold by the same eigenvalue because relations are written
    /// over `[h]P`.
    #[test]
    fn the_fold_is_sound_on_a_cofactor_curve() {
        let inst = generate_cm_instance(CmFamily::D7, 15, 31, 8).unwrap();
        assert!(inst.cofactor >= 2, "D = −7 has rational 2-torsion");
        let planted = 777 % inst.r;
        let (fb, rep) = glv_orbit_base(&inst, 24, AutomorphismGroup::Auto, true).unwrap();
        assert_eq!(rep.generators, vec!["negation".to_string()]);
        assert_eq!(solve_over(&inst, &fb, planted), Some(planted));
    }

    /// **Type C, measured.**  The `D = −7` and `D = −8` curves carry a
    /// rational degree-2 endomorphism: Vélu finds it, verification
    /// accepts it, its eigenvalue satisfies `λ² − tλ + 2 = 0`, its
    /// order modulo `r` is large, and it keeps only a chance fraction
    /// of a base inside the base — so the fold refuses it.
    #[test]
    fn degree_two_cm_endomorphisms_exist_verify_and_do_not_fold() {
        for (family, seed, traces) in [(CmFamily::D7, 41, vec![1, -1]), (CmFamily::D8, 42, vec![0])]
        {
            let inst = generate_cm_instance(family, 16, seed, 8).unwrap();
            let endos = velu_degree2_endomorphisms(&inst);
            assert!(
                !endos.is_empty(),
                "{family:?}: no degree-2 endomorphism found"
            );
            let phi = &endos[0];
            assert!(
                traces.contains(&phi.trace),
                "{family:?}: trace {}",
                phi.trace
            );
            let check =
                verify_endomorphism(&inst.curve, inst.generator_point(), inst.r, phi, 30, seed)
                    .unwrap();
            let (l, r) = (phi.eigenvalue, inst.r);
            let tm = phi.trace.rem_euclid(r as i64) as u64;
            assert_eq!(addm(subm(mulm(l, l, r), mulm(tm, l, r), r), 2, r), 0);
            assert!(
                check.eigenvalue_order > 64,
                "{family:?}: ord_r(λ) = {} is small",
                check.eigenvalue_order
            );
            let (fb, _) = glv_orbit_base(&inst, 32, AutomorphismGroup::Negation, true).unwrap();
            let overlap = endomorphism_overlap(&inst.curve, &fb, phi, inst.r, inst.group_order);
            assert!(
                overlap.fraction < 0.25,
                "{family:?}: {} of the base maps into the base",
                overlap.fraction
            );
            let neg = Negation { r: inst.r };
            let gens: Vec<&dyn Endomorphism<PrimeCurve>> = vec![&neg, phi];
            let curve = &inst.curve;
            let err = fold_by_endomorphisms(
                curve,
                inst.r,
                inst.cofactor,
                fb.points.clone(),
                &gens,
                Closure::Close,
                256,
                |p| curve.key(p),
                |p| p.x,
                String::new(),
            )
            .err()
            .expect("a degree-2 map cannot fold");
            assert!(
                err.contains("finite order")
                    || err.contains("kernel")
                    || err.contains("eigenvalues"),
                "{err}"
            );
        }
    }

    /// `1 + i` on `j = 1728` is a degree-2 endomorphism of a curve that
    /// also has the order-4 automorphism: type C living beside type A.
    #[test]
    fn one_plus_i_is_a_degree_two_endomorphism_of_a_j1728_curve() {
        // Need rational 2-torsion: y² = x³ + ax always has (0, 0).
        let inst = generate_cm_instance(CmFamily::J1728, 15, 51, 4).unwrap();
        let endos = velu_degree2_endomorphisms(&inst);
        assert!(!endos.is_empty(), "no degree-2 map through (0, 0)");
        let phi = &endos[0];
        assert_eq!(phi.trace.abs(), 2, "1 ± i has trace ±2");
        verify_endomorphism(&inst.curve, inst.generator_point(), inst.r, phi, 20, 51).unwrap();
    }

    /// **E4b.**  `D = −11` carries a rational degree-3 endomorphism with
    /// `φ² ∓ φ + 3 = 0`, and every `j = 0` curve carries `√−3` (kernel
    /// `x0 = 0`, `φ² + 3 = 0`); Vélu finds both, verification accepts
    /// them, and their eigenvalue orders are large.
    #[test]
    fn degree_three_cm_endomorphisms_exist_and_verify() {
        let inst = generate_cm_instance(CmFamily::D11, 16, 71, 16).unwrap();
        let endos = velu_degree3_endomorphisms(&inst);
        assert!(!endos.is_empty(), "D = −11: no degree-3 endomorphism found");
        let phi = &endos[0];
        assert_eq!(phi.trace.abs(), 1, "trace of (1 ± √−11)/2");
        let check =
            verify_endomorphism(&inst.curve, inst.generator_point(), inst.r, phi, 30, 71).unwrap();
        let (l, r) = (phi.eigenvalue, inst.r);
        let tm = phi.trace.rem_euclid(r as i64) as u64;
        assert_eq!(addm(subm(mulm(l, l, r), mulm(tm, l, r), r), 3, r), 0);
        assert!(
            check.eigenvalue_order > 64,
            "ord = {}",
            check.eigenvalue_order
        );

        let inst = generate_cm_instance(CmFamily::J0, 16, 72, 4).unwrap();
        let endos = velu_degree3_endomorphisms(&inst);
        assert!(!endos.is_empty(), "j = 0: √−3 not found");
        let phi = endos.iter().find(|e| e.x0 == 0).expect("kernel at x = 0");
        assert_eq!(phi.trace, 0, "φ² = −3");
        verify_endomorphism(&inst.curve, inst.generator_point(), inst.r, phi, 30, 72).unwrap();
        assert_eq!(
            mulm(phi.eigenvalue, phi.eigenvalue, inst.r),
            inst.r - 3,
            "λ² ≡ −3"
        );
        assert!(eigenvalue_order(phi.eigenvalue, inst.r) > 64);
    }

    /// **E6.**  The rho folded by `⟨−1, ζ⟩` walks on classes of six
    /// points, verifies its answer, and takes fewer steps than the
    /// negation walk on the same instance and targets.
    #[test]
    fn the_folded_rho_walks_on_the_group_s_classes() {
        use crate::cryptanalysis::ic_boundary::rho_reference_negation;
        let inst = generate_cm_instance(CmFamily::J0, 18, 81, 1).unwrap();
        let gens = automorphism_generators(&inst, AutomorphismGroup::Auto).unwrap();
        let refs: Vec<&dyn Endomorphism<PrimeCurve>> = gens.iter().map(|b| b.as_ref()).collect();
        let g = inst.generator_point();
        let mut ops = GroupOps::default();
        let (mut folded_steps, mut neg_steps) = (0u64, 0u64);
        for k in 0..6u64 {
            let planted = 1 + (k * 7919) % (inst.r - 1);
            let q = inst.curve.mul(&mut ops, g, planted);
            let f =
                rho_reference_folded(&inst.curve, g, q, inst.r, 100 + k, 1 << 30, &refs).unwrap();
            assert_eq!(f.automorphisms, 6);
            assert!(f.verified, "the folded walk must verify its answer");
            assert_eq!(f.recovered, Some(planted));
            let n = rho_reference_negation(&inst.curve, g, q, inst.r, 100 + k, 1 << 30);
            assert!(n.verified);
            folded_steps += f.steps;
            neg_steps += n.steps;
        }
        assert!(
            folded_steps < neg_steps,
            "folded {folded_steps} steps against negation {neg_steps}"
        );
    }

    /// The counted rho reference runs on a generated instance, so the
    /// bench can put every family's row against its own rho.
    #[test]
    fn rho_reference_runs_on_a_generated_instance() {
        let inst = generate_cm_instance(CmFamily::J0, 14, 61, 1).unwrap();
        let mut ops = GroupOps::default();
        let g = inst.generator_point();
        let q = inst.curve.mul(&mut ops, g, 99);
        let res = rho_reference(&inst.curve, g, q, inst.r, 5, 1 << 22);
        assert!(res.s > 0.0);
    }

    /// Non-`ψ`-invariant GLV slot-typed Kummer partitioning `F_0 × ζ·F_0 × ζ²·F_0`
    /// eliminates the `S_3` permutation stabilizer (`qdim: 6 → 1`) while writing all
    /// three slots into the shared `|F_0|` (`B/2`) discrete-log columns via `(1, λ, λ²)`.
    #[test]
    fn j0_non_psi_invariant_slot_typing_collapses_qdim_6_to_1_and_shares_columns() {
        use crate::cryptanalysis::f4_fp_tower::{
            f4_tower, staircase_at_most, Mono, TowerF4Options, TowerWeights,
        };

        // Find a j = 0 curve instance with 12 | (p - 1) so both ζ_3 and a depth-2 Kummer tower exist.
        let inst = (1..64u64)
            .filter_map(|sd| generate_cm_instance(CmFamily::J0, 10, 900 + sd, 4).ok())
            .find(|ins| (ins.curve.p - 1).is_multiple_of(12) && ins.curve.p >= 97)
            .expect("j = 0 curve with 12 | (p - 1)");

        let slot_kb = J0SlotTypedKummer::build(&inst, 2, 3).expect("slot-typed Kummer base");
        assert_eq!(slot_kb.slot_abscissae[0].len(), 4);
        assert!(slot_kb.base_f0.columns <= 4, "shared B/2 unknown columns");

        // Collect 3 distinct lifted points P_0, P_1, P_2 in F_0 (in prime-order subgroup if cofactor > 1,
        // or test directly on [h]P_i since relations run modulo cofactor).
        let mut ops = GroupOps::default();
        let curve = &inst.curve;
        let g = inst.generator_point();

        // Build discrete-log lookup table on <G> (`inst.r` is ~10-bit so O(r) takes microseconds).
        let mut dlog_of = std::collections::HashMap::new();
        let mut cur = PrimePoint::INFINITY;
        for k in 0..inst.r {
            dlog_of.insert(curve.key(&cur), k);
            cur = curve.add(&mut ops, cur, g);
        }

        // Pick 3 distinct lifted points in F_0 whose homogeneous and slot-typed sums are generic affine points.
        let mut f0_pts = Vec::new();
        let mut seen_x = std::collections::HashSet::new();
        for &pt in &slot_kb.base_f0.points {
            if seen_x.insert(pt.x) {
                f0_pts.push(pt);
            }
        }
        assert!(f0_pts.len() >= 3);
        let (p0, p1, p2) = (f0_pts[0], f0_pts[1], f0_pts[2]);

        // Homogeneous 3-sum on F_0^3: Q_hom = P_0 + P_1 + P_2 -> S_3 permutation orbit has size 6!
        let p01_hom = curve.add(&mut ops, p0, p1);
        let q_hom = curve.add(&mut ops, p01_hom, p2);
        assert!(!q_hom.infinity);
        let (ring_hom, sys_hom) = slot_kb.homogeneous_f4_system(q_hom.x);
        let rep_hom = f4_tower(
            &sys_hom,
            &ring_hom,
            &TowerF4Options::new(64).with_weights(TowerWeights::wp_full(3, 2)),
        );
        assert!(!rep_hom.inconsistent);
        let lms_hom: Vec<Mono> = rep_hom.basis.iter().map(|b| b.lm().unwrap()).collect();
        let qdim_hom = staircase_at_most(&lms_hom, ring_hom.n_tower(), 1, 256).expect("zero-dim");
        assert!(
            qdim_hom >= 6 && qdim_hom.is_multiple_of(6),
            "homogeneous F_0^3 staircase qdim={qdim_hom} must carry the 3! = 6 stabilizer"
        );

        // Slot-typed 3-sum on F_0 × ζF_0 × ζ²F_0: Q_slot = P_0 + ψ(P_1) + ψ²(P_2) -> qdim drops to 1!
        let psi_p1 = PrimePoint::affine(mulm(slot_kb.zeta, p1.x, slot_kb.p), p1.y);
        let zeta2 = mulm(slot_kb.zeta, slot_kb.zeta, slot_kb.p);
        let psi2_p2 = PrimePoint::affine(mulm(zeta2, p2.x, slot_kb.p), p2.y);
        let p01_slot = curve.add(&mut ops, p0, psi_p1);
        let q_slot = curve.add(&mut ops, p01_slot, psi2_p2);
        assert!(!q_slot.infinity);

        let (ring_slot, sys_slot) = slot_kb.slot_typed_f4_system(q_slot.x);
        let rep_slot = f4_tower(
            &sys_slot,
            &ring_slot,
            &TowerF4Options::new(64).with_weights(TowerWeights::wp_full(3, 2)),
        );
        assert!(!rep_slot.inconsistent);
        let lms_slot: Vec<Mono> = rep_slot.basis.iter().map(|b| b.lm().unwrap()).collect();
        let qdim_slot =
            staircase_at_most(&lms_slot, ring_slot.n_tower(), 1, 256).expect("zero-dim");
        assert_eq!(
            qdim_slot, 1,
            "slot-typed F_0 × ζF_0 × ζ²F_0 must collapse generic planted 3-sum qdim from {qdim_hom} to 1"
        );

        // Verify shared B/2 discrete-log column relation:
        // log_G([h] P_0) + log_G([h] ψ(P_1)) + log_G([h] ψ²(P_2)) ≡ log_G([h] Q_slot) (mod r).
        let mut col_logs = vec![0u64; slot_kb.base_f0.columns];
        for (idx, &rep) in slot_kb.base_f0.points.iter().enumerate() {
            if slot_kb.base_f0.coef_of[idx] == 1 {
                let h_rep = curve.mul(&mut ops, rep, inst.cofactor);
                col_logs[slot_kb.base_f0.col_of[idx]] = dlog_of[&curve.key(&h_rep)];
            }
        }

        let e0 = slot_kb.slot_relation_entry(curve, 0, p0).unwrap();
        let e1 = slot_kb.slot_relation_entry(curve, 1, psi_p1).unwrap();
        let e2 = slot_kb.slot_relation_entry(curve, 2, psi2_p2).unwrap();
        let mut lhs_log = 0u64;
        for (col, w_mod_r) in [e0, e1, e2] {
            assert!(col < slot_kb.base_f0.columns);
            lhs_log = addm(lhs_log, mulm(w_mod_r, col_logs[col], inst.r), inst.r);
        }
        let h_q_slot = curve.mul(&mut ops, q_slot, inst.cofactor);
        let rhs_log = dlog_of[&curve.key(&h_q_slot)];
        assert_eq!(
            lhs_log, rhs_log,
            "slot-typed relation on shared B/2 columns must equal log_G([h] Q_slot) mod r"
        );
    }
}
