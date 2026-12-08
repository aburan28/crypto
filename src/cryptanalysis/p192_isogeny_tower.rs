//! # Supersingular `(p + 1)`-Torsion Vélu Isogeny-Tower F4 (`FpP192` & Generic `PrimeField`)
//!
//! Lifts prime-field `(p + 1)`-torsion Vélu 2-isogeny PKM towers beyond the 64-bit
//! modulus ceiling using [`PrimeField`](super::fp_backend::PrimeField) and
//! [`GTowerRing`](super::f4_tower_generic::GTowerRing), with specialized support
//! for named NIST P-192 (`p = 2^192 − 2^64 − 1 ≡ 3 mod 4`) via [`FpP192`](super::fp_backend::FpP192).
//!
//! For any prime `p ≡ 3 (mod 4)`, the `j = 1728` short-Weierstrass curve
//! `E_aux: y² = x³ + x` is supersingular over `F_p` of trace zero, so
//! `#E_aux(F_p) = p + 1`. On NIST P-192:
//!
//! ```text
//!     p_192 + 1 = 2^192 − 2^64 = 2^64 · (2^128 − 1),
//! ```
//!
//! giving a cyclic rational `2^64`-Sylow subgroup (`E_aux[2] = {O, (0, 0)}` has
//! 2-rank 1 over `F_p` because `x² + 1` is irreducible for `p ≡ 3 mod 4`).
//! A depth-`t` Vélu 2-isogeny chain quotients a shifted `2^t`-torsion coset
//! `R_0 + ⟨Q_t⟩ ⊂ E_aux(F_p)` into `2^t` distinct `F_p` abscissae presented by
//! bilinear quadratic tower rules `y_j² = y_j·y_{j+1} − ξ_j·y_{j+1} + ξ_j·y_j − τ_j`.

use std::collections::{BTreeMap, HashSet};

use num_bigint::BigUint;

use super::f4_fp_tower::TowerF4Options;
use super::f4_tower_generic::{f4_tower_generic, GPoly, GSquareRule, GTowerF4Report, GTowerRing};
use super::fp_backend::{FpP192, PrimeField};

/// Deterministic SplitMix64 PRNG for reproducible torsion and coset sampling.
#[derive(Clone, Copy, Debug)]
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

/// Sample a deterministic canonical element of `F` from `rng`.
fn sample_field_elem<F: PrimeField>(f: &F, rng: &mut SplitMix64) -> F::Elem {
    let n_words = (f.bits() as usize).div_ceil(64).max(1) + 1;
    let mut digits = Vec::with_capacity(n_words);
    for _ in 0..n_words {
        digits.push(rng.next_u64());
    }
    let raw = BigUint::from_slice(
        &digits
            .iter()
            .flat_map(|&w| [w as u32, (w >> 32) as u32])
            .collect::<Vec<u32>>(),
    );
    f.from_biguint(&raw)
}

/// Affine point (or `None` for the point at infinity `O`) on `y² = x³ + a·x + b`.
pub type AffinePt<E> = Option<(E, E)>;

/// Short-Weierstrass curve `y² = x³ + a·x + b` over a [`PrimeField`] backend.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GenericWeierstrass<E> {
    pub a: E,
    pub b: E,
}

impl<E: Copy + PartialEq + Eq> GenericWeierstrass<E> {
    /// Evaluate `x³ + a·x + b`.
    pub fn rhs<F: PrimeField<Elem = E>>(&self, f: &F, x: E) -> E {
        f.add(f.add(f.mul(f.sqr(x), x), f.mul(self.a, x)), self.b)
    }

    /// Check whether `pt` lies on `y² = x³ + a·x + b`.
    pub fn on_curve<F: PrimeField<Elem = E>>(&self, f: &F, pt: AffinePt<E>) -> bool {
        match pt {
            None => true,
            Some((x, y)) => f.sqr(y) == self.rhs(f, x),
        }
    }

    /// Lift abscissa `x` to an `F_p`-rational curve point if `rhs(x)` is a square.
    pub fn lift_x<F: PrimeField<Elem = E>>(&self, f: &F, x: E) -> AffinePt<E> {
        let rhs = self.rhs(f, x);
        f.sqrt(rhs).map(|y| (x, y))
    }

    /// Negate `pt`.
    pub fn neg<F: PrimeField<Elem = E>>(&self, f: &F, pt: AffinePt<E>) -> AffinePt<E> {
        pt.map(|(x, y)| (x, f.neg(y)))
    }

    /// Short-Weierstrass group law `P + Q`.
    pub fn add<F: PrimeField<Elem = E>>(
        &self,
        f: &F,
        p: AffinePt<E>,
        q: AffinePt<E>,
    ) -> AffinePt<E> {
        match (p, q) {
            (None, _) => q,
            (_, None) => p,
            (Some((x1, y1)), Some((x2, y2))) => {
                let lam = if x1 == x2 {
                    if f.is_zero(f.add(y1, y2)) {
                        return None;
                    }
                    let num = f.add(f.mul(f.from_u64(3), f.sqr(x1)), self.a);
                    let den = f.inv(f.double(y1)).expect("2*y1 != 0");
                    f.mul(num, den)
                } else {
                    let den = f.inv(f.sub(x2, x1)).expect("x2 != x1");
                    f.mul(f.sub(y2, y1), den)
                };
                let x3 = f.sub(f.sub(f.sqr(lam), x1), x2);
                let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                Some((x3, y3))
            }
        }
    }

    /// `[2]P`.
    pub fn double<F: PrimeField<Elem = E>>(&self, f: &F, p: AffinePt<E>) -> AffinePt<E> {
        self.add(f, p, p)
    }

    /// `[2^s]P` by repeated doubling.
    pub fn mul_pow2<F: PrimeField<Elem = E>>(
        &self,
        f: &F,
        mut p: AffinePt<E>,
        s: u32,
    ) -> AffinePt<E> {
        for _ in 0..s {
            p = self.double(f, p);
        }
        p
    }

    /// `[k]P` for a `BigUint` scalar `k` (binary double-and-add).
    pub fn mul_biguint<F: PrimeField<Elem = E>>(
        &self,
        f: &F,
        mut addend: AffinePt<E>,
        k: &BigUint,
    ) -> AffinePt<E> {
        let mut acc = None;
        let bits = k.bits();
        for bit in 0..bits {
            if k.bit(bit) {
                acc = self.add(f, acc, addend);
            }
            if bit + 1 < bits {
                addend = self.double(f, addend);
            }
        }
        acc
    }

    /// Multiply by `2^128 − 1` (the exact odd cofactor of `p_192 + 1 = 2^64 · (2^128 − 1)`).
    pub fn mul_2pow128_minus_1<F: PrimeField<Elem = E>>(
        &self,
        f: &F,
        p: AffinePt<E>,
    ) -> AffinePt<E> {
        let mut acc = None;
        let mut cur = p;
        for i in 0..128 {
            acc = self.add(f, acc, cur);
            if i + 1 < 128 {
                cur = self.double(f, cur);
            }
        }
        acc
    }
}

/// Named NIST P-192 curve (`secp192r1`): `y² = x³ − 3x + b_192` over `FpP192`.
pub fn nist_p192_curve(f: &FpP192) -> GenericWeierstrass<[u64; 3]> {
    let a = f.neg(f.from_u64(3));
    // FIPS 186-4 P-192 b = 0x64210519e59c80e7_0fa7e9ab72243049_feb8deecc146b9b1
    let b_limbs_le: [u64; 3] = [
        0xfeb8_deec_c146_b9b1,
        0x0fa7_e9ab_7224_3049,
        0x6421_0519_e59c_80e7,
    ];
    let b_big = BigUint::from_slice(&[
        b_limbs_le[0] as u32,
        (b_limbs_le[0] >> 32) as u32,
        b_limbs_le[1] as u32,
        (b_limbs_le[1] >> 32) as u32,
        b_limbs_le[2] as u32,
        (b_limbs_le[2] >> 32) as u32,
    ]);
    GenericWeierstrass {
        a,
        b: f.from_biguint(&b_big),
    }
}

/// Supersingular `j = 1728` auxiliary curve `E_aux: y² = x³ + x` (`#E_aux(F_p) = p + 1`
/// whenever `p ≡ 3 mod 4`).
pub fn supersingular_aux_curve<F: PrimeField>(f: &F) -> GenericWeierstrass<F::Elem> {
    GenericWeierstrass {
        a: f.one(),
        b: f.zero(),
    }
}

/// Find a point `Q_k` of exact verified order `2^k` (`1 <= k <= 64`) on
/// `E_aux: y² = x³ + x` over NIST P-192 (`#E_aux(F_p192) = 2^64 · (2^128 − 1)`).
pub fn find_p192_aux_2pow_torsion(f: &FpP192, k: u32, seed: u64) -> ([u64; 3], [u64; 3]) {
    assert!((1..=64).contains(&k), "k={k} must be in 1..=64");
    let aux = supersingular_aux_curve(f);
    let mut rng = SplitMix64(seed);
    loop {
        let x = sample_field_elem(f, &mut rng);
        let rhs = aux.rhs(f, x);
        if f.is_zero(rhs) {
            continue;
        }
        let Some(y) = f.sqrt(rhs) else { continue };
        let p_sylow = aux.mul_2pow128_minus_1(f, Some((x, y)));
        let mut ord_bits = 0u32;
        let mut cur = p_sylow;
        while cur.is_some() {
            cur = aux.double(f, cur);
            ord_bits += 1;
        }
        assert!(
            ord_bits <= 64,
            "2-Sylow order on E_aux(F_p192) cannot exceed 2^64"
        );
        if ord_bits >= k {
            let qk = aux
                .mul_pow2(f, p_sylow, ord_bits - k)
                .expect("Q_k must be affine");
            let half = aux
                .mul_pow2(f, Some(qk), k - 1)
                .expect("[2^(k-1)] Q_k must be the unique 2-torsion point (0, 0)");
            assert!(
                f.is_zero(half.0) && f.is_zero(half.1),
                "[2^(k-1)] Q_k must equal (0, 0)"
            );
            assert!(aux.mul_pow2(f, Some(qk), k).is_none());
            return qk;
        }
    }
}

fn velu_2isogeny_map<F: PrimeField>(
    f: &F,
    pt: AffinePt<F::Elem>,
    xi: F::Elem,
    tau: F::Elem,
) -> AffinePt<F::Elem> {
    let (x, y) = pt?;
    if x == xi {
        return None;
    }
    let inv_d = f.inv(f.sub(x, xi)).expect("x != xi");
    let x2 = f.add(x, f.mul(tau, inv_d));
    let y2 = f.mul(y, f.sub(f.one(), f.mul(tau, f.sqr(inv_d))));
    Some((x2, y2))
}

/// Constructed depth-`t` supersingular `(p + 1)`-torsion Vélu 2-isogeny tower over `F`.
#[derive(Clone, Debug)]
pub struct SupersingularIsogenyTower<E> {
    pub t: usize,
    /// The `2^t` distinct base-level abscissae `V ⊂ F_p` of the shifted torsion coset.
    pub v_set: Vec<E>,
    /// Top-level constant `c = Φ(R_0)_x`.
    pub c_top: E,
    /// Per-step Vélu parameters `(ξ_j, τ_j)` for `j = 0..t`.
    pub velu_steps: Vec<(E, E)>,
    /// Verified via `BigUint` reference arithmetic (independent of backend fast reduction).
    pub biguint_verified: bool,
}

impl<E: Copy + PartialEq + Eq> SupersingularIsogenyTower<E> {
    /// Evaluate tower coordinates `(y_0, y_1, …, y_{t-1})` at a base abscissa `x ∈ V`.
    pub fn tower_coords<F: PrimeField<Elem = E>>(&self, f: &F, x: E) -> Vec<E> {
        let mut y = vec![f.zero(); self.t];
        y[0] = x;
        for j in 0..self.t.saturating_sub(1) {
            let (xi, tau) = self.velu_steps[j];
            let inv_d = f.inv(f.sub(y[j], xi)).expect("x in V avoids kernel poles");
            y[j + 1] = f.add(y[j], f.mul(tau, inv_d));
        }
        y
    }

    /// Emit `t` bilinear [`GSquareRule`]s starting at global variable index `base`:
    /// - intermediate (`j < t − 1`): `(y_j − ξ_j)(y_{j+1} − y_j) = τ_j`
    ///   ⇔ `y_j² = y_j·y_{j+1} − ξ_j·y_{j+1} + ξ_j·y_j − τ_j`;
    /// - top (`j = t − 1`): `y_{t-1} + τ_{t-1}/(y_{t-1} − ξ_{t-1}) = c_top`
    ///   ⇔ `y_{t-1}² = (c_top + ξ_{t-1})·y_{t-1} − (c_top·ξ_{t-1} + τ_{t-1})`.
    pub fn square_rules<F: PrimeField<Elem = E>>(&self, f: &F, base: usize) -> Vec<GSquareRule<E>> {
        (0..self.t)
            .map(|j| {
                let (xi, tau) = self.velu_steps[j];
                let top = j + 1 == self.t;
                GSquareRule {
                    next: (!top).then_some((base + j + 1) as u8),
                    a: if top { f.zero() } else { f.one() },
                    b: if top { f.zero() } else { f.neg(xi) },
                    c: if top { f.add(self.c_top, xi) } else { xi },
                    d: if top {
                        f.neg(f.add(f.mul(self.c_top, xi), tau))
                    } else {
                        f.neg(tau)
                    },
                }
            })
            .collect()
    }

    /// Assemble an `m`-leaf [`GTowerRing`] (`m * t` tower variables + `n_free` free variables).
    pub fn gtower_ring<F: PrimeField<Elem = E>>(
        &self,
        f: F,
        m: usize,
        n_free: usize,
    ) -> GTowerRing<F> {
        let mut rules = Vec::with_capacity(m * self.t);
        for leaf in 0..m {
            rules.extend(self.square_rules(&f, leaf * self.t));
        }
        let ring = GTowerRing {
            field: f,
            rules,
            n_free,
        };
        ring.check();
        ring
    }
}

/// Build a depth-`t` supersingular `(p + 1)`-torsion Vélu 2-isogeny tower over any
/// [`PrimeField`] `F` with `p ≡ 3 (mod 4)` and `2^t | (p + 1)`, selecting a coset
/// with at least `min_target_lifts` abscissae lifting to `target_curve`.
pub fn build_supersingular_p_plus_1_isogeny_tower<F: PrimeField>(
    f: &F,
    target_curve: &GenericWeierstrass<F::Elem>,
    t: usize,
    min_target_lifts: usize,
    seed: u64,
) -> SupersingularIsogenyTower<F::Elem> {
    assert!((1..=16).contains(&t), "tower depth t={t} must be in 1..=16");
    let p_plus_1 = f.modulus() + BigUint::from(1u64);
    let mut s_max = 0u32;
    while !p_plus_1.bit(u64::from(s_max)) {
        s_max += 1;
    }
    assert!(
        u64::from(s_max) >= t as u64,
        "2^{t} must divide p + 1 (v_2(p + 1) = {s_max})"
    );
    // p ≡ 3 (mod 4) iff v_2(p + 1) >= 2 (or t == 1 with p ≡ 3 mod 4).
    assert!(
        s_max >= 2,
        "E_aux: y^2 = x^3 + x requires p ≡ 3 (mod 4) for supersingular #E_aux = p + 1"
    );
    let odd_part = &p_plus_1 >> s_max;

    let aux = supersingular_aux_curve(f);
    let mut rng = SplitMix64(seed);

    // 1. Sample a point of exact order `2^t` in E_aux(F_p)[2^infty].
    let qt = loop {
        let x = sample_field_elem(f, &mut rng);
        let rhs = aux.rhs(f, x);
        if f.is_zero(rhs) {
            continue;
        }
        let Some(y) = f.sqrt(rhs) else { continue };
        let p_sylow = aux.mul_biguint(f, Some((x, y)), &odd_part);
        let mut ord_bits = 0u32;
        let mut cur = p_sylow;
        while cur.is_some() {
            cur = aux.double(f, cur);
            ord_bits += 1;
        }
        if ord_bits as usize >= t {
            let cand = aux.mul_pow2(f, p_sylow, ord_bits - t as u32);
            assert!(aux.mul_pow2(f, cand, (t - 1) as u32).is_some());
            assert!(aux.mul_pow2(f, cand, t as u32).is_none());
            break cand;
        }
    };

    let mut multiples: Vec<AffinePt<F::Elem>> = Vec::with_capacity(1 << t);
    multiples.push(None);
    let mut acc = qt;
    for _ in 1..(1usize << t) {
        multiples.push(acc);
        acc = aux.add(f, acc, qt);
    }
    assert!(acc.is_none(), "Q_t has exact order 2^t");
    let sub_set: HashSet<(F::Elem, F::Elem)> = multiples.iter().flatten().copied().collect();

    // 2. Sample coset representative R_0 with [2]R_0 not in <Q_t> so all 2^t abscissae are distinct.
    let (r0, v_set) = loop {
        let x = sample_field_elem(f, &mut rng);
        let rhs = aux.rhs(f, x);
        if f.is_zero(rhs) {
            continue;
        }
        let Some(y) = f.sqrt(rhs) else { continue };
        let r = Some((x, y));
        if let Some(r2) = aux.double(f, r) {
            if sub_set.contains(&r2) {
                continue;
            }
        }
        let v: Vec<F::Elem> = multiples
            .iter()
            .filter_map(|&m| aux.add(f, r, m).map(|pt| pt.0))
            .collect();
        let uniq: HashSet<F::Elem> = v.iter().copied().collect();
        if uniq.len() != (1 << t) {
            continue;
        }
        let lifts = v
            .iter()
            .filter(|&&vx| f.legendre(target_curve.rhs(f, vx)) == 1)
            .count();
        if lifts >= min_target_lifts {
            break (r, v);
        }
    };

    // 3. Construct t sequential Vélu 2-isogeny steps.
    let (mut aj, mut bj) = (aux.a, aux.b);
    let (mut qj, mut rj) = (qt, r0);
    let mut velu_steps = Vec::with_capacity(t);
    for j in 0..t {
        let cj = GenericWeierstrass { a: aj, b: bj };
        let kj = cj
            .mul_pow2(f, qj, (t - 1 - j) as u32)
            .expect("step kernel generator != O");
        assert!(f.is_zero(kj.1), "2-torsion kernel point must have y = 0");
        let kx = kj.0;
        let tau = f.add(f.mul(f.from_u64(3), f.sqr(kx)), aj);
        velu_steps.push((kx, tau));
        qj = velu_2isogeny_map(f, qj, kx, tau);
        rj = velu_2isogeny_map(f, rj, kx, tau);
        aj = f.sub(aj, f.mul(f.from_u64(5), tau));
        bj = f.sub(bj, f.mul(f.from_u64(7), f.mul(kx, tau)));
        let next_curve = GenericWeierstrass { a: aj, b: bj };
        assert!(next_curve.on_curve(f, qj) && next_curve.on_curve(f, rj));
    }
    let c_top = rj.expect("Phi(R_0) != O").0;

    // 4. Independent BigUint reference check of the entire 2^t fiber.
    let p_mod = f.modulus();
    let c_big = f.to_biguint(c_top);
    let mut biguint_verified = true;
    for &vx in &v_set {
        let mut y_big = f.to_biguint(vx);
        for &(xi, tau) in &velu_steps {
            let xi_b = f.to_biguint(xi);
            let tau_b = f.to_biguint(tau);
            let diff_el = f.sub(f.from_biguint(&y_big), xi);
            let inv_el = f.inv(diff_el).expect("non-zero denominator");
            let inv_b = f.to_biguint(inv_el);
            let diff_b = (&y_big + p_mod - &xi_b) % p_mod;
            assert_eq!(
                (&diff_b * &inv_b) % p_mod,
                BigUint::from(1u64),
                "BigUint inverse check failed"
            );
            y_big = (&y_big + (&tau_b * &inv_b) % p_mod) % p_mod;
        }
        if y_big != c_big {
            biguint_verified = false;
        }
    }
    assert!(biguint_verified, "BigUint Vélu fiber check failed");

    SupersingularIsogenyTower {
        t,
        v_set,
        c_top,
        velu_steps,
        biguint_verified,
    }
}

// ── Symbolic Semaev S_3 Chain Builder over Generic `PrimeField` ──────

#[derive(Clone)]
struct SymPoly<E> {
    n: usize,
    terms: BTreeMap<Vec<u32>, E>,
}

impl<E: Copy + PartialEq> SymPoly<E> {
    fn zero(n: usize) -> Self {
        Self {
            n,
            terms: BTreeMap::new(),
        }
    }

    fn constant<F: PrimeField<Elem = E>>(f: &F, n: usize, c: E) -> Self {
        let mut p = Self::zero(n);
        if !f.is_zero(c) {
            p.terms.insert(vec![0; n], c);
        }
        p
    }

    fn var<F: PrimeField<Elem = E>>(f: &F, n: usize, idx: usize) -> Self {
        let mut e = vec![0; n];
        e[idx] = 1;
        let mut p = Self::zero(n);
        p.terms.insert(e, f.one());
        p
    }

    fn add<F: PrimeField<Elem = E>>(&self, f: &F, o: &Self) -> Self {
        let mut r = self.clone();
        for (e, &c) in &o.terms {
            let slot = r.terms.entry(e.clone()).or_insert_with(|| f.zero());
            *slot = f.add(*slot, c);
        }
        r.terms.retain(|_, c| !f.is_zero(*c));
        r
    }

    fn scale<F: PrimeField<Elem = E>>(&self, f: &F, k: E) -> Self {
        let mut r = Self::zero(self.n);
        if f.is_zero(k) {
            return r;
        }
        for (e, &c) in &self.terms {
            let v = f.mul(c, k);
            if !f.is_zero(v) {
                r.terms.insert(e.clone(), v);
            }
        }
        r
    }

    fn sub<F: PrimeField<Elem = E>>(&self, f: &F, o: &Self) -> Self {
        self.add(f, &o.scale(f, f.neg(f.one())))
    }

    fn mul<F: PrimeField<Elem = E>>(&self, f: &F, o: &Self) -> Self {
        let mut r = Self::zero(self.n);
        for (e1, &c1) in &self.terms {
            for (e2, &c2) in &o.terms {
                let e: Vec<u32> = e1.iter().zip(e2).map(|(a, b)| a + b).collect();
                let slot = r.terms.entry(e).or_insert_with(|| f.zero());
                *slot = f.add(*slot, f.mul(c1, c2));
            }
        }
        r.terms.retain(|_, c| !f.is_zero(*c));
        r
    }

    fn into_raw(self) -> Vec<(Vec<u32>, E)> {
        self.terms.into_iter().collect()
    }
}

fn sym_semaev_s3<F: PrimeField>(
    f: &F,
    x1: &SymPoly<F::Elem>,
    x2: &SymPoly<F::Elem>,
    x3: &SymPoly<F::Elem>,
    curve: &GenericWeierstrass<F::Elem>,
) -> SymPoly<F::Elem> {
    let n = x1.n;
    let d = x1.sub(f, x2);
    let t1 = d.mul(f, &d).mul(f, x3).mul(f, x3);
    let sm = x1.add(f, x2);
    let pr = x1.mul(f, x2);
    let inner = sm
        .mul(f, &pr.add(f, &SymPoly::constant(f, n, curve.a)))
        .add(f, &SymPoly::constant(f, n, f.double(curve.b)));
    let t2 = inner.mul(f, x3).scale(f, f.neg(f.from_u64(2)));
    let q = pr.sub(f, &SymPoly::constant(f, n, curve.a));
    let t3 = q
        .mul(f, &q)
        .sub(f, &sm.scale(f, f.mul(f.from_u64(4), curve.b)));
    t1.add(f, &t2).add(f, &t3)
}

/// Build the `m`-summand Semaev `S_3`-chain polynomial system on `tower` for
/// `target_curve` and target abscissa `xr` (`m >= 2`, `m − 2` free intermediate abscissae).
pub fn build_isogeny_s3_chain_system<F: PrimeField>(
    f: F,
    tower: &SupersingularIsogenyTower<F::Elem>,
    target_curve: &GenericWeierstrass<F::Elem>,
    m: usize,
    xr: F::Elem,
) -> (GTowerRing<F>, Vec<GPoly<F::Elem>>) {
    assert!((2..=6).contains(&m), "m={m} must be in 2..=6");
    let n_free = m - 2;
    let ring = tower.gtower_ring(f, m, n_free);
    let fld = &ring.field;
    let n_vars = ring.n_vars();
    let leaf = |b: usize| SymPoly::var(fld, n_vars, b * tower.t);
    let free = |k: usize| SymPoly::var(fld, n_vars, m * tower.t + k);
    let cst_xr = SymPoly::constant(fld, n_vars, xr);

    let mut eqs = Vec::with_capacity(m - 1);
    if m == 2 {
        let p0 = sym_semaev_s3(fld, &leaf(0), &leaf(1), &cst_xr, target_curve);
        eqs.push(ring.from_raw(&p0.into_raw()));
    } else {
        let p0 = sym_semaev_s3(fld, &leaf(0), &leaf(1), &free(0), target_curve);
        eqs.push(ring.from_raw(&p0.into_raw()));
        for k in 1..n_free {
            let pk = sym_semaev_s3(fld, &free(k - 1), &leaf(k + 1), &free(k), target_curve);
            eqs.push(ring.from_raw(&pk.into_raw()));
        }
        let plast = sym_semaev_s3(fld, &free(n_free - 1), &leaf(m - 1), &cst_xr, target_curve);
        eqs.push(ring.from_raw(&plast.into_raw()));
    }
    (ring, eqs)
}

/// Run [`f4_tower_generic`] on the `(m, t)` supersingular `(p + 1)`-isogeny `S_3` chain.
pub fn solve_isogeny_s3_chain_f4<F: PrimeField>(
    f: F,
    tower: &SupersingularIsogenyTower<F::Elem>,
    target_curve: &GenericWeierstrass<F::Elem>,
    m: usize,
    xr: F::Elem,
    max_degree: u32,
) -> (GTowerRing<F>, GTowerF4Report<F::Elem>) {
    let (ring, eqs) = build_isogeny_s3_chain_system(f, tower, target_curve, m, xr);
    let rep = f4_tower_generic(&eqs, &ring, &TowerF4Options::new(max_degree));
    (ring, rep)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::fp_backend::Fp32;

    #[test]
    fn fp_p192_field_laws_and_p_plus_1_torsion_order_on_y2_eq_x3_plus_x() {
        let f = FpP192::new();
        let p = f.modulus().clone();
        // Verify p = 2^192 - 2^64 - 1 and p + 1 = 2^64 * (2^128 - 1).
        let expected_p =
            (BigUint::from(1u64) << 192) - (BigUint::from(1u64) << 64) - BigUint::from(1u64);
        assert_eq!(p, expected_p);
        let p_plus_1 = &p + BigUint::from(1u64);
        assert_eq!(
            p_plus_1,
            (BigUint::from(1u64) << 64) * ((BigUint::from(1u64) << 128) - BigUint::from(1u64))
        );

        // Field laws (add/sub/mul/inv, Solinas vs BigUint, Fermat a^(p-1) = 1).
        let mut rng = SplitMix64(0x1920_2026);
        let p_minus_1 = &p - BigUint::from(1u64);
        for _ in 0..32 {
            let a = sample_field_elem(&f, &mut rng);
            let b = sample_field_elem(&f, &mut rng);
            let c = sample_field_elem(&f, &mut rng);

            assert_eq!(f.sub(f.add(a, b), b), a);
            assert_eq!(f.add(a, f.neg(a)), f.zero());
            assert_eq!(
                f.mul(a, f.add(b, c)),
                f.add(f.mul(a, b), f.mul(a, c)),
                "distributivity"
            );
            assert_eq!(
                f.mul(f.mul(a, b), c),
                f.mul(a, f.mul(b, c)),
                "associativity"
            );
            assert_eq!(
                f.to_biguint(f.mul(a, b)),
                (f.to_biguint(a) * f.to_biguint(b)) % &p,
                "Solinas matches BigUint"
            );
            if !f.is_zero(a) {
                let inv_a = f.inv(a).expect("non-zero element invertible");
                assert_eq!(f.mul(a, inv_a), f.one());
                assert_eq!(f.pow_biguint(a, &p_minus_1), f.one());
            }
        }

        // Supersingular E_aux: y^2 = x^3 + x has exact exponent/order dividing p + 1 = 2^64*(2^128-1).
        let aux = supersingular_aux_curve(&f);
        let mut checked_pts = 0usize;
        while checked_pts < 8 {
            let x = sample_field_elem(&f, &mut rng);
            if let Some(pt) = aux.lift_x(&f, x) {
                assert!(aux.on_curve(&f, Some(pt)));
                assert!(
                    aux.mul_biguint(&f, Some(pt), &p_plus_1).is_none(),
                    "[p + 1] P == O on supersingular y^2 = x^3 + x"
                );
                checked_pts += 1;
            }
        }

        // Explicitly construct and verify Q_48 (exact order 2^48) and Q_64 (exact full 2^64 Sylow generator).
        let q48 = find_p192_aux_2pow_torsion(&f, 48, 0x5192_0048);
        assert!(aux.on_curve(&f, Some(q48)));
        assert_eq!(aux.mul_pow2(&f, Some(q48), 47), Some((f.zero(), f.zero())));
        assert!(aux.mul_pow2(&f, Some(q48), 48).is_none());

        let q64 = find_p192_aux_2pow_torsion(&f, 64, 0x5192_0064);
        assert!(aux.on_curve(&f, Some(q64)));
        assert_eq!(aux.mul_pow2(&f, Some(q64), 63), Some((f.zero(), f.zero())));
        assert!(aux.mul_pow2(&f, Some(q64), 64).is_none());
    }

    #[test]
    fn p192_isogeny_tower_f4_step_degrees_match_16bit_prime_invariance() {
        // 16-bit (p + 1)-smooth prime: p = 65519 ≡ 3 (mod 4), p + 1 = 65520 = 16 * 4095.
        let f16 = Fp32::new(65_519);
        let curve16 = GenericWeierstrass {
            a: f16.neg(f16.from_u64(3)),
            b: f16.from_u64(7),
        };

        let f192 = FpP192::new();
        let curve192 = nist_p192_curve(&f192);

        for t in [2usize, 3] {
            let tw16 =
                build_supersingular_p_plus_1_isogeny_tower(&f16, &curve16, t, 4, 0x1600 + t as u64);
            let tw192 = build_supersingular_p_plus_1_isogeny_tower(
                &f192,
                &curve192,
                t,
                4,
                0x1920 + t as u64,
            );
            assert!(tw16.biguint_verified && tw192.biguint_verified);
            assert_eq!(tw16.v_set.len(), 1 << t);
            assert_eq!(tw192.v_set.len(), 1 << t);

            let lifts16: Vec<(u32, u32)> = tw16
                .v_set
                .iter()
                .filter_map(|&vx| curve16.lift_x(&f16, vx))
                .collect();
            let lifts192: Vec<([u64; 3], [u64; 3])> = tw192
                .v_set
                .iter()
                .filter_map(|&vx| curve192.lift_x(&f192, vx))
                .collect();
            assert!(lifts16.len() >= 3 && lifts192.len() >= 3);

            // Check m = 2 -> solving degree D = 5 at t = 2, 3, and m = 3 -> solving degree D = 6
            // at t = 2 (keeps unoptimized debug-mode unit test under ~1 s).
            let cases: &[(usize, u32)] = if t == 2 {
                &[(2usize, 5u32), (3usize, 6u32)]
            } else {
                &[(2usize, 5u32)]
            };
            for &(m, expected_d) in cases {
                // Planted SAT on 16-bit and P-192:
                let mut sum16 = Some(lifts16[0]);
                let mut u16 = Vec::new();
                for i in 1..m {
                    sum16 = curve16.add(&f16, sum16, Some(lifts16[i]));
                    if i + 1 < m {
                        u16.push(sum16.expect("affine partial sum").0);
                    }
                }
                let xr16_sat = sum16.expect("affine target").0;

                let mut sum192 = Some(lifts192[0]);
                let mut u192 = Vec::new();
                for i in 1..m {
                    sum192 = curve192.add(&f192, sum192, Some(lifts192[i]));
                    if i + 1 < m {
                        u192.push(sum192.expect("affine partial sum").0);
                    }
                }
                let xr192_sat = sum192.expect("affine target").0;

                let (ring16, rep16_sat) =
                    solve_isogeny_s3_chain_f4(f16.clone(), &tw16, &curve16, m, xr16_sat, 16);
                let (ring192, rep192_sat) =
                    solve_isogeny_s3_chain_f4(f192.clone(), &tw192, &curve192, m, xr192_sat, 16);

                assert!(!rep16_sat.stats.inconsistent, "16-bit t={t} m={m} SAT");
                assert!(!rep192_sat.stats.inconsistent, "P-192 t={t} m={m} SAT");
                assert_eq!(
                    rep192_sat.stats.solving_degree_max, rep16_sat.stats.solving_degree_max,
                    "field-size invariance of SAT solving degree at t={t}, m={m}"
                );
                assert_eq!(
                    rep192_sat.stats.solving_degree_max, expected_d,
                    "expected solving degree D={expected_d} at t={t}, m={m}"
                );

                // Verify the planted P-192 witness vanishes on every Gröbner basis element!
                let mut wit192 = Vec::with_capacity(ring192.n_vars());
                for pt in lifts192.iter().take(m) {
                    wit192.extend(tw192.tower_coords(&f192, pt.0));
                }
                wit192.extend(u192);
                for g in &rep192_sat.basis {
                    assert!(
                        f192.is_zero(ring192.eval(g, &wit192)),
                        "P-192 basis polynomial must vanish at planted witness (t={t}, m={m})"
                    );
                }
                let _ = ring16;

                // UNSAT check on both 16-bit and P-192 (since |V|^m <= 512 << 65519 << p_192,
                // deterministic probe quickly hits an UNSAT target).
                let mut xr16_unsat = f16.from_u64(42_424);
                let rep16_unsat = loop {
                    let (_, r) =
                        solve_isogeny_s3_chain_f4(f16.clone(), &tw16, &curve16, m, xr16_unsat, 16);
                    if r.stats.inconsistent {
                        break r;
                    }
                    xr16_unsat = f16.add(xr16_unsat, f16.one());
                };
                let mut xr192_unsat = f192.from_u64(42_424_242);
                let rep192_unsat = loop {
                    let (_, r) = solve_isogeny_s3_chain_f4(
                        f192.clone(),
                        &tw192,
                        &curve192,
                        m,
                        xr192_unsat,
                        16,
                    );
                    if r.stats.inconsistent {
                        break r;
                    }
                    xr192_unsat = f192.add(xr192_unsat, f192.one());
                };
                assert_eq!(
                    rep192_unsat.stats.solving_degree_max, rep16_unsat.stats.solving_degree_max,
                    "field-size invariance of UNSAT solving degree at t={t}, m={m}"
                );
                assert_eq!(rep192_unsat.stats.solving_degree_max, expected_d);
            }
        }
    }
}
