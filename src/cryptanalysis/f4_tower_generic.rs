//! # F4 over a tower quotient ring, generic over the prime field
//!
//! The algorithm of [`f4_fp_tower`](super::f4_fp_tower) — the same
//! monomials, pairs, criteria, symbolic preprocessing, Faugère–Lachartre
//! elimination, full-rank exit and trace — over any
//! [`PrimeField`](super::fp_backend::PrimeField) backend, so that a PKM
//! tower system can be solved at a prime above `2³²`: Kummer towers at
//! `c·2^k + 1` with `k ≥ 40` ([`Fp64`](super::fp_backend::Fp64)), at NIST
//! P-224 ([`Fp224`](super::fp_backend::Fp224)), and Dickson torus towers
//! at P-192 / P-256 ([`FpWide`](super::fp_backend::FpWide)).
//!
//! The control flow is the `u32` engine's, step for step: the same pairs
//! are selected in the same order, the same rows are formed, and the
//! eliminations visit rows and pivots in the same order. Only the
//! arithmetic changes:
//!
//! - coefficients are `F::Elem` (`u32` for [`Fp32`](super::fp_backend::Fp32),
//!   Montgomery words above);
//! - the dense kernels (`B' = A⁻¹B`, `D − C·B'`, the residues' echelon) run
//!   on `F::Wide` accumulators through `row_load` / `row_sub` /
//!   `row_reduce` / `row_reduce_scaled`, one lazy product per pivot row
//!   and one reduction per entry when the row is read;
//! - the sparse accumulator of the input echelon subtracts a pivot row with
//!   `row_scatter_axpy` and sets its bitset in a separate pass.
//!
//! Because every value the control flow reads (a coefficient's being zero,
//! a pivot's position, a row's length) is a field fact, and the
//! elimination's block and chunk sizes are the `u32` engine's whatever the
//! accumulator's width, the engine at one
//! prime gives the same report — solving degree, widths, steps,
//! multiply-adds, basis — under every backend that can hold that prime,
//! and at `Fp32` the same report as `f4_fp_tower`. The tests check both.
//!
//! **Arithmetic cost.** At `Fp32` with `p < 2³¹` the dense kernel is the
//! `u32` engine's own lazy loop (AVX2 / AVX-512 dispatch). At
//! `2³¹ ≤ p < 2³²` it is Shoup's product with a carry fold, where the `u32`
//! engine reduces every step. At `Fp64` it is a `u128` accumulator kept
//! below `p·2⁶⁴`; at `FpWide<N>` a `2N + 1`-word sum reduced once.
//!
//! **Lazy capacity.** Every accumulator row counts the products added to it
//! since it was loaded, and is reduced and reloaded in place when the count
//! reaches the backend's
//! [`lazy_capacity`](super::fp_backend::PrimeField::lazy_capacity). For
//! `Fp32`, `Fp64` and `FpWide` (capacity at least `2⁶⁴ − 2`) that never
//! happens; the IFMA backend [`Fp52`](super::fp_backend_ifma::Fp52) has a
//! capacity of 4095 products. A reload changes no value, so the report is
//! the same either way (tested with a capacity of one).
//!
//! Limits as in `f4_fp_tower`: at most 64 tower variables and 4 free
//! variables with exponents below 256.

#[path = "f4_prime_dynamic.rs"]
pub mod dynamic;
pub use super::p192_isogeny_tower;

use std::borrow::Cow;
use std::collections::HashMap;
use std::hash::BuildHasherDefault;
use std::sync::atomic::{AtomicBool, Ordering as AtomicOrdering};
use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;

use super::f4_fp_tower::{
    add_free, any_between, coprime, degree_of, divides, free_of, lcm, mask_of, mono, quotient,
    staircase_at_most, Mono, MonoHasher, MonoMap, RPoly, SquareRule, StepTrace, TowerF4Options,
    TowerF4Report, TowerRing, MAX_FREE, NONE, ONE,
};
use super::fp_backend::PrimeField;

// ── The ring ─────────────────────────────────────────────────────────

/// How one tower variable's square rewrites:
/// `y_j² = a·y_j·y_next + b·y_next + c·y_j + d`. On a tower's top level
/// `next` is `None` and `a = b = 0`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GSquareRule<E> {
    pub next: Option<u8>,
    pub a: E,
    pub b: E,
    pub c: E,
    pub d: E,
}

/// `F_p[y_0, …, y_{n−1}, u_0, …] / (y_j² − rule_j)` over the backend `F`.
#[derive(Clone, Debug)]
pub struct GTowerRing<F: PrimeField> {
    pub field: F,
    pub rules: Vec<GSquareRule<F::Elem>>,
    pub n_free: usize,
}

/// An element of `R` in normal form: monomials strictly descending,
/// coefficients non-zero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GPoly<E> {
    pub monos: Vec<Mono>,
    pub coefs: Vec<E>,
}

impl<E> Default for GPoly<E> {
    fn default() -> Self {
        GPoly {
            monos: Vec::new(),
            coefs: Vec::new(),
        }
    }
}

impl<E: Copy> GPoly<E> {
    pub fn len(&self) -> usize {
        self.monos.len()
    }
    pub fn is_empty(&self) -> bool {
        self.monos.is_empty()
    }
    pub fn lm(&self) -> Option<Mono> {
        self.monos.first().copied()
    }
    pub fn degree(&self) -> u32 {
        self.monos.iter().map(|&m| degree_of(m)).max().unwrap_or(0)
    }
    pub fn is_unit(&self) -> bool {
        self.monos.len() == 1 && self.monos[0] == ONE
    }

    /// Sort, merge repeats and drop zeros.
    pub fn from_terms<F: PrimeField<Elem = E>>(f: &F, mut terms: Vec<(Mono, E)>) -> Self {
        terms.sort_unstable_by_key(|t| std::cmp::Reverse(t.0));
        let mut monos = Vec::with_capacity(terms.len());
        let mut coefs = Vec::with_capacity(terms.len());
        let mut i = 0;
        while i < terms.len() {
            let m = terms[i].0;
            let mut c = f.zero();
            while i < terms.len() && terms[i].0 == m {
                c = f.add(c, terms[i].1);
                i += 1;
            }
            if !f.is_zero(c) {
                monos.push(m);
                coefs.push(c);
            }
        }
        GPoly { monos, coefs }
    }

    /// The polynomial of a `u32`-engine [`RPoly`], coefficient by
    /// coefficient (`x mod p`).
    pub fn from_rpoly<F: PrimeField<Elem = E>>(f: &F, g: &RPoly) -> Self {
        GPoly {
            monos: g.monos.clone(),
            coefs: g.coefs.iter().map(|&c| f.from_u64(u64::from(c))).collect(),
        }
    }

    /// The `u32`-engine polynomial, when every coefficient is below `2³²`.
    pub fn to_rpoly<F: PrimeField<Elem = E>>(&self, f: &F) -> Option<RPoly> {
        let coefs = self
            .coefs
            .iter()
            .map(|&c| f.to_u64(c).and_then(|x| u32::try_from(x).ok()))
            .collect::<Option<Vec<u32>>>()?;
        Some(RPoly {
            monos: self.monos.clone(),
            coefs,
        })
    }
}

/// Combine repeated masks and drop zero coefficients, in place.
fn merge_masks<F: PrimeField>(f: &F, terms: &mut Vec<(u64, F::Elem)>) {
    if terms.len() < 2 {
        return;
    }
    terms.sort_unstable_by_key(|t| t.0);
    let mut out = 0usize;
    let mut i = 0usize;
    while i < terms.len() {
        let m = terms[i].0;
        let mut c = f.zero();
        while i < terms.len() && terms[i].0 == m {
            c = f.add(c, terms[i].1);
            i += 1;
        }
        if !f.is_zero(c) {
            terms[out] = (m, c);
            out += 1;
        }
    }
    terms.truncate(out);
}

impl<F: PrimeField> GTowerRing<F> {
    /// The ring of a `u32`-engine [`TowerRing`] over the backend `field`,
    /// which must hold the same prime.
    pub fn from_tower_ring(field: F, ring: &TowerRing) -> Self {
        assert_eq!(
            field.modulus(),
            &num_bigint::BigUint::from(ring.p),
            "f4_tower_generic: the backend's prime is not the ring's"
        );
        let rules = ring
            .rules
            .iter()
            .map(|r: &SquareRule| GSquareRule {
                next: r.next,
                a: field.from_u64(r.a),
                b: field.from_u64(r.b),
                c: field.from_u64(r.c),
                d: field.from_u64(r.d),
            })
            .collect();
        GTowerRing {
            field,
            rules,
            n_free: ring.n_free,
        }
    }

    pub fn n_tower(&self) -> usize {
        self.rules.len()
    }

    pub fn n_vars(&self) -> usize {
        self.rules.len() + self.n_free
    }

    /// Panics unless the rules describe a tower this engine handles.
    pub fn check(&self) {
        let f = &self.field;
        assert!(
            self.rules.len() <= 64,
            "f4_tower_generic: at most 64 tower variables"
        );
        assert!(
            self.n_free <= MAX_FREE,
            "f4_tower_generic: at most {MAX_FREE} free variables"
        );
        for (j, r) in self.rules.iter().enumerate() {
            match r.next {
                Some(nx) => assert!(
                    (nx as usize) > j && (nx as usize) < self.rules.len(),
                    "f4_tower_generic: rule {j} must point at a later tower variable"
                ),
                None => assert!(
                    f.is_zero(r.a) && f.is_zero(r.b),
                    "f4_tower_generic: top rule {j} cannot use a next level"
                ),
            }
        }
    }

    /// `coef · y^m · y_j` in normal form (tower part only), pushed onto
    /// `out` as masks with coefficients (repeats allowed).
    fn mul_var_into(&self, m: u64, j: usize, coef: F::Elem, out: &mut Vec<(u64, F::Elem)>) {
        let f = &self.field;
        let bit = 1u64 << j;
        if m & bit == 0 {
            out.push((m | bit, coef));
            return;
        }
        let r = self.rules[j];
        let m0 = m & !bit;
        if !f.is_zero(r.d) {
            out.push((m0, f.mul(coef, r.d)));
        }
        if !f.is_zero(r.c) {
            out.push((m, f.mul(coef, r.c)));
        }
        if let Some(nx) = r.next {
            let nx = nx as usize;
            if !f.is_zero(r.b) {
                self.mul_var_into(m0, nx, f.mul(coef, r.b), out);
            }
            if !f.is_zero(r.a) {
                self.mul_var_into(m, nx, f.mul(coef, r.a), out);
            }
        }
    }

    /// `coef · y^ma · y^mb` in normal form (tower parts only).
    fn mask_product_into(&self, ma: u64, mb: u64, coef: F::Elem, out: &mut Vec<(u64, F::Elem)>) {
        let common = ma & mb;
        if common == 0 {
            out.push((ma | mb, coef));
            return;
        }
        let mut cur = vec![(ma | mb, coef)];
        let mut next = Vec::new();
        let mut bits = common;
        while bits != 0 {
            let j = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            next.clear();
            for &(m, c) in &cur {
                self.mul_var_into(m, j, c, &mut next);
            }
            merge_masks(&self.field, &mut next);
            std::mem::swap(&mut cur, &mut next);
        }
        out.extend(cur);
    }

    /// `u · g` in normal form.
    pub fn mul_mono(&self, g: &GPoly<F::Elem>, u: Mono) -> GPoly<F::Elem> {
        let terms = g.monos.iter().copied().zip(g.coefs.iter().copied());
        self.mul_terms(terms, g.len(), u)
    }

    fn mul_elem(&self, g: &Elem<F::Elem>, u: Mono) -> GPoly<F::Elem> {
        self.mul_terms(g.terms(self.field.zero()), g.len(), u)
    }

    /// `u · g` for `g` given by its terms, descending, non-zero.
    fn mul_terms(
        &self,
        g: impl Iterator<Item = (Mono, F::Elem)>,
        len: usize,
        u: Mono,
    ) -> GPoly<F::Elem> {
        let (mu, fu) = (mask_of(u), free_of(u));
        let mut terms: Vec<(Mono, F::Elem)> = Vec::with_capacity(len);
        let mut carried = false;
        let mut tmp: Vec<(u64, F::Elem)> = Vec::new();
        for (m, c) in g {
            let mm = mask_of(m);
            let fr = add_free(free_of(m), fu);
            if mm & mu == 0 {
                terms.push((mono(mm | mu, fr), c));
            } else {
                carried = true;
                tmp.clear();
                self.mask_product_into(mm, mu, c, &mut tmp);
                for &(x, cc) in &tmp {
                    terms.push((mono(x, fr), cc));
                }
            }
        }
        if carried {
            GPoly::from_terms(&self.field, terms)
        } else {
            GPoly {
                monos: terms.iter().map(|t| t.0).collect(),
                coefs: terms.iter().map(|t| t.1).collect(),
            }
        }
    }

    /// The normal form of a polynomial given by exponent vectors (length
    /// [`n_vars`](Self::n_vars)) and coefficients.
    pub fn from_raw(&self, terms: &[(Vec<u32>, F::Elem)]) -> GPoly<F::Elem> {
        let f = &self.field;
        let n_t = self.n_tower();
        let mut out: Vec<(Mono, F::Elem)> = Vec::new();
        let mut cur: Vec<(u64, F::Elem)> = Vec::new();
        let mut next: Vec<(u64, F::Elem)> = Vec::new();
        for (e, c) in terms {
            assert_eq!(e.len(), self.n_vars(), "f4_tower_generic: exponent length");
            if f.is_zero(*c) {
                continue;
            }
            let mut fr = [0u8; MAX_FREE];
            for k in 0..self.n_free {
                fr[k] =
                    u8::try_from(e[n_t + k]).expect("f4_tower_generic: free exponent above 255");
            }
            cur.clear();
            cur.push((0, *c));
            for (j, &ej) in e.iter().take(n_t).enumerate() {
                for _ in 0..ej {
                    next.clear();
                    for &(m, cc) in &cur {
                        self.mul_var_into(m, j, cc, &mut next);
                    }
                    merge_masks(f, &mut next);
                    std::mem::swap(&mut cur, &mut next);
                }
            }
            for &(m, cc) in &cur {
                out.push((mono(m, fr), cc));
            }
        }
        GPoly::from_terms(f, out)
    }

    /// `g` at a point: one value per variable, tower variables first.
    pub fn eval(&self, g: &GPoly<F::Elem>, x: &[F::Elem]) -> F::Elem {
        let f = &self.field;
        let n_t = self.n_tower();
        let mut acc = f.zero();
        for (&m, &c) in g.monos.iter().zip(&g.coefs) {
            let mut t = c;
            let mut bits = mask_of(m);
            while bits != 0 {
                let j = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                t = f.mul(t, x[j]);
            }
            for (k, &e) in free_of(m).iter().enumerate().take(self.n_free) {
                if e > 0 {
                    t = f.mul(t, f.pow_u64(x[n_t + k], u64::from(e)));
                }
            }
            acc = f.add(acc, t);
        }
        acc
    }
}

/// General quadratic bitmask tower quotient ring over `F`:
/// `F_p[z_0, ..., z_{n-1}, u_0, ...] / (z_j^2 - P_j(z))`,
/// where every square-free mask `m_u` in `rules[j]` satisfies
/// `z^{m_u} <_{grevlex} z_j^2` (either `popcount(m_u) < 2`, or
/// `popcount(m_u) == 2` with highest set bit strictly above `j`).
///
/// Because the leading monomials `z_0^2, ..., z_{n-1}^2` are pairwise
/// coprime under grevlex, Buchberger's first criterion guarantees that
/// `(z_j^2 - P_j(z))_{j=0}^{n-1}` is a Gröbner basis and every polynomial
/// has a unique square-free normal form in `z_0, ..., z_{n-1}`.
/// This directly hosts Graeffe elementary-symmetric Kummer and Dickson /
/// Dickson-torus PKM towers (`(e_k^(l))^2 = e_k^(l+1) + 2 sum (-1)^{r-1} e_{k-r}^(l) e_{k+r}^(l)`).
#[derive(Clone, Debug)]
pub struct GQuadTowerRing<F: PrimeField> {
    pub field: F,
    pub rules: Vec<Vec<(u64, F::Elem)>>,
    pub n_free: usize,
}

trait TowerRingOps<F: PrimeField>: Sync {
    fn field(&self) -> &F;
    fn n_tower(&self) -> usize;
    fn n_free(&self) -> usize;
    fn check(&self);
    fn mul_elem(&self, g: &Elem<F::Elem>, u: Mono) -> GPoly<F::Elem>;
}

impl<F: PrimeField> TowerRingOps<F> for GTowerRing<F> {
    #[inline]
    fn field(&self) -> &F {
        &self.field
    }
    #[inline]
    fn n_tower(&self) -> usize {
        self.rules.len()
    }
    #[inline]
    fn n_free(&self) -> usize {
        self.n_free
    }
    fn check(&self) {
        GTowerRing::check(self);
    }
    fn mul_elem(&self, g: &Elem<F::Elem>, u: Mono) -> GPoly<F::Elem> {
        GTowerRing::mul_elem(self, g, u)
    }
}

fn binom_mod<F: PrimeField>(f: &F, n: usize, k: usize) -> F::Elem {
    if k > n {
        return f.zero();
    }
    let mut c = vec![0u128; k + 1];
    c[0] = 1;
    for i in 1..=n {
        for j in (1..=k.min(i)).rev() {
            c[j] += c[j - 1];
        }
    }
    let hi = (c[k] >> 64) as u64;
    let lo = c[k] as u64;
    if hi == 0 {
        f.from_u64(lo)
    } else {
        let two64 = f.mul(f.from_u64(1u64 << 32), f.from_u64(1u64 << 32));
        f.add(f.mul(f.from_u64(hi), two64), f.from_u64(lo))
    }
}

impl<F: PrimeField> GQuadTowerRing<F> {
    /// Lift an ordinary [`GTowerRing`] into a [`GQuadTowerRing`] with identical rules.
    pub fn from_gtower_ring(ring: &GTowerRing<F>) -> Self {
        let f = &ring.field;
        let rules = ring
            .rules
            .iter()
            .enumerate()
            .map(|(j, r)| {
                let mut terms = Vec::new();
                if !f.is_zero(r.d) {
                    terms.push((0u64, r.d));
                }
                if !f.is_zero(r.c) {
                    terms.push((1u64 << j, r.c));
                }
                if let Some(nx) = r.next {
                    let nx = nx as usize;
                    if !f.is_zero(r.b) {
                        terms.push((1u64 << nx, r.b));
                    }
                    if !f.is_zero(r.a) {
                        terms.push(((1u64 << j) | (1u64 << nx), r.a));
                    }
                }
                merge_masks(f, &mut terms);
                terms
            })
            .collect();
        GQuadTowerRing {
            field: f.clone(),
            rules,
            n_free: ring.n_free,
        }
    }

    /// Graeffe elementary-symmetric Kummer block (`y_{i,l+1} = y_{i,l}^2`,
    /// `y_{i,t-1}^2 = top_c`, where `top_c = g^{2^t}` in raw `x`-coordinates
    /// or `1` in scaled `w = x/g` coordinates) for `m` summands and depth `t`,
    /// occupying variable indices `base .. base + m*t`.
    pub fn kummer_symmetric_block(
        f: &F,
        base: usize,
        m: usize,
        t: usize,
        top_c: F::Elem,
    ) -> Vec<Vec<(u64, F::Elem)>> {
        assert!(m >= 1 && t >= 1, "symmetric block requires m >= 1, t >= 1");
        assert!(
            base + m * t <= 64,
            "f4_tower_generic: at most 64 tower variables"
        );
        let two = f.from_u64(2);
        let mut rules = Vec::with_capacity(m * t);
        for level in 0..t {
            let l_off = base + level * m;
            for k in 1..=m {
                let mut terms: Vec<(u64, F::Elem)> = Vec::new();
                // 2 * sum_{r=1}^{min(k, m - k)} (-1)^{r - 1} e_{k - r}^{(l)} e_{k + r}^{(l)}
                let rmax = k.min(m - k);
                for r in 1..=rmax {
                    let coef = if r % 2 == 1 { two } else { f.neg(two) };
                    let mask = if k == r {
                        1u64 << (l_off + (k + r - 1))
                    } else {
                        (1u64 << (l_off + (k - r - 1))) | (1u64 << (l_off + (k + r - 1)))
                    };
                    terms.push((mask, coef));
                }
                // + e_k^{(l + 1)} (or binom(m, k) * top_c^k on the top level).
                if level + 1 < t {
                    let nx_off = base + (level + 1) * m;
                    terms.push((1u64 << (nx_off + (k - 1)), f.one()));
                } else {
                    let c_pow = f.pow_u64(top_c, k as u64);
                    let cst = f.mul(binom_mod(f, m, k), c_pow);
                    if !f.is_zero(cst) {
                        terms.push((0u64, cst));
                    }
                }
                merge_masks(f, &mut terms);
                rules.push(terms);
            }
        }
        rules
    }

    /// Graeffe elementary-symmetric Dickson / Dickson-torus block
    /// (`y_{i,l+1} = y_{i,l}^2 - 2`, `y_{i,t-1}^2 - 2 = c_val`) for `m`
    /// summands and depth `t`, occupying variable indices `base .. base + m*t`.
    pub fn dickson_symmetric_block(
        f: &F,
        base: usize,
        m: usize,
        t: usize,
        c_val: F::Elem,
    ) -> Vec<Vec<(u64, F::Elem)>> {
        assert!(m >= 1 && t >= 1, "symmetric block requires m >= 1, t >= 1");
        assert!(
            base + m * t <= 64,
            "f4_tower_generic: at most 64 tower variables"
        );
        let two = f.from_u64(2);
        let c_plus_2 = f.add(c_val, two);
        let mut rules = Vec::with_capacity(m * t);
        for level in 0..t {
            let l_off = base + level * m;
            for k in 1..=m {
                let mut terms: Vec<(u64, F::Elem)> = Vec::new();
                let rmax = k.min(m - k);
                for r in 1..=rmax {
                    let coef = if r % 2 == 1 { two } else { f.neg(two) };
                    let mask = if k == r {
                        1u64 << (l_off + (k + r - 1))
                    } else {
                        (1u64 << (l_off + (k - r - 1))) | (1u64 << (l_off + (k + r - 1)))
                    };
                    terms.push((mask, coef));
                }
                // tilde_e_k^{(l + 1)} = e_k(y_{., l+1} + 2)
                if level + 1 < t {
                    let nx_off = base + (level + 1) * m;
                    let cst = f.mul(binom_mod(f, m, k), f.pow_u64(two, k as u64));
                    if !f.is_zero(cst) {
                        terms.push((0u64, cst));
                    }
                    for s in 1..=k {
                        let coef =
                            f.mul(binom_mod(f, m - s, k - s), f.pow_u64(two, (k - s) as u64));
                        if !f.is_zero(coef) {
                            terms.push((1u64 << (nx_off + (s - 1)), coef));
                        }
                    }
                } else {
                    let cst = f.mul(binom_mod(f, m, k), f.pow_u64(c_plus_2, k as u64));
                    if !f.is_zero(cst) {
                        terms.push((0u64, cst));
                    }
                }
                merge_masks(f, &mut terms);
                rules.push(terms);
            }
        }
        rules
    }

    /// Construct a multi-block symmetric tower ring (e.g. `blocks = &[m]` with
    /// `n_free = 0` for full symmetric, or `blocks = &[3, 2]` with `n_free = 1`
    /// at `m = 5`, `blocks = &[4, 2]` with `n_free = 1` at `m = 6`).
    pub fn symmetric_blocks(
        field: F,
        blocks: &[usize],
        t: usize,
        is_dickson: bool,
        param: F::Elem,
        n_free: usize,
    ) -> Self {
        let mut rules = Vec::new();
        let mut base = 0usize;
        for &bm in blocks {
            let blk = if is_dickson {
                Self::dickson_symmetric_block(&field, base, bm, t, param)
            } else {
                Self::kummer_symmetric_block(&field, base, bm, t, param)
            };
            base += bm * t;
            rules.extend(blk);
        }
        let ring = GQuadTowerRing {
            field,
            rules,
            n_free,
        };
        ring.check();
        ring
    }

    pub fn n_tower(&self) -> usize {
        self.rules.len()
    }

    pub fn n_vars(&self) -> usize {
        self.rules.len() + self.n_free
    }

    /// Verify every rule `z_j^2 = sum c_u z^{m_u}` satisfies `z^{m_u} <_{grevlex} z_j^2`.
    pub fn check(&self) {
        let f = &self.field;
        assert!(
            self.rules.len() <= 64,
            "f4_tower_generic: at most 64 tower variables"
        );
        assert!(
            self.n_free <= MAX_FREE,
            "f4_tower_generic: at most {MAX_FREE} free variables"
        );
        let n_t = self.rules.len();
        let mask_limit = if n_t == 64 {
            u64::MAX
        } else {
            (1u64 << n_t) - 1
        };
        for (j, r) in self.rules.iter().enumerate() {
            for &(m_u, c_u) in r {
                assert!(
                    !f.is_zero(c_u),
                    "f4_tower_generic: zero coefficient in quad rule {j}"
                );
                assert_eq!(
                    m_u & !mask_limit,
                    0,
                    "f4_tower_generic: rule {j} references variable >= n_tower"
                );
                let deg = m_u.count_ones();
                assert!(
                    deg <= 2,
                    "f4_tower_generic: rule {j} has term of degree {deg} > 2"
                );
                if deg == 2 {
                    let hi_var = (63 - m_u.leading_zeros()) as usize;
                    assert!(
                        hi_var > j,
                        "f4_tower_generic: rule {j} degree-2 term mask {m_u:#x} does not have highest var > {j}"
                    );
                }
            }
        }
    }

    fn mul_var_into(&self, m: u64, j: usize, coef: F::Elem, out: &mut Vec<(u64, F::Elem)>) {
        let f = &self.field;
        if f.is_zero(coef) {
            return;
        }
        let bit = 1u64 << j;
        if m & bit == 0 {
            out.push((m | bit, coef));
            return;
        }
        let m0 = m & !bit;
        for &(rmask, rcoef) in &self.rules[j] {
            let c = f.mul(coef, rcoef);
            if !f.is_zero(c) {
                self.mask_product_into(m0, rmask, c, out);
            }
        }
    }

    fn mask_product_into(&self, ma: u64, mb: u64, coef: F::Elem, out: &mut Vec<(u64, F::Elem)>) {
        if self.field.is_zero(coef) {
            return;
        }
        if (ma & mb) == 0 {
            out.push((ma | mb, coef));
            return;
        }
        let mut cur = vec![(ma, coef)];
        let mut next = Vec::new();
        let mut bits = mb;
        while bits != 0 {
            let j = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            next.clear();
            for &(m, c) in &cur {
                self.mul_var_into(m, j, c, &mut next);
            }
            merge_masks(&self.field, &mut next);
            std::mem::swap(&mut cur, &mut next);
        }
        out.extend(cur);
    }

    pub fn mul_mono(&self, g: &GPoly<F::Elem>, u: Mono) -> GPoly<F::Elem> {
        let terms = g.monos.iter().copied().zip(g.coefs.iter().copied());
        self.mul_terms(terms, g.len(), u)
    }

    fn mul_elem(&self, g: &Elem<F::Elem>, u: Mono) -> GPoly<F::Elem> {
        self.mul_terms(g.terms(self.field.zero()), g.len(), u)
    }

    fn mul_terms(
        &self,
        g: impl Iterator<Item = (Mono, F::Elem)>,
        len: usize,
        u: Mono,
    ) -> GPoly<F::Elem> {
        let (mu, fu) = (mask_of(u), free_of(u));
        let mut terms: Vec<(Mono, F::Elem)> = Vec::with_capacity(len);
        let mut carried = false;
        let mut tmp: Vec<(u64, F::Elem)> = Vec::new();
        for (m, c) in g {
            let mm = mask_of(m);
            let fr = add_free(free_of(m), fu);
            if mm & mu == 0 {
                terms.push((mono(mm | mu, fr), c));
            } else {
                carried = true;
                tmp.clear();
                self.mask_product_into(mm, mu, c, &mut tmp);
                for &(x, cc) in &tmp {
                    terms.push((mono(x, fr), cc));
                }
            }
        }
        if carried {
            GPoly::from_terms(&self.field, terms)
        } else {
            GPoly {
                monos: terms.iter().map(|t| t.0).collect(),
                coefs: terms.iter().map(|t| t.1).collect(),
            }
        }
    }

    pub fn from_raw(&self, terms: &[(Vec<u32>, F::Elem)]) -> GPoly<F::Elem> {
        let f = &self.field;
        let n_t = self.n_tower();
        let mut out: Vec<(Mono, F::Elem)> = Vec::new();
        let mut cur: Vec<(u64, F::Elem)> = Vec::new();
        let mut next: Vec<(u64, F::Elem)> = Vec::new();
        for (e, c) in terms {
            assert_eq!(e.len(), self.n_vars(), "f4_tower_generic: exponent length");
            if f.is_zero(*c) {
                continue;
            }
            let mut fr = [0u8; MAX_FREE];
            for k in 0..self.n_free {
                fr[k] =
                    u8::try_from(e[n_t + k]).expect("f4_tower_generic: free exponent above 255");
            }
            cur.clear();
            cur.push((0, *c));
            for (j, &ej) in e.iter().take(n_t).enumerate() {
                for _ in 0..ej {
                    next.clear();
                    for &(m, cc) in &cur {
                        self.mul_var_into(m, j, cc, &mut next);
                    }
                    merge_masks(f, &mut next);
                    std::mem::swap(&mut cur, &mut next);
                }
            }
            for &(m, cc) in &cur {
                out.push((mono(m, fr), cc));
            }
        }
        GPoly::from_terms(f, out)
    }

    pub fn eval(&self, g: &GPoly<F::Elem>, x: &[F::Elem]) -> F::Elem {
        let f = &self.field;
        let n_t = self.n_tower();
        let mut acc = f.zero();
        for (&m, &c) in g.monos.iter().zip(&g.coefs) {
            let mut t = c;
            let mut bits = mask_of(m);
            while bits != 0 {
                let j = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                t = f.mul(t, x[j]);
            }
            for (k, &e) in free_of(m).iter().enumerate().take(self.n_free) {
                if e > 0 {
                    t = f.mul(t, f.pow_u64(x[n_t + k], u64::from(e)));
                }
            }
            acc = f.add(acc, t);
        }
        acc
    }

    /// Normal form of `g` modulo a reduced grevlex Gröbner basis `basis` in `self`.
    pub fn reduce_mod_basis(&self, g: &GPoly<F::Elem>, basis: &[GPoly<F::Elem>]) -> GPoly<F::Elem> {
        let f = &self.field;
        let mut work = g.clone();
        let mut rem_monos = Vec::new();
        let mut rem_coefs = Vec::new();
        while !work.monos.is_empty() {
            let lm = work.monos[0];
            let lc = work.coefs[0];
            if let Some(b) = basis
                .iter()
                .find(|b| b.lm().is_some_and(|blm| divides(blm, lm)))
            {
                let q = quotient(lm, b.monos[0]);
                let inv_blc = f.inv(b.coefs[0]).expect("basis leading coef non-zero");
                let scale = f.neg(f.mul(lc, inv_blc));
                let prod = self.mul_mono(b, q);
                let mut terms: Vec<(Mono, F::Elem)> = work
                    .monos
                    .iter()
                    .copied()
                    .zip(work.coefs.iter().copied())
                    .collect();
                for (&pm, &pc) in prod.monos.iter().zip(&prod.coefs) {
                    terms.push((pm, f.mul(scale, pc)));
                }
                work = GPoly::from_terms(f, terms);
            } else {
                rem_monos.push(lm);
                rem_coefs.push(lc);
                work.monos.remove(0);
                work.coefs.remove(0);
            }
        }
        GPoly {
            monos: rem_monos,
            coefs: rem_coefs,
        }
    }
}

impl<F: PrimeField> TowerRingOps<F> for GQuadTowerRing<F> {
    #[inline]
    fn field(&self) -> &F {
        &self.field
    }
    #[inline]
    fn n_tower(&self) -> usize {
        self.rules.len()
    }
    #[inline]
    fn n_free(&self) -> usize {
        self.n_free
    }
    fn check(&self) {
        GQuadTowerRing::check(self);
    }
    fn mul_elem(&self, g: &Elem<F::Elem>, u: Mono) -> GPoly<F::Elem> {
        GQuadTowerRing::mul_elem(self, g, u)
    }
}

/// The number of standard monomials of `R / (lms)` (tower variables
/// square-free), or `None` above `bound` or when infinite: with a radical
/// zero-dimensional ideal, its number of points.
pub fn staircase(lms: &[Mono], n_tower: usize, n_free: usize, bound: usize) -> Option<usize> {
    staircase_at_most(lms, n_tower, n_free, bound)
}

// ── Basis elements ───────────────────────────────────────────────────

/// A basis element as the elimination leaves it: the coefficients of
/// `cols[start..]`, zeros included (see `f4_fp_tower::Elem`).
#[derive(Clone, Debug)]
struct Elem<E> {
    cols: Arc<[Mono]>,
    start: u32,
    vals: Vec<E>,
    len: u32,
}

impl<E: Copy + PartialEq> Elem<E> {
    fn new(zero: E, cols: Arc<[Mono]>, start: u32, vals: Vec<E>) -> Self {
        debug_assert!(vals.first().is_some_and(|&v| v != zero));
        debug_assert!(start as usize + vals.len() <= cols.len());
        let len = vals.iter().filter(|&&v| v != zero).count() as u32;
        Elem {
            cols,
            start,
            vals,
            len,
        }
    }

    fn from_poly(p: GPoly<E>) -> Self {
        let len = p.len() as u32;
        Elem {
            cols: p.monos.into(),
            start: 0,
            vals: p.coefs,
            len,
        }
    }

    fn lm(&self) -> Mono {
        self.cols[self.start as usize]
    }

    fn len(&self) -> usize {
        self.len as usize
    }

    fn terms(&self, zero: E) -> impl Iterator<Item = (Mono, E)> + '_ {
        self.cols[self.start as usize..]
            .iter()
            .zip(&self.vals)
            .filter(move |&(_, &v)| v != zero)
            .map(|(&m, &v)| (m, v))
    }

    fn to_poly(&self, zero: E) -> GPoly<E> {
        let (monos, coefs) = self.terms(zero).unzip();
        GPoly { monos, coefs }
    }
}

/// The report: the `u32` engine's counters and trace (its `basis` left
/// empty) and the basis over `F`.
#[derive(Clone, Debug)]
pub struct GTowerF4Report<E> {
    pub stats: TowerF4Report,
    /// The active basis when the run ended (`[1]` when inconsistent).
    pub basis: Vec<GPoly<E>>,
}

// ── Sparse rows and the eliminations ─────────────────────────────────

/// A sparse row: ascending column indices and non-zero coefficients.
#[derive(Clone, Debug)]
struct Row<E> {
    cols: Vec<u32>,
    vals: Vec<E>,
}

/// A dense lazy accumulator with a bitset of the columns it may be
/// non-zero in (see `f4_fp_tower::Acc`).
struct Acc<W> {
    vals: Vec<W>,
    bits: Vec<u64>,
    hi: usize,
}

impl<W: Copy> Acc<W> {
    fn new(n_cols: usize, zero: W) -> Self {
        Acc {
            vals: vec![zero; n_cols],
            bits: vec![0; n_cols.div_ceil(64).max(1)],
            hi: 0,
        }
    }
}

fn acc_load<F: PrimeField>(f: &F, acc: &mut Acc<F::Wide>, row: &Row<F::Elem>) {
    for (&c, &v) in row.cols.iter().zip(&row.vals) {
        acc.vals[c as usize] = f.wide_from(v);
        acc.bits[c as usize / 64] |= 1u64 << (c % 64);
    }
    acc.hi = row.cols.last().map_or(0, |&c| c as usize / 64);
}

/// Subtract `v · row` (without its lead): one scattered lazy product per
/// entry, then the bitset in a separate pass.
fn acc_sub_tail<F: PrimeField>(
    f: &F,
    acc: &mut Acc<F::Wide>,
    v: F::Elem,
    row: &Row<F::Elem>,
    cur_word: usize,
    word: &mut u64,
) -> u64 {
    f.row_scatter_axpy(&mut acc.vals, f.neg(v), &row.cols[1..], &row.vals[1..]);
    for &c in &row.cols[1..] {
        let ci = c as usize;
        let (w, b) = (ci / 64, 1u64 << (ci % 64));
        if w == cur_word {
            *word |= b;
        } else {
            acc.bits[w] |= b;
        }
    }
    if let Some(&c) = row.cols.last() {
        acc.hi = acc.hi.max(c as usize / 64);
    }
    row.cols.len() as u64 - 1
}

/// Move every non-zero entry from word `w` on into `out`, scaled.
fn acc_drain_from<F: PrimeField>(
    f: &F,
    acc: &mut Acc<F::Wide>,
    w: usize,
    scale: F::Elem,
    out: &mut Row<F::Elem>,
) {
    let mut w = w;
    let wz = f.wide_zero();
    while w <= acc.hi {
        let mut word = acc.bits[w];
        acc.bits[w] = 0;
        while word != 0 {
            let b = word.trailing_zeros() as usize;
            word &= word - 1;
            let c = w * 64 + b;
            let v = f.wide_reduce(&acc.vals[c]);
            acc.vals[c] = wz;
            if !f.is_zero(v) {
                out.cols.push(c as u32);
                out.vals.push(f.mul(v, scale));
            }
        }
        w += 1;
    }
}

/// Echelon form of `rows` (the input echelon), as in `f4_fp_tower`.
fn echelon<F: PrimeField>(
    f: &F,
    mut rows: Vec<Row<F::Elem>>,
    n_cols: usize,
    muladds: &mut u64,
    deadline: Option<Instant>,
) -> Option<Vec<Row<F::Elem>>> {
    rows.retain(|r| !r.cols.is_empty());
    rows.sort_by_key(|r| (r.cols[0], r.cols.len()));
    let mut pivot_of = vec![NONE; n_cols];
    let mut pivots: Vec<Row<F::Elem>> = Vec::new();
    let mut acc = Acc::new(n_cols, f.wide_zero());
    let wz = f.wide_zero();
    let cap = f.lazy_capacity();
    for (k, row) in rows.into_iter().enumerate() {
        if k % 256 == 0 && deadline.is_some_and(|d| Instant::now() >= d) {
            return None;
        }
        if pivot_of[row.cols[0] as usize] == NONE {
            let inv = f.inv(row.vals[0]).expect("a row's lead is non-zero");
            let vals = row.vals.iter().map(|&v| f.mul(v, inv)).collect();
            pivot_of[row.cols[0] as usize] = pivots.len() as u32;
            pivots.push(Row {
                cols: row.cols,
                vals,
            });
            continue;
        }
        acc_load(f, &mut acc, &row);
        let mut used = 0u64;
        let mut w = row.cols[0] as usize / 64;
        let mut found: Option<Row<F::Elem>> = None;
        'scan: while w <= acc.hi {
            let mut word = acc.bits[w];
            acc.bits[w] = 0;
            while word != 0 {
                let b = word.trailing_zeros() as usize;
                word &= word - 1;
                let c = w * 64 + b;
                let v = f.wide_reduce(&acc.vals[c]);
                acc.vals[c] = wz;
                if f.is_zero(v) {
                    continue;
                }
                let p = pivot_of[c];
                if p != NONE {
                    if used >= cap {
                        // Every entry outside the bitset is zero.
                        renormalise(f, &mut acc.vals);
                        used = 0;
                    }
                    used += 1;
                    *muladds += acc_sub_tail(f, &mut acc, v, &pivots[p as usize], w, &mut word);
                    continue;
                }
                let inv = f.inv(v).expect("non-zero");
                let mut out = Row {
                    cols: vec![c as u32],
                    vals: vec![f.one()],
                };
                acc.bits[w] = word;
                acc_drain_from(f, &mut acc, w, inv, &mut out);
                found = Some(out);
                break 'scan;
            }
            w += 1;
        }
        if let Some(out) = found {
            pivot_of[out.cols[0] as usize] = pivots.len() as u32;
            pivots.push(out);
        }
    }
    Some(pivots)
}

enum Stop {
    Deadline,
    Oversize,
}

#[derive(Default)]
struct ElimStats {
    residual_rows: usize,
    full_rank_after: Option<usize>,
    skipped_rows: usize,
    q_cols: usize,
    dense_entries: u64,
    muladds: u64,
    ms_reducers: f64,
    ms_residues: f64,
}

/// Matrix rows can borrow coefficients from the immutable basis until a
/// promoted pivot needs normalization.
struct MatrixRow<'a, E: Clone> {
    cols: Vec<u32>,
    vals: Cow<'a, [E]>,
}

fn form_matrix_row<'a, F: PrimeField, R: TowerRingOps<F>>(
    ring: &R,
    poly: &'a Elem<F::Elem>,
    mult: Mono,
    col_of: &MonoMap<u32>,
    borrow_coefficients: bool,
) -> MatrixRow<'a, F::Elem> {
    let mask = mask_of(mult);
    let support = &poly.cols[poly.start as usize..][..poly.vals.len()];
    // A disjoint shift is injective and preserves monomial order. A row
    // with holes, or one subject to tower rewriting, needs owned values.
    if borrow_coefficients
        && poly.len() == poly.vals.len()
        && (mask == 0 || support.iter().all(|&m| mask_of(m) & mask == 0))
    {
        let free = free_of(mult);
        let cols = support
            .iter()
            .map(|&m| col_of[&mono(mask_of(m) | mask, add_free(free_of(m), free))])
            .collect();
        return MatrixRow {
            cols,
            vals: Cow::Borrowed(&poly.vals),
        };
    }
    let product = ring.mul_elem(poly, mult);
    MatrixRow {
        cols: product.monos.iter().map(|m| col_of[m]).collect(),
        vals: Cow::Owned(product.coefs),
    }
}

/// Forms row `k` of a set of rows on demand.
type FormRow<'a, E> = &'a (dyn Fn(usize) -> MatrixRow<'a, E> + Sync);

/// The pivots of an elimination (see `f4_fp_tower::Echelon`).
struct Echelon<E> {
    q_col: Vec<u32>,
    leads: Vec<u32>,
    rows: Vec<Vec<E>>,
}

/// `row[off..] −= v·b` (lazy), reducing and reloading `row` first when it
/// has taken `cap` products since its load (`used` counts them); the
/// multiply-adds it counts.
#[inline]
fn sub_row<F: PrimeField>(
    f: &F,
    row: &mut [F::Wide],
    off: usize,
    used: &mut u64,
    cap: u64,
    v: F::Elem,
    b: &[F::Elem],
) -> u64 {
    if *used >= cap {
        renormalise(f, row);
        *used = 0;
    }
    *used += 1;
    f.row_sub(&mut row[off..], v, b);
    b.len() as u64
}

/// Reduce a row of accumulators and reload it, so that its product count
/// starts again; returns whether any entry is non-zero.
#[inline]
fn renormalise<F: PrimeField>(f: &F, row: &mut [F::Wide]) -> bool {
    let mut any = false;
    for x in row.iter_mut() {
        let v = f.wide_reduce(x);
        any |= !f.is_zero(v);
        *x = f.wide_from(v);
    }
    any
}

#[derive(Clone, Copy, Default)]
struct ResidualStorage {
    stream_rows: bool,
    compact: bool,
    row_local_reducers: bool,
    serial: bool,
}

enum ResidualValues<E, W> {
    Canonical(Vec<E>),
    Wide(Vec<W>),
}

fn finish_residual<F: PrimeField>(
    f: &F,
    row: ResidualValues<F::Elem, F::Wide>,
    scratch: &mut Vec<F::Wide>,
    new_leads: &[u32],
    ech: &[Vec<F::Elem>],
    cap: u64,
    muladds: &mut u64,
) -> Option<(usize, Vec<F::Elem>)> {
    let mut owned;
    let acc = match row {
        ResidualValues::Wide(row) => {
            owned = row;
            owned.as_mut_slice()
        }
        ResidualValues::Canonical(row) => {
            if new_leads.iter().all(|&l| f.is_zero(row[l as usize])) {
                let lead = row.iter().position(|&v| !f.is_zero(v))?;
                let inv = f.inv(row[lead]).expect("non-zero");
                let pivot = row[lead..].iter().map(|&v| f.mul(v, inv)).collect();
                return Some((lead, pivot));
            }
            scratch.clear();
            scratch.extend(row.into_iter().map(|v| f.wide_from(v)));
            scratch.as_mut_slice()
        }
    };
    // The parallel block normalized the row, so no products have accumulated.
    let mut used = 0;
    for &l in new_leads {
        let l = l as usize;
        let a = f.wide_reduce(&acc[l]);
        if !f.is_zero(a) {
            *muladds += sub_row(f, acc, l, &mut used, cap, a, &ech[l]);
        }
    }
    let l = acc.iter().position(|x| !f.is_zero(f.wide_reduce(x)))?;
    let inv = f.inv(f.wide_reduce(&acc[l])).expect("non-zero");
    let mut row = vec![f.zero(); acc.len() - l];
    f.row_reduce_scaled(&acc[l..], inv, &mut row);
    Some((l, row))
}

/// One step's matrix, eliminated in the manner of Faugère–Lachartre; the
/// `u32` engine's `eliminate` over `F` (its documentation applies).
#[allow(clippy::too_many_arguments)]
fn eliminate<F: PrimeField>(
    f: &F,
    n_cols: usize,
    piv_leads: &[u32],
    piv_row: FormRow<F::Elem>,
    pivot_of: &[u32],
    n_s: usize,
    s_row: FormRow<F::Elem>,
    deadline: Option<Instant>,
    max_dense: Option<u64>,
    full_rank_exit: bool,
    storage: ResidualStorage,
    st: &mut ElimStats,
) -> Result<Echelon<F::Elem>, Stop> {
    let wz = f.wide_zero();
    let cap = f.lazy_capacity();
    let mut q_of = vec![NONE; n_cols];
    let mut q_start = vec![0u32; n_cols];
    let mut q_col: Vec<u32> = Vec::new();
    for c in 0..n_cols {
        q_start[c] = q_col.len() as u32;
        if pivot_of[c] == NONE {
            q_of[c] = q_col.len() as u32;
            q_col.push(c as u32);
        }
    }
    let nq = q_col.len();
    st.q_cols = nq;
    let tail_len = |c: u32| nq - q_start[c as usize] as usize;
    st.dense_entries = piv_leads.iter().map(|&c| tail_len(c) as u64).sum();
    if max_dense.is_some_and(|cap| st.dense_entries > cap) {
        return Err(Stop::Oversize);
    }
    let expired = AtomicBool::new(false);
    let past = || {
        if expired.load(AtomicOrdering::Relaxed) {
            return true;
        }
        if deadline.is_some_and(|d| Instant::now() >= d) {
            expired.store(true, AtomicOrdering::Relaxed);
            return true;
        }
        false
    };

    // 1. B' = A⁻¹B, the rightmost lead first.
    let started = Instant::now();
    let n_piv = piv_leads.len();
    let mut order: Vec<u32> = (0..n_piv as u32).collect();
    order.sort_unstable_by_key(|&k| std::cmp::Reverse(piv_leads[k as usize]));
    let mut pos = vec![0u32; n_piv];
    for (i, &k) in order.iter().enumerate() {
        pos[k as usize] = i as u32;
    }
    let mut bred: Vec<Vec<F::Elem>> = vec![Vec::new(); n_piv];
    const BLOCK: usize = 64;
    for (b, block) in order.chunks(BLOCK).enumerate() {
        let first = (b * BLOCK) as u32;
        type Partial<W, E> = (Vec<W>, Vec<(u32, E)>, u64, u64);
        let reduce = |&k: &u32| {
            let s0 = q_start[piv_leads[k as usize] as usize] as usize;
            let mut acc = vec![wz; nq - s0];
            let mut later = Vec::new();
            let mut work = 0u64;
            let mut used = 0u64;
            if past() {
                return (acc, later, work, used);
            }
            let row = piv_row(k as usize);
            debug_assert_eq!(row.cols[0], piv_leads[k as usize]);
            debug_assert!(f.is_one(row.vals[0]), "a pivot row must be monic");
            for (&c, &v) in row.cols[1..].iter().zip(&row.vals[1..]) {
                if q_of[c as usize] != NONE {
                    acc[q_of[c as usize] as usize - s0] = f.wide_from(v);
                }
            }
            for (&c, &v) in row.cols[1..].iter().zip(&row.vals[1..]) {
                let cu = c as usize;
                if q_of[cu] != NONE {
                    continue;
                }
                let j = pivot_of[cu];
                if pos[j as usize] < first {
                    let off = q_start[cu] as usize - s0;
                    work += sub_row(f, &mut acc, off, &mut used, cap, v, &bred[j as usize]);
                } else {
                    later.push((j, v));
                }
            }
            (acc, later, work, used)
        };
        let partial: Vec<Partial<F::Wide, F::Elem>> = if storage.serial {
            block.iter().map(reduce).collect()
        } else {
            block.par_iter().map(reduce).collect()
        };
        if expired.load(AtomicOrdering::Relaxed) {
            return Err(Stop::Deadline);
        }
        for (&k, (mut acc, later, work, mut used)) in block.iter().zip(partial) {
            st.muladds += work;
            let s0 = q_start[piv_leads[k as usize] as usize] as usize;
            for (j, v) in later {
                let off = q_start[piv_leads[j as usize] as usize] as usize - s0;
                st.muladds += sub_row(f, &mut acc, off, &mut used, cap, v, &bred[j as usize]);
            }
            let mut out = vec![f.zero(); acc.len()];
            f.row_reduce(&acc, &mut out);
            bred[k as usize] = out;
        }
    }
    let residues_started = Instant::now();
    st.ms_reducers = (residues_started - started).as_secs_f64() * 1e3;

    // 2 and 3. The S-rows, in chunks.
    let mut ech: Vec<Vec<F::Elem>> = vec![Vec::new(); nq];
    let mut leads: Vec<u32> = Vec::new();
    // The `u32` engine's block and chunk sizes, whatever the accumulator's
    // width: they decide which pivots reduce which rows first, so they set
    // the multiply-add count, and a report must not depend on the backend.
    let per_task = ((1usize << 18) / (8 * nq.max(1))).clamp(4, 64);
    let chunk = per_task * 2 * rayon::current_num_threads().max(1);
    type Residual<E, W> = (Option<ResidualValues<E, W>>, bool);
    type Reduced<E, W> = (Vec<Residual<E, W>>, u64);
    let mut scratch = Vec::new();
    let all: Vec<usize> = (0..n_s).collect();
    let mut done = 0usize;
    if nq == 0 {
        st.full_rank_after = Some(0);
    }
    for rows in all.chunks(chunk) {
        if full_rank_exit && leads.len() == nq {
            st.skipped_rows += n_s - done;
            break;
        }
        let reduce = |ks: &[usize]| {
            if past() {
                return (Vec::new(), 0);
            }
            let loaded =
                (!storage.stream_rows).then(|| ks.iter().map(|&k| s_row(k)).collect::<Vec<_>>());
            let mut acc = vec![wz; ks.len() * nq];
            let mut used = vec![0u64; ks.len()];
            let mut work = 0u64;
            let mut ents: Vec<(u32, u32, F::Elem)> = Vec::new();
            for (r, &k) in ks.iter().enumerate() {
                let streamed;
                let row = if let Some(rows) = &loaded {
                    &rows[r]
                } else {
                    streamed = s_row(k);
                    &streamed
                };
                debug_assert!(row.cols.windows(2).all(|w| w[0] < w[1]));
                let acc_row = &mut acc[r * nq..(r + 1) * nq];
                for (&c, &v) in row.cols.iter().zip(row.vals.iter()) {
                    let q = q_of[c as usize];
                    if q != NONE {
                        acc_row[q as usize] = f.wide_from(v);
                    } else if !storage.row_local_reducers {
                        ents.push((c, r as u32, v));
                    }
                }
                // Load all coefficients before applying any updates.
                // Each row visits the same pivots in column order.
                if storage.row_local_reducers {
                    for (&c, &v) in row.cols.iter().zip(row.vals.iter()) {
                        let col = c as usize;
                        let pivot = pivot_of[col];
                        if pivot != NONE {
                            work += sub_row(
                                f,
                                acc_row,
                                q_start[col] as usize,
                                &mut used[r],
                                cap,
                                v,
                                &bred[pivot as usize],
                            );
                        }
                    }
                }
            }
            // (column, row) is unique, so this is the `u32` engine's order.
            ents.sort_unstable_by_key(|e| (e.0, e.1));
            for &(c, r, v) in &ents {
                let r = r as usize;
                work += sub_row(
                    f,
                    &mut acc[r * nq..(r + 1) * nq],
                    q_start[c as usize] as usize,
                    &mut used[r],
                    cap,
                    v,
                    &bred[pivot_of[c as usize] as usize],
                );
            }
            let residual: Vec<bool> = (0..ks.len())
                .map(|r| {
                    acc[r * nq..(r + 1) * nq]
                        .iter()
                        .any(|x| !f.is_zero(f.wide_reduce(x)))
                })
                .collect();
            let live: Vec<usize> = (0..ks.len()).filter(|&r| residual[r]).collect();
            for &l in &leads {
                let l = l as usize;
                for &r in &live {
                    let a = f.wide_reduce(&acc[r * nq + l]);
                    if !f.is_zero(a) {
                        let row = &mut acc[r * nq..(r + 1) * nq];
                        work += sub_row(f, row, l, &mut used[r], cap, a, &ech[l]);
                    }
                }
            }
            let mut out: Vec<_> = residual.iter().map(|&x| (None, x)).collect();
            for r in live {
                let row = &mut acc[r * nq..(r + 1) * nq];
                if storage.compact {
                    let mut coefficients = vec![f.zero(); nq];
                    f.row_reduce(row, &mut coefficients);
                    if coefficients.iter().any(|&v| !f.is_zero(v)) {
                        out[r].0 = Some(ResidualValues::Canonical(coefficients));
                    }
                } else if renormalise(f, row) {
                    out[r].0 = Some(ResidualValues::Wide(row.to_vec()));
                }
            }
            (out, work)
        };
        let reduced: Vec<Reduced<F::Elem, F::Wide>> = if storage.serial {
            rows.chunks(per_task).map(reduce).collect()
        } else {
            rows.par_chunks(per_task).map(reduce).collect()
        };
        if expired.load(AtomicOrdering::Relaxed) {
            return Err(Stop::Deadline);
        }
        let mut new_leads: Vec<u32> = Vec::new();
        let mut residues = Vec::with_capacity(rows.len());
        for (out, work) in reduced {
            st.muladds += work;
            residues.extend(out);
        }
        for (i, (acc, residual)) in residues.into_iter().enumerate() {
            if full_rank_exit && leads.len() + new_leads.len() == nq {
                st.skipped_rows += rows.len() - i;
                break;
            }
            st.residual_rows += usize::from(residual);
            let Some(acc) = acc else { continue };
            let Some((l, row)) =
                finish_residual(f, acc, &mut scratch, &new_leads, &ech, cap, &mut st.muladds)
            else {
                continue;
            };
            ech[l] = row;
            let at = new_leads.partition_point(|&m| m < l as u32);
            new_leads.insert(at, l as u32);
            if leads.len() + new_leads.len() == nq {
                st.full_rank_after = Some(done + i + 1);
            }
        }
        done += rows.len();
        leads.extend(new_leads);
        leads.sort_unstable();
    }
    st.ms_residues = residues_started.elapsed().as_secs_f64() * 1e3;

    Ok(Echelon {
        q_col,
        leads,
        rows: ech,
    })
}

// ── Pairs and the basis ──────────────────────────────────────────────

#[derive(Clone, Copy, Debug)]
enum PairKind {
    Critical(u32, u32),
    Tower(u32, u8),
}

#[derive(Clone, Copy, Debug)]
struct Pair {
    kind: PairKind,
    lcm: Mono,
    deg: u32,
}

struct State<E> {
    polys: Vec<Elem<E>>,
    lm: Vec<Mono>,
    active: Vec<bool>,
    lm_index: MonoMap<u32>,
    pairs: Vec<Pair>,
}

impl<E: Copy + PartialEq> State<E> {
    /// Becker–Weispfenning `UPDATE` plus the tower pairs (as in
    /// `f4_fp_tower`).
    fn insert(&mut self, h_poly: Elem<E>, rep: &mut TowerF4Report, bounded_four: bool) {
        let h = self.polys.len();
        let lh = h_poly.lm();
        self.polys.push(h_poly);
        self.lm.push(lh);
        self.active.push(false);

        let dh = degree_of(lh);
        let mut bits = mask_of(lh);
        while bits != 0 {
            let v = bits.trailing_zeros();
            bits &= bits - 1;
            self.pairs.push(Pair {
                kind: PairKind::Tower(h as u32, v as u8),
                lcm: lh,
                deg: dh + 1,
            });
        }
        let mut groups: MonoMap<(u32, bool)> = MonoMap::default();
        for g in 0..h {
            if !self.active[g] {
                continue;
            }
            let l = lcm(lh, self.lm[g]);
            let e = groups.entry(l).or_insert((g as u32, false));
            if coprime(lh, self.lm[g]) {
                e.1 = true;
            }
        }
        let mut kept: Vec<(u32, Mono)> = Vec::new();
        for (&l, &(g, has_coprime)) in &groups {
            let intermediate = if bounded_four {
                bounded_four_between(lh, l, groups.keys().copied())
            } else {
                any_between(lh, l, |c| groups.contains_key(&c))
            };
            if intermediate {
                rep.pairs_chain_skipped += 1;
                continue;
            }
            if has_coprime {
                rep.pairs_product_skipped += 1;
                continue;
            }
            kept.push((g, l));
        }
        let lm = &self.lm;
        let mut dropped = 0u64;
        self.pairs.retain(|p| match p.kind {
            PairKind::Tower(..) => true,
            PairKind::Critical(i, j) => {
                let keep = !divides(lh, p.lcm)
                    || lcm(lm[i as usize], lh) == p.lcm
                    || lcm(lm[j as usize], lh) == p.lcm;
                if !keep {
                    dropped += 1;
                }
                keep
            }
        });
        rep.pairs_chain_skipped += dropped;
        kept.sort_unstable_by_key(|&(g, _)| g);
        for (g, l) in kept {
            self.pairs.push(Pair {
                kind: PairKind::Critical(g, h as u32),
                lcm: l,
                deg: degree_of(l),
            });
        }
        for g in 0..h {
            if self.active[g] && divides(lh, self.lm[g]) {
                self.active[g] = false;
                if self.lm_index.get(&self.lm[g]) == Some(&(g as u32)) {
                    self.lm_index.remove(&self.lm[g]);
                }
            }
        }
        self.active[h] = true;
        self.lm_index.insert(lh, h as u32);
    }

    /// An active element whose leading monomial divides `m`, the shortest.
    fn reducer_for(&self, m: Mono) -> Option<u32> {
        let mask = mask_of(m);
        let fm = free_of(m);
        let mut best: Option<u32> = None;
        let mut s = mask;
        loop {
            let mut fv = [0u8; MAX_FREE];
            loop {
                if let Some(&g) = self.lm_index.get(&mono(s, fv)) {
                    if best
                        .is_none_or(|b| self.polys[g as usize].len() < self.polys[b as usize].len())
                    {
                        best = Some(g);
                    }
                }
                let mut k = 0;
                loop {
                    if k == MAX_FREE {
                        break;
                    }
                    if fv[k] < fm[k] {
                        fv[k] += 1;
                        break;
                    }
                    fv[k] = 0;
                    k += 1;
                }
                if k == MAX_FREE {
                    break;
                }
            }
            if s == 0 {
                break;
            }
            s = (s - 1) & mask;
        }
        best
    }

    /// Same shortest reducer and zero-mask odometer tie order as reducer_for,
    /// but bounded by the stored map size rather than the exponent box volume.
    fn reducer_for_bounded_four(&self, m: Mono) -> Option<u32> {
        self.lm_index
            .iter()
            .filter(|(lm, _)| divides(**lm, m))
            .min_by_key(|(lm, g)| {
                let e = free_of(**lm);
                (self.polys[**g as usize].len(), [e[3], e[2], e[1], e[0]])
            })
            .map(|(_, &g)| g)
    }

    fn active_lms(&self) -> Vec<Mono> {
        (0..self.polys.len())
            .filter(|&g| self.active[g])
            .map(|g| self.lm[g])
            .collect()
    }
}

#[derive(Clone, Copy, Debug)]
struct RowDesc {
    mult: Mono,
    g: u32,
    lead: Mono,
    len: u32,
}

#[allow(clippy::too_many_arguments)]
fn scan_products<F: PrimeField, R: TowerRingOps<F>>(
    ring: &R,
    polys: &[Elem<F::Elem>],
    todo: &[(Mono, u32)],
    skip: usize,
    out: &mut Vec<RowDesc>,
    examined: &mut MonoMap<()>,
    frontier: &mut Vec<Mono>,
    support_only: bool,
    serial: bool,
) -> u64 {
    let mut terms = 0u64;
    for batch in todo.chunks(1024) {
        let product = |&(mult, g): &(Mono, u32)| {
            let GPoly { monos, coefs } = ring.mul_elem(&polys[g as usize], mult);
            // Keep the computed support after square rewriting and
            // cancellation. The baseline holds the full batch in memory.
            (monos, (!support_only).then_some(coefs))
        };
        let products: Vec<_> = if serial {
            batch.iter().map(product).collect()
        } else {
            batch.par_iter().map(product).collect()
        };
        for (&(mult, g), (monos, _)) in batch.iter().zip(&products) {
            let Some(&lead) = monos.first() else { continue };
            terms += monos.len() as u64;
            out.push(RowDesc {
                mult,
                g,
                lead,
                len: monos.len() as u32,
            });
            for &m in monos.iter().skip(skip) {
                if examined.insert(m, ()).is_none() {
                    frontier.push(m);
                }
            }
        }
    }
    terms
}

// ── The algorithm ────────────────────────────────────────────────────

/// **F4 on `R` over `F`** for the ideal generated by `input` (tower normal
/// forms): `f4_fp_tower::f4_tower` with the arithmetic of the backend.
/// Native bounded diagnostic buffer plus fixed result/event metadata admission.
/// Observer-owned allocations are outside native accounting.
pub const BOUNDED_F4_METADATA_BYTES: u64 = 4096;

/// Explicit admission limits for the empty-tower Fp64 bounded profile.
/// Work and bytes are conservative reservations, not executed operations or RSS.
#[derive(Clone, Debug)]
pub struct BoundedF4Limits {
    pub work: u64,
    pub bytes: u64,
    pub rows: usize,
    pub columns: usize,
    pub basis: usize,
    pub pairs: usize,
    pub steps: usize,
    pub events: usize,
}
impl Default for BoundedF4Limits {
    fn default() -> Self {
        Self {
            work: 16_777_216,
            bytes: 64 * 1024 * 1024,
            rows: 8192,
            columns: 8192,
            basis: 256,
            pairs: 32768,
            steps: 64,
            events: 4096,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BoundedF4Stop {
    Complete,
    UnitDerived,
    DegreeLimit,
    WorkLimit,
    StorageAdmission,
    Deadline,
    ObserverFailure(String),
    InvalidInput,
}
#[derive(Clone, Debug)]
pub struct BoundedF4Event {
    pub boundary: &'static str,
    pub sequence: usize,
    pub work_reserved: u64,
    pub bytes_peak_reserved: u64,
}
pub struct BoundedF4Report {
    pub native: GTowerF4Report<u64>,
    pub stop: BoundedF4Stop,
    pub work_reserved: u64,
    pub bytes_peak_reserved: u64,
    pub acknowledged_events: usize,
    pub native_backend_invoked: bool,
    /// Legacy partial statistics do not certify completed pair processing.
    pub native_statistics_complete: bool,
}
struct Admission<'a> {
    bounded_four: bool,
    limits: &'a BoundedF4Limits,
    observer: &'a mut dyn FnMut(&BoundedF4Event) -> Result<(), String>,
    stop: Option<BoundedF4Stop>,
    work: u64,
    peak: u64,
    events: usize,
    invoked: bool,
    selected_pending: usize,
}
impl Admission<'_> {
    fn reject(&mut self, stop: BoundedF4Stop) -> bool {
        if self.stop.is_none() {
            self.stop = Some(stop);
        }
        false
    }
    fn permit(&mut self, work: Option<u64>, bytes: Option<u64>) -> bool {
        if self.stop.is_some() {
            return false;
        }
        let Some(next) = work.and_then(|w| self.work.checked_add(w)) else {
            return self.reject(BoundedF4Stop::WorkLimit);
        };
        if next > self.limits.work {
            return self.reject(BoundedF4Stop::WorkLimit);
        }
        // Never refund a reservation. This cumulative upper bound also covers
        // overlapping kernels, temporary copies and the final output basis.
        let Some(bytes) = bytes.and_then(|b| self.peak.checked_add(b)) else {
            return self.reject(BoundedF4Stop::StorageAdmission);
        };
        if bytes > self.limits.bytes {
            return self.reject(BoundedF4Stop::StorageAdmission);
        }
        self.work = next;
        self.peak = self.peak.max(bytes);
        true
    }
    fn event(&mut self, boundary: &'static str) -> bool {
        if self.stop.is_some() {
            return false;
        }
        if self.events >= self.limits.events {
            return self.reject(BoundedF4Stop::StorageAdmission);
        }
        let event = BoundedF4Event {
            boundary,
            sequence: self.events + 1,
            work_reserved: self.work,
            bytes_peak_reserved: self.peak,
        };
        if let Err(error) = (self.observer)(&event) {
            // One admitted fixed-capacity UTF-8 buffer, at most512 Unicode scalars.
            // The original error String was allocated by the caller's observer.
            let mut diagnostic = String::with_capacity(2048);
            diagnostic.extend(error.chars().take(512));
            return self.reject(BoundedF4Stop::ObserverFailure(diagnostic));
        }
        self.events += 1;
        true
    }
    fn kernel(&mut self, rows: usize, cols: usize, basis: u64, pairs: usize) -> bool {
        if rows > self.limits.rows || cols > self.limits.columns {
            return self.reject(BoundedF4Stop::StorageAdmission);
        }
        let r = rows as u64 + 1;
        let c = cols as u64 + 1;
        let work = r
            .checked_mul(c)
            .and_then(|v| v.checked_mul(r + c + 128))
            .and_then(|v| v.checked_mul(64));
        let bytes = r
            .checked_mul(c)
            .and_then(|v| v.checked_mul(16))
            .and_then(|v| v.checked_add(basis))
            .and_then(|v| v.checked_add(pairs as u64 + 1))
            .and_then(|v| v.checked_mul(256));
        self.permit(work, bytes)
    }
    fn insertion<E: Copy + PartialEq>(&mut self, state: &State<E>, value: &Elem<E>) -> bool {
        let h = state.polys.len();
        if h >= self.limits.basis
            || state
                .pairs
                .len()
                .saturating_add(h)
                .saturating_add(self.selected_pending)
                > self.limits.pairs
        {
            return self.reject(BoundedF4Stop::StorageAdmission);
        }
        let slots = state
            .polys
            .iter()
            .map(|p| (p.cols.len() + p.vals.len()) as u64)
            .sum::<u64>()
            + (value.cols.len() + value.vals.len()) as u64;
        if slots > 262144 {
            return self.reject(BoundedF4Stop::StorageAdmission);
        }
        let work = if self.bounded_four {
            bounded_four_insertion_work(h, state.pairs.len())
        } else {
            (h as u64 + 1)
                .checked_mul(h as u64 + 1)
                .and_then(|v| v.checked_mul(65 * 65 * 8))
                .and_then(|v| v.checked_add(state.pairs.len() as u64 * 16))
        };
        self.permit(
            work,
            slots
                .checked_add((state.pairs.len() + h + 1) as u64 * 8)
                .and_then(|v| v.checked_mul(256)),
        )
    }
    fn products<E: Copy + PartialEq>(
        &mut self,
        state: &State<E>,
        jobs: &[(Mono, u32)],
        rows: usize,
        examined: usize,
        nnz: u64,
    ) -> bool {
        let terms = jobs
            .iter()
            .map(|&(_, g)| state.polys[g as usize].vals.len() as u64)
            .sum::<u64>();
        if !self.permit(terms.checked_mul(8), Some(0)) {
            return false;
        }
        for &(mult, g) in jobs {
            let p = &state.polys[g as usize];
            let e = free_of(mult);
            for &m in &p.cols[p.start as usize..p.start as usize + p.vals.len()] {
                let f = free_of(m);
                if (0..if self.bounded_four { 4 } else { 2 })
                    .any(|k| u16::from(e[k]) + u16::from(f[k]) > 64)
                {
                    return self.reject(BoundedF4Stop::StorageAdmission);
                }
            }
        }
        // Ordinary monomial multiplication cannot expand the stored source slots.
        let total = nnz.saturating_add(terms);
        if rows.saturating_add(jobs.len()) > self.limits.rows
            || total > 1_048_576
            || (examined as u64).saturating_add(terms) > self.limits.columns as u64
        {
            return self.reject(BoundedF4Stop::StorageAdmission);
        }
        let basis = state
            .polys
            .iter()
            .map(|p| (p.cols.len() + p.vals.len()) as u64)
            .sum::<u64>();
        self.permit(
            terms.checked_mul(65 * 65 * 8 + 256),
            total
                .checked_mul(16)
                .and_then(|v| v.checked_add(basis))
                .and_then(|v| v.checked_add(state.pairs.len() as u64 * 8))
                .and_then(|v| v.checked_mul(256)),
        )
    }
}

fn bounded_four_between(lo: Mono, hi: Mono, mut keys: impl Iterator<Item = Mono>) -> bool {
    keys.any(|c| c != hi && divides(lo, c) && divides(c, hi))
}

fn bounded_four_insertion_work(h: usize, pairs: usize) -> Option<u64> {
    let h = u64::try_from(h).ok()?.checked_add(1)?;
    let pairs = u64::try_from(pairs).ok()?;
    h.checked_mul(h)?
        .checked_mul(256)?
        .checked_add(pairs.checked_add(h)?.checked_mul(64)?)
}

fn bounded_four_frontier_work(frontier: usize, basis: usize) -> Option<u64> {
    u64::try_from(frontier)
        .ok()?
        .checked_mul(u64::try_from(basis).ok()?.checked_add(1)?)?
        .checked_mul(128)
}

/// Bounded ordinary-polynomial profiles with two or four free variables.
/// Observer failure is sticky. Kernel permits cover all rows concurrently;
/// reservations deliberately overcount and do not certify executed instructions.
pub fn f4_tower_generic_bounded(
    input: &[GPoly<u64>],
    ring: &GTowerRing<super::fp_backend::Fp64>,
    opts: &TowerF4Options,
    limits: &BoundedF4Limits,
    observer: &mut dyn FnMut(&BoundedF4Event) -> Result<(), String>,
) -> BoundedF4Report {
    use num_traits::ToPrimitive;
    let mut gate = Admission {
        bounded_four: ring.n_free == 4,
        limits,
        observer,
        stop: None,
        work: 0,
        peak: 0,
        events: 0,
        invoked: false,
        selected_pending: 0,
    };
    let hard = BoundedF4Limits::default();
    let valid_limits = limits.work > 0
        && limits.work <= hard.work
        && limits.bytes > 0
        && limits.bytes <= hard.bytes
        && limits.rows > 0
        && limits.rows <= hard.rows
        && limits.columns > 0
        && limits.columns <= hard.columns
        && limits.basis > 0
        && limits.basis <= hard.basis
        && limits.pairs > 0
        && limits.pairs <= hard.pairs
        && limits.steps > 0
        && limits.steps <= hard.steps
        && limits.events > 0
        && limits.events <= hard.events;
    let valid_field =
        ring.field.modulus().to_u64().is_some_and(|p| {
            (5..(1u64 << 61)).contains(&p) && super::residual_walk::is_prime_u64(p)
        });
    let valid = valid_limits
        && valid_field
        && ring.rules.is_empty()
        && matches!(ring.n_free, 2 | 4)
        && input.len() <= if ring.n_free == 4 { 5 } else { 3 }
        && !input.is_empty()
        && opts.max_degree <= 12
        && opts.stop_staircase.is_none()
        && !opts.full_rank_exit
        && opts.on_step.is_none()
        && opts.on_stop.is_none()
        && input.iter().map(|p| p.monos.len()).sum::<usize>()
            <= if ring.n_free == 4 { 125 } else { 75 }
        && input.iter().all(|p| {
            p.monos.len() == p.coefs.len()
                && p.monos.len() <= 33
                && p.monos.windows(2).all(|w| w[0] > w[1])
                && p.coefs
                    .iter()
                    .all(|&v| v < ring.field.modulus().to_u64().unwrap() && !ring.field.is_zero(v))
                && p.monos.iter().all(|&m| {
                    mask_of(m) == 0
                        && m == mono(0, free_of(m))
                        && degree_of(m) <= 32
                        && free_of(m)[ring.n_free..].iter().all(|&e| e == 0)
                })
        });
    let native = if !valid {
        gate.reject(BoundedF4Stop::InvalidInput);
        GTowerF4Report {
            stats: TowerF4Report::default(),
            basis: vec![],
        }
    } else if !gate.permit(Some(0), Some(BOUNDED_F4_METADATA_BYTES)) || !gate.event("begin") {
        GTowerF4Report {
            stats: TowerF4Report::default(),
            basis: vec![],
        }
    } else {
        let mut bounded_opts = opts.clone();
        let ceiling = Instant::now() + std::time::Duration::from_secs(5);
        bounded_opts.deadline = Some(opts.deadline.map_or(ceiling, |d| d.min(ceiling)));
        f4_generic_inner(input, ring, &bounded_opts, Some(&mut gate))
    };
    let normal_stop = if native.stats.timed_out {
        BoundedF4Stop::Deadline
    } else if native.stats.oversize {
        BoundedF4Stop::StorageAdmission
    } else if native.stats.inconsistent {
        BoundedF4Stop::UnitDerived
    } else if native.stats.pairs_above_bound != 0 {
        BoundedF4Stop::DegreeLimit
    } else {
        BoundedF4Stop::Complete
    };
    if gate.stop.is_none() {
        gate.event("terminal");
    }
    let stop = gate.stop.unwrap_or(normal_stop);
    let native_statistics_complete =
        matches!(stop, BoundedF4Stop::Complete | BoundedF4Stop::UnitDerived);
    BoundedF4Report {
        stop,
        native_statistics_complete,
        native,
        work_reserved: gate.work,
        bytes_peak_reserved: gate.peak,
        acknowledged_events: gate.events,
        native_backend_invoked: gate.invoked,
    }
}

pub fn f4_tower_generic<F: PrimeField>(
    input: &[GPoly<F::Elem>],
    ring: &GTowerRing<F>,
    opts: &TowerF4Options,
) -> GTowerF4Report<F::Elem> {
    f4_generic_inner(input, ring, opts, None)
}

/// F4 over a general quadratic bitmask quotient ring [`GQuadTowerRing`],
/// using the exact same symbolic preprocessing, Gebauer–Möller criteria,
/// tower pairs and lazy dense elimination kernels as [`f4_tower_generic`].
pub fn f4_quad_tower_generic<F: PrimeField>(
    input: &[GPoly<F::Elem>],
    ring: &GQuadTowerRing<F>,
    opts: &TowerF4Options,
) -> GTowerF4Report<F::Elem> {
    f4_generic_inner(input, ring, opts, None)
}

fn f4_generic_inner<F: PrimeField, R: TowerRingOps<F>>(
    input: &[GPoly<F::Elem>],
    ring: &R,
    opts: &TowerF4Options,
    mut admission: Option<&mut Admission<'_>>,
) -> GTowerF4Report<F::Elem> {
    ring.check();
    let borrow_coefficients =
        admission.is_none() && std::env::var("F4_TOWER_BORROW_COEFFICIENTS").as_deref() == Ok("1");
    let support_only = admission.is_none()
        && std::env::var("F4_TOWER_SYMBOLIC_SUPPORT_ONLY").as_deref() == Ok("1");
    let storage = if admission.is_none() {
        ResidualStorage {
            stream_rows: std::env::var("F4_TOWER_STREAM_S_ROWS").as_deref() == Ok("1"),
            row_local_reducers: std::env::var("F4_TOWER_ROW_LOCAL_REDUCERS").as_deref() == Ok("1"),
            serial: std::env::var("F4_TOWER_SERIAL_SINGLE_WORKER").as_deref() == Ok("1")
                && rayon::current_num_threads() == 1,
            compact: std::mem::size_of::<F::Elem>() < std::mem::size_of::<F::Wide>()
                && std::env::var("F4_TOWER_COMPACT_RESIDUES").as_deref() == Ok("1"),
        }
    } else {
        ResidualStorage::default()
    };
    let f = ring.field();
    assert!(
        f.lazy_capacity() >= 1,
        "f4_tower_generic: the backend's lazy capacity is zero"
    );
    let zero = f.zero();
    let started = Instant::now();
    let mut rep = TowerF4Report::default();
    let finish = |mut rep: TowerF4Report, basis: Vec<GPoly<F::Elem>>| {
        rep.ms = started.elapsed().as_secs_f64() * 1e3;
        GTowerF4Report { stats: rep, basis }
    };
    let unit = || {
        vec![GPoly {
            monos: vec![ONE],
            coefs: vec![f.one()],
        }]
    };

    if let Some(gate) = admission.as_mut() {
        if opts.deadline.is_some_and(|d| Instant::now() >= d) {
            gate.reject(BoundedF4Stop::Deadline);
            return finish(rep, vec![]);
        }
        let cols = input.iter().map(|p| p.monos.len()).sum();
        if !gate.kernel(input.len(), cols, 0, 0) {
            return finish(rep, vec![]);
        }
        gate.invoked = true;
    }
    let inputs: Vec<GPoly<F::Elem>> = input.iter().filter(|p| !p.is_empty()).cloned().collect();
    if inputs.iter().any(|p| p.is_unit()) {
        rep.inconsistent = true;
        return finish(rep, unit());
    }

    let start = {
        let mut all: Vec<Mono> = inputs
            .iter()
            .flat_map(|p| p.monos.iter().copied())
            .collect();
        all.sort_unstable_by(|a, b| b.cmp(a));
        all.dedup();
        let col_of: MonoMap<u32> = all
            .iter()
            .enumerate()
            .map(|(i, &m)| (m, i as u32))
            .collect();
        let rows: Vec<Row<F::Elem>> = inputs
            .iter()
            .map(|p| Row {
                cols: p.monos.iter().map(|m| col_of[m]).collect(),
                vals: p.coefs.clone(),
            })
            .collect();
        match echelon(f, rows, all.len(), &mut rep.muladds, opts.deadline) {
            Some(piv) => piv
                .into_iter()
                .map(|r| GPoly {
                    monos: r.cols.iter().map(|&c| all[c as usize]).collect(),
                    coefs: r.vals,
                })
                .collect::<Vec<_>>(),
            None => {
                rep.timed_out = true;
                return finish(rep, inputs);
            }
        }
    };
    if let Some(gate) = admission.as_mut() {
        if !gate.event("initial_echelon") {
            return finish(rep, start);
        }
    }
    if start.iter().any(|p| p.is_unit()) {
        rep.inconsistent = true;
        return finish(rep, unit());
    }
    let mut start = start;
    start.sort_by_key(|p| std::cmp::Reverse(p.lm().unwrap()));

    let mut s: State<F::Elem> = State {
        polys: Vec::new(),
        lm: Vec::new(),
        active: Vec::new(),
        lm_index: MonoMap::default(),
        pairs: Vec::new(),
    };
    for p in start {
        let value = Elem::from_poly(p);
        if let Some(gate) = admission.as_mut() {
            if !gate.insertion(&s, &value) {
                return finish(rep, s.polys.iter().map(|p| p.to_poly(zero)).collect());
            }
        }
        s.insert(
            value,
            &mut rep,
            admission.as_ref().is_some_and(|g| g.bounded_four),
        );
    }
    let mut learned = (0u32, 0usize, 0usize);
    let mut max_cols_so_far = 0usize;

    let active_basis = |s: &State<F::Elem>| -> Vec<GPoly<F::Elem>> {
        (0..s.polys.len())
            .filter(|&g| s.active[g])
            .map(|g| s.polys[g].to_poly(zero))
            .collect()
    };
    let kept = |s: &State<F::Elem>, tr: &mut StepTrace| {
        tr.basis_active = s.active.iter().filter(|&&a| a).count();
        tr.basis_kept = s.polys.len();
        tr.basis_entries = s.polys.iter().map(|p| p.vals.len() as u64).sum();
        tr.pairs_left = s.pairs.len();
    };
    let record = |rep: &mut TowerF4Report, learned: (u32, usize, usize)| {
        rep.solving_degree_max = learned.0;
        rep.max_cols_to_solution = learned.1;
        rep.steps_to_solution = learned.2;
    };

    while !s.pairs.is_empty() {
        if opts.deadline.is_some_and(|d| Instant::now() >= d) {
            rep.timed_out = true;
            break;
        }
        if let Some(gate) = admission.as_mut() {
            if !gate.permit(
                Some(s.pairs.len() as u64 * 64),
                Some((s.pairs.len() as u64 + 1) * 1024),
            ) {
                break;
            }
        }
        let d = s.pairs.iter().map(|p| p.deg).min().unwrap();
        if d > opts.max_degree {
            rep.pairs_above_bound = s.pairs.len();
            break;
        }
        if let Some(gate) = admission.as_mut() {
            let count = s.pairs.iter().filter(|p| p.deg == d).count();
            if rep.steps >= gate.limits.steps || count > 4096 {
                gate.reject(BoundedF4Stop::StorageAdmission);
                break;
            }
        }
        let step_started = Instant::now();
        let (selected, rest): (Vec<Pair>, Vec<Pair>) = s.pairs.drain(..).partition(|p| p.deg == d);
        s.pairs = rest;
        if let Some(gate) = admission.as_mut() {
            gate.selected_pending = selected.len();
        }
        rep.steps += 1;
        rep.degree_reached = rep.degree_reached.max(d);
        let mut tr = StepTrace {
            degree: d,
            ..Default::default()
        };

        let mut seen: HashMap<(Mono, u32), (), BuildHasherDefault<MonoHasher>> = HashMap::default();
        let mut jobs: Vec<(Mono, u32)> = Vec::new();
        let mut lcm_cols: MonoMap<()> = MonoMap::default();
        for p in &selected {
            match p.kind {
                PairKind::Critical(i, j) => {
                    tr.critical_pairs += 1;
                    lcm_cols.insert(p.lcm, ());
                    for g in [i, j] {
                        let mult = quotient(p.lcm, s.lm[g as usize]);
                        if seen.insert((mult, g), ()).is_none() {
                            jobs.push((mult, g));
                        }
                    }
                }
                PairKind::Tower(g, v) => {
                    tr.tower_pairs += 1;
                    let mult = mono(1u64 << v, [0; MAX_FREE]);
                    if seen.insert((mult, g), ()).is_none() {
                        jobs.push((mult, g));
                    }
                }
            }
        }
        rep.critical_pairs_reduced += tr.critical_pairs as u64;
        rep.tower_pairs_reduced += tr.tower_pairs as u64;

        let mut examined: MonoMap<()> = lcm_cols.clone();
        let mut frontier: Vec<Mono> = Vec::new();
        let mut s_desc: Vec<RowDesc> = Vec::with_capacity(jobs.len());
        if let Some(gate) = admission.as_mut() {
            if !gate.products(&s, &jobs, 0, examined.len(), 0) {
                s.pairs.extend(selected);
                break;
            }
        }
        let mut nnz = scan_products(
            ring,
            &s.polys,
            &jobs,
            0,
            &mut s_desc,
            &mut examined,
            &mut frontier,
            support_only,
            storage.serial,
        );
        let mut r_desc: Vec<RowDesc> = Vec::new();
        let mut aborted = false;
        while !frontier.is_empty() {
            if opts.deadline.is_some_and(|dl| Instant::now() >= dl) {
                aborted = true;
                break;
            }
            if let Some(gate) = admission.as_mut() {
                let work = if gate.bounded_four {
                    bounded_four_frontier_work(frontier.len(), s.polys.len())
                } else {
                    Some(frontier.len() as u64 * 65 * 65 * 8)
                };
                let bytes = if gate.bounded_four {
                    nnz.checked_add(s.pairs.len() as u64)
                        .and_then(|v| v.checked_add(1))
                        .and_then(|v| v.checked_mul(4096))
                        .and_then(|v| {
                            (frontier.len() as u64)
                                .checked_add(1)
                                .and_then(|f| f.checked_mul(64))
                                .and_then(|f| v.checked_add(f))
                        })
                } else {
                    Some((nnz + s.pairs.len() as u64 + 1) * 4096)
                };
                if !gate.permit(work, bytes) {
                    aborted = true;
                    break;
                }
            }
            let bounded_four = admission.as_ref().is_some_and(|g| g.bounded_four);
            let find = |&m: &Mono| {
                (
                    m,
                    if bounded_four {
                        s.reducer_for_bounded_four(m)
                    } else {
                        s.reducer_for(m)
                    },
                )
            };
            let found: Vec<_> = if storage.serial {
                frontier.iter().map(find).collect()
            } else {
                frontier.par_iter().map(find).collect()
            };
            frontier.clear();
            let mut todo: Vec<(Mono, u32)> = Vec::new();
            for &(m, g) in &found {
                if let Some(g) = g {
                    todo.push((quotient(m, s.lm[g as usize]), g));
                }
            }
            if let Some(gate) = admission.as_mut() {
                if !gate.products(&s, &todo, s_desc.len() + r_desc.len(), examined.len(), nnz) {
                    aborted = true;
                    break;
                }
            }
            nnz += scan_products(
                ring,
                &s.polys,
                &todo,
                1,
                &mut r_desc,
                &mut examined,
                &mut frontier,
                support_only,
                storage.serial,
            );
            if opts.max_nnz.is_some_and(|cap| nnz > cap) {
                rep.oversize = true;
                aborted = true;
                break;
            }
        }
        if aborted {
            if !rep.oversize && admission.as_ref().is_none_or(|g| g.stop.is_none()) {
                rep.timed_out = true;
            }
            s.pairs.extend(selected);
            tr.nnz = nnz;
            kept(&s, &mut tr);
            tr.ms = step_started.elapsed().as_secs_f64() * 1e3;
            if let Some(cb) = opts.on_stop {
                cb(rep.steps, rep.oversize, &tr);
            }
            rep.stopped_step = Some(tr);
            break;
        }
        rep.reducer_rows += r_desc.len() as u64;

        if let Some(gate) = admission.as_mut() {
            let slots = s
                .polys
                .iter()
                .map(|p| (p.cols.len() + p.vals.len()) as u64)
                .sum();
            if !gate.kernel(
                s_desc.len() + r_desc.len(),
                examined.len(),
                slots,
                s.pairs.len(),
            ) {
                s.pairs.extend(selected);
                break;
            }
        }
        let mut cols: Vec<Mono> = examined.keys().copied().collect();
        drop(examined);
        if storage.serial {
            cols.sort_unstable_by(|a, b| b.cmp(a));
        } else {
            cols.par_sort_unstable_by(|a, b| b.cmp(a));
        }
        let col_of: MonoMap<u32> = cols
            .iter()
            .enumerate()
            .map(|(i, &m)| (m, i as u32))
            .collect();
        let n_cols = cols.len();
        let mut pivot_of = vec![NONE; n_cols];
        let mut piv: Vec<RowDesc> = r_desc;
        for (k, d) in piv.iter().enumerate() {
            pivot_of[col_of[&d.lead] as usize] = k as u32;
        }
        let n_reducers = piv.len();
        s_desc.sort_by_key(|d| (std::cmp::Reverse(d.lead), d.len));
        let mut s_list: Vec<RowDesc> = Vec::with_capacity(s_desc.len());
        for d in s_desc {
            let c = col_of[&d.lead] as usize;
            if pivot_of[c] == NONE && lcm_cols.contains_key(&d.lead) {
                pivot_of[c] = piv.len() as u32;
                piv.push(d);
            } else {
                s_list.push(d);
            }
        }
        tr.promoted_rows = piv.len() - n_reducers;
        tr.s_rows = s_list.len();
        tr.reducer_rows = n_reducers;
        tr.cols = n_cols;
        tr.nnz = nnz;
        rep.max_rows = rep.max_rows.max(s_list.len() + piv.len());
        rep.max_cols = rep.max_cols.max(n_cols);
        rep.max_nnz = rep.max_nnz.max(nnz);
        max_cols_so_far = max_cols_so_far.max(n_cols);

        tr.ms_rows = step_started.elapsed().as_secs_f64() * 1e3;

        let polys = &s.polys;
        let form = |d: &RowDesc| {
            let row = form_matrix_row(
                ring,
                &polys[d.g as usize],
                d.mult,
                &col_of,
                borrow_coefficients,
            );
            debug_assert_eq!(row.cols.len(), d.len as usize);
            row
        };
        let piv_row = |k: usize| {
            let mut r = form(&piv[k]);
            if !f.is_one(r.vals[0]) {
                debug_assert!(k >= n_reducers);
                let inv = f.inv(r.vals[0]).expect("non-zero lead");
                for v in r.vals.to_mut() {
                    *v = f.mul(*v, inv);
                }
            }
            r
        };
        let s_row = |k: usize| form(&s_list[k]);
        let piv_leads: Vec<u32> = piv.iter().map(|d| col_of[&d.lead]).collect();
        let mut st = ElimStats::default();
        let result = eliminate(
            f,
            n_cols,
            &piv_leads,
            &piv_row,
            &pivot_of,
            s_list.len(),
            &s_row,
            opts.deadline,
            opts.max_dense.or(opts.max_nnz),
            opts.full_rank_exit,
            storage,
            &mut st,
        );
        tr.muladds = st.muladds;
        rep.muladds += st.muladds;
        tr.residual_rows = st.residual_rows;
        tr.full_rank_after = st.full_rank_after;
        tr.skipped_rows = st.skipped_rows;
        rep.rows_skipped += st.skipped_rows as u64;
        tr.residual_cols = st.q_cols;
        tr.dense_entries = st.dense_entries;
        tr.ms_reduce = st.ms_reducers;
        tr.ms_echelon = st.ms_residues;
        rep.max_residual_rows = rep.max_residual_rows.max(st.residual_rows);
        rep.max_dense_entries = rep.max_dense_entries.max(st.dense_entries);
        let ech = match result {
            Ok(ech) => ech,
            Err(stop) => {
                match stop {
                    Stop::Deadline => rep.timed_out = true,
                    Stop::Oversize => rep.oversize = true,
                }
                s.pairs.extend(selected);
                kept(&s, &mut tr);
                tr.ms = step_started.elapsed().as_secs_f64() * 1e3;
                if let Some(cb) = opts.on_stop {
                    cb(rep.steps, rep.oversize, &tr);
                }
                rep.stopped_step = Some(tr);
                break;
            }
        };
        let update_started = Instant::now();

        let Echelon {
            q_col,
            leads,
            rows: mut ech_rows,
        } = ech;
        let q_monos: Arc<[Mono]> = q_col.iter().map(|&c| cols[c as usize]).collect();
        let mut fresh: Vec<Elem<F::Elem>> = leads
            .iter()
            .map(|&l| {
                Elem::new(
                    zero,
                    q_monos.clone(),
                    l,
                    std::mem::take(&mut ech_rows[l as usize]),
                )
            })
            .collect();
        drop(ech_rows);
        tr.fresh = fresh.len();
        tr.fresh_min_degree = fresh.iter().map(|p| degree_of(p.lm())).min().unwrap_or(0);
        if !fresh.is_empty() {
            learned = (learned.0.max(d), max_cols_so_far, rep.steps);
            rep.last_productive_degree = d;
        }
        if fresh.iter().any(|p| p.lm() == ONE) {
            rep.inconsistent = true;
            record(&mut rep, learned);
            kept(&s, &mut tr);
            tr.ms = step_started.elapsed().as_secs_f64() * 1e3;
            if let Some(gate) = admission.as_mut() {
                if !gate.event("step") {
                    return finish(rep, active_basis(&s));
                }
            }
            if let Some(cb) = opts.on_step {
                cb(rep.steps, &tr);
            }
            rep.trace.push(tr);
            return finish(rep, unit());
        }
        fresh.sort_by_key(|p| std::cmp::Reverse(p.lm()));
        for p in fresh {
            debug_assert!(f.is_one(p.vals[0]), "an echelon row is monic");
            if let Some(gate) = admission.as_mut() {
                if !gate.insertion(&s, &p) {
                    s.pairs.extend(selected);
                    return finish(rep, active_basis(&s));
                }
            }
            s.insert(
                p,
                &mut rep,
                admission.as_ref().is_some_and(|g| g.bounded_four),
            );
        }
        kept(&s, &mut tr);
        tr.ms_update = update_started.elapsed().as_secs_f64() * 1e3;
        tr.ms = step_started.elapsed().as_secs_f64() * 1e3;
        if let Some(gate) = admission.as_mut() {
            if !gate.event("step") {
                break;
            }
        }
        if let Some(cb) = opts.on_step {
            cb(rep.steps, &tr);
        }
        rep.trace.push(tr);
        if let Some(gate) = admission.as_mut() {
            gate.selected_pending = 0;
        }

        if let Some(bound) = opts.stop_staircase {
            if !s.pairs.is_empty() {
                if let Some(count) =
                    staircase_at_most(&s.active_lms(), ring.n_tower(), ring.n_free(), bound)
                {
                    rep.staircase_at_stop = Some(count);
                    break;
                }
            }
        }
    }
    record(&mut rep, learned);
    let basis = active_basis(&s);
    finish(rep, basis)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::f4_fp_tower::f4_tower;
    use crate::cryptanalysis::fp_backend::{Fp224, Fp32, Fp64, FpWide, SqrtPre};
    use crate::cryptanalysis::fp_backend_ifma::Fp52;
    use num_bigint::BigUint;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    #[test]
    fn matrix_row_borrows_only_when_the_shift_preserves_coefficients() {
        let p = 288_230_445_959_117_953;
        let f = Fp64::new(p);
        let one = f.one();
        let minus_one = f.from_u64(p - 1);
        let mut ring = GTowerRing {
            field: f.clone(),
            rules: vec![GSquareRule {
                next: None,
                a: f.zero(),
                b: f.zero(),
                c: f.zero(),
                d: one,
            }],
            n_free: 1,
        };
        let exponents = |degree| {
            let mut free = [0; MAX_FREE];
            free[0] = degree;
            free
        };
        let x = mono(0, exponents(1));
        let y = mono(1, exponents(0));
        let xy = mono(1, exponents(1));
        let x2 = mono(0, exponents(2));
        let dense = Elem::from_poly(GPoly::from_terms(&f, vec![(y, minus_one), (ONE, one)]));

        let col_of = [xy, x]
            .into_iter()
            .enumerate()
            .map(|(i, m)| (m, i as u32))
            .collect();
        let baseline = form_matrix_row(&ring, &dense, x, &col_of, false);
        let mut shared = form_matrix_row(&ring, &dense, x, &col_of, true);
        assert!(matches!(shared.vals, Cow::Borrowed(_)));
        assert_eq!(shared.cols, [0, 1]);
        assert_eq!(shared.vals, baseline.vals);
        shared.vals.to_mut()[0] = one;
        assert_eq!(dense.vals, [minus_one, one]);

        // Multiplication by y rewrites y² to 1. It changes the leading
        // monomial and reverses the coefficients in the sorted row.
        let col_of = [(y, 0), (ONE, 1)].into_iter().collect();
        let rewritten = form_matrix_row(&ring, &dense, y, &col_of, true);
        assert!(matches!(rewritten.vals, Cow::Owned(_)));
        assert_eq!(rewritten.cols, [0, 1]);
        assert_eq!(rewritten.vals.as_ref(), [one, minus_one]);

        let with_hole = Elem::new(
            f.zero(),
            Arc::from([x2, x, ONE]),
            0,
            vec![one, f.zero(), minus_one],
        );
        let col_of = [(x2, 0), (x, 1), (ONE, 2)].into_iter().collect();
        let sparse = form_matrix_row(&ring, &with_hole, ONE, &col_of, true);
        assert!(matches!(sparse.vals, Cow::Owned(_)));
        assert_eq!(sparse.cols, [0, 2]);
        assert_eq!(sparse.vals.as_ref(), [one, minus_one]);

        // A different square rule makes the same multiplication cancel.
        ring.rules[0].c = one;
        ring.rules[0].d = f.zero();
        let zero = form_matrix_row(&ring, &dense, y, &col_of, true);
        assert!(zero.cols.is_empty() && zero.vals.is_empty());
    }

    #[test]
    fn residual_storage_preserves_pivots_cancellation_and_rank_exit() {
        let p = 288_230_445_959_117_953;
        let f = Fp64::new(p);
        let one = f.one();
        let zero = f.zero();
        let neg = f.from_u64(p - 1);
        let two = f.from_u64(2);
        let three = f.from_u64(3);
        let pivot = |_| MatrixRow {
            cols: vec![0, 1],
            vals: Cow::Owned(vec![one, neg]),
        };
        let s_row = |k| {
            let (cols, vals) = match k {
                0 => (vec![0, 1], vec![one, neg]),
                2 => (vec![1, 2], vec![neg, neg]),
                3 => (vec![1, 3], vec![two, three]),
                4 => (vec![4], vec![neg]),
                139 => (vec![2, 4], vec![one, one]),
                _ => (vec![1, 2], vec![one, one]),
            };
            MatrixRow {
                cols,
                vals: Cow::Owned(vals),
            }
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        let run = |stream_rows, compact, row_local_reducers, serial| {
            pool.install(|| {
                let mut stats = ElimStats::default();
                let result = eliminate(
                    &f,
                    5,
                    &[0],
                    &pivot,
                    &[0, NONE, NONE, NONE, NONE],
                    141,
                    &s_row,
                    None,
                    None,
                    true,
                    ResidualStorage {
                        stream_rows,
                        compact,
                        row_local_reducers,
                        serial,
                    },
                    &mut stats,
                )
                .ok()
                .expect("unbounded matrix");
                (result, stats)
            })
        };
        let (base, base_stats) = run(false, false, false, false);
        let minus_three_halves = f.neg(f.mul(three, f.inv(two).unwrap()));
        assert_eq!(base.q_col, [1, 2, 3, 4]);
        assert_eq!(base.leads, [0, 1, 2, 3]);
        assert_eq!(
            base.rows,
            [
                vec![one, one, zero, zero],
                vec![one, minus_three_halves, zero],
                vec![one, zero],
                vec![one],
            ]
        );
        assert_eq!(base_stats.full_rank_after, Some(140));
        assert_eq!(base_stats.skipped_rows, 1);
        for mask in 1..16 {
            let (result, stats) = run(mask & 1 != 0, mask & 2 != 0, mask & 4 != 0, mask & 8 != 0);
            assert_eq!(result.q_col, base.q_col);
            assert_eq!(result.leads, base.leads);
            assert_eq!(result.rows, base.rows);
            assert_eq!(stats.residual_rows, base_stats.residual_rows);
            assert_eq!(stats.full_rank_after, base_stats.full_rank_after);
            assert_eq!(stats.skipped_rows, base_stats.skipped_rows);
            assert_eq!(stats.muladds, base_stats.muladds);
        }
    }

    #[test]
    fn row_local_reducers_apply_multiple_triangular_pivots() {
        let f = Fp64::new(288230445959117953);
        let row = |cols, coefficients: &[u64]| MatrixRow {
            cols,
            vals: Cow::Owned(coefficients.iter().map(|&v| f.from_u64(v)).collect()),
        };
        let pivot = |k| match k {
            0 => row(vec![0, 1, 2, 3], &[1, 2, 3, 4]),
            _ => row(vec![1, 2, 3], &[1, 5, 6]),
        };
        let source = |k| match k {
            0 => row(vec![0, 1, 2, 3], &[2, 3, 1, 2]),
            1 => row(vec![0, 1, 2, 3], &[2, 3, 1, 1]),
            _ => row(vec![0, 1, 2, 3], &[2, 3, 2, 2]),
        };
        for row_local_reducers in [false, true] {
            let mut stats = ElimStats::default();
            let echelon = eliminate(
                &f,
                4,
                &[0, 1],
                &pivot,
                &[0, 1, NONE, NONE],
                3,
                &source,
                None,
                None,
                false,
                ResidualStorage {
                    row_local_reducers,
                    ..ResidualStorage::default()
                },
                &mut stats,
            )
            .ok()
            .expect("unbounded matrix");
            assert_eq!(echelon.q_col, [2, 3]);
            assert_eq!(echelon.leads, [0, 1]);
            assert_eq!(echelon.rows, [vec![f.one(), f.zero()], vec![f.one()]]);
            assert_eq!(stats.residual_rows, 2);
            assert_eq!(stats.muladds, 14);
        }
    }

    fn bounded_fixture(p: u64, sum: u64) -> (GTowerRing<Fp64>, Vec<GPoly<u64>>, TowerF4Options) {
        let ring = GTowerRing {
            field: Fp64::new(p),
            rules: vec![],
            n_free: 2,
        };
        let raw = [
            vec![(vec![1, 0], 1), (vec![0, 1], 1), (vec![0, 0], p - sum)],
            vec![(vec![2, 0], 1), (vec![1, 0], p - 1)],
            vec![(vec![0, 2], 1), (vec![0, 1], p - 1)],
        ];
        let input = raw.iter().map(|poly| ring.from_raw(poly)).collect();
        let mut opts = TowerF4Options::new(6);
        opts.full_rank_exit = false;
        (ring, input, opts)
    }

    fn bounded_four_fixture(
        p: u64,
        sum: u64,
    ) -> (GTowerRing<Fp64>, Vec<GPoly<u64>>, TowerF4Options) {
        let ring = GTowerRing {
            field: Fp64::new(p),
            rules: vec![],
            n_free: 4,
        };
        // x+y=sum, x and y Boolean, z=x and w=y. All four coordinates
        // participate, and the nonlinear critical pairs require actual reduction.
        let raw = [
            vec![
                (vec![1, 0, 0, 0], 1),
                (vec![0, 1, 0, 0], 1),
                (vec![0, 0, 0, 0], p - sum),
            ],
            vec![(vec![2, 0, 0, 0], 1), (vec![1, 0, 0, 0], p - 1)],
            vec![(vec![0, 2, 0, 0], 1), (vec![0, 1, 0, 0], p - 1)],
            vec![(vec![0, 0, 1, 0], 1), (vec![1, 0, 0, 0], p - 1)],
            vec![(vec![0, 0, 0, 1], 1), (vec![0, 1, 0, 0], p - 1)],
        ];
        let input = raw.iter().map(|p| ring.from_raw(p)).collect();
        let mut opts = TowerF4Options::new(6);
        opts.full_rank_exit = false;
        (ring, input, opts)
    }

    #[test]
    fn bounded_four_fixed_systems_reduce_nontrivially_under_unchanged_caps() {
        for p in [17, 2_305_843_009_213_693_951] {
            for sum in [1, 3] {
                let (ring, input, opts) = bounded_four_fixture(p, sum);
                let old = f4_tower_generic(&input, &ring, &opts);
                let r = f4_tower_generic_bounded(
                    &input,
                    &ring,
                    &opts,
                    &BoundedF4Limits::default(),
                    &mut |_| Ok(()),
                );
                assert!(r.native_backend_invoked);
                assert!(r.native_statistics_complete);
                assert!(r.native.stats.steps > 0, "must execute nonlinear reduction");
                assert!(r.native.stats.critical_pairs_reduced > 0);
                assert_eq!(
                    r.stop,
                    if sum == 1 {
                        BoundedF4Stop::Complete
                    } else {
                        BoundedF4Stop::UnitDerived
                    }
                );
                assert_eq!(r.native.basis, old.basis);
                assert_eq!(r.native.stats.inconsistent, sum == 3);
                let mut roots = Vec::new();
                for bits in 0u8..16 {
                    let x: [u64; 4] = std::array::from_fn(|k| u64::from((bits >> k) & 1));
                    let original_root = x[0] + x[1] == sum && x[2] == x[0] && x[3] == x[1];
                    let basis_root = r.native.basis.iter().all(|poly| {
                        let mut value = ring.field.zero();
                        for (&m, &c) in poly.monos.iter().zip(&poly.coefs) {
                            let mut term = c;
                            for (i, e) in free_of(m).iter().enumerate() {
                                for _ in 0..*e {
                                    term = ring.field.mul(term, ring.field.from_u64(x[i]));
                                }
                            }
                            value = ring.field.add(value, term);
                        }
                        ring.field.is_zero(value)
                    });
                    assert_eq!(basis_root, original_root);
                    if original_root {
                        roots.push(x);
                    }
                }
                assert_eq!(roots.len(), if sum == 1 { 2 } else { 0 });
            }
        }
    }

    #[test]
    fn bounded_four_searches_preserve_interval_and_odometer_representative() {
        let ring = GTowerRing {
            field: Fp64::new(17),
            rules: vec![],
            n_free: 4,
        };
        let mut s = State {
            polys: Vec::new(),
            lm: Vec::new(),
            active: Vec::new(),
            lm_index: MonoMap::default(),
            pairs: Vec::new(),
        };
        // The degree bits rank these differently from the original odometer.
        for e in [[3, 0, 0, 0], [0, 0, 0, 1], [0, 2, 0, 0], [3, 0, 0, 0]] {
            let m = mono(0, [e[0], e[1], e[2], e[3], 0]);
            let p = GPoly::from_terms(&ring.field, vec![(m, ring.field.one())]);
            let g = s.polys.len() as u32;
            s.polys.push(Elem::from_poly(p));
            s.lm.push(m);
            s.active.push(true);
            s.lm_index.insert(m, g);
        }
        assert_eq!(
            s.reducer_for_bounded_four(mono(0, [3, 2, 0, 1, 0])),
            Some(3)
        );
        // Cached nonzero count, not dense-tail length, determines shortest.
        let tail: Arc<[Mono]> = vec![
            mono(0, [3, 0, 0, 0, 0]),
            mono(0, [1, 0, 0, 0, 0]),
            mono(0, [0; 5]),
        ]
        .into();
        s.polys[3] = Elem::new(
            ring.field.zero(),
            tail.clone(),
            0,
            vec![ring.field.one(), ring.field.zero(), ring.field.zero()],
        );
        let query = mono(0, [3, 0, 0, 1, 0]);
        assert_eq!(s.reducer_for_bounded_four(query), Some(3));
        assert_eq!(s.reducer_for_bounded_four(query), s.reducer_for(query));
        s.polys[3] = Elem::new(
            ring.field.zero(),
            tail,
            0,
            vec![ring.field.one(), ring.field.zero(), ring.field.one()],
        );
        assert_eq!(s.reducer_for_bounded_four(query), Some(1));
        assert_eq!(s.reducer_for_bounded_four(query), s.reducer_for(query));
        for a in 0..=3 {
            for b in 0..=2 {
                for d in 0..=1 {
                    let m = mono(0, [a, b, 0, d, 0]);
                    assert_eq!(s.reducer_for_bounded_four(m), s.reducer_for(m));
                }
            }
        }
        let lo = mono(0, [1, 0, 0, 1, 0]);
        let hi = mono(0, [3, 2, 1, 2, 0]);
        for keys in [
            vec![hi],
            vec![lo],
            vec![mono(0, [2, 1, 0, 1, 0])],
            vec![mono(0, [0, 1, 0, 1, 0])],
        ] {
            assert_eq!(
                bounded_four_between(lo, hi, keys.iter().copied()),
                any_between(lo, hi, |c| keys.contains(&c))
            );
        }
    }

    #[test]
    fn bounded_four_work_storage_boundaries_and_sticky_observer() {
        let (ring, input, opts) = bounded_four_fixture(17, 1);
        let first = f4_tower_generic_bounded(
            &input,
            &ring,
            &opts,
            &BoundedF4Limits::default(),
            &mut |_| Ok(()),
        );
        assert_eq!(first.stop, BoundedF4Stop::Complete);
        for bytes in [false, true] {
            for less in [0, 1] {
                let mut limits = BoundedF4Limits::default();
                if bytes {
                    limits.bytes = first.bytes_peak_reserved - less;
                } else {
                    limits.work = first.work_reserved - less;
                }
                let r = f4_tower_generic_bounded(&input, &ring, &opts, &limits, &mut |_| Ok(()));
                if less == 0 {
                    assert_eq!(r.stop, BoundedF4Stop::Complete);
                } else {
                    assert!(!r.native_statistics_complete);
                    assert_eq!(
                        r.stop,
                        if bytes {
                            BoundedF4Stop::StorageAdmission
                        } else {
                            BoundedF4Stop::WorkLimit
                        }
                    );
                }
            }
        }
        let mut calls = 0;
        let r = f4_tower_generic_bounded(
            &input,
            &ring,
            &opts,
            &BoundedF4Limits::default(),
            &mut |e| {
                calls += 1;
                if e.boundary == "initial_echelon" {
                    Err("fixed refusal".into())
                } else {
                    Ok(())
                }
            },
        );
        assert_eq!(calls, 2);
        assert!(matches!(r.stop, BoundedF4Stop::ObserverFailure(_)));
        assert!(!r.native_statistics_complete);
        assert_eq!(bounded_four_insertion_work(usize::MAX, usize::MAX), None);
        assert_eq!(bounded_four_frontier_work(usize::MAX, usize::MAX), None);
    }

    #[test]
    fn bounded_four_coordinate_three_checks_precede_product_work() {
        let (ring, mut input, opts) = bounded_four_fixture(17, 1);
        input[0].monos[0] = mono(0, [0, 0, 0, 32, 0]) & ((1u128 << 104) - 1);
        let mut calls = 0;
        let r = f4_tower_generic_bounded(
            &input,
            &ring,
            &opts,
            &BoundedF4Limits::default(),
            &mut |_| {
                calls += 1;
                Ok(())
            },
        );
        assert_eq!(r.stop, BoundedF4Stop::InvalidInput);
        assert_eq!(calls, 0);
        let p = GPoly::from_terms(
            &ring.field,
            vec![(mono(0, [0, 0, 0, 32, 0]), ring.field.one())],
        );
        let s = State {
            polys: vec![Elem::from_poly(p)],
            lm: vec![mono(0, [0, 0, 0, 32, 0])],
            active: vec![true],
            lm_index: MonoMap::default(),
            pairs: vec![],
        };
        let limits = BoundedF4Limits::default();
        let mut observer = |_: &BoundedF4Event| Ok(());
        let mut gate = Admission {
            bounded_four: true,
            limits: &limits,
            observer: &mut observer,
            stop: None,
            work: 0,
            peak: 0,
            events: 0,
            invoked: false,
            selected_pending: 0,
        };
        assert!(gate.products(&s, &[(mono(0, [0, 0, 0, 32, 0]), 0)], 0, 0, 0));
        // A rejected subsequent batch cannot reserve product buffers.
        let admitted_bytes = gate.peak;
        assert!(!gate.products(&s, &[(mono(0, [0, 0, 0, 33, 0]), 0)], 0, 0, 0));
        assert_eq!(gate.stop, Some(BoundedF4Stop::StorageAdmission));
        assert_eq!(gate.peak, admitted_bytes);
    }

    #[test]
    fn bounded_fp64_matches_legacy_on_fixed_positive_and_negative_systems() {
        for p in [17, 2_305_843_009_213_693_951] {
            for sum in [1, 3] {
                let (ring, input, opts) = bounded_fixture(p, sum);
                let old = f4_tower_generic(&input, &ring, &opts);
                let mut events = vec![];
                let bounded = f4_tower_generic_bounded(
                    &input,
                    &ring,
                    &opts,
                    &BoundedF4Limits::default(),
                    &mut |e| {
                        events.push(e.clone());
                        Ok(())
                    },
                );
                assert_eq!(
                    bounded.stop,
                    if sum == 3 {
                        BoundedF4Stop::UnitDerived
                    } else {
                        BoundedF4Stop::Complete
                    }
                );
                assert_eq!(bounded.native.basis, old.basis);
                assert_eq!(bounded.native.stats.inconsistent, sum == 3);
                assert!(bounded.native_backend_invoked);
                assert_eq!(events.first().unwrap().boundary, "begin");
                assert_eq!(events.last().unwrap().boundary, "terminal");
                assert_eq!(bounded.acknowledged_events, events.len());
                let roots: Vec<_> = (0u64..2)
                    .flat_map(|x| (0u64..2).map(move |y| (x, y)))
                    .filter(|&(x, y)| (x + y) % p == sum)
                    .collect();
                assert_eq!(roots.len(), if sum == 1 { 2 } else { 0 });
            }
        }
    }

    #[test]
    fn bounded_wide_coefficients_remain_canonical_and_untruncated() {
        let p = 2_305_843_009_213_693_951;
        let ring = GTowerRing {
            field: Fp64::new(p),
            rules: vec![],
            n_free: 2,
        };
        let input = vec![
            ring.from_raw(&[(vec![1, 0], 1), (vec![0, 0], 2)]),
            ring.from_raw(&[(vec![0, 1], 1), (vec![0, 0], 3)]),
            ring.from_raw(&[(vec![1, 0], 1), (vec![0, 1], 1), (vec![0, 0], 5)]),
        ];
        let mut opts = TowerF4Options::new(6);
        opts.full_rank_exit = false;
        let result = f4_tower_generic_bounded(
            &input,
            &ring,
            &opts,
            &BoundedF4Limits::default(),
            &mut |_| Ok(()),
        );
        assert_eq!(result.stop, BoundedF4Stop::Complete);
        let point = [ring.field.from_u64(p - 2), ring.field.from_u64(p - 3)];
        for poly in input.iter().chain(&result.native.basis) {
            assert!(ring.field.is_zero(ring.eval(poly, &point)));
        }
        assert_eq!(ring.field.to_u64(point[0]), Some(p - 2));
        assert_eq!(ring.field.to_u64(point[1]), Some(p - 3));
    }

    #[test]
    fn bounded_diagnostic_storage_is_admitted_before_observer() {
        let (ring, input, opts) = bounded_fixture(17, 1);
        for bytes in [BOUNDED_F4_METADATA_BYTES - 1, BOUNDED_F4_METADATA_BYTES] {
            let limits = BoundedF4Limits {
                bytes,
                ..BoundedF4Limits::default()
            };
            let mut calls = 0;
            let report = f4_tower_generic_bounded(&input, &ring, &opts, &limits, &mut |_| {
                calls += 1;
                Err("🦀".repeat(600))
            });
            assert!(!report.native_backend_invoked);
            assert_eq!(report.work_reserved, 0);
            assert_eq!(report.acknowledged_events, 0);
            if bytes < BOUNDED_F4_METADATA_BYTES {
                assert_eq!(calls, 0);
                assert_eq!(report.bytes_peak_reserved, 0);
                assert_eq!(report.stop, BoundedF4Stop::StorageAdmission);
            } else {
                assert_eq!(calls, 1);
                assert_eq!(report.bytes_peak_reserved, BOUNDED_F4_METADATA_BYTES);
                let BoundedF4Stop::ObserverFailure(message) = report.stop else {
                    panic!("expected observer refusal")
                };
                assert_eq!(message.chars().count(), 512);
                assert_eq!(message.len(), 2048);
                assert_eq!(message, "🦀".repeat(512));
            }
        }
    }

    #[test]
    fn bounded_initial_work_and_storage_refusal_precede_backend_entry() {
        let (ring, input, opts) = bounded_fixture(17, 1);
        for memory in [false, true] {
            let mut limits = BoundedF4Limits::default();
            if memory {
                limits.bytes = 1;
            } else {
                limits.work = 1;
            }
            let report = f4_tower_generic_bounded(&input, &ring, &opts, &limits, &mut |_| Ok(()));
            assert_eq!(
                report.stop,
                if memory {
                    BoundedF4Stop::StorageAdmission
                } else {
                    BoundedF4Stop::WorkLimit
                }
            );
            assert!(!report.native_backend_invoked);
            assert!(report.native.basis.is_empty());
            assert_eq!(report.work_reserved, 0);
        }
    }

    #[test]
    fn bounded_observer_failure_is_sticky_at_begin_initial_and_terminal() {
        let (ring, input, opts) = bounded_fixture(17, 1);
        for rejected in ["begin", "initial_echelon", "step", "terminal"] {
            let mut calls = vec![];
            let report = f4_tower_generic_bounded(
                &input,
                &ring,
                &opts,
                &BoundedF4Limits::default(),
                &mut |e| {
                    calls.push(e.boundary);
                    if e.boundary == rejected {
                        Err("refused".into())
                    } else {
                        Ok(())
                    }
                },
            );
            assert_eq!(
                report.stop,
                BoundedF4Stop::ObserverFailure("refused".into())
            );
            assert_eq!(calls.last(), Some(&rejected));
            assert_eq!(report.acknowledged_events + 1, calls.len());
            if rejected == "begin" {
                assert!(!report.native_backend_invoked);
            }
        }
    }

    #[test]
    fn bounded_deadline_and_invalid_profiles_do_not_invoke_backend() {
        let (mut ring, input, mut opts) = bounded_fixture(17, 1);
        opts.deadline = Some(Instant::now());
        let r = f4_tower_generic_bounded(
            &input,
            &ring,
            &opts,
            &BoundedF4Limits::default(),
            &mut |_| Ok(()),
        );
        assert_eq!(r.stop, BoundedF4Stop::Deadline);
        assert!(!r.native_backend_invoked);
        opts.deadline = None;
        ring.n_free = 3;
        let mut calls = 0;
        let r = f4_tower_generic_bounded(
            &input,
            &ring,
            &opts,
            &BoundedF4Limits::default(),
            &mut |_| {
                calls += 1;
                Ok(())
            },
        );
        assert_eq!(r.stop, BoundedF4Stop::InvalidInput);
        assert_eq!(calls, 0);
        ring.n_free = 2;
        ring.field = Fp64::new(15);
        assert_eq!(
            f4_tower_generic_bounded(
                &input,
                &ring,
                &opts,
                &BoundedF4Limits::default(),
                &mut |_| Ok(())
            )
            .stop,
            BoundedF4Stop::InvalidInput
        );
    }

    #[test]
    fn bounded_reserved_work_exact_boundary_and_one_less() {
        let (ring, input, opts) = bounded_fixture(17, 1);
        let first = f4_tower_generic_bounded(
            &input,
            &ring,
            &opts,
            &BoundedF4Limits::default(),
            &mut |_| Ok(()),
        );
        assert_eq!(first.stop, BoundedF4Stop::Complete);
        let mut limits = BoundedF4Limits {
            work: first.work_reserved,
            ..BoundedF4Limits::default()
        };
        let exact = f4_tower_generic_bounded(&input, &ring, &opts, &limits, &mut |_| Ok(()));
        assert_eq!(exact.stop, BoundedF4Stop::Complete);
        limits.work -= 1;
        let short = f4_tower_generic_bounded(&input, &ring, &opts, &limits, &mut |_| Ok(()));
        assert_eq!(short.stop, BoundedF4Stop::WorkLimit);
        assert!(short.work_reserved <= limits.work);
        assert!(!short.native.stats.timed_out);
    }

    #[test]
    fn bounded_rejects_forged_packed_degree_before_any_observer() {
        let (ring, mut input, opts) = bounded_fixture(17, 1);
        // Preserve exponent 255 but replace the high packed degree with zero.
        let legitimate = mono(0, [255, 0, 0, 0, 0]);
        let forged = legitimate & ((1u128 << 96) - 1);
        assert_ne!(forged, mono(mask_of(forged), free_of(forged)));
        input[0] = GPoly {
            monos: vec![forged],
            coefs: vec![ring.field.one()],
        };
        let mut calls = 0;
        let report = f4_tower_generic_bounded(
            &input,
            &ring,
            &opts,
            &BoundedF4Limits::default(),
            &mut |_| {
                calls += 1;
                Ok(())
            },
        );
        assert_eq!(report.stop, BoundedF4Stop::InvalidInput);
        assert!(!report.native_backend_invoked);
        assert!(!report.native_statistics_complete);
        assert_eq!(calls, 0);
    }

    #[test]
    fn bounded_dimensions_and_event_cap_are_not_complete() {
        let (ring, input, opts) = bounded_fixture(17, 1);
        let limits = BoundedF4Limits {
            columns: 1,
            ..BoundedF4Limits::default()
        };
        assert_eq!(
            f4_tower_generic_bounded(&input, &ring, &opts, &limits, &mut |_| Ok(())).stop,
            BoundedF4Stop::StorageAdmission
        );
        let limits = BoundedF4Limits {
            events: 1,
            ..BoundedF4Limits::default()
        };
        let report = f4_tower_generic_bounded(&input, &ring, &opts, &limits, &mut |_| Ok(()));
        assert_eq!(report.stop, BoundedF4Stop::StorageAdmission);
        assert_eq!(report.acknowledged_events, 1);
    }

    /// The report with every wall-clock field zeroed and the basis left
    /// out, as text: two runs of one computation must agree on it.
    fn fingerprint(rep: &TowerF4Report) -> String {
        let mut r = rep.clone();
        r.ms = 0.0;
        r.basis.clear();
        for t in r.trace.iter_mut().chain(r.stopped_step.iter_mut()) {
            t.ms = 0.0;
            t.ms_rows = 0.0;
            t.ms_reduce = 0.0;
            t.ms_echelon = 0.0;
            t.ms_update = 0.0;
        }
        format!("{r:?}")
    }

    /// The basis with canonical integer coefficients.
    fn canonical<F: PrimeField>(f: &F, basis: &[GPoly<F::Elem>]) -> Vec<(Vec<Mono>, Vec<BigUint>)> {
        basis
            .iter()
            .map(|g| {
                (
                    g.monos.clone(),
                    g.coefs.iter().map(|&c| f.to_biguint(c)).collect(),
                )
            })
            .collect()
    }

    fn is_prime_u64(n: u64) -> bool {
        if n < 2 {
            return false;
        }
        for q in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
            if n.is_multiple_of(q) {
                return n == q;
            }
        }
        let mulm = |a: u64, b: u64| ((u128::from(a) * u128::from(b)) % u128::from(n)) as u64;
        let powm = |mut a: u64, mut e: u64| {
            let mut r = 1u64;
            while e > 0 {
                if e & 1 == 1 {
                    r = mulm(r, a);
                }
                a = mulm(a, a);
                e >>= 1;
            }
            r
        };
        let (mut d, mut s) = (n - 1, 0);
        while d % 2 == 0 {
            d /= 2;
            s += 1;
        }
        'w: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
            let mut x = powm(a, d);
            if x == 1 || x == n - 1 {
                continue;
            }
            for _ in 1..s {
                x = mulm(x, x);
                if x == n - 1 {
                    continue 'w;
                }
            }
            return false;
        }
        true
    }

    /// The smallest prime `c·2^k + 1` with `c` odd.
    fn proth_prime(k: u32) -> u64 {
        (1u64..)
            .step_by(2)
            .map(|c| (c << k) + 1)
            .find(|&p| is_prime_u64(p))
            .unwrap()
    }

    fn p224() -> BigUint {
        (BigUint::from(1u32) << 224u32) - (BigUint::from(1u32) << 96u32) + 1u32
    }

    /// A Kummer block of `t` levels from variable `base` over `f` (needs
    /// `2^t | p − 1`), and its `2^t` points.
    fn kummer_block<F: PrimeField>(
        f: &F,
        t: usize,
        base: usize,
        rng: &mut StdRng,
    ) -> (Vec<GSquareRule<F::Elem>>, Vec<Vec<F::Elem>>) {
        let pm1 = f.modulus() - 1u32;
        let e = &pm1 >> t;
        let zeta = loop {
            let h = f.from_u64(rng.gen_range(2..u64::MAX));
            let z = f.pow_biguint(h, &e);
            if !f.is_one(f.pow_u64(z, 1 << (t - 1))) {
                break z;
            }
        };
        let rules = (0..t)
            .map(|j| GSquareRule {
                next: (j + 1 < t).then_some((base + j + 1) as u8),
                a: f.zero(),
                b: if j + 1 < t { f.one() } else { f.zero() },
                c: f.zero(),
                d: if j + 1 < t { f.zero() } else { f.one() },
            })
            .collect();
        let points = (0..1u64 << t)
            .map(|k| {
                let mut y = vec![f.pow_u64(zeta, k)];
                for j in 1..t {
                    y.push(f.sqr(y[j - 1]));
                }
                y
            })
            .collect();
        (rules, points)
    }

    /// A random bidegree-(2, 2) polynomial in `y_{0,0}`, `y_{1,0}` (the
    /// shape of `S₃`), vanishing at `zero_at` when given.
    fn biquadratic<F: PrimeField>(
        ring: &GTowerRing<F>,
        t: usize,
        rng: &mut StdRng,
        zero_at: Option<&[F::Elem]>,
    ) -> GPoly<F::Elem> {
        let f = &ring.field;
        let n = ring.n_vars();
        let mut raw = Vec::new();
        for a in 0..3u32 {
            for b in 0..3u32 {
                let mut e = vec![0u32; n];
                e[0] = a;
                e[t] = b;
                raw.push((e, f.from_u64(rng.gen_range(1..u64::MAX))));
            }
        }
        let mut g = ring.from_raw(&raw);
        if let Some(pt) = zero_at {
            let v = ring.eval(&g, pt);
            raw.push((vec![0; n], f.neg(v)));
            g = ring.from_raw(&raw);
        }
        g
    }

    /// A random `u32`-engine ring: general rules or Kummer-like ones.
    fn random_ring(
        rng: &mut StdRng,
        p: u64,
        blocks: usize,
        t: usize,
        n_free: usize,
        general: bool,
    ) -> TowerRing {
        let mut rules = Vec::new();
        for b in 0..blocks {
            for j in 0..t {
                let top = j + 1 == t;
                rules.push(if general {
                    SquareRule {
                        next: (!top).then_some((b * t + j + 1) as u8),
                        a: if top { 0 } else { rng.gen_range(0..p) },
                        b: if top { 0 } else { rng.gen_range(0..p) },
                        c: rng.gen_range(0..p),
                        d: rng.gen_range(0..p),
                    }
                } else {
                    SquareRule {
                        next: (!top).then_some((b * t + j + 1) as u8),
                        a: 0,
                        b: u64::from(!top),
                        c: 0,
                        d: if top { rng.gen_range(1..p) } else { 0 },
                    }
                });
            }
        }
        TowerRing { p, rules, n_free }
    }

    /// Random sparse raw polynomials of degree at most 3.
    fn random_raw(rng: &mut StdRng, n: usize, p: u64, terms: usize) -> Vec<(Vec<u32>, u64)> {
        (0..terms)
            .map(|_| {
                let mut e = vec![0u32; n];
                let mut budget = 3u32;
                for x in e.iter_mut() {
                    if budget > 0 && rng.gen_range(0..10) < 3 {
                        *x = rng.gen_range(1..=budget.min(2));
                        budget -= *x;
                    }
                }
                (e, rng.gen_range(1..p))
            })
            .collect()
    }

    /// The generic engine over `f` against the `u32` engine on one system:
    /// the same report, field for field, and the same basis.
    fn same_as_u32<F: PrimeField>(f: F, ring: &TowerRing, input: &[RPoly], opts: &TowerF4Options) {
        let want = f4_tower(input, ring, opts);
        let gring = GTowerRing::from_tower_ring(f.clone(), ring);
        let ginput: Vec<GPoly<F::Elem>> = input.iter().map(|g| GPoly::from_rpoly(&f, g)).collect();
        let got = f4_tower_generic(&ginput, &gring, opts);
        assert_eq!(
            fingerprint(&got.stats),
            fingerprint(&want),
            "{} p = {}",
            f.name(),
            ring.p
        );
        let got_basis: Vec<RPoly> = got.basis.iter().map(|g| g.to_rpoly(&f).unwrap()).collect();
        assert_eq!(got_basis, want.basis, "{} p = {}", f.name(), ring.p);
    }

    /// Every backend that can hold the prime gives the `u32` engine's
    /// report and basis, on random rings and systems, below and above
    /// `2³¹`, with and without the full-rank exit.
    #[test]
    fn every_backend_reproduces_the_u32_engine() {
        let mut rng = StdRng::seed_from_u64(0x4634);
        for &p in &[97u64, 786_433, 2_013_265_921, 3_221_225_473, 4_294_967_291] {
            for trial in 0..8 {
                let general = trial % 2 == 1;
                let n_free = trial % 3 / 2;
                let t = 2 + trial % 3;
                let ring = random_ring(&mut rng, p, 2, t, n_free, general);
                let n = ring.n_vars();
                let input: Vec<RPoly> = (0..2 + trial % 2)
                    .map(|_| ring.from_raw(&random_raw(&mut rng, n, p, 6)))
                    .collect();
                let mut opts = TowerF4Options::new(n as u32 + 8);
                opts.full_rank_exit = trial % 4 != 3;
                same_as_u32(Fp32::new(p), &ring, &input, &opts);
                same_as_u32(Fp32::new_scalar(p), &ring, &input, &opts);
                same_as_u32(Fp64::new(p), &ring, &input, &opts);
                same_as_u32(FpWide::<1>::new(&BigUint::from(p)), &ring, &input, &opts);
                same_as_u32(FpWide::<4>::new(&BigUint::from(p)), &ring, &input, &opts);
                same_as_u32(Fp224::new(&BigUint::from(p)), &ring, &input, &opts);
                same_as_u32(Fp52::new(p), &ring, &input, &opts);
                same_as_u32(Fp52::new_scalar(p), &ring, &input, &opts);
                same_as_u32(
                    SmallCap {
                        inner: Fp32::new(p),
                        cap: 1,
                    },
                    &ring,
                    &input,
                    &opts,
                );
                same_as_u32(
                    SmallCap {
                        inner: Fp52::new(p),
                        cap: 3,
                    },
                    &ring,
                    &input,
                    &opts,
                );
            }
        }
    }

    /// A backend whose lazy capacity is `cap`: the engine must reduce and
    /// reload its rows that often and still give the same report.
    #[derive(Clone, Debug)]
    struct SmallCap<F> {
        inner: F,
        cap: u64,
    }

    impl<F: PrimeField> PrimeField for SmallCap<F> {
        type Elem = F::Elem;
        type Wide = F::Wide;
        fn name(&self) -> &'static str {
            "small-capacity"
        }
        fn modulus(&self) -> &BigUint {
            self.inner.modulus()
        }
        fn zero(&self) -> F::Elem {
            self.inner.zero()
        }
        fn one(&self) -> F::Elem {
            self.inner.one()
        }
        fn from_u64(&self, x: u64) -> F::Elem {
            self.inner.from_u64(x)
        }
        fn from_biguint(&self, x: &BigUint) -> F::Elem {
            self.inner.from_biguint(x)
        }
        fn to_biguint(&self, a: F::Elem) -> BigUint {
            self.inner.to_biguint(a)
        }
        fn add(&self, a: F::Elem, b: F::Elem) -> F::Elem {
            self.inner.add(a, b)
        }
        fn sub(&self, a: F::Elem, b: F::Elem) -> F::Elem {
            self.inner.sub(a, b)
        }
        fn neg(&self, a: F::Elem) -> F::Elem {
            self.inner.neg(a)
        }
        fn mul(&self, a: F::Elem, b: F::Elem) -> F::Elem {
            self.inner.mul(a, b)
        }
        fn inv(&self, a: F::Elem) -> Option<F::Elem> {
            self.inner.inv(a)
        }
        fn sqrt_pre(&self) -> &SqrtPre<F::Elem> {
            self.inner.sqrt_pre()
        }
        fn lazy_capacity(&self) -> u64 {
            self.cap
        }
        fn wide_zero(&self) -> F::Wide {
            self.inner.wide_zero()
        }
        fn wide_from(&self, a: F::Elem) -> F::Wide {
            self.inner.wide_from(a)
        }
        fn wide_mul_add(&self, w: &mut F::Wide, a: F::Elem, b: F::Elem) {
            self.inner.wide_mul_add(w, a, b)
        }
        fn wide_reduce(&self, w: &F::Wide) -> F::Elem {
            self.inner.wide_reduce(w)
        }
        fn row_axpy(&self, acc: &mut [F::Wide], c: F::Elem, row: &[F::Elem]) {
            self.inner.row_axpy(acc, c, row)
        }
        fn row_scatter_axpy(
            &self,
            acc: &mut [F::Wide],
            c: F::Elem,
            cols: &[u32],
            vals: &[F::Elem],
        ) {
            self.inner.row_scatter_axpy(acc, c, cols, vals)
        }
    }

    /// On Kummer systems large enough to use the blocked, chunked and
    /// parallel elimination paths, the same.
    #[test]
    fn a_larger_kummer_system_matches_the_u32_engine() {
        let mut rng = StdRng::seed_from_u64(77);
        for &p in &[2_013_265_921u64, 3_221_225_473] {
            let t = 6usize;
            let ring = random_ring(&mut rng, p, 2, t, 0, false);
            let n = ring.n_vars();
            let mut raw = Vec::new();
            for a in 0..3u32 {
                for b in 0..3u32 {
                    let mut e = vec![0u32; n];
                    e[0] = a;
                    e[t] = b;
                    raw.push((e, rng.gen_range(1..p)));
                }
            }
            let input = vec![ring.from_raw(&raw)];
            let opts = TowerF4Options::new(n as u32 + 8);
            same_as_u32(Fp32::new(p), &ring, &input, &opts);
            same_as_u32(Fp64::new(p), &ring, &input, &opts);
            same_as_u32(Fp224::new(&BigUint::from(p)), &ring, &input, &opts);
            same_as_u32(Fp52::new(p), &ring, &input, &opts);
        }
    }

    /// Refutes exactly the systems without a point on `V × V` and keeps
    /// every point of the rest, at primes no `u32` engine holds.
    fn refutes_exactly_at<F: PrimeField>(f: F, seed: u64) {
        let mut rng = StdRng::seed_from_u64(seed);
        for t in 1..=3usize {
            let (r0, pts) = kummer_block(&f, t, 0, &mut rng);
            let (r1, _) = kummer_block(&f, t, t, &mut rng);
            let ring = GTowerRing {
                field: f.clone(),
                rules: [r0, r1].concat(),
                n_free: 0,
            };
            for trial in 0..6 {
                let plant: Option<Vec<F::Elem>> = (trial % 2 == 0).then(|| {
                    let a = &pts[rng.gen_range(0..pts.len())];
                    let b = &pts[rng.gen_range(0..pts.len())];
                    [a.clone(), b.clone()].concat()
                });
                let g = biquadratic(&ring, t, &mut rng, plant.as_deref());
                let mut zeros = Vec::new();
                for a in &pts {
                    for b in &pts {
                        let x = [a.clone(), b.clone()].concat();
                        if f.is_zero(ring.eval(&g, &x)) {
                            zeros.push(x);
                        }
                    }
                }
                let rep =
                    f4_tower_generic(std::slice::from_ref(&g), &ring, &TowerF4Options::new(64));
                assert!(!rep.stats.timed_out && rep.stats.pairs_above_bound == 0);
                assert_eq!(
                    rep.stats.inconsistent,
                    zeros.is_empty(),
                    "{} t {t}",
                    f.name()
                );
                if !rep.stats.inconsistent {
                    for z in &zeros {
                        for b in &rep.basis {
                            assert!(f.is_zero(ring.eval(b, z)), "a solution was lost");
                        }
                    }
                    let lms: Vec<Mono> = rep.basis.iter().map(|b| b.lm().unwrap()).collect();
                    assert_eq!(
                        staircase_at_most(&lms, ring.n_tower(), 0, 1 << 12),
                        Some(zeros.len())
                    );
                }
            }
        }
    }

    /// One system over another backend (rules and input moved through
    /// canonical integers), fingerprinted with its basis.
    fn rerun<F: PrimeField, G: PrimeField>(
        ring: &GTowerRing<F>,
        g_field: &G,
        input: &[GPoly<F::Elem>],
    ) -> String {
        let f = &ring.field;
        let mv = |x: F::Elem| g_field.from_biguint(&f.to_biguint(x));
        let gring = GTowerRing {
            field: g_field.clone(),
            rules: ring
                .rules
                .iter()
                .map(|r| GSquareRule {
                    next: r.next,
                    a: mv(r.a),
                    b: mv(r.b),
                    c: mv(r.c),
                    d: mv(r.d),
                })
                .collect(),
            n_free: ring.n_free,
        };
        let ginput: Vec<GPoly<G::Elem>> = input
            .iter()
            .map(|g| GPoly {
                monos: g.monos.clone(),
                coefs: g.coefs.iter().map(|&c| mv(c)).collect(),
            })
            .collect();
        let rep = f4_tower_generic(&ginput, &gring, &TowerF4Options::new(64));
        format!(
            "{}|{:?}",
            fingerprint(&rep.stats),
            canonical(g_field, &rep.basis)
        )
    }

    #[test]
    fn refutes_exactly_at_a_40_bit_proth_prime() {
        let p = proth_prime(40);
        assert!(p > 1 << 40 && p < 1 << 63);
        refutes_exactly_at(Fp64::new(p), 40);
        refutes_exactly_at(Fp52::new(p), 40);
    }

    #[test]
    fn refutes_exactly_at_p224() {
        refutes_exactly_at(Fp224::new(&p224()), 224);
    }

    /// One system at a 56-bit prime and one at P-224, run under every
    /// backend that holds the prime: identical reports and bases.
    #[test]
    fn backends_agree_above_2_32() {
        let mut rng = StdRng::seed_from_u64(5656);
        let p = proth_prime(56);
        let f = Fp64::new(p);
        let t = 4;
        let (r0, _) = kummer_block(&f, t, 0, &mut rng);
        let (r1, _) = kummer_block(&f, t, t, &mut rng);
        let ring = GTowerRing {
            field: f.clone(),
            rules: [r0, r1].concat(),
            n_free: 0,
        };
        let g = biquadratic(&ring, t, &mut rng, None);
        let want = rerun(&ring, &f, std::slice::from_ref(&g));
        assert_eq!(
            rerun(
                &ring,
                &FpWide::<1>::new(&BigUint::from(p)),
                std::slice::from_ref(&g)
            ),
            want
        );
        assert_eq!(
            rerun(
                &ring,
                &FpWide::<4>::new(&BigUint::from(p)),
                std::slice::from_ref(&g)
            ),
            want
        );
        assert_eq!(
            rerun(
                &ring,
                &Fp224::new(&BigUint::from(p)),
                std::slice::from_ref(&g)
            ),
            want
        );
        for k in [40u32, 48] {
            let q = proth_prime(k);
            let f = Fp64::new(q);
            let (r0, _) = kummer_block(&f, t, 0, &mut rng);
            let (r1, _) = kummer_block(&f, t, t, &mut rng);
            let ring = GTowerRing {
                field: f.clone(),
                rules: [r0, r1].concat(),
                n_free: 0,
            };
            let g = biquadratic(&ring, t, &mut rng, None);
            let want = rerun(&ring, &f, std::slice::from_ref(&g));
            assert_eq!(rerun(&ring, &Fp52::new(q), std::slice::from_ref(&g)), want);
            assert_eq!(
                rerun(
                    &ring,
                    &SmallCap {
                        inner: Fp52::new(q),
                        cap: 2
                    },
                    std::slice::from_ref(&g)
                ),
                want
            );
            assert_eq!(
                rerun(
                    &ring,
                    &Fp224::new(&BigUint::from(q)),
                    std::slice::from_ref(&g)
                ),
                want
            );
        }

        let big = p224();
        let f = Fp224::new(&big);
        let (r0, _) = kummer_block(&f, t, 0, &mut rng);
        let (r1, _) = kummer_block(&f, t, t, &mut rng);
        let ring = GTowerRing {
            field: f.clone(),
            rules: [r0, r1].concat(),
            n_free: 0,
        };
        let g = biquadratic(&ring, t, &mut rng, None);
        let want = rerun(&ring, &f, std::slice::from_ref(&g));
        assert_eq!(
            rerun(&ring, &FpWide::<4>::new(&big), std::slice::from_ref(&g)),
            want
        );
    }

    /// `from_raw`, `mul_mono` and `eval` agree with the `u32` ring's.
    #[test]
    fn ring_operations_match_the_u32_ring() {
        let mut rng = StdRng::seed_from_u64(9);
        let p = 1_000_003u64;
        let f = Fp64::new(p);
        for trial in 0..40 {
            let ring = random_ring(&mut rng, p, 2, 3, 1, trial % 2 == 0);
            let gring = GTowerRing::from_tower_ring(f.clone(), &ring);
            let n = ring.n_vars();
            let raw = random_raw(&mut rng, n, p, 6);
            let want = ring.from_raw(&raw);
            let graw: Vec<(Vec<u32>, u64)> = raw.clone();
            let got = gring.from_raw(
                &graw
                    .iter()
                    .map(|(e, c)| (e.clone(), f.from_u64(*c)))
                    .collect::<Vec<_>>(),
            );
            assert_eq!(got.to_rpoly(&f).unwrap(), want);
            let u = mono(rng.gen_range(0..64), [rng.gen_range(0..2), 0, 0, 0, 0]);
            assert_eq!(
                gring.mul_mono(&got, u).to_rpoly(&f).unwrap(),
                ring.mul_mono(&want, u)
            );
            let x: Vec<u64> = (0..n).map(|_| rng.gen_range(0..p)).collect();
            let gx: Vec<u64> = x.iter().map(|&v| f.from_u64(v)).collect();
            assert_eq!(
                f.to_u64(gring.eval(&got, &gx)).unwrap(),
                ring.eval(&want, &x)
            );
        }
    }
}
