//! # Semaev polynomial systems for Koblitz-curve index calculus, solved by Gröbner basis.
//!
//! The decomposition oracle behind
//! [`crate::cryptanalysis::koblitz_index_calculus`].  Its question is
//!
//! > given `R ∈ E(F_{2^n})`, is `R = P_1 + … + P_m` with every `P_i` in
//! > the Frobenius-invariant factor base `F`?
//!
//! Galbraith–Granger–Merz–Petit answer it the way every index calculus
//! on elliptic curves since Gaudry and Diem does: write the condition
//! as a **Semaev summation polynomial**, restrict the unknowns to the
//! factor base (here, to an `F_2`-subspace `V ⊆ F_{2^n}`), take the Weil
//! restriction of the single `F_{2^n}`-equation down to `n` equations
//! over `F_2`, and hand the resulting Boolean system to a Gröbner-basis
//! engine.  This module is that pipeline; the caller keeps its
//! exhaustive-search oracle as a cross-check.
//!
//! ## The system
//!
//! For `m = 2` and `E : y² + xy = x³ + a x² + b`, the third summation
//! polynomial is (see [`crate::cryptanalysis::binary_semaev`])
//!
//! ```text
//!     S₃(x₁, x₂, x₃) = (x₁+x₂)² x₃² + x₁x₂ x₃ + (x₁x₂)² + b,
//! ```
//!
//! which vanishes exactly when some choice of `y`-coordinates makes
//! `±P₁ ± P₂ ± P₃ = O`.  Setting `x₃ := x(R)` and requiring
//! `x₁, x₂ ∈ V` gives one equation in two `V`-valued unknowns.  For
//! `m ≥ 3` the polynomial is **chained** rather than resolved — `S_{k}`
//! has degree `2^{k−2}` per variable and is impractical past `k = 3` —
//! so `m` summands become `m − 1` links of `S₃` joined by `m − 2`
//! intermediate unknowns ranging over the whole field:
//!
//! ```text
//!     S₃(x₁, x₂, e₁) = S₃(e₁, x₃, e₂) = … = S₃(e_{m−2}, x_m, x(R)) = 0.
//! ```
//!
//! ## Why the system stays low-degree
//!
//! Writing `x_i = Σ_t u_{i,t} · b_t` over an `F_2`-basis `b_t` of `V`
//! makes each `x_i` **linear** in the Boolean unknowns.  Squaring is
//! `F_2`-linear in characteristic 2 — and in the Boolean quotient
//! `v² = v` a polynomial satisfies `p² = p`, so a symbolic square costs
//! a permutation of coordinates and nothing else — while `x₁x₂` is
//! bilinear.
//!
//! For `m = 2` the third argument of `S₃` is the *known* `x(R)`, so
//! every term has degree ≤ 2: the Weil restriction is a **quadratic**
//! system of `n` equations in `2ℓ` unknowns — the shape Faugère et al.
//! analyse.  For `m ≥ 3` the chain's intermediate points are unknowns
//! too, and the term `x₁x₂·e` makes the system **cubic** in
//! `m·ℓ + (m−2)·n` unknowns.  Degree 3 is why the `m ≥ 3` instances
//! cost so much more here, in both engines.
//!
//! Restricting the unknowns to `V` is what keeps the degree this low at
//! all, and it is the property the linearised-polynomial factor base
//! has and a weight-bounded one does not.
//!
//! ## What the Gröbner step buys
//!
//! The exhaustive oracle costs `|F|^{m−1}` group operations per target
//! whether or not a decomposition exists.  Here, an **unsolvable**
//! target is usually rejected by the Gröbner computation alone: the
//! basis reduces to `{1}`, no search happens.  Solvable targets are
//! read off the basis by splitting (below).  The cost is governed by
//! the degree of regularity of the system rather than by `|F|`, which
//! is what makes the real algorithm sub-exponential.
//!
//! ## Solving the Boolean system
//!
//! [`groebner_basis_f2`] returns a DegRevLex basis, not a triangular
//! one, and this module deliberately does **not** call the brute-force
//! `solve_system_f2` extractor that would defeat the point.  Instead
//! [`solve_boolean_system`] runs the standard *Gröbner-with-splitting*
//! (`DPLL(GB)`) loop: compute a basis; if it contains the constant `1`
//! the branch is infeasible; propagate every basis element that has
//! collapsed to `v_i` or `v_i + 1`; otherwise split on the lowest free
//! variable and recurse.  Every branch is bounded by a node budget, and
//! solutions are verified against the original system before they are
//! returned.
//!
//! ## The engines
//!
//! [`SolverEngine`] selects what reduces the system at a node:
//!
//! - `MatrixF4`: the degree-bounded Macaulay matrix of every product
//!   `t·f_i`, row-reduced from scratch at every node ([`matrix_f4_f2`]).
//! - `MatrixF5`: the same matrix with the rows the F5 criterion predicts
//!   to reduce to zero left out ([`crate::cryptanalysis::matrix_f5_f2`]);
//!   same row space.  On the quadratic systems here the trivial syzygies
//!   first appear at degree 4, so at degree 3 it prunes only what linear
//!   equations allow.
//! - `InheritedF4` (the default): the root reduces as `MatrixF4` does and
//!   every descendant specialises its parent's reduced basis by the
//!   assigned variable ([`crate::cryptanalysis::inherited_f4`]); same row
//!   space at every node, no matrix built below the root.
//! - `Buchberger`: the textbook reference
//!   ([`crate::cryptanalysis::pq_groebner_f2`]), kept so the matrix engines
//!   can be tested against it.
//!
//! ## Honest scope
//!
//! - The toy parameters (`m·ℓ + (m−2)·n ≤ 64` unknowns, and in practice
//!   far fewer) are set by the `u64` monomial representation; nothing here
//!   bears on the oracle's cost at `n = 131`, which is bounded by the
//!   counting argument in
//!   `research/notes/ecc2k130/RESEARCH_ECC2K130_DECOMPOSITION.md`.
//! - `S₃` is a *necessary* condition on `x`-coordinates only.  A root
//!   fixes the summands up to sign, so each candidate is lifted to
//!   actual points and the group identity `P_1 + … + P_m = R` is
//!   re-checked before a relation is emitted.  No false relation can
//!   escape.
//!
//! ## References
//!
//! - S. D. Galbraith, R. Granger, S.-P. Merz, C. Petit, *On index
//!   calculus algorithms for subfield curves*, SAC 2020.
//! - I. Semaev, *Summation polynomials and the discrete logarithm
//!   problem on elliptic curves*, ePrint 2004/031.
//! - C. Diem, *On the discrete logarithm problem in elliptic curves*,
//!   Compositio Math. 147 (2011).
//! - J.-C. Faugère, L. Perret, C. Petit, G. Renault, *Improving the
//!   complexity of index calculus algorithms in elliptic curves over
//!   binary fields*, EUROCRYPT 2012 — the Weil-restriction-to-Boolean
//!   -system analysis this module implements.
//! - G. Bard, *Algebraic Cryptanalysis*, Springer 2009, ch. 13 — the
//!   Boolean-ring representation.

#[path = "koblitz_s4_bounded.rs"]
pub mod bounded_s4;

use crate::binary_ecc::{F2mElement, IrreduciblePoly};
use crate::cryptanalysis::bitop_tally;
use crate::cryptanalysis::f4_gf2;
use crate::cryptanalysis::inherited_f4::{ChildSystem, InheritCost, ReducedBasis};
use crate::cryptanalysis::matrix_f5_f2::F5Criterion;
use crate::cryptanalysis::pq_groebner_f2::{
    bit, cmp_mono, groebner_basis_f2, low_bits, mono_key, sort_masks_descending, sum_by_monomial,
    F2BoolMono, F2BoolPoly, Mask, MASK_BITS,
};

/// Hard cap: Boolean monomials are bitmasks of [`Mask`] width in
/// [`crate::cryptanalysis::pq_groebner_f2`], so 64 unknowns, or 128 with the
/// `wide-vars` feature.
pub const MAX_VARS: usize = MASK_BITS;

#[path = "algebra_trace.rs"]
pub mod algebra_trace;
pub use algebra_trace::matrix_f4_f2_traced;

// ── Symbolic F_{2^n} arithmetic ────────────────────────────────────

/// Multiplication table of the polynomial basis `1, z, …, z^{n−1}`:
/// `reduced[i][j]` is the bit pattern of `z^i · z^j mod f(z)`.
///
/// This is all a symbolic multiplication needs: the coordinates of a
/// product are `F_2`-bilinear in the coordinates of the operands, with
/// these structure constants.
#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct FieldStructure {
    /// Extension degree.
    pub n: u32,
    /// `reduced[i][j] = z^{i+j} mod f`, as a bitmask.
    pub reduced: Vec<Vec<u64>>,
    /// `squares[k] = z^{2k} mod f`, as a bitmask — the coordinate
    /// permutation-with-reduction that implements symbolic squaring.
    pub squares: Vec<u64>,
}

impl FieldStructure {
    /// Tabulate the structure constants of `F_2[z]/(f)`.
    pub fn new(n: u32, irr: &IrreduciblePoly) -> Self {
        let bits = |e: &F2mElement| e.raw_bits().first().copied().unwrap_or(0);
        let mono = |k: u32| F2mElement::from_bit_positions(&[k], n);
        let mut reduced = vec![vec![0u64; n as usize]; n as usize];
        for i in 0..n as usize {
            for j in 0..n as usize {
                reduced[i][j] = bits(&mono(i as u32).mul(&mono(j as u32), irr));
            }
        }
        let squares = (0..n).map(|k| reduced[k as usize][k as usize]).collect();
        Self {
            n,
            reduced,
            squares,
        }
    }

    /// Whether the one-word structure constants hold the whole field.
    /// Past `n = 64` the table keeps only the low word of each product,
    /// so a system built from it is a different system: it must not be
    /// built at all, or its UNSAT would be reported as a refutation.
    pub fn is_exact(&self) -> bool {
        self.n <= 64
    }
}

/// An element of `F_{2^n}` whose coordinates are Boolean polynomials —
/// i.e. a symbolic field element in the Weil restriction.
#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct SymElement {
    /// `coords[k]` multiplies `z^k`.  Length `n`.
    pub coords: Vec<F2BoolPoly>,
}

/// Support pairs up to which a product works over the supports (see
/// [`FieldSum`]): it holds a product monomial and a coefficient for every
/// pair (16 bytes, so 1 MiB at the bound) and a block of tabulated rows of
/// at most this many words (512 KiB), and past this the pairwise sums of
/// [`SymElement::mul`], which hold no more than the products themselves,
/// are the safer bet on memory.  The systems built here stay far below it
/// (products of `ℓ`-variable linear forms, or of their squares).
const DENSE_MUL_PAIRS: usize = 1 << 16;

/// Whether `st` covers everything [`FieldSum`] reads: at most 64
/// coordinates (they are the bits of a word), `reduced` at least `n × n`
/// and `squares` at least `n`.  Tables short of that (the fields are
/// public) are left to the coordinate operations, which read the entries
/// of nonzero coordinates only.
fn field_sums_fit(st: &FieldStructure) -> bool {
    let n = st.n as usize;
    n <= 64
        && st.squares.len() >= n
        && st.reduced.len() >= n
        && st.reduced[..n].iter().all(|r| r.len() >= n)
}

/// A symbolic element over its support, `Σ_s s · A_s`: every monomial
/// `s` of any coordinate, in canonical order, with the field element
/// `A_s = Σ_{k : s ∈ x_k} z^k` as a bitmask (never zero).
///
/// The field arithmetic acts on the coefficients: a sum adds the `A_s` of
/// each monomial, a square maps each `A_s` to `A_s²` (as `s² = s`), and a
/// product is `Σ_{s,t} (s·t) · A_s B_t`.  The coordinates repeat each
/// monomial in about half of them, and [`F2BoolPoly::add`] re-merged a
/// running sum per addend, `~n³/2` merges each allocating a new list for
/// one [`SymElement::mul`]; here each monomial's coefficients are added
/// once.  XOR is addition over `F_2` at any multiplicity, so the
/// coordinates read back are the same polynomials, term for term.  Every
/// operation assumes [`field_sums_fit`].
struct FieldSum(Vec<(Mask, u64)>);

impl FieldSum {
    /// `x`, at most 64 coordinates, over its support; `None` unless every
    /// coordinate is canonical.
    ///
    /// Each coordinate is placed by one walk along the support: a
    /// canonical list is strictly decreasing, a subsequence of the support
    /// in column order.  A walk that runs off the end met some other list
    /// (the field is public); callers then take the coordinate
    /// operations, whose sums are set sums only of canonical lists.  The
    /// walks compare masks, so the support is sorted without the lookup
    /// keys a [`MonoColumns`](crate::cryptanalysis::pq_groebner_f2::MonoColumns)
    /// would derive for it.
    fn of(x: &[F2BoolPoly]) -> Option<Self> {
        let mut support = Vec::with_capacity(x.iter().map(|p| p.terms.len()).sum());
        support.extend(x.iter().flat_map(|p| p.terms.iter().map(|t| t.mask)));
        // `bitop/v1`: the sort and dedup of the support, then every
        // compare of the placing walks and one OR a term placed
        let mut ops = tally_sort_dedup(support.len());
        sort_masks_descending(&mut support);
        support.dedup();
        let mut field = vec![0u64; support.len()];
        for (k, p) in x.iter().enumerate() {
            let mut c = 0;
            for t in &p.terms {
                let step = support.get(c..)?.iter().position(|&u| u == t.mask)?;
                ops += step as u64 + 2;
                c += step;
                field[c] |= 1 << k;
                c += 1;
            }
        }
        bitop_tally::word_ops(ops);
        Some(Self(support.into_iter().zip(field).collect()))
    }

    /// The known field element `b`, as [`SymElement::constant`] lifts it.
    fn constant(b: &F2mElement, st: &FieldStructure) -> Self {
        // `bitop/v1`: the mask and the zero test, one word
        bitop_tally::word_ops(1);
        let bits = b.raw_bits().first().copied().unwrap_or(0) & coordinate_bits(st);
        Self(if bits == 0 {
            Vec::new()
        } else {
            vec![(F2BoolMono::one().mask, bits)]
        })
    }

    /// Coordinate-wise sum: one merge of the supports, each cursor keying
    /// its current monomial once, as [`F2BoolPoly::add`] does.
    fn add(&self, other: &Self) -> Self {
        use std::cmp::Ordering;
        let key = |s: Mask| mono_key(F2BoolMono::from_mask(s));
        let (a, b) = (&self.0, &other.0);
        // `bitop/v1`: one compare a merge step; a monomial in both adds its
        // two coefficients, an `F_{2^n}` addition (at most the shorter
        // support's length, charged as such)
        bitop_tally::word_ops((a.len() + b.len()) as u64);
        bitop_tally::field_ops(a.len().min(b.len()) as u64, 0, 0, 0);
        let mut out = Vec::with_capacity(a.len() + b.len());
        let (mut i, mut j) = (0, 0);
        if !a.is_empty() && !b.is_empty() {
            let (mut ka, mut kb) = (key(a[0].0), key(b[0].0));
            loop {
                match ka.cmp(&kb) {
                    Ordering::Greater => {
                        out.push(a[i]);
                        i += 1;
                        if i == a.len() {
                            break;
                        }
                        ka = key(a[i].0);
                    }
                    Ordering::Less => {
                        out.push(b[j]);
                        j += 1;
                        if j == b.len() {
                            break;
                        }
                        kb = key(b[j].0);
                    }
                    Ordering::Equal => {
                        let f = a[i].1 ^ b[j].1;
                        if f != 0 {
                            out.push((a[i].0, f));
                        }
                        i += 1;
                        j += 1;
                        if i == a.len() || j == b.len() {
                            break;
                        }
                        ka = key(a[i].0);
                        kb = key(b[j].0);
                    }
                }
            }
        }
        out.extend_from_slice(&a[i..]);
        out.extend_from_slice(&b[j..]);
        Self(out)
    }

    /// Field squaring: `A_s² = Σ_{k ∈ A_s} z^{2k} mod f`.
    fn square(&self, st: &FieldStructure) -> Self {
        let reach = coordinate_bits(st);
        // `bitop/v1`: one `F_{2^n}` squaring a monomial's coefficient
        bitop_tally::field_ops(0, 0, self.0.len() as u64, 0);
        Self(
            self.0
                .iter()
                .filter_map(|&(s, f)| {
                    let mut sq = 0;
                    let mut bits = f;
                    while bits != 0 {
                        sq ^= st.squares[bits.trailing_zeros() as usize];
                        bits &= bits - 1;
                    }
                    let sq = sq & reach;
                    (sq != 0).then_some((s, sq))
                })
                .collect(),
        )
    }

    /// Field multiplication, or `None` past `max_pairs` support pairs.
    ///
    /// `A_s B_t` is `M(A_s, B_t) = Σ_{i ∈ A_s, j ∈ B_t} reduced[i][j]`,
    /// the product the structure constants define (bilinear whatever the
    /// table holds): `row_t[i] = Σ_{j ∈ B_t} reduced[i][j]` is tabulated
    /// once per `t`, and each pair then costs one XOR per bit of `A_s`.
    /// The pairs' products `s·t` are collected with their coefficients
    /// added by [`sum_by_monomial`].
    ///
    /// The rows are `n` words each, so they are tabulated for a block of
    /// `other`'s support at a time, at most `max_pairs` words: one support
    /// monomial against a wide operand would otherwise hold `n` words per
    /// pair, not two.  [`sum_by_monomial`] sorts the products, so the
    /// order the blocks leave them in does not reach the result.
    fn mul(&self, other: &Self, st: &FieldStructure, max_pairs: usize) -> Option<Self> {
        let n = st.n as usize;
        let (a, b) = (&self.0, &other.0);
        if a.len().checked_mul(b.len())? > max_pairs {
            return None;
        }
        let width = n.max(1);
        let reach = coordinate_bits(st);
        // `bitop/v1`: one `F_{2^n}` product a support pair, plus one for the
        // multiplication table tabulated per monomial of `other`; then one
        // OR a pair and the collection's sort
        bitop_tally::field_ops(0, (a.len() * b.len() + b.len()) as u64, 0, 0);
        bitop_tally::word_ops((a.len() * b.len()) as u64 + tally_sort_dedup(a.len() * b.len()));
        let mut products = Vec::with_capacity(a.len() * b.len());
        for b in b.chunks((max_pairs / width).max(1)) {
            let mut rows = vec![0u64; b.len() * width];
            for (row, &(_, f)) in rows.chunks_exact_mut(width).zip(b) {
                for (r, reduced) in row.iter_mut().zip(&st.reduced) {
                    let mut bits = f;
                    while bits != 0 {
                        *r ^= reduced[bits.trailing_zeros() as usize];
                        bits &= bits - 1;
                    }
                }
            }
            for &(s, f) in a {
                for (&(t, _), row) in b.iter().zip(rows.chunks_exact(width)) {
                    let mut m = 0;
                    let mut bits = f;
                    while bits != 0 {
                        m ^= row[bits.trailing_zeros() as usize];
                        bits &= bits - 1;
                    }
                    products.push((s | t, m & reach));
                }
            }
        }
        sum_by_monomial(&mut products);
        Some(Self(products))
    }

    /// The `n` coordinates: coordinate `k` holds the monomials whose
    /// coefficient has bit `k`, in support order, which is canonical.
    fn coordinates(&self, n: usize, n_vars: usize) -> Vec<F2BoolPoly> {
        // `bitop/v1`: two passes over every coefficient bit
        bitop_tally::word_ops(
            2 * self
                .0
                .iter()
                .map(|&(_, f)| 1 + u64::from(f.count_ones()))
                .sum::<u64>(),
        );
        let mut counts = vec![0usize; n];
        for &(_, f) in &self.0 {
            let mut bits = f;
            while bits != 0 {
                counts[bits.trailing_zeros() as usize] += 1;
                bits &= bits - 1;
            }
        }
        let mut coords: Vec<Vec<F2BoolMono>> = counts.into_iter().map(Vec::with_capacity).collect();
        for &(s, f) in &self.0 {
            let mut bits = f;
            while bits != 0 {
                coords[bits.trailing_zeros() as usize].push(F2BoolMono::from_mask(s));
                bits &= bits - 1;
            }
        }
        coords
            .into_iter()
            .map(|terms| F2BoolPoly { terms, n_vars })
            .collect()
    }
}

/// `bitop/v1` word operations of sorting `k` keys and the dedup scan.
fn tally_sort_dedup(k: usize) -> u64 {
    bitop_tally::sort_cost(k) + k as u64
}

/// The bits of the `n` coordinates of `st`'s field.
fn coordinate_bits(st: &FieldStructure) -> u64 {
    if st.n >= 64 {
        u64::MAX
    } else {
        (1u64 << st.n) - 1
    }
}

/// Product of two Boolean polynomials (the engine ships `mul_mono`
/// only; `p·q` is the sum of `p·m` over the monomials `m` of `q`).
pub fn poly_mul(p: &F2BoolPoly, q: &F2BoolPoly) -> F2BoolPoly {
    if p.is_zero() || q.is_zero() {
        return F2BoolPoly::zero(p.n_vars);
    }
    let (p, q) = if p.terms.len() <= q.terms.len() {
        (p, q)
    } else {
        (q, p)
    };
    let mut acc = F2BoolPoly::zero(p.n_vars);
    let mut ops = 0u64;
    for m in &q.terms {
        let product = p.mul_mono(*m);
        // `bitop/v1`: the product by the monomial and the merge into the sum
        ops += bitop_tally::poly::mul_mono(p.terms.len())
            + bitop_tally::poly::add(acc.terms.len(), product.terms.len());
        acc = acc.add(&product);
    }
    bitop_tally::word_ops(ops);
    acc
}

impl SymElement {
    /// The zero element.
    pub fn zero(n: u32, n_vars: usize) -> Self {
        // `bitop/v1`: one empty coordinate written per bit of the field
        bitop_tally::word_ops(u64::from(n));
        Self {
            coords: (0..n).map(|_| F2BoolPoly::zero(n_vars)).collect(),
        }
    }

    /// A known field element, lifted to a constant symbolic one.
    pub fn constant(v: &F2mElement, n: u32, n_vars: usize) -> Self {
        // `bitop/v1`: one bit test and coordinate written per bit
        bitop_tally::word_ops(u64::from(n));
        let bits = v.raw_bits().first().copied().unwrap_or(0);
        let coords = (0..n)
            .map(|k| {
                if (bits >> k) & 1 == 1 {
                    F2BoolPoly::one(n_vars)
                } else {
                    F2BoolPoly::zero(n_vars)
                }
            })
            .collect();
        Self { coords }
    }

    /// An unknown ranging over the `F_2`-span of `basis`, using the
    /// Boolean variables `offset … offset + basis.len() − 1`:
    /// `x = Σ_t v_{offset+t} · basis[t]`.
    ///
    /// This is where the factor base enters the algebra — restricting
    /// the unknowns to the Frobenius-invariant subspace `V` is exactly
    /// what makes the system solvable at all.
    pub fn from_subspace_vars(basis: &[F2mElement], offset: usize, n: u32, n_vars: usize) -> Self {
        let mut coords = vec![Vec::new(); n as usize];
        for (t, b) in basis.iter().enumerate() {
            let bits = b.raw_bits().first().copied().unwrap_or(0);
            for k in 0..n as usize {
                if (bits >> k) & 1 == 1 {
                    coords[k].push(F2BoolMono::var((offset + t) as u32));
                }
            }
        }
        // `bitop/v1`: one bit test per basis element and coordinate, then
        // each coordinate's `from_monos`
        bitop_tally::word_ops(
            (basis.len() * n as usize) as u64
                + coords
                    .iter()
                    .map(|ms| bitop_tally::poly::from_monos(ms.len()))
                    .sum::<u64>(),
        );
        Self {
            coords: coords
                .into_iter()
                .map(|ms| F2BoolPoly::from_monos(ms, n_vars))
                .collect(),
        }
    }

    /// A wholly unknown field element on variables `offset … offset+n−1`
    /// — used for the intermediate points of a chained `S₃`.
    pub fn from_free_vars(offset: usize, n: u32, n_vars: usize) -> Self {
        Self {
            coords: (0..n as usize)
                .map(|k| F2BoolPoly::from_monos(vec![F2BoolMono::var((offset + k) as u32)], n_vars))
                .collect(),
        }
    }

    /// Coordinate-wise sum (char 2: also the difference).
    pub fn add(&self, other: &Self) -> Self {
        // `bitop/v1`: one merge step a term of each coordinate pair
        bitop_tally::word_ops(
            self.coords
                .iter()
                .zip(&other.coords)
                .map(|(a, b)| bitop_tally::poly::add(a.terms.len(), b.terms.len()))
                .sum(),
        );
        Self {
            coords: self
                .coords
                .iter()
                .zip(&other.coords)
                .map(|(a, b)| a.add(b))
                .collect(),
        }
    }

    /// Field multiplication via the structure constants.
    ///
    /// Coordinate `k` of the product is the sum of `a_i · b_j` over the
    /// `(i, j)` whose `reduced[i][j]` (`z^{i+j} mod f`) holds `z^k` —
    /// about `n²/2` Boolean products per coordinate, summed by
    /// [`F2BoolPoly::add`] in [`SymElement::mul_pairwise`].  The product
    /// is computed over the operands' supports instead (see
    /// [`FieldSum`]), to the same polynomials, term for term.  Operands
    /// whose supports multiply out to more than [`DENSE_MUL_PAIRS`]
    /// monomial pairs, or that are not canonical, take the pairwise sums.
    pub fn mul(&self, other: &Self, st: &FieldStructure) -> Self {
        self.mul_dense(other, st, DENSE_MUL_PAIRS)
            .unwrap_or_else(|| self.mul_pairwise(other, st))
    }

    /// [`SymElement::mul`] over the supports, or `None` where it defers
    /// to [`SymElement::mul_pairwise`].
    ///
    /// An operand with fewer than `n` coordinates (the field is public)
    /// defers too: the pairwise sums read `other`'s coordinates only for
    /// nonzero ones of `self`, so a zero times a short operand is zero
    /// there, and anything else short fails there as it always has.
    fn mul_dense(&self, other: &Self, st: &FieldStructure, max_pairs: usize) -> Option<Self> {
        let n = st.n as usize;
        if !field_sums_fit(st) {
            return None;
        }
        let (a, b) = (self.coords.get(..n)?, other.coords.get(..n)?);
        let n_vars = self.coords[0].n_vars;
        let product = FieldSum::of(a)?.mul(&FieldSum::of(b)?, st, max_pairs)?;
        Some(Self {
            coords: product.coordinates(n, n_vars),
        })
    }

    /// [`SymElement::mul`] by pairwise sums of the cross products.
    fn mul_pairwise(&self, other: &Self, st: &FieldStructure) -> Self {
        let n = st.n as usize;
        let n_vars = self.coords[0].n_vars;
        // Cross products a_i · b_j, computed once.
        let mut prod = vec![vec![F2BoolPoly::zero(n_vars); n]; n];
        for i in 0..n {
            if self.coords[i].is_zero() {
                continue;
            }
            for j in 0..n {
                if other.coords[j].is_zero() {
                    continue;
                }
                prod[i][j] = poly_mul(&self.coords[i], &other.coords[j]);
            }
        }
        let mut coords = vec![F2BoolPoly::zero(n_vars); n];
        for i in 0..n {
            for j in 0..n {
                if prod[i][j].is_zero() {
                    continue;
                }
                let red = st.reduced[i][j];
                for (k, coord) in coords.iter_mut().enumerate() {
                    if (red >> k) & 1 == 1 {
                        bitop_tally::word_ops(bitop_tally::poly::add(
                            coord.terms.len(),
                            prod[i][j].terms.len(),
                        ));
                        *coord = coord.add(&prod[i][j]);
                    }
                }
            }
        }
        Self { coords }
    }

    /// Multiply by a known field element as one linear coordinate map.
    ///
    /// The generic symbolic product above is deliberately symmetric, but
    /// applying it to a constant still allocates an `n x n` polynomial table
    /// and repeatedly multiplies by the Boolean constant one.  Fixed-summand
    /// Semaev systems use many such products, so apply the already-tabulated
    /// field multiplication matrix directly instead.
    pub fn mul_constant(&self, constant: &F2mElement, st: &FieldStructure) -> Self {
        self.mul_constant_mask(constant.raw_bits().first().copied().unwrap_or(0), st)
    }

    fn mul_constant_mask(&self, constant: u64, st: &FieldStructure) -> Self {
        let n = st.n as usize;
        let n_vars = self.coords[0].n_vars;
        let mut coords = vec![F2BoolPoly::zero(n_vars); n];
        for (i, source) in self.coords.iter().enumerate() {
            if source.is_zero() {
                continue;
            }
            let mut image = 0u64;
            let mut bits = constant;
            while bits != 0 {
                let j = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                image ^= st.reduced[i][j];
            }
            // `bitop/v1`: the image's XORs (one a constant bit) and each merge
            bitop_tally::word_ops(u64::from(constant.count_ones()));
            while image != 0 {
                let k = image.trailing_zeros() as usize;
                image &= image - 1;
                bitop_tally::word_ops(bitop_tally::poly::add(
                    coords[k].terms.len(),
                    source.terms.len(),
                ));
                coords[k] = coords[k].add(source);
            }
        }
        Self { coords }
    }

    /// Field squaring — an `F_2`-linear map, so it never raises the
    /// degree of the Boolean system.
    ///
    /// In characteristic 2, `(Σ_k a_k z^k)² = Σ_k a_k² z^{2k}`, and in
    /// the Boolean quotient `p² = p` for every polynomial `p` (the
    /// cross terms cancel in pairs and `v² = v`).  So squaring just
    /// re-indexes coordinates through `z^{2k} mod f`.
    pub fn square(&self, st: &FieldStructure) -> Self {
        let n = st.n as usize;
        let n_vars = self.coords[0].n_vars;
        let mut coords = vec![F2BoolPoly::zero(n_vars); n];
        for (k, c) in self.coords.iter().enumerate() {
            if c.is_zero() {
                continue;
            }
            let sq = st.squares[k];
            for (t, coord) in coords.iter_mut().enumerate() {
                if (sq >> t) & 1 == 1 {
                    // `bitop/v1`: one merge step a term
                    bitop_tally::word_ops(bitop_tally::poly::add(coord.terms.len(), c.terms.len()));
                    *coord = coord.add(c);
                }
            }
        }
        Self { coords }
    }

    /// Evaluate at a Boolean assignment, giving a concrete field element.
    pub fn eval(&self, point: Mask, n: u32) -> F2mElement {
        let mut positions = Vec::new();
        for (k, c) in self.coords.iter().enumerate() {
            if c.eval(point) == 1 {
                positions.push(k as u32);
            }
        }
        F2mElement::from_bit_positions(&positions, n)
    }
}

// ── The Semaev system ──────────────────────────────────────────────

/// Symbolic `S₃(x₁, x₂, x₃) = (x₁+x₂)² x₃² + x₁x₂ x₃ + (x₁x₂)² + b`.
///
/// Returns the `n` Boolean coordinate equations of the single
/// `F_{2^n}`-equation `S₃ = 0`.
///
/// Computed over the supports (see [`FieldSum`]) where the operands
/// allow, reading coordinates back once for the result rather than after
/// every operation, and otherwise by the coordinate operations; the
/// equations are the same polynomials either way.
pub fn sym_semaev_s3(
    x1: &SymElement,
    x2: &SymElement,
    x3: &SymElement,
    b: &F2mElement,
    st: &FieldStructure,
) -> Vec<F2BoolPoly> {
    sym_semaev_s3_by_field_sums(x1, x2, x3, b, st, DENSE_MUL_PAIRS)
        .unwrap_or_else(|| sym_semaev_s3_by_coordinates(x1, x2, x3, b, st))
}

/// [`sym_semaev_s3`] over the supports; `None` unless every operand is
/// `n` canonical coordinates, the tables fit ([`field_sums_fit`]) and no
/// product passes `max_pairs` support pairs.
fn sym_semaev_s3_by_field_sums(
    x1: &SymElement,
    x2: &SymElement,
    x3: &SymElement,
    b: &F2mElement,
    st: &FieldStructure,
    max_pairs: usize,
) -> Option<Vec<F2BoolPoly>> {
    let n = st.n as usize;
    let n_vars = x1.coords[0].n_vars;
    if !field_sums_fit(st) || [x1, x2, x3].iter().any(|x| x.coords.len() != n) {
        return None;
    }
    let (x1, x2, x3) = (
        FieldSum::of(&x1.coords)?,
        FieldSum::of(&x2.coords)?,
        FieldSum::of(&x3.coords)?,
    );
    let sum_sq = x1.add(&x2).square(st);
    let prod = x1.mul(&x2, st, max_pairs)?;
    let acc = sum_sq
        .mul(&x3.square(st), st, max_pairs)?
        .add(&prod.mul(&x3, st, max_pairs)?)
        .add(&prod.square(st))
        .add(&FieldSum::constant(b, st));
    Some(acc.coordinates(n, n_vars))
}

/// [`sym_semaev_s3`] by the coordinate operations of [`SymElement`].
fn sym_semaev_s3_by_coordinates(
    x1: &SymElement,
    x2: &SymElement,
    x3: &SymElement,
    b: &F2mElement,
    st: &FieldStructure,
) -> Vec<F2BoolPoly> {
    let n_vars = x1.coords[0].n_vars;
    let sum_sq = x1.add(x2).square(st);
    let x3_sq = x3.square(st);
    let prod = x1.mul(x2, st);

    let mut acc = sum_sq.mul(&x3_sq, st);
    acc = acc.add(&prod.mul(x3, st));
    acc = acc.add(&prod.square(st));
    acc = acc.add(&SymElement::constant(b, st.n, n_vars));
    acc.coords
}

/// **The symmetrised fourth summation polynomial**, Weil-restricted.
///
/// Returns the `n` Boolean coordinates of
///
/// ```text
///   f₃ = x_R⁴ + e₁⁴ + e₃⁴ + e₂⁴x_R⁴ + e₃³x_R + e₃e₂²x_R³ + e₃e₁²x_R
///        + e₃x_R³ + e₁²e₃²x_R² + e₃²x_R⁴ + e₃² + e₂²x_R²
/// ```
///
/// where `e₁, e₂, e₃` are the elementary symmetric functions of `x₁,
/// x₂, x₃`.  It vanishes exactly when some choice of signs makes
/// `±P₁ ± P₂ ± P₃ ± R = O`, so unlike the chained `S₃` of
/// [`build_decomposition_system`] it needs **no intermediate unknowns**
/// — which is the whole reason it is here.  Fixing `x₁` to a constant
/// leaves a system in the `2ℓ` unknowns of `x₂` and `x₃` alone, and
/// that is the object
/// [`research/notes/index-calculus/RESEARCH_SEMAEV_DECOMPOSITION.md`](../../research/notes/index-calculus/RESEARCH_SEMAEV_DECOMPOSITION.md)
/// names as the one route to a sub-`2^{2ℓ}` decomposition oracle.
///
/// Any of `x₁, x₂, x₃` may be a [`SymElement::constant`]; the degree of
/// the result in the Boolean unknowns drops accordingly.
///
/// Specialised to `b = 1` (the Koblitz curve `y² + xy = x³ + x² + 1`),
/// which is what the twelve constants above are folded for.
pub fn sym_semaev_s4(
    x1: &SymElement,
    x2: &SymElement,
    x3: &SymElement,
    x_r: &F2mElement,
    st: &FieldStructure,
) -> Vec<F2BoolPoly> {
    let n_vars = x1.coords[0].n_vars;
    let n = st.n;

    let e1 = x1.add(x2).add(x3);
    let p12 = x1.mul(x2, st);
    let e2 = p12.add(&x1.mul(x3, st)).add(&x2.mul(x3, st));
    let e3 = p12.mul(x3, st);

    let e1_sq = e1.square(st);
    let e2_sq = e2.square(st);
    let e3_sq = e3.square(st);

    // Powers of the known target, as constants.
    let xr1 = SymElement::constant(x_r, n, n_vars);
    let xr2 = xr1.square(st);
    let xr3 = xr2.mul(&xr1, st);
    let xr4 = xr2.square(st);

    let mut acc = xr4.clone();
    acc = acc.add(&e1_sq.square(st)); // e₁⁴
    acc = acc.add(&e3_sq.square(st)); // e₃⁴
    acc = acc.add(&e2_sq.square(st).mul(&xr4, st)); // e₂⁴x_R⁴
    acc = acc.add(&e3_sq.mul(&e3, st).mul(&xr1, st)); // e₃³x_R
    acc = acc.add(&e3.mul(&e2_sq, st).mul(&xr3, st)); // e₃e₂²x_R³
    acc = acc.add(&e3.mul(&e1_sq, st).mul(&xr1, st)); // e₃e₁²x_R
    acc = acc.add(&e3.mul(&xr3, st)); // e₃x_R³
    acc = acc.add(&e1_sq.mul(&e3_sq, st).mul(&xr2, st)); // e₁²e₃²x_R²
    acc = acc.add(&e3_sq.mul(&xr4, st)); // e₃²x_R⁴
    acc = acc.add(&e3_sq); // e₃²
    acc = acc.add(&e2_sq.mul(&xr2, st)); // e₂²x_R²
    acc.coords
}

fn constant_square_mask(value: u64, st: &FieldStructure) -> u64 {
    let mut out = 0u64;
    let mut bits = value;
    while bits != 0 {
        let i = bits.trailing_zeros() as usize;
        bits &= bits - 1;
        out ^= st.squares[i];
    }
    out
}

fn constant_mul_mask(left: u64, right: u64, st: &FieldStructure) -> u64 {
    let mut out = 0u64;
    let mut left_bits = left;
    while left_bits != 0 {
        let i = left_bits.trailing_zeros() as usize;
        left_bits &= left_bits - 1;
        let mut right_bits = right;
        while right_bits != 0 {
            let j = right_bits.trailing_zeros() as usize;
            right_bits &= right_bits - 1;
            out ^= st.reduced[i][j];
        }
    }
    out
}

fn element_from_mask(value: u64, n: u32) -> F2mElement {
    let positions: Vec<u32> = (0..n).filter(|k| value >> k & 1 == 1).collect();
    F2mElement::from_bit_positions(&positions, n)
}

/// Fixed-`x1` specialisation of [`sym_semaev_s4`].
///
/// It constructs the identical Boolean coordinate system while computing the
/// one symbolic `x2*x3` product once and applying every known-field-element
/// factor through [`SymElement::mul_constant`].
pub fn sym_semaev_s4_fixed_x1(
    x1: &F2mElement,
    x2: &SymElement,
    x3: &SymElement,
    x_r: &F2mElement,
    st: &FieldStructure,
) -> Vec<F2BoolPoly> {
    let n_vars = x2.coords[0].n_vars;
    let n = st.n;

    let x23 = x2.mul(x3, st);
    let e1 = SymElement::constant(x1, n, n_vars).add(x2).add(x3);
    let e2 = x2
        .mul_constant(x1, st)
        .add(&x3.mul_constant(x1, st))
        .add(&x23);
    let e3 = x23.mul_constant(x1, st);

    let e1_sq = e1.square(st);
    let e2_sq = e2.square(st);
    let e3_sq = e3.square(st);

    let xr1 = x_r.raw_bits().first().copied().unwrap_or(0);
    let xr2 = constant_square_mask(xr1, st);
    let xr3 = constant_mul_mask(xr2, xr1, st);
    let xr4 = constant_square_mask(xr2, st);

    let mut acc = SymElement::constant(&element_from_mask(xr4, n), n, n_vars);
    acc = acc.add(&e1_sq.square(st));
    acc = acc.add(&e3_sq.square(st));
    acc = acc.add(&e2_sq.square(st).mul_constant_mask(xr4, st));
    acc = acc.add(&e3_sq.mul(&e3, st).mul_constant_mask(xr1, st));
    acc = acc.add(&e3.mul(&e2_sq, st).mul_constant_mask(xr3, st));
    acc = acc.add(&e3.mul(&e1_sq, st).mul_constant_mask(xr1, st));
    acc = acc.add(&e3.mul_constant_mask(xr3, st));
    acc = acc.add(&e1_sq.mul(&e3_sq, st).mul_constant_mask(xr2, st));
    acc = acc.add(&e3_sq.mul_constant_mask(xr4, st));
    acc = acc.add(&e3_sq);
    acc = acc.add(&e2_sq.mul_constant_mask(xr2, st));
    acc.coords
}

/// The Boolean system whose roots are the `m`-point decompositions of a
/// target with abscissa `x_r` over the subspace spanned by `basis`.
#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct DecompositionSystem {
    /// The equations, `n` per `S₃` link.
    pub equations: Vec<F2BoolPoly>,
    /// Total Boolean unknowns.
    pub n_vars: usize,
    /// Unknowns per summand (`ℓ = dim V`).
    pub ell: usize,
    /// Number of summands.
    pub m: usize,
}

impl DecompositionSystem {
    /// The `x`-coordinate that Boolean assignment `point` gives to
    /// summand `i`, as an element of the subspace.
    pub fn summand_x(&self, basis: &[F2mElement], point: Mask, i: usize, n: u32) -> F2mElement {
        let mut positions = Vec::new();
        for t in 0..self.ell {
            if (point >> (i * self.ell + t)) & 1 == 1 {
                let bits = basis[t].raw_bits().first().copied().unwrap_or(0);
                for k in 0..n {
                    if (bits >> k) & 1 == 1 {
                        positions.push(k);
                    }
                }
            }
        }
        // XOR-fold: a coordinate hit twice cancels.  `bitop/v1`: one
        // `F_{2^n}` addition a basis element taken, and the bit scans
        bitop_tally::field_ops(positions.len() as u64, 0, 0, 0);
        bitop_tally::word_ops(self.ell as u64);
        let mut acc = F2mElement::zero(n);
        for k in positions {
            acc = acc.add(&F2mElement::from_bit_positions(&[k], n));
        }
        acc
    }
}

/// **Build the decomposition system** for `R = P_1 + … + P_m`, all
/// `x(P_i)` constrained to the `F_2`-span of `basis`.
///
/// Variable layout: `m · ℓ` subspace coordinates first (summand `i`
/// owns `[i·ℓ, (i+1)·ℓ)`), then `(m − 2)·n` coordinates for the
/// intermediate points of the chain.
///
/// Returns `None` if the layout would exceed [`MAX_VARS`] or if
/// `m < 2`.
pub fn build_decomposition_system(
    basis: &[F2mElement],
    x_r: &F2mElement,
    b: &F2mElement,
    m: usize,
    st: &FieldStructure,
) -> Option<DecompositionSystem> {
    if m < 2 || !st.is_exact() {
        return None;
    }
    let ell = basis.len();
    let n = st.n;
    let n_vars = m
        .checked_mul(ell)?
        .checked_add((m - 2).checked_mul(n as usize)?)?;
    if n_vars > MAX_VARS {
        return None;
    }

    let summands: Vec<SymElement> = (0..m)
        .map(|i| SymElement::from_subspace_vars(basis, i * ell, n, n_vars))
        .collect();
    let target = SymElement::constant(x_r, n, n_vars);

    let mut equations = Vec::new();
    if m == 2 {
        equations.extend(sym_semaev_s3(&summands[0], &summands[1], &target, b, st));
    } else {
        // Chain: S₃(x₁, x₂, e₁), S₃(e_i, x_{i+2}, e_{i+1}), …, last
        // link closes on x(R).
        let inter: Vec<SymElement> = (0..m - 2)
            .map(|i| SymElement::from_free_vars(m * ell + i * n as usize, n, n_vars))
            .collect();
        equations.extend(sym_semaev_s3(&summands[0], &summands[1], &inter[0], b, st));
        for i in 0..m - 3 {
            equations.extend(sym_semaev_s3(
                &inter[i],
                &summands[i + 2],
                &inter[i + 1],
                b,
                st,
            ));
        }
        equations.extend(sym_semaev_s3(
            &inter[m - 3],
            &summands[m - 1],
            &target,
            b,
            st,
        ));
    }

    Some(DecompositionSystem {
        equations,
        n_vars,
        ell,
        m,
    })
}

/// `w^{2^a}` for the coordinate mask `w`, by `a` applications of the
/// squaring table of `st`.
fn frobenius_mask(w: u64, a: u32, st: &FieldStructure) -> u64 {
    (0..a).fold(w, |acc, _| constant_square_mask(acc, st))
}

/// **Target-free 4-sum system**: `±(P₁^{(a₁)} + P₂^{(a₂)}) = ±(P₃^{(a₃)} + P₄^{(a₄)})`
/// with no target `x_R`, as two `S₃` links sharing the middle abscissa `u`.
///
/// Unknown layout (`4ℓ + n` Boolean variables): `x₁, x₂, x₃, x₄ ∈ V`
/// at `[0, ℓ)`, `[ℓ, 2ℓ)`, `[2ℓ, 3ℓ)`, `[3ℓ, 4ℓ)` (summand `i` owns
/// `[i·ℓ, (i+1)·ℓ)`, the same convention as [`build_decomposition_system`]),
/// then `u ∈ F_{2^n}` at `[4ℓ, 4ℓ+n)`.
///
/// Equations (`2n`, `n` per link): the Weil restrictions of
/// `S₃(x₁^{2^{a₁}}, x₂^{2^{a₂}}, u) = 0` then
/// `S₃(x₃^{2^{a₃}}, x₄^{2^{a₄}}, u) = 0`.  A twisted block is the same `ℓ`
/// unknowns with basis vectors `v_t^{2^{a}}` (Frobenius is `F₂`-linear), so
/// the degrees match the untwisted system.  `twists = [0,0,0,0]` is the
/// plain 4-sum `P₁+P₂ = ±(P₃+P₄)`.  `DecompositionSystem::m` is 4; its
/// `blocks`/`interleaved_order` helpers describe the chained system, not
/// this one.
///
/// Returns `None` if `4ℓ + n > MAX_VARS`.
pub fn build_target_free_system(
    basis: &[F2mElement],
    b: &F2mElement,
    twists: [u32; 4],
    st: &FieldStructure,
) -> Option<DecompositionSystem> {
    let ell = basis.len();
    let n = st.n;
    let n_vars = ell.checked_mul(4)?.checked_add(n as usize)?;
    if n_vars > MAX_VARS {
        return None;
    }
    let summand = |i: usize| -> SymElement {
        let tw: Vec<F2mElement> = basis
            .iter()
            .map(|v| {
                let w = v.raw_bits().first().copied().unwrap_or(0);
                element_from_mask(frobenius_mask(w, twists[i], st), n)
            })
            .collect();
        SymElement::from_subspace_vars(&tw, i * ell, n, n_vars)
    };
    let u = SymElement::from_free_vars(4 * ell, n, n_vars);
    let mut equations = sym_semaev_s3(&summand(0), &summand(1), &u, b, st);
    equations.extend(sym_semaev_s3(&summand(2), &summand(3), &u, b, st));
    Some(DecompositionSystem {
        equations,
        n_vars,
        ell,
        m: 4,
    })
}

/// **The eliminated fourth summation polynomial on a factor-base
/// subspace**, Weil-restricted: the `n` Boolean coordinates of
/// `S₄(x₁, x₂, x₃, x₄)` written as the resultant in `u` of the two links
/// `S₃(x₁, x₂, u)` and `S₃(x₃, x₄, u)` (the formula of
/// [`binary_semaev_s4`](crate::cryptanalysis::binary_semaev::binary_semaev_s4)):
///
/// ```text
///   A = (x + x')²,  B = x·x',  C = (x·x')² + b        per pair
///   S₄ = (A₁C₂ + A₂C₁)² + (A₁B₂ + A₂B₁)(B₁C₂ + B₂C₁)
/// ```
///
/// With `target = None` all four `x_i ∈ V` are unknowns (`4ℓ` Boolean
/// unknowns, `x_i` replaced by its Frobenius twist `x_i^{2^{twists[i]}}`):
/// the target-free relation of lead L1
/// (`research/ic_leads_20261018/`), whose leading forms the corollary to
/// Lemma 1 places in `V^{(a)}V^{(b)}V^{(c)}V^{(d)}`. With
/// `target = Some(x_R)` the fourth point is the constant `x_R` and only
/// `x₁, x₂, x₃` are unknowns (`3ℓ`; `twists[3]` ignored): the same
/// presentation with a target, the comparison arm. No intermediate
/// unknown in either. `None` if the unknowns exceed [`MAX_VARS`].
pub fn build_eliminated_s4_system(
    basis: &[F2mElement],
    b: &F2mElement,
    target: Option<&F2mElement>,
    twists: [u32; 4],
    st: &FieldStructure,
) -> Option<DecompositionSystem> {
    let ell = basis.len();
    let n = st.n;
    let unknown = if target.is_some() { 3 } else { 4 };
    let n_vars = ell.checked_mul(unknown)?;
    if n_vars > MAX_VARS {
        return None;
    }
    let summand = |i: usize| -> SymElement {
        let tw: Vec<F2mElement> = basis
            .iter()
            .map(|v| {
                let w = v.raw_bits().first().copied().unwrap_or(0);
                element_from_mask(frobenius_mask(w, twists[i], st), n)
            })
            .collect();
        SymElement::from_subspace_vars(&tw, i * ell, n, n_vars)
    };
    let x = [
        summand(0),
        summand(1),
        summand(2),
        match target {
            Some(t) => SymElement::constant(t, n, n_vars),
            None => summand(3),
        },
    ];
    let bc = SymElement::constant(b, n, n_vars);
    let abc = |p: &SymElement, q: &SymElement| {
        let a = p.add(q).square(st);
        let bb = p.mul(q, st);
        let c = bb.square(st).add(&bc);
        (a, bb, c)
    };
    let (a1, b1, c1) = abc(&x[0], &x[1]);
    let (a2, b2, c2) = abc(&x[2], &x[3]);
    let t1 = a1.mul(&c2, st).add(&a2.mul(&c1, st)).square(st);
    let left = a1.mul(&b2, st).add(&a2.mul(&b1, st));
    let right = b1.mul(&c2, st).add(&b2.mul(&c1, st));
    let s4 = t1.add(&left.mul(&right, st));
    Some(DecompositionSystem {
        equations: s4.coords,
        n_vars,
        ell,
        m: unknown,
    })
}

// ── Block structure ────────────────────────────────────────────────

impl DecompositionSystem {
    /// The **block partition** the variables fall into: one block of
    /// `ℓ` per summand, then one block of `n` per intermediate point of
    /// the chain, in the layout order
    /// [`build_decomposition_system`] uses.
    ///
    /// The system is *multilinear* with respect to this partition —
    /// degree at most one in each block — which is a much stronger
    /// statement than its total degree.  For `m = 2` the single `S₃`
    /// link is `(x₁+x₂)²x_R² + x₁x₂x_R + (x₁x₂)² + b`: every term is
    /// bilinear in the two summand blocks, because squaring is
    /// `F_2`-linear and `x₁x₂` is bilinear.  For `m ≥ 3` the chained
    /// links keep the property with the intermediate blocks joining in,
    /// so the system is total-degree 3 but multidegree `(1,1,…,1)`.
    ///
    /// That is what [`matrix_f4_f2_blocked`] exploits.
    pub fn blocks(&self, n: u32) -> Vec<usize> {
        let mut v = vec![self.ell; self.m];
        v.extend(std::iter::repeat_n(n as usize, self.m.saturating_sub(2)));
        v
    }

    /// The **interleaved solve order** of a chain, as a permutation
    /// `perm[old] = new` of the variables: `x₁, x₂, e₁, x₃, e₂, …, e_{m−2},
    /// x_m` from the lowest index to the highest, each block keeping its
    /// internal order.  The identity for `m = 2`.
    ///
    /// [`SplitRule::HighestFree`] splits on the highest-indexed free
    /// variable, so under this order the solver fixes the last summand
    /// `x_m` first.  Once it is fixed, the last link `S₃(e_{m−2}, x_m,
    /// x_R)` is `F_2`-linear in `e_{m−2}`'s coordinates (squaring is
    /// linear), the intermediate point is eliminated rather than split
    /// on, and the link before it is bilinear in `(e_{m−3}, x_{m−1})` —
    /// the same step one link further in, down to an `m = 2` system in
    /// `x₁, x₂`.  Under the layout order the solver splits on the `n`
    /// coordinates of `e_{m−2}` first, the least constrained unknowns in
    /// the system (`RESEARCH_CHAIN_SPLIT_ORDER.md`).
    pub fn interleaved_order(&self, n: u32) -> Vec<u32> {
        let (ell, m, n) = (self.ell, self.m, n as usize);
        let summand = |i: usize| i * ell..(i + 1) * ell;
        let inter = |j: usize| m * ell + j * n..m * ell + (j + 1) * n;
        let mut order: Vec<usize> = Vec::with_capacity(self.n_vars);
        order.extend(summand(0));
        if m >= 2 {
            order.extend(summand(1));
        }
        for i in 2..m {
            order.extend(inter(i - 2));
            order.extend(summand(i));
        }
        debug_assert_eq!(order.len(), self.n_vars);
        let mut perm = vec![0u32; self.n_vars];
        for (new, &old) in order.iter().enumerate() {
            perm[old] = new as u32;
        }
        perm
    }
}

/// Rename the variables of `p` by `perm[old] = new`.
pub fn permute_poly(p: &F2BoolPoly, perm: &[u32]) -> F2BoolPoly {
    // `bitop/v1`: one move a variable of every term, then the rebuild
    bitop_tally::word_ops(
        p.terms
            .iter()
            .map(|t| 1 + u64::from(t.mask.count_ones()))
            .sum::<u64>()
            + bitop_tally::poly::from_monos(p.terms.len()),
    );
    F2BoolPoly::from_monos(
        p.terms
            .iter()
            .map(|t| F2BoolMono::from_mask(permute_mask(t.mask, perm)))
            .collect(),
        p.n_vars,
    )
}

/// Rename the variables of a monomial or point mask by `perm[old] = new`.
pub fn permute_mask(mask: Mask, perm: &[u32]) -> Mask {
    let mut out: Mask = 0;
    let mut bits = mask;
    while bits != 0 {
        let v = bits.trailing_zeros() as usize;
        bits &= bits - 1;
        out |= bit(perm[v]);
    }
    out
}

/// The inverse of a permutation `perm[old] = new`.
pub fn invert_permutation(perm: &[u32]) -> Vec<u32> {
    let mut inverse = vec![0u32; perm.len()];
    for (old, &new) in perm.iter().enumerate() {
        inverse[new as usize] = old as u32;
    }
    inverse
}

/// Whether the decomposition oracle solves a chain in
/// [`DecompositionSystem::interleaved_order`] when the solve splits on the
/// highest free variable: yes unless `KIC_CHAIN_ORDER=layout`, the
/// retained control that restores the layout order.
pub fn chain_order_interleaved(split_rule: SplitRule) -> bool {
    split_rule == SplitRule::HighestFree
        && std::env::var("KIC_CHAIN_ORDER").as_deref() != Ok("layout")
}

/// Per-block degree of a Boolean monomial under a block partition.
///
/// `blocks` gives block sizes in variable-index order, so block `i`
/// owns a contiguous range of variables.
pub fn block_degrees(mask: Mask, blocks: &[usize]) -> Vec<u32> {
    let mut out = Vec::with_capacity(blocks.len());
    let mut lo = 0usize;
    for &w in blocks {
        let hi = (lo + w).min(MASK_BITS);
        let window = if lo >= MASK_BITS {
            0
        } else if hi - lo >= MASK_BITS {
            Mask::MAX
        } else {
            low_bits(hi - lo) << lo
        };
        out.push((mask & window).count_ones());
        lo = hi;
    }
    out
}

/// Largest per-block degree over the terms of a polynomial.
pub fn poly_block_degrees(p: &F2BoolPoly, blocks: &[usize]) -> Vec<u32> {
    let mut out = vec![0u32; blocks.len()];
    for t in &p.terms {
        for (o, d) in out.iter_mut().zip(block_degrees(t.mask, blocks)) {
            *o = (*o).max(d);
        }
    }
    out
}

/// **Matrix-F4 with a multidegree bound** instead of a total-degree one.
///
/// The ordinary [`matrix_f4_f2`] shifts every input polynomial by every
/// monomial that keeps the *total* degree within `degree`.  On a system
/// that is multilinear with respect to a block partition that is
/// wasteful: it spends most of its columns on monomials with a high
/// degree inside one block, and those are precisely the monomials the
/// structure says cannot help.
///
/// This bounds the degree **per block** instead.  A shift is kept only
/// when every term of the product stays inside the bounds, so every row
/// is still an honest multiple of an input polynomial and a returned
/// constant `1` is still a genuine certificate of infeasibility — the
/// row space is a subspace of the total-degree one, never larger.
///
/// The column count goes from `C(v, ≤D)` to `Π_i C(v_i, ≤d_i)`, which
/// on the decomposition systems is where the saving is.
///
/// Returns the reduced rows and the 64-bit word XORs the elimination
/// performed, or `None` if the matrix would exceed the size limits.
pub fn matrix_f4_f2_blocked(
    polys: &[F2BoolPoly],
    n_vars: usize,
    blocks: &[usize],
    bounds: &[u32],
) -> Option<(Vec<F2BoolPoly>, u64)> {
    let row_cap = max_f4_rows();
    if polys.is_empty() || blocks.len() != bounds.len() {
        return Some((Vec::new(), 0));
    }
    let within = |mask: Mask| -> bool {
        block_degrees(mask, blocks)
            .iter()
            .zip(bounds)
            .all(|(d, b)| d <= b)
    };

    // Candidate shifts: monomials already inside the bounds.  A shift
    // that breaks a bound on its own can only break it further after
    // multiplication.
    let total_bound: u32 = bounds.iter().sum();
    let mut rows_monos: Vec<Vec<Mask>> = Vec::new();
    for p in polys {
        for mult in monomials_up_to(n_vars, total_bound) {
            if !within(mult) {
                continue;
            }
            let row = {
                let mut all: Vec<Mask> = p.terms.iter().map(|t| t.mask | mult).collect();
                all.sort_unstable();
                let mut row: Vec<Mask> = Vec::with_capacity(all.len());
                let mut i = 0;
                while i < all.len() {
                    let mut j = i;
                    while j < all.len() && all[j] == all[i] {
                        j += 1;
                    }
                    if (j - i) % 2 == 1 {
                        row.push(all[i]);
                    }
                    i = j;
                }
                row
            };
            // Every term must stay inside the bounds, or the row would
            // need a column the bound excludes and truncating it would
            // leave the ideal.
            if row.is_empty() || !row.iter().all(|&m| within(m)) {
                continue;
            }
            rows_monos.push(row);
            if rows_monos.len() > row_cap {
                return None;
            }
        }
    }
    if rows_monos.is_empty() {
        return Some((Vec::new(), 0));
    }

    let mut cols: Vec<Mask> = rows_monos.iter().flatten().copied().collect();
    cols.sort_unstable();
    cols.dedup();
    if cols.len() > max_f4_cols() {
        return None;
    }
    cols.sort_by(|a, b| cmp_mono(F2BoolMono::from_mask(*a), F2BoolMono::from_mask(*b)).reverse());
    let index: std::collections::HashMap<Mask, usize> =
        cols.iter().enumerate().map(|(i, m)| (*m, i)).collect();

    let words = cols.len().div_ceil(64);
    let mut matrix: Vec<Vec<u64>> = rows_monos
        .iter()
        .map(|monos| {
            let mut row = vec![0u64; words];
            for m in monos {
                let c = index[m];
                row[c / 64] |= 1 << (c % 64);
            }
            row
        })
        .collect();

    let mut word_ops = 0u64;
    let rank = rref_f2_counted(&mut matrix, cols.len(), &mut word_ops);
    charge_word_ops(word_ops);

    let n_vars_out = polys[0].n_vars;
    let mut out = Vec::with_capacity(rank);
    for row in matrix.iter().take(rank) {
        let monos = row_monos(row, &cols);
        if !monos.is_empty() {
            out.push(poly_from_column_order(monos, n_vars_out));
        }
    }
    Some((out, word_ops))
}

/// The monomials of one packed Macaulay row, in column order.
///
/// Walks the row's set bits a word at a time rather than testing every
/// column: a reduced row is sparse, so testing all `cols.len()` bits of
/// every row was about half of a full readback.  Bits at or past
/// `cols.len()` are never read, as before.
fn row_monos(row: &[u64], cols: &[Mask]) -> Vec<F2BoolMono> {
    let set: u32 = row.iter().map(|w| w.count_ones()).sum();
    // `bitop/v1`: the popcount of every word, then one extraction a set bit
    bitop_tally::word_ops(row.len() as u64 + u64::from(set));
    let mut monos = Vec::with_capacity(set as usize);
    for (word_index, &packed) in row.iter().enumerate() {
        let mut bits = packed;
        while bits != 0 {
            let c = word_index * 64 + bits.trailing_zeros() as usize;
            if c >= cols.len() {
                return monos;
            }
            monos.push(F2BoolMono::from_mask(cols[c]));
            bits &= bits - 1;
        }
    }
    monos
}

/// Adopt terms read from unique, descending Macaulay columns. Set-bit
/// readback preserves that order, so sorting and cancelling again would
/// only copy the terms into another allocation.
fn poly_from_column_order(terms: Vec<F2BoolMono>, n_vars: usize) -> F2BoolPoly {
    debug_assert!(terms
        .windows(2)
        .all(|pair| cmp_mono(pair[0], pair[1]).is_gt()));
    F2BoolPoly { terms, n_vars }
}

/// Bounded, serial three-variable Macaulay steps. These are fixed-degree
/// matrix operations, not recursive solvers or complete Gröbner computations.
pub mod bounded_matrix {
    use super::{echelon_f2_suffix_counted, mono_key, F2BoolMono, F2BoolPoly, Mask};
    use std::alloc::Layout;
    use std::mem::size_of;
    use std::time::Instant;

    pub const MAX_EQUATIONS: usize = 61;
    pub const MAX_ROWS: usize = 488;
    pub const MAX_WORK: u64 = 16_777_216;
    pub const MAX_BYTES: u64 = 64 * 1024 * 1024;
    pub const MAX_EVENTS: u64 = 4096;
    /// Fixed native metadata allowance; not a compiler stack/RSS measurement.
    pub const METADATA_BYTES: u64 = 8192;
    pub(crate) const MULTIPLIERS: [u8; 8] = [0, 1, 2, 4, 3, 5, 6, 7];

    #[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
    pub enum Engine {
        F4Macaulay,
        F5KoszulFrobenius,
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Limits {
        pub work: u64,
        pub bytes: u64,
        /// Eligible main multiplier attempts, including zero/pruned products.
        pub main_rows: u64,
        pub events: u64,
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
    pub enum Stop {
        Complete,
        InvalidInput,
        InvalidLimits,
        WorkLimit,
        ByteLimit,
        RowLimit,
        EventLimit,
        Deadline,
        Observer,
        Allocation,
        Overflow,
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
    pub enum CriterionStatus {
        NotRequested,
        EmptyInput,
        SkippedConstantInput,
        Active,
    }

    #[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Reservation {
        pub work: u64,
        pub bytes: u64,
    }

    #[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Counters {
        pub main_attempts: u64,
        pub nonempty_rows: u64,
        pub selected_rows: u64,
        pub pruned_nonempty_rows: u64,
        pub criterion_attempts: u64,
        pub criterion_rows: u64,
        pub criterion_zero_reductions: u64,
        pub koszul_pruned: u64,
        pub frobenius_pruned: u64,
        pub criterion_word_xors: u64,
        pub reduction_word_xors: u64,
        pub attempted_events: u64,
        pub acknowledged_events: u64,
        /// Sum of requested dynamic element layouts, not allocator capacities.
        pub dynamic_layout_bytes: u64,
        pub allocation_requests: u64,
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
    pub enum Stage {
        Begin,
        CriterionLevel {
            level: u32,
        },
        CriterionCandidate {
            generator: usize,
            multiplier: u8,
            frobenius: bool,
        },
        MainCandidate {
            generator: usize,
            multiplier: u8,
        },
        Pack,
        Reduce,
        Readback,
        Finish,
    }

    /// A boundary snapshot, not a primitive-operation or derivation trace.
    #[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Event {
        pub stage: Stage,
        pub reserved: Reservation,
        pub counters: Counters,
    }

    #[derive(Debug, serde::Serialize, serde::Deserialize)]
    #[serde(deny_unknown_fields)]
    pub struct Report {
        pub engine: Engine,
        pub degree: u32,
        pub stop: Stop,
        /// A named native phase passed its resource permit. This does not
        /// imply nonempty candidates, an active F5 criterion, or completion.
        pub backend_invoked: bool,
        pub native_step_complete: bool,
        pub criterion_status: CriterionStatus,
        pub reserved: Reservation,
        pub counters: Counters,
        pub columns: usize,
        pub rank: Option<usize>,
        pub rows: Vec<F2BoolPoly>,
    }

    fn checked_add(a: u64, b: u64) -> Result<u64, Stop> {
        a.checked_add(b).ok_or(Stop::Overflow)
    }

    fn checked_mul(a: u64, b: u64) -> Result<u64, Stop> {
        a.checked_mul(b).ok_or(Stop::Overflow)
    }

    fn entry_reservation(equations: usize) -> Result<Reservation, Stop> {
        Ok(Reservation {
            work: checked_add(4096, checked_mul(128, equations as u64)?)?,
            bytes: METADATA_BYTES,
        })
    }

    pub(crate) fn main_reservation(equations: usize) -> Result<Reservation, Stop> {
        let r = checked_mul(8, equations as u64)?;
        let kernel = checked_mul(64 * 9, checked_add(r, 1)?)?;
        let row_bytes = checked_mul(r, (size_of::<Vec<u64>>() + size_of::<u64>()) as u64)?;
        let output_bytes = checked_add(
            checked_mul(8, size_of::<F2BoolPoly>() as u64)?,
            checked_mul(64, size_of::<F2BoolMono>() as u64)?,
        )?;
        Ok(Reservation {
            work: checked_add(checked_add(4096, checked_mul(1024, r)?)?, kernel)?,
            bytes: checked_add(row_bytes, output_bytes)?,
        })
    }

    /// Paid before inspecting the independently prepared original degrees.
    /// Covers the <=61-element constant predicate and fixed status/pruned array.
    pub(crate) fn criterion_setup_reservation(equations: usize) -> Result<Reservation, Stop> {
        Ok(Reservation {
            work: checked_add(4096, checked_mul(128, equations as u64)?)?,
            bytes: 0,
        })
    }
    pub(crate) fn criterion_active_reservation(equations: usize) -> Result<Reservation, Stop> {
        Ok(Reservation {
            work: checked_mul(1024, checked_add(checked_mul(32, equations as u64)?, 1)?)?,
            bytes: 0,
        })
    }
    pub(crate) fn criterion_reservation(equations: usize) -> Result<Reservation, Stop> {
        Ok(Reservation {
            work: checked_add(
                criterion_setup_reservation(equations)?.work,
                criterion_active_reservation(equations)?.work,
            )?,
            bytes: 0,
        })
    }

    /// Structural worst-case reservation, not measured work. Empty/constant
    /// F5 inputs admit only setup; an active criterion retains this full bound.
    pub fn required_reservation(equations: usize, engine: Engine) -> Result<Reservation, Stop> {
        if equations > MAX_EQUATIONS {
            return Err(Stop::InvalidInput);
        }
        let mut total = entry_reservation(equations)?;
        let main = main_reservation(equations)?;
        total.work = checked_add(total.work, main.work)?;
        total.bytes = checked_add(total.bytes, main.bytes)?;
        if engine == Engine::F5KoszulFrobenius {
            total.work = checked_add(total.work, criterion_reservation(equations)?.work)?;
        }
        Ok(total)
    }

    pub(crate) struct Gate<'a, F> {
        pub report: Report,
        limits: Limits,
        deadline: Instant,
        observer: &'a mut F,
    }

    impl<'a, F: FnMut(&Event) -> Result<(), ()>> Gate<'a, F> {
        pub(crate) fn new(
            engine: Engine,
            degree: u32,
            limits: Limits,
            deadline: Instant,
            observer: &'a mut F,
        ) -> Self {
            Self {
                report: Report {
                    engine,
                    degree,
                    stop: Stop::InvalidInput,
                    backend_invoked: false,
                    native_step_complete: false,
                    criterion_status: CriterionStatus::NotRequested,
                    reserved: Reservation::default(),
                    counters: Counters::default(),
                    columns: 0,
                    rank: None,
                    rows: Vec::new(),
                },
                limits,
                deadline,
                observer,
            }
        }

        pub(crate) fn clock(&self) -> Result<(), Stop> {
            if Instant::now() >= self.deadline {
                Err(Stop::Deadline)
            } else {
                Ok(())
            }
        }

        pub(crate) fn reserve(&mut self, next: Reservation) -> Result<(), Stop> {
            self.clock()?;
            let work = checked_add(self.report.reserved.work, next.work)?;
            let bytes = checked_add(self.report.reserved.bytes, next.bytes)?;
            if work > self.limits.work {
                return Err(Stop::WorkLimit);
            }
            if bytes > self.limits.bytes {
                return Err(Stop::ByteLimit);
            }
            self.report.reserved = Reservation { work, bytes };
            Ok(())
        }

        pub(crate) fn emit(&mut self, stage: Stage) -> Result<(), Stop> {
            self.clock()?;
            if self.report.counters.attempted_events >= self.limits.events {
                return Err(Stop::EventLimit);
            }
            self.report.counters.attempted_events += 1;
            let event = Event {
                stage,
                reserved: self.report.reserved,
                counters: self.report.counters,
            };
            (self.observer)(&event).map_err(|()| Stop::Observer)?;
            self.report.counters.acknowledged_events += 1;
            self.clock()
        }

        pub(crate) fn prepare(
            &mut self,
            polys: &[F2BoolPoly],
            n_vars: usize,
        ) -> Result<[u32; MAX_EQUATIONS], Stop> {
            if self.limits.work > MAX_WORK
                || self.limits.bytes > MAX_BYTES
                || self.limits.main_rows > MAX_ROWS as u64
                || self.limits.events > MAX_EVENTS
            {
                return Err(Stop::InvalidLimits);
            }
            if n_vars != 3 || polys.len() > MAX_EQUATIONS || !(1..=6).contains(&self.report.degree)
            {
                return Err(Stop::InvalidInput);
            }
            self.reserve(entry_reservation(polys.len())?)?;
            let mut degrees = [0; MAX_EQUATIONS];
            for (i, p) in polys.iter().enumerate() {
                if p.n_vars != 3
                    || p.terms.len() > 8
                    || !p.is_canonical()
                    || p.terms.iter().any(|m| m.mask & !7 != 0)
                {
                    return Err(Stop::InvalidInput);
                }
                degrees[i] = p.terms.iter().map(|m| m.degree()).max().unwrap_or(0);
            }
            self.emit(Stage::Begin)?;
            Ok(degrees)
        }

        fn vec<T>(&mut self, capacity: usize) -> Result<Vec<T>, Stop> {
            self.clock()?;
            let bytes = Layout::array::<T>(capacity)
                .map_err(|_| Stop::Overflow)?
                .size() as u64;
            let total = checked_add(self.report.counters.dynamic_layout_bytes, bytes)?;
            // The fixed metadata envelope is not spendable on dynamic storage.
            if total > self.report.reserved.bytes.saturating_sub(METADATA_BYTES) {
                return Err(Stop::ByteLimit);
            }
            let mut out = Vec::new();
            if capacity != 0 {
                self.report.counters.dynamic_layout_bytes = total;
                self.report.counters.allocation_requests += 1;
                out.try_reserve_exact(capacity)
                    .map_err(|_| Stop::Allocation)?;
            }
            Ok(out)
        }

        pub(crate) fn main(
            &mut self,
            polys: &[F2BoolPoly],
            degrees: &[u32; MAX_EQUATIONS],
            pruned: &[u8; MAX_EQUATIONS],
        ) -> Result<(), Stop> {
            self.reserve(main_reservation(polys.len())?)?;
            self.report.backend_invoked = true;
            let mut supports = [0u8; MAX_ROWS];
            let mut selected = 0usize;
            let mut union = 0u8;
            for (i, p) in polys.iter().enumerate() {
                if degrees[i] > self.report.degree {
                    continue;
                }
                for multiplier in MULTIPLIERS {
                    if multiplier.count_ones() > self.report.degree - degrees[i] {
                        continue;
                    }
                    if self.report.counters.main_attempts >= self.limits.main_rows {
                        return Err(Stop::RowLimit);
                    }
                    self.emit(Stage::MainCandidate {
                        generator: i,
                        multiplier,
                    })?;
                    self.report.counters.main_attempts += 1;
                    let support = product(p, multiplier, false);
                    if support == 0 {
                        continue;
                    }
                    self.report.counters.nonempty_rows += 1;
                    if pruned[i] & (1 << multiplier) != 0 {
                        self.report.counters.pruned_nonempty_rows += 1;
                        continue;
                    }
                    supports[selected] = support;
                    selected += 1;
                    self.report.counters.selected_rows += 1;
                    union |= support;
                }
            }
            self.emit(Stage::Pack)?;
            let (columns, count) = columns(union);
            self.report.columns = count;
            let mut matrix = self.vec::<Vec<u64>>(selected)?;
            for &support in &supports[..selected] {
                let mut row = self.vec::<u64>(1)?;
                row.push(pack(support, &columns, count) as u64);
                matrix.push(row);
            }
            self.emit(Stage::Reduce)?;
            let rank = echelon_f2_suffix_counted(
                &mut matrix,
                count,
                &mut self.report.counters.reduction_word_xors,
                true,
            );
            self.clock()?;
            self.emit(Stage::Readback)?;
            let mut output = self.vec::<F2BoolPoly>(rank)?;
            for row in &matrix[..rank] {
                let mut terms = self.vec::<F2BoolMono>(row[0].count_ones() as usize)?;
                for (c, &mask) in columns[..count].iter().enumerate() {
                    if row[0] & (1 << c) != 0 {
                        terms.push(F2BoolMono::from_mask(mask as Mask));
                    }
                }
                output.push(F2BoolPoly { terms, n_vars: 3 });
            }
            self.emit(Stage::Finish)?;
            self.report.rank = Some(rank);
            self.report.rows = output;
            self.report.native_step_complete = true;
            Ok(())
        }

        pub(crate) fn finish(mut self, result: Result<(), Stop>) -> Report {
            self.report.stop = match result {
                Ok(()) => Stop::Complete,
                Err(stop) => stop,
            };
            self.report
        }
    }

    pub(crate) fn product(p: &F2BoolPoly, multiplier: u8, plus_one: bool) -> u8 {
        let mut support = if plus_one { 1u8 << multiplier } else { 0 };
        for term in &p.terms {
            support ^= 1u8 << (term.mask as u8 | multiplier);
        }
        support
    }

    pub(crate) fn columns(support: u8) -> ([u8; 8], usize) {
        let mut columns = [0u8; 8];
        let mut count = 0;
        for mask in 0..8u8 {
            if support & (1 << mask) == 0 {
                continue;
            }
            let mut j = count;
            while j != 0
                && mono_key(F2BoolMono::from_mask(columns[j - 1] as Mask))
                    < mono_key(F2BoolMono::from_mask(mask as Mask))
            {
                columns[j] = columns[j - 1];
                j -= 1;
            }
            columns[j] = mask;
            count += 1;
        }
        (columns, count)
    }

    pub(crate) fn pack(support: u8, columns: &[u8; 8], count: usize) -> u8 {
        let mut row = 0;
        for (c, &mask) in columns[..count].iter().enumerate() {
            if support & (1 << mask) != 0 {
                row |= 1 << c;
            }
        }
        row
    }

    /// One serial reduced Macaulay step with explicit K2 resource admission.
    /// `deadline` is absolute. Callback-owned storage/work is outside the native
    /// reservation model; callback failure is sticky and returns no final rows.
    pub fn matrix_f4_f2_bounded<F: FnMut(&Event) -> Result<(), ()>>(
        polys: &[F2BoolPoly],
        n_vars: usize,
        degree: u32,
        limits: Limits,
        deadline: Instant,
        mut observer: F,
    ) -> Report {
        let mut gate = Gate::new(Engine::F4Macaulay, degree, limits, deadline, &mut observer);
        let result = (|| {
            let degrees = gate.prepare(polys, n_vars)?;
            gate.main(polys, &degrees, &[0; MAX_EQUATIONS])
        })();
        gate.finish(result)
    }

    #[cfg(test)]
    pub(crate) mod tests {
        use super::*;
        use std::time::Duration;

        pub(crate) fn limits() -> Limits {
            Limits {
                work: MAX_WORK,
                bytes: MAX_BYTES,
                main_rows: MAX_ROWS as u64,
                events: MAX_EVENTS,
            }
        }

        pub(crate) fn deadline() -> Instant {
            Instant::now() + Duration::from_secs(60)
        }

        pub(crate) fn polynomial(anf: u8) -> F2BoolPoly {
            F2BoolPoly::from_monos(
                (0..8)
                    .filter(|&m| anf & (1 << m) != 0)
                    .map(|m| F2BoolMono::from_mask(m as Mask))
                    .collect(),
                3,
            )
        }

        // Independent dense Boolean elimination in raw numeric-mask order;
        // it does not call the production product/column/packed-row helpers.
        pub(crate) fn row_space(polys: &[F2BoolPoly]) -> [u8; 8] {
            let mut rows: Vec<u8> = polys
                .iter()
                .map(|p| p.terms.iter().fold(0, |row, m| row ^ (1 << m.mask as u8)))
                .collect();
            let mut pivot = 0;
            let mut result = [0; 8];
            for c in 0..8 {
                let Some(found) = (pivot..rows.len()).find(|&r| rows[r] & (1 << c) != 0) else {
                    continue;
                };
                rows.swap(pivot, found);
                let value = rows[pivot];
                for (r, row) in rows.iter_mut().enumerate() {
                    if r != pivot && *row & (1 << c) != 0 {
                        *row ^= value;
                    }
                }
                pivot += 1;
            }
            for &row in &rows[..pivot] {
                result[row.trailing_zeros() as usize] = row;
            }
            result
        }

        pub(crate) fn oracle(polys: &[F2BoolPoly], degree: u32) -> [u8; 8] {
            let mut rows = Vec::new();
            for p in polys {
                let d = p
                    .terms
                    .iter()
                    .map(|m| m.mask.count_ones())
                    .max()
                    .unwrap_or(0);
                if d > degree {
                    continue;
                }
                for multiplier in 0..8u8 {
                    if multiplier.count_ones() > degree - d {
                        continue;
                    }
                    let mut coefficients = [false; 8];
                    for term in &p.terms {
                        let index = (term.mask as u8 | multiplier) as usize;
                        coefficients[index] = !coefficients[index];
                    }
                    let bits = coefficients
                        .iter()
                        .enumerate()
                        .fold(0, |bits, (m, &value)| bits | (u8::from(value) << m));
                    rows.push(polynomial(bits));
                }
            }
            row_space(&rows)
        }

        fn run(polys: &[F2BoolPoly], degree: u32, caps: Limits) -> Report {
            matrix_f4_f2_bounded(polys, 3, degree, caps, deadline(), |_| Ok(()))
        }

        pub(crate) fn censored(report: &Report, stop: Stop) {
            assert_eq!(report.stop, stop);
            assert!(!report.native_step_complete);
            assert_eq!(report.rank, None);
            assert!(report.rows.is_empty());
        }

        #[test]
        fn bounded_f4_exhaustive_single_anf_matches_legacy_and_independent_span() {
            for anf in 0..=255u8 {
                let input = [polynomial(anf)];
                for degree in 1..=6 {
                    let report = run(&input, degree, limits());
                    assert_eq!(report.stop, Stop::Complete, "anf={anf}, degree={degree}");
                    assert!(report.native_step_complete);
                    assert!(report.rows.iter().all(F2BoolPoly::is_canonical));
                    assert_eq!(row_space(&report.rows), oracle(&input, degree));
                    let legacy = super::super::matrix_f4_f2(&input, 3, degree).unwrap();
                    assert_eq!(report.rows, legacy);
                    assert_eq!(row_space(&report.rows), row_space(&legacy));
                    assert_eq!(report.rank, Some(report.rows.len()));
                    assert!(
                        report.counters.dynamic_layout_bytes + METADATA_BYTES
                            <= report.reserved.bytes
                    );
                }
            }
        }

        #[test]
        fn bounded_f4_multi_generator_and_zero_unit_semantics() {
            for masks in [
                vec![],
                vec![0],
                vec![1],
                vec![0, 3, 5],
                vec![14, 14, 23],
                vec![255, 41, 129, 1],
            ] {
                let input: Vec<_> = masks.into_iter().map(polynomial).collect();
                let report = run(&input, 4, limits());
                assert_eq!(report.stop, Stop::Complete);
                assert_eq!(row_space(&report.rows), oracle(&input, 4));
                let legacy = super::super::matrix_f4_f2(&input, 3, 4).unwrap();
                assert_eq!(report.rows, legacy);
                assert_eq!(row_space(&report.rows), row_space(&legacy));
            }
        }

        #[test]
        fn bounded_f4_maximum_rows_admits_before_candidate_callback() {
            let input = vec![polynomial(1); MAX_EQUATIONS];
            let full = run(&input, 6, limits());
            assert_eq!(full.stop, Stop::Complete);
            assert_eq!(full.counters.main_attempts, MAX_ROWS as u64);
            assert_eq!(full.counters.selected_rows, MAX_ROWS as u64);
            assert!(full.counters.reduction_word_xors > 0);
            let mut caps = limits();
            caps.main_rows = MAX_ROWS as u64 - 1;
            let mut callbacks = 0;
            let partial = matrix_f4_f2_bounded(&input, 3, 6, caps, deadline(), |event| {
                if matches!(event.stage, Stage::MainCandidate { .. }) {
                    callbacks += 1;
                }
                Ok(())
            });
            censored(&partial, Stop::RowLimit);
            assert_eq!(callbacks, MAX_ROWS - 1);
            assert_eq!(partial.counters.main_attempts, callbacks as u64);
            assert_eq!(partial.counters.selected_rows, callbacks as u64);
            assert_eq!(partial.counters.dynamic_layout_bytes, 0);
        }

        #[test]
        fn bounded_f4_exact_and_one_less_reservations_and_events() {
            let input = [polynomial(14), polynomial(11)];
            let required = required_reservation(input.len(), Engine::F4Macaulay).unwrap();
            let mut caps = limits();
            caps.work = required.work;
            caps.bytes = required.bytes;
            let full = run(&input, 5, caps);
            assert_eq!(full.stop, Stop::Complete);
            assert_eq!(full.reserved, required);
            caps.events = full.counters.attempted_events;
            assert_eq!(run(&input, 5, caps).stop, Stop::Complete);
            let mut less = caps;
            less.events -= 1;
            censored(&run(&input, 5, less), Stop::EventLimit);
            less = caps;
            less.work -= 1;
            censored(&run(&input, 5, less), Stop::WorkLimit);
            less = caps;
            less.bytes -= 1;
            censored(&run(&input, 5, less), Stop::ByteLimit);
        }

        #[test]
        fn bounded_f4_invocation_requires_main_phase_admission() {
            let input = [polynomial(14)];
            let entry = entry_reservation(input.len()).unwrap();
            let required = required_reservation(input.len(), Engine::F4Macaulay).unwrap();
            for work in [entry.work, required.work - 1] {
                let mut caps = limits();
                caps.work = work;
                let mut seen = Vec::new();
                let report = matrix_f4_f2_bounded(&input, 3, 5, caps, deadline(), |event| {
                    seen.push(event.stage);
                    Ok(())
                });
                censored(&report, Stop::WorkLimit);
                assert_eq!(seen, [Stage::Begin]);
                assert_eq!(report.reserved, entry);
                assert!(!report.backend_invoked);
                assert_eq!(report.counters.main_attempts, 0);
                assert_eq!(report.counters.allocation_requests, 0);
            }
            let mut caps = limits();
            caps.work = required.work;
            caps.bytes = required.bytes - 1;
            let report = run(&input, 5, caps);
            censored(&report, Stop::ByteLimit);
            assert!(!report.backend_invoked);
            caps.bytes += 1;
            let report = run(&input, 5, caps);
            assert_eq!(report.stop, Stop::Complete);
            assert!(report.backend_invoked);
            assert!(report.counters.main_attempts > 0);

            // Admission is distinct from useful work: the phase may then
            // encounter its first row cap, or complete an empty rank-zero step.
            caps.main_rows = 0;
            let report = run(&input, 5, caps);
            censored(&report, Stop::RowLimit);
            assert!(report.backend_invoked);
            assert_eq!(report.counters.main_attempts, 0);
            let report = run(&[], 5, limits());
            assert_eq!(report.stop, Stop::Complete);
            assert!(report.backend_invoked);
            assert_eq!(report.rank, Some(0));
            assert_eq!(report.counters.main_attempts, 0);
        }

        #[test]
        fn bounded_f4_strict_input_rejected_before_callbacks() {
            let good = polynomial(14);
            let mut wrong_vars = good.clone();
            wrong_vars.n_vars = 4;
            let mut high = good.clone();
            high.terms[0].mask |= 8;
            let mut duplicate = good.clone();
            duplicate.terms.push(duplicate.terms[0]);
            let mut reversed = good.clone();
            reversed.terms.reverse();
            let many_terms = F2BoolPoly {
                terms: vec![F2BoolMono::one(); 9],
                n_vars: 3,
            };
            for input in [
                vec![wrong_vars],
                vec![high],
                vec![duplicate],
                vec![reversed],
                vec![many_terms],
                vec![good.clone(); 62],
            ] {
                let report = matrix_f4_f2_bounded(&input, 3, 4, limits(), deadline(), |_| {
                    panic!("invalid input callback")
                });
                censored(&report, Stop::InvalidInput);
                assert_eq!(report.counters.allocation_requests, 0);
                assert!(!report.backend_invoked);
            }
            for (n_vars, degree) in [(2, 4), (4, 4), (3, 0), (3, 7), (3, u32::MAX)] {
                let report = matrix_f4_f2_bounded(
                    std::slice::from_ref(&good),
                    n_vars,
                    degree,
                    limits(),
                    deadline(),
                    |_| panic!("invalid shape callback"),
                );
                censored(&report, Stop::InvalidInput);
            }
            let mut caps = limits();
            caps.work = u64::MAX;
            censored(&run(&[good], 4, caps), Stop::InvalidLimits);
        }

        #[test]
        fn bounded_f4_observer_failure_and_deadline_never_return_final_rank() {
            let input = [polynomial(14), polynomial(11)];
            for stage in [
                Stage::Begin,
                Stage::Pack,
                Stage::Reduce,
                Stage::Readback,
                Stage::Finish,
            ] {
                let mut refused = false;
                let report = matrix_f4_f2_bounded(&input, 3, 5, limits(), deadline(), |event| {
                    assert!(!refused, "callback after refusal");
                    if event.stage == stage {
                        refused = true;
                        Err(())
                    } else {
                        Ok(())
                    }
                });
                assert!(refused);
                censored(&report, Stop::Observer);
                assert_eq!(
                    report.counters.attempted_events,
                    report.counters.acknowledged_events + 1
                );
            }
            let expired = Instant::now();
            let report = matrix_f4_f2_bounded(&input, 3, 5, limits(), expired, |_| {
                panic!("expired callback")
            });
            censored(&report, Stop::Deadline);
            let soon = Instant::now() + Duration::from_millis(20);
            let report = matrix_f4_f2_bounded(&input, 3, 5, limits(), soon, |_| {
                std::thread::sleep(Duration::from_millis(25));
                Ok(())
            });
            censored(&report, Stop::Deadline);
            assert!(report.counters.attempted_events <= 1);
            assert_eq!(
                report.counters.attempted_events,
                report.counters.acknowledged_events
            );
        }

        #[test]
        fn bounded_matrix_acknowledged_finish_after_deadline_is_censored() {
            let input = [polynomial(14), polynomial(11)];
            for engine in [Engine::F4Macaulay, Engine::F5KoszulFrobenius] {
                let expires = Instant::now() + Duration::from_secs(1);
                let mut last = None;
                let mut observer = |event: &Event| {
                    last = Some(event.stage);
                    if event.stage == Stage::Finish {
                        std::thread::sleep(
                            expires.saturating_duration_since(Instant::now())
                                + Duration::from_millis(1),
                        );
                    }
                    Ok(())
                };
                let report = match engine {
                    Engine::F4Macaulay => {
                        matrix_f4_f2_bounded(&input, 3, 5, limits(), expires, &mut observer)
                    }
                    Engine::F5KoszulFrobenius => {
                        crate::cryptanalysis::matrix_f5_f2::matrix_f5_f2_bounded(
                            &input,
                            3,
                            5,
                            limits(),
                            expires,
                            &mut observer,
                        )
                    }
                };
                // This must reach the actual terminal callback, not pass by
                // expiring at entry or an earlier phase on a stalled runner.
                assert_eq!(last, Some(Stage::Finish));
                censored(&report, Stop::Deadline);
                assert!(report.backend_invoked);
                assert!(report.counters.main_attempts > 0);
                assert!(report.counters.dynamic_layout_bytes > 0);
                assert_eq!(
                    report.counters.attempted_events,
                    report.counters.acknowledged_events
                );
            }
        }
    }
}

// ── Matrix-F4 over the Boolean ring ────────────────────────────────

/// All monomials of degree `≤ deg` over `n_vars` Boolean variables, as
/// masks.  (In the Boolean ring a monomial is a subset of variables.)
fn monomials_up_to(n_vars: usize, deg: u32) -> Vec<Mask> {
    let mut out: Vec<Mask> = vec![0];
    let mut level: Vec<Mask> = vec![0];
    for _ in 0..deg {
        let mut next = Vec::new();
        for &m in &level {
            let top = MASK_BITS as u32 - m.leading_zeros();
            for v in top..n_vars as u32 {
                next.push(m | bit(v));
            }
        }
        out.extend(next.iter().copied());
        level = next;
        if level.is_empty() {
            break;
        }
    }
    out
}

pub(crate) fn monomials_up_to_mask(variable_mask: Mask, degree: u32) -> Vec<Mask> {
    let variables: Vec<Mask> = (0..MASK_BITS as u32)
        .filter(|&v| variable_mask & bit(v) != 0)
        .map(bit)
        .collect();
    let mut out: Vec<Mask> = vec![0];
    let mut level: Vec<(Mask, usize)> = vec![(0, 0)];
    for _ in 0..degree {
        let mut next = Vec::new();
        for &(monomial, start) in &level {
            for (index, &variable) in variables.iter().enumerate().skip(start) {
                next.push((monomial | variable, index + 1));
            }
        }
        out.extend(next.iter().map(|(monomial, _)| *monomial));
        level = next;
        if level.is_empty() {
            break;
        }
    }
    // `bitop/v1`: the variable scan and one OR a multiplier generated
    bitop_tally::word_ops(64 + out.len() as u64);
    out
}

fn cached_monomials_up_to_mask(variable_mask: Mask, degree: u32) -> std::rc::Rc<[Mask]> {
    use std::cell::RefCell;
    use std::collections::HashMap;
    use std::rc::Rc;

    thread_local! {
        static CACHE: RefCell<HashMap<(Mask, u32), Rc<[Mask]>>> = RefCell::new(HashMap::new());
    }
    static DISABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    let disabled = *DISABLED
        .get_or_init(|| std::env::var("KIC_F4_DISABLE_SCHEDULE_CACHE").as_deref() == Ok("1"));
    let cacheable = degree <= 2 && !disabled;
    if !cacheable {
        return monomials_up_to_mask(variable_mask, degree).into();
    }
    CACHE.with(|cache| {
        let mut cache = cache.borrow_mut();
        if let Some(schedule) = cache.get(&(variable_mask, degree)) {
            return schedule.clone();
        }
        let schedule: Rc<[Mask]> = monomials_up_to_mask(variable_mask, degree).into();
        if cache.len() >= 128 {
            cache.clear();
        }
        cache.insert((variable_mask, degree), schedule.clone());
        schedule
    })
}

pub(crate) fn all_variable_mask(n_vars: usize) -> Mask {
    low_bits(n_vars)
}

/// Limits on one Macaulay matrix, so a too-large system degrades to
/// splitting instead of exhausting memory.
const MAX_F4_ROWS: usize = 20_000;
const MAX_F4_COLS: usize = 40_000;

/// Macaulay size caps, overridable for experiments through the
/// `F4_F2_MAX_ROWS` / `F4_F2_MAX_COLS` environment variables.
fn max_f4_rows() -> usize {
    if next_kernels() {
        static ROWS: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
        return *ROWS.get_or_init(read_max_f4_rows);
    }
    read_max_f4_rows()
}
fn read_max_f4_rows() -> usize {
    std::env::var("F4_F2_MAX_ROWS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(MAX_F4_ROWS)
}
fn max_f4_cols() -> usize {
    if next_kernels() {
        static COLS: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
        return *COLS.get_or_init(read_max_f4_cols);
    }
    read_max_f4_cols()
}
fn read_max_f4_cols() -> usize {
    std::env::var("F4_F2_MAX_COLS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(MAX_F4_COLS)
}

// ── Next kernels (`inherited-f4-next`) ─────────────────────────────
//
// The `inherited-f4-next` solver plug-in runs the inherited engine with
// this per-thread switch on.  Every place it is read chooses between two
// implementations of the *same* computation: the same Macaulay rows and
// column layout, the same eliminations in the same order, the same word
// XORs charged.  Only how the work is done changes — SIMD row XORs in the
// inherited basis's re-reduction, the specialisation's `bitop/v1` tally
// taken in the rewrite pass instead of a pre-pass over the same words,
// the Four Russians table buffer reused across pivot blocks (only each
// table's zero entry is cleared), the exact fused and streamed Macaulay
// builders that are off by default, and environment variables read once
// instead of per node.  So every verdict, solution, split and `ops` count
// is that of `inherited-f4`; the pinning tests check it.  Off, the engine
// is unchanged.  A parallel split (`KIC_SOLVE_PARALLEL_DEPTH`) runs its
// worker threads with the switch off: still exact, just the old kernels.

thread_local! {
    static NEXT_KERNELS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether the next kernels are switched on for this thread.
#[inline]
pub(crate) fn next_kernels() -> bool {
    NEXT_KERNELS.with(std::cell::Cell::get)
}

/// Run `f` with the next kernels switched `on` for this thread, restoring
/// the previous setting afterwards (also on unwind).
pub fn with_next_kernels<T>(on: bool, f: impl FnOnce() -> T) -> T {
    struct Restore(bool, Option<bool>);
    impl Drop for Restore {
        fn drop(&mut self) {
            NEXT_KERNELS.with(|c| c.set(self.0));
            crate::cryptanalysis::gf2_elim::set_reuse_table_thread(self.1);
        }
    }
    let previous = NEXT_KERNELS.with(|c| c.replace(on));
    let previous_reuse =
        crate::cryptanalysis::gf2_elim::set_reuse_table_thread(if on { Some(true) } else { None });
    let _restore = Restore(previous, previous_reuse);
    f()
}

// ── Batched rewrite (`inherited-f4-batched`) ──────────────────────
//
// Under the inherited engine every specialisation rewrites every kept row
// of every basis into the child's column layout at once (the eager
// rewrite).  Between two splits a node specialises several times — the
// split variable on entry, then each variable its tail forces — and a node
// that is refuted or reaches a leaf never reads most of its rows at all, so
// most of those rewrites are overwritten by the next one or never read.
// With this per-thread switch on, a specialisation leaves its kept rows in
// the layout they were last written in; a row is rewritten when something
// reads it (a pivot a displaced row reduces against, a tail row, a
// completion or closure step) and, at a split, every row still stale is
// rewritten once, through the composition of every step since it was last
// written, before the two children share the basis
// (`ReducedBasis::materialise_shared`).  Each such rewrite runs the eager
// kernel through the composed map and is charged exactly as the eager
// rewrite charges one row.  The rows are the same polynomials in the same
// order with the same pivots, so every reduction, tail, verdict, root and
// tree statistic is that of the default path; only the specialisation
// word count drops, by the rewrites no longer done.  Off by default.

thread_local! {
    static BATCHED_REWRITE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether the batched rewrite is switched on for this thread.
#[inline]
pub(crate) fn batched_rewrite() -> bool {
    BATCHED_REWRITE.with(std::cell::Cell::get)
}

/// Run `f` with the batched rewrite switched `on` for this thread,
/// restoring the previous setting afterwards (also on unwind).
pub fn with_batched_rewrite<T>(on: bool, f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            BATCHED_REWRITE.with(|c| c.set(self.0));
        }
    }
    let _restore = Restore(BATCHED_REWRITE.with(|c| c.replace(on)));
    f()
}

/// An environment switch that the next kernels read once per process and
/// the default path reads per call, as it always has.
fn env_is(
    var: &'static str,
    cache: &'static std::sync::OnceLock<Option<String>>,
) -> Option<String> {
    if next_kernels() {
        cache.get_or_init(|| std::env::var(var).ok()).clone()
    } else {
        std::env::var(var).ok()
    }
}

/// **Matrix-F4 step over `F_2`**: multiply every input polynomial by
/// every monomial that keeps the degree `≤ degree`, row-reduce the
/// resulting Macaulay matrix, and return the reduced rows as
/// polynomials.
///
/// This is F4's engine — Buchberger's S-pair reductions replaced by one
/// linear-algebra pass over all products at a bounded degree — without
/// the symbolic preprocessing that chooses a minimal row set.  Every
/// returned polynomial lies in the ideal generated by `polys` (it is an
/// `F_2`-combination of multiples of them), so a returned constant `1`
/// is a genuine certificate of infeasibility.
///
/// Returns `None` if the matrix would exceed the size limits.
pub fn matrix_f4_f2(polys: &[F2BoolPoly], n_vars: usize, degree: u32) -> Option<Vec<F2BoolPoly>> {
    matrix_f4_f2_counted(polys, n_vars, degree).map(|(rows, _)| rows)
}

/// As [`matrix_f4_f2`], but also returns the number of 64-bit word XORs
/// the row reduction performed.
///
/// The count exists so an F4 reduction can be priced in the same unit as
/// the other engines that solve these systems — notably
/// [`crate::cryptanalysis::crossbred`], whose preprocessing is the same
/// kind of elimination on the same kind of matrix.  It measures the
/// elimination only: building the matrix and reading the rows back out
/// are not counted, because they are linear in the matrix size and the
/// elimination is not.
pub fn matrix_f4_f2_counted(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
) -> Option<(Vec<F2BoolPoly>, u64)> {
    matrix_f4_f2_counted_impl(polys, n_vars, degree, false, RowCriterion::None)
}

/// As [`matrix_f4_f2_counted`], with the rows selected by `criterion`.
/// Under [`RowCriterion::F5`] the returned count includes the word XORs
/// the criterion spent, so the two variants are priced on the same
/// footing.
pub fn matrix_f4_f2_counted_with(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    criterion: RowCriterion,
) -> Option<(Vec<F2BoolPoly>, u64)> {
    matrix_f4_f2_counted_impl(polys, n_vars, degree, false, criterion)
}

/// Solver-specialized F4 step. The recursive solver only consumes rows that
/// refute the branch or force one variable, so avoid materializing every
/// nonlinear reduced row back into a polynomial. At 24 or more variables it
/// also multiplies only by variables still occurring in the specialised
/// system and computes only the linear-tail row-space intersection. A variable
/// absent from every generator cannot create a consequence without that
/// variable, so those omitted multiples do not change the decisive tail;
/// `KIC_F4_ACTIVE_MULTIPLIERS=0|1` overrides the multiplier schedule,
/// and exact support-verified column layouts are reused by active mask and
/// degree (`KIC_F4_DISABLE_LAYOUT_CACHE=1` disables that cache). Multiplier
/// schedules of degree at most two are cached per thread as well
/// (`KIC_F4_DISABLE_SCHEDULE_CACHE=1` disables them),
/// `KIC_F4_SOLVER_LINEAR_TAIL=0|1` overrides that selection and
/// `KIC_F4_FLAT_MATRIX=0|1` controls the contiguous solver matrix,
/// `KIC_F4_SOLVER_FULL_READBACK=1` restores the complete legacy readback.
pub(crate) fn matrix_f4_f2_solver_consequences(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    criterion: RowCriterion,
) -> Option<Vec<F2BoolPoly>> {
    matrix_f4_f2_counted_impl(polys, n_vars, degree, true, criterion).map(|(rows, _)| rows)
}

enum F4PackedMatrix {
    Nested(Vec<Vec<u64>>),
    Flat(FlatF2Matrix),
}

/// Explicit, identity-bound matrix implementation, leaving historical defaults
/// untouched. Baseline includes the three previously qualified GF2 switches;
/// Prepared/QuadraticTail retain the initial all-width scheduling for replay.
/// Adaptive variants keep cheap early degrees below sixteen variables.
/// The quadratic-tail variants additionally finish bounded recursive branches.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum MatrixRuntime {
    Baseline,
    Prepared,
    QuadraticTail,
    AdaptivePrepared,
    AdaptiveQuadraticTail,
}

thread_local! {
    static MATRIX_RUNTIME: std::cell::Cell<Option<MatrixRuntime>> = const { std::cell::Cell::new(None) };
}

impl MatrixRuntime {
    pub fn parse(value: &str) -> Result<Self, String> {
        match value {
            "baseline" => Ok(Self::Baseline),
            "prepared" => Ok(Self::Prepared),
            "quadratic-tail" => Ok(Self::QuadraticTail),
            "adaptive-prepared" => Ok(Self::AdaptivePrepared),
            "adaptive-quadratic-tail" => Ok(Self::AdaptiveQuadraticTail),
            _ => Err(format!(
                "unknown matrix runtime `{value}`; expected baseline, prepared, quadratic-tail, adaptive-prepared or adaptive-quadratic-tail"
            )),
        }
    }
}

fn prepared_matrix_runtime() -> bool {
    MATRIX_RUNTIME.with(|slot| {
        matches!(
            slot.get(),
            Some(
                MatrixRuntime::Prepared
                    | MatrixRuntime::QuadraticTail
                    | MatrixRuntime::AdaptivePrepared
                    | MatrixRuntime::AdaptiveQuadraticTail
            )
        )
    })
}

/// Run synchronously with an explicit policy, restoring both matrix and GF2
/// settings after nested calls or panics. No process-wide tuning mutation.
pub fn with_matrix_runtime<T>(policy: MatrixRuntime, work: impl FnOnce() -> T) -> T {
    struct Restore(Option<MatrixRuntime>);
    impl Drop for Restore {
        fn drop(&mut self) {
            MATRIX_RUNTIME.with(|slot| slot.set(self.0));
        }
    }
    let _restore = Restore(MATRIX_RUNTIME.with(|slot| slot.replace(Some(policy))));
    crate::cryptanalysis::gf2_elim::with_kernel_policy(
        crate::cryptanalysis::gf2_elim::KernelPolicy {
            single_write: true,
            vector_tables: true,
            serial_one_worker: std::env::var("RAYON_NUM_THREADS").as_deref() == Ok("1"),
        },
        work,
    )
}

impl F4PackedMatrix {
    fn rows(&self) -> usize {
        match self {
            Self::Nested(matrix) => matrix.len(),
            Self::Flat(matrix) => matrix.rows,
        }
    }
}

fn matrix_f4_f2_counted_impl(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    decisive_only: bool,
    criterion: RowCriterion,
) -> Option<(Vec<F2BoolPoly>, u64)> {
    if polys.is_empty() {
        return Some((Vec::new(), 0));
    }
    let t_build = std::time::Instant::now();
    let active_multipliers = decisive_only
        && (prepared_matrix_runtime()
            || match std::env::var("KIC_F4_ACTIVE_MULTIPLIERS").as_deref() {
                Ok("1") => true,
                Ok("0") => false,
                _ => n_vars >= 24,
            });
    let multiplier_mask = if active_multipliers {
        occurring_vars(polys)
    } else {
        all_variable_mask(n_vars)
    };
    let reuse_layout =
        active_multipliers && std::env::var("KIC_F4_DISABLE_LAYOUT_CACHE").as_deref() != Ok("1");
    // At this width the solver spends more on clearing nonlinear pivots above
    // their blocks than on the useful row-space intersection. Keep the small
    // systems on the historical full RREF path and expose both sides for
    // retained controls.
    let use_linear_tail = decisive_only
        && (prepared_matrix_runtime()
            || match std::env::var("KIC_F4_SOLVER_LINEAR_TAIL").as_deref() {
                Ok("1") => true,
                Ok("0") => false,
                _ => n_vars >= 24,
            });
    let use_flat = use_linear_tail
        && (prepared_matrix_runtime()
            || match std::env::var("KIC_F4_FLAT_MATRIX").as_deref() {
                Ok("1") => true,
                Ok("0") => false,
                _ => n_vars >= 24,
            });
    let built = if use_flat {
        build_macaulay_flat_with_multiplier_mask(
            polys,
            n_vars,
            degree,
            multiplier_mask,
            reuse_layout,
            criterion,
        )
        .map(|b| {
            (
                b.columns,
                F4PackedMatrix::Flat(b.matrix),
                b.rows_pruned,
                b.criterion_word_ops,
            )
        })
    } else {
        build_macaulay_with_multiplier_mask(
            polys,
            n_vars,
            degree,
            multiplier_mask,
            reuse_layout,
            criterion,
        )
        .map(|b| {
            (
                b.columns,
                F4PackedMatrix::Nested(b.matrix),
                b.rows_pruned,
                b.criterion_word_ops,
            )
        })
    };
    let build_ns = t_build.elapsed().as_nanos();
    let (cols, mut matrix, rows_pruned, criterion_word_ops) = match built {
        Some(b) => b,
        None => {
            f4_profile_add(|p| {
                p.oversize += 1;
                p.build_ns += build_ns;
            });
            return None;
        }
    };
    if matrix.rows() == 0 {
        f4_profile_add(|p| {
            p.calls += 1;
            p.build_ns += build_ns;
            p.rows_pruned += rows_pruned;
            p.criterion_word_ops += criterion_word_ops;
            p.word_ops += criterion_word_ops;
        });
        charge_word_ops(criterion_word_ops);
        return Some((Vec::new(), criterion_word_ops));
    }
    // The criterion's echelons are elimination work in the same unit; the
    // step is priced as a whole, so they enter the count before the
    // reduction's own XORs.
    let mut word_ops = criterion_word_ops;
    let t_reduce = std::time::Instant::now();
    let mut linear_tail = None;
    let rank = if use_linear_tail {
        let low_start = cols
            .iter()
            .position(|mask| mask.count_ones() <= 1)
            .unwrap_or(cols.len());
        let (low, low_rank) = match &mut matrix {
            F4PackedMatrix::Nested(matrix) => {
                f4_solver_linear_tail(matrix, cols.len(), low_start, &mut word_ops)
            }
            F4PackedMatrix::Flat(matrix) => {
                f4_solver_linear_tail_flat(matrix, cols.len(), low_start, &mut word_ops)
            }
        };
        linear_tail = Some((low, low_rank, low_start));
        0
    } else {
        let F4PackedMatrix::Nested(matrix) = &mut matrix else {
            unreachable!("flat matrices are selected only for the linear-tail solver")
        };
        rref_f2_counted(matrix, cols.len(), &mut word_ops)
    };
    let reduce_ns = t_reduce.elapsed().as_nanos();
    charge_word_ops(word_ops);

    let n_vars_out = polys[0].n_vars;
    let t_read = std::time::Instant::now();
    let mut out = Vec::with_capacity(if decisive_only { n_vars + 1 } else { rank });
    // `bitop/v1` read-back: one test a word scanned, one extraction a set
    // bit, and the decisiveness test of each polynomial read, one a term
    let mut tally = bitop_tally::Pending::default();
    if let Some((low, low_rank, low_start)) = linear_tail {
        for row in low.iter().take(low_rank) {
            tally.word_ops +=
                row.len() as u64 + 2 * row.iter().map(|w| u64::from(w.count_ones())).sum::<u64>();
            let mut monos = Vec::new();
            for (word_index, &packed) in row.iter().enumerate() {
                let mut bits = packed;
                while bits != 0 {
                    let bit = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let column = low_start + word_index * 64 + bit;
                    debug_assert!(column < cols.len());
                    monos.push(F2BoolMono::from_mask(cols[column]));
                }
            }
            let poly = poly_from_column_order(monos, n_vars_out);
            if is_constant_one(&poly) || forced_assignment(&poly).is_some() {
                out.push(poly);
            }
        }
    } else {
        let F4PackedMatrix::Nested(matrix) = &matrix else {
            unreachable!("flat solver matrices always return a linear tail")
        };
        for row in matrix.iter().take(rank) {
            if decisive_only {
                let mut monos = Vec::with_capacity(3);
                'words: for (word_index, &packed) in row.iter().enumerate() {
                    tally.word_ops += 1;
                    let mut bits = packed;
                    while bits != 0 {
                        tally.word_ops += 2;
                        let c = word_index * 64 + bits.trailing_zeros() as usize;
                        debug_assert!(c < cols.len());
                        monos.push(F2BoolMono::from_mask(cols[c]));
                        if monos.len() > 2 {
                            break 'words;
                        }
                        bits &= bits - 1;
                    }
                }
                if monos.len() <= 2 {
                    let poly = poly_from_column_order(monos, n_vars_out);
                    if is_constant_one(&poly) || forced_assignment(&poly).is_some() {
                        out.push(poly);
                    }
                }
            } else {
                let monos = row_monos(row, &cols);
                if !monos.is_empty() {
                    out.push(poly_from_column_order(monos, n_vars_out));
                }
            }
        }
    }
    let readback_ns = t_read.elapsed().as_nanos();
    let matrix_rows = matrix.rows() as u64;
    f4_profile_add(|p| {
        p.calls += 1;
        p.build_ns += build_ns;
        p.reduce_ns += reduce_ns;
        p.readback_ns += readback_ns;
        p.rows += matrix_rows;
        p.cols += cols.len() as u64;
        p.word_ops += word_ops;
        p.rows_pruned += rows_pruned;
        p.criterion_word_ops += criterion_word_ops;
    });
    Some((out, word_ops))
}

/// Echelonise only the high-degree columns and return the fully reduced
/// linear/constant tail. The tail is exactly the intersection of the row
/// space with those low columns; high pivot rows cannot contribute a vector
/// supported wholly in the tail because their leading columns are distinct.
fn f4_solver_linear_tail(
    matrix: &mut [Vec<u64>],
    n_cols: usize,
    low_start: usize,
    word_ops: &mut u64,
) -> (Vec<Vec<u64>>, usize) {
    let words = n_cols.div_ceil(64);
    let mut pivot_row = 0usize;
    for column in 0..low_start {
        f4_echelon_column(matrix, &mut pivot_row, column, words, word_ops);
        if pivot_row == matrix.len() {
            break;
        }
    }

    f4_linear_tail_from_echelon(matrix, pivot_row, n_cols, low_start, word_ops)
}

fn f4_solver_linear_tail_flat(
    matrix: &mut FlatF2Matrix,
    n_cols: usize,
    low_start: usize,
    word_ops: &mut u64,
) -> (Vec<Vec<u64>>, usize) {
    let words = matrix.words;
    let mut pivot_row = 0usize;
    // bit tests of the pivot searches and of the rows below each pivot,
    // the words of each swap: charged once at the end
    let mut aux = 0u64;
    for column in 0..low_start {
        let (word, bit) = (column / 64, 1u64 << (column % 64));
        let Some(pivot) =
            (pivot_row..matrix.rows).find(|&row| matrix.data[row * words + word] & bit != 0)
        else {
            aux += (matrix.rows - pivot_row) as u64;
            continue;
        };
        aux += (pivot - pivot_row + 1 + matrix.rows - pivot_row - 1) as u64;
        if pivot != pivot_row {
            aux += words as u64;
            for index in 0..words {
                matrix
                    .data
                    .swap(pivot_row * words + index, pivot * words + index);
            }
        }
        let split = (pivot_row + 1) * words;
        let (head, tail) = matrix.data.split_at_mut(split);
        let pivot = &head[pivot_row * words..(pivot_row + 1) * words];
        for row in tail.chunks_exact_mut(words) {
            if row[word] & bit != 0 {
                for (target, &source) in row[word..].iter_mut().zip(&pivot[word..]) {
                    *target ^= source;
                }
                *word_ops += (words - word) as u64;
            }
        }
        pivot_row += 1;
        if pivot_row == matrix.rows {
            break;
        }
    }

    let low_width = n_cols - low_start;
    let low_words = low_width.div_ceil(64).max(1);
    aux += ((matrix.rows - pivot_row) * (2 * low_words + low_width)) as u64;
    bitop_tally::word_ops(aux);
    let mut low = Vec::with_capacity(matrix.rows - pivot_row);
    for source in matrix.data[pivot_row * words..].chunks_exact(words) {
        let mut row = vec![0u64; low_words];
        for column in low_start..n_cols {
            if source[column / 64] & (1u64 << (column % 64)) != 0 {
                let target = column - low_start;
                row[target / 64] |= 1u64 << (target % 64);
            }
        }
        if row.iter().any(|&word| word != 0) {
            low.push(row);
        }
    }
    let rank = rref_f2_counted(&mut low, low_width, word_ops);
    (low, rank)
}

// No caller since the #1587 merge dropped it; kept for re-wiring.
#[allow(dead_code)]
fn rref_f2_full(matrix: &mut [Vec<u64>], n_cols: usize) -> usize {
    let words = n_cols.div_ceil(64);
    let mut pivot_row = 0usize;
    for c in 0..n_cols {
        let (w, bit) = (c / 64, 1u64 << (c % 64));
        let piv = (pivot_row..matrix.len()).find(|&r| matrix[r][w] & bit != 0);
        let piv = match piv {
            Some(p) => p,
            None => continue,
        };
        matrix.swap(pivot_row, piv);
        for r in 0..matrix.len() {
            if r != pivot_row && matrix[r][w] & bit != 0 {
                for k in 0..words {
                    matrix[r][k] ^= matrix[pivot_row][k];
                }
            }
        }
        pivot_row += 1;
        if pivot_row == matrix.len() {
            break;
        }
    }
    pivot_row
}

/// Active-suffix Gauss-Jordan kernel. Every eligible pivot row is zero before
/// the pivot word, so those words do not need to be XORed.
#[cfg(test)]
fn rref_f2_suffix(matrix: &mut [Vec<u64>], n_cols: usize) -> usize {
    let words = n_cols.div_ceil(64);
    let mut pivot_row = 0usize;
    for c in 0..n_cols {
        let (w, bit) = (c / 64, 1u64 << (c % 64));
        let piv = (pivot_row..matrix.len()).find(|&r| matrix[r][w] & bit != 0);
        let piv = match piv {
            Some(p) => p,
            None => continue,
        };
        matrix.swap(pivot_row, piv);
        // Every row still eligible for this pivot is zero in every earlier
        // column: pivot columns were eliminated globally, and a non-pivot
        // column was scanned only after proving the remaining rows zero there.
        // Clone the pivot once so the hot XOR loop is alias-free and can be
        // vectorised; touching only the active suffix avoids roughly half the
        // word operations on the dense degree-3 Koblitz matrices.
        let pivot = matrix[pivot_row].clone();
        for r in 0..matrix.len() {
            if r != pivot_row && matrix[r][w] & bit != 0 {
                for (target, source) in matrix[r][w..words].iter_mut().zip(&pivot[w..words]) {
                    *target ^= *source;
                }
            }
        }
        pivot_row += 1;
        if pivot_row == matrix.len() {
            break;
        }
    }
    pivot_row
}

/// Method of Four Russians elimination over `F_2`. Up to eight pivot rows are
/// reduced as one block; all combinations of those rows are materialized once,
/// then each non-pivot row clears the whole block with a single suffix XOR.
#[cfg(test)]
fn rref_f2_m4ri(matrix: &mut [Vec<u64>], n_cols: usize) -> usize {
    let block_width = std::env::var("KIC_F4_M4RI_BLOCK")
        .ok()
        .and_then(|value| value.parse::<usize>().ok())
        .unwrap_or(6)
        .clamp(2, 10);
    let words = n_cols.div_ceil(64);
    let rows = matrix.len();
    let mut pivot_row = 0usize;
    let mut column = 0usize;
    while pivot_row < rows && column < n_cols {
        let block_start = pivot_row;
        let mut pivot_columns = Vec::with_capacity(block_width);
        let mut block_pivots: Vec<Vec<u64>> = Vec::with_capacity(block_width);
        while pivot_columns.len() < block_width && pivot_row < rows && column < n_cols {
            let next_pivot = block_start + pivot_columns.len();
            let (word, bit) = (column / 64, 1u64 << (column % 64));
            let mut found = None;
            for row in next_pivot..rows {
                // Bring this candidate into echelon form with respect to the
                // pivots already selected in the current block.
                for (index, &pivot_column) in pivot_columns.iter().enumerate() {
                    let (pivot_word, pivot_bit) = (pivot_column / 64, 1u64 << (pivot_column % 64));
                    if matrix[row][pivot_word] & pivot_bit != 0 {
                        for (target, source) in matrix[row][pivot_word..words]
                            .iter_mut()
                            .zip(&block_pivots[index][pivot_word..words])
                        {
                            *target ^= *source;
                        }
                    }
                }
                if matrix[row][word] & bit != 0 {
                    found = Some(row);
                    break;
                }
            }
            if let Some(found) = found {
                matrix.swap(next_pivot, found);
                let pivot = matrix[next_pivot].clone();
                // Make the already selected pivot rows zero in this new pivot
                // column, so the block columns form an identity matrix.
                for previous in block_start..next_pivot {
                    if matrix[previous][word] & bit != 0 {
                        let block_index = previous - block_start;
                        for (target, source) in matrix[previous][word..words]
                            .iter_mut()
                            .zip(&pivot[word..words])
                        {
                            *target ^= *source;
                        }
                        for (target, source) in block_pivots[block_index][word..words]
                            .iter_mut()
                            .zip(&pivot[word..words])
                        {
                            *target ^= *source;
                        }
                    }
                }
                pivot_columns.push(column);
                block_pivots.push(pivot);
            }
            column += 1;
        }
        if pivot_columns.is_empty() {
            break;
        }

        let block_rows = pivot_columns.len();
        let first_word = pivot_columns[0] / 64;
        let combinations = 1usize << block_rows;
        let suffix_words = words - first_word;
        let mut table = vec![0u64; combinations * suffix_words];
        for mask in 1..combinations {
            let bit = mask.trailing_zeros() as usize;
            let previous = mask & (mask - 1);
            let pivot = &block_pivots[bit][first_word..words];
            let target_offset = mask * suffix_words;
            let source_offset = previous * suffix_words;
            for index in 0..suffix_words {
                table[target_offset + index] = table[source_offset + index] ^ pivot[index];
            }
        }

        for row in 0..rows {
            if (block_start..block_start + block_rows).contains(&row) {
                continue;
            }
            let mut pattern = 0usize;
            for (index, &pivot_column) in pivot_columns.iter().enumerate() {
                if matrix[row][pivot_column / 64] & (1u64 << (pivot_column % 64)) != 0 {
                    pattern |= 1usize << index;
                }
            }
            if pattern != 0 {
                let table_offset = pattern * suffix_words;
                for (target, source) in matrix[row][first_word..words]
                    .iter_mut()
                    .zip(&table[table_offset..table_offset + suffix_words])
                {
                    *target ^= *source;
                }
            }
        }
        pivot_row += block_rows;
    }
    pivot_row
}

fn f4_echelon_column(
    matrix: &mut [Vec<u64>],
    pivot_row: &mut usize,
    column: usize,
    words: usize,
    word_ops: &mut u64,
) -> bool {
    let (word, bit) = (column / 64, 1u64 << (column % 64));
    let Some(pivot) = (*pivot_row..matrix.len()).find(|&row| matrix[row][word] & bit != 0) else {
        // the pivot search tested every remaining row
        bitop_tally::word_ops((matrix.len() - *pivot_row) as u64);
        return false;
    };
    // the rows the pivot search tested, the swap, and one bit test of
    // every row below the pivot
    bitop_tally::word_ops((pivot - *pivot_row + 2 + matrix.len() - *pivot_row - 1) as u64);
    matrix.swap(*pivot_row, pivot);
    let (head, tail) = matrix.split_at_mut(*pivot_row + 1);
    let pivot = &head[*pivot_row];
    for row in tail {
        if row[word] & bit != 0 {
            for (target, &source) in row[word..words].iter_mut().zip(&pivot[word..words]) {
                *target ^= source;
            }
            *word_ops += (words - word) as u64;
        }
    }
    *pivot_row += 1;
    true
}

fn f4_linear_tail_from_echelon(
    matrix: &[Vec<u64>],
    pivot_row: usize,
    n_cols: usize,
    low_start: usize,
    word_ops: &mut u64,
) -> (Vec<Vec<u64>>, usize) {
    let low_width = n_cols - low_start;
    let low_words = low_width.div_ceil(64).max(1);
    let mut low = Vec::with_capacity(matrix.len() - pivot_row);
    // per remaining row: the zeroed tail row, one bit test a tail column,
    // and the non-zero test of the result
    bitop_tally::word_ops(((matrix.len() - pivot_row) * (2 * low_words + low_width)) as u64);
    for source in &matrix[pivot_row..] {
        let mut row = vec![0u64; low_words];
        for column in low_start..n_cols {
            if source[column / 64] & (1u64 << (column % 64)) != 0 {
                let target = column - low_start;
                row[target / 64] |= 1u64 << (target % 64);
            }
        }
        if row.iter().any(|&word| word != 0) {
            low.push(row);
        }
    }
    let rank = rref_f2_counted(&mut low, low_width, word_ops);
    (low, rank)
}

// ── F4 stage profile ───────────────────────────────────────────────

/// Where the time and the work inside the F4 stage actually go.
///
/// Counters are process-wide and cumulative since the last
/// [`f4_profile_reset`], so a profile covers a parallel run (`ic run
/// --batch N` decomposes on several threads) and not just the thread
/// that asks for it.  A caller that wants a scoped measurement resets
/// first and reads after, with no solving in between.
///
/// The stage is three phases — building the Macaulay matrix, reducing
/// it, and reading the reduced rows back as polynomials — and only the
/// middle one is counted by `word_ops`.  Optimising the stage without
/// knowing the split between them is how a round spends itself on the
/// phase that was never the cost, so the split is measured rather than
/// assumed.  The cost is one relaxed atomic add per nonzero counter per
/// F4 call, plus three `Instant::now()` pairs, all far below the call.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct F4Profile {
    /// Calls to [`matrix_f4_f2_counted`] that built a matrix.
    pub calls: u64,
    /// Calls that returned `None` because the matrix exceeded the caps.
    pub oversize: u64,
    /// Nanoseconds in [`build_macaulay`].
    pub build_ns: u128,
    /// Nanoseconds in the row reduction.
    pub reduce_ns: u128,
    /// Nanoseconds turning reduced rows back into polynomials.
    pub readback_ns: u128,
    /// Rows summed over all calls.
    pub rows: u64,
    /// Columns summed over all calls.
    pub cols: u64,
    /// 64-bit word XORs performed by the reductions — including, under
    /// [`RowCriterion::F5`], the XORs the criterion's lower-degree
    /// echelons performed (`criterion_word_ops`), so this is the step's
    /// whole elimination cost whichever criterion selected the rows.
    pub word_ops: u64,
    /// Rows (multipliers) the F5 criterion removed before building.
    /// Zero under [`RowCriterion::None`].
    #[serde(default)]
    pub rows_pruned: u64,
    /// Word XORs spent evaluating the F5 criterion; a component of
    /// `word_ops`, broken out so the criterion's own cost is visible.
    #[serde(default)]
    pub criterion_word_ops: u64,
    /// Word reads and writes performed by [`SolverEngine::InheritedF4`]'s
    /// specialisations; a component of `word_ops`, broken out because it
    /// is the part of that engine's cost the from-scratch path never pays.
    #[serde(default)]
    pub specialise_word_ops: u64,
}

mod f4_counters {
    use std::sync::atomic::AtomicU64;
    pub(super) static CALLS: AtomicU64 = AtomicU64::new(0);
    pub(super) static OVERSIZE: AtomicU64 = AtomicU64::new(0);
    pub(super) static BUILD_NS: AtomicU64 = AtomicU64::new(0);
    pub(super) static REDUCE_NS: AtomicU64 = AtomicU64::new(0);
    pub(super) static READBACK_NS: AtomicU64 = AtomicU64::new(0);
    pub(super) static ROWS: AtomicU64 = AtomicU64::new(0);
    pub(super) static COLS: AtomicU64 = AtomicU64::new(0);
    pub(super) static WORD_OPS: AtomicU64 = AtomicU64::new(0);
    pub(super) static ROWS_PRUNED: AtomicU64 = AtomicU64::new(0);
    pub(super) static CRITERION_WORD_OPS: AtomicU64 = AtomicU64::new(0);
    pub(super) static SPECIALISE_WORD_OPS: AtomicU64 = AtomicU64::new(0);

    pub(super) fn all() -> [&'static AtomicU64; 11] {
        [
            &CALLS,
            &OVERSIZE,
            &BUILD_NS,
            &REDUCE_NS,
            &READBACK_NS,
            &ROWS,
            &COLS,
            &WORD_OPS,
            &ROWS_PRUNED,
            &CRITERION_WORD_OPS,
            &SPECIALISE_WORD_OPS,
        ]
    }
}

/// The F4 stage profile since the last [`f4_profile_reset`].
pub fn f4_profile() -> F4Profile {
    use std::sync::atomic::Ordering::Relaxed;
    F4Profile {
        calls: f4_counters::CALLS.load(Relaxed),
        oversize: f4_counters::OVERSIZE.load(Relaxed),
        build_ns: f4_counters::BUILD_NS.load(Relaxed) as u128,
        reduce_ns: f4_counters::REDUCE_NS.load(Relaxed) as u128,
        readback_ns: f4_counters::READBACK_NS.load(Relaxed) as u128,
        rows: f4_counters::ROWS.load(Relaxed),
        cols: f4_counters::COLS.load(Relaxed),
        word_ops: f4_counters::WORD_OPS.load(Relaxed),
        rows_pruned: f4_counters::ROWS_PRUNED.load(Relaxed),
        criterion_word_ops: f4_counters::CRITERION_WORD_OPS.load(Relaxed),
        specialise_word_ops: f4_counters::SPECIALISE_WORD_OPS.load(Relaxed),
    }
}

/// Clear the F4 stage profile.  Not synchronised against concurrent
/// solving: reset before the work, read after it.
pub fn f4_profile_reset() {
    for counter in f4_counters::all() {
        counter.store(0, std::sync::atomic::Ordering::Relaxed);
    }
}

fn f4_profile_add(f: impl FnOnce(&mut F4Profile)) {
    use std::sync::atomic::Ordering::Relaxed;
    let mut delta = F4Profile::default();
    f(&mut delta);
    let pairs: [(&std::sync::atomic::AtomicU64, u64); 11] = [
        (&f4_counters::CALLS, delta.calls),
        (&f4_counters::OVERSIZE, delta.oversize),
        (&f4_counters::BUILD_NS, delta.build_ns as u64),
        (&f4_counters::REDUCE_NS, delta.reduce_ns as u64),
        (&f4_counters::READBACK_NS, delta.readback_ns as u64),
        (&f4_counters::ROWS, delta.rows),
        (&f4_counters::COLS, delta.cols),
        (&f4_counters::WORD_OPS, delta.word_ops),
        (&f4_counters::ROWS_PRUNED, delta.rows_pruned),
        (&f4_counters::CRITERION_WORD_OPS, delta.criterion_word_ops),
        (&f4_counters::SPECIALISE_WORD_OPS, delta.specialise_word_ops),
    ];
    for (counter, delta) in pairs {
        if delta != 0 {
            counter.fetch_add(delta, Relaxed);
        }
    }
}

/// The Macaulay rows of `polys` at `degree`, as monomial masks: every
/// product `p · m` with `deg(p·m) ≤ degree`, each row the set of
/// monomials occurring in it.  Columns are not assigned here — see
/// [`macaulay_columns`].  `None` if the row count would exceed the size
/// limits.
///
/// Shared by the dense [`build_macaulay`] and the sparse
/// [`build_macaulay_sparse`] so the two cannot drift: any difference
/// between the dense and sparse solving-degree paths would otherwise be
/// indistinguishable from a difference in the matrix they were handed.
pub(crate) fn macaulay_rows_monos(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
) -> Option<Vec<Vec<Mask>>> {
    macaulay_rows_monos_with_mask(polys, n_vars, degree, all_variable_mask(n_vars), None)
}

/// The Macaulay rows at `degree` with the F5 criterion applied: every
/// product `t · f_i` the criterion does not prune.  The row space is the
/// same as [`macaulay_rows_monos`]'s; see
/// [`crate::cryptanalysis::matrix_f5_f2`] for the argument.
pub(crate) fn f5_rows_monos_with_mask(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    criterion: &F5Criterion,
) -> Option<Vec<Vec<Mask>>> {
    macaulay_rows_monos_with_mask(polys, n_vars, degree, multiplier_mask, Some(criterion))
}

/// Pack monomial rows as bit-rows over `cols` (descending monomial order).
pub(crate) fn pack_rows(rows_monos: &[Vec<Mask>], cols: &[Mask]) -> Vec<Vec<u64>> {
    let words = cols.len().div_ceil(64).max(1);
    // `bitop/v1`: a zeroed row each, an OR and a lookup a monomial (charged
    // here, whichever threads pack)
    let nonzeros: u64 = rows_monos.iter().map(|r| r.len() as u64).sum();
    bitop_tally::word_ops(rows_monos.len() as u64 * words as u64 + nonzeros);
    if std::env::var("KIC_F4_HASH_COLUMN_INDEX").as_deref() != Ok("1") {
        if let Some(index) = F4ColumnIndex::dense_table(cols) {
            bitop_tally::word_ops(nonzeros);
            return pack_rows_with_lookup(rows_monos, words, |monomial| {
                let mask = usize::try_from(*monomial).expect("monomial exceeds dense column range");
                let column = index[mask];
                assert_ne!(column, u16::MAX, "monomial missing from column layout");
                usize::from(column)
            });
        }
    }
    bitop_tally::hash_probes(cols.len() as u64 + nonzeros);
    let index: crate::cryptanalysis::fx_hash::MaskMap<usize> =
        cols.iter().enumerate().map(|(i, m)| (*m, i)).collect();
    pack_rows_with_lookup(rows_monos, words, |monomial| index[monomial])
}

// Choose the representation before packing. Separate monomorphisations avoid
// an enum branch for every term on the sparse/high-bit hash fallback.
fn pack_rows_with_lookup(
    rows_monos: &[Vec<Mask>],
    words: usize,
    lookup: impl Fn(&Mask) -> usize + Sync,
) -> Vec<Vec<u64>> {
    let pack = |monos: &Vec<Mask>| {
        let mut row = vec![0u64; words];
        for m in monos {
            let c = lookup(m);
            row[c / 64] |= 1u64 << (c % 64);
        }
        row
    };
    if rows_monos.len() * words >= M4RI_PARALLEL_WORDS {
        use rayon::prelude::*;
        rows_monos.par_iter().map(pack).collect()
    } else {
        rows_monos.iter().map(pack).collect()
    }
}

// No caller since the #1587 merge dropped it; kept for re-wiring.
#[allow(dead_code)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SplitHeuristic {
    Lowest,
    MaxOccurrence,
    MaxNonlinearOccurrence,
}

#[allow(dead_code)]
fn choose_split_variable(
    system: &[F2BoolPoly],
    assignment: &[Option<bool>],
    heuristic: SplitHeuristic,
) -> Option<usize> {
    if heuristic == SplitHeuristic::Lowest {
        return assignment.iter().position(|value| value.is_none());
    }
    let mut scores = vec![0u64; assignment.len()];
    for polynomial in system {
        for term in &polynomial.terms {
            let degree = term.mask.count_ones() as u64;
            if heuristic == SplitHeuristic::MaxNonlinearOccurrence && degree < 2 {
                continue;
            }
            let weight = if heuristic == SplitHeuristic::MaxNonlinearOccurrence {
                degree - 1
            } else {
                1
            };
            let mut variables = term.mask;
            while variables != 0 {
                let variable = variables.trailing_zeros() as usize;
                variables &= variables - 1;
                if assignment[variable].is_none() {
                    scores[variable] += weight;
                }
            }
        }
    }
    assignment
        .iter()
        .enumerate()
        .filter(|(_, value)| value.is_none())
        .max_by_key(|(variable, _)| (scores[*variable], std::cmp::Reverse(*variable)))
        .map(|(variable, _)| variable)
}

/// Evaluate every equation on the whole cube of `free_variables`. The ANF
/// coefficient vector is converted to a truth table by the subset zeta
/// transform: `f(x) = XOR_{m subset x} a_m`. Returned entries are true exactly
/// for assignments satisfying all equations.
#[allow(dead_code)]
fn tail_zero_assignments(
    equations: &[F2BoolPoly],
    assignment: &[Option<bool>],
    free_variables: &[usize],
) -> Vec<bool> {
    let count = 1usize << free_variables.len();
    let mut valid = vec![true; count];
    let mut false_mask: Mask = 0;
    let mut true_mask: Mask = 0;
    let mut free_mask: Mask = 0;
    let mut local_index = [u8::MAX; MASK_BITS];
    for (variable, value) in assignment.iter().enumerate() {
        if *value == Some(false) {
            false_mask |= bit(variable as u32);
        } else if *value == Some(true) {
            true_mask |= bit(variable as u32);
        }
    }
    for (local, &variable) in free_variables.iter().enumerate() {
        free_mask |= bit(variable as u32);
        local_index[variable] = local as u8;
    }
    let mut values = vec![false; count];
    for equation in equations {
        values.fill(false);
        for term in &equation.terms {
            if term.mask & false_mask != 0 {
                continue;
            }
            let mut remaining = term.mask & free_mask;
            debug_assert_eq!(term.mask & !(free_mask | false_mask | true_mask), 0);
            let mut local_monomial = 0usize;
            while remaining != 0 {
                let variable = remaining.trailing_zeros() as usize;
                remaining &= remaining - 1;
                local_monomial |= 1usize << local_index[variable];
            }
            values[local_monomial] ^= true;
        }
        for bit in 0..free_variables.len() {
            for point in 0..count {
                if point & (1usize << bit) != 0 {
                    values[point] ^= values[point ^ (1usize << bit)];
                }
            }
        }
        for point in 0..count {
            valid[point] &= !values[point];
        }
        if valid.iter().all(|value| !*value) {
            break;
        }
    }
    valid
}

pub(crate) fn macaulay_rows_monos_with_mask(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    criterion: Option<&F5Criterion>,
) -> Option<Vec<Vec<Mask>>> {
    let mut rows_monos: Vec<Vec<Mask>> = Vec::new();
    visit_macaulay_rows(polys, n_vars, degree, multiplier_mask, criterion, |row| {
        rows_monos.push(row.to_vec())
    })?;
    Some(rows_monos)
}

/// The number of rows [`macaulay_rows_monos`] would return, without
/// materialising them: `None` exactly when it would be `None`.
pub(crate) fn macaulay_row_count(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
) -> Option<usize> {
    visit_macaulay_rows(
        polys,
        n_vars,
        degree,
        all_variable_mask(n_vars),
        None,
        |_| {},
    )
}

/// The rows of the degree-`degree` Macaulay matrix and how many of them
/// the F5 criterion keeps ([`build_macaulay_sparse_f5`]), counted without
/// materialising either.
pub(crate) fn f5_row_counts(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
) -> Option<(usize, usize)> {
    let mask = all_variable_mask(n_vars);
    let criterion = F5Criterion::new(polys, n_vars, degree, mask);
    let kept = visit_macaulay_rows(polys, n_vars, degree, mask, Some(&criterion), |_| {})?;
    Some((macaulay_row_count(polys, n_vars, degree)?, kept))
}

/// Build the F5-surviving rows while counting all nonempty F4 rows in the
/// same product traversal. F5's report needs the latter count even for rows
/// pruned by its criterion.
pub(crate) fn f5_rows_monos_with_f4_count(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    criterion: &F5Criterion,
) -> Option<(usize, Vec<Vec<Mask>>)> {
    let mut rows_monos = Vec::new();
    let (_, full_count) = visit_macaulay_rows_counted::<true>(
        polys,
        n_vars,
        degree,
        multiplier_mask,
        Some(criterion),
        max_f4_rows(),
        |row| rows_monos.push(row.to_vec()),
    )?;
    Some((full_count, rows_monos))
}

/// Pack F5 rows in one product traversal when the full degree-bounded
/// column universe occurs. Products are XORed directly into bit rows, so
/// collisions cancel without sorting. Sparse systems fall back to the
/// ordinary builder to preserve its exact column list and matrix shape.
pub(crate) fn f5_rows_packed_full_columns(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    criterion: &F5Criterion,
) -> Option<(usize, Vec<Mask>, Vec<Vec<u64>>)> {
    const MAX_DIRECT_VARS: usize = 24;
    const MAX_DIRECT_DEGREE: usize = 4;
    if n_vars > MAX_DIRECT_VARS
        || degree as usize > MAX_DIRECT_DEGREE
        || occurring_vars(polys) & !all_variable_mask(n_vars) != 0
    {
        return None;
    }

    // Pascal's triangle gives the colex rank of a mask within its degree:
    // sum C(bit_position_j, j), with j numbered from one. DegRevLex uses
    // ascending masks within each descending degree block.
    let mut choose = [[0usize; MAX_DIRECT_DEGREE + 1]; MAX_DIRECT_VARS + 1];
    for n in 0..=n_vars {
        choose[n][0] = 1;
        for k in 1..=MAX_DIRECT_DEGREE.min(n) {
            choose[n][k] = if n == 0 {
                0
            } else {
                choose[n - 1][k - 1] + choose[n - 1][k]
            };
        }
    }
    let mut offsets = [0usize; MAX_DIRECT_DEGREE + 1];
    let mut full_cols = 0usize;
    for d in (0..=degree as usize).rev() {
        offsets[d] = full_cols;
        full_cols += choose[n_vars][d];
    }
    if full_cols == 0 || full_cols > max_f4_cols() {
        return None;
    }
    let words = full_cols.div_ceil(64);
    let row_cap = max_f4_rows();
    let mut matrix = Vec::new();
    let mut full_count = 0usize;
    let mut schedules: Vec<Option<Vec<Mask>>> = vec![None; degree as usize + 1];
    for (i, p) in polys.iter().enumerate() {
        let pdeg = p.terms.iter().map(|t| t.degree()).max().unwrap_or(0);
        if pdeg > degree {
            continue;
        }
        let gap = (degree - pdeg) as usize;
        let multipliers = schedules[gap]
            .get_or_insert_with(|| monomials_up_to_mask(all_variable_mask(n_vars), gap as u32));
        for &mult in multipliers.iter() {
            let mut row = vec![0u64; words];
            for term in &p.terms {
                let mask = term.mask | mult;
                let mut bits = mask;
                let mut index = offsets[mask.count_ones() as usize];
                let mut j = 1;
                while bits != 0 {
                    let bit = bits.trailing_zeros() as usize;
                    index += choose[bit][j];
                    bits &= bits - 1;
                    j += 1;
                }
                row[index / 64] ^= 1u64 << (index % 64);
            }
            if row.iter().all(|&word| word == 0) {
                continue;
            }
            full_count += 1;
            if full_count > row_cap {
                return None;
            }
            if !criterion.prunes(i, mult) {
                matrix.push(row);
            }
        }
    }
    if matrix.is_empty() {
        return None;
    }

    let mut used = vec![0u64; words];
    for row in &matrix {
        for (seen, &word) in used.iter_mut().zip(row) {
            *seen |= word;
        }
    }
    let last_bits = full_cols % 64;
    let last_mask = if last_bits == 0 {
        u64::MAX
    } else {
        (1u64 << last_bits) - 1
    };
    if used[..words - 1].iter().any(|&word| word != u64::MAX) || used[words - 1] != last_mask {
        return None;
    }
    let mut cols = monomials_up_to_mask(all_variable_mask(n_vars), degree);
    cols.sort_unstable_by_key(|&m| std::cmp::Reverse(mono_key(F2BoolMono::from_mask(m))));
    debug_assert_eq!(cols.len(), full_cols);
    Some((full_count, cols, matrix))
}

/// Hand every non-empty Macaulay row (ascending monomial masks, odd
/// multiplicities kept) to `visit`, in generator-then-multiplier order;
/// returns the row count, or `None` once it exceeds the size limits.
fn visit_macaulay_rows(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    criterion: Option<&F5Criterion>,
    visit: impl FnMut(&[Mask]),
) -> Option<usize> {
    visit_macaulay_rows_counted::<false>(
        polys,
        n_vars,
        degree,
        multiplier_mask,
        criterion,
        max_f4_rows(),
        visit,
    )
    .map(|(selected, _)| selected)
}

/// When `COUNT_PRUNED` is true, visit only criterion survivors but count
/// nonempty pruned rows toward the full F4 size limit as well.
fn visit_macaulay_rows_counted<const COUNT_PRUNED: bool>(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    criterion: Option<&F5Criterion>,
    row_cap: usize,
    visit: impl FnMut(&[Mask]),
) -> Option<(usize, usize)> {
    visit_macaulay_rows_observed::<COUNT_PRUNED>(
        polys,
        n_vars,
        degree,
        multiplier_mask,
        criterion,
        row_cap,
        None,
        visit,
    )
    .expect("unobserved candidate generation cannot be cancelled")
}

#[allow(clippy::too_many_arguments)]
fn visit_macaulay_rows_observed<const COUNT_PRUNED: bool>(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    criterion: Option<&F5Criterion>,
    row_cap: usize,
    mut observer: Option<&mut algebra_trace::Session<'_>>,
    mut visit: impl FnMut(&[Mask]),
) -> Result<Option<(usize, usize)>, algebra_trace::TraceStop> {
    // The caller reads the configured cap once per build, not once per row.
    let mut selected_count = 0usize;
    let mut full_count = 0usize;
    let mut schedules: Vec<Option<std::rc::Rc<[Mask]>>> = vec![None; degree as usize + 1];
    let mut all: Vec<Mask> = Vec::new();
    // `bitop/v1`: the degree scan of every generator; per product its ORs,
    // sort and parity scan (the criterion's test is one more); the copy of
    // every row the visitor keeps
    let mut tally = bitop_tally::Pending::default();
    for (generator, p) in polys.iter().enumerate() {
        if let Some(trace) = observer.as_deref_mut() {
            trace.poll(p.terms.len() as u64)?;
        }
        tally.word_ops += p.terms.len() as u64;
        let pdeg = p
            .terms
            .iter()
            .map(|t| t.mask.count_ones())
            .max()
            .unwrap_or(0);
        if pdeg > degree {
            continue;
        }
        let gap = (degree - pdeg) as usize;
        let multipliers = schedules[gap].get_or_insert_with(|| {
            if multiplier_mask == all_variable_mask(n_vars) {
                monomials_up_to_mask(multiplier_mask, gap as u32).into()
            } else {
                cached_monomials_up_to_mask(multiplier_mask, gap as u32)
            }
        });
        for &mult in multipliers.iter() {
            if let Some(trace) = observer.as_deref_mut() {
                trace.before_candidate(p.terms.len())?;
            }
            let pruned = criterion.is_some_and(|c| c.prunes(generator, mult));
            tally.hash_probes += u64::from(criterion.is_some());
            if pruned && !COUNT_PRUNED {
                continue;
            }
            tally.word_ops += 2 * p.terms.len() as u64 + bitop_tally::sort_cost(p.terms.len());
            // Multiplying by a monomial is a union of masks, so two
            // distinct terms of `p` can collide — and collide means
            // cancel, in characteristic 2.  Keep the odd multiplicities.
            all.clear();
            all.extend(p.terms.iter().map(|t| t.mask | mult));
            all.sort_unstable();
            let mut i = 0;
            let mut kept = 0;
            while i < all.len() {
                let mut j = i;
                while j < all.len() && all[j] == all[i] {
                    j += 1;
                }
                if (j - i) % 2 == 1 {
                    // The write cursor never passes the unread suffix.
                    all[kept] = all[i];
                    kept += 1;
                }
                i = j;
            }
            all.truncate(kept);
            if let Some(trace) = observer.as_deref_mut() {
                trace.candidate(generator, mult, &all)?;
            }
            if !all.is_empty() {
                full_count += 1;
                if !pruned {
                    tally.word_ops += all.len() as u64;
                    visit(&all);
                    selected_count += 1;
                }
            }
            if full_count > row_cap {
                return Ok(None);
            }
        }
    }
    Ok(Some((selected_count, full_count)))
}

/// Column masks of the Macaulay matrix at `degree`, in descending
/// monomial order.
///
/// Because [`cmp_mono`] orders by total degree first, descending order
/// puts the **highest-degree monomials in the leading columns** and the
/// constant monomial last.  Both elimination paths depend on that: it is
/// what makes "leading column index ≥ the degree-≤1 boundary" equivalent
/// to "this row is a linear consequence".
pub(crate) fn macaulay_columns(rows_monos: &[Vec<Mask>]) -> Option<Vec<Mask>> {
    macaulay_columns_observed(rows_monos, max_f4_cols(), None)
        .expect("unobserved column construction cannot be cancelled")
}

fn macaulay_columns_observed(
    rows_monos: &[Vec<Mask>],
    cap: usize,
    mut observer: Option<&mut algebra_trace::Session<'_>>,
) -> Result<Option<Vec<Mask>>, algebra_trace::TraceStop> {
    if let Some(trace) = observer.as_deref_mut() {
        trace.poll(0)?;
    }
    // `bitop/v1`: one hash insertion a nonzero (or, for a single row, the
    // sort of its monomials), then the keyed sort of the columns
    let nonzeros: usize = rows_monos.iter().map(Vec::len).sum();
    if rows_monos.len() <= 1 {
        bitop_tally::word_ops(2 * nonzeros as u64 + bitop_tally::sort_cost(nonzeros));
    } else {
        bitop_tally::hash_probes(nonzeros as u64);
    }
    let mut cols: Vec<Mask> = if rows_monos.len() <= 1 {
        // A single row has no repeated support across rows to eliminate.
        let mut cols: Vec<Mask> = rows_monos.iter().flatten().copied().collect();
        cols.sort_unstable();
        cols.dedup();
        cols
    } else {
        // Retain each column once rather than sorting the entire matrix's
        // nonzeros. The mask hasher also handles support in high variables.
        let mut seen: crate::cryptanalysis::fx_hash::MaskMap<()> = Default::default();
        for row in rows_monos {
            if let Some(trace) = observer.as_deref_mut() {
                trace.poll(row.len() as u64)?;
            }
            for &mask in row {
                if seen.insert(mask, ()).is_none() && seen.len() > cap {
                    return Ok(None);
                }
            }
        }
        seen.into_keys().collect()
    };
    if cols.len() > cap {
        return Ok(None);
    }
    // `mono_key` orders exactly as `cmp_mono`; the masks are distinct
    bitop_tally::word_ops(cols.len() as u64 + bitop_tally::sort_cost(cols.len()));
    cols.sort_unstable_by_key(|&m| std::cmp::Reverse(mono_key(F2BoolMono::from_mask(m))));
    Ok(Some(cols))
}

/// Sparse Macaulay matrix: column masks, plus one ascending list of
/// column indices per row.
///
/// A row is one polynomial times one monomial, so it carries exactly as
/// many nonzeros as that polynomial has terms — a handful, against tens
/// of thousands of columns.  The dense form spends a kilobyte per row
/// representing twenty bits.
pub(crate) fn build_macaulay_sparse(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
) -> Option<(Vec<Mask>, Vec<Vec<u32>>)> {
    sparse_from_rows_monos(macaulay_rows_monos(polys, n_vars, degree)?)
}

/// [`build_macaulay_sparse`] without the rows the F5 criterion prunes
/// ([`crate::cryptanalysis::matrix_f5_f2`]): the same row space, so the
/// same columns (a pruned row is a sum of kept rows, so every monomial of
/// it occurs in one), the same high rank and the same linear span.  Only
/// the row count falls.  That matters to the dense finish: every pruned
/// row is one fewer survivor of the leading bands, and at degree 7 the
/// survivors, not the columns, are what does not fit.
pub(crate) fn build_macaulay_sparse_f5(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
) -> Option<(Vec<Mask>, Vec<Vec<u32>>)> {
    let mask = all_variable_mask(n_vars);
    let criterion = F5Criterion::new(polys, n_vars, degree, mask);
    sparse_from_rows_monos(f5_rows_monos_with_mask(
        polys, n_vars, degree, mask, &criterion,
    )?)
}

/// Column masks and per-row ascending column indices for monomial rows.
fn sparse_from_rows_monos(rows_monos: Vec<Vec<Mask>>) -> Option<(Vec<Mask>, Vec<Vec<u32>>)> {
    if rows_monos.is_empty() {
        return Some((Vec::new(), Vec::new()));
    }
    let cols = macaulay_columns(&rows_monos)?;
    let index: std::collections::HashMap<Mask, u32> = cols
        .iter()
        .enumerate()
        .map(|(i, m)| (*m, i as u32))
        .collect();
    let rows: Vec<Vec<u32>> = rows_monos
        .iter()
        .map(|monos| {
            let mut r: Vec<u32> = monos.iter().map(|m| index[m]).collect();
            r.sort_unstable();
            r
        })
        .collect();
    Some((cols, rows))
}

/// Build the dense Macaulay matrix: every product `p · m` with
/// `deg(p·m) ≤ degree`, as bit-rows over the monomials that occur.
///
/// Returns the column monomials (DegRevLex descending) and the rows.
/// `None` if the matrix would exceed the size limits.  For the sparse
/// form of the same matrix see [`build_macaulay_sparse`].
pub(crate) fn build_macaulay(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
) -> Option<(Vec<Mask>, Vec<Vec<u64>>)> {
    build_macaulay_with_multiplier_mask(
        polys,
        n_vars,
        degree,
        all_variable_mask(n_vars),
        false,
        RowCriterion::None,
    )
    .map(|built| (built.columns, built.matrix))
}

/// Build an inherited-F4 root with exact column-layout reuse.  A cached
/// layout is accepted only when packing observes every cached column and no
/// product falls outside it; otherwise the ordinary support build replaces
/// the cache entry. The default applies to quadratic generators, whose root
/// support repeats across targets; `KIC_F4_INHERIT_LAYOUT_CACHE=0|1` disables
/// or forces it as a same-binary control, and
/// `KIC_F4_DISABLE_INHERIT_FUSED_PACK=1` retains materialized sparse rows on
/// layout hits.
pub(crate) fn build_inherited_macaulay(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    quadratic_generators: bool,
) -> Option<(Vec<Mask>, Vec<Vec<u64>>)> {
    static REUSE_LAYOUT: std::sync::OnceLock<Option<bool>> = std::sync::OnceLock::new();
    let override_policy = *REUSE_LAYOUT.get_or_init(|| {
        match std::env::var("KIC_F4_INHERIT_LAYOUT_CACHE").as_deref() {
            Ok("0") => Some(false),
            Ok("1") => Some(true),
            _ => None,
        }
    });
    let reuse_layout = override_policy.unwrap_or(quadratic_generators);
    build_inherited_macaulay_with_layout(polys, n_vars, degree, multiplier_mask, reuse_layout)
}

/// [`build_inherited_macaulay`] with **support-local multipliers**: each
/// generator `f` is multiplied only by the monomials of degree at most
/// `degree − deg f` in the variables of `multiplier_mask ∩ supp(f)`.  Where
/// every generator's support already contains `multiplier_mask` — a
/// quadratic system in all its unknowns — the rows are exactly
/// [`build_inherited_macaulay`]'s and that path, with its layout cache, is
/// taken, so such a root is built identically.
pub(crate) fn build_inherited_macaulay_support_local(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    quadratic_generators: bool,
) -> Option<(Vec<Mask>, Vec<Vec<u64>>)> {
    use std::sync::atomic::Ordering::Relaxed;
    let profiling = F4_SUPPORT_LOCAL_PROFILE_ENABLED.with(std::cell::Cell::get);
    if profiling {
        support_local_counters::CALLS.fetch_add(1, Relaxed);
    }
    let support = |p: &F2BoolPoly| p.terms.iter().fold(0 as Mask, |acc, t| acc | t.mask);
    if polys.iter().all(|p| multiplier_mask & !support(p) == 0) {
        if profiling {
            support_local_counters::DELEGATED.fetch_add(1, Relaxed);
        }
        return build_inherited_macaulay(
            polys,
            n_vars,
            degree,
            multiplier_mask,
            quadratic_generators,
        );
    }
    let rows_started = profiling.then(std::time::Instant::now);
    let rows_result = (|| {
        if F4_SUPPORT_LOCAL_STREAM.load(Relaxed) || next_kernels() {
            support_local_rows_stream(polys, n_vars, degree, multiplier_mask, max_f4_rows())
        } else {
            let mut rows_monos: Vec<Vec<Mask>> = Vec::new();
            for p in polys {
                let rows = macaulay_rows_monos_with_mask(
                    std::slice::from_ref(p),
                    n_vars,
                    degree,
                    multiplier_mask & support(p),
                    None,
                )?;
                rows_monos.extend(rows);
                if rows_monos.len() > max_f4_rows() {
                    return None;
                }
            }
            Some(rows_monos)
        }
    })();
    if let Some(started) = rows_started {
        support_local_counters::ROWS_NS.fetch_add(started.elapsed().as_nanos() as u64, Relaxed);
        if let Some(rows) = rows_result.as_ref() {
            support_local_counters::ROWS.fetch_add(rows.len() as u64, Relaxed);
        }
    }
    let rows_monos = rows_result?;
    if rows_monos.is_empty() {
        return Some((Vec::new(), Vec::new()));
    }
    let columns_started = profiling.then(std::time::Instant::now);
    let columns_result = if F4_SUPPORT_LOCAL_BITMAP_COLUMNS.load(Relaxed) || next_kernels() {
        support_local_bitmap_columns(&rows_monos, n_vars, degree)
            .or_else(|| macaulay_columns(&rows_monos))
    } else {
        macaulay_columns(&rows_monos)
    };
    if let Some(started) = columns_started {
        support_local_counters::COLUMNS_NS.fetch_add(started.elapsed().as_nanos() as u64, Relaxed);
        if let Some(columns) = columns_result.as_ref() {
            support_local_counters::COLUMNS.fetch_add(columns.len() as u64, Relaxed);
        }
    }
    let columns = columns_result?;
    let pack_started = profiling.then(std::time::Instant::now);
    let matrix = pack_rows(&rows_monos, &columns);
    if let Some(started) = pack_started {
        support_local_counters::PACK_NS.fetch_add(started.elapsed().as_nanos() as u64, Relaxed);
    }
    Some((columns, matrix))
}

/// Collect exact observed columns using the colex rank of each square-free
/// monomial within its degree. Only the unique masks need the final order
/// sort; the bitmap does not admit a monomial cancelled out of a row.
fn support_local_bitmap_columns(
    rows: &[Vec<Mask>],
    n_vars: usize,
    degree: u32,
) -> Option<Vec<Mask>> {
    const MAX_DEGREE: usize = 4;
    let degree = degree as usize;
    if n_vars > MASK_BITS || degree > MAX_DEGREE {
        return None;
    }
    let mut choose = [[0usize; MAX_DEGREE + 1]; MASK_BITS + 1];
    for n in 0..=n_vars {
        choose[n][0] = 1;
        for k in 1..=MAX_DEGREE.min(n) {
            choose[n][k] = choose[n - 1][k - 1] + choose[n - 1][k];
        }
    }
    let mut offsets = [0usize; MAX_DEGREE + 1];
    let mut total = 0usize;
    for d in (0..=degree).rev() {
        offsets[d] = total;
        total += choose[n_vars][d];
    }
    let mut seen = vec![0u64; total.div_ceil(64)];
    let mut columns = Vec::new();
    let column_cap = max_f4_cols();
    let variable_mask = all_variable_mask(n_vars);
    for row in rows {
        for &mask in row {
            let d = mask.count_ones() as usize;
            if d > degree || mask & !variable_mask != 0 {
                return None;
            }
            let mut rank = 0usize;
            let mut bits = mask;
            let mut j = 1;
            while bits != 0 {
                let bit = bits.trailing_zeros() as usize;
                rank += choose[bit][j];
                bits &= bits - 1;
                j += 1;
            }
            let index = offsets[d] + rank;
            let word = &mut seen[index / 64];
            let bit = 1u64 << (index % 64);
            if *word & bit == 0 {
                *word |= bit;
                columns.push(mask);
                if columns.len() > column_cap {
                    return None;
                }
            }
        }
    }
    columns.sort_unstable_by_key(|&mask| std::cmp::Reverse(mono_key(F2BoolMono::from_mask(mask))));
    Some(columns)
}

/// The support-local row order and odd-multiplicity cancellation of the
/// historical per-generator builder, using one product/row scratch pair
/// and one multiplier schedule per distinct support-mask/degree-gap pair.
fn support_local_rows_stream(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    row_cap: usize,
) -> Option<Vec<Vec<Mask>>> {
    let mut rows = Vec::new();
    let mut schedules: std::collections::HashMap<(Mask, u32), std::rc::Rc<[Mask]>> =
        std::collections::HashMap::new();
    let mut product = Vec::new();
    let mut odd = Vec::new();
    let full_mask = all_variable_mask(n_vars);
    for polynomial in polys {
        let polynomial_degree = polynomial
            .terms
            .iter()
            .map(|term| term.mask.count_ones())
            .max()
            .unwrap_or(0);
        if polynomial_degree > degree {
            continue;
        }
        let gap = degree - polynomial_degree;
        let support = polynomial
            .terms
            .iter()
            .fold(0 as Mask, |mask, term| mask | term.mask);
        let local_mask = multiplier_mask & support;
        let multipliers = schedules.entry((local_mask, gap)).or_insert_with(|| {
            if local_mask == full_mask {
                monomials_up_to_mask(local_mask, gap).into()
            } else {
                cached_monomials_up_to_mask(local_mask, gap)
            }
        });
        for &multiplier in multipliers.iter() {
            product.clear();
            product.extend(polynomial.terms.iter().map(|term| term.mask | multiplier));
            product.sort_unstable();
            odd.clear();
            let mut read = 0;
            while read < product.len() {
                let mut end = read + 1;
                while end < product.len() && product[end] == product[read] {
                    end += 1;
                }
                if (end - read) % 2 == 1 {
                    odd.push(product[read]);
                }
                read = end;
            }
            if !odd.is_empty() {
                if rows.len() == row_cap {
                    return None;
                }
                rows.push(odd.clone());
            }
        }
    }
    Some(rows)
}

fn build_inherited_macaulay_with_layout(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    reuse_layout: bool,
) -> Option<(Vec<Mask>, Vec<Vec<u64>>)> {
    static FUSED_PACK: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    let fused = reuse_layout
        && *FUSED_PACK.get_or_init(|| {
            std::env::var("KIC_F4_DISABLE_INHERIT_FUSED_PACK").as_deref() != Ok("1")
        });
    if fused {
        let layout_key = (multiplier_mask, degree, false);
        let cached = cached_f4_layout(layout_key);
        if let Some(layout) = cached {
            let matrix = if F4_DIRECT_FUSED_PACK.load(std::sync::atomic::Ordering::Relaxed)
                || next_kernels()
            {
                pack_polynomials_nested_fused::<true>(
                    polys,
                    n_vars,
                    degree,
                    multiplier_mask,
                    &layout,
                )
            } else {
                pack_polynomials_nested_fused::<false>(
                    polys,
                    n_vars,
                    degree,
                    multiplier_mask,
                    &layout,
                )
            };
            if let Some(matrix) = matrix {
                f4_layout_count(true);
                return Some((layout.columns.clone(), matrix));
            }
            F4_LAYOUTS.with(|layouts| {
                layouts.borrow_mut().remove(&layout_key);
            });
        }
    }
    build_macaulay_with_multiplier_mask(
        polys,
        n_vars,
        degree,
        multiplier_mask,
        reuse_layout,
        RowCriterion::None,
    )
    .map(|built| (built.columns, built.matrix))
}

/// Which rows of the Macaulay matrix a step builds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RowCriterion {
    /// Every product `t · f_i` with `deg(t · f_i) ≤ degree` — plain F4.
    None,
    /// Products the F5 criterion does not predict to reduce to zero
    /// ([`crate::cryptanalysis::matrix_f5_f2`]).  Same row space.
    F5,
}

impl RowCriterion {
    /// The criterion the `KIC_F4_CRITERION` environment variable selects
    /// (`f5` or `none`), or `default` when it is unset.
    fn from_env_or(default: Self) -> Self {
        match std::env::var("KIC_F4_CRITERION").as_deref() {
            Ok("f5") => Self::F5,
            Ok("none") => Self::None,
            _ => default,
        }
    }
}

/// A packed Macaulay matrix together with what selecting its rows cost.
struct BuiltMacaulay<P> {
    columns: Vec<Mask>,
    matrix: P,
    /// Rows the F5 criterion removed (0 under [`RowCriterion::None`]).
    rows_pruned: u64,
    /// Word XORs the criterion spent on its lower-degree echelons.
    criterion_word_ops: u64,
}

fn pack_rows_with_layout(
    rows_monos: &[Vec<Mask>],
    layout: &F4ColumnLayout,
    verify_exact_support: bool,
) -> Option<Vec<Vec<u64>>> {
    pack_rows_with_layout_observed(rows_monos, layout, verify_exact_support, None)
        .expect("unobserved packing cannot be cancelled")
}

fn pack_rows_with_layout_observed(
    rows_monos: &[Vec<Mask>],
    layout: &F4ColumnLayout,
    verify_exact_support: bool,
    mut observer: Option<&mut algebra_trace::Session<'_>>,
) -> Result<Option<Vec<Vec<u64>>>, algebra_trace::TraceStop> {
    let words = layout.columns.len().div_ceil(64);
    let mut seen = verify_exact_support.then(|| vec![false; layout.columns.len()]);
    let mut matrix = Vec::with_capacity(rows_monos.len());
    // `bitop/v1`: a zeroed row, then per monomial its column lookup, the OR
    // and (verifying) the mark; the support check reads the marks a word
    // (eight) at a time
    let mut tally = bitop_tally::Pending::default();
    let hashed = layout.index.hashed();
    let verify = u64::from(verify_exact_support);
    tally.word_ops += verify * 2 * (layout.columns.len() as u64).div_ceil(8);
    for monos in rows_monos {
        if let Some(trace) = observer.as_deref_mut() {
            trace.poll((monos.len() + words) as u64)?;
        }
        tally.word_ops += words as u64 + (1 + verify) * monos.len() as u64;
        tally.lookup(hashed, monos.len() as u64);
        let mut row = vec![0u64; words];
        for monomial in monos {
            let Some(column) = layout.index.get(monomial) else {
                return Ok(None);
            };
            row[column / 64] |= 1 << (column % 64);
            if let Some(seen) = &mut seen {
                seen[column] = true;
            }
        }
        if let Some(trace) = observer.as_deref_mut() {
            trace.matrix_row(matrix.len(), &row)?;
        }
        matrix.push(row);
    }
    if seen
        .as_ref()
        .is_some_and(|seen| seen.iter().any(|present| !present))
    {
        return Ok(None);
    }
    Ok(Some(matrix))
}

#[derive(Default)]
struct FlatF2Matrix {
    data: Vec<u64>,
    rows: usize,
    words: usize,
}

fn pack_rows_flat_with_layout(
    rows_monos: &[Vec<Mask>],
    layout: &F4ColumnLayout,
    verify_exact_support: bool,
) -> Option<FlatF2Matrix> {
    let words = layout.columns.len().div_ceil(64);
    let mut seen = verify_exact_support.then(|| vec![false; layout.columns.len()]);
    let mut data = vec![0u64; rows_monos.len() * words];
    // as in `pack_rows_with_layout`
    let mut tally = bitop_tally::Pending::default();
    let hashed = layout.index.hashed();
    let verify = u64::from(verify_exact_support);
    tally.word_ops += verify * 2 * (layout.columns.len() as u64).div_ceil(8);
    for (row_index, monos) in rows_monos.iter().enumerate() {
        tally.word_ops += words as u64 + (1 + verify) * monos.len() as u64;
        tally.lookup(hashed, monos.len() as u64);
        let row = &mut data[row_index * words..(row_index + 1) * words];
        for monomial in monos {
            let column = layout.index.get(monomial)?;
            row[column / 64] |= 1 << (column % 64);
            if let Some(seen) = &mut seen {
                seen[column] = true;
            }
        }
    }
    if seen
        .as_ref()
        .is_some_and(|seen| seen.iter().any(|present| !present))
    {
        return None;
    }
    Some(FlatF2Matrix {
        data,
        rows: rows_monos.len(),
        words,
    })
}

fn pack_polynomials_flat_fused(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    layout: &F4ColumnLayout,
) -> Option<FlatF2Matrix> {
    let words = layout.columns.len().div_ceil(64);
    let mut schedules: Vec<Option<std::rc::Rc<[Mask]>>> = vec![None; degree as usize + 1];
    let mut gaps = Vec::with_capacity(polys.len());
    let mut estimated_rows = 0usize;
    for polynomial in polys {
        let polynomial_degree = polynomial
            .terms
            .iter()
            .map(|term| term.mask.count_ones())
            .max()
            .unwrap_or(0);
        if polynomial_degree > degree {
            gaps.push(None);
            continue;
        }
        let gap = (degree - polynomial_degree) as usize;
        let multipliers = schedules[gap].get_or_insert_with(|| {
            if multiplier_mask == all_variable_mask(n_vars) {
                monomials_up_to_mask(multiplier_mask, gap as u32).into()
            } else {
                cached_monomials_up_to_mask(multiplier_mask, gap as u32)
            }
        });
        estimated_rows = estimated_rows.saturating_add(multipliers.len());
        gaps.push(Some(gap));
    }
    let mut seen = vec![false; layout.columns.len()];
    let row_cap = max_f4_rows();
    let mut data = Vec::with_capacity(estimated_rows.min(row_cap) * words);
    let mut rows = 0usize;
    // `bitop/v1`: the degree scan of every generator, then per product
    // its ORs, sort and parity scan, and per surviving row a zeroed row,
    // one lookup, OR and mark a monomial; the marks are read eight a word
    let mut tally = bitop_tally::Pending::default();
    let hashed = layout.index.hashed();
    tally.word_ops += polys.iter().map(|p| p.terms.len() as u64).sum::<u64>()
        + 2 * (layout.columns.len() as u64).div_ceil(8);
    for (polynomial, gap) in polys.iter().zip(gaps) {
        let Some(gap) = gap else {
            continue;
        };
        let multipliers = schedules[gap].as_ref().unwrap();
        let mut product = Vec::with_capacity(polynomial.terms.len());
        for &multiplier in multipliers.iter() {
            tally.word_ops +=
                2 * polynomial.terms.len() as u64 + bitop_tally::sort_cost(polynomial.terms.len());
            product.clear();
            product.extend(polynomial.terms.iter().map(|term| term.mask | multiplier));
            product.sort_unstable();
            let mut read = 0usize;
            let mut write = 0usize;
            while read < product.len() {
                let mut end = read + 1;
                while end < product.len() && product[end] == product[read] {
                    end += 1;
                }
                if (end - read) % 2 == 1 {
                    product[write] = product[read];
                    write += 1;
                }
                read = end;
            }
            if write == 0 {
                continue;
            }
            if rows == row_cap {
                return None;
            }
            let start = data.len();
            data.resize(start + words, 0);
            tally.word_ops += (words + 2 * write) as u64;
            tally.lookup(hashed, write as u64);
            let row = &mut data[start..start + words];
            for monomial in &product[..write] {
                let column = layout.index.get(monomial)?;
                row[column / 64] |= 1 << (column % 64);
                seen[column] = true;
            }
            rows += 1;
        }
    }
    if seen.iter().any(|present| !present) {
        return None;
    }
    Some(FlatF2Matrix { data, rows, words })
}

fn pack_polynomials_nested_fused<const DIRECT: bool>(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    layout: &F4ColumnLayout,
) -> Option<Vec<Vec<u64>>> {
    let words = layout.columns.len().div_ceil(64);
    let mut schedules: Vec<Option<std::rc::Rc<[Mask]>>> = vec![None; degree as usize + 1];
    let mut gaps = Vec::with_capacity(polys.len());
    let mut estimated_rows = 0usize;
    for polynomial in polys {
        let polynomial_degree = polynomial
            .terms
            .iter()
            .map(|term| term.mask.count_ones())
            .max()
            .unwrap_or(0);
        if polynomial_degree > degree {
            gaps.push(None);
            continue;
        }
        let gap = (degree - polynomial_degree) as usize;
        let multipliers = schedules[gap].get_or_insert_with(|| {
            if multiplier_mask == all_variable_mask(n_vars) {
                monomials_up_to_mask(multiplier_mask, gap as u32).into()
            } else {
                cached_monomials_up_to_mask(multiplier_mask, gap as u32)
            }
        });
        estimated_rows = estimated_rows.saturating_add(multipliers.len());
        gaps.push(Some(gap));
    }
    let mut seen = vec![false; layout.columns.len()];
    let row_cap = max_f4_rows();
    let mut matrix = Vec::with_capacity(estimated_rows.min(row_cap));
    let max_terms = polys
        .iter()
        .map(|polynomial| polynomial.terms.len())
        .max()
        .unwrap_or(0);
    let mut product = Vec::with_capacity(if DIRECT { 0 } else { max_terms });
    // as in `pack_polynomials_flat_fused`; the direct variant instead
    // XORs every product term in (an OR, a lookup and an XOR a term),
    // tests the row for zero and marks its bits
    let mut tally = bitop_tally::Pending::default();
    let hashed = layout.index.hashed();
    tally.word_ops += polys.iter().map(|p| 1 + p.terms.len() as u64).sum::<u64>()
        + 2 * (layout.columns.len() as u64).div_ceil(8);
    for (polynomial, gap) in polys.iter().zip(gaps) {
        let Some(gap) = gap else {
            continue;
        };
        let multipliers = schedules[gap].as_ref().unwrap();
        for &multiplier in multipliers.iter() {
            if DIRECT {
                tally.word_ops += 2 * (words + polynomial.terms.len()) as u64;
                tally.lookup(hashed, polynomial.terms.len() as u64);
                let mut row = vec![0u64; words];
                for term in &polynomial.terms {
                    let monomial = term.mask | multiplier;
                    let column = layout.index.get(&monomial)?;
                    row[column / 64] ^= 1 << (column % 64);
                }
                if row.iter().all(|&word| word == 0) {
                    continue;
                }
                if matrix.len() == row_cap {
                    return None;
                }
                tally.word_ops += row.iter().map(|w| u64::from(w.count_ones())).sum::<u64>();
                for (word_index, &word) in row.iter().enumerate() {
                    let mut bits = word;
                    while bits != 0 {
                        seen[word_index * 64 + bits.trailing_zeros() as usize] = true;
                        bits &= bits - 1;
                    }
                }
                matrix.push(row);
                continue;
            }
            tally.word_ops +=
                2 * polynomial.terms.len() as u64 + bitop_tally::sort_cost(polynomial.terms.len());
            product.clear();
            product.extend(polynomial.terms.iter().map(|term| term.mask | multiplier));
            product.sort_unstable();
            let mut read = 0usize;
            let mut write = 0usize;
            while read < product.len() {
                let mut end = read + 1;
                while end < product.len() && product[end] == product[read] {
                    end += 1;
                }
                if (end - read) % 2 == 1 {
                    product[write] = product[read];
                    write += 1;
                }
                read = end;
            }
            if write == 0 {
                continue;
            }
            if matrix.len() == row_cap {
                return None;
            }
            tally.word_ops += (words + 2 * write) as u64;
            tally.lookup(hashed, write as u64);
            let mut row = vec![0u64; words];
            for monomial in &product[..write] {
                let column = layout.index.get(monomial)?;
                row[column / 64] |= 1 << (column % 64);
                seen[column] = true;
            }
            matrix.push(row);
        }
    }
    if seen.iter().any(|present| !present) {
        return None;
    }
    Some(matrix)
}

fn build_macaulay_with_multiplier_mask(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    reuse_layout: bool,
    criterion: RowCriterion,
) -> Option<BuiltMacaulay<Vec<Vec<u64>>>> {
    // F6's decisive Macaulay calls enter this generic builder. On a
    // verified cached layout, direct parity packing avoids materialising
    // and sorting every Boolean product. The regular builder still owns
    // cold layouts and all criterion-pruned rows.
    if reuse_layout
        && criterion == RowCriterion::None
        && (F4_DIRECT_FUSED_PACK.load(std::sync::atomic::Ordering::Relaxed) || next_kernels())
    {
        let layout_key = (multiplier_mask, degree, false);
        if let Some(layout) = cached_f4_layout(layout_key) {
            if let Some(matrix) = pack_polynomials_nested_fused::<true>(
                polys,
                n_vars,
                degree,
                multiplier_mask,
                &layout,
            ) {
                f4_layout_count(true);
                return Some(BuiltMacaulay {
                    columns: layout.columns.clone(),
                    matrix,
                    rows_pruned: 0,
                    criterion_word_ops: 0,
                });
            }
            F4_LAYOUTS.with(|layouts| {
                layouts.borrow_mut().remove(&layout_key);
            });
        }
    }
    build_macaulay_packed(
        polys,
        n_vars,
        degree,
        multiplier_mask,
        reuse_layout,
        criterion,
        pack_rows_with_layout,
        None,
    )
}

fn build_macaulay_flat_with_multiplier_mask(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    reuse_layout: bool,
    criterion: RowCriterion,
) -> Option<BuiltMacaulay<FlatF2Matrix>> {
    // The fused packer builds every product straight into the cached
    // layout, so it applies only to the plain row set: the F5 criterion
    // selects rows through `build_macaulay_packed` and must go that way.
    let fused = reuse_layout
        && !prepared_matrix_runtime()
        && criterion == RowCriterion::None
        && std::env::var("KIC_F4_DISABLE_FUSED_PACK").as_deref() != Ok("1");
    if fused {
        let layout_key = (multiplier_mask, degree, false);
        let cached = cached_f4_layout(layout_key);
        if let Some(layout) = cached {
            if let Some(matrix) =
                pack_polynomials_flat_fused(polys, n_vars, degree, multiplier_mask, &layout)
            {
                f4_layout_count(true);
                return Some(BuiltMacaulay {
                    columns: layout.columns.clone(),
                    matrix,
                    rows_pruned: 0,
                    criterion_word_ops: 0,
                });
            }
            F4_LAYOUTS.with(|layouts| {
                layouts.borrow_mut().remove(&layout_key);
            });
        }
    }
    build_macaulay_packed(
        polys,
        n_vars,
        degree,
        multiplier_mask,
        reuse_layout,
        criterion,
        pack_rows_flat_with_layout,
        prepared_matrix_runtime()
            .then_some(pack_polynomials_flat_direct as F4DirectPacker<FlatF2Matrix>),
    )
}

type F4DirectPacker<P> =
    fn(&[F2BoolPoly], usize, u32, Mask, &F4ColumnLayout, Option<&F5Criterion>) -> Option<P>;

/// Cached-layout construction shared by F4 and criterion-selected F5. XOR
/// products directly into the final row; only surviving bits count as column
/// support. Missing or disappearing support rejects this cache hit, so the
/// ordinary builder still determines the exact layout and admission caps.
fn pack_polynomials_flat_direct(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    layout: &F4ColumnLayout,
    criterion: Option<&F5Criterion>,
) -> Option<FlatF2Matrix> {
    // Select the representation once, not once for each term of every
    // product. The three monomorphisations preserve the same exact-support
    // rejection and ordinary-builder fallback.
    let columns = layout.columns.len();
    match &layout.index {
        F4ColumnIndex::Standard(index) => pack_polynomials_flat_lookup(
            polys,
            n_vars,
            degree,
            multiplier_mask,
            columns,
            criterion,
            |mask| index.get(&mask).copied(),
        ),
        F4ColumnIndex::Fast(F4FastColumnIndex::Hashed(index)) => pack_polynomials_flat_lookup(
            polys,
            n_vars,
            degree,
            multiplier_mask,
            columns,
            criterion,
            |mask| index.get(&mask).copied(),
        ),
        F4ColumnIndex::Fast(F4FastColumnIndex::Dense(index)) => pack_polynomials_flat_lookup(
            polys,
            n_vars,
            degree,
            multiplier_mask,
            columns,
            criterion,
            |mask| {
                index
                    .get(usize::try_from(mask).ok()?)
                    .copied()
                    .filter(|&column| column != u16::MAX)
                    .map(usize::from)
            },
        ),
    }
}

fn pack_polynomials_flat_lookup(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    columns: usize,
    criterion: Option<&F5Criterion>,
    lookup: impl Fn(Mask) -> Option<usize>,
) -> Option<FlatF2Matrix> {
    let words = columns.div_ceil(64);
    if words == 0 {
        return None;
    }
    let mut schedules: Vec<Option<std::rc::Rc<[Mask]>>> = vec![None; degree as usize + 1];
    let mut seen = vec![false; columns];
    let mut data = Vec::new();
    let mut rows = 0;
    let row_cap = max_f4_rows();
    for (i, polynomial) in polys.iter().enumerate() {
        let pdeg = polynomial
            .terms
            .iter()
            .map(|t| t.degree())
            .max()
            .unwrap_or(0);
        if pdeg > degree {
            continue;
        }
        let gap = (degree - pdeg) as usize;
        let multipliers = schedules[gap]
            .get_or_insert_with(|| cached_monomials_up_to_mask(multiplier_mask, gap as u32));
        for &multiplier in multipliers.iter() {
            if criterion.is_some_and(|c| c.prunes(i, multiplier)) {
                continue;
            }
            let start = data.len();
            data.resize(start + words, 0u64);
            let row = &mut data[start..];
            for term in &polynomial.terms {
                let column = lookup(term.mask | multiplier)?;
                row[column / 64] ^= 1u64 << (column % 64);
            }
            if row.iter().all(|word| *word == 0) {
                data.truncate(start);
                continue;
            }
            if rows == row_cap {
                return None;
            }
            for (word_index, &word) in row.iter().enumerate() {
                let mut bits = word;
                while bits != 0 {
                    seen[word_index * 64 + bits.trailing_zeros() as usize] = true;
                    bits &= bits - 1;
                }
            }
            rows += 1;
        }
    }
    if seen.iter().any(|present| !present) {
        return None;
    }
    let _ = n_vars; // The explicit multiplier mask owns the schedule.
    Some(FlatF2Matrix { data, rows, words })
}

// ── Sort-free parity row generation (KIC_M4RI_OLD=1 restores the old path) ──
//
// A cold Macaulay build used to materialise every product `t · f` as a
// vector of masks, sort it to cancel even multiplicities, insert every
// surviving monomial in a hash set to find the columns, then look each one
// up again in a column index to pack the row.  Over `F_2` with at most a few
// thousand monomials of degree ≤ D in n ≤ 64 variables, each monomial has a
// direct slot (its colex rank within its degree), so: toggle the product's
// slots in a parity bitset (an even multiplicity cancels by itself), read
// the odd slots back in product order, mark new columns in a seen bitset,
// sort only the distinct columns, and scatter each row's slots through a
// slot→column table.  The rows, columns, row order, caps and the `bitop/v1`
// tally charged are exactly the old path's; only the host work changes.

/// Highest degree the slot map serves; beyond it the old builder runs.
const PARITY_MAX_DEGREE: usize = 6;
/// Largest slot space (monomials of degree ≤ D in n variables) served.
const PARITY_MAX_SLOTS: u64 = 1 << 20;

thread_local! {
    static PARITY_ROWS_OVERRIDE: std::cell::Cell<Option<bool>> =
        const { std::cell::Cell::new(None) };
    static PARITY_SCRATCH: std::cell::RefCell<ParityScratch> =
        std::cell::RefCell::new(ParityScratch::default());
}

/// Whether cold Macaulay builds use the sort-free parity generator:
/// yes unless `KIC_M4RI_OLD=1` (read once) or a test override says no.
fn parity_rows_enabled() -> bool {
    if let Some(on) = PARITY_ROWS_OVERRIDE.with(std::cell::Cell::get) {
        return on;
    }
    static OLD: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    !*OLD.get_or_init(|| std::env::var("KIC_M4RI_OLD").as_deref() == Ok("1"))
}

/// Per-thread override of [`parity_rows_enabled`] for same-process
/// comparisons (`None` restores the environment's choice).
#[cfg(test)]
fn set_parity_rows_thread(on: Option<bool>) {
    PARITY_ROWS_OVERRIDE.with(|c| c.set(on));
}

#[derive(Default)]
struct ParityScratch {
    /// One bit a slot; all zero between products.
    parity: Vec<u64>,
    /// One bit a slot; all zero between builds.
    seen: Vec<u64>,
    /// Slot → column, written for the live slots of the current build only.
    slot_col: Vec<u32>,
    /// The current product's slots, in term order.
    ids: Vec<u32>,
}

/// Rows of a cold build in slot form: row `r` is
/// `slots[row_ends[r-1]..row_ends[r]]`, its odd monomials in the order the
/// old builder's sort put them (irrelevant to the packed bits).
struct ParityRows {
    slots: Vec<u32>,
    row_ends: Vec<usize>,
    /// Distinct columns as `(mask, slot)`, unsorted.
    columns: Vec<(Mask, u32)>,
}

enum ParityOutcome {
    /// The row cap was exceeded (the old builder's `None`).
    TooManyRows,
    Rows(ParityRows),
}

/// Packing of slot rows into a matrix representation.
trait ParityPack: Sized {
    fn pack_slot_rows(words: usize, slot_col: &[u32], rows: &ParityRows) -> Self;
}

impl ParityPack for Vec<Vec<u64>> {
    fn pack_slot_rows(words: usize, slot_col: &[u32], rows: &ParityRows) -> Self {
        let mut start = 0usize;
        rows.row_ends
            .iter()
            .map(|&end| {
                let mut row = vec![0u64; words];
                for &slot in &rows.slots[start..end] {
                    let column = slot_col[slot as usize] as usize;
                    row[column / 64] |= 1u64 << (column % 64);
                }
                start = end;
                row
            })
            .collect()
    }
}

impl ParityPack for FlatF2Matrix {
    fn pack_slot_rows(words: usize, slot_col: &[u32], rows: &ParityRows) -> Self {
        let mut data = vec![0u64; rows.row_ends.len() * words];
        let mut start = 0usize;
        for (index, &end) in rows.row_ends.iter().enumerate() {
            let row = &mut data[index * words..(index + 1) * words];
            for &slot in &rows.slots[start..end] {
                let column = slot_col[slot as usize] as usize;
                row[column / 64] |= 1u64 << (column % 64);
            }
            start = end;
        }
        FlatF2Matrix {
            data,
            rows: rows.row_ends.len(),
            words,
        }
    }
}

/// Colex slot table for monomials of degree ≤ `degree` in `n_vars`
/// variables, or `None` when the shape is outside the served range.
struct SlotMap {
    /// `C(bit, j)` at `bit * 8 + j`: a flat table whose length covers
    /// every `trailing_zeros` result, so the lookup needs no bounds check.
    choose: [u32; (MASK_BITS + 1) * 8],
    offsets: [u32; PARITY_MAX_DEGREE + 2],
    total: usize,
}

impl SlotMap {
    fn new(n_vars: usize, degree: u32) -> Option<Self> {
        let degree = degree as usize;
        if n_vars > MASK_BITS || degree > PARITY_MAX_DEGREE {
            return None;
        }
        let mut wide = [[0u64; PARITY_MAX_DEGREE + 1]; MASK_BITS + 1];
        for n in 0..=n_vars {
            wide[n][0] = 1;
            for k in 1..=PARITY_MAX_DEGREE.min(n) {
                wide[n][k] = wide[n - 1][k - 1] + wide[n - 1][k];
            }
        }
        let mut total = 0u64;
        let mut offsets = [0u32; PARITY_MAX_DEGREE + 2];
        for d in 0..=degree {
            offsets[d] = u32::try_from(total).ok()?;
            total += wide[n_vars][d];
            if total > PARITY_MAX_SLOTS {
                return None;
            }
        }
        let mut choose = [0u32; (MASK_BITS + 1) * 8];
        for n in 0..=n_vars {
            for k in 0..=PARITY_MAX_DEGREE {
                // entries past the slot range are never read for masks of
                // degree ≤ `degree` below `n_vars`
                choose[n * 8 + k] = u32::try_from(wide[n][k].min(u64::from(u32::MAX))).unwrap();
            }
        }
        Some(SlotMap {
            choose,
            offsets,
            total: total as usize,
        })
    }

    /// The slot of `mask` (degree ≤ the map's degree, bits below `n_vars`).
    #[inline]
    fn slot(&self, mask: Mask) -> u32 {
        let mut rank = self.offsets[mask.count_ones() as usize];
        let mut bits = mask;
        let mut j = 1usize;
        while bits != 0 {
            let bit = bits.trailing_zeros() as usize;
            rank += self.choose[(bit << 3) | (j & 7)];
            bits &= bits - 1;
            j += 1;
        }
        rank
    }
}

/// The rows [`macaulay_rows_monos_with_mask`] produces, in slot form, with
/// the same `bitop/v1` charges (its products' ORs, sort and parity scan,
/// the kept copy) and the same row cap.  `scratch.seen` holds the columns'
/// bits on return; the caller clears them.
fn parity_rows_with_mask(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    criterion: Option<&F5Criterion>,
    map: &SlotMap,
    scratch: &mut ParityScratch,
) -> ParityOutcome {
    let row_cap = max_f4_rows();
    let words = map.total.div_ceil(64);
    if scratch.parity.len() < words {
        scratch.parity.resize(words, 0);
        scratch.seen.resize(words, 0);
    }
    if scratch.slot_col.len() < map.total {
        scratch.slot_col.resize(map.total, 0);
    }
    let ParityScratch {
        parity, seen, ids, ..
    } = scratch;
    let mut out = ParityRows {
        slots: Vec::new(),
        row_ends: Vec::new(),
        columns: Vec::new(),
    };
    let mut full_count = 0usize;
    let mut schedules: Vec<Option<std::rc::Rc<[Mask]>>> = vec![None; degree as usize + 1];
    // as in `visit_macaulay_rows_counted`
    let mut tally = bitop_tally::Pending::default();
    for (i, p) in polys.iter().enumerate() {
        tally.word_ops += p.terms.len() as u64;
        let pdeg = p
            .terms
            .iter()
            .map(|t| t.mask.count_ones())
            .max()
            .unwrap_or(0);
        if pdeg > degree {
            continue;
        }
        let gap = (degree - pdeg) as usize;
        let multipliers = schedules[gap].get_or_insert_with(|| {
            if multiplier_mask == all_variable_mask(n_vars) {
                monomials_up_to_mask(multiplier_mask, gap as u32).into()
            } else {
                cached_monomials_up_to_mask(multiplier_mask, gap as u32)
            }
        });
        let charge = 2 * p.terms.len() as u64 + bitop_tally::sort_cost(p.terms.len());
        for &mult in multipliers.iter() {
            let pruned = criterion.is_some_and(|c| c.prunes(i, mult));
            tally.hash_probes += u64::from(criterion.is_some());
            if pruned {
                continue;
            }
            tally.word_ops += charge;
            ids.clear();
            ids.extend(p.terms.iter().map(|t| {
                let s = map.slot(t.mask | mult);
                parity[(s / 64) as usize] ^= 1u64 << (s % 64);
                s
            }));
            let start = out.slots.len();
            for (&s, t) in ids.iter().zip(p.terms.iter()) {
                let (w, b) = ((s / 64) as usize, 1u64 << (s % 64));
                if parity[w] & b != 0 {
                    parity[w] &= !b;
                    out.slots.push(s);
                    if seen[w] & b == 0 {
                        seen[w] |= b;
                        out.columns.push((t.mask | mult, s));
                    }
                }
            }
            let kept = out.slots.len() - start;
            if kept != 0 {
                full_count += 1;
                tally.word_ops += kept as u64;
                out.row_ends.push(out.slots.len());
            }
            if full_count > row_cap {
                for &(_, s) in &out.columns {
                    seen[(s / 64) as usize] &= !(1u64 << (s % 64));
                }
                return ParityOutcome::TooManyRows;
            }
        }
    }
    ParityOutcome::Rows(out)
}

/// The cold-layout half of [`build_macaulay_packed`] on the parity
/// generator.  `None` inside `Some` is the old builder's `None` (a cap);
/// an outer `None` asks the caller to run the old builder.
#[allow(clippy::too_many_arguments)]
fn build_macaulay_packed_parity<P: Default + ParityPack>(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    reuse_layout: bool,
    f5: Option<&F5Criterion>,
    rows_pruned: u64,
    criterion_word_ops: u64,
    layout_key: (Mask, u32, bool),
    subprofile: bool,
) -> Option<Option<BuiltMacaulay<P>>> {
    let map = SlotMap::new(n_vars, degree)?;
    let support = polys
        .iter()
        .flat_map(|p| p.terms.iter())
        .fold(multiplier_mask, |acc, t| acc | t.mask);
    if support & !all_variable_mask(n_vars) != 0 {
        return None;
    }
    let finish = |columns: Vec<Mask>, matrix: P| BuiltMacaulay {
        columns,
        matrix,
        rows_pruned,
        criterion_word_ops,
    };
    let mut fresh = None;
    PARITY_SCRATCH.with(|cell| {
        let mut guard = cell.try_borrow_mut().ok();
        let scratch: &mut ParityScratch = match guard.as_deref_mut() {
            Some(scratch) => scratch,
            None => fresh.get_or_insert_with(ParityScratch::default),
        };
        let rows_started = subprofile.then(std::time::Instant::now);
        let mut rows = match parity_rows_with_mask(
            polys,
            n_vars,
            degree,
            multiplier_mask,
            f5,
            &map,
            scratch,
        ) {
            ParityOutcome::TooManyRows => return Some(None),
            ParityOutcome::Rows(rows) => rows,
        };
        if let Some(started) = rows_started {
            F4_BUILD_ROWS_NS.fetch_add(
                started.elapsed().as_nanos() as u64,
                std::sync::atomic::Ordering::Relaxed,
            );
        }
        let clear_seen = |scratch: &mut ParityScratch, rows: &ParityRows| {
            for &(_, s) in &rows.columns {
                scratch.seen[(s / 64) as usize] &= !(1u64 << (s % 64));
            }
        };
        if rows.row_ends.is_empty() {
            clear_seen(scratch, &rows);
            return Some(Some(finish(Vec::new(), P::default())));
        }
        let pack_started = subprofile.then(std::time::Instant::now);
        if reuse_layout {
            f4_layout_count(false);
        }
        clear_seen(scratch, &rows);
        // `macaulay_columns`'s charges and cap
        let nonzeros = rows.slots.len();
        if rows.row_ends.len() <= 1 {
            bitop_tally::word_ops(2 * nonzeros as u64 + bitop_tally::sort_cost(nonzeros));
        } else {
            bitop_tally::hash_probes(nonzeros as u64);
        }
        if rows.columns.len() > max_f4_cols() {
            return Some(None);
        }
        let mut columns = std::mem::take(&mut rows.columns);
        bitop_tally::word_ops(columns.len() as u64 + bitop_tally::sort_cost(columns.len()));
        columns
            .sort_unstable_by_key(|&(m, _)| std::cmp::Reverse(mono_key(F2BoolMono::from_mask(m))));
        for (column, &(_, s)) in columns.iter().enumerate() {
            scratch.slot_col[s as usize] = column as u32;
        }
        let cols: Vec<Mask> = columns.iter().map(|&(m, _)| m).collect();
        let layout = std::rc::Rc::new(F4ColumnLayout::new(cols));
        // `pack_rows_with_layout`'s charges (no verification on a cold build)
        let words = layout.columns.len().div_ceil(64);
        {
            let mut tally = bitop_tally::Pending::default();
            tally.word_ops += (rows.row_ends.len() * words + nonzeros) as u64;
            tally.lookup(layout.index.hashed(), nonzeros as u64);
        }
        let matrix = P::pack_slot_rows(words, &scratch.slot_col, &rows);
        if reuse_layout {
            F4_LAYOUTS.with(|layouts| {
                let mut layouts = layouts.borrow_mut();
                let retained_columns: usize =
                    layouts.values().map(|layout| layout.columns.len()).sum();
                if layouts.len() >= 128
                    || retained_columns.saturating_add(layout.columns.len()) > 200_000
                {
                    layouts.clear();
                }
                layouts.insert(layout_key, layout.clone());
            });
        }
        if let Some(started) = pack_started {
            F4_BUILD_PACK_NS.fetch_add(
                started.elapsed().as_nanos() as u64,
                std::sync::atomic::Ordering::Relaxed,
            );
        }
        Some(Some(finish(layout.columns.clone(), matrix)))
    })
}

fn build_macaulay_packed<P: Default + ParityPack>(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
    multiplier_mask: Mask,
    reuse_layout: bool,
    criterion: RowCriterion,
    pack: impl Fn(&[Vec<Mask>], &F4ColumnLayout, bool) -> Option<P>,
    direct: Option<F4DirectPacker<P>>,
) -> Option<BuiltMacaulay<P>> {
    static SUBPROFILE: std::sync::OnceLock<Option<String>> = std::sync::OnceLock::new();
    let subprofile = env_is("KIC_F4_BUILD_SUBPROFILE", &SUBPROFILE).as_deref() == Some("1");
    let rows_started = subprofile.then(std::time::Instant::now);
    let f5 = match criterion {
        RowCriterion::None => None,
        RowCriterion::F5 => Some(F5Criterion::new(polys, n_vars, degree, multiplier_mask)),
    };
    // Pruned *multipliers*: a pruned product that would have been the
    // empty row (possible in the Boolean ring, rare) is counted too, since
    // deciding that would cost the row construction the criterion saves.
    let (rows_pruned, criterion_word_ops) = f5
        .as_ref()
        .map(|c| (c.pruned_count(), c.word_ops()))
        .unwrap_or((0, 0));
    if reuse_layout {
        if let Some(direct) = direct {
            let key = (multiplier_mask, degree, criterion == RowCriterion::F5);
            if let Some(layout) = cached_f4_layout(key) {
                if let Some(matrix) =
                    direct(polys, n_vars, degree, multiplier_mask, &layout, f5.as_ref())
                {
                    f4_layout_count(true);
                    return Some(BuiltMacaulay {
                        columns: layout.columns.clone(),
                        matrix,
                        rows_pruned,
                        criterion_word_ops,
                    });
                }
                F4_LAYOUTS.with(|layouts| {
                    layouts.borrow_mut().remove(&key);
                });
            }
        }
    }
    let parity_key = (multiplier_mask, degree, criterion == RowCriterion::F5);
    if parity_rows_enabled() && (!reuse_layout || cached_f4_layout(parity_key).is_none()) {
        if let Some(built) = build_macaulay_packed_parity(
            polys,
            n_vars,
            degree,
            multiplier_mask,
            reuse_layout,
            f5.as_ref(),
            rows_pruned,
            criterion_word_ops,
            parity_key,
            subprofile,
        ) {
            return built;
        }
    }
    let rows_monos =
        macaulay_rows_monos_with_mask(polys, n_vars, degree, multiplier_mask, f5.as_ref())?;
    if let Some(started) = rows_started {
        F4_BUILD_ROWS_NS.fetch_add(
            started.elapsed().as_nanos() as u64,
            std::sync::atomic::Ordering::Relaxed,
        );
    }
    let finish = |columns: Vec<Mask>, matrix: P| BuiltMacaulay {
        columns,
        matrix,
        rows_pruned,
        criterion_word_ops,
    };
    if rows_monos.is_empty() {
        return Some(finish(Vec::new(), P::default()));
    }
    let pack_started = subprofile.then(std::time::Instant::now);

    let layout_key = (multiplier_mask, degree, criterion == RowCriterion::F5);
    if reuse_layout {
        let cached = cached_f4_layout(layout_key);
        if let Some(layout) = cached {
            if let Some(matrix) = pack(&rows_monos, &layout, true) {
                f4_layout_count(true);
                if let Some(started) = pack_started {
                    F4_BUILD_PACK_NS.fetch_add(
                        started.elapsed().as_nanos() as u64,
                        std::sync::atomic::Ordering::Relaxed,
                    );
                }
                return Some(finish(layout.columns.clone(), matrix));
            }
        }
        f4_layout_count(false);
    }

    let cols: Vec<Mask> = macaulay_columns(&rows_monos)?;
    let layout = std::rc::Rc::new(F4ColumnLayout::new(cols));
    let matrix = pack(&rows_monos, &layout, false)?;
    if reuse_layout {
        F4_LAYOUTS.with(|layouts| {
            let mut layouts = layouts.borrow_mut();
            let retained_columns: usize = layouts.values().map(|layout| layout.columns.len()).sum();
            if layouts.len() >= 128
                || retained_columns.saturating_add(layout.columns.len()) > 200_000
            {
                layouts.clear();
            }
            layouts.insert(layout_key, layout.clone());
        });
    }
    if let Some(started) = pack_started {
        F4_BUILD_PACK_NS.fetch_add(
            started.elapsed().as_nanos() as u64,
            std::sync::atomic::Ordering::Relaxed,
        );
    }
    Some(finish(layout.columns.clone(), matrix))
}

/// Reduced row echelon form over `F_2`; returns the rank, with the
/// pivot rows moved to the front of `matrix`.
/// Process-wide total of 64-bit word XORs performed by every Boolean
/// Macaulay reduction, counted or not.  It exists so a caller that
/// drives a whole splitting solve through [`solve_boolean_system`] —
/// which reduces at every node without returning a count — can still
/// price the solve exactly: read it before and after.
pub static F4_WORD_OPS_TOTAL: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

static F4_LAYOUT_HITS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static F4_LAYOUT_MISSES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

#[cfg(test)]
thread_local! {
    /// This thread's layout hits and misses since its last
    /// [`f4_layout_stats_reset`]: the process-wide counters are shared by
    /// tests running in parallel, so tests compare these instead.
    static F4_LAYOUT_THREAD_STATS: std::cell::Cell<(u64, u64)> =
        const { std::cell::Cell::new((0, 0)) };
}

/// Counts one layout-cache hit (`true`) or miss (`false`).
#[inline]
fn f4_layout_count(hit: bool) {
    let counter = if hit {
        &F4_LAYOUT_HITS
    } else {
        &F4_LAYOUT_MISSES
    };
    counter.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    #[cfg(test)]
    F4_LAYOUT_THREAD_STATS.with(|c| {
        let (h, m) = c.get();
        c.set(if hit { (h + 1, m) } else { (h, m + 1) });
    });
}

/// [`f4_layout_stats`] of the calling thread only (tests).
#[cfg(test)]
fn f4_layout_stats_thread() -> (u64, u64) {
    F4_LAYOUT_THREAD_STATS.with(|c| c.get())
}
static F4_DIRECT_FUSED_PACK: std::sync::atomic::AtomicBool =
    std::sync::atomic::AtomicBool::new(false);
static F4_SUPPORT_LOCAL_STREAM: std::sync::atomic::AtomicBool =
    std::sync::atomic::AtomicBool::new(false);
static F4_SUPPORT_LOCAL_BITMAP_COLUMNS: std::sync::atomic::AtomicBool =
    std::sync::atomic::AtomicBool::new(false);
thread_local! {
    // The profile API is for a single-threaded solve. A process-global flag
    // also counted unrelated solves running on other test/worker threads.
    static F4_SUPPORT_LOCAL_PROFILE_ENABLED: std::cell::Cell<bool> =
        const { std::cell::Cell::new(false) };
}
static F4_INHERITED_BASIS_PROFILE_ENABLED: std::sync::atomic::AtomicBool =
    std::sync::atomic::AtomicBool::new(false);
mod inherited_basis_counters {
    use std::sync::atomic::AtomicU64;
    pub(super) static ROOT_CALLS: AtomicU64 = AtomicU64::new(0);
    pub(super) static ROOT_NS: AtomicU64 = AtomicU64::new(0);
    pub(super) static SPECIALISE_CALLS: AtomicU64 = AtomicU64::new(0);
    pub(super) static SPECIALISE_TOTAL_NS: AtomicU64 = AtomicU64::new(0);
    pub(super) static CHILD_PREP_NS: AtomicU64 = AtomicU64::new(0);
    pub(super) static BASIS_SPECIALISE_CALLS: AtomicU64 = AtomicU64::new(0);
    pub(super) static BASIS_SPECIALISE_NS: AtomicU64 = AtomicU64::new(0);

    pub(super) fn all() -> [&'static AtomicU64; 7] {
        [
            &ROOT_CALLS,
            &ROOT_NS,
            &SPECIALISE_CALLS,
            &SPECIALISE_TOTAL_NS,
            &CHILD_PREP_NS,
            &BASIS_SPECIALISE_CALLS,
            &BASIS_SPECIALISE_NS,
        ]
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct InheritedBasisProfile {
    pub root_calls: u64,
    pub root_ns: u64,
    pub specialise_calls: u64,
    pub specialise_total_ns: u64,
    pub child_prep_ns: u64,
    pub basis_specialise_calls: u64,
    pub basis_specialise_ns: u64,
}
mod support_local_counters {
    use std::sync::atomic::AtomicU64;
    pub(super) static CALLS: AtomicU64 = AtomicU64::new(0);
    pub(super) static DELEGATED: AtomicU64 = AtomicU64::new(0);
    pub(super) static ROWS_NS: AtomicU64 = AtomicU64::new(0);
    pub(super) static COLUMNS_NS: AtomicU64 = AtomicU64::new(0);
    pub(super) static PACK_NS: AtomicU64 = AtomicU64::new(0);
    pub(super) static ROWS: AtomicU64 = AtomicU64::new(0);
    pub(super) static COLUMNS: AtomicU64 = AtomicU64::new(0);

    pub(super) fn all() -> [&'static AtomicU64; 7] {
        [
            &CALLS,
            &DELEGATED,
            &ROWS_NS,
            &COLUMNS_NS,
            &PACK_NS,
            &ROWS,
            &COLUMNS,
        ]
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct SupportLocalBuildProfile {
    pub calls: u64,
    pub delegated: u64,
    pub rows_ns: u64,
    pub columns_ns: u64,
    pub pack_ns: u64,
    pub rows: u64,
    pub columns: u64,
}
static F4_BUILD_ROWS_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static F4_BUILD_PACK_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
struct F4ColumnLayout {
    columns: Vec<Mask>,
    index: F4ColumnIndex,
}

impl F4ColumnLayout {
    fn new(columns: Vec<Mask>) -> Self {
        let index = if std::env::var("KIC_F4_STD_COLUMN_HASH").as_deref() == Ok("1") {
            bitop_tally::hash_probes(columns.len() as u64);
            F4ColumnIndex::Standard(
                columns
                    .iter()
                    .enumerate()
                    .map(|(column, &monomial)| (monomial, column))
                    .collect(),
            )
        } else if let Some(dense) = (std::env::var("KIC_F4_HASH_COLUMN_INDEX").as_deref()
            != Ok("1"))
        .then(|| F4ColumnIndex::dense(&columns))
        .flatten()
        {
            dense
        } else {
            bitop_tally::hash_probes(columns.len() as u64);
            let mut index = FastColumnMap::with_capacity_and_hasher(
                columns.len(),
                std::hash::BuildHasherDefault::default(),
            );
            index.extend(
                columns
                    .iter()
                    .enumerate()
                    .map(|(column, &monomial)| (monomial, column)),
            );
            F4ColumnIndex::Fast(F4FastColumnIndex::Hashed(index))
        };
        Self { columns, index }
    }
}

enum F4ColumnIndex {
    Standard(std::collections::HashMap<Mask, usize>),
    Fast(F4FastColumnIndex),
}

// Nest the fast representations so the outer enum retains the original
// hash-only metadata size, including on high-bit fallback layouts.
enum F4FastColumnIndex {
    Hashed(FastColumnMap),
    Dense(Vec<u16>),
}

impl F4ColumnIndex {
    /// Direct lookup only when it uses at most the entry bytes the hash
    /// map must store, excluding its spare buckets and control bytes.
    /// High-bit or sparse ranges fall back before allocating a table.
    fn dense(columns: &[Mask]) -> Option<Self> {
        Self::dense_table(columns).map(|index| Self::Fast(F4FastColumnIndex::Dense(index)))
    }

    fn dense_table(columns: &[Mask]) -> Option<Vec<u16>> {
        if columns.len() > u16::MAX as usize {
            return None;
        }
        let slots = usize::try_from(columns.iter().copied().max()?)
            .ok()?
            .checked_add(1)?;
        let bytes = slots.checked_mul(std::mem::size_of::<u16>())?;
        let hash_entry_bytes = columns
            .len()
            .checked_mul(std::mem::size_of::<(u64, usize)>())?;
        if bytes > hash_entry_bytes {
            return None;
        }
        // the scan for the largest mask, the cleared table (four `u16`
        // slots a word) and one write a column
        bitop_tally::word_ops(2 * columns.len() as u64 + (slots as u64).div_ceil(4));
        let mut index = vec![u16::MAX; slots];
        for (column, &monomial) in columns.iter().enumerate() {
            index[monomial as usize] = column as u16;
        }
        Some(index)
    }

    /// Whether a lookup is a hash probe (else one word operation).
    fn hashed(&self) -> bool {
        !matches!(self, Self::Fast(F4FastColumnIndex::Dense(_)))
    }

    fn get(&self, monomial: &Mask) -> Option<usize> {
        match self {
            Self::Standard(index) => index.get(monomial).copied(),
            Self::Fast(F4FastColumnIndex::Hashed(index)) => index.get(monomial).copied(),
            Self::Fast(F4FastColumnIndex::Dense(index)) => index
                .get(usize::try_from(*monomial).ok()?)
                .copied()
                .filter(|&column| column != u16::MAX)
                .map(usize::from),
        }
    }
}

type FastColumnMap = crate::cryptanalysis::fx_hash::MaskMap<usize>;
thread_local! {
    /// Keyed by multiplier mask, degree and whether the F5 criterion
    /// selected the rows: pruning changes which monomials occur.
    static F4_LAYOUTS: std::cell::RefCell<std::collections::HashMap<
        (Mask, u32, bool),
        std::rc::Rc<F4ColumnLayout>,
    >> = std::cell::RefCell::new(std::collections::HashMap::new());
}

/// A cached layout must obey the current column cap just like a fresh one.
/// Reject only the cache entry: a changed system may have smaller support
/// that the ordinary builder can still accept under the new cap.
fn cached_f4_layout(key: (Mask, u32, bool)) -> Option<std::rc::Rc<F4ColumnLayout>> {
    let column_cap = max_f4_cols();
    F4_LAYOUTS.with(|layouts| {
        layouts
            .borrow()
            .get(&key)
            .filter(|layout| layout.columns.len() <= column_cap)
            .cloned()
    })
}

/// Exact column-layout reuse counts since the last reset.
pub fn f4_layout_stats() -> (u64, u64) {
    use std::sync::atomic::Ordering::Relaxed;
    (F4_LAYOUT_HITS.load(Relaxed), F4_LAYOUT_MISSES.load(Relaxed))
}

pub fn f4_layout_stats_reset() {
    use std::sync::atomic::Ordering::Relaxed;
    F4_LAYOUT_HITS.store(0, Relaxed);
    F4_LAYOUT_MISSES.store(0, Relaxed);
    #[cfg(test)]
    F4_LAYOUT_THREAD_STATS.with(|c| c.set((0, 0)));
    F4_LAYOUTS.with(|layouts| layouts.borrow_mut().clear());
}

/// Opt-in direct parity packing for inherited F4 cached-layout hits.
/// Set before a single-threaded diagnostic solve; the default is sorted.
pub fn set_f4_direct_fused_pack(enabled: bool) {
    F4_DIRECT_FUSED_PACK.store(enabled, std::sync::atomic::Ordering::Relaxed);
}

/// Opt-in shared-scratch construction for inherited F4 support-local rows.
/// Set before a single-threaded diagnostic solve; the default is historical.
pub fn set_f4_support_local_stream(enabled: bool) {
    F4_SUPPORT_LOCAL_STREAM.store(enabled, std::sync::atomic::Ordering::Relaxed);
}

/// Opt-in exact bitmap column collection for support-local Macaulay rows.
pub fn set_f4_support_local_bitmap_columns(enabled: bool) {
    F4_SUPPORT_LOCAL_BITMAP_COLUMNS.store(enabled, std::sync::atomic::Ordering::Relaxed);
}

/// Enable nested support-local build timers before a single-threaded solve.
pub fn set_f4_support_local_profile(enabled: bool) {
    F4_SUPPORT_LOCAL_PROFILE_ENABLED.with(|flag| flag.set(enabled));
}

pub fn support_local_build_profile_reset() {
    for counter in support_local_counters::all() {
        counter.store(0, std::sync::atomic::Ordering::Relaxed);
    }
}

pub fn support_local_build_profile() -> SupportLocalBuildProfile {
    use std::sync::atomic::Ordering::Relaxed;
    SupportLocalBuildProfile {
        calls: support_local_counters::CALLS.load(Relaxed),
        delegated: support_local_counters::DELEGATED.load(Relaxed),
        rows_ns: support_local_counters::ROWS_NS.load(Relaxed),
        columns_ns: support_local_counters::COLUMNS_NS.load(Relaxed),
        pack_ns: support_local_counters::PACK_NS.load(Relaxed),
        rows: support_local_counters::ROWS.load(Relaxed),
        columns: support_local_counters::COLUMNS.load(Relaxed),
    }
}

/// Enable nested inherited-basis timers before a single-threaded solve.
pub fn set_f4_inherited_basis_profile(enabled: bool) {
    F4_INHERITED_BASIS_PROFILE_ENABLED.store(enabled, std::sync::atomic::Ordering::Relaxed);
}

pub fn inherited_basis_profile_reset() {
    for counter in inherited_basis_counters::all() {
        counter.store(0, std::sync::atomic::Ordering::Relaxed);
    }
}

pub fn inherited_basis_profile() -> InheritedBasisProfile {
    use std::sync::atomic::Ordering::Relaxed;
    InheritedBasisProfile {
        root_calls: inherited_basis_counters::ROOT_CALLS.load(Relaxed),
        root_ns: inherited_basis_counters::ROOT_NS.load(Relaxed),
        specialise_calls: inherited_basis_counters::SPECIALISE_CALLS.load(Relaxed),
        specialise_total_ns: inherited_basis_counters::SPECIALISE_TOTAL_NS.load(Relaxed),
        child_prep_ns: inherited_basis_counters::CHILD_PREP_NS.load(Relaxed),
        basis_specialise_calls: inherited_basis_counters::BASIS_SPECIALISE_CALLS.load(Relaxed),
        basis_specialise_ns: inherited_basis_counters::BASIS_SPECIALISE_NS.load(Relaxed),
    }
}

pub fn f4_build_subprofile() -> (u64, u64) {
    use std::sync::atomic::Ordering::Relaxed;
    (
        F4_BUILD_ROWS_NS.load(Relaxed),
        F4_BUILD_PACK_NS.load(Relaxed),
    )
}

pub fn f4_build_subprofile_reset() {
    use std::sync::atomic::Ordering::Relaxed;
    F4_BUILD_ROWS_NS.store(0, Relaxed);
    F4_BUILD_PACK_NS.store(0, Relaxed);
}

/// The current value of [`F4_WORD_OPS_TOTAL`].
pub fn f4_word_ops_total() -> u64 {
    F4_WORD_OPS_TOTAL.load(std::sync::atomic::Ordering::Relaxed)
}

thread_local! {
    static F4_WORD_OPS_THREAD: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// Charge `word_ops` to the process-wide total and to the calling
/// thread's own total.
fn charge_word_ops(word_ops: u64) {
    F4_WORD_OPS_TOTAL.fetch_add(word_ops, std::sync::atomic::Ordering::Relaxed);
    F4_WORD_OPS_THREAD.with(|c| c.set(c.get().wrapping_add(word_ops)));
}

/// Word operations charged by Boolean Macaulay reductions **on the calling
/// thread** since it started.  The process-wide counters serve a run that
/// solves on several threads; this one serves a scoped measurement — read
/// before and after — that must not see other threads' work, such as a
/// test binary running its cases in parallel.
pub fn f4_word_ops_thread() -> u64 {
    F4_WORD_OPS_THREAD.with(|c| c.get())
}

/// The per-thread work counters a solve charges, read together: what a
/// parallel solve's worker did, handed back to the thread that asked.
#[derive(Clone, Copy, Default)]
struct ThreadWork {
    f4_word_ops: u64,
    harvest: (u64, u64),
    rows_generated: (u64, u64),
    root_elimination: u64,
    gate_first: (u64, u64),
    tally: bitop_tally::Tally,
}

impl ThreadWork {
    fn now() -> Self {
        ThreadWork {
            f4_word_ops: f4_word_ops_thread(),
            harvest: linear_harvest_counts_thread(),
            rows_generated: crate::cryptanalysis::inherited_f4::f4_rows_generated_thread(),
            root_elimination: crate::cryptanalysis::inherited_f4::f4_root_elimination_thread(),
            gate_first: gate_first_skips_thread(),
            tally: bitop_tally::snapshot(),
        }
    }

    /// The work done between `before` and now on this thread.
    fn since(before: Self) -> Self {
        let now = Self::now();
        let sub = |a: (u64, u64), b: (u64, u64)| (a.0.wrapping_sub(b.0), a.1.wrapping_sub(b.1));
        ThreadWork {
            f4_word_ops: now.f4_word_ops.wrapping_sub(before.f4_word_ops),
            harvest: sub(now.harvest, before.harvest),
            rows_generated: sub(now.rows_generated, before.rows_generated),
            root_elimination: now.root_elimination.wrapping_sub(before.root_elimination),
            gate_first: sub(now.gate_first, before.gate_first),
            tally: now.tally.since(before.tally),
        }
    }

    /// Add `self` to this thread's counters.  The process-wide word-op
    /// total already holds it: the worker charged it there.
    fn credit(self) {
        F4_WORD_OPS_THREAD.with(|c| c.set(c.get().wrapping_add(self.f4_word_ops)));
        LINEAR_HARVEST_COUNTS.with(|c| {
            let (a, b) = c.get();
            c.set((
                a.wrapping_add(self.harvest.0),
                b.wrapping_add(self.harvest.1),
            ));
        });
        crate::cryptanalysis::inherited_f4::credit_rows_generated(
            self.rows_generated.0,
            self.rows_generated.1,
        );
        crate::cryptanalysis::inherited_f4::credit_root_elimination(self.root_elimination);
        GATE_FIRST_SKIPS.with(|c| {
            let (a, b) = c.get();
            c.set((
                a.wrapping_add(self.gate_first.0),
                b.wrapping_add(self.gate_first.1),
            ));
        });
        bitop_tally::credit(self.tally);
    }
}

pub(crate) fn rref_f2(matrix: &mut [Vec<u64>], n_cols: usize) -> usize {
    let mut count = 0u64;
    let rank = rref_f2_counted(matrix, n_cols, &mut count);
    charge_word_ops(count);
    rank
}

/// [`rref_f2`], accumulating the 64-bit word XORs it performs into
/// `word_ops`.
fn rref_f2_suffix_counted(matrix: &mut [Vec<u64>], n_cols: usize, word_ops: &mut u64) -> usize {
    echelon_f2_suffix_counted(matrix, n_cols, word_ops, true)
}

/// Column-at-a-time elimination.  With `reduce_above` the result is the
/// reduced row echelon form; without it, rows already holding a pivot are
/// left alone and the result is a row echelon form — distinct leading
/// columns, no back-substitution — at roughly half the XORs.
fn echelon_f2_suffix_counted(
    matrix: &mut [Vec<u64>],
    n_cols: usize,
    word_ops: &mut u64,
    reduce_above: bool,
) -> usize {
    echelon_f2_suffix_observed(matrix, n_cols, word_ops, reduce_above, None)
        .expect("unobserved suffix elimination cannot be cancelled")
}

fn echelon_f2_suffix_observed(
    matrix: &mut [Vec<u64>],
    n_cols: usize,
    word_ops: &mut u64,
    reduce_above: bool,
    mut observer: Option<&mut algebra_trace::Session<'_>>,
) -> Result<usize, algebra_trace::TraceStop> {
    let words = n_cols.div_ceil(64);
    let mut pivot_row = 0usize;
    // `bitop/v1` word operations besides the XORs: every bit test of the
    // pivot searches and of the rows each pivot is cleared from, and the
    // swap; charged to this thread's tally once
    let mut aux = 0u64;
    let result = (|| {
        for c in 0..n_cols {
            let (w, bit) = (c / 64, 1u64 << (c % 64));
            let mut piv = None;
            for (r, row) in matrix.iter().enumerate().skip(pivot_row) {
                if let Some(trace) = observer.as_deref_mut() {
                    trace.poll(1)?;
                }
                if row[w] & bit != 0 {
                    piv = Some(r);
                    break;
                }
            }
            if let Some(trace) = observer.as_deref_mut() {
                trace.pivot(c, pivot_row, piv)?;
            }
            let piv = match piv {
                Some(p) => p,
                None => {
                    aux += (matrix.len() - pivot_row) as u64;
                    continue;
                }
            };
            aux += (piv - pivot_row + 2) as u64
                + if reduce_above {
                    matrix.len() - 1
                } else {
                    matrix.len() - pivot_row - 1
                } as u64;
            if let Some(trace) = observer.as_deref_mut() {
                trace.poll(1)?;
            }
            matrix.swap(pivot_row, piv);
            if let Some(trace) = observer.as_deref_mut() {
                trace.swapped(pivot_row, piv)?;
            }
            // Earlier columns of this pivot row are zero: previous pivots
            // eliminated them, and skipped columns were zero in all remaining
            // rows. Whole words before w therefore need no XOR. Separating the
            // pivot borrow also lets LLVM vectorize the contiguous suffix.
            let (before, rest) = matrix.split_at_mut(pivot_row);
            let (pivot, after) = rest.split_first_mut().unwrap();
            let above = if reduce_above { before.len() } else { 0 };
            for (slot, row) in before[..above].iter_mut().enumerate().chain(
                after
                    .iter_mut()
                    .enumerate()
                    .map(|(i, row)| (pivot_row + 1 + i, row)),
            ) {
                if let Some(trace) = observer.as_deref_mut() {
                    trace.poll(1)?;
                }
                if row[w] & bit != 0 {
                    if let Some(trace) = observer.as_deref_mut() {
                        trace.poll((words - w) as u64)?;
                    }
                    for (dst, &src) in row[w..words].iter_mut().zip(&pivot[w..words]) {
                        *dst ^= src;
                    }
                    *word_ops += (words - w) as u64;
                    if let Some(trace) = observer.as_deref_mut() {
                        trace.xored(slot, pivot_row, w, row)?;
                    }
                }
            }
            pivot_row += 1;
            if pivot_row == matrix.len() {
                break;
            }
        }
        Ok(pivot_row)
    })();
    bitop_tally::word_ops(aux);
    result
}

/// Method of Four Russians elimination over `F_2`. A small pivot block is
/// reduced together; its row combinations are materialized once, then each
/// non-pivot row clears the whole block with one suffix XOR. The default block
/// width is four and `KIC_F4_M4RI_BLOCK` permits bounded ablation runs. Pivot
/// rows and combination tables reuse a per-thread arena;
/// `KIC_F4_DISABLE_M4RI_SCRATCH=1` limits reuse to one matrix, while
/// `KIC_F4_M4RI_ALLOCATING=1` restores the allocating implementation.
fn rref_f2_m4ri_counted(matrix: &mut [Vec<u64>], n_cols: usize, word_ops: &mut u64) -> usize {
    echelon_f2_m4ri_counted(matrix, n_cols, word_ops, true)
}

/// Four Russians elimination; `reduce_above` selects the reduced form
/// (every row cleared on the block's pivot columns) or the plain row
/// echelon form (only the rows below the block are cleared).
fn echelon_f2_m4ri_counted(
    matrix: &mut [Vec<u64>],
    n_cols: usize,
    word_ops: &mut u64,
    reduce_above: bool,
) -> usize {
    static BLOCK_WIDTH: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    let block_width = *BLOCK_WIDTH.get_or_init(|| {
        std::env::var("KIC_F4_M4RI_BLOCK")
            .ok()
            .and_then(|value| value.parse::<usize>().ok())
            .unwrap_or(4)
            .clamp(2, 10)
    });
    if std::env::var("KIC_F4_M4RI_ALLOCATING").as_deref() == Ok("1") {
        return echelon_f2_m4ri_allocating_counted(
            matrix,
            n_cols,
            word_ops,
            block_width,
            reduce_above,
        );
    }
    if std::env::var("KIC_F4_DISABLE_M4RI_SCRATCH").as_deref() == Ok("1") {
        let mut scratch = F4M4riScratch::default();
        return echelon_f2_m4ri_arena_counted(
            matrix,
            n_cols,
            word_ops,
            block_width,
            reduce_above,
            &mut scratch,
        );
    }
    F4_M4RI_SCRATCH.with(|scratch| {
        let mut scratch = scratch.borrow_mut();
        echelon_f2_m4ri_arena_counted(
            matrix,
            n_cols,
            word_ops,
            block_width,
            reduce_above,
            &mut scratch,
        )
    })
}

#[derive(Default)]
struct F4M4riScratch {
    pivot_columns: Vec<usize>,
    block_pivots: Vec<Vec<u64>>,
    table: Vec<u64>,
}

thread_local! {
    static F4_M4RI_SCRATCH: std::cell::RefCell<F4M4riScratch> =
        std::cell::RefCell::new(F4M4riScratch::default());
}

/// Target-row words per block below which the Four Russians table is
/// applied on one thread.
const M4RI_PARALLEL_WORDS: usize = 1 << 20;

fn echelon_f2_m4ri_arena_counted(
    matrix: &mut [Vec<u64>],
    n_cols: usize,
    word_ops: &mut u64,
    block_width: usize,
    reduce_above: bool,
    scratch: &mut F4M4riScratch,
) -> usize {
    echelon_f2_m4ri_arena_counted_with(
        matrix,
        n_cols,
        word_ops,
        block_width,
        reduce_above,
        scratch,
        M4RI_PARALLEL_WORDS,
    )
}

/// [`echelon_f2_m4ri_arena_counted`] with the parallel threshold as a
/// parameter, so a test can force the parallel table application on a
/// small matrix.
fn echelon_f2_m4ri_arena_counted_with(
    matrix: &mut [Vec<u64>],
    n_cols: usize,
    word_ops: &mut u64,
    block_width: usize,
    reduce_above: bool,
    scratch: &mut F4M4riScratch,
    parallel_words: usize,
) -> usize {
    let words = n_cols.div_ceil(64);
    let rows = matrix.len();
    scratch.pivot_columns.resize(block_width, 0);
    scratch.block_pivots.resize_with(block_width, Vec::new);
    for pivot in &mut scratch.block_pivots {
        pivot.resize(words, 0);
    }
    scratch.table.resize((1usize << block_width) * words, 0);
    let F4M4riScratch {
        pivot_columns,
        block_pivots,
        table,
    } = scratch;

    let mut pivot_row = 0usize;
    let mut column = 0usize;
    // `bitop/v1` word operations besides the XORs: the bit tests of the
    // pivot searches, of the earlier block rows and of each target row's
    // pattern, and the copy of each pivot into the block
    let mut aux = 0u64;
    while pivot_row < rows && column < n_cols {
        let block_start = pivot_row;
        let mut block_rows = 0usize;
        while block_rows < block_width && pivot_row < rows && column < n_cols {
            let next_pivot = block_start + block_rows;
            let (word, bit) = (column / 64, 1u64 << (column % 64));
            let mut found = None;
            for row in next_pivot..rows {
                aux += block_rows as u64 + 1;
                for (index, &pivot_column) in pivot_columns[..block_rows].iter().enumerate() {
                    let (pivot_word, pivot_bit) = (pivot_column / 64, 1u64 << (pivot_column % 64));
                    if matrix[row][pivot_word] & pivot_bit != 0 {
                        for (target, &source) in matrix[row][pivot_word..words]
                            .iter_mut()
                            .zip(&block_pivots[index][pivot_word..words])
                        {
                            *target ^= source;
                        }
                        *word_ops += (words - pivot_word) as u64;
                    }
                }
                if matrix[row][word] & bit != 0 {
                    found = Some(row);
                    break;
                }
            }
            if let Some(found) = found {
                aux += (words + block_rows) as u64;
                matrix.swap(next_pivot, found);
                block_pivots[block_rows].copy_from_slice(&matrix[next_pivot]);
                let (previous_pivots, current_pivots) = block_pivots.split_at_mut(block_rows);
                let pivot = &current_pivots[0];
                for previous in block_start..next_pivot {
                    if matrix[previous][word] & bit != 0 {
                        let block_index = previous - block_start;
                        for (target, &source) in matrix[previous][word..words]
                            .iter_mut()
                            .zip(&pivot[word..words])
                        {
                            *target ^= source;
                        }
                        for (target, &source) in previous_pivots[block_index][word..words]
                            .iter_mut()
                            .zip(&pivot[word..words])
                        {
                            *target ^= source;
                        }
                        *word_ops += 2 * (words - word) as u64;
                    }
                }
                pivot_columns[block_rows] = column;
                block_rows += 1;
            }
            column += 1;
        }
        if block_rows == 0 {
            break;
        }

        let first_word = pivot_columns[0] / 64;
        let suffix_words = words - first_word;
        let combinations = 1usize << block_rows;
        table[..suffix_words].fill(0);
        for mask in 1..combinations {
            let bit_index = mask.trailing_zeros() as usize;
            let previous = mask & (mask - 1);
            let pivot = &block_pivots[bit_index][first_word..words];
            let target_offset = mask * suffix_words;
            let source_offset = previous * suffix_words;
            for index in 0..suffix_words {
                table[target_offset + index] = table[source_offset + index] ^ pivot[index];
            }
            *word_ops += suffix_words as u64;
        }

        let first_target = if reduce_above {
            0
        } else {
            block_start + block_rows
        };
        // Each target row clears the whole block with one XOR of a table
        // row chosen by its own bits: independent across rows, so large
        // blocks run in parallel.  The XORs, and the count, are the same.
        let clear = |row: &mut Vec<u64>| -> u64 {
            let mut pattern = 0usize;
            for (index, &pivot_column) in pivot_columns[..block_rows].iter().enumerate() {
                if row[pivot_column / 64] & (1u64 << (pivot_column % 64)) != 0 {
                    pattern |= 1usize << index;
                }
            }
            if pattern == 0 {
                return 0;
            }
            let table_offset = pattern * suffix_words;
            for (target, &source) in row[first_word..words]
                .iter_mut()
                .zip(&table[table_offset..table_offset + suffix_words])
            {
                *target ^= source;
            }
            suffix_words as u64
        };
        let (head, tail) = matrix.split_at_mut(block_start);
        let above = &mut head[first_target.min(block_start)..];
        let below = &mut tail[block_rows..];
        aux += ((above.len() + below.len()) * (block_rows + 1)) as u64;
        if (above.len() + below.len()) * suffix_words >= parallel_words {
            use rayon::prelude::*;
            *word_ops += above
                .par_iter_mut()
                .chain(below.par_iter_mut())
                .map(clear)
                .sum::<u64>();
        } else {
            *word_ops += above
                .iter_mut()
                .chain(below.iter_mut())
                .map(clear)
                .sum::<u64>();
        }
        pivot_row += block_rows;
    }
    bitop_tally::word_ops(aux);
    pivot_row
}

/// Retained same-binary control for the pre-arena implementation.
fn echelon_f2_m4ri_allocating_counted(
    matrix: &mut [Vec<u64>],
    n_cols: usize,
    word_ops: &mut u64,
    block_width: usize,
    reduce_above: bool,
) -> usize {
    let words = n_cols.div_ceil(64);
    let rows = matrix.len();
    let mut pivot_row = 0usize;
    let mut column = 0usize;
    // as in `echelon_f2_m4ri_arena_counted_with`
    let mut aux = 0u64;
    while pivot_row < rows && column < n_cols {
        let block_start = pivot_row;
        let mut pivot_columns = Vec::with_capacity(block_width);
        let mut block_pivots: Vec<Vec<u64>> = Vec::with_capacity(block_width);
        while pivot_columns.len() < block_width && pivot_row < rows && column < n_cols {
            let next_pivot = block_start + pivot_columns.len();
            let (word, bit) = (column / 64, 1u64 << (column % 64));
            let mut found = None;
            for row in next_pivot..rows {
                aux += pivot_columns.len() as u64 + 1;
                for (index, &pivot_column) in pivot_columns.iter().enumerate() {
                    let (pivot_word, pivot_bit) = (pivot_column / 64, 1u64 << (pivot_column % 64));
                    if matrix[row][pivot_word] & pivot_bit != 0 {
                        for (target, source) in matrix[row][pivot_word..words]
                            .iter_mut()
                            .zip(&block_pivots[index][pivot_word..words])
                        {
                            *target ^= *source;
                        }
                        *word_ops += (words - pivot_word) as u64;
                    }
                }
                if matrix[row][word] & bit != 0 {
                    found = Some(row);
                    break;
                }
            }
            if let Some(found) = found {
                aux += (words + pivot_columns.len()) as u64;
                matrix.swap(next_pivot, found);
                let pivot = matrix[next_pivot].clone();
                for previous in block_start..next_pivot {
                    if matrix[previous][word] & bit != 0 {
                        let block_index = previous - block_start;
                        for (target, source) in matrix[previous][word..words]
                            .iter_mut()
                            .zip(&pivot[word..words])
                        {
                            *target ^= *source;
                        }
                        for (target, source) in block_pivots[block_index][word..words]
                            .iter_mut()
                            .zip(&pivot[word..words])
                        {
                            *target ^= *source;
                        }
                        *word_ops += 2 * (words - word) as u64;
                    }
                }
                pivot_columns.push(column);
                block_pivots.push(pivot);
            }
            column += 1;
        }
        if pivot_columns.is_empty() {
            break;
        }

        let block_rows = pivot_columns.len();
        let first_word = pivot_columns[0] / 64;
        let suffix_words = words - first_word;
        let combinations = 1usize << block_rows;
        let mut table = vec![0u64; combinations * suffix_words];
        for mask in 1..combinations {
            let bit = mask.trailing_zeros() as usize;
            let previous = mask & (mask - 1);
            let pivot = &block_pivots[bit][first_word..words];
            let target_offset = mask * suffix_words;
            let source_offset = previous * suffix_words;
            for index in 0..suffix_words {
                table[target_offset + index] = table[source_offset + index] ^ pivot[index];
            }
            *word_ops += suffix_words as u64;
        }

        let first_target = if reduce_above {
            0
        } else {
            block_start + block_rows
        };
        for row in first_target..rows {
            if (block_start..block_start + block_rows).contains(&row) {
                continue;
            }
            aux += block_rows as u64 + 1;
            let mut pattern = 0usize;
            for (index, &pivot_column) in pivot_columns.iter().enumerate() {
                if matrix[row][pivot_column / 64] & (1u64 << (pivot_column % 64)) != 0 {
                    pattern |= 1usize << index;
                }
            }
            if pattern != 0 {
                let table_offset = pattern * suffix_words;
                for (target, source) in matrix[row][first_word..words]
                    .iter_mut()
                    .zip(&table[table_offset..table_offset + suffix_words])
                {
                    *target ^= *source;
                }
                *word_ops += suffix_words as u64;
            }
        }
        pivot_row += block_rows;
    }
    bitop_tally::word_ops(aux);
    pivot_row
}

/// `KIC_F4_RREF_SUFFIX=1` pins the column-at-a-time kernel; read once, since
/// every tail reduction of the inherited engine passes through here.
fn suffix_kernel_forced() -> bool {
    static FORCED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *FORCED.get_or_init(|| std::env::var("KIC_F4_RREF_SUFFIX").as_deref() == Ok("1"))
}

/// `KIC_F4_KERNEL=legacy` keeps the reduced row echelon form on the
/// kernels below instead of [`crate::cryptanalysis::gf2_elim`]; read
/// once, as a same-binary control for the kernel swap.
fn legacy_rref_kernel() -> bool {
    static LEGACY: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *LEGACY.get_or_init(|| std::env::var("KIC_F4_KERNEL").as_deref() == Ok("legacy"))
}

// Two defaults of #1646 (`e49afb98f`, 2026-10-11) changed what the inherited
// engine counts: the row echelon form of a root went through the Four
// Russians kernel of `gf2_elim` (before, the column-at-a-time kernel's word
// XORs), and a child asked the node oracle before specialising its bases
// (before, after); the same change added the F6-IC gate's partial support
// refutation, which the pre-#1646 gate did not have.  Committed records made before then charge the old
// accounting; the replay audit turns this on for them (`ecbench::legacy`).
// Per thread.
thread_local! {
    static LEGACY_PRE_1646: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Count as the inherited engine did before #1646: echelon forms on the
/// column-at-a-time kernels, the node oracle asked after the specialisation.
/// `false` restores the normal choice.
pub fn set_legacy_pre_1646(on: bool) {
    LEGACY_PRE_1646.with(|c| c.set(on));
}

/// Whether [`set_legacy_pre_1646`] is in force on this thread.
pub(crate) fn legacy_pre_1646_active() -> bool {
    LEGACY_PRE_1646.with(|c| c.get())
}

/// Reduced row echelon form, which is unique: whichever kernel runs, the
/// matrix comes back the same, and only the time and the word XORs
/// charged differ.  Matrices of at least 128 rows and 256 columns go to
/// the Four Russians kernel of [`crate::cryptanalysis::gf2_elim`]
/// (`gf2_elim_bench` has it 1.5–4.5× faster on the oracle's own Macaulay
/// matrices); smaller ones stay on the column-at-a-time kernel, where a
/// table would cost more to build than it saves.
pub(crate) fn rref_uses_four_russians(rows: usize, n_cols: usize) -> bool {
    !legacy_rref_kernel() && !suffix_kernel_forced() && rows >= 128 && n_cols >= 256
}

pub(crate) fn rref_f2_counted(matrix: &mut [Vec<u64>], n_cols: usize, word_ops: &mut u64) -> usize {
    if rref_uses_four_russians(matrix.len(), n_cols) {
        return crate::cryptanalysis::gf2_elim::rref_counted(matrix, n_cols, word_ops);
    }
    rref_f2_legacy_counted(matrix, n_cols, word_ops)
}

/// The reduced row echelon form as it was computed before
/// [`crate::cryptanalysis::gf2_elim`]: the column-at-a-time kernel on
/// small or wide matrices, block-width-4 Four Russians otherwise.
pub(crate) fn rref_f2_legacy_counted(
    matrix: &mut [Vec<u64>],
    n_cols: usize,
    word_ops: &mut u64,
) -> usize {
    if suffix_kernel_forced()
        || matrix.len() < 128
        || n_cols < 256
        || n_cols > matrix.len().saturating_mul(4)
    {
        rref_f2_suffix_counted(matrix, n_cols, word_ops)
    } else {
        rref_f2_m4ri_counted(matrix, n_cols, word_ops)
    }
}

/// Row echelon form over `F_2` — distinct leading columns, no
/// back-substitution — with the pivot rows moved to the front; returns the
/// rank.  Same shape selection as [`rref_f2_counted`], same unit.  This is
/// all an inherited basis needs, and it is the cheaper half of an RREF.
pub(crate) fn echelon_f2_counted(
    matrix: &mut [Vec<u64>],
    n_cols: usize,
    word_ops: &mut u64,
) -> usize {
    // Same gate as `rref_f2_counted`: the Four Russians kernel of
    // `gf2_elim` for matrices from 128 × 256, where its tables pay for
    // themselves (`gf2_elim_bench`), and the legacy kernels below it.  The
    // inherited engine's root, the only echelon on the solving path,
    // previously never reached it.  `KIC_F4_KERNEL=legacy` is the control.
    if !legacy_rref_kernel()
        && !LEGACY_PRE_1646.with(|c| c.get())
        && !suffix_kernel_forced()
        && matrix.len() >= 128
        && n_cols >= 256
    {
        return crate::cryptanalysis::gf2_elim::echelon_counted(matrix, n_cols, word_ops);
    }
    if suffix_kernel_forced()
        || matrix.len() < 128
        || n_cols < 256
        || n_cols > matrix.len().saturating_mul(4)
    {
        echelon_f2_suffix_counted(matrix, n_cols, word_ops, false)
    } else {
        echelon_f2_m4ri_counted(matrix, n_cols, word_ops, false)
    }
}

#[cfg(test)]
#[path = "f4_rref_tests.rs"]
mod rref_tests;

#[path = "f4_trace.rs"]
mod f4_trace;
pub use f4_trace::{
    matrix_f4_f2_record, matrix_f4_f2_record_counted, matrix_f4_f2_replay,
    matrix_f4_f2_replay_checked, matrix_f4_f2_replay_counted, F4Trace, F4TraceStep, ReplayReject,
    DEFAULT_AUDIT,
};

// ── Macaulay profile / first fall degree ───────────────────────────

/// Rank measurement of one Macaulay matrix.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MacaulayProfile {
    /// Degree the matrix was built at.
    pub degree: u32,
    /// Rows actually constructed.
    pub rows: usize,
    /// Distinct monomials occurring, i.e. columns.
    pub cols: usize,
    /// Rank over `F_2`.
    pub rank: usize,
}

impl MacaulayProfile {
    /// `rows − rank`: the number of independent syzygies among the
    /// Macaulay-shifted equations at this degree.
    pub fn syzygies(&self) -> usize {
        self.rows.saturating_sub(self.rank)
    }
}

/// Rank profile of the Macaulay matrix of `polys` at one degree.
pub fn macaulay_profile(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
) -> Option<MacaulayProfile> {
    let (cols, mut matrix) = build_macaulay(polys, n_vars, degree)?;
    let rows = matrix.len();
    let rank = if matrix.is_empty() {
        0
    } else {
        rref_f2(&mut matrix, cols.len())
    };
    Some(MacaulayProfile {
        degree,
        rows,
        cols: cols.len(),
        rank,
    })
}

/// [`macaulay_profile`] via structured sparse elimination.
///
/// Same rank, different representation.  This matters more than the
/// solving-degree path does: the first fall degree is swept to `d_max`
/// whatever the system does, so it pays for the *highest* degree
/// requested rather than stopping at the one that resolves.  On the
/// `n = 5, m = 3` cell at `d_max = 7` that is 32 140 × 41 226 against
/// the 8 340 × 21 778 the solving degree stops at — about fourteen times
/// the dense work, and enough to dominate a sweep whose other half has
/// already been made fast.
pub fn macaulay_profile_sparse(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
) -> Option<MacaulayProfile> {
    use crate::cryptanalysis::sparse_macaulay::{eliminate_high_columns, low_column_start};

    let (cols, rows) = build_macaulay_sparse(polys, n_vars, degree)?;
    let n_cols = cols.len();
    let n_rows = rows.len();
    if n_cols == 0 {
        return Some(MacaulayProfile {
            degree,
            rows: 0,
            cols: 0,
            rank: 0,
        });
    }

    let low_start = low_column_start(&cols);
    let elim = eliminate_high_columns(rows, n_cols, low_start);

    let low_width = n_cols - low_start;
    let words = low_width.div_ceil(64).max(1);
    let mut low: Vec<Vec<u64>> = elim
        .linear_rows
        .iter()
        .map(|r| {
            let mut row = vec![0u64; words];
            for &c in r {
                let k = c as usize - low_start;
                row[k / 64] |= 1 << (k % 64);
            }
            row
        })
        .collect();
    let low_rank = if low.is_empty() {
        0
    } else {
        rref_f2(&mut low, low_width)
    };

    Some(MacaulayProfile {
        degree,
        rows: n_rows,
        cols: n_cols,
        rank: elim.high_rank + low_rank,
    })
}

/// Legacy name for a **rank-deficiency proxy**: the smallest `D >= 2`
/// with `rank < rows` and `rank < cols` in the original-generator matrix.
/// Row dependence alone does not certify a degree fall; this is not the
/// mathematical first fall degree. Duplicate equations can trigger it.
/// Returns the proxy (if observed) and the per-degree rank profiles.
pub fn first_fall_degree(
    polys: &[F2BoolPoly],
    n_vars: usize,
    d_max: u32,
) -> (Option<u32>, Vec<MacaulayProfile>) {
    let mut fall = None;
    let mut profiles = Vec::new();
    for d in 2..=d_max {
        let prof = match macaulay_profile_sparse(polys, n_vars, d) {
            Some(p) => p,
            None => break,
        };
        if fall.is_none() && prof.rank < prof.rows && prof.rank < prof.cols {
            fall = Some(d);
        }
        profiles.push(prof);
    }
    (fall, profiles)
}

// ── Solving degree ─────────────────────────────────────────────────

/// What bounded multiples of the original equations determine.
/// A refutation or full pinning is sufficient to decide this diagnostic.
/// Multi-solution SAT ideals may already have a complete Gröbner basis
/// while remaining unresolved by this test.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct SolvingProfile {
    /// Degree the matrix was built at.
    pub degree: u32,
    /// Rows constructed.
    pub rows: usize,
    /// Distinct monomials occurring, i.e. columns.
    pub cols: usize,
    /// Rank over `F_2`.
    pub rank: usize,
    /// Variables pinned outright by a reduced row of the form `v` or
    /// `v + 1`.
    pub vars_determined: usize,
    /// Variables actually occurring in the input system.  A variable
    /// that never occurs is free and can never be pinned, so it is
    /// excluded from the target rather than counted as a failure.
    pub vars_occurring: usize,
    /// A reduced row is the constant `1`: the system is refuted at this
    /// degree, which resolves it just as decisively as pinning every
    /// variable.
    pub refuted: bool,
}

impl SolvingProfile {
    /// Whether degree-`degree` linear algebra resolves the system with
    /// no splitting: either a refutation, or every occurring variable
    /// pinned.
    pub fn resolves(&self) -> bool {
        self.refuted || (self.vars_occurring > 0 && self.vars_determined == self.vars_occurring)
    }
}

/// Variables occurring in `polys`, as a bitmask.
pub(crate) fn occurring_vars(polys: &[F2BoolPoly]) -> Mask {
    // `bitop/v1`: one OR a term
    bitop_tally::word_ops(polys.iter().map(|p| p.terms.len() as u64).sum());
    polys
        .iter()
        .flat_map(|p| p.terms.iter())
        .fold(0 as Mask, |acc, t| acc | t.mask)
}

/// Total degree of a boolean system.
pub fn system_degree(polys: &[F2BoolPoly]) -> u32 {
    // `bitop/v1`: one popcount-and-compare a term
    bitop_tally::word_ops(polys.iter().map(|p| p.terms.len() as u64).sum());
    // Called at every node of the solver, and `count_ones` on the baseline
    // x86-64 target is a dozen-instruction bit trick; where the CPU has
    // `popcnt`, run the same scan compiled with it.  The loop is written
    // out so it is compiled inside the feature-enabled function (an
    // iterator chain compiles to a separate generic `fold` that would not
    // inherit the feature).  The result is identical either way.
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("popcnt") {
            // SAFETY: the feature was just detected on this CPU.
            return unsafe { system_degree_popcnt(polys) };
        }
    }
    system_degree_body(polys)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt")]
unsafe fn system_degree_popcnt(polys: &[F2BoolPoly]) -> u32 {
    system_degree_body(polys)
}

#[inline(always)]
fn system_degree_body(polys: &[F2BoolPoly]) -> u32 {
    let mut degree = 0u32;
    for p in polys {
        for t in &p.terms {
            degree = degree.max(t.mask.count_ones());
        }
    }
    degree
}

/// Build the Macaulay matrix of `polys` at `degree`, reduce it, and
/// report what the reduced rows determine.
///
/// `None` means the matrix exceeded the size caps (exactly as for
/// [`macaulay_profile`]), **or** that `degree` is below the system's own
/// total degree.
///
/// That second guard is not a convenience.  [`build_macaulay`] skips
/// input polynomials whose degree exceeds the degree requested, so at
/// `degree < system_degree(polys)` the rows describe a strict
/// *subsystem* — the cubic equations of a chained `m ≥ 3` system simply
/// vanish.  Pinning every variable of a subsystem says nothing about
/// the system, and the brute-force gate in this module's tests catches
/// it as "every variable pinned but 2 solutions exist".  It is the same
/// trap `macaulay_rows_may_be_added_but_never_substituted` pins for the
/// solver: implied rows may be added, never substituted.
///
/// A refutation below the system degree would in fact be sound — fewer
/// equations admit more solutions, so an infeasible subsystem forces an
/// infeasible system — but reporting one would make the returned degree
/// mean two different things, so the guard applies to both.
pub fn solving_profile(polys: &[F2BoolPoly], n_vars: usize, degree: u32) -> Option<SolvingProfile> {
    if degree < system_degree(polys) {
        return None;
    }
    let (cols, mut matrix) = build_macaulay(polys, n_vars, degree)?;
    let rows = matrix.len();
    let n_cols = cols.len();
    let rank = if matrix.is_empty() {
        0
    } else {
        rref_f2(&mut matrix, n_cols)
    };

    let occurring = occurring_vars(polys);
    let mut determined: Mask = 0;
    let mut refuted = false;

    // `rref_f2` moves the pivot rows to the front, so only the first
    // `rank` rows carry information.
    for row in matrix.iter().take(rank) {
        let mut support: Vec<Mask> = Vec::new();
        for (c, mono) in cols.iter().enumerate().take(n_cols) {
            if row[c / 64] >> (c % 64) & 1 == 1 {
                support.push(*mono);
            }
            if support.len() > 2 {
                break;
            }
        }
        match support.len() {
            // The constant `1` alone: `1 = 0`, a refutation.
            1 if support[0] == 0 => refuted = true,
            // A bare variable `v = 0`.
            1 if support[0].count_ones() == 1 => determined |= support[0],
            // `v + 1 = 0`, i.e. `v = 1`.
            2 if support.contains(&0) => {
                let v = support[0] | support[1];
                if v.count_ones() == 1 {
                    determined |= v;
                }
            }
            _ => {}
        }
    }

    Some(SolvingProfile {
        degree,
        rows,
        cols: n_cols,
        rank,
        vars_determined: (determined & occurring).count_ones() as usize,
        vars_occurring: occurring.count_ones() as usize,
        refuted,
    })
}

/// Whether [`solving_profile_sparse`] finishes densely after the leading
/// degree band (`KIC_SPARSE_DENSE_FINISH=1`); see
/// [`crate::cryptanalysis::sparse_macaulay::eliminate_high_columns_dense_finish`].
/// Off by default, so the default path and every measurement taken on it are
/// unchanged; the switch exists so the two paths can be run side by side on
/// the same draws.
fn sparse_dense_finish() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("KIC_SPARSE_DENSE_FINISH").as_deref() == Ok("1"))
}

/// Whether [`solving_profile_sparse`] builds its rows with the F5
/// criterion (`KIC_SPARSE_F5=1`): the same row space with fewer rows, so
/// the same outcome; see [`build_macaulay_sparse_f5`].
fn sparse_f5() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("KIC_SPARSE_F5").as_deref() == Ok("1"))
}

/// Memory budget for the dense finish's block (`KIC_SPARSE_DENSE_BUDGET_MB`),
/// which moves the switch past the leading band when the block would not
/// fit; see
/// [`crate::cryptanalysis::sparse_macaulay::eliminate_high_columns_dense_finish_budgeted`].
/// Unset keeps the switch after the leading band.  It never changes an
/// outcome, only where the sparse pass stops.
fn sparse_dense_budget_bytes() -> Option<u64> {
    static BUDGET: std::sync::OnceLock<Option<u64>> = std::sync::OnceLock::new();
    *BUDGET.get_or_init(|| {
        std::env::var("KIC_SPARSE_DENSE_BUDGET_MB")
            .ok()
            .and_then(|v| v.parse::<u64>().ok())
            .map(|mb| mb * 1024 * 1024)
    })
}

/// [`solving_profile`] via structured sparse elimination.
///
/// Identical semantics, different representation: the high-degree
/// columns are eliminated sparsely and only the resulting linear block —
/// at most `n_vars + 1` columns wide — is reduced densely.  See
/// [`crate::cryptanalysis::sparse_macaulay`] for why that is equivalent
/// and why a Krylov method is the wrong tool for this particular
/// question.
///
/// `solving_profile_agrees_with_sparse` holds the two paths to the same
/// answers, so this is an optimisation rather than a second opinion.
pub fn solving_profile_sparse(
    polys: &[F2BoolPoly],
    n_vars: usize,
    degree: u32,
) -> Option<SolvingProfile> {
    use crate::cryptanalysis::sparse_macaulay::{
        band_ends, eliminate_high_columns, eliminate_high_columns_dense_finish,
        eliminate_high_columns_dense_finish_budgeted, leading_band_end, low_column_start,
    };

    if degree < system_degree(polys) {
        return None;
    }
    let (cols, rows) = if sparse_f5() {
        build_macaulay_sparse_f5(polys, n_vars, degree)?
    } else {
        build_macaulay_sparse(polys, n_vars, degree)?
    };
    let n_cols = cols.len();
    let n_rows = rows.len();
    if n_cols == 0 {
        return Some(SolvingProfile {
            degree,
            rows: 0,
            cols: 0,
            rank: 0,
            vars_determined: 0,
            vars_occurring: occurring_vars(polys).count_ones() as usize,
            refuted: false,
        });
    }

    let low_start = low_column_start(&cols);
    let elim = if sparse_dense_finish() {
        match sparse_dense_budget_bytes() {
            Some(budget) => eliminate_high_columns_dense_finish_budgeted(
                rows,
                n_cols,
                low_start,
                &band_ends(&cols),
                budget,
            ),
            None => eliminate_high_columns_dense_finish(
                rows,
                n_cols,
                low_start,
                leading_band_end(&cols),
            ),
        }
    } else {
        eliminate_high_columns(rows, n_cols, low_start)
    };

    Some(finish_sparse_profile(
        polys, degree, &cols, n_rows, low_start, elim,
    ))
}

/// Durable checkpoints for the all-sparse bounded Macaulay diagnostic.
pub mod checkpoint;

fn finish_sparse_profile(
    polys: &[F2BoolPoly],
    degree: u32,
    cols: &[Mask],
    n_rows: usize,
    low_start: usize,
    elim: crate::cryptanalysis::sparse_macaulay::SparseElimination,
) -> SolvingProfile {
    let n_cols = cols.len();
    // The surviving linear consequences span `cols[low_start..]` only.
    // Echelon form is not enough to read off a pinned variable — `{v+w,
    // w}` must reduce to `{v, w}` first — so reduce this block densely.
    // It is at most `n_vars + 1` columns wide.
    let low_width = n_cols - low_start;
    let words = low_width.div_ceil(64).max(1);
    let mut low: Vec<Vec<u64>> = elim
        .linear_rows
        .iter()
        .map(|r| {
            let mut row = vec![0u64; words];
            for &c in r {
                let k = c as usize - low_start;
                row[k / 64] |= 1 << (k % 64);
            }
            row
        })
        .collect();
    let low_rank = if low.is_empty() {
        0
    } else {
        rref_f2(&mut low, low_width)
    };

    let occurring = occurring_vars(polys);
    let mut determined: Mask = 0;
    let mut refuted = false;
    for row in low.iter().take(low_rank) {
        let mut support: Vec<Mask> = Vec::new();
        for k in 0..low_width {
            if row[k / 64] >> (k % 64) & 1 == 1 {
                support.push(cols[low_start + k]);
            }
            if support.len() > 2 {
                break;
            }
        }
        match support.len() {
            1 if support[0] == 0 => refuted = true,
            1 if support[0].count_ones() == 1 => determined |= support[0],
            2 if support.contains(&0) => {
                let v = support[0] | support[1];
                if v.count_ones() == 1 {
                    determined |= v;
                }
            }
            _ => {}
        }
    }

    SolvingProfile {
        degree,
        rows: n_rows,
        cols: n_cols,
        rank: elim.high_rank + low_rank,
        vars_determined: (determined & occurring).count_ones() as usize,
        vars_occurring: occurring.count_ones() as usize,
        refuted,
    }
}

/// Legacy name for the first **bounded-Macaulay resolution degree**:
/// a refutation or pinning of every occurring variable from bounded
/// multiples of the original generators. The scan starts at the input
/// degree (at least one). It is not an iterative F4/F5 trace, a complete
/// Gröbner-basis test, or homogeneous degree of regularity.
///
/// `None` includes multi-solution SAT systems and resource exhaustion;
/// it must not be interpreted as a lower bound on solving degree.
/// Returns the resolution degree, if reached, and per-degree profiles.
pub fn solving_degree(
    polys: &[F2BoolPoly],
    n_vars: usize,
    d_max: u32,
) -> (Option<u32>, Vec<SolvingProfile>) {
    solving_degree_from(polys, n_vars, 1, d_max)
}

/// [`solving_degree`], scanning from `d_min` (or the input degree, if
/// higher) instead of from the input degree.  For a system already known
/// not to resolve below `d_min`, the answer is the same and the lower
/// degrees are not rebuilt; the caller vouches for that knowledge.
pub fn solving_degree_from(
    polys: &[F2BoolPoly],
    n_vars: usize,
    d_min: u32,
    d_max: u32,
) -> (Option<u32>, Vec<SolvingProfile>) {
    let mut solved = None;
    let mut profiles = Vec::new();
    // Below the system's own degree the Macaulay matrix drops equations
    // rather than relaxing them; see [`solving_profile`].
    for d in system_degree(polys).max(1).max(d_min)..=d_max {
        let prof = match solving_profile_sparse(polys, n_vars, d) {
            Some(p) => p,
            None => break,
        };
        if solved.is_none() && prof.resolves() {
            solved = Some(d);
        }
        profiles.push(prof);
        if solved.is_some() {
            break;
        }
    }
    (solved, profiles)
}

// ── Gröbner solve with splitting ───────────────────────────────────

/// Specialise `p` by setting variable `var` to `value`, inside a solve
/// whose inputs were checked canonical (`canonical`), which then skips the
/// per-call order check.
fn substitute_in_solve(p: &F2BoolPoly, var: u32, value: bool, canonical: bool) -> F2BoolPoly {
    // `bitop/v1`: a test and a merge step a term (and, unchecked, the
    // order check, one compare a term)
    bitop_tally::word_ops(
        bitop_tally::poly::substitute(p.terms.len()) + u64::from(!canonical) * p.terms.len() as u64,
    );
    if canonical {
        p.substitute_canonical(var, value)
    } else {
        p.substitute(var, value)
    }
}

/// Charge the scans the splitting tree makes over a system at a node
/// (`bitop/v1`): one word operation a polynomial for each of `per_poly`
/// whole-system tests (zero, constant, shape) and one a term for each of
/// `per_term` term scans.
fn charge_system_scans(system: &[F2BoolPoly], per_poly: u64, per_term: u64) {
    let terms: u64 = system.iter().map(|p| p.terms.len() as u64).sum();
    bitop_tally::word_ops(per_poly * system.len() as u64 + per_term * terms);
}

/// `equations` all vanish at `point`, charging (`bitop/v1`) one
/// AND-and-compare a term evaluated.
fn vanish_at(equations: &[F2BoolPoly], point: Mask) -> bool {
    let mut terms = 0u64;
    let ok = equations.iter().all(|e| {
        terms += e.terms.len() as u64;
        e.eval(point) == 0
    });
    bitop_tally::word_ops(terms);
    ok
}

/// A basis element that has collapsed to `v_i` or `v_i + 1` forces its
/// variable; return `(var, value)` if `p` has that shape.
fn forced_assignment(p: &F2BoolPoly) -> Option<(u32, bool)> {
    let (mut var, mut has_const) = (None, false);
    for t in &p.terms {
        if t.mask == 0 {
            has_const = true;
        } else if t.mask.count_ones() == 1 && var.is_none() {
            var = Some(t.mask.trailing_zeros());
        } else {
            return None;
        }
    }
    // p = v  ⇒ v = 0;  p = v + 1 ⇒ v = 1.
    var.map(|v| (v, has_const))
}

/// Which algebraic engine reduces the system at each node.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum SolverEngine {
    /// Boolean matrix-F4 ([`matrix_f4_f2`]) through `max_degree`. Systems with
    /// at least 24 variables go directly to that degree because its row space
    /// contains every lower-degree row; smaller systems retain the historical
    /// degree ladder. `KIC_F4_MAX_DEGREE_ONLY=0|1` overrides the policy.
    MatrixF4 {
        /// Highest Macaulay degree to build before splitting.
        max_degree: u32,
    },
    /// Boolean matrix-F5: the same Macaulay matrices as `MatrixF4`, with
    /// the rows the F5 criterion predicts to reduce to zero left out
    /// ([`crate::cryptanalysis::matrix_f5_f2`]).  Identical row space,
    /// hence identical consequences, verdicts and splitting tree; only
    /// the work per node changes, and the criterion's own elimination is
    /// charged into the same word-XOR count.
    MatrixF5 {
        /// Highest Macaulay degree to build before splitting.
        max_degree: u32,
    },
    /// Inherited matrix-F4 ([`crate::cryptanalysis::inherited_f4`]): the
    /// root of the splitting tree reduces its Macaulay matrices as
    /// `MatrixF4` does, and every descendant *specialises* its parent's
    /// reduced basis by the assigned variable instead of building and
    /// reducing a matrix of its own.  Same row space at every node, hence
    /// the same tail, verdicts and splitting tree; the work per node is
    /// the re-reduction of the rows whose pivot contained the variable,
    /// plus the specialisation itself, all charged in word operations.
    /// Runs best under [`SplitRule::HighestFree`], which [`SplitRule::Auto`]
    /// selects for it; `KIC_F4_INHERIT=1|0` forces or disables inheriting.
    /// The same tree holds with linear elimination off
    /// (`KIC_LINEAR_ELIM=0`); by default this engine also eliminates a
    /// node's linear generators (`eliminate_linear_generators`), which
    /// changes the tree and keeps every root.
    InheritedF4 {
        /// Highest Macaulay degree to build before splitting.
        max_degree: u32,
    },
    /// Rank-indexed Boolean Macaulay kernel ([`crate::cryptanalysis::f4_gf2`]):
    /// the same Macaulay matrices and the same decisions as `MatrixF4`, built
    /// by column rank instead of a hash map and read without a polynomial
    /// readback.  From scratch at every node (no inherited basis); `SplitRule::Auto`
    /// therefore resolves to `LowestFree`.  `KIC_F4_RANK_INDEXED=1|0` forces it on/off.
    RankIndexed {
        /// Highest Macaulay degree to build before splitting.
        max_degree: u32,
    },
    /// MutantXL closure ([`ReducedBasis::from_system_closed_full`]) at every
    /// node: the degree-`D` Macaulay row space saturated under multiplying
    /// every element of lower degree (a "degree fall") by every variable,
    /// for `D` from the node system's degree (at least 2) up to
    /// `max_degree`.  A node is refuted when `1` enters the saturated row
    /// space, and a forced variable is read off it as for the other engines.
    ///
    /// The saturated space contains the plain Macaulay space of the same
    /// degree and lies in the ideal, so the engine is sound (it never
    /// refutes a satisfiable node) and its verdicts and roots are those of
    /// `MatrixF4`; only the tree differs, because the closure refutes and
    /// forces earlier (degree 3-4 where plain XL needs 5-7 on unsatisfiable
    /// descended Semaev systems:
    /// `research/dreg_closure_mutantxl_20261016/RESULTS.md`).
    ///
    /// Structure: the closure runs at **every** node, from scratch, with no
    /// basis inherited from the parent (the per-node closure is a fresh
    /// `from_system_closed_full`, so the cost model is `MatrixF4`'s, not
    /// `InheritedF4`'s), and the ladder is always ascending (cheapest
    /// degree first, stopping at the first decisive one), whatever the
    /// variable count.  Running it at the root only and splitting the
    /// remainder with another engine would need the closure's rows to be
    /// handed to a second engine; per node keeps one code path and lets the
    /// closure prune deep nodes too.  [`SplitRule::Auto`] resolves to
    /// `LowestFree`, the rule the from-scratch engines use.
    Closure {
        /// Highest Macaulay degree whose closure is built before splitting.
        max_degree: u32,
    },
    /// Full Buchberger Gröbner basis
    /// ([`crate::cryptanalysis::pq_groebner_f2::groebner_basis_f2`]) at
    /// every node.  The reference engine: same answers, far slower on
    /// dense systems, kept so the fast path can be tested against a
    /// textbook one.
    Buchberger,
}

impl Default for SolverEngine {
    /// Inherited matrix-F4 through degree 3.  Under the same split rule and
    /// with `KIC_LINEAR_ELIM=0` it decides every target of the frozen
    /// Gröbner-stage ladder and its holdout identically to
    /// `MatrixF4 { max_degree: 3 }` (the default before it) for a fraction
    /// of the word operations; with [`SplitRule::Auto`] it also splits on
    /// the smallest free variable — see
    /// `research/notes/ecc2k130/RESEARCH_INHERITED_F4.md`.  Since
    /// 2026-09-24 it also eliminates linear generators, and the
    /// decomposition oracle hands it a chain in the interleaved order
    /// (`research/notes/ecc2k130/RESEARCH_CHAIN_SPLIT_ORDER.md`): the same
    /// decompositions found, on a different tree.  It builds every basis
    /// with support-local multipliers
    /// (`research/notes/ecc2k130/RESEARCH_SUPPORT_LOCAL_MULTIPLIERS.md`;
    /// `KIC_F4_MULTIPLIERS=occurring` restores the from-scratch step's
    /// policy).  `KIC_F4_INHERIT=0`
    /// restores the from-scratch engine, and with it the historical split
    /// rule and no elimination, as a retained control.
    fn default() -> Self {
        SolverEngine::InheritedF4 { max_degree: 3 }
    }
}

impl SolverEngine {
    /// The engine a solve actually runs, after the `KIC_F4_INHERIT`
    /// override: `1` turns `MatrixF4` into `InheritedF4`, `0` turns
    /// `InheritedF4` back into `MatrixF4`.  Retained controls can A/B the
    /// two on a harness that only knows [`SolverEngine::default`].
    ///
    /// An earlier revision routed cubic systems to `MatrixF4` because the
    /// inherited engine lost on them under the `LowestFree` split rule,
    /// which displaces half the basis per level deep in the tree.  Under
    /// [`SplitRule::HighestFree`] — what [`SplitRule::Auto`] resolves to
    /// for this engine — inheriting wins on the cubic cells as well
    /// (`RESEARCH_INHERITED_F4.md` §3.5), so the engine inherits on every
    /// degree.
    pub fn effective(self) -> Self {
        let e = match (self, std::env::var("KIC_F4_INHERIT").as_deref()) {
            (SolverEngine::MatrixF4 { max_degree }, Ok("1")) => {
                SolverEngine::InheritedF4 { max_degree }
            }
            (SolverEngine::InheritedF4 { max_degree }, Ok("0")) => {
                SolverEngine::MatrixF4 { max_degree }
            }
            (engine, _) => engine,
        };
        match (e, std::env::var("KIC_F4_RANK_INDEXED").as_deref()) {
            (SolverEngine::InheritedF4 { max_degree }, Ok("1")) => {
                SolverEngine::RankIndexed { max_degree }
            }
            (SolverEngine::RankIndexed { max_degree }, Ok("0")) => {
                SolverEngine::InheritedF4 { max_degree }
            }
            (engine, _) => engine,
        }
    }

    /// The Macaulay degree ladder this engine runs on a system whose
    /// generators have total degree `system_degree`: from the system's own
    /// degree (at least 2) up to `max_degree`, or the top degree alone for
    /// wide systems, as the `MatrixF4` policy has always done.
    fn degree_ladder(
        self,
        system_degree: u32,
        n_vars: usize,
    ) -> Option<std::ops::RangeInclusive<u32>> {
        let max_degree = match self {
            SolverEngine::MatrixF4 { max_degree }
            | SolverEngine::MatrixF5 { max_degree }
            | SolverEngine::InheritedF4 { max_degree }
            | SolverEngine::RankIndexed { max_degree }
            | SolverEngine::Closure { max_degree } => max_degree,
            SolverEngine::Buchberger => return None,
        };
        let base = system_degree.max(2);
        let top = max_degree.max(base);
        if matches!(self, SolverEngine::Closure { .. }) {
            // Ascending always: a closure at degree `d` is far cheaper than
            // at `d + 1`, and the first decisive degree ends the ladder.
            return Some(base..=top);
        }
        // A higher-degree Macaulay matrix includes the lower-degree rows,
        // so this changes work scheduling rather than the ideal or roots.
        static HIGHEST_ONLY: std::sync::OnceLock<Option<bool>> = std::sync::OnceLock::new();
        let forced = *HIGHEST_ONLY.get_or_init(|| {
            match std::env::var("KIC_F4_MAX_DEGREE_ONLY").as_deref() {
                Ok("1") => Some(true),
                Ok("0") => Some(false),
                _ => None,
            }
        });
        let highest_only = (matches!(self, Self::MatrixF4 { .. } | Self::MatrixF5 { .. })
            && prepared_matrix_runtime()
            // Tiny overdetermined Semaev systems usually refute at degree
            // two. Paying for degree three on every relation query regresses
            // the complete pipeline, even when wider complete-root calls win.
            && (n_vars >= 16
                || MATRIX_RUNTIME.with(|slot| {
                    matches!(
                        slot.get(),
                        Some(MatrixRuntime::Prepared | MatrixRuntime::QuadraticTail)
                    )
                })))
            || forced.unwrap_or(n_vars >= 24);
        let first = if highest_only { top } else { base };
        Some(first..=top)
    }
}

/// Knobs for [`solve_boolean_system`].
#[derive(Clone, Copy, Debug)]
pub struct SolveOptions {
    /// Reduction engine.
    pub engine: SolverEngine,
    /// Stop after this many solutions.
    pub max_solutions: usize,
    /// Cap on algebraic reductions (one per splitting node, plus one
    /// per propagation round).
    pub node_budget: usize,
    /// How the splitter picks its variable when the algebra stalls.
    pub split_rule: SplitRule,
}

/// Which free variable the splitter branches on.
///
/// Every rule picks *some* unassigned variable, so the search stays
/// exhaustive whichever is chosen; they differ only in how quickly the
/// branch closes.  `LowestFree` is the historical behaviour and stays
/// the default so existing measurements keep their meaning.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SplitRule {
    /// Lowest-indexed unassigned variable.  On the descent systems the
    /// variable index runs point by point, so this fixes one summand's
    /// bits before touching the next.
    #[default]
    LowestFree,
    /// The free variable occurring in the most monomials of the current
    /// system.  Substituting it removes the most terms.
    MostFrequent,
    /// Occurrences weighted by `2^{1-d}` for a degree-`d` monomial, so a
    /// variable sitting in short monomials outranks one buried in long
    /// ones (the classic MOM rule).  A short monomial is closer to
    /// forcing an assignment, so this favours propagation over bulk
    /// term removal.
    MinTermWeight,
    /// Highest-indexed unassigned variable that still occurs in the
    /// system — the *smallest* variable under the DegRevLex order the
    /// Macaulay columns use.  A reduced row's pivot is its largest
    /// monomial, so pivots are biased toward the large variables; the
    /// smallest free variable sits in the fewest pivots and displaces the
    /// fewest rows of an inherited basis ([`SolverEngine::InheritedF4`]).
    /// Measured on the frozen ladder (`RESEARCH_INHERITED_F4.md` §3.5):
    /// halves the inherited engine's work at every rung with a tree and
    /// turns its cubic-system loss into a win, while costing the
    /// from-scratch engine 25% more on the quadratic rungs.
    HighestFree,
    /// Per-node look-ahead (lane `research/ic_f4_node_branching_20261201`):
    /// the occurring free variable whose two branch substitutions leave the
    /// fewest monomials in total over the current system; ties go to the
    /// highest index (the `HighestFree` tie-break).  Costs a substitution
    /// pass per candidate, charged to the `bitop/v1` tally.  Off by default;
    /// `SOLVER_SPLIT_RULE=shrink`.
    ShrinkMost,
    /// Root-only branching (lane `research/ic_f4_root_branching_20261201`):
    /// [`SplitRule::ShrinkMost`] at split depth `< D`, [`SplitRule::HighestFree`]
    /// below.  Depth counts the splits on the path from the root of the solve.
    /// Off by default; `SOLVER_SPLIT_RULE=shrink-root1` / `shrink-root2`.
    ShrinkRoot(u8),
    /// The rule the engine runs best with, resolved once the engine is
    /// known ([`SolveOptions::resolve`]): `HighestFree` under
    /// `InheritedF4`, `LowestFree` otherwise — so the pre-round default
    /// configuration, selected with `KIC_F4_INHERIT=0`, still walks the
    /// tree every earlier measurement walked.
    Auto,
}

/// The splitting rule the decomposition entry points use when their
/// caller does not build [`SolveOptions`] itself, overridable through
/// the `SOLVER_SPLIT_RULE` environment variable (`auto`, `lowest`,
/// `highest`, `frequent`, `mom`).  Unset means [`SplitRule::Auto`].
pub fn split_rule_default() -> SplitRule {
    match std::env::var("SOLVER_SPLIT_RULE").ok().as_deref() {
        Some("frequent") => SplitRule::MostFrequent,
        Some("mom") => SplitRule::MinTermWeight,
        Some("highest") => SplitRule::HighestFree,
        Some("lowest") => SplitRule::LowestFree,
        Some("shrink") => SplitRule::ShrinkMost,
        Some("shrink-root1") => SplitRule::ShrinkRoot(1),
        Some("shrink-root2") => SplitRule::ShrinkRoot(2),
        _ => SplitRule::Auto,
    }
}

/// Gate threshold of [`fall_row_gate_augment`]: generators per occurring
/// variable, trained and frozen in
/// `research/ic_improve_20261015/03-fallrow-gate/runs/gate.json`.
pub const FALL_ROW_GATE_THETA: f64 = 2.1583;

/// Is the gated fall-row augmentation on (`KIC_FALLROW_GATE=1`)?  Off by
/// default; read once per process.
pub fn fall_row_gate_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("KIC_FALLROW_GATE").as_deref() == Ok("1"))
}

/// **Gated fall-row augmentation** (round 2, item 03).  When the system is
/// overdetermined — non-zero generators per occurring variable at least
/// [`FALL_ROW_GATE_THETA`], found by counting alone — run one degree-3
/// Macaulay pass and return the generators with every reduced row of
/// degree `< 3` appended.  Otherwise `None`: solve the system as given.
/// The appended rows lie in the ideal, so the roots are unchanged.
pub fn fall_row_gate_augment(system: &[F2BoolPoly], n_vars: usize) -> Option<Vec<F2BoolPoly>> {
    let gens = system.iter().filter(|p| !p.is_zero()).count();
    let occurring = system
        .iter()
        .flat_map(|p| p.terms.iter())
        .fold(0 as Mask, |acc, t| acc | t.mask)
        .count_ones();
    if occurring == 0 || (gens as f64) < FALL_ROW_GATE_THETA * occurring as f64 {
        return None;
    }
    let (rows, _) = matrix_f4_f2_counted_with(system, n_vars, 3, RowCriterion::None)?;
    let mut out = system.to_vec();
    out.extend(
        rows.into_iter()
            .filter(|p| p.terms.iter().all(|t| t.mask.count_ones() < 3)),
    );
    Some(out)
}

/// Pick the variable to split on among those still unassigned.
///
/// Returns `None` only when every variable is assigned.  A free
/// variable that no longer occurs in the system is a don't-care: the
/// occurrence-based rules score it zero, and the lowest such variable
/// is taken when nothing scores higher.
fn choose_split(
    system: &[F2BoolPoly],
    assignment: &[Option<bool>],
    rule: SplitRule,
) -> Option<usize> {
    // `bitop/v1`: the scans of the assignment (eight entries a word); the
    // scoring rules also read every variable of every term
    bitop_tally::word_ops(2 * (assignment.len() as u64).div_ceil(8));
    if !matches!(
        rule,
        SplitRule::LowestFree | SplitRule::Auto | SplitRule::HighestFree | SplitRule::ShrinkMost
    ) {
        bitop_tally::word_ops(
            system
                .iter()
                .flat_map(|p| p.terms.iter())
                .map(|t| 1 + u64::from(t.mask.count_ones()))
                .sum::<u64>()
                + assignment.len() as u64,
        );
    }
    let lowest = assignment.iter().position(|a| a.is_none())?;
    // `Auto` is resolved by `SolveOptions::resolve` before the solve; an
    // unresolved one behaves as the historical rule.
    if matches!(rule, SplitRule::LowestFree | SplitRule::Auto) {
        return Some(lowest);
    }
    if rule == SplitRule::HighestFree {
        let occurring = occurring_vars(system);
        return Some(
            (0..assignment.len())
                .rev()
                .find(|&v| assignment[v].is_none() && occurring & bit(v as u32) != 0)
                .unwrap_or(lowest),
        );
    }
    if rule == SplitRule::ShrinkMost {
        let occurring = occurring_vars(system);
        let mut best: Option<(usize, usize)> = None; // (variable, monomials left)
        for v in (0..assignment.len()).rev() {
            if assignment[v].is_some() || occurring & bit(v as u32) == 0 {
                continue;
            }
            let mut left = 0usize;
            for value in [false, true] {
                for p in system {
                    bitop_tally::word_ops(bitop_tally::poly::substitute(p.terms.len()));
                    left += p.substitute(v as u32, value).terms.len();
                }
            }
            // strict `<` while scanning downwards: ties keep the highest index
            if best.is_none_or(|(_, b)| left < b) {
                best = Some((v, left));
            }
        }
        return Some(best.map_or(lowest, |b| b.0));
    }
    let mut score = vec![0f64; assignment.len()];
    for p in system {
        for t in &p.terms {
            let d = t.mask.count_ones();
            if d == 0 {
                continue;
            }
            let w = match rule {
                SplitRule::MinTermWeight => (2.0f64).powi(1 - d as i32),
                _ => 1.0,
            };
            let mut m = t.mask;
            while m != 0 {
                let v = m.trailing_zeros() as usize;
                m &= m - 1;
                if v < score.len() && assignment[v].is_none() {
                    score[v] += w;
                }
            }
        }
    }
    // Highest score wins; ties go to the lowest index, so the rule is
    // deterministic and degrades to LowestFree on an empty system.
    let best = score
        .iter()
        .enumerate()
        .filter(|(v, _)| assignment[*v].is_none())
        .fold(
            (lowest, 0f64),
            |(bv, bs), (v, &sc)| {
                if sc > bs {
                    (v, sc)
                } else {
                    (bv, bs)
                }
            },
        );
    Some(best.0)
}

impl Default for SolveOptions {
    fn default() -> Self {
        Self {
            engine: SolverEngine::default(),
            max_solutions: 32,
            node_budget: 4096,
            split_rule: SplitRule::default(),
        }
    }
}

impl SolveOptions {
    /// The options a solve actually runs with: the engine after its
    /// environment override, and [`SplitRule::Auto`] resolved for it.
    pub fn resolve(&self) -> Self {
        let engine = self.engine.effective();
        let split_rule = match self.split_rule {
            SplitRule::Auto => match engine {
                SolverEngine::InheritedF4 { .. } => SplitRule::HighestFree,
                _ => SplitRule::LowestFree,
            },
            rule => rule,
        };
        Self {
            engine,
            split_rule,
            ..*self
        }
    }
}

/// Statistics from a solve, so callers can report what the algebra
/// actually cost.
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct SolveStats {
    /// Algebraic reductions performed (F4 passes or Gröbner bases).
    pub reductions: usize,
    /// Branches closed by the reduction producing the constant `1` —
    /// the infeasibility certificates that replace exhaustive search.
    pub infeasible_branches: usize,
    /// Variables fixed by propagation rather than by splitting.
    pub propagations: usize,
    /// Splitting decisions made.
    pub splits: usize,
    /// Number of algebraically reduced nodes closed by direct enumeration of
    /// the remaining small Boolean cube.
    #[serde(default)]
    pub tail_enumerations: usize,
    /// Complete assignments checked inside those tail cubes.
    #[serde(default)]
    pub tail_assignments_tested: usize,
    /// Split nodes that deliberately deferred F4 until the configured batch
    /// of Boolean decisions was complete.
    #[serde(default)]
    pub deferred_splits: usize,
    /// True if the node budget ran out or the input was unsupported, so
    /// results may be incomplete. Check `unsupported` to distinguish them.
    pub exhausted: bool,
    /// The decomposition frontend could not encode this input. No solve
    /// occurred and an empty result is not an infeasibility certificate.
    /// Also sets `exhausted` for callers using the older completion flag.
    pub unsupported: bool,
    /// Highest Macaulay degree whose matrix was actually built.
    pub max_degree_built: u32,
    /// Reductions at which the next Macaulay matrix exceeded the size
    /// caps (the engine then split on what it had).
    pub oversize: usize,
    /// Variables linear elimination defined by an affine form in others
    /// rather than fixed (`eliminate_linear_generators`); those it fixed
    /// outright are counted as propagations.
    pub eliminated: usize,
    /// Branches proved unable to contain an accepted IC relation by an
    /// optional exact node oracle, before another Macaulay reduction.
    #[serde(default)]
    pub geometric_refutations: usize,
    /// Accepted relations found by the optional node oracle before a full
    /// Boolean assignment was constructed.
    #[serde(default)]
    pub geometric_witnesses: usize,
    /// Fixed summand x-coordinate checks performed by the IC node oracle.
    #[serde(default)]
    pub geometric_support_checks: u64,
    /// Partially assigned summands tested against the base's subspace
    /// codes by the IC node oracle, and how many of those tests refuted
    /// the branch.
    #[serde(default)]
    pub geometric_partial_support_checks: u64,
    #[serde(default)]
    pub geometric_partial_support_refutations: u64,
    /// Exact residual-point hash lookups performed by the IC node oracle.
    #[serde(default)]
    pub geometric_residual_lookups: u64,
    /// Residual lookups using the validated packed single-word curve path.
    #[serde(default)]
    pub geometric_fast_residual_lookups: u64,
    /// Nonempty packed batched-addition calls made by the IC node oracle.
    #[serde(default)]
    pub geometric_batch_groups: u64,
    /// Group additions, including independent witness replay, performed by
    /// the IC node oracle.
    #[serde(default)]
    pub geometric_group_additions: u64,
    /// Exact unordered pair-sum indexes built by the opt-in IC node oracle.
    #[serde(default)]
    pub geometric_pair_index_builds: u64,
    /// Exact pair-sum hash lookups made by the opt-in IC node oracle.
    #[serde(default)]
    pub geometric_pair_index_lookups: u64,
    /// Calls to the exact IC node oracle. Profiling diagnostics only.
    #[serde(default)]
    pub geometric_oracle_calls: u64,
    /// Time inside the exact IC node oracle, including its witness replay.
    /// This is nested in target PDP and is not a sixth online phase.
    #[serde(default)]
    pub geometric_oracle_ns: u64,
    /// The IC gate could not prove that its coordinate encoding matched
    /// this base, so the solve used plain inherited F4 instead.
    #[serde(default)]
    pub geometric_fallbacks: usize,
}

impl SolveStats {
    /// Search effort including hybrid tail assignments.
    /// Comparable search effort including assignments checked by the hybrid
    /// tail enumerator.
    pub fn effort(&self) -> usize {
        self.splits + self.tail_assignments_tested
    }
}

/// Reduce `system`, returning polynomials in the same ideal — either a
/// Gröbner basis or the reduced Macaulay rows.  `None` means the F4
/// matrix would have been too large.
fn reduce_system(
    system: &[F2BoolPoly],
    n_vars: usize,
    engine: SolverEngine,
    stats: &mut SolveStats,
) -> Option<Vec<F2BoolPoly>> {
    use crate::cryptanalysis::algebra_cache::{self, Layer};
    if !algebra_cache::enabled(Layer::ExactReduction) {
        return reduce_system_uncached(system, n_vars, engine, stats);
    }
    let key = serde_json::to_vec(&(n_vars, format!("{engine:?}"), system)).unwrap();
    let mut miss_oversize = 0;
    let value: Option<(Vec<F2BoolPoly>, u32, usize)> =
        algebra_cache::memoize(Layer::ExactReduction, &key, || {
            let mut measured = SolveStats::default();
            let rows = reduce_system_uncached(system, n_vars, engine, &mut measured);
            // Preserve the metadata even when no reduction could be computed.
            stats.max_degree_built = stats.max_degree_built.max(measured.max_degree_built);
            miss_oversize = measured.oversize;
            rows.map(|r| (r, measured.max_degree_built, measured.oversize))
        });
    stats.reductions += 1;
    if value.is_none() {
        stats.oversize += miss_oversize;
    }
    value.map(|(rows, degree, oversize)| {
        stats.oversize += oversize;
        stats.max_degree_built = stats.max_degree_built.max(degree);
        rows
    })
}

/// Append one JSON line per solver reduction to `KIC_F4_NODE_DUMP` when that
/// variable names a file: the node system exactly as the engine receives it.
/// A diagnostic for probes that need the real node systems (row-space
/// checks, criterion counts) rather than a synthetic corpus; off by default.
fn dump_node_system(system: &[F2BoolPoly], n_vars: usize, engine: SolverEngine) {
    static NODE_DUMP: std::sync::OnceLock<Option<String>> = std::sync::OnceLock::new();
    let Some(path) = env_is("KIC_F4_NODE_DUMP", &NODE_DUMP) else {
        return;
    };
    use std::io::Write;
    let Ok(mut file) = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
    else {
        return;
    };
    let line = serde_json::json!({
        "n_vars": n_vars,
        "engine": format!("{engine:?}"),
        "system": system,
    });
    let _ = writeln!(file, "{line}");
}

/// Closure rounds per node of [`SolverEngine::Closure`]: effectively
/// unbounded, so each node's closure runs to saturation (the scan in
/// `koblitz_bench::closure_refutation_scan` uses the same cap).
const CLOSURE_ROUNDS: u32 = 1_000_000;

fn reduce_system_uncached(
    system: &[F2BoolPoly],
    n_vars: usize,
    engine: SolverEngine,
    stats: &mut SolveStats,
) -> Option<Vec<F2BoolPoly>> {
    stats.reductions += 1;
    dump_node_system(system, n_vars, engine);
    // Reached with `InheritedF4` only when a caller bypasses the solver's
    // basis state (the cached path, or a direct call): reduce as MatrixF4.
    let engine = match engine {
        SolverEngine::InheritedF4 { max_degree } => SolverEngine::MatrixF4 { max_degree },
        other => other,
    };
    match engine {
        SolverEngine::Buchberger => Some(groebner_basis_f2(system.to_vec(), n_vars)),
        SolverEngine::InheritedF4 { .. } => unreachable!("mapped to MatrixF4 above"),
        SolverEngine::Closure { .. } => {
            let ladder = engine
                .degree_ladder(system_degree(system), n_vars)
                .expect("closure has a ladder");
            let mut best: Option<Vec<F2BoolPoly>> = None;
            for d in ladder {
                let started = std::time::Instant::now();
                let Some((mut basis, mut cost)) =
                    ReducedBasis::from_system_closed_full(system, n_vars, d, CLOSURE_ROUNDS)
                else {
                    // Matrix over the size caps: use what we have.
                    stats.oversize += 1;
                    f4_profile_add(|p| p.oversize += 1);
                    break;
                };
                stats.max_degree_built = stats.max_degree_built.max(d);
                let rows = if basis.is_refuted() {
                    vec![F2BoolPoly::from_monos(vec![F2BoolMono::one()], n_vars)]
                } else {
                    basis.decisive_rows(&mut cost)
                };
                let word_ops = cost.word_ops();
                charge_word_ops(word_ops);
                let (rank, columns) = (basis.rank() as u64, basis.columns() as u64);
                f4_profile_add(|p| {
                    p.calls += 1;
                    p.build_ns += started.elapsed().as_nanos();
                    p.rows += rank;
                    p.cols += columns;
                    p.word_ops += word_ops;
                });
                let decisive = rows.iter().any(is_constant_one)
                    || rows.iter().any(|p| forced_assignment(p).is_some());
                best = Some(rows);
                if decisive {
                    break;
                }
            }
            best
        }
        SolverEngine::RankIndexed { .. } => {
            let ladder = engine
                .degree_ladder(system_degree(system), n_vars)
                .expect("rank-indexed engine has a ladder");
            let caps = f4_gf2::default_caps();
            let opts = f4_gf2::default_options();
            let mut best: Option<Vec<F2BoolPoly>> = None;
            for d in ladder {
                let started = std::time::Instant::now();
                let (decision, counters) = f4_gf2::decide_with(system, n_vars, d, caps, opts);
                charge_word_ops(counters.word_ops);
                f4_profile_add(|p| {
                    p.calls += 1;
                    p.build_ns += started.elapsed().as_nanos();
                    p.rows += counters.rows;
                    p.cols += counters.cols;
                    p.word_ops += counters.word_ops;
                });
                let Some(decision) = decision else {
                    stats.oversize += 1;
                    break;
                };
                stats.max_degree_built = stats.max_degree_built.max(d);
                let rows = decision_rows(&decision, n_vars);
                let decisive = rows.iter().any(is_constant_one)
                    || rows.iter().any(|p| forced_assignment(p).is_some());
                best = Some(rows);
                if decisive {
                    break;
                }
            }
            best
        }
        SolverEngine::MatrixF4 { .. } | SolverEngine::MatrixF5 { .. } => {
            let criterion = RowCriterion::from_env_or(match engine {
                SolverEngine::MatrixF5 { .. } => RowCriterion::F5,
                _ => RowCriterion::None,
            });
            let ladder = engine
                .degree_ladder(system_degree(system), n_vars)
                .expect("matrix engines have a ladder");
            let mut best: Option<Vec<F2BoolPoly>> = None;
            for d in ladder {
                // Retained legacy control. Production only consumes a
                // contradiction or a forced variable, never the nonlinear
                // reduced rows themselves.
                let full_readback =
                    std::env::var("KIC_F4_SOLVER_FULL_READBACK").as_deref() == Ok("1");
                let reduced = if full_readback {
                    matrix_f4_f2_counted_with(system, n_vars, d, criterion).map(|(rows, _)| rows)
                } else {
                    matrix_f4_f2_solver_consequences(system, n_vars, d, criterion)
                };
                match reduced {
                    Some(rows) => {
                        stats.max_degree_built = stats.max_degree_built.max(d);
                        let decisive = rows.iter().any(is_constant_one)
                            || rows.iter().any(|p| forced_assignment(p).is_some());
                        best = Some(rows);
                        if decisive {
                            break;
                        }
                    }
                    None => {
                        // matrix too large: use what we have
                        stats.oversize += 1;
                        break;
                    }
                }
            }
            best
        }
    }
}

/// Is `p` the constant `1` — the infeasibility certificate?
fn is_constant_one(p: &F2BoolPoly) -> bool {
    p.terms.len() == 1 && p.terms[0].mask == 0
}

/// The rows a [`f4_gf2::Decision`] hands to the splitter: the constant `1`
/// when refuted, otherwise one row per forced variable (`v` or `v + 1`).
fn decision_rows(d: &f4_gf2::Decision, n_vars: usize) -> Vec<F2BoolPoly> {
    if d.refuted {
        return vec![F2BoolPoly::one(n_vars)];
    }
    d.forced
        .iter()
        .map(|&(var, value)| {
            let mut monos = vec![F2BoolMono::var(var)];
            if value {
                monos.push(F2BoolMono::one());
            }
            F2BoolPoly::from_monos(monos, n_vars)
        })
        .collect()
}

/// Per-node state of [`SolverEngine::InheritedF4`]: the reduced Macaulay
/// bases of the node's current system, one per degree the ladder has
/// reached, kept in step with every substitution the solver applies.
#[derive(Clone, Default)]
struct InheritedBases {
    bases: Vec<ReducedBasis>,
}

impl InheritedBases {
    fn position(&self, degree: u32) -> Option<usize> {
        self.bases.iter().position(|b| b.degree == degree)
    }

    /// The bases of `system|_{var = value}`, given `substituted` — the
    /// solver's own image of the node's system, aligned generator for
    /// generator with the bases' (the solver substitutes it anyway, so the
    /// bases do not substitute it again).  Specialisation replaces the
    /// child's matrix build, so its wall time is charged to the build
    /// phase; its word operations enter the stage unit.
    ///
    /// The system is taken by value: with bases, the child system is built
    /// from it by move and handed back, zeros dropped, for the solver to
    /// keep — one copy of the generators per node instead of two.  Without
    /// bases it comes back as it went in.
    ///
    /// Under `policy`, a child is not specialised at all when a generator's
    /// degree dropped ([`InheritPolicy::rebuild_on_drop`]) or when it has a
    /// linear generator the solver will eliminate
    /// ([`InheritPolicy::linear_elimination`]): its bases come back empty and
    /// its first reduction builds them from its own system, as a root does.
    fn specialise_owned(
        &self,
        var: u32,
        value: bool,
        substituted: Vec<F2BoolPoly>,
        policy: InheritPolicy,
    ) -> (Self, std::rc::Rc<Vec<F2BoolPoly>>) {
        let Some(first) = self.bases.first() else {
            return (Self::default(), std::rc::Rc::new(substituted));
        };
        let started = std::time::Instant::now();
        let profile = F4_INHERITED_BASIS_PROFILE_ENABLED.load(std::sync::atomic::Ordering::Relaxed);
        if profile {
            inherited_basis_counters::SPECIALISE_CALLS
                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        let mut total = InheritCost::default();
        let child_started = profile.then(std::time::Instant::now);
        let child = ChildSystem::from_owned(first.generator_degrees(), substituted);
        if let Some(t) = child_started {
            inherited_basis_counters::CHILD_PREP_NS.fetch_add(
                t.elapsed().as_nanos() as u64,
                std::sync::atomic::Ordering::Relaxed,
            );
        }
        if (policy.rebuild_on_drop && child.has_dropped())
            || (policy.linear_elimination && child.system().iter().any(is_linear_generator))
        {
            if profile {
                inherited_basis_counters::SPECIALISE_TOTAL_NS.fetch_add(
                    started.elapsed().as_nanos() as u64,
                    std::sync::atomic::Ordering::Relaxed,
                );
            }
            f4_profile_add(|p| p.build_ns += started.elapsed().as_nanos());
            return (Self::default(), child.system().clone());
        }
        let bases = self
            .bases
            .iter()
            .map(|b| {
                let basis_started = profile.then(std::time::Instant::now);
                let (next, cost) = b.specialise_shared(var, value, &child);
                if let Some(t) = basis_started {
                    inherited_basis_counters::BASIS_SPECIALISE_CALLS
                        .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    inherited_basis_counters::BASIS_SPECIALISE_NS.fetch_add(
                        t.elapsed().as_nanos() as u64,
                        std::sync::atomic::Ordering::Relaxed,
                    );
                }
                total.reduce_word_ops += cost.reduce_word_ops;
                total.specialise_word_ops += cost.specialise_word_ops;
                next
            })
            .collect();
        let word_ops = total.word_ops();
        charge_word_ops(word_ops);
        if profile {
            inherited_basis_counters::SPECIALISE_TOTAL_NS.fetch_add(
                started.elapsed().as_nanos() as u64,
                std::sync::atomic::Ordering::Relaxed,
            );
        }
        f4_profile_add(|p| {
            p.build_ns += started.elapsed().as_nanos();
            p.word_ops += word_ops;
            p.specialise_word_ops += total.specialise_word_ops;
        });
        (Self { bases }, child.system().clone())
    }

    /// Under the batched rewrite ([`with_batched_rewrite`]): bring every
    /// basis's rows into the node's layout before the children share them,
    /// charged in the stage unit as a specialisation's rewrite is, and its
    /// wall time to the build phase.  Nothing to do otherwise.
    fn materialise_for_split(&mut self) {
        if self.bases.is_empty() || !batched_rewrite() {
            return;
        }
        let started = std::time::Instant::now();
        let mut total = InheritCost::default();
        for b in &mut self.bases {
            b.materialise_shared(&mut total);
        }
        let word_ops = total.word_ops();
        charge_word_ops(word_ops);
        f4_profile_add(|p| {
            p.build_ns += started.elapsed().as_nanos();
            p.word_ops += word_ops;
            p.specialise_word_ops += total.specialise_word_ops;
        });
    }
}

/// How the solver treats the inherited bases at a node, resolved once per
/// solve from the engine and the environment.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct InheritPolicy {
    /// Rebuild a child's bases from its own system when a generator's
    /// degree dropped, instead of specialising the parent's and inserting
    /// completion rows (`KIC_F4_DROP=rebuild`; completion, the engine's
    /// rule since it was introduced, is the default).  The rebuilt basis
    /// is the from-scratch step's row space `V_occurring(S')`, one end of
    /// the sandwich `ReducedBasis::specialise` completes into, so the tail
    /// — and with it every decision the solver takes — is the same.
    rebuild_on_drop: bool,
    /// Eliminate linear generators by substitution before any Macaulay
    /// work at a node (`KIC_LINEAR_ELIM=1|0`); see
    /// [`eliminate_linear_generators`].
    linear_elimination: bool,
    /// Build every basis with support-local multipliers
    /// (`KIC_F4_MULTIPLIERS=support|occurring`); see
    /// [`ReducedBasis::from_system_with`].
    support_local: bool,
}

impl InheritPolicy {
    /// The policy of a solve with `engine` (already resolved): linear
    /// elimination and support-local multipliers on under
    /// [`SolverEngine::InheritedF4`] and off otherwise, so the from-scratch
    /// reference (`KIC_F4_INHERIT=0`) walks the tree it always walked, and
    /// completion on a degree drop; each can be set from the environment.
    fn resolve(engine: SolverEngine) -> Self {
        static OVERRIDES: std::sync::OnceLock<(bool, Option<bool>, bool)> =
            std::sync::OnceLock::new();
        let &(rebuild, linear, occurring) = OVERRIDES.get_or_init(|| {
            (
                std::env::var("KIC_F4_DROP").as_deref() == Ok("rebuild"),
                match std::env::var("KIC_LINEAR_ELIM").as_deref() {
                    Ok("1") => Some(true),
                    Ok("0") => Some(false),
                    _ => None,
                },
                std::env::var("KIC_F4_MULTIPLIERS").as_deref() == Ok("occurring"),
            )
        });
        let inherited = matches!(engine, SolverEngine::InheritedF4 { .. });
        Self {
            rebuild_on_drop: inherited && rebuild,
            linear_elimination: linear.unwrap_or(inherited),
            support_local: inherited && !occurring,
        }
    }
}

/// Drop the zero generators, cloning the shared system only if it has any.
fn drop_zeros(system: &mut std::rc::Rc<Vec<F2BoolPoly>>) {
    if system.iter().any(|p| p.is_zero()) {
        std::rc::Rc::make_mut(system).retain(|p| !p.is_zero());
    }
}

/// Rounds of degree-fall closure the inherited engine runs per node on its
/// top-degree basis (`KIC_F4_CLOSURE_ROUNDS`, `0` for none).
fn closure_rounds() -> u32 {
    static ROUNDS: std::sync::OnceLock<u32> = std::sync::OnceLock::new();
    *ROUNDS.get_or_init(|| {
        std::env::var("KIC_F4_CLOSURE_ROUNDS")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(0)
    })
}

thread_local! {
    /// Root bases built ahead by [`prebuild_inherited_roots_lanes`], each
    /// with the system, degree and multiplier policy it was built for.
    static LANE_ROOTS: std::cell::RefCell<Vec<(Vec<F2BoolPoly>, u32, bool, ReducedBasis, InheritCost)>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

/// Take the root basis built ahead for exactly this system, if any.
fn take_lane_root(
    system: &[F2BoolPoly],
    degree: u32,
    support_local: bool,
) -> Option<(ReducedBasis, InheritCost)> {
    LANE_ROOTS.with(|roots| {
        let mut roots = roots.borrow_mut();
        if roots.is_empty() {
            return None;
        }
        let i = roots.iter().position(|(s, d, local, _, _)| {
            *d == degree && *local == support_local && s == system
        })?;
        let (_, _, _, basis, cost) = roots.swap_remove(i);
        Some((basis, cost))
    })
}

/// Root bases built ahead and not yet consumed on this thread.
pub fn lane_roots_pending() -> usize {
    LANE_ROOTS.with(|roots| roots.borrow().len())
}

/// Drop every root basis built ahead on this thread.
pub fn clear_lane_roots() {
    LANE_ROOTS.with(|roots| roots.borrow_mut().clear());
}

/// `KIC_F4_LANES=k`: how many decomposition roots a caller builds together
/// with [`prebuild_inherited_roots_lanes`] (`1`, the default, builds each
/// on its own).  Read once; capped at 64.
pub fn f4_lanes() -> usize {
    static LANES: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *LANES.get_or_init(|| {
        std::env::var("KIC_F4_LANES")
            .ok()
            .and_then(|v| v.parse::<usize>().ok())
            .unwrap_or(1)
            .clamp(1, 64)
    })
}

/// **Lane-batched root replay** (lit2026 W5).  Build the inherited-F4 root
/// bases of up to 64 solves at once with
/// [`ReducedBasis::from_systems_lanes`] and keep them for the solves, whose
/// first from-scratch build of an identical system at the same degree takes
/// its basis instead of building one ([`take_lane_root`]).  `systems` are
/// the equations each solve is handed.  A system the root would not reduce
/// as it stands — one holding `1`, a linear generator the solver eliminates
/// first, or a degree ladder of more than one rung — gets no basis and its
/// solve builds as before; so does any lane the batch could not hold.
///
/// Exact: a lane's basis is the reduced row echelon form of its own root
/// Macaulay row space, which is what the from-scratch root computes under
/// `KIC_F4_INHERIT_ROOT=rref` and spans the same space as the default
/// echelon root, so every refutation, forced variable, split and root is
/// the same.  Returns the batch's [`crate::cryptanalysis::inherited_f4::LaneStats`]
/// and how many lanes got a basis.
pub fn prebuild_inherited_roots_lanes(
    systems: &[Vec<F2BoolPoly>],
    n_vars: usize,
    engine: SolverEngine,
) -> (crate::cryptanalysis::inherited_f4::LaneStats, usize) {
    let engine = engine.effective();
    let none = (crate::cryptanalysis::inherited_f4::LaneStats::default(), 0);
    if !matches!(engine, SolverEngine::InheritedF4 { .. }) || closure_rounds() != 0 {
        return none;
    }
    let policy = InheritPolicy::resolve(engine);
    let mut eligible: Vec<(usize, Vec<F2BoolPoly>, u32)> = Vec::new();
    for (i, s) in systems.iter().enumerate() {
        let system: Vec<F2BoolPoly> = s.iter().filter(|p| !p.is_zero()).cloned().collect();
        if system.is_empty()
            || system.iter().any(is_constant_one)
            || (policy.linear_elimination && system.iter().any(is_linear_generator))
        {
            continue;
        }
        let Some(ladder) = engine.degree_ladder(system_degree(&system), n_vars) else {
            continue;
        };
        if ladder.start() != ladder.end() {
            continue;
        }
        eligible.push((i, system, *ladder.end()));
    }
    let mut total = crate::cryptanalysis::inherited_f4::LaneStats::default();
    let mut placed = 0usize;
    let mut degrees: Vec<u32> = eligible.iter().map(|e| e.2).collect();
    degrees.sort_unstable();
    degrees.dedup();
    for d in degrees {
        let group: Vec<&(usize, Vec<F2BoolPoly>, u32)> =
            eligible.iter().filter(|e| e.2 == d).collect();
        let slices: Vec<&[F2BoolPoly]> = group.iter().map(|e| e.1.as_slice()).collect();
        let (bases, stats) =
            ReducedBasis::from_systems_lanes(&slices, n_vars, d, policy.support_local);
        total.lanes += stats.lanes;
        total.lane_bits = total.lane_bits.max(stats.lane_bits);
        total.rows += stats.rows;
        total.columns += stats.columns;
        total.pivot_columns += stats.pivot_columns;
        total.pivot_passes += stats.pivot_passes;
        total.shared_columns += stats.shared_columns;
        total.lane_word_ops += stats.lane_word_ops;
        total.word_equivalent += stats.word_equivalent;
        total.oversize |= stats.oversize;
        LANE_ROOTS.with(|roots| {
            let mut roots = roots.borrow_mut();
            for (e, basis) in group.iter().zip(bases) {
                if let Some((basis, cost)) = basis {
                    roots.push((e.1.clone(), d, policy.support_local, basis, cost));
                    placed += 1;
                }
            }
        });
    }
    (total, placed)
}

/// Gate-first order: when a node's reduction forces variables, assign
/// them and ask the node oracle (the F6-IC geometry gate) **before**
/// specialising the node's bases by them, instead of after.  The oracle
/// reads only the assignment and the defined variables, so it decides the
/// same way either way; a refuted node then never pays for the
/// specialisations, and a continuing one specialises exactly as before
/// and is not asked again.  Every verdict, root, counter of the solve and
/// call of the oracle is unchanged; only the stage unit drops.
///
/// On by default (`research/f6_gate_first_x86_20261016`: F6-IC with the
/// pair index 1.34–1.73× fewer word XORs and 1.56–2.12× less CPU on nine
/// cells, x86 with the eager rewrite; 1.57–1.78× on aarch64 in
/// `research/lit2026_w5_lane_batched_f4_20261011`).  `KIC_F6_GATE_FIRST=0`
/// restores the specialise-then-ask order as a same-binary control;
/// [`set_gate_first`] overrides it on the calling thread.
fn gate_first() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if let Some(v) = GATE_FIRST_OVERRIDE.with(|c| c.get()) {
        return v;
    }
    *ENABLED.get_or_init(|| std::env::var("KIC_F6_GATE_FIRST").as_deref() != Ok("0"))
}

thread_local! {
    static GATE_FIRST_OVERRIDE: std::cell::Cell<Option<bool>> = const { std::cell::Cell::new(None) };
    /// Nodes the gate refuted before their forced variables were
    /// specialised in, and the specialisations so skipped.
    static GATE_FIRST_SKIPS: std::cell::Cell<(u64, u64)> = const { std::cell::Cell::new((0, 0)) };
    /// Per-node trace for the lane lockstep diagnostic.
    static NODE_TRACE: std::cell::RefCell<Option<Vec<NodeTraceEvent>>> =
        const { std::cell::RefCell::new(None) };
}

/// Override `KIC_F6_GATE_FIRST` on this thread (`None` restores it).
pub fn set_gate_first(enabled: Option<bool>) {
    GATE_FIRST_OVERRIDE.with(|c| c.set(enabled));
}

/// `(nodes, specialisations)` the gate-first order skipped on this thread.
pub fn gate_first_skips_thread() -> (u64, u64) {
    GATE_FIRST_SKIPS.with(|c| c.get())
}

/// **In-engine linear harvest** (round 2, item 05).  Every inherited-F4
/// reduction reads the node basis's whole linear tail
/// ([`ReducedBasis::linear_tail`]) and keeps only the decisive rows — `1`,
/// `v`, `v + 1`.  With a harvest configured, a node whose reduction forces
/// nothing (the solver would split next) instead appends the tail's
/// multi-variable rows with at most `max_vars` variables to its system as
/// generators, and the node's linear elimination
/// ([`eliminate_linear_generators`]) substitutes them away and rebuilds the
/// node's bases.  Each row is in the ideal of the node system, so the
/// roots are unchanged; every root is still verified against the original
/// equations.
///
/// **On by default** since round 2 item 05
/// (`research/ic_improve_20261015/05-linear-harvest/`), with the gate
/// widened in round 3 item 02
/// (`research/ic_improve3_20261015/02-harvest-gate/`): the default is
/// [`LINEAR_HARVEST_DEFAULT`] — root only, in solves whose root basis has
/// rank ≥ 331 (item 02's size gate; repair R8 dropped the gpv half, which
/// regressed against off at the small m = 2 cells; `KIC_LINEAR_HARVEST=r3`
/// restores item 02's `gpv OR rank` default, [`LINEAR_HARVEST_R3`]).
/// **Opt out with `KIC_LINEAR_HARVEST=0`**, which restores the
/// pre-harvest engine exactly (identical counters); `KIC_LINEAR_HARVEST=gpv`
/// restores item 05's gpv-only gate ([`LINEAR_HARVEST_GPV`]); `every`
/// harvests at every node (measured: regresses), and other specifications
/// are parsed by [`parse_linear_harvest`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LinearHarvest {
    /// Harvest rows with at most this many variables (`2..`).
    pub max_vars: u32,
    /// Harvest only at the root (before the first split).
    pub root_only: bool,
    /// Harvest only at a node with at least this many unassigned variables.
    pub min_free: u32,
    /// Harvest only in a solve whose input has fewer than
    /// `gpv_below_milli / 1000` non-zero generators per occurring variable
    /// (`u32::MAX`: no gate).  Counted on the original equations.
    pub gpv_below_milli: u32,
    /// Also harvest (OR with the gpv gate) in a solve whose input has at
    /// least this many occurring variables (`u32::MAX`: never by this
    /// route).  Round 3 item 02.
    pub or_occ_at_least: u32,
    /// Also harvest (OR with the gpv gate) where the basis the rows were
    /// read from has at least this rank (`u32::MAX`: never by this route).
    /// Round 3 item 02.
    pub or_rank_at_least: u32,
}

/// The default harvest (also `KIC_LINEAR_HARVEST=1`): root only, gated on
/// root basis rank `>= 331` alone (round 3 item 02's size gate), as
/// `parse_linear_harvest("root,gpv=0,rank=331")` stores it.
///
/// **Repair R8 (2026-10-26).** Round 3 item 02 shipped
/// `gpv < 0.9607 OR rank >= 331` ([`LINEAR_HARVEST_R3`]). Against harvest
/// off, the gpv half regresses at (17,9) m2 and (19,10) m2 (rank < 331), in two paired data
/// sets: `research/ic_improve3_20261015/02-harvest-gate/runs/fit_test.jsonl`
/// line 78 (production CPU off/default 0.873 [0.783, 0.974]) and
/// `research/ic_r8_harvest_default_20261026/` (production word operations
/// 0.843 and 0.852, CIs excluding 1). Every cell where the default wins has
/// rank >= 331, so dropping the gpv half keeps the measured wins and makes
/// the default counter-identical to off where it lost.
pub const LINEAR_HARVEST_DEFAULT: LinearHarvest = LinearHarvest {
    max_vars: u32::MAX,
    root_only: true,
    min_free: 0,
    gpv_below_milli: 0,
    or_occ_at_least: u32::MAX,
    or_rank_at_least: 331,
};

/// The default shipped by round 3 item 02 (`KIC_LINEAR_HARVEST=r3`):
/// `gpv < 0.9607 OR rank >= 331`, as
/// `parse_linear_harvest("root,gpv=0.9607,rank=331")` stores it.  Kept as the
/// same-binary control for repair R8.
pub const LINEAR_HARVEST_R3: LinearHarvest = LinearHarvest {
    gpv_below_milli: 961,
    ..LINEAR_HARVEST_DEFAULT
};

/// Item 05's default before round 3 item 02 (`KIC_LINEAR_HARVEST=gpv`):
/// root only, gated on generators per occurring variable `< 0.961` alone,
/// as `parse_linear_harvest("root,gpv=0.9607")` stores it.
pub const LINEAR_HARVEST_GPV: LinearHarvest = LinearHarvest {
    gpv_below_milli: 961,
    or_rank_at_least: u32::MAX,
    ..LINEAR_HARVEST_DEFAULT
};

/// Every node, every multi-variable row, no gate (`KIC_LINEAR_HARVEST=every`);
/// also the base that [`parse_linear_harvest`]'s modifiers start from.
pub const LINEAR_HARVEST_EVERY_NODE: LinearHarvest = LinearHarvest {
    max_vars: u32::MAX,
    root_only: false,
    min_free: 0,
    gpv_below_milli: u32::MAX,
    or_occ_at_least: u32::MAX,
    or_rank_at_least: u32::MAX,
};

thread_local! {
    static LINEAR_HARVEST_OVERRIDE: std::cell::Cell<Option<Option<LinearHarvest>>> =
        const { std::cell::Cell::new(None) };
    /// `(harvest events, rows harvested)` on this thread.
    static LINEAR_HARVEST_COUNTS: std::cell::Cell<(u64, u64)> = const { std::cell::Cell::new((0, 0)) };
}

/// Parse a harvest specification: `1` for [`LINEAR_HARVEST_DEFAULT`],
/// `gpv` for [`LINEAR_HARVEST_GPV`], `every` for
/// [`LINEAR_HARVEST_EVERY_NODE`], or modifiers of the latter,
/// comma-separated `k=<max vars>`, `root`, `free=<min free>`,
/// `gpv=<generators per variable bound>`, and the OR-ed size gates
/// `rank=<root basis rank>` and `occ=<occurring variables>`; `0` or empty
/// is off.
pub fn parse_linear_harvest(spec: &str) -> Option<LinearHarvest> {
    let spec = spec.trim();
    if spec.is_empty() || spec == "0" {
        return None;
    }
    if spec == "1" {
        return Some(LINEAR_HARVEST_DEFAULT);
    }
    if spec == "gpv" {
        return Some(LINEAR_HARVEST_GPV);
    }
    if spec == "r3" {
        return Some(LINEAR_HARVEST_R3);
    }
    let mut h = LINEAR_HARVEST_EVERY_NODE;
    if spec == "every" {
        return Some(h);
    }
    for part in spec.split(',') {
        let part = part.trim();
        if part == "root" {
            h.root_only = true;
        } else if let Some(k) = part.strip_prefix("k=") {
            h.max_vars = k.parse().ok()?;
        } else if let Some(f) = part.strip_prefix("free=") {
            h.min_free = f.parse().ok()?;
        } else if let Some(g) = part.strip_prefix("gpv=") {
            let g: f64 = g.parse().ok()?;
            h.gpv_below_milli = (g * 1000.0).round() as u32;
        } else if let Some(o) = part.strip_prefix("occ=") {
            h.or_occ_at_least = o.parse().ok()?;
        } else if let Some(r) = part.strip_prefix("rank=") {
            h.or_rank_at_least = r.parse().ok()?;
        } else if part != "1" {
            return None;
        }
    }
    Some(h)
}

/// The harvest in force on this thread: [`set_linear_harvest`]'s override,
/// else `KIC_LINEAR_HARVEST` (read once): unset means
/// [`LINEAR_HARVEST_DEFAULT`], `0` turns the harvest off (the engine before
/// item 05, counter for counter), `gpv` is item 05's gate
/// ([`LINEAR_HARVEST_GPV`]), anything else is [`parse_linear_harvest`]d.
pub fn linear_harvest() -> Option<LinearHarvest> {
    static ENV: std::sync::OnceLock<Option<LinearHarvest>> = std::sync::OnceLock::new();
    if LEGACY_NO_LINEAR_HARVEST.with(|c| c.get()) {
        return None;
    }
    let chosen = match LINEAR_HARVEST_OVERRIDE.with(|c| c.get()) {
        Some(v) => v,
        None => *ENV.get_or_init(|| match std::env::var("KIC_LINEAR_HARVEST") {
            Err(_) => Some(LINEAR_HARVEST_DEFAULT),
            Ok(s) => parse_linear_harvest(&s),
        }),
    };
    if chosen == Some(LINEAR_HARVEST_DEFAULT) && LEGACY_HARVEST_R3.with(|c| c.get()) {
        return Some(LINEAR_HARVEST_R3);
    }
    chosen
}

// The replay audit's view of a record made before the harvest was on by
// default (`ecbench::legacy`): no harvest at all, whatever a caller's
// override says, since the oracle sets and clears that override around each
// solve.  Per thread.
thread_local! {
    static LEGACY_NO_LINEAR_HARVEST: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

// The replay audit's view of a record made while the harvest default was
// round 3 item 02's `gpv OR rank >= 331` gate ([`LINEAR_HARVEST_R3`]), before
// repair R8 (`59fcca75d4`, 2026-10-26) narrowed the default to the rank gate:
// wherever the current default is chosen, the R3 gate is used instead.  An
// explicit `gpv`, `every` or `off` choice is untouched.  Per thread.
thread_local! {
    static LEGACY_HARVEST_R3: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Count the default harvest as round 3 item 02 shipped it (before repair
/// R8); `false` restores the current default.
pub fn set_legacy_harvest_r3(on: bool) {
    LEGACY_HARVEST_R3.with(|c| c.set(on));
}

/// Count as the engine did before the harvest was the default; `false`
/// restores the normal choice.
pub fn set_legacy_no_linear_harvest(on: bool) {
    LEGACY_NO_LINEAR_HARVEST.with(|c| c.set(on));
}

/// Override `KIC_LINEAR_HARVEST` on this thread (`None` restores it;
/// `Some(None)` forces it off).
pub fn set_linear_harvest(cfg: Option<Option<LinearHarvest>>) {
    LINEAR_HARVEST_OVERRIDE.with(|c| c.set(cfg));
}

/// `(harvest events, rows harvested)` on this thread so far.
pub fn linear_harvest_counts_thread() -> (u64, u64) {
    LINEAR_HARVEST_COUNTS.with(|c| c.get())
}

/// Reset [`linear_harvest_counts_thread`].
pub fn linear_harvest_counts_reset() {
    LINEAR_HARVEST_COUNTS.with(|c| c.set((0, 0)));
}

/// The harvest's per-solve gate: non-zero generators per occurring
/// variable of `system` below `gpv_below_milli / 1000`.
fn linear_harvest_gate(system: &[F2BoolPoly], gpv_below_milli: u32) -> bool {
    if gpv_below_milli == u32::MAX {
        return true;
    }
    let gens = system.iter().filter(|p| !p.is_zero()).count() as u64;
    let occurring = system
        .iter()
        .flat_map(|p| p.terms.iter())
        .fold(0 as Mask, |acc, t| acc | t.mask)
        .count_ones() as u64;
    gens * 1000 < gpv_below_milli as u64 * occurring
}

/// The harvest's size gate (round 3 item 02), OR-ed with the gpv gate:
/// the input has at least `or_occ_at_least` occurring variables, or the
/// node's largest basis has rank at least `or_rank_at_least`.
fn linear_harvest_size_gate(
    system: &[F2BoolPoly],
    bases: &InheritedBases,
    h: &LinearHarvest,
) -> bool {
    if h.or_rank_at_least != u32::MAX
        && bases
            .bases
            .iter()
            .map(ReducedBasis::rank)
            .max()
            .unwrap_or(0) as u64
            >= h.or_rank_at_least as u64
    {
        return true;
    }
    h.or_occ_at_least != u32::MAX
        && system
            .iter()
            .flat_map(|p| p.terms.iter())
            .fold(0 as Mask, |acc, t| acc | t.mask)
            .count_ones()
            >= h.or_occ_at_least
}

/// The decisive-row test of [`ReducedBasis::decisive_rows`]: `1`, or one
/// variable with an optional constant.
fn is_decisive_tail_row(p: &F2BoolPoly) -> bool {
    (p.terms.len() == 1 && p.terms[0].mask == 0)
        || (p.terms.len() <= 2
            && p.terms.iter().filter(|t| t.mask.count_ones() == 1).count() == 1
            && p.terms.iter().all(|t| t.mask.count_ones() <= 1))
}

/// Split a linear tail into its decisive rows (in order, as
/// [`ReducedBasis::decisive_rows`] returns them) and, into `harvest`, the
/// multi-variable rows with at most `max_vars` variables.
fn split_linear_tail(
    tail: Vec<F2BoolPoly>,
    max_vars: u32,
    harvest: &mut Vec<F2BoolPoly>,
) -> Vec<F2BoolPoly> {
    harvest.clear();
    let mut decisive = Vec::new();
    for p in tail {
        if is_decisive_tail_row(&p) {
            decisive.push(p);
        } else {
            let vars = p.terms.iter().filter(|t| t.mask != 0).count() as u32;
            if vars <= max_vars {
                harvest.push(p);
            }
        }
    }
    decisive
}

/// One reduction of the splitting tree, as the lane lockstep diagnostic
/// sees it: which variables were assigned (or eliminated) and to what, and
/// the thread's stage-unit total when the node reduced.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NodeTraceEvent {
    pub assigned: Mask,
    pub values: Mask,
    pub word_ops: u64,
}

/// Start (`true`) or stop recording [`NodeTraceEvent`]s on this thread.
pub fn set_node_trace(enabled: bool) {
    NODE_TRACE.with(|t| *t.borrow_mut() = enabled.then(Vec::new));
}

/// Take the events recorded so far, leaving the trace on and empty.
pub fn take_node_trace() -> Vec<NodeTraceEvent> {
    NODE_TRACE.with(|t| {
        t.borrow_mut()
            .as_mut()
            .map(std::mem::take)
            .unwrap_or_default()
    })
}

fn note_node(assignment: &[Option<bool>]) {
    NODE_TRACE.with(|t| {
        if let Some(events) = t.borrow_mut().as_mut() {
            let (mut assigned, mut values): (Mask, Mask) = (0, 0);
            for (v, a) in assignment.iter().enumerate() {
                if let Some(x) = a {
                    assigned |= bit(v as u32);
                    values |= Mask::from(*x) << v;
                }
            }
            events.push(NodeTraceEvent {
                assigned,
                values,
                word_ops: f4_word_ops_thread(),
            });
        }
    });
}

/// The inherited engine's reduction: read the decisive rows off the node's
/// bases, building a basis from scratch only for a degree no ancestor has
/// reached.  Mirrors `reduce_system_uncached`'s ladder, decisiveness test
/// and counters so a solve is comparable call for call.
fn reduce_inherited(
    system: &[F2BoolPoly],
    canonical: bool,
    n_vars: usize,
    engine: SolverEngine,
    support_local: bool,
    bases: &mut InheritedBases,
    stats: &mut SolveStats,
    mut harvest: Option<(u32, &mut Vec<F2BoolPoly>)>,
) -> Option<Vec<F2BoolPoly>> {
    stats.reductions += 1;
    if let Some((_, buf)) = harvest.as_mut() {
        buf.clear();
    }
    dump_node_system(system, n_vars, engine);
    // A canonical polynomial lists its terms highest degree first, so its
    // degree is its first term's; otherwise scan every term.
    let degree = if canonical {
        debug_assert!(system.iter().all(F2BoolPoly::is_canonical));
        system
            .iter()
            .filter_map(|p| p.terms.first())
            .map(|t| t.degree())
            .max()
            .unwrap_or(0)
    } else {
        system_degree(system)
    };
    let ladder = engine.degree_ladder(degree, n_vars)?;
    let top = *ladder.end();
    let mut best: Option<Vec<F2BoolPoly>> = None;
    for d in ladder {
        if system.is_empty() {
            best = Some(Vec::new());
            break;
        }
        let index = match bases.position(d) {
            Some(i) => i,
            None => {
                let started = std::time::Instant::now();
                let profile =
                    F4_INHERITED_BASIS_PROFILE_ENABLED.load(std::sync::atomic::Ordering::Relaxed);
                if profile {
                    inherited_basis_counters::ROOT_CALLS
                        .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                }
                let rounds = if d == top { closure_rounds() } else { 0 };
                let prebuilt = if rounds == 0 {
                    take_lane_root(system, d, support_local)
                } else {
                    None
                };
                // Prefix-cached root (`KIC_F4_PREFIX_ROOT=1`, off by
                // default): the first reduction of a solve whose leading
                // generators the decomposer marked target-free.  Exact; see
                // `inherited_f4::prefix`.
                let prebuilt = match prebuilt {
                    Some(root) => Some(root),
                    None if rounds == 0
                        && stats.reductions == 1
                        && crate::cryptanalysis::inherited_f4::prefix_root_enabled() =>
                    {
                        ReducedBasis::from_system_with_prefix(
                            system,
                            crate::cryptanalysis::inherited_f4::prefix_hint(),
                            n_vars,
                            d,
                            support_local,
                        )
                    }
                    None => None,
                };
                let built = match prebuilt {
                    Some(root) => Some(root),
                    None => ReducedBasis::from_system_closed_with(
                        system,
                        n_vars,
                        d,
                        rounds,
                        support_local,
                    ),
                };
                if profile {
                    inherited_basis_counters::ROOT_NS.fetch_add(
                        started.elapsed().as_nanos() as u64,
                        std::sync::atomic::Ordering::Relaxed,
                    );
                }
                match built {
                    Some((basis, cost)) => {
                        let word_ops = cost.word_ops();
                        charge_word_ops(word_ops);
                        f4_profile_add(|p| {
                            p.build_ns += started.elapsed().as_nanos();
                            p.word_ops += word_ops;
                        });
                        bases.bases.push(basis);
                        bases.bases.len() - 1
                    }
                    None => {
                        stats.oversize += 1;
                        f4_profile_add(|p| p.oversize += 1);
                        break;
                    }
                }
            }
        };
        let basis = &mut bases.bases[index];
        debug_assert_eq!(
            basis.system.as_slice(),
            system,
            "basis out of step with the node system"
        );
        let started = std::time::Instant::now();
        let mut cost = InheritCost::default();
        let rows = match harvest.as_mut() {
            None => basis.decisive_rows(&mut cost),
            Some((max_vars, buf)) => {
                split_linear_tail(basis.linear_tail(&mut cost), *max_vars, buf)
            }
        };
        let word_ops = cost.word_ops();
        charge_word_ops(word_ops);
        let (rank, columns) = (basis.rank() as u64, basis.columns() as u64);
        f4_profile_add(|p| {
            p.calls += 1;
            p.reduce_ns += started.elapsed().as_nanos();
            p.rows += rank;
            p.cols += columns;
            p.word_ops += word_ops;
        });
        stats.max_degree_built = stats.max_degree_built.max(d);
        let decisive =
            rows.iter().any(is_constant_one) || rows.iter().any(|p| forced_assignment(p).is_some());
        best = Some(rows);
        if decisive {
            break;
        }
    }
    best
}

/// Is `p` a linear generator — degree one, with at least one variable?
fn is_linear_generator(p: &F2BoolPoly) -> bool {
    p.terms.iter().any(|t| t.mask != 0) && p.terms.iter().all(|t| t.mask.count_ones() <= 1)
}

/// What [`eliminate_linear_generators`] did to a node's system.
enum LinearElimination {
    /// No generator is linear.
    Nothing,
    /// The linear generators are inconsistent: the node is refuted.
    Refuted,
    /// The linear generators were solved for their pivots and substituted
    /// away.
    Substituted {
        /// The remaining generators, rewritten; zeros dropped.
        system: Vec<F2BoolPoly>,
        /// Pivots the linear generators fix outright, `v = c`.
        forced: Vec<(u32, bool)>,
        /// Pivots defined by the rest, `v = Σ_{u ∈ rest} u + c`, as
        /// `(v, rest, c)`: `rest` holds no pivot, and no variable in it is
        /// defined by a later entry of the same call.
        defined: Vec<(u32, Mask, bool)>,
    },
}

/// **Linear elimination at a node.**  Gauss–Jordan the node's degree-one
/// generators, pivoting each on its largest variable (the lowest index,
/// as a reduced Macaulay row's pivot is its largest monomial), and
/// substitute every pivot `v := Σ rest + c` into the other generators.
///
/// Substituting an affine form for a variable is a ring homomorphism of
/// the Boolean ring (an affine form is idempotent), so the rewritten
/// system has exactly the roots of the original restricted to the affine
/// subspace the linear generators cut out, and each root of it extends to
/// exactly one root of the original through the definitions.  It needs no
/// Macaulay matrix: a linear generator is already in the tail every
/// reduction would read, so the step only acts earlier and without the
/// products of the linear generators by every monomial of degree
/// `D − 1` that the node's matrices would otherwise carry.  Where the
/// forms define every pivot outright the step is propagation; where some
/// pivot is defined by other variables it removes a variable the splitter
/// would otherwise branch on.
///
/// Charged in the stage unit: one word operation per row operation of the
/// elimination (each row is one 64-bit mask) and one per monomial the
/// substitution writes.
fn eliminate_linear_generators(system: &[F2BoolPoly], word_ops: &mut u64) -> LinearElimination {
    if !system.iter().any(is_linear_generator) {
        return LinearElimination::Nothing;
    }
    let mut rows: Vec<(Mask, bool)> = system
        .iter()
        .filter(|p| is_linear_generator(p))
        .map(|p| {
            p.terms.iter().fold((0 as Mask, false), |(mask, c), t| {
                if t.mask == 0 {
                    (mask, !c)
                } else {
                    (mask ^ t.mask, c)
                }
            })
        })
        .collect();
    let mut pivots: Vec<(u32, Mask, bool)> = Vec::new();
    while let Some((mask, c)) = rows.pop() {
        if mask == 0 {
            if c {
                return LinearElimination::Refuted;
            }
            continue;
        }
        let v = mask.trailing_zeros();
        let bit = bit(v);
        for row in rows.iter_mut().filter(|row| row.0 & bit != 0) {
            row.0 ^= mask;
            row.1 ^= c;
            *word_ops += 1;
        }
        for pivot in pivots.iter_mut().filter(|pivot| pivot.1 & bit != 0) {
            pivot.1 ^= mask;
            pivot.2 ^= c;
            *word_ops += 1;
        }
        pivots.push((v, mask & !bit, c));
    }
    let n_vars = system[0].n_vars;
    let pivot_mask = pivots.iter().fold(0 as Mask, |acc, p| acc | bit(p.0));
    let definition = |v: u32| pivots.iter().find(|p| p.0 == v).expect("a pivot");
    let mut expansion: Vec<Mask> = Vec::new();
    let rewritten: Vec<F2BoolPoly> = system
        .iter()
        .filter(|p| !is_linear_generator(p))
        .filter_map(|p| {
            let mut terms: Vec<Mask> = Vec::with_capacity(p.terms.len());
            for t in &p.terms {
                let hit = t.mask & pivot_mask;
                if hit == 0 {
                    terms.push(t.mask);
                    continue;
                }
                // t = base · Π_{v ∈ hit} (Σ rest_v + c_v), expanded one
                // pivot at a time; every monomial written is charged.
                expansion.clear();
                expansion.push(t.mask & !hit);
                let mut left = hit;
                while left != 0 {
                    let &(_, rest, c) = definition(left.trailing_zeros());
                    left &= left - 1;
                    let before = expansion.len();
                    for k in 0..before {
                        let base = expansion[k];
                        let mut r = rest;
                        while r != 0 {
                            expansion.push(base | bit(r.trailing_zeros()));
                            r &= r - 1;
                        }
                    }
                    if !c {
                        expansion.drain(..before);
                    }
                    *word_ops += expansion.len() as u64;
                }
                terms.extend_from_slice(&expansion);
            }
            // `bitop/v1`: the pivot test of every term and the canonical
            // rebuild (the expansion's writes are in the stage unit)
            bitop_tally::word_ops(
                p.terms.len() as u64 + bitop_tally::poly::from_monos(terms.len()),
            );
            let q = F2BoolPoly::from_monos(
                terms.into_iter().map(F2BoolMono::from_mask).collect(),
                n_vars,
            );
            (!q.is_zero()).then_some(q)
        })
        .collect();
    let (forced, defined): (Vec<_>, Vec<_>) = pivots.into_iter().partition(|p| p.1 == 0);
    LinearElimination::Substituted {
        system: rewritten,
        forced: forced.into_iter().map(|(v, _, c)| (v, c)).collect(),
        defined,
    }
}

/// The point an assignment denotes, each eliminated variable recovered
/// from its definition, the latest definition first (an earlier one may
/// name a variable a later one defines, never the reverse).
fn point_with_definitions(assignment: &[Option<bool>], defined: &[(u32, Mask, bool)]) -> Mask {
    let mut point: Mask = 0;
    for (variable, value) in assignment.iter().enumerate() {
        if *value == Some(true) {
            point |= bit(variable as u32);
        }
    }
    for &(v, rest, c) in defined.iter().rev() {
        let value = ((point & rest).count_ones() & 1 == 1) ^ c;
        point = (point & !bit(v)) | ((value as Mask) << v);
    }
    point
}

/// **Solve a Boolean system** by algebraic reduction plus splitting.
///
/// At each node the system is reduced ([`matrix_f4_f2`] by default,
/// Buchberger on request).  A reduction that yields the constant `1`
/// closes the branch — no search happens at all, which is the whole
/// point of doing algebra instead of enumeration.  Rows that have
/// collapsed to `v_i` or `v_i + 1` are propagated; when the algebra
/// stalls, the solver splits on the lowest free variable and recurses.
///
/// Every returned assignment is verified against the original
/// equations, so no spurious root can escape.
pub fn solve_boolean_system(
    equations: &[F2BoolPoly],
    n_vars: usize,
    opts: &SolveOptions,
) -> (Vec<Mask>, SolveStats) {
    solve_boolean_system_filtered(equations, n_vars, opts, |_| false)
}

/// As [`solve_boolean_system`], but `accept` is called on each verified
/// solution as it is found; returning `true` stops the search
/// immediately (used to stop at the first root that lifts to a real
/// point decomposition).
pub fn solve_boolean_system_filtered(
    equations: &[F2BoolPoly],
    n_vars: usize,
    opts: &SolveOptions,
    accept: impl FnMut(Mask) -> bool,
) -> (Vec<Mask>, SolveStats) {
    let opts = opts.resolve();
    solve_with_policy(
        equations,
        n_vars,
        &opts,
        InheritPolicy::resolve(opts.engine),
        accept,
    )
}

/// An exact IC-specific decision at a partial Boolean assignment. A
/// `Refute` decision must prove that no *accepted relation* extends this
/// assignment; a `Witness` decision must have independently checked the
/// returned group relation. The generic Boolean solver does not inspect
/// that proof and is unchanged when no node oracle is supplied.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NodeOracleDecision {
    Continue,
    Refute,
    Witness,
}

/// Search with an exact node oracle. `defined_mask` marks variables held as
/// placeholders for affine definitions; their `assignment` values are not
/// facts and must not be used in geometric checks.
pub fn solve_boolean_system_with_node_oracle(
    equations: &[F2BoolPoly],
    n_vars: usize,
    opts: &SolveOptions,
    accept: impl FnMut(Mask) -> bool,
    node_oracle: impl FnMut(&[Option<bool>], Mask) -> NodeOracleDecision,
) -> (Vec<Mask>, SolveStats) {
    let opts = opts.resolve();
    solve_with_policy_and_oracle(
        equations,
        n_vars,
        &opts,
        InheritPolicy::resolve(opts.engine),
        accept,
        node_oracle,
        false,
    )
}

/// [`solve_boolean_system_filtered`] with resolved options and an explicit
/// [`InheritPolicy`] — the environment is not read, so tests can run both
/// policies side by side.
fn solve_with_policy(
    equations: &[F2BoolPoly],
    n_vars: usize,
    opts: &SolveOptions,
    policy: InheritPolicy,
    accept: impl FnMut(Mask) -> bool,
) -> (Vec<Mask>, SolveStats) {
    let depth = PARALLEL_DEPTH_OVERRIDE
        .with(|c| c.get())
        .unwrap_or_else(parallel_depth);
    let saved = PARALLEL_LEVELS.with(|c| c.replace(depth));
    let result = solve_with_policy_and_oracle_inner(
        equations,
        n_vars,
        opts,
        policy,
        accept,
        |_, _| NodeOracleDecision::Continue,
        true,
    );
    PARALLEL_LEVELS.with(|c| c.set(saved));
    result
}

fn solve_with_policy_and_oracle(
    equations: &[F2BoolPoly],
    n_vars: usize,
    opts: &SolveOptions,
    policy: InheritPolicy,
    accept: impl FnMut(Mask) -> bool,
    node_oracle: impl FnMut(&[Option<bool>], Mask) -> NodeOracleDecision,
    tail_allowed: bool,
) -> (Vec<Mask>, SolveStats) {
    // A node oracle runs on the calling thread only: no parallel split.
    let saved = PARALLEL_LEVELS.with(|c| c.replace(0));
    let result = solve_with_policy_and_oracle_inner(
        equations,
        n_vars,
        opts,
        policy,
        accept,
        node_oracle,
        tail_allowed,
    );
    PARALLEL_LEVELS.with(|c| c.set(saved));
    result
}

fn solve_with_policy_and_oracle_inner(
    equations: &[F2BoolPoly],
    n_vars: usize,
    opts: &SolveOptions,
    policy: InheritPolicy,
    mut accept: impl FnMut(Mask) -> bool,
    mut node_oracle: impl FnMut(&[Option<bool>], Mask) -> NodeOracleDecision,
    tail_allowed: bool,
) -> (Vec<Mask>, SolveStats) {
    let mut stats = SolveStats::default();
    let mut out = Vec::new();
    let mut stop = false;
    // Every polynomial the solve substitutes is an input equation or the
    // result of a substitution, which is canonical; so when the inputs
    // are, the order check can be done once here instead of per call.
    let canonical = equations.iter().all(F2BoolPoly::is_canonical);
    solve_rec(
        equations.to_vec(),
        canonical,
        equations,
        vec![None; n_vars],
        n_vars,
        opts,
        policy,
        tail_allowed,
        &mut stats,
        &mut out,
        &mut accept,
        &mut node_oracle,
        &mut stop,
        None,
        Vec::new(),
    );
    (out, stats)
}

thread_local! {
    /// Splits on the path from the root of the serial solve to the current
    /// node (read only by [`SplitRule::ShrinkRoot`]; balanced around each
    /// serial split, so it never changes any counter).
    static SPLIT_DEPTH: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
    /// Split levels left that run their two children on separate threads
    /// ([`solve_children_parallel`]); set from `KIC_SOLVE_PARALLEL_DEPTH` by
    /// a solve without a node oracle, zero otherwise.
    static PARALLEL_LEVELS: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
    static PARALLEL_DEPTH_OVERRIDE: std::cell::Cell<Option<u32>> = const { std::cell::Cell::new(None) };
}

/// Override `KIC_SOLVE_PARALLEL_DEPTH` on this thread (`None` restores it).
pub fn set_parallel_depth(depth: Option<u32>) {
    PARALLEL_DEPTH_OVERRIDE.with(|c| c.set(depth));
}

/// `KIC_SOLVE_PARALLEL_DEPTH=k` runs the first `k` split levels of a solve
/// without a node oracle as `2^k` independent subtrees in parallel; `0`
/// (the default) keeps the solve on one thread.  Read once per process.
///
/// A parallel child builds its bases from scratch rather than specialising
/// its parent's (the inherited bases are single-threaded), so the counted
/// work differs from the sequential solve's and a run with it set is not a
/// stage-unit measurement; ecbench refuses `KIC_*` overrides.  Roots,
/// their order and the accepted root are the sequential solve's.
fn parallel_depth() -> u32 {
    static DEPTH: std::sync::OnceLock<u32> = std::sync::OnceLock::new();
    *DEPTH.get_or_init(|| {
        std::env::var("KIC_SOLVE_PARALLEL_DEPTH")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(0)
    })
}

/// A parallel child accepts no root itself (the merge does); a named
/// function, not a closure, so the recursion instantiates one `solve_rec`.
fn accept_none(_: Mask) -> bool {
    false
}

/// A parallel child runs without a node oracle.
fn no_oracle(_: &[Option<bool>], _: Mask) -> NodeOracleDecision {
    NodeOracleDecision::Continue
}

/// Sum `child`'s counters into `stats`: the work of a subtree solved apart.
fn absorb_stats(stats: &mut SolveStats, child: &SolveStats) {
    stats.reductions += child.reductions;
    stats.infeasible_branches += child.infeasible_branches;
    stats.propagations += child.propagations;
    stats.splits += child.splits;
    stats.tail_enumerations += child.tail_enumerations;
    stats.tail_assignments_tested += child.tail_assignments_tested;
    stats.deferred_splits += child.deferred_splits;
    stats.exhausted |= child.exhausted;
    stats.unsupported |= child.unsupported;
    stats.max_degree_built = stats.max_degree_built.max(child.max_degree_built);
    stats.oversize += child.oversize;
    stats.eliminated += child.eliminated;
    stats.geometric_refutations += child.geometric_refutations;
    stats.geometric_witnesses += child.geometric_witnesses;
}

/// The two children of a split, each solved as an independent root on its
/// own thread, then merged in the sequential order: the `false` subtree's
/// roots before the `true` subtree's, each offered to `accept` in turn and
/// the solve stopped at the first it accepts, as the sequential recursion
/// would have stopped there.  A child sees no node oracle and accepts
/// nothing itself, so it explores its whole subtree; the merge decides.
#[allow(clippy::too_many_arguments)]
fn solve_children_parallel(
    system: &[F2BoolPoly],
    canonical: bool,
    original: &[F2BoolPoly],
    assignment: &[Option<bool>],
    free: usize,
    n_vars: usize,
    opts: &SolveOptions,
    policy: InheritPolicy,
    tail_allowed: bool,
    stats: &mut SolveStats,
    out: &mut Vec<Mask>,
    accept: &mut impl FnMut(Mask) -> bool,
    stop: &mut bool,
    defined: &[(u32, Mask, bool)],
) {
    let levels = PARALLEL_LEVELS.with(|c| c.get());
    let caller = std::thread::current().id();
    let budget = opts.node_budget.saturating_sub(stats.reductions);
    let run = |value: bool| {
        bitop_tally::word_ops((assignment.len() as u64).div_ceil(8));
        let mut branch = assignment.to_vec();
        branch[free] = Some(value);
        let specialised: Vec<F2BoolPoly> = system
            .iter()
            .map(|p| substitute_in_solve(p, free as u32, value, canonical))
            .collect();
        let saved = PARALLEL_LEVELS.with(|c| c.replace(levels - 1));
        let before = ThreadWork::now();
        let child_opts = SolveOptions {
            node_budget: budget,
            ..*opts
        };
        let mut child_stats = SolveStats::default();
        let mut child_out = Vec::new();
        let mut child_stop = false;
        solve_rec(
            specialised,
            canonical,
            original,
            branch,
            n_vars,
            &child_opts,
            policy,
            tail_allowed,
            &mut child_stats,
            &mut child_out,
            &mut accept_none,
            &mut no_oracle,
            &mut child_stop,
            None,
            defined.to_vec(),
        );
        let work = ThreadWork::since(before);
        PARALLEL_LEVELS.with(|c| c.set(saved));
        let elsewhere = std::thread::current().id() != caller;
        (child_stats, child_out, elsewhere.then_some(work))
    };
    let (low, high) = rayon::join(|| run(false), || run(true));
    for (child_stats, child_out, work) in [low, high] {
        absorb_stats(stats, &child_stats);
        if let Some(work) = work {
            work.credit();
        }
        if *stop || out.len() >= opts.max_solutions {
            continue;
        }
        for pt in child_out {
            if out.len() >= opts.max_solutions {
                break;
            }
            out.push(pt);
            if accept(pt) {
                *stop = true;
                break;
            }
        }
    }
}

/// `KIC_F4_EARLY_ORACLE=0` makes a child specialise its bases before asking
/// the node oracle, as it did before; a same-binary control, read once.
fn early_oracle_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    !LEGACY_PRE_1646.with(|c| c.get())
        && *ENABLED.get_or_init(|| std::env::var("KIC_F4_EARLY_ORACLE").as_deref() != Ok("0"))
}

/// Exact bounded quadratic completion, in the same low-variable-first DFS
/// order as the matrix solver. Unsupported degrees/widths simply recurse.
fn quadratic_tail_roots(
    equations: &[F2BoolPoly],
    assignment: &[Option<bool>],
) -> Option<(Vec<usize>, Vec<u64>)> {
    use crate::cryptanalysis::mq_fes::{gray_incremental_find_all, QuadraticForm};
    let variables: Vec<_> = assignment
        .iter()
        .enumerate()
        .filter_map(|(v, value)| value.is_none().then_some(v))
        .collect();
    if assignment.len() > 64 || variables.is_empty() || variables.len() > 16 || equations.len() > 64
    {
        return None;
    }
    let mut local = [u8::MAX; 64];
    let mut false_mask: Mask = 0;
    let mut true_mask: Mask = 0;
    for (v, value) in assignment.iter().enumerate() {
        match value {
            Some(false) => false_mask |= bit(v as u32),
            Some(true) => true_mask |= bit(v as u32),
            None => {}
        }
    }
    for (i, &v) in variables.iter().enumerate() {
        local[v] = i as u8;
    }
    let forms: Option<Vec<_>> = equations
        .iter()
        .map(|p| {
            let mut form = QuadraticForm {
                n: variables.len(),
                constant: false,
                linear: vec![false; variables.len()],
                quad: (0..variables.len()).map(|i| vec![false; i]).collect(),
            };
            for term in &p.terms {
                if term.mask & false_mask != 0 {
                    continue;
                }
                let mut mask = term.mask & !true_mask;
                let degree = mask.count_ones();
                if degree > 2 {
                    return None;
                }
                if mask == 0 {
                    form.constant ^= true;
                    continue;
                }
                let a = local[mask.trailing_zeros() as usize] as usize;
                if a >= variables.len() {
                    return None;
                }
                mask &= mask - 1;
                if mask == 0 {
                    form.linear[a] ^= true;
                } else {
                    let b = local[mask.trailing_zeros() as usize] as usize;
                    if b >= variables.len() {
                        return None;
                    }
                    form.quad[a.max(b)][a.min(b)] ^= true;
                }
            }
            Some(form)
        })
        .collect();
    let forms = forms?;
    let count = 1usize << variables.len();
    let mut roots = if forms.is_empty() {
        (0..count as u64).collect()
    } else {
        gray_incremental_find_all(&forms, count)?
    };
    // Lowest free variable is the outer DFS branch, hence the most
    // significant position in the root-order key, not the numeric mask.
    roots.sort_unstable_by_key(|root| root.reverse_bits());
    Some((variables, roots))
}

#[allow(clippy::too_many_arguments)]
fn solve_rec(
    system: Vec<F2BoolPoly>,
    canonical: bool,
    original: &[F2BoolPoly],
    mut assignment: Vec<Option<bool>>,
    n_vars: usize,
    opts: &SolveOptions,
    policy: InheritPolicy,
    tail_allowed: bool,
    stats: &mut SolveStats,
    out: &mut Vec<Mask>,
    accept: &mut impl FnMut(Mask) -> bool,
    node_oracle: &mut impl FnMut(&[Option<bool>], Mask) -> NodeOracleDecision,
    stop: &mut bool,
    parent: Option<(&InheritedBases, u32, bool)>,
    mut defined: Vec<(u32, Mask, bool)>,
) {
    if *stop || out.len() >= opts.max_solutions {
        return;
    }
    // `bitop/v1`: the scan of the assignment (eight entries a word)
    bitop_tally::word_ops((assignment.len() as u64).div_ceil(8));
    // A fully assigned branch needs no further Macaulay matrix. Verify the
    // complete point directly against the untouched equations.
    if assignment.iter().all(Option::is_some) {
        let point = point_with_definitions(&assignment, &defined);
        if vanish_at(original, point) {
            out.push(point);
            if accept(point) {
                *stop = true;
            }
        }
        return;
    }
    if stats.reductions >= opts.node_budget {
        stats.exhausted = true;
        return;
    }

    // The node oracle decides from the assignment alone, so a child asks it
    // before paying for its bases: specialising the parent's reduced rows
    // is most of a node's work under the inherited engine, and a branch the
    // oracle refutes or closes never needs them.  The first pass of the
    // loop below then skips the call it has already made; nothing between
    // here and there changes the assignment or the definitions.
    let mut oracle_decided = false;
    if parent.is_some() && early_oracle_enabled() {
        bitop_tally::word_ops(defined.len() as u64);
        let defined_mask = defined
            .iter()
            .fold(0 as Mask, |mask, &(v, _, _)| mask | bit(v));
        match node_oracle(&assignment, defined_mask) {
            NodeOracleDecision::Continue => oracle_decided = true,
            NodeOracleDecision::Refute => {
                stats.geometric_refutations += 1;
                return;
            }
            NodeOracleDecision::Witness => {
                stats.geometric_witnesses += 1;
                *stop = true;
                return;
            }
        }
    }

    // Under the inherited engine the node's bases are its parent's,
    // specialised by the branch assignment; the root starts with none and
    // builds them at its first reduction.  A system that already contains
    // the constant `1` is refuted below without reducing, so nothing is
    // specialised for it either.
    let (mut bases, mut system) = match parent {
        Some((bases, var, value))
            if matches!(opts.engine, SolverEngine::InheritedF4 { .. })
                && !system.iter().any(is_constant_one) =>
        {
            bases.specialise_owned(var, value, system, policy)
        }
        _ => (InheritedBases::default(), std::rc::Rc::new(system)),
    };
    let inherit = matches!(opts.engine, SolverEngine::InheritedF4 { .. });
    let harvest_cfg = if inherit && policy.linear_elimination {
        linear_harvest()
    } else {
        None
    };
    let mut harvested: Vec<F2BoolPoly> = Vec::new();

    // Reduce, propagate, repeat until the algebra stops learning.
    loop {
        if std::mem::take(&mut oracle_decided) {
            // Already asked above, on this same assignment.
        } else {
            bitop_tally::word_ops(defined.len() as u64);
            let defined_mask = defined
                .iter()
                .fold(0 as Mask, |mask, &(v, _, _)| mask | bit(v));
            match node_oracle(&assignment, defined_mask) {
                NodeOracleDecision::Continue => {}
                NodeOracleDecision::Refute => {
                    stats.geometric_refutations += 1;
                    return;
                }
                NodeOracleDecision::Witness => {
                    stats.geometric_witnesses += 1;
                    *stop = true;
                    return;
                }
            }
        }
        // the zero and constant scans, and the linear-generator test
        // `eliminate_linear_generators` makes of every term
        charge_system_scans(&system, 2, u64::from(policy.linear_elimination));
        drop_zeros(&mut system);
        if system.iter().any(is_constant_one) {
            stats.infeasible_branches += 1;
            return;
        }
        if tail_allowed
            && parent.is_some()
            && opts.split_rule == SplitRule::LowestFree
            && matches!(
                opts.engine,
                SolverEngine::MatrixF4 { .. } | SolverEngine::MatrixF5 { .. }
            )
            && MATRIX_RUNTIME.with(|slot| {
                matches!(
                    slot.get(),
                    Some(MatrixRuntime::QuadraticTail | MatrixRuntime::AdaptiveQuadraticTail)
                )
            })
        {
            if let Some((variables, roots)) = quadratic_tail_roots(&system, &assignment) {
                stats.tail_enumerations += 1;
                stats.tail_assignments_tested += 1usize << variables.len();
                for root in roots {
                    let mut complete = assignment.clone();
                    for (position, &variable) in variables.iter().enumerate() {
                        complete[variable] = Some((root >> position) & 1 != 0);
                    }
                    let point = point_with_definitions(&complete, &defined);
                    if original.iter().all(|equation| equation.eval(point) == 0) {
                        out.push(point);
                        if accept(point) {
                            *stop = true;
                        }
                        if *stop || out.len() >= opts.max_solutions {
                            return;
                        }
                    }
                }
                return;
            }
        }
        if policy.linear_elimination {
            let mut word_ops = 0u64;
            let elimination = eliminate_linear_generators(&system, &mut word_ops);
            if word_ops > 0 {
                charge_word_ops(word_ops);
                f4_profile_add(|p| p.word_ops += word_ops);
            }
            match elimination {
                LinearElimination::Nothing => {}
                LinearElimination::Refuted => {
                    stats.infeasible_branches += 1;
                    return;
                }
                LinearElimination::Substituted {
                    system: rewritten,
                    forced,
                    defined: definitions,
                } => {
                    for (v, val) in forced {
                        match assignment[v as usize] {
                            Some(existing) if existing != val => {
                                stats.infeasible_branches += 1;
                                return;
                            }
                            Some(_) => {}
                            None => {
                                stats.propagations += 1;
                                assignment[v as usize] = Some(val);
                            }
                        }
                    }
                    for &(v, _, _) in &definitions {
                        // Recovered from its definition at a leaf; the
                        // placeholder keeps the splitter off it.
                        stats.eliminated += 1;
                        assignment[v as usize] = Some(false);
                    }
                    defined.extend(definitions);
                    // An affine substitution is not a layout step: the
                    // node's bases are rebuilt from the rewritten system.
                    system = std::rc::Rc::new(rewritten);
                    bases = InheritedBases::default();
                    if assignment.iter().all(Option::is_some) {
                        let point = point_with_definitions(&assignment, &defined);
                        if vanish_at(original, point) {
                            out.push(point);
                            if accept(point) {
                                *stop = true;
                            }
                        }
                        return;
                    }
                    continue;
                }
            }
        }
        note_node(&assignment);
        let reduced = if inherit {
            reduce_inherited(
                &system,
                canonical,
                n_vars,
                opts.engine,
                policy.support_local,
                &mut bases,
                stats,
                match harvest_cfg {
                    Some(h) => Some((h.max_vars, &mut harvested)),
                    None => None,
                },
            )
        } else {
            reduce_system(&system, n_vars, opts.engine, stats)
        };
        let reduced = match reduced {
            Some(r) => r,
            None => break, // no reduction available; split instead
        };
        // the constant and forced-variable scans of the reduced rows
        charge_system_scans(&reduced, 1, 1);
        if reduced.iter().any(is_constant_one) {
            stats.infeasible_branches += 1;
            return;
        }
        let forced: Vec<(u32, bool)> = reduced.iter().filter_map(forced_assignment).collect();
        if forced.is_empty() {
            if let Some(h) = harvest_cfg {
                if !harvested.is_empty()
                    && (!h.root_only || parent.is_none())
                    && assignment.iter().filter(|a| a.is_none()).count() as u32 >= h.min_free
                    && (linear_harvest_gate(original, h.gpv_below_milli)
                        || linear_harvest_size_gate(original, &bases, &h))
                {
                    // Hand the tail's multi-variable rows to the linear
                    // elimination at the top of the loop.
                    let rows = harvested.len() as u64;
                    LINEAR_HARVEST_COUNTS.with(|c| {
                        let (e, r) = c.get();
                        c.set((e + 1, r + rows));
                    });
                    std::rc::Rc::make_mut(&mut system).append(&mut harvested);
                    continue;
                }
            }
            break;
        }
        if inherit && gate_first() {
            // Assign first, in the same order and with the same checks;
            // then ask the gate, and specialise only if it continues.
            let mut fresh: Vec<(u32, bool)> = Vec::with_capacity(forced.len());
            for (v, val) in forced {
                match assignment[v as usize] {
                    Some(existing) if existing != val => {
                        stats.infeasible_branches += 1;
                        return;
                    }
                    Some(_) => {}
                    None => {
                        stats.propagations += 1;
                        assignment[v as usize] = Some(val);
                        fresh.push((v, val));
                    }
                }
            }
            if stats.reductions >= opts.node_budget {
                stats.exhausted = true;
                return;
            }
            bitop_tally::word_ops(defined.len() as u64);
            let defined_mask = defined
                .iter()
                .fold(0 as Mask, |mask, &(v, _, _)| mask | bit(v));
            match node_oracle(&assignment, defined_mask) {
                NodeOracleDecision::Continue => oracle_decided = true,
                NodeOracleDecision::Refute => {
                    GATE_FIRST_SKIPS.with(|c| {
                        let (n, s) = c.get();
                        c.set((n + 1, s + fresh.len() as u64));
                    });
                    stats.geometric_refutations += 1;
                    return;
                }
                NodeOracleDecision::Witness => {
                    stats.geometric_witnesses += 1;
                    *stop = true;
                    return;
                }
            }
            for (v, val) in fresh {
                let substituted: Vec<F2BoolPoly> = system
                    .iter()
                    .map(|p| substitute_in_solve(p, v, val, canonical))
                    .collect();
                (bases, system) = bases.specialise_owned(v, val, substituted, policy);
                drop_zeros(&mut system);
            }
            continue;
        }
        for (v, val) in forced {
            match assignment[v as usize] {
                Some(existing) if existing != val => {
                    stats.infeasible_branches += 1;
                    return;
                }
                Some(_) => {}
                None => {
                    stats.propagations += 1;
                    assignment[v as usize] = Some(val);
                    let substituted: Vec<F2BoolPoly> = system
                        .iter()
                        .map(|p| substitute_in_solve(p, v, val, canonical))
                        .collect();
                    if inherit {
                        (bases, system) = bases.specialise_owned(v, val, substituted, policy);
                    } else {
                        system = std::rc::Rc::new(substituted);
                    }
                    // Keep the solver's system aligned with the bases',
                    // which drop generators that vanish.
                    drop_zeros(&mut system);
                }
            }
        }
        if stats.reductions >= opts.node_budget {
            stats.exhausted = true;
            return;
        }
    }

    let split_rule = match opts.split_rule {
        SplitRule::ShrinkRoot(d) => {
            if SPLIT_DEPTH.with(|c| c.get()) < u32::from(d) {
                SplitRule::ShrinkMost
            } else {
                SplitRule::HighestFree
            }
        }
        rule => rule,
    };
    match choose_split(&system, &assignment, split_rule) {
        None => {
            let pt = point_with_definitions(&assignment, &defined);
            // Verify against the untouched system before accepting.
            if vanish_at(original, pt) {
                out.push(pt);
                if accept(pt) {
                    *stop = true;
                }
            }
        }
        Some(free) if PARALLEL_LEVELS.with(|c| c.get()) > 0 => {
            stats.splits += 1;
            solve_children_parallel(
                &system,
                canonical,
                original,
                &assignment,
                free,
                n_vars,
                opts,
                policy,
                tail_allowed,
                stats,
                out,
                accept,
                stop,
                &defined,
            );
        }
        Some(free) => {
            stats.splits += 1;
            bases.materialise_for_split();
            for value in [false, true] {
                bitop_tally::word_ops((assignment.len() as u64).div_ceil(8));
                let mut branch = assignment.clone();
                branch[free] = Some(value);
                let specialised: Vec<F2BoolPoly> = system
                    .iter()
                    .map(|p| substitute_in_solve(p, free as u32, value, canonical))
                    .collect();
                SPLIT_DEPTH.with(|c| c.set(c.get() + 1));
                solve_rec(
                    specialised,
                    canonical,
                    original,
                    branch,
                    n_vars,
                    opts,
                    policy,
                    tail_allowed,
                    stats,
                    out,
                    accept,
                    node_oracle,
                    stop,
                    Some((&bases, free as u32, value)),
                    defined.clone(),
                );
                SPLIT_DEPTH.with(|c| c.set(c.get() - 1));
                if *stop || out.len() >= opts.max_solutions {
                    return;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[allow(unused_imports)]
    use crate::cryptanalysis::pq_groebner_f2::{
        bit, low_bits, mask_from64, mask_low64, masks_low64, Mask, MASK_BITS,
    };

    #[test]
    fn matrix_runtime_direct_packing_matches_f4_and_f5_rows() {
        for n in 2..=7 {
            let equations: Vec<_> = (0..4)
                .map(|salt| {
                    F2BoolPoly::from_monos(
                        (0..1u64 << n)
                            .filter(|mask| {
                                mask.count_ones() <= 2 && (mask.wrapping_mul(13) + salt) % 5 < 2
                            })
                            .map(|mask| F2BoolMono::from_mask(mask_from64(mask)))
                            .collect(),
                        n,
                    )
                })
                .collect();
            for degree in 2..=4 {
                for criterion in [RowCriterion::None, RowCriterion::F5] {
                    let mask = occurring_vars(&equations);
                    let f5 = (criterion == RowCriterion::F5)
                        .then(|| F5Criterion::new(&equations, n, degree, mask));
                    let rows =
                        macaulay_rows_monos_with_mask(&equations, n, degree, mask, f5.as_ref())
                            .unwrap();
                    let columns = macaulay_columns(&rows).unwrap();
                    if columns.is_empty() {
                        continue;
                    }
                    let layout = F4ColumnLayout::new(columns.clone());
                    let want = pack_rows_flat_with_layout(&rows, &layout, false).unwrap();
                    let got = pack_polynomials_flat_direct(
                        &equations,
                        n,
                        degree,
                        mask,
                        &layout,
                        f5.as_ref(),
                    )
                    .unwrap();
                    assert_eq!(got.data, want.data);
                    assert_eq!((got.rows, got.words), (want.rows, want.words));
                    for index in [
                        F4ColumnIndex::Standard(
                            columns.iter().enumerate().map(|(i, &m)| (m, i)).collect(),
                        ),
                        F4ColumnIndex::Fast(F4FastColumnIndex::Hashed(
                            columns.iter().enumerate().map(|(i, &m)| (m, i)).collect(),
                        )),
                    ] {
                        let layout = F4ColumnLayout {
                            columns: columns.clone(),
                            index,
                        };
                        let got = pack_polynomials_flat_direct(
                            &equations,
                            n,
                            degree,
                            mask,
                            &layout,
                            f5.as_ref(),
                        )
                        .unwrap();
                        assert_eq!(got.data, want.data);
                        assert_eq!((got.rows, got.words), (want.rows, want.words));
                    }
                    let stale = F4ColumnLayout::new(columns[1..].to_vec());
                    assert!(pack_polynomials_flat_direct(
                        &equations,
                        n,
                        degree,
                        mask,
                        &stale,
                        f5.as_ref()
                    )
                    .is_none());
                }
            }
        }
    }

    #[test]
    fn matrix_runtime_small_systems_keep_cheap_degree_ladder() {
        for runtime in [
            MatrixRuntime::AdaptivePrepared,
            MatrixRuntime::AdaptiveQuadraticTail,
        ] {
            with_matrix_runtime(runtime, || {
                for engine in [
                    SolverEngine::MatrixF4 { max_degree: 3 },
                    SolverEngine::MatrixF5 { max_degree: 3 },
                ] {
                    for n in [8, 10, 12, 15] {
                        assert_eq!(engine.degree_ladder(2, n).unwrap(), 2..=3);
                    }
                    for n in [16, 22] {
                        assert_eq!(engine.degree_ladder(2, n).unwrap(), 3..=3);
                    }
                }
                assert_eq!(
                    SolverEngine::InheritedF4 { max_degree: 3 }
                        .degree_ladder(2, 12)
                        .unwrap(),
                    2..=3
                );
            });
        }
        // Previously recorded method identities retain their exact ladder.
        for runtime in [MatrixRuntime::Prepared, MatrixRuntime::QuadraticTail] {
            with_matrix_runtime(runtime, || {
                assert_eq!(
                    SolverEngine::MatrixF4 { max_degree: 3 }
                        .degree_ladder(2, 12)
                        .unwrap(),
                    3..=3
                );
                assert_eq!(
                    SolverEngine::MatrixF5 { max_degree: 3 }
                        .degree_ladder(2, 10)
                        .unwrap(),
                    3..=3
                );
            });
        }
    }

    #[test]
    fn matrix_runtime_direct_lookup_handles_high_variable_masks() {
        let high = bit(63);
        let equations = [F2BoolPoly::from_monos(
            vec![
                F2BoolMono::from_mask(high | 1),
                F2BoolMono::from_mask(high),
                F2BoolMono::from_mask(1),
            ],
            64,
        )];
        for criterion in [RowCriterion::None, RowCriterion::F5] {
            let f5 = (criterion == RowCriterion::F5)
                .then(|| F5Criterion::new(&equations, 64, 3, high | 1));
            let rows =
                macaulay_rows_monos_with_mask(&equations, 64, 3, high | 1, f5.as_ref()).unwrap();
            let columns = macaulay_columns(&rows).unwrap();
            let layout = F4ColumnLayout::new(columns);
            let want = pack_rows_flat_with_layout(&rows, &layout, false).unwrap();
            let got =
                pack_polynomials_flat_direct(&equations, 64, 3, high | 1, &layout, f5.as_ref())
                    .unwrap();
            assert_eq!(got.data, want.data);
            assert_eq!((got.rows, got.words), (want.rows, want.words));
        }
    }

    #[test]
    fn matrix_runtime_quadratic_tails_preserve_all_roots_and_caps() {
        for n in 2..=8 {
            let systems = [
                Vec::new(),
                vec![F2BoolPoly::from_monos(
                    vec![F2BoolMono::from_mask(3), F2BoolMono::from_mask(0)],
                    n,
                )],
                (0..n)
                    .map(|i| F2BoolPoly::from_monos(vec![F2BoolMono::from_mask(bit(i as u32))], n))
                    .collect(),
                (0..n)
                    .map(|i| {
                        F2BoolPoly::from_monos(
                            vec![
                                F2BoolMono::from_mask(bit(i as u32)),
                                F2BoolMono::from_mask(bit(((i + 1) % n) as u32)),
                            ],
                            n,
                        )
                    })
                    .collect(),
            ];
            for system in systems {
                let mut literal: Vec<Mask> = (0..1u64 << n)
                    .map(mask_from64)
                    .filter(|p| system.iter().all(|e| e.eval(*p) == 0))
                    .collect();
                literal.sort_unstable_by_key(|p| p.reverse_bits());
                for engine in [
                    SolverEngine::MatrixF4 { max_degree: 3 },
                    SolverEngine::MatrixF5 { max_degree: 3 },
                ] {
                    for cap in [1, 3, 1usize << n] {
                        let opts = SolveOptions {
                            engine,
                            max_solutions: cap,
                            node_budget: 100_000,
                            split_rule: SplitRule::LowestFree,
                        };
                        let (want, _) = with_matrix_runtime(MatrixRuntime::Baseline, || {
                            solve_boolean_system(&system, n, &opts)
                        });
                        for runtime in [
                            MatrixRuntime::QuadraticTail,
                            MatrixRuntime::AdaptiveQuadraticTail,
                        ] {
                            let (got, stats) = with_matrix_runtime(runtime, || {
                                solve_boolean_system(&system, n, &opts)
                            });
                            assert!(!stats.exhausted);
                            assert_eq!(got, want);
                            assert_eq!(got, literal.iter().take(cap).copied().collect::<Vec<_>>());
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn matrix_runtime_tail_fallbacks_budget_and_custom_oracle() {
        let cubic = F2BoolPoly::from_monos(vec![F2BoolMono::from_mask(7)], 4);
        assert!(quadratic_tail_roots(&[cubic], &[None; 4]).is_none());
        assert!(quadratic_tail_roots(&[], &[None; 17]).is_none());
        let opts = SolveOptions {
            engine: SolverEngine::MatrixF4 { max_degree: 2 },
            max_solutions: 4,
            node_budget: 0,
            split_rule: SplitRule::LowestFree,
        };
        let (roots, stats) = with_matrix_runtime(MatrixRuntime::QuadraticTail, || {
            solve_boolean_system(&[], 4, &opts)
        });
        assert!(roots.is_empty() && stats.exhausted);
        let opts = SolveOptions {
            node_budget: 1000,
            ..opts
        };
        let (_, stats) = with_matrix_runtime(MatrixRuntime::QuadraticTail, || {
            solve_boolean_system_with_node_oracle(
                &[],
                4,
                &opts,
                |_| false,
                |_, _| NodeOracleDecision::Continue,
            )
        });
        assert_eq!(stats.tail_enumerations, 0);
        assert!(!prepared_matrix_runtime());
        let _ = std::panic::catch_unwind(|| {
            with_matrix_runtime(MatrixRuntime::Prepared, || panic!("scope test"))
        });
        assert!(!prepared_matrix_runtime());
    }

    #[test]
    fn direct_fused_pack_matches_sorted_parity_and_exact_layout() {
        let n_vars = 4;
        let polys = [
            F2BoolPoly::from_monos(
                vec![
                    F2BoolMono::from_mask(0b0001),
                    F2BoolMono::from_mask(0b0011),
                    F2BoolMono::from_mask(0b0100),
                ],
                n_vars,
            ),
            F2BoolPoly::from_monos(
                vec![F2BoolMono::from_mask(0b0001), F2BoolMono::from_mask(0b0011)],
                n_vars,
            ),
        ];
        let mask = all_variable_mask(n_vars);
        let degree = 3;
        let rows = macaulay_rows_monos_with_mask(&polys, n_vars, degree, mask, None).unwrap();
        let columns = macaulay_columns(&rows).unwrap();
        let layout = F4ColumnLayout::new(columns.clone());
        let sorted = pack_polynomials_nested_fused::<false>(&polys, n_vars, degree, mask, &layout);
        let direct = pack_polynomials_nested_fused::<true>(&polys, n_vars, degree, mask, &layout);
        assert_eq!(direct, sorted);
        assert_eq!(direct.as_ref().unwrap().len(), rows.len());

        let missing = F4ColumnLayout::new(columns[1..].to_vec());
        assert!(
            pack_polynomials_nested_fused::<false>(&polys, n_vars, degree, mask, &missing)
                .is_none()
        );
        assert!(
            pack_polynomials_nested_fused::<true>(&polys, n_vars, degree, mask, &missing).is_none()
        );

        let mut extra_columns = columns;
        extra_columns.push(0b1111);
        let extra = F4ColumnLayout::new(extra_columns);
        assert!(
            pack_polynomials_nested_fused::<false>(&polys, n_vars, degree, mask, &extra).is_none()
        );
        assert!(
            pack_polynomials_nested_fused::<true>(&polys, n_vars, degree, mask, &extra).is_none()
        );
    }

    #[test]
    fn parity_rows_match_sorted_rows_and_tally() {
        // Cold Macaulay builds on the sort-free parity generator equal the
        // materialise-sort-hash builder: columns, rows, pruning, layout
        // misses and every `bitop/v1` charge (KIC_M4RI_OLD control).
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for case in 0..60u64 {
            let n_vars = [4usize, 6, 9, 12, 17, 32, 40][case as usize % 7];
            let degree = 2 + (case % 3) as u32;
            let polys: Vec<F2BoolPoly> = (0..2 + case as usize % 5)
                .map(|_| {
                    let terms = 1 + (next() % 9) as usize;
                    let monos = (0..terms)
                        .map(|_| {
                            let mut mask: Mask = 0;
                            for _ in 0..(next() % 3) {
                                mask |= (1 as Mask) << (next() % n_vars as u64);
                            }
                            F2BoolMono::from_mask(mask)
                        })
                        .collect();
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .collect();
            let full = all_variable_mask(n_vars);
            let mask = if case % 4 == 3 { full & !1 } else { full };
            for criterion in [RowCriterion::None, RowCriterion::F5] {
                for reuse in [false, true] {
                    let run = |on: bool| {
                        set_parity_rows_thread(Some(on));
                        f4_layout_stats_reset();
                        let before = bitop_tally::snapshot();
                        let nested = build_macaulay_with_multiplier_mask(
                            &polys, n_vars, degree, mask, reuse, criterion,
                        )
                        .map(|b| (b.columns, b.matrix, b.rows_pruned, b.criterion_word_ops));
                        // this thread's counts: the process-wide ones are
                        // shared with tests running in parallel
                        let stats = f4_layout_stats_thread();
                        f4_layout_stats_reset();
                        let flat = build_macaulay_flat_with_multiplier_mask(
                            &polys, n_vars, degree, mask, reuse, criterion,
                        )
                        .map(|b| (b.columns, b.matrix.data, b.matrix.rows, b.matrix.words));
                        let tally = bitop_tally::snapshot().since(before);
                        set_parity_rows_thread(None);
                        f4_layout_stats_reset();
                        (nested, stats, flat, tally.word_ops, tally.hash_probes)
                    };
                    // warm the per-thread multiplier-schedule cache, whose
                    // first fill is charged once per thread, not per build
                    run(false);
                    let old = run(false);
                    let new = run(true);
                    assert_eq!(old.0, new.0, "case {case} nested");
                    assert_eq!(old.1, new.1, "case {case} layout stats");
                    assert_eq!(old.2, new.2, "case {case} flat");
                    assert_eq!((old.3, old.4), (new.3, new.4), "case {case} tally");
                }
            }
        }
    }

    #[test]
    fn generic_cached_direct_pack_matches_sorted_and_repairs_stale_layout() {
        let n_vars = 4;
        let polys = [
            F2BoolPoly::from_monos(
                vec![
                    F2BoolMono::from_mask(0b0001),
                    F2BoolMono::from_mask(0b0011),
                    F2BoolMono::from_mask(0b0100),
                ],
                n_vars,
            ),
            F2BoolPoly::from_monos(
                vec![F2BoolMono::from_mask(0b0001), F2BoolMono::from_mask(0b0011)],
                n_vars,
            ),
        ];
        let mask = all_variable_mask(n_vars);
        let degree = 3;
        let key = (mask, degree, false);
        f4_layout_stats_reset();
        set_f4_direct_fused_pack(false);
        let cold = build_macaulay_with_multiplier_mask(
            &polys,
            n_vars,
            degree,
            mask,
            true,
            RowCriterion::None,
        )
        .unwrap();
        let sorted = build_macaulay_with_multiplier_mask(
            &polys,
            n_vars,
            degree,
            mask,
            true,
            RowCriterion::None,
        )
        .unwrap();
        set_f4_direct_fused_pack(true);
        let direct = build_macaulay_with_multiplier_mask(
            &polys,
            n_vars,
            degree,
            mask,
            true,
            RowCriterion::None,
        )
        .unwrap();
        assert_eq!(cold.columns, sorted.columns);
        assert_eq!(sorted.columns, direct.columns);
        assert_eq!(cold.matrix, sorted.matrix);
        assert_eq!(sorted.matrix, direct.matrix);
        assert_eq!(sorted.rows_pruned, direct.rows_pruned);
        assert_eq!(sorted.criterion_word_ops, direct.criterion_word_ops);

        let stale = std::rc::Rc::new(F4ColumnLayout::new(cold.columns[1..].to_vec()));
        F4_LAYOUTS.with(|layouts| {
            layouts.borrow_mut().insert(key, stale);
        });
        let repaired = build_macaulay_with_multiplier_mask(
            &polys,
            n_vars,
            degree,
            mask,
            true,
            RowCriterion::None,
        )
        .unwrap();
        assert_eq!(cold.columns, repaired.columns);
        assert_eq!(cold.matrix, repaired.matrix);
        set_f4_direct_fused_pack(false);
        f4_layout_stats_reset();
    }

    #[test]
    fn support_local_stream_matches_materialized_rows_and_cap() {
        let n_vars = 5;
        let polys = [
            F2BoolPoly::from_monos(
                vec![
                    F2BoolMono::from_mask(0b00001),
                    F2BoolMono::from_mask(0b00011),
                    F2BoolMono::from_mask(0b01000),
                ],
                n_vars,
            ),
            F2BoolPoly::from_monos(
                vec![
                    F2BoolMono::from_mask(0b00010),
                    F2BoolMono::from_mask(0b00110),
                    F2BoolMono::from_mask(0b10000),
                ],
                n_vars,
            ),
            F2BoolPoly::zero(n_vars),
            F2BoolPoly::from_monos(vec![F2BoolMono::from_mask(0b01111)], n_vars),
        ];
        let mask = all_variable_mask(n_vars);
        let degree = 3;
        let mut old_rows = Vec::new();
        for p in &polys {
            let support = p
                .terms
                .iter()
                .fold(0u64, |acc, term| acc | mask_low64(term.mask));
            old_rows.extend(
                macaulay_rows_monos_with_mask(
                    std::slice::from_ref(p),
                    n_vars,
                    degree,
                    mask & mask_from64(support),
                    None,
                )
                .unwrap(),
            );
        }
        let streamed = support_local_rows_stream(&polys, n_vars, degree, mask, old_rows.len());
        assert_eq!(streamed.unwrap(), old_rows);
        assert!(
            support_local_rows_stream(&polys, n_vars, degree, mask, old_rows.len() - 1).is_none()
        );

        set_f4_support_local_stream(false);
        let old = build_inherited_macaulay_support_local(&polys, n_vars, degree, mask, false);
        set_f4_support_local_stream(true);
        let new = build_inherited_macaulay_support_local(&polys, n_vars, degree, mask, false);
        assert_eq!(old, new);
        set_f4_support_local_stream(false);
    }

    #[test]
    fn support_local_bitmap_columns_match_exact_sorted_columns() {
        for n_vars in 0..=7 {
            for degree in 0..=4 {
                let mut rows: Vec<Vec<Mask>> = vec![Vec::new(), Vec::new(), Vec::new()];
                for mask in 0..((1 as Mask) << n_vars) {
                    if mask.count_ones() <= degree {
                        rows[(mask as usize) % 3].push(mask);
                    }
                }
                rows[0].push(0); // duplicate observation, same exact column set
                assert_eq!(
                    support_local_bitmap_columns(&rows, n_vars, degree).unwrap(),
                    macaulay_columns(&rows).unwrap()
                );
            }
        }
        assert!(support_local_bitmap_columns(&[vec![0]], 5, 5).is_none());

        let n_vars = 5;
        let polys = [
            F2BoolPoly::from_monos(
                vec![
                    F2BoolMono::from_mask(0b00001),
                    F2BoolMono::from_mask(0b00011),
                    F2BoolMono::from_mask(0b01000),
                ],
                n_vars,
            ),
            F2BoolPoly::from_monos(
                vec![
                    F2BoolMono::from_mask(0b00010),
                    F2BoolMono::from_mask(0b00110),
                    F2BoolMono::from_mask(0b10000),
                ],
                n_vars,
            ),
        ];
        let mask = all_variable_mask(n_vars);
        set_f4_support_local_stream(false);
        set_f4_support_local_bitmap_columns(false);
        let original = build_inherited_macaulay_support_local(&polys, n_vars, 3, mask, false);
        set_f4_support_local_bitmap_columns(true);
        let bitmap = build_inherited_macaulay_support_local(&polys, n_vars, 3, mask, false);
        assert_eq!(original, bitmap);
        set_f4_support_local_bitmap_columns(false);
    }

    #[test]
    fn support_local_timers_preserve_rows_and_count_delegation() {
        let n_vars = 4;
        let mask = all_variable_mask(n_vars);
        let polys = [
            F2BoolPoly::from_monos(
                vec![F2BoolMono::from_mask(0b0001), F2BoolMono::from_mask(0b0011)],
                n_vars,
            ),
            F2BoolPoly::from_monos(vec![F2BoolMono::from_mask(0b0100)], n_vars),
        ];
        set_f4_support_local_profile(false);
        let original = build_inherited_macaulay_support_local(&polys, n_vars, 3, mask, false);
        set_f4_support_local_profile(true);
        support_local_build_profile_reset();
        let other_polys = polys.clone();
        std::thread::spawn(move || {
            build_inherited_macaulay_support_local(&other_polys, n_vars, 3, mask, false)
        })
        .join()
        .unwrap();
        assert_eq!(support_local_build_profile().calls, 0);
        let profiled = build_inherited_macaulay_support_local(&polys, n_vars, 3, mask, false);
        assert_eq!(original, profiled);
        let p = support_local_build_profile();
        assert_eq!(p.calls, 1);
        assert_eq!(p.delegated, 0);
        assert_eq!(p.rows as usize, profiled.as_ref().unwrap().1.len());
        assert_eq!(p.columns as usize, profiled.as_ref().unwrap().0.len());

        support_local_build_profile_reset();
        let zero = [F2BoolPoly::zero(n_vars)];
        assert_eq!(
            build_inherited_macaulay_support_local(&zero, n_vars, 3, mask, false),
            Some((Vec::new(), Vec::new()))
        );
        let p = support_local_build_profile();
        assert_eq!((p.calls, p.delegated, p.rows, p.columns), (1, 0, 0, 0));

        support_local_build_profile_reset();
        let full = [F2BoolPoly::from_monos(
            vec![F2BoolMono::from_mask(0b0011), F2BoolMono::from_mask(0b1100)],
            n_vars,
        )];
        let _ = build_inherited_macaulay_support_local(&full, n_vars, 3, mask, false);
        let p = support_local_build_profile();
        assert_eq!((p.calls, p.delegated), (1, 1));
        set_f4_support_local_profile(false);
        support_local_build_profile_reset();
    }

    #[test]
    fn node_oracle_never_treats_affine_placeholders_as_fixed_bits() {
        let equations = vec![F2BoolPoly::from_monos(
            vec![F2BoolMono::var(0), F2BoolMono::var(1)],
            4,
        )];
        let opts = SolveOptions {
            engine: SolverEngine::InheritedF4 { max_degree: 3 },
            max_solutions: 1,
            node_budget: 128,
            split_rule: SplitRule::Auto,
        };
        let mut saw_placeholder = false;
        let (_, stats) = solve_boolean_system_with_node_oracle(
            &equations,
            4,
            &opts,
            |_| false,
            |assignment, defined_mask| {
                saw_placeholder |= defined_mask != 0
                    && (0..4).any(|v| defined_mask & (1 << v) != 0 && assignment[v].is_some());
                NodeOracleDecision::Continue
            },
        );
        assert!(stats.eliminated > 0 && saw_placeholder);
    }
    use crate::binary_ecc::BinaryCurve;
    use crate::cryptanalysis::binary_semaev::binary_semaev_s3;
    use crate::cryptanalysis::koblitz_index_calculus::{find_irreducible, KoblitzCurve};

    #[test]
    fn macaulay_products_preserve_boolean_cancellation_and_row_order() {
        let n_vars = 5;
        let degree = 4;
        let mask = all_variable_mask(n_vars);
        let polys = [
            F2BoolPoly::zero(n_vars),
            F2BoolPoly::one(n_vars),
            F2BoolPoly::from_monos(
                [0, 1, 2, 3, 4, 5, 7, 16]
                    .into_iter()
                    .map(F2BoolMono::from_mask)
                    .collect(),
                n_vars,
            ),
        ];
        let mut expected = Vec::new();
        for p in &polys {
            let pdeg = p.terms.iter().map(|t| t.degree()).max().unwrap_or(0);
            for multiplier in monomials_up_to_mask(mask, degree - pdeg) {
                let product = p.mul_mono(F2BoolMono::from_mask(multiplier));
                if !product.is_zero() {
                    let mut row: Vec<Mask> = product.terms.iter().map(|t| t.mask).collect();
                    row.sort_unstable();
                    expected.push(row);
                }
            }
        }
        assert_eq!(
            macaulay_rows_monos_with_mask(&polys, n_vars, degree, mask, None).unwrap(),
            expected
        );
    }

    #[test]
    fn macaulay_columns_deduplicate_high_bit_support_in_monomial_order() {
        let a: Mask = 1 << 61;
        let b: Mask = 1 << 63;
        let rows = vec![vec![b, a | b, 0], vec![a, b, a | b], vec![b, 0]];
        assert_eq!(macaulay_columns(&rows), Some(vec![a | b, a, b, 0]));
        assert_eq!(macaulay_columns(&[vec![b, b, 0]]), Some(vec![b, 0]));
        assert_eq!(macaulay_columns(&[]), Some(Vec::new()));
    }

    #[test]
    fn packed_rows_match_column_positions_for_dense_sparse_and_parallel_inputs() {
        // Reconstruct each bit from its column position, without lookup tables.
        let reference = |rows: &[Vec<Mask>], columns: &[Mask]| -> Vec<Vec<u64>> {
            rows.iter()
                .map(|row| {
                    let mut packed = vec![0; columns.len().div_ceil(64).max(1)];
                    for (column, mask) in columns.iter().enumerate() {
                        if row.contains(mask) {
                            packed[column / 64] |= 1 << (column % 64);
                        }
                    }
                    packed
                })
                .collect()
        };
        for columns in [
            Vec::new(),
            vec![0],
            (0..137).map(|i| (i * 13) % 256).collect(),
            vec![1 << 63, 0, 1 << 52, (1 << 63) | (1 << 52)],
            vec![0, 1 << 20],
            (0..u16::MAX as Mask).collect(),
            (0..=u16::MAX as Mask).collect(),
        ] {
            let rows = vec![
                Vec::new(),
                columns.iter().copied().step_by(31).collect(),
                columns
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| matches!(i % 128, 0 | 63 | 64 | 127))
                    .flat_map(|(_, &mask)| [mask, mask])
                    .collect(),
                columns.iter().copied().rev().take(3).collect(),
            ];
            assert_eq!(pack_rows(&rows, &columns), reference(&rows, &columns));
        }

        // Wide rows cross the Rayon threshold without hundreds of thousands
        // of small row allocations in this correctness test.
        let columns: Vec<Mask> = (0..u16::MAX as Mask).collect();
        let template = vec![columns[0], columns[63], columns[64], columns[65534]];
        let words = columns.len().div_ceil(64);
        let rows = vec![template.clone(); M4RI_PARALLEL_WORDS / words + 1];
        let expected = reference(&[template], &columns).pop().unwrap();
        assert!(pack_rows(&rows, &columns)
            .iter()
            .all(|row| *row == expected));
        let index: crate::cryptanalysis::fx_hash::MaskMap<usize> = columns
            .iter()
            .enumerate()
            .map(|(column, &mask)| (mask, column))
            .collect();
        assert!(pack_rows_with_lookup(&rows, words, |mask| index[mask])
            .iter()
            .all(|row| *row == expected));
    }

    #[test]
    fn dense_column_lookup_matches_a_map_and_preserves_missing_masks() {
        #[allow(dead_code)]
        enum OriginalHashIndex {
            Standard(std::collections::HashMap<Mask, usize>),
            Fast(FastColumnMap),
        }
        assert!(
            std::mem::size_of::<F4ColumnIndex>() <= std::mem::size_of::<OriginalHashIndex>(),
            "index metadata must not enlarge heap-resident fallback layouts"
        );
        let columns = [9, 0, 1, 7, 3, 5, 8];
        let reference: std::collections::HashMap<_, _> = columns
            .iter()
            .enumerate()
            .map(|(column, &mask)| (mask, column))
            .collect();
        let dense = F4ColumnIndex::dense(&columns).unwrap();
        for mask in (0..32).chain([1 << 63, u64::MAX as Mask]) {
            assert_eq!(dense.get(&mask), reference.get(&mask).copied());
        }
        assert!(F4ColumnIndex::dense(&[]).is_none());
        assert!(F4ColumnIndex::dense(&[0, 1 << 20]).is_none());
        assert!(F4ColumnIndex::dense(&[0, 1 << 63]).is_none());
        assert!(F4ColumnIndex::dense(&[u64::MAX as Mask]).is_none());

        // The largest encodable index is one below the missing sentinel.
        let columns: Vec<Mask> = (0..u16::MAX as Mask).collect();
        let dense = F4ColumnIndex::dense(&columns).unwrap();
        assert_eq!(dense.get(&(u16::MAX as Mask - 1)), Some(65534));
        assert_eq!(dense.get(&(u16::MAX as Mask)), None);
        let too_many: Vec<Mask> = (0..=u16::MAX as Mask).collect();
        assert!(F4ColumnIndex::dense(&too_many).is_none());
    }

    #[test]
    fn packed_readback_preserves_canonical_order_across_words_and_padding() {
        let support = [0, 2, 7, 18, 52, 60, 63];
        let mut cols: Vec<Mask> = (0..128u64)
            .map(|subset| {
                support.iter().enumerate().fold(0, |mask, (i, bit)| {
                    mask | if subset & (1 << i) != 0 { 1 << bit } else { 0 }
                })
            })
            .collect();
        cols.sort_unstable_by(|&a, &b| {
            cmp_mono(F2BoolMono::from_mask(b), F2BoolMono::from_mask(a))
        });
        cols.truncate(117);
        // Include boundary columns 63/64/116, padding from column 117,
        // an extra padding word, empty rows and every valid column.
        for row in [
            [0, 0, 0],
            [0, 0, u64::MAX],
            [1 << 63, (1 << 52) | (1 << 53) | 1, u64::MAX],
            [u64::MAX, u64::MAX, u64::MAX],
            [0xaaaa_5555_aaaa_5555, 0x5555_aaaa_5555_aaaa, 0],
        ] {
            let expected = F2BoolPoly::from_monos(
                cols.iter()
                    .enumerate()
                    .filter(|(i, _)| row[i / 64] & (1 << (i % 64)) != 0)
                    .map(|(_, &mask)| F2BoolMono::from_mask(mask))
                    .collect(),
                64,
            );
            let actual = poly_from_column_order(row_monos(&row, &cols), 64);
            assert_eq!(actual, expected);
            assert!(actual
                .terms
                .windows(2)
                .all(|pair| cmp_mono(pair[0], pair[1]).is_gt()));
        }
    }

    #[test]
    fn fused_f5_count_matches_polynomial_products_at_every_cap_boundary() {
        let n_vars = 6;
        let mask = all_variable_mask(n_vars);
        let from_masks = |masks: &[Mask]| {
            F2BoolPoly::from_monos(
                masks.iter().copied().map(F2BoolMono::from_mask).collect(),
                64,
            )
        };
        let polys = [
            F2BoolPoly::zero(64),
            from_masks(&[1, 3]), // Multiplication by x_1 cancels this row.
            from_masks(&[3, 4, 0]),
            from_masks(&[(1 << 63) | 4, 1 << 52, 0]),
            F2BoolPoly::one(64),
        ];
        for degree in 0..=4 {
            let criterion = F5Criterion::new(&polys, n_vars, degree, mask);
            let mut full = 0;
            let mut expected = Vec::new();
            for (i, polynomial) in polys.iter().enumerate() {
                let polynomial_degree = polynomial
                    .terms
                    .iter()
                    .map(|term| term.degree())
                    .max()
                    .unwrap_or(0);
                // Enumerate the whole small Boolean multiplier universe
                // independently of the builder's cached row schedules.
                for multiplier in 0..=mask {
                    if polynomial_degree + multiplier.count_ones() > degree {
                        continue;
                    }
                    let product = polynomial.mul_mono(F2BoolMono::from_mask(multiplier));
                    if product.is_zero() {
                        continue;
                    }
                    full += 1;
                    if !criterion.prunes(i, multiplier) {
                        let mut row: Vec<_> = product.terms.iter().map(|term| term.mask).collect();
                        row.sort_unstable();
                        expected.push(row);
                    }
                }
            }
            expected.sort_unstable();
            for cap in 0..=full + 1 {
                let mut rows = Vec::new();
                let result = visit_macaulay_rows_counted::<true>(
                    &polys,
                    n_vars,
                    degree,
                    mask,
                    Some(&criterion),
                    cap,
                    |row| rows.push(row.to_vec()),
                );
                if cap < full {
                    assert!(result.is_none(), "degree {degree}, cap {cap}, full {full}");
                } else {
                    assert_eq!(result, Some((expected.len(), full)));
                    rows.sort_unstable();
                    assert_eq!(rows, expected, "degree {degree}, cap {cap}");
                }
            }
        }
    }

    #[test]
    fn fused_f5_count_applies_the_full_f4_row_cap() {
        let n_vars = 4;
        let f = F2BoolPoly::from_monos(
            vec![
                F2BoolMono::from_mask(0b0011),
                F2BoolMono::from_mask(0b0100),
                F2BoolMono::from_mask(0),
            ],
            n_vars,
        );
        let polys = [f];
        let mask = all_variable_mask(n_vars);
        let criterion = F5Criterion::new(&polys, n_vars, 4, mask);
        let (selected, full) = visit_macaulay_rows_counted::<true>(
            &polys,
            n_vars,
            4,
            mask,
            Some(&criterion),
            usize::MAX,
            |_| {},
        )
        .unwrap();
        assert!(full > selected);
        let cap = full - 1;
        assert!(visit_macaulay_rows_counted::<true>(
            &polys,
            n_vars,
            4,
            mask,
            Some(&criterion),
            cap,
            |_| {},
        )
        .is_none());
        assert_eq!(
            visit_macaulay_rows_counted::<false>(
                &polys,
                n_vars,
                4,
                mask,
                Some(&criterion),
                cap,
                |_| {},
            )
            .unwrap()
            .0,
            selected
        );
    }

    fn fe(v: u64, n: u32) -> F2mElement {
        F2mElement::from_biguint(&num_bigint::BigUint::from(v), n)
    }

    /// The policies under which the inherited engine must walk the
    /// from-scratch engine's tree: linear elimination off (it changes the
    /// tree by design), either degree-drop rule.
    fn specialisation_policies() -> [InheritPolicy; 2] {
        [false, true].map(|rebuild_on_drop| InheritPolicy {
            rebuild_on_drop,
            linear_elimination: false,
            support_local: false,
        })
    }

    /// Solve under an explicit policy, whatever the environment says.
    fn solve_pinned(
        system: &[F2BoolPoly],
        n_vars: usize,
        opts: &SolveOptions,
        policy: InheritPolicy,
    ) -> (Vec<Mask>, SolveStats) {
        solve_with_policy(system, n_vars, &opts.resolve(), policy, |_| false)
    }

    /// Symbolic multiplication must agree with the field's own.
    #[test]
    fn symbolic_mul_matches_field_mul() {
        let n = 9;
        let irr = find_irreducible(n).unwrap();
        let st = FieldStructure::new(n, &irr);
        for (u, v) in [(1u64, 1u64), (5, 7), (300, 47), (511, 256), (0, 123)] {
            let a = fe(u, n);
            let b = fe(v, n);
            let sym = SymElement::constant(&a, n, 4).mul(&SymElement::constant(&b, n, 4), &st);
            assert_eq!(sym.eval(0, n), a.mul(&b, &irr), "{u} · {v}");
        }
    }

    /// Products by field coefficients against the pairwise sums they
    /// replace, on random operands: canonical ones (sparse and dense
    /// coordinates, zero coordinates, shared variables), where they must
    /// agree term for term under the field's table and under any other,
    /// and raw lists, which `mul` hands to the pairwise sums.
    #[test]
    fn field_coefficient_products_match_pairwise_sums() {
        let mut x = 0x6d75_6c5f_6465_6e73u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for trial in 0..300u64 {
            // two trials fill a whole word of coordinates
            let (n, irr) = if trial % 150 == 149 {
                let irr = IrreduciblePoly {
                    degree: 64,
                    low_terms: vec![0, 1, 3, 4],
                };
                (64, irr)
            } else {
                let n = [3u32, 5, 7, 9, 13][(trial % 5) as usize];
                (n, find_irreducible(n).unwrap())
            };
            let mut st = FieldStructure::new(n, &irr);
            let n_vars = 1 + (next() % 24) as usize;
            let span = (1u64 << n_vars) - 1;
            let mut element = |raw: bool| -> SymElement {
                let density = next() % 4;
                let coords = (0..n)
                    .map(|_| {
                        let terms: Vec<F2BoolMono> = (0..next() % (1 + 6 * density))
                            .map(|_| F2BoolMono::from_mask(mask_from64(next() & next() & span)))
                            .collect();
                        if raw {
                            F2BoolPoly { terms, n_vars }
                        } else {
                            F2BoolPoly::from_monos(terms, n_vars)
                        }
                    })
                    .collect();
                SymElement { coords }
            };
            let (a, b) = (element(false), element(false));
            let dense = a
                .mul_dense(&b, &st, usize::MAX)
                .expect("canonical operands");
            assert_eq!(
                dense.coords,
                a.mul_pairwise(&b, &st).coords,
                "trial {trial}"
            );
            assert_eq!(a.mul(&b, &st).coords, dense.coords);
            // past the pair bound, any product with terms defers
            let has_terms = |e: &SymElement| e.coords.iter().any(|p| !p.is_zero());
            if has_terms(&a) && has_terms(&b) {
                assert!(a.mul_dense(&b, &st, 0).is_none());
            }
            let raw = element(true);
            if !raw.coords.iter().all(F2BoolPoly::is_canonical) {
                assert!(raw.mul_dense(&b, &st, usize::MAX).is_none());
                assert_eq!(raw.mul(&b, &st).coords, raw.mul_pairwise(&b, &st).coords);
            }
            // `M` is bilinear for any table (the field is public), not
            // only for `z^{i+j} mod f`; one short of `n × n` defers
            let reach = if n == 64 { u64::MAX } else { (1u64 << n) - 1 };
            for _ in 0..4 {
                let (i, j) = (next() % u64::from(n), next() % u64::from(n));
                st.reduced[i as usize][j as usize] = next() & reach;
            }
            assert_eq!(
                a.mul_dense(&b, &st, usize::MAX).expect("canonical").coords,
                a.mul_pairwise(&b, &st).coords,
                "trial {trial}, scrambled table"
            );
            st.reduced[next() as usize % n as usize].pop();
            assert!(a.mul_dense(&b, &st, usize::MAX).is_none());
        }
    }

    /// `S₃` over the supports against the coordinate operations, on
    /// random operands (linear and nonlinear coordinates, constants,
    /// shared variables) and on the systems' own shapes; raw lists,
    /// operands of the wrong length and short tables defer.
    #[test]
    fn s3_over_supports_matches_coordinate_operations() {
        let mut x = 0x5333_6669_656c_6473u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut over_supports = 0;
        for trial in 0..300u64 {
            // two trials fill a whole word of coordinates, sparsely and
            // with a constant `x₃`, so that the coordinate operations
            // they are checked against stay quick
            let (n, irr) = if trial % 150 == 149 {
                let irr = IrreduciblePoly {
                    degree: 64,
                    low_terms: vec![0, 1, 3, 4],
                };
                (64, irr)
            } else {
                let n = [3u32, 5, 7, 9, 13][(trial % 5) as usize];
                (n, find_irreducible(n).unwrap())
            };
            let mut st = FieldStructure::new(n, &irr);
            let n_vars = 1 + (next() % 24) as usize;
            let span = (1u64 << n_vars) - 1;
            let mut element = |raw: bool| -> SymElement {
                let density = next() % if n == 64 { 2 } else { 4 };
                let coords = (0..n)
                    .map(|_| {
                        let terms: Vec<F2BoolMono> = (0..next() % (1 + 4 * density))
                            .map(|_| F2BoolMono::from_mask(mask_from64(next() & next() & span)))
                            .collect();
                        if raw {
                            F2BoolPoly { terms, n_vars }
                        } else {
                            F2BoolPoly::from_monos(terms, n_vars)
                        }
                    })
                    .collect();
                SymElement { coords }
            };
            let (x1, x2, x3, raw) = (
                element(false),
                element(false),
                element(false),
                element(true),
            );
            let low = (1u64 << n.min(63)) - 1;
            let b = fe(next() & low, n);
            let x3 = if trial % 3 == 0 || n == 64 {
                SymElement::constant(&fe(next() & low, n), n, n_vars)
            } else {
                x3
            };
            let coordinatewise = sym_semaev_s3_by_coordinates(&x1, &x2, &x3, &b, &st);
            assert_eq!(sym_semaev_s3(&x1, &x2, &x3, &b, &st), coordinatewise);
            // dense operands can pass the pair bound and defer; the rest
            // are computed over the supports
            if let Some(equations) =
                sym_semaev_s3_by_field_sums(&x1, &x2, &x3, &b, &st, DENSE_MUL_PAIRS)
            {
                assert_eq!(equations, coordinatewise, "trial {trial}");
                over_supports += 1;
            }
            if [&x1, &x2]
                .iter()
                .all(|x| x.coords.iter().any(|p| !p.is_zero()))
            {
                assert!(sym_semaev_s3_by_field_sums(&x1, &x2, &x3, &b, &st, 0).is_none());
            }
            if !raw.coords.iter().all(F2BoolPoly::is_canonical) {
                assert!(sym_semaev_s3_by_field_sums(&x1, &raw, &x3, &b, &st, usize::MAX).is_none());
                assert_eq!(
                    sym_semaev_s3(&x1, &raw, &x3, &b, &st),
                    sym_semaev_s3_by_coordinates(&x1, &raw, &x3, &b, &st)
                );
            }
            let mut long = x3.clone();
            long.coords.push(F2BoolPoly::zero(n_vars));
            assert!(sym_semaev_s3_by_field_sums(&x1, &x2, &long, &b, &st, usize::MAX).is_none());
            st.squares.pop();
            assert!(sym_semaev_s3_by_field_sums(&x1, &x2, &x3, &b, &st, usize::MAX).is_none());
        }
        assert!(
            over_supports >= 200,
            "{over_supports} of 300 over the supports"
        );
        // the chained systems' own links, where the operands share variables
        for (a, n, m) in [(0u8, 9u32, 3usize), (1, 11, 3), (0, 13, 4)] {
            let kc = KoblitzCurve::new(a, n).unwrap();
            let st = FieldStructure::new(n, &kc.curve.irreducible);
            let basis: Vec<F2mElement> = (0..3).map(|k| fe(1 << (2 * k) | 1, n)).collect();
            let ell = basis.len();
            let n_vars = m * ell + (m - 2) * n as usize;
            let x1 = SymElement::from_subspace_vars(&basis, 0, n, n_vars);
            let x2 = SymElement::from_subspace_vars(&basis, ell, n, n_vars);
            let e1 = SymElement::from_free_vars(m * ell, n, n_vars);
            let e2 = SymElement::from_free_vars(m * ell + n as usize, n, n_vars);
            for (u, v, w) in [(&x1, &x2, &e1), (&e1, &x2, &e2), (&e1, &e1, &x1)] {
                assert_eq!(
                    sym_semaev_s3_by_field_sums(u, v, w, &kc.curve.b, &st, DENSE_MUL_PAIRS)
                        .expect("canonical"),
                    sym_semaev_s3_by_coordinates(u, v, w, &kc.curve.b, &st)
                );
            }
        }
    }

    /// Symbolic squaring is the linear shortcut, and equals `x · x`.
    #[test]
    fn symbolic_square_matches_mul_by_self() {
        let n = 9;
        let irr = find_irreducible(n).unwrap();
        let st = FieldStructure::new(n, &irr);
        let basis: Vec<F2mElement> = (0..n)
            .map(|k| F2mElement::from_bit_positions(&[k], n))
            .collect();
        let x = SymElement::from_subspace_vars(&basis, 0, n, n as usize);
        let sq = x.square(&st);
        let by_mul = x.mul(&x, &st);
        for point in [0u64, 1, 2, 5, 170, 341, 511] {
            assert_eq!(
                sq.eval(mask_from64(point), n),
                by_mul.eval(mask_from64(point), n),
                "point {point}"
            );
            // …and against the field's squaring of the same value.
            assert_eq!(
                sq.eval(mask_from64(point), n),
                x.eval(mask_from64(point), n).square(&irr)
            );
        }
    }

    /// The symbolic S₃ coordinates evaluate to the scalar S₃.
    #[test]
    fn symbolic_s3_matches_scalar_s3() {
        let n = 9;
        let irr = find_irreducible(n).unwrap();
        let st = FieldStructure::new(n, &irr);
        let b = F2mElement::one(n);
        let basis: Vec<F2mElement> = (0..n)
            .map(|k| F2mElement::from_bit_positions(&[k], n))
            .collect();

        let x1 = SymElement::from_subspace_vars(&basis, 0, n, 2 * n as usize);
        let x2 = SymElement::from_subspace_vars(&basis, n as usize, n, 2 * n as usize);
        let x3 = SymElement::constant(&fe(37, n), n, 2 * n as usize);
        let eqs = sym_semaev_s3(&x1, &x2, &x3, &b, &st);

        for point in [0u64, 1, 0b101, 0b1010_1010_1, 12345, 0o777] {
            let v1 = x1.eval(mask_from64(point), n);
            let v2 = x2.eval(mask_from64(point), n);
            let scalar = binary_semaev_s3(&v1, &v2, &fe(37, n), &b, &irr);
            let mut got = Vec::new();
            for (k, e) in eqs.iter().enumerate() {
                if e.eval(mask_from64(point)) == 1 {
                    got.push(k as u32);
                }
            }
            assert_eq!(F2mElement::from_bit_positions(&got, n), scalar);
        }
    }

    /// The symbolic `S₄` must agree with the scalar symmetrised `S₄`
    /// that `semaev_decomp` evaluates, on every point of the subspace.
    ///
    /// This is the gate on the twelve folded constants: they are
    /// transcribed here from the same derivation `binary_semaev_s4`
    /// uses, and a transcription error would produce a system that is
    /// wrong in a way no downstream test would catch — the roots would
    /// simply be different, and every one of them would fail the group
    /// re-check and silently cost relations.
    #[test]
    fn symbolic_s4_matches_the_scalar_symmetrised_s4() {
        use crate::cryptanalysis::semaev_decomp::{eval_f3, Gf2};

        let mut compared = 0u64;
        for (n, l) in [(6u32, 2u32), (9, 3), (12, 4)] {
            let irr = find_irreducible(n).unwrap();
            let st = FieldStructure::new(n, &irr);
            let gf = Gf2::new(&irr);
            let basis: Vec<F2mElement> = (0..l)
                .map(|k| F2mElement::from_bit_positions(&[k], n))
                .collect();
            let n_vars = 3 * l as usize;
            let x1 = SymElement::from_subspace_vars(&basis, 0, n, n_vars);
            let x2 = SymElement::from_subspace_vars(&basis, l as usize, n, n_vars);
            let x3 = SymElement::from_subspace_vars(&basis, 2 * l as usize, n, n_vars);

            for xr_raw in [1u64, 5, 37, 100] {
                let x_r = fe(xr_raw % (1 << n), n);
                let eqs = sym_semaev_s4(&x1, &x2, &x3, &x_r, &st);
                assert_eq!(eqs.len(), n as usize);
                for point in 0..(1u64 << n_vars) {
                    let v1 = gf.from_element(&x1.eval(mask_from64(point), n));
                    let v2 = gf.from_element(&x2.eval(mask_from64(point), n));
                    let v3 = gf.from_element(&x3.eval(mask_from64(point), n));
                    let scalar = eval_f3(v1, v2, v3, gf.from_element(&x_r), &gf);
                    let mut got = Vec::new();
                    for (k, e) in eqs.iter().enumerate() {
                        if e.eval(mask_from64(point)) == 1 {
                            got.push(k as u32);
                        }
                    }
                    assert_eq!(
                        F2mElement::from_bit_positions(&got, n),
                        gf.to_element(scalar),
                        "n={n} l={l} x_r={xr_raw} point={point}"
                    );
                    compared += 1;
                }
            }
        }
        assert!(compared > 10_000, "only {compared} points compared");
    }

    /// Fixing `x₁` really does leave a system in `2ℓ` unknowns, and it
    /// really is lower degree than the three-unknown one — that is the
    /// premise of the fixed-`x₁` route.
    #[test]
    fn fixing_x1_leaves_a_system_in_two_summands() {
        let (n, l) = (12u32, 4u32);
        let irr = find_irreducible(n).unwrap();
        let st = FieldStructure::new(n, &irr);
        let basis: Vec<F2mElement> = (0..l)
            .map(|k| F2mElement::from_bit_positions(&[k], n))
            .collect();
        let x_r = fe(37, n);

        let deg = |eqs: &[F2BoolPoly]| -> u32 {
            eqs.iter()
                .flat_map(|e| e.terms.iter())
                .map(|t| t.mask.count_ones())
                .max()
                .unwrap_or(0)
        };

        // All three unknown: 3ℓ variables.
        let free = 3 * l as usize;
        let full = sym_semaev_s4(
            &SymElement::from_subspace_vars(&basis, 0, n, free),
            &SymElement::from_subspace_vars(&basis, l as usize, n, free),
            &SymElement::from_subspace_vars(&basis, 2 * l as usize, n, free),
            &x_r,
            &st,
        );

        // `x₁` fixed: 2ℓ variables, and a lower-degree system.
        let two = 2 * l as usize;
        let fixed = sym_semaev_s4(
            &SymElement::constant(&basis[0], n, two),
            &SymElement::from_subspace_vars(&basis, 0, n, two),
            &SymElement::from_subspace_vars(&basis, l as usize, n, two),
            &x_r,
            &st,
        );

        assert!(
            deg(&fixed) < deg(&full),
            "fixing x1 should drop the degree: {} vs {}",
            deg(&fixed),
            deg(&full)
        );
        // Nothing in the fixed system may touch a variable above 2ℓ.
        let top: u64 = fixed
            .iter()
            .flat_map(|e| e.terms.iter())
            .map(|t| t.mask)
            .fold(0, |a, b| a | mask_low64(b));
        assert_eq!(top >> two, 0, "fixed system used a variable beyond 2ℓ");
    }

    #[test]
    fn fixed_x1_specialisation_matches_the_generic_s4_system() {
        for (n, l) in [(6u32, 2u32), (9, 3), (12, 4)] {
            let irr = find_irreducible(n).unwrap();
            let st = FieldStructure::new(n, &irr);
            let basis: Vec<F2mElement> = (0..l)
                .map(|k| F2mElement::from_bit_positions(&[k], n))
                .collect();
            let n_vars = 2 * l as usize;
            let x2 = SymElement::from_subspace_vars(&basis, 0, n, n_vars);
            let x3 = SymElement::from_subspace_vars(&basis, l as usize, n, n_vars);

            for x1_raw in [0u64, 1, 3, 13, 37] {
                let x1 = fe(x1_raw % (1 << n), n);
                for xr_raw in [1u64, 5, 19, 41] {
                    let x_r = fe(xr_raw % (1 << n), n);
                    let generic =
                        sym_semaev_s4(&SymElement::constant(&x1, n, n_vars), &x2, &x3, &x_r, &st);
                    let specialised = sym_semaev_s4_fixed_x1(&x1, &x2, &x3, &x_r, &st);
                    assert_eq!(specialised, generic, "n={n} l={l} x1={x1_raw} x_r={xr_raw}");
                }
            }
        }
    }

    /// The decomposition systems really are multilinear with respect to
    /// the block partition — degree at most one per block — at every
    /// `m`.  That is the premise of [`matrix_f4_f2_blocked`], and it is
    /// a stronger statement than the total degree, which is 2 for
    /// `m = 2` and 3 once the chain appears.
    #[test]
    fn the_decomposition_systems_are_multilinear_in_their_blocks() {
        use crate::cryptanalysis::koblitz_index_calculus::build_frobenius_factor_base;
        let kc = KoblitzCurve::new(0, 9).unwrap();
        let fb = build_frobenius_factor_base(&kc, 0).unwrap();
        let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
        let x_r = match kc.add(&fb.points[0], &fb.points[3]) {
            crate::binary_ecc::BinaryPoint::Affine { x, .. } => x,
            _ => panic!("P1 + P2 = O"),
        };

        for m in [2usize, 3] {
            let Some(sys) =
                build_decomposition_system(&fb.subspace_basis, &x_r, &kc.curve.b, m, &st)
            else {
                continue;
            };
            let blocks = sys.blocks(kc.n);
            assert_eq!(blocks.iter().sum::<usize>(), sys.n_vars, "m={m}");

            let total = sys
                .equations
                .iter()
                .flat_map(|e| e.terms.iter())
                .map(|t| t.mask.count_ones())
                .max()
                .unwrap_or(0);
            assert_eq!(total, if m == 2 { 2 } else { 3 }, "m={m} total degree");

            for (k, e) in sys.equations.iter().enumerate() {
                let d = poly_block_degrees(e, &blocks);
                assert!(
                    d.iter().all(|&x| x <= 1),
                    "m={m} equation {k} has block degrees {d:?}, not multilinear"
                );
            }
        }
    }

    /// The blocked Macaulay matrix must produce only genuine ideal
    /// members: whatever it returns has to vanish on every root of the
    /// original system.  It is allowed to be weaker than the
    /// total-degree matrix — its row space is a subspace — but never
    /// wrong.
    #[test]
    fn the_blocked_macaulay_returns_only_ideal_members() {
        use crate::cryptanalysis::koblitz_index_calculus::build_frobenius_factor_base;
        let kc = KoblitzCurve::new(0, 9).unwrap();
        let fb = build_frobenius_factor_base(&kc, 0).unwrap();
        let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
        let x_r = match kc.add(&fb.points[0], &fb.points[3]) {
            crate::binary_ecc::BinaryPoint::Affine { x, .. } => x,
            _ => panic!("P1 + P2 = O"),
        };
        let sys =
            build_decomposition_system(&fb.subspace_basis, &x_r, &kc.curve.b, 2, &st).unwrap();
        let blocks = sys.blocks(kc.n);

        let roots: Vec<u64> = (0..(1u64 << sys.n_vars))
            .filter(|&p| sys.equations.iter().all(|q| q.eval(mask_from64(p)) == 0))
            .collect();
        assert!(!roots.is_empty());

        for bound in [1u32, 2, 3] {
            let bounds = vec![bound; blocks.len()];
            let (rows, _) =
                matrix_f4_f2_blocked(&sys.equations, sys.n_vars, &blocks, &bounds).unwrap();
            for r in &rows {
                for &pt in &roots {
                    assert_eq!(
                        r.eval(mask_from64(pt)),
                        0,
                        "bound {bound}: blocked row misses a root"
                    );
                }
            }
        }
    }

    /// A real decomposition is a root of the built system.
    #[test]
    fn known_decomposition_is_a_root_of_the_system() {
        let kc = KoblitzCurve::new(0, 9).unwrap();
        let fb = crate::cryptanalysis::koblitz_index_calculus::build_frobenius_factor_base(&kc, 0)
            .unwrap();
        let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
        let basis = &fb.subspace_basis;

        // Pick two factor-base points and decompose their sum.
        let p1 = fb.points[0].clone();
        let p2 = fb.points[3].clone();
        let r = kc.add(&p1, &p2);
        let x_r = match &r {
            crate::binary_ecc::BinaryPoint::Affine { x, .. } => x.clone(),
            _ => panic!("P1 + P2 = O"),
        };
        let sys = build_decomposition_system(basis, &x_r, &kc.curve.b, 2, &st).unwrap();

        // Coordinates of x(P_i) in the subspace basis, as a Boolean point.
        let coords = |x: &F2mElement| -> u64 {
            for mask in 0..(1u64 << basis.len()) {
                let mut acc = F2mElement::zero(kc.n);
                for (t, bv) in basis.iter().enumerate() {
                    if (mask >> t) & 1 == 1 {
                        acc = acc.add(bv);
                    }
                }
                if &acc == x {
                    return mask;
                }
            }
            panic!("x not in the subspace");
        };
        let (x1, x2) = match (&p1, &p2) {
            (
                crate::binary_ecc::BinaryPoint::Affine { x: a, .. },
                crate::binary_ecc::BinaryPoint::Affine { x: b, .. },
            ) => (a.clone(), b.clone()),
            _ => panic!("factor base holds affine points"),
        };
        let point = coords(&x1) | (coords(&x2) << basis.len());
        assert!(
            sys.equations
                .iter()
                .all(|e| e.eval(mask_from64(point)) == 0),
            "the true decomposition must satisfy every equation"
        );
        // …and the layout helper reads the same x-coordinates back.
        assert_eq!(sys.summand_x(basis, mask_from64(point), 0, kc.n), x1);
        assert_eq!(sys.summand_x(basis, mask_from64(point), 1, kc.n), x2);
    }

    /// Degree: quadratic for `m = 2`, cubic once the chain introduces
    /// intermediate unknowns.
    #[test]
    fn system_degree_is_two_for_m2_and_three_when_chained() {
        let kc = KoblitzCurve::new(0, 9).unwrap();
        let fb = crate::cryptanalysis::koblitz_index_calculus::build_frobenius_factor_base(&kc, 0)
            .unwrap();
        let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
        let sys =
            build_decomposition_system(&fb.subspace_basis, &fe(11, kc.n), &kc.curve.b, 2, &st)
                .unwrap();
        let deg = sys
            .equations
            .iter()
            .flat_map(|e| e.terms.iter())
            .map(|t| t.mask.count_ones())
            .max()
            .unwrap();
        assert_eq!(deg, 2);
        assert_eq!(sys.n_vars, 2 * fb.subspace_basis.len());
        assert_eq!(sys.equations.len(), kc.n as usize);

        // m = 3: one chaining unknown per link, and the term x₁x₂·e
        // pushes the degree to 3.
        let chained =
            build_decomposition_system(&fb.subspace_basis, &fe(11, kc.n), &kc.curve.b, 3, &st)
                .unwrap();
        let deg3 = chained
            .equations
            .iter()
            .flat_map(|e| e.terms.iter())
            .map(|t| t.mask.count_ones())
            .max()
            .unwrap();
        assert_eq!(deg3, 3);
        assert_eq!(chained.n_vars, 3 * fb.subspace_basis.len() + kc.n as usize);
        assert_eq!(chained.equations.len(), 2 * kc.n as usize);
    }

    /// The splitting solver finds exactly the roots, and closes
    /// infeasible branches by Gröbner rather than by enumeration.
    #[test]
    fn splitting_solver_agrees_with_exhaustive_evaluation() {
        let kc = KoblitzCurve::new(0, 9).unwrap();
        let fb = crate::cryptanalysis::koblitz_index_calculus::build_frobenius_factor_base(&kc, 0)
            .unwrap();
        let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
        let basis = &fb.subspace_basis;

        for raw in [1u64, 9, 23, 64, 300] {
            let sys =
                build_decomposition_system(basis, &fe(raw, kc.n), &kc.curve.b, 2, &st).unwrap();
            let opts = SolveOptions {
                max_solutions: 64,
                ..SolveOptions::default()
            };
            let (sols, stats) = solve_boolean_system(&sys.equations, sys.n_vars, &opts);
            assert!(!stats.exhausted, "budget should suffice at this size");

            let mut brute = Vec::new();
            for pt in 0..(1u64 << sys.n_vars) {
                if sys.equations.iter().all(|e| e.eval(mask_from64(pt)) == 0) {
                    brute.push(pt);
                }
            }
            let mut got = sols.clone();
            got.sort_unstable();
            brute.sort_unstable();
            assert_eq!(masks_low64(&got), brute, "x_R = {raw}");
        }
    }

    /// The engines that share the F4 row space must walk the same splitting
    /// tree: same roots, same reductions, refutations, propagations and
    /// splits.  Checked on real Semaev systems for `m = 2` and the chained
    /// cubic `m = 3`, over targets that decompose and targets that do not.
    #[test]
    fn inherited_and_f5_engines_walk_the_same_tree_as_matrix_f4() {
        let kc = KoblitzCurve::new(0, 9).unwrap();
        let fb = crate::cryptanalysis::koblitz_index_calculus::build_frobenius_factor_base(&kc, 0)
            .unwrap();
        let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
        let basis = &fb.subspace_basis;
        let engines = [
            SolverEngine::InheritedF4 { max_degree: 3 },
            SolverEngine::MatrixF5 { max_degree: 3 },
        ];
        for (m, raws) in [
            (2usize, vec![1u64, 9, 23, 64, 300, 511]),
            (3, vec![1u64, 23, 300]),
        ] {
            for raw in raws {
                let sys =
                    build_decomposition_system(basis, &fe(raw, kc.n), &kc.curve.b, m, &st).unwrap();
                let reference = SolveOptions {
                    max_solutions: 64,
                    engine: SolverEngine::MatrixF4 { max_degree: 3 },
                    ..SolveOptions::default()
                };
                let (mut want, want_stats) =
                    solve_boolean_system(&sys.equations, sys.n_vars, &reference);
                want.sort_unstable();
                for (engine, policy) in engines
                    .iter()
                    .flat_map(|&e| specialisation_policies().map(|p| (e, p)))
                {
                    let opts = SolveOptions {
                        engine,
                        ..reference
                    };
                    let (mut got, stats) = solve_pinned(&sys.equations, sys.n_vars, &opts, policy);
                    got.sort_unstable();
                    assert_eq!(
                        got, want,
                        "{engine:?} {policy:?} m={m} x_R={raw}: roots differ"
                    );
                    assert_eq!(
                        (
                            stats.reductions,
                            stats.infeasible_branches,
                            stats.propagations,
                            stats.splits
                        ),
                        (
                            want_stats.reductions,
                            want_stats.infeasible_branches,
                            want_stats.propagations,
                            want_stats.splits
                        ),
                        "{engine:?} {policy:?} m={m} x_R={raw}: the splitting tree differs"
                    );
                    assert_eq!(stats.max_degree_built, want_stats.max_degree_built);
                    assert_eq!(stats.oversize, want_stats.oversize);
                }
                // The closure engine prunes harder, so its tree is not the
                // same, but it finds the same roots, never with more
                // splits than the plain Macaulay tree, and never refutes a
                // node the reference keeps.
                for max_degree in [3u32, 4] {
                    let opts = SolveOptions {
                        engine: SolverEngine::Closure { max_degree },
                        ..reference
                    };
                    let (mut got, stats) = solve_boolean_system(&sys.equations, sys.n_vars, &opts);
                    got.sort_unstable();
                    assert_eq!(
                        got, want,
                        "Closure({max_degree}) m={m} x_R={raw}: roots differ"
                    );
                    assert!(!stats.exhausted && stats.oversize == 0, "{stats:?}");
                    assert!(
                        stats.splits <= want_stats.splits,
                        "Closure({max_degree}) m={m} x_R={raw}: {} splits against {}",
                        stats.splits,
                        want_stats.splits
                    );
                }
            }
        }
    }

    /// The constructed positive control of
    /// `research/dreg_closure_mutantxl_20261016/PREREGISTRATION.md`:
    /// `f1 = x1x2x3 + x4x5x6`, `f2 = f1 + x7 + 1`,
    /// `f3 = x7x8x9 + x8x9 + 1`.  The degree fall `f1 + f2 = x7 + 1` times
    /// `x8x9` meets `f3` in `1`, so the closure refutes the root at degree
    /// 3, where plain XL needs degree 4.  The engine therefore closes the
    /// root with no split; the plain solving degree is 4.
    #[test]
    fn closure_engine_refutes_the_constructed_control_at_the_root() {
        let n = 9;
        let m = |vars: &[u32]| F2BoolMono::from_mask(vars.iter().fold(0, |a, &v| a | 1 << v));
        let f1 = F2BoolPoly::from_monos(vec![m(&[0, 1, 2]), m(&[3, 4, 5])], n);
        let f2 = F2BoolPoly::from_monos(
            vec![m(&[0, 1, 2]), m(&[3, 4, 5]), m(&[6]), F2BoolMono::one()],
            n,
        );
        let f3 = F2BoolPoly::from_monos(vec![m(&[6, 7, 8]), m(&[7, 8]), F2BoolMono::one()], n);
        let system = vec![f1, f2, f3];
        assert_eq!(solving_degree(&system, n, 6).0, Some(4));
        let run = |engine| {
            solve_boolean_system(
                &system,
                n,
                &SolveOptions {
                    engine,
                    max_solutions: 1 << 10,
                    node_budget: 100_000,
                    split_rule: SplitRule::LowestFree,
                },
            )
        };
        let (roots, stats) = run(SolverEngine::Closure { max_degree: 3 });
        assert!(roots.is_empty());
        assert_eq!(
            (stats.reductions, stats.splits, stats.infeasible_branches),
            (1, 0, 1),
            "{stats:?}"
        );
        assert_eq!(stats.max_degree_built, 3);
        let (roots, plain) = run(SolverEngine::MatrixF4 { max_degree: 3 });
        assert!(roots.is_empty());
        // The F4 engine's own propagation also closes this control at the
        // root, so the guaranteed contract is only "no more splits".
        assert!(plain.splits >= stats.splits, "{plain:?}");
        // The closure and XL agree on the verdict at every degree they
        // share; XL's own refutation degree is 4.
        let (roots, deep) = run(SolverEngine::MatrixF4 { max_degree: 4 });
        assert!(roots.is_empty());
        assert_eq!(deep.splits, 0, "{deep:?}");
    }

    /// Soundness: the closure never refutes a satisfiable node.  Satisfiable
    /// fixtures with a planted root are solved by the closure engine, which
    /// must return exactly the brute-force variety (a spurious refutation
    /// would lose a root).
    #[test]
    fn closure_engine_never_refutes_a_satisfiable_system() {
        let mut seed = 0x0c10_5ed5_0bad_cafeu64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut satisfiable = 0usize;
        for trial in 0..80 {
            let n_vars = 6 + (trial % 5);
            let planted = mask_from64(next() & ((1u64 << n_vars) - 1));
            let m = 4 + (trial % 4);
            // Random generators of degree up to 3, each shifted by its
            // value at the planted point so the system is satisfiable.
            let system: Vec<F2BoolPoly> = (0..m)
                .map(|_| {
                    let terms = 3 + (next() % 6) as usize;
                    let mut monos: Vec<F2BoolMono> = (0..terms)
                        .map(|_| {
                            let d = (next() % 4) as u32;
                            let mut mask: Mask = 0;
                            for _ in 0..d {
                                mask |= bit((next() % n_vars as u64) as u32);
                            }
                            F2BoolMono::from_mask(mask)
                        })
                        .collect();
                    let p = F2BoolPoly::from_monos(monos.clone(), n_vars);
                    if p.eval(planted) != 0 {
                        monos.push(F2BoolMono::one());
                    }
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .filter(|p| !p.is_zero())
                .collect();
            let brute: Vec<Mask> = (0..(1u64 << n_vars))
                .map(mask_from64)
                .filter(|pt| system.iter().all(|e| e.eval(*pt) == 0))
                .collect();
            assert!(brute.contains(&planted), "trial {trial}: fixture unsound");
            satisfiable += 1;
            for max_degree in [3u32, 4] {
                let opts = SolveOptions {
                    engine: SolverEngine::Closure { max_degree },
                    max_solutions: 1 << 12,
                    node_budget: 100_000,
                    split_rule: SplitRule::LowestFree,
                };
                let (mut got, stats) = solve_boolean_system(&system, n_vars, &opts);
                got.sort_unstable();
                assert!(!stats.exhausted, "trial {trial}");
                assert_eq!(got, brute, "trial {trial} Closure({max_degree})");
            }
        }
        assert_eq!(satisfiable, 80);
    }

    /// `Auto` resolves to the rule each engine runs best with, and an
    /// explicit rule is left alone.
    #[test]
    fn auto_split_rule_follows_the_engine() {
        // Only meaningful without the environment overrides the controls use.
        if std::env::var("KIC_F4_INHERIT").is_ok() {
            return;
        }
        let inherited = SolveOptions {
            engine: SolverEngine::InheritedF4 { max_degree: 3 },
            split_rule: SplitRule::Auto,
            ..SolveOptions::default()
        }
        .resolve();
        assert_eq!(inherited.split_rule, SplitRule::HighestFree);
        let scratch = SolveOptions {
            engine: SolverEngine::MatrixF4 { max_degree: 3 },
            split_rule: SplitRule::Auto,
            ..SolveOptions::default()
        }
        .resolve();
        assert_eq!(scratch.split_rule, SplitRule::LowestFree);
        let explicit = SolveOptions {
            engine: SolverEngine::InheritedF4 { max_degree: 3 },
            split_rule: SplitRule::LowestFree,
            ..SolveOptions::default()
        }
        .resolve();
        assert_eq!(explicit.split_rule, SplitRule::LowestFree);
        // The two rules pick opposite ends of the free variables.
        let system = vec![F2BoolPoly::from_monos(
            vec![
                F2BoolMono::from_mask(0b0110),
                F2BoolMono::var(3),
                F2BoolMono::one(),
            ],
            5,
        )];
        let assignment = vec![None; 5];
        assert_eq!(
            choose_split(&system, &assignment, SplitRule::LowestFree),
            Some(0)
        );
        assert_eq!(
            choose_split(&system, &assignment, SplitRule::HighestFree),
            Some(3)
        );
    }

    /// Same tree on random systems with linear equations mixed in — where
    /// degree drops (completion rows) and forced propagation chains occur.
    #[test]
    fn inherited_engine_matches_matrix_f4_on_random_systems() {
        let mut seed = 0xdead_beef_cafe_f00du64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for trial in 0..60 {
            let n_vars = 6 + (trial % 5);
            let m = 4 + (trial % 4);
            let system: Vec<F2BoolPoly> = (0..m)
                .map(|k| {
                    let deg = if k % 3 == 2 { 1 } else { 2 };
                    let terms = 3 + (next() % 6) as usize;
                    let monos = (0..terms)
                        .map(|_| {
                            let d = (next() % (deg + 1)) as u32;
                            let mut mask = 0u64;
                            for _ in 0..d {
                                mask |= 1u64 << (next() % n_vars as u64);
                            }
                            F2BoolMono::from_mask(mask_from64(mask))
                        })
                        .collect();
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .filter(|p| !p.is_zero())
                .collect();
            // Roots are the truth, whichever engine found them.
            let brute: Vec<Mask> = (0..(1u64 << n_vars))
                .map(mask_from64)
                .filter(|pt| system.iter().all(|e| e.eval(*pt) == 0))
                .collect();
            for split_rule in [SplitRule::LowestFree, SplitRule::HighestFree] {
                let reference = SolveOptions {
                    max_solutions: 1 << 12,
                    engine: SolverEngine::MatrixF4 { max_degree: 3 },
                    split_rule,
                    ..SolveOptions::default()
                };
                let (mut want, want_stats) = solve_boolean_system(&system, n_vars, &reference);
                want.sort_unstable();
                let opts = SolveOptions {
                    engine: SolverEngine::InheritedF4 { max_degree: 3 },
                    ..reference
                };
                for policy in specialisation_policies() {
                    let (mut got, stats) = solve_pinned(&system, n_vars, &opts, policy);
                    got.sort_unstable();
                    assert_eq!(
                        got, want,
                        "trial {trial} {split_rule:?} {policy:?}: roots differ"
                    );
                    assert_eq!(
                        (
                            stats.reductions,
                            stats.infeasible_branches,
                            stats.propagations,
                            stats.splits
                        ),
                        (
                            want_stats.reductions,
                            want_stats.infeasible_branches,
                            want_stats.propagations,
                            want_stats.splits
                        ),
                        "trial {trial} {split_rule:?} {policy:?}: the splitting tree differs"
                    );
                    assert_eq!(
                        got, brute,
                        "trial {trial} {split_rule:?} {policy:?}: roots are not the variety"
                    );
                }
                // The closure engine: same variety, on a different tree.
                for max_degree in [3u32, 4] {
                    let opts = SolveOptions {
                        engine: SolverEngine::Closure { max_degree },
                        ..reference
                    };
                    let (mut got, _) = solve_boolean_system(&system, n_vars, &opts);
                    got.sort_unstable();
                    assert_eq!(
                        got, brute,
                        "trial {trial} {split_rule:?} Closure({max_degree}): roots differ"
                    );
                }
            }
        }
    }

    /// The systems the word-XOR determinism probe solves: 24 random small
    /// Boolean systems, fixed by a seed so every process builds the same ones.
    fn inherited_f4_word_xor_probe_systems() -> Vec<(Vec<F2BoolPoly>, usize)> {
        let mut seed = 0x5eed_f4f4_0123_4567u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut systems = Vec::new();
        for trial in 0..24 {
            let n_vars = 7 + (trial % 4);
            let system: Vec<F2BoolPoly> = (0..5 + trial % 3)
                .map(|k| {
                    let deg = if k % 3 == 2 { 1 } else { 2 };
                    let monos = (0..3 + (next() % 6) as usize)
                        .map(|_| {
                            let d = (next() % (deg + 1)) as u32;
                            let mut mask = 0u64;
                            for _ in 0..d {
                                mask |= 1u64 << (next() % n_vars as u64);
                            }
                            F2BoolMono::from_mask(mask_from64(mask))
                        })
                        .collect();
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .filter(|p| !p.is_zero())
                .collect();
            systems.push((system, n_vars));
        }
        systems
    }

    /// The 33 systems the next-kernel pinning test fixes: the word-XOR
    /// probe's 24 sparse ones and 9 dense random quadratic systems of 12, 14
    /// and 16 unknowns.  Shared with the batched-rewrite pinning test.
    fn next_kernels_pin_systems() -> Vec<(Vec<F2BoolPoly>, usize)> {
        let mut systems = inherited_f4_word_xor_probe_systems();
        let mut seed = 0x0dd5_eed0_f4f4_9e37u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for trial in 0..9 {
            let n_vars = 12 + 2 * (trial % 3);
            let system: Vec<F2BoolPoly> = (0..n_vars)
                .map(|_| {
                    let mut monos = Vec::new();
                    for i in 0..n_vars {
                        for j in i..n_vars {
                            if next() % 2 == 0 {
                                monos.push(F2BoolMono::from_mask(mask_from64(
                                    (1u64 << i) | (1u64 << j),
                                )));
                            }
                        }
                    }
                    if next() % 2 == 0 {
                        monos.push(F2BoolMono::from_mask(0));
                    }
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .filter(|p| !p.is_zero())
                .collect();
            systems.push((system, n_vars));
        }
        systems
    }

    /// **`inherited-f4-next` is `inherited-f4`, faster.**  The next kernels
    /// ([`with_next_kernels`]) must leave every decision and every counted
    /// word XOR where the default kernels put them: the same roots, the same
    /// tree (reductions, splits, propagations, refuted branches, eliminated
    /// variables, degree reached) and the same `f4_word_ops_thread` delta, on
    /// the determinism probe's small sparse systems (support-local roots,
    /// linear elimination, degree drops) and on dense random quadratic
    /// systems of the oracle's shape (12 to 16 unknowns, as many equations,
    /// satisfiable and not; their roots reach the Four Russians kernel).
    /// Each system is solved twice per mode on a fresh thread, cold and then
    /// with the thread's layout caches warm, so both builder paths are pinned.
    #[test]
    fn next_kernels_leave_decisions_and_word_xors_unchanged() {
        let systems = next_kernels_pin_systems();
        type Run = (Vec<Mask>, [usize; 7], u32, bool, u64);
        let solve_twice = |system: &[F2BoolPoly], n_vars: usize, on: bool| -> Vec<Run> {
            let system = system.to_vec();
            std::thread::spawn(move || {
                (0..2)
                    .map(|_| {
                        let opts = SolveOptions {
                            max_solutions: 1 << 12,
                            engine: SolverEngine::InheritedF4 { max_degree: 3 },
                            ..SolveOptions::default()
                        };
                        let before = f4_word_ops_thread();
                        let (mut roots, st) =
                            with_next_kernels(on, || solve_boolean_system(&system, n_vars, &opts));
                        assert!(!next_kernels(), "the switch is restored");
                        let ops = f4_word_ops_thread() - before;
                        roots.sort_unstable();
                        (
                            roots,
                            [
                                st.reductions,
                                st.infeasible_branches,
                                st.propagations,
                                st.splits,
                                st.eliminated,
                                st.oversize,
                                st.tail_enumerations,
                            ],
                            st.max_degree_built,
                            st.exhausted,
                            ops,
                        )
                    })
                    .collect()
            })
            .join()
            .unwrap()
        };
        let mut solved = 0;
        let mut refuted = 0;
        for (k, (system, n_vars)) in systems.iter().enumerate() {
            let old = solve_twice(system, *n_vars, false);
            let new = solve_twice(system, *n_vars, true);
            assert_eq!(
                old[0], old[1],
                "system {k}: the default path is deterministic"
            );
            assert_eq!(
                old, new,
                "system {k} ({n_vars} unknowns): next kernels diverge"
            );
            for &point in &old[0].0 {
                assert!(vanish_at(system, point), "system {k}: a root solves it");
            }
            if old[0].0.is_empty() {
                refuted += 1;
            } else {
                solved += 1;
            }
        }
        assert!(solved > 0 && refuted > 0, "both outcomes are pinned");
    }

    /// The 41 systems the batched-rewrite tests use: the next-kernel pin
    /// systems and eight dense random quadratic systems of 12, 14, 16 and
    /// 20 unknowns.
    fn batched_rewrite_pin_systems() -> Vec<(Vec<F2BoolPoly>, usize)> {
        let mut systems = next_kernels_pin_systems();
        let mut seed = 0xba7c_4ed0_f4f4_2026u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for n_vars in [12usize, 14, 16, 20, 12, 14, 16, 20] {
            let system: Vec<F2BoolPoly> = (0..n_vars)
                .map(|_| {
                    let mut monos = Vec::new();
                    for i in 0..n_vars {
                        for j in i..n_vars {
                            if next() % 2 == 0 {
                                monos.push(F2BoolMono::from_mask(mask_from64(
                                    (1u64 << i) | (1u64 << j),
                                )));
                            }
                        }
                    }
                    if next() % 2 == 0 {
                        monos.push(F2BoolMono::from_mask(0));
                    }
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .filter(|p| !p.is_zero())
                .collect();
            systems.push((system, n_vars));
        }
        systems
    }

    /// **The batched mode's counted cost is pinned.**  Per system of
    /// [`batched_rewrite_pin_systems`], solved cold and then warm on a fresh
    /// thread under `inherited-f4-batched` (next kernels on, batched rewrite
    /// on): the stage unit (`f4_word_ops_thread`), the `bitop/v1` word
    /// operations and hash probes.  The figures are those of the version
    /// committed in 1da7694876; a change that is only meant to make the
    /// batched mode faster must leave every one of them where it is.
    #[test]
    fn batched_rewrite_counts_are_pinned() {
        let systems = batched_rewrite_pin_systems();
        let mut got: Vec<[u64; 6]> = Vec::new();
        for (system, n_vars) in &systems {
            let system = system.clone();
            let n_vars = *n_vars;
            got.push(
                std::thread::spawn(move || {
                    let mut out = [0u64; 6];
                    for pass in 0..2 {
                        let opts = SolveOptions {
                            max_solutions: 1 << 12,
                            engine: SolverEngine::InheritedF4 { max_degree: 3 },
                            ..SolveOptions::default()
                        };
                        let before = f4_word_ops_thread();
                        let tally = bitop_tally::snapshot();
                        let _ = with_next_kernels(true, || {
                            with_batched_rewrite(true, || {
                                solve_boolean_system(&system, n_vars, &opts)
                            })
                        });
                        let t = bitop_tally::snapshot().since(tally);
                        out[3 * pass] = f4_word_ops_thread() - before;
                        out[3 * pass + 1] = t.word_ops;
                        out[3 * pass + 2] = t.hash_probes;
                    }
                    out
                })
                .join()
                .unwrap(),
            );
        }
        assert_eq!(got.len(), BATCHED_PIN.len(), "one pinned row per system");
        for (k, (g, want)) in got.iter().zip(BATCHED_PIN).enumerate() {
            assert_eq!(g, want, "system {k}: the batched mode's counted cost moved");
        }
    }

    /// Per system: (ops, bitop word ops, hash probes) cold, then warm.
    const BATCHED_PIN: &[[u64; 6]] = &[
        [9, 861, 42, 9, 464, 42],                               // system 0
        [0, 33, 0, 0, 33, 0],                                   // system 1
        [67, 2612, 186, 67, 1679, 186],                         // system 2
        [72, 3939, 213, 72, 2988, 207],                         // system 3
        [20, 1057, 54, 20, 659, 54],                            // system 4
        [18, 624, 50, 18, 359, 50],                             // system 5
        [36, 2185, 137, 36, 1555, 123],                         // system 6
        [0, 32, 0, 0, 32, 0],                                   // system 7
        [85, 1309, 30, 85, 909, 30],                            // system 8
        [10, 726, 39, 10, 461, 39],                             // system 9
        [439, 9017, 183, 439, 8479, 183],                       // system 10
        [0, 40, 0, 0, 40, 0],                                   // system 11
        [5, 667, 16, 5, 435, 3],                                // system 12
        [9, 1166, 89, 9, 634, 89],                              // system 13
        [0, 31, 0, 0, 31, 0],                                   // system 14
        [210, 6399, 131, 210, 5583, 125],                       // system 15
        [134, 3635, 39, 134, 2885, 39],                         // system 16
        [0, 35, 0, 0, 35, 0],                                   // system 17
        [0, 24, 0, 0, 24, 0],                                   // system 18
        [19, 1515, 78, 19, 1110, 73],                           // system 19
        [19, 607, 24, 19, 343, 24],                             // system 20
        [6, 661, 10, 6, 416, 0],                                // system 21
        [2, 272, 0, 2, 272, 0],                                 // system 22
        [66, 3172, 238, 66, 2503, 238],                         // system 23
        [91395, 539076, 12034, 91395, 490580, 6734],            // system 24
        [314531, 1583456, 21212, 314531, 1498432, 11840],       // system 25
        [1229773, 5456540, 36958, 1229773, 5292282, 20394],     // system 26
        [87808, 522910, 12098, 87808, 474200, 6692],            // system 27
        [315797, 1575761, 21200, 315797, 1491319, 11744],       // system 28
        [1242998, 5517073, 35190, 1242998, 5364193, 19386],     // system 29
        [82368, 477063, 11614, 82368, 429519, 6538],            // system 30
        [314161, 1591957, 21764, 314161, 1503889, 12128],       // system 31
        [1248547, 5598325, 37458, 1248547, 5433799, 20412],     // system 32
        [84306, 494873, 12166, 84306, 444869, 6902],            // system 33
        [306018, 1532455, 21784, 306018, 1447337, 11808],       // system 34
        [1289286, 5716851, 35929, 1289286, 5563652, 19589],     // system 35
        [16577314, 55853216, 86434, 16577314, 55478097, 46332], // system 36
        [86284, 500240, 11786, 86284, 452358, 6580],            // system 37
        [311365, 1582564, 21352, 311365, 1498046, 11744],       // system 38
        [1230436, 5434112, 36910, 1230436, 5273676, 19998],     // system 39
        [16701321, 56008489, 85250, 16701321, 55635964, 46046], // system 40
    ];

    /// **`inherited-f4-batched` decides exactly as `inherited-f4`, with no
    /// more work.**  The batched rewrite ([`with_batched_rewrite`]) leaves
    /// every decision where the eager rewrite puts it — the same roots and
    /// the same tree (reductions, refuted branches, propagations, splits,
    /// eliminated variables, oversize matrices, tail enumerations, degree
    /// reached, exhaustion) — and charges at most the eager rewrite's word
    /// XORs, on the 33 systems of the next-kernel pinning test and on dense
    /// random quadratic systems of 12, 14, 16 and 20 unknowns.  Each system
    /// is solved twice per mode on a fresh thread (cold, then warm), with
    /// the next kernels on as `inherited-f4` runs them.  Prints the
    /// per-system ratio of the batched count to the eager one
    /// (`--nocapture`).
    #[test]
    fn batched_rewrite_leaves_decisions_and_never_adds_word_xors() {
        let systems = batched_rewrite_pin_systems();
        type Run = (Vec<Mask>, [usize; 7], u32, bool, u64, [(u64, u64); 3]);
        let solve_twice = |system: &[F2BoolPoly], n_vars: usize, on: bool| -> Vec<Run> {
            let system = system.to_vec();
            std::thread::spawn(move || {
                (0..2)
                    .map(|_| {
                        let opts = SolveOptions {
                            max_solutions: 1 << 12,
                            engine: SolverEngine::InheritedF4 { max_degree: 3 },
                            ..SolveOptions::default()
                        };
                        let _ = crate::cryptanalysis::inherited_f4::take_rewrite_tally();
                        let before = f4_word_ops_thread();
                        let (mut roots, st) = with_next_kernels(true, || {
                            with_batched_rewrite(on, || {
                                solve_boolean_system(&system, n_vars, &opts)
                            })
                        });
                        assert!(
                            !BATCHED_REWRITE.with(std::cell::Cell::get),
                            "the switch is restored"
                        );
                        let ops = f4_word_ops_thread() - before;
                        let tally = crate::cryptanalysis::inherited_f4::take_rewrite_tally();
                        roots.sort_unstable();
                        (
                            roots,
                            [
                                st.reductions,
                                st.infeasible_branches,
                                st.propagations,
                                st.splits,
                                st.eliminated,
                                st.oversize,
                                st.tail_enumerations,
                            ],
                            st.max_degree_built,
                            st.exhausted,
                            ops,
                            tally,
                        )
                    })
                    .collect()
            })
            .join()
            .unwrap()
        };
        let (mut solved, mut refuted, mut cheaper) = (0, 0, 0);
        let (mut old_total, mut new_total) = (0u64, 0u64);
        let mut worst = 0.0f64;
        for (k, (system, n_vars)) in systems.iter().enumerate() {
            let old = solve_twice(system, *n_vars, false);
            let new = solve_twice(system, *n_vars, true);
            for (o, n) in old.iter().zip(&new) {
                assert_eq!(
                    (&o.0, o.1, o.2, o.3),
                    (&n.0, n.1, n.2, n.3),
                    "system {k} ({n_vars} unknowns): the batched rewrite changed a decision"
                );
                // Everything but the rewrites — root builds, re-reduction,
                // tail reads, linear elimination — is the same work.
                let rewrites = |t: &[(u64, u64); 3]| t.iter().map(|x| x.1).sum::<u64>();
                assert_eq!(
                    o.4 - rewrites(&o.5),
                    n.4 - rewrites(&n.5),
                    "system {k}: work other than the rewrites differs"
                );
                assert!(
                    n.4 <= o.4,
                    "system {k} ({n_vars} unknowns): batched {} > eager {} word XORs",
                    n.4,
                    o.4
                );
            }
            assert_eq!(old[0].4, old[1].4, "system {k}: eager cold = warm");
            assert_eq!(new[0].4, new[1].4, "system {k}: batched cold = warm");
            for &point in &old[0].0 {
                assert!(vanish_at(system, point), "system {k}: a root solves it");
            }
            let ratio = new[0].4 as f64 / old[0].4.max(1) as f64;
            worst = worst.max(ratio);
            eprintln!(
                "batched/eager system {k:2} n={n_vars:2} splits={:3} propagations={:3}: \
                 {} / {} = {ratio:.4}; rewrites (rows, words) bulk/single/displaced \
                 eager {:?} batched {:?}",
                old[0].1[3], old[0].1[2], new[0].4, old[0].4, old[0].5, new[0].5
            );
            old_total += old[0].4;
            new_total += new[0].4;
            cheaper += usize::from(new[0].4 < old[0].4);
            if old[0].0.is_empty() {
                refuted += 1;
            } else {
                solved += 1;
            }
        }
        eprintln!(
            "batched/eager over {} systems: {new_total} / {old_total} = {:.4}, \
             worst {worst:.4}, {cheaper} cheaper",
            systems.len(),
            new_total as f64 / old_total as f64
        );
        assert!(solved > 0 && refuted > 0, "both outcomes are pinned");
        assert!(cheaper > 0, "the batched rewrite saves work somewhere");
    }

    /// One configuration of the word-XOR determinism probe.  It runs in its
    /// own process (see the test below) because the hash salt is a
    /// process-wide setting: set in a shared test process it would change
    /// the hash iteration order every concurrently running test sees.
    /// `KIC_TEST_THREADS` is the rayon pool size and `KIC_TEST_SALT` the
    /// hasher salt; one `XORS <word_ops> <roots>` line per system is printed.
    #[test]
    #[ignore = "driven by inherited_f4_word_xors_ignore_thread_count_and_hash_salt"]
    fn inherited_f4_word_xors_probe() {
        use std::sync::atomic::Ordering::Relaxed;
        let threads: usize = std::env::var("KIC_TEST_THREADS")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(1);
        let salt: u64 = std::env::var("KIC_TEST_SALT")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(0);
        crate::cryptanalysis::fx_hash::TEST_SALT.store(salt, Relaxed);
        let systems = inherited_f4_word_xor_probe_systems();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let rows: Vec<(u64, usize)> = pool.install(|| {
            systems
                .iter()
                .map(|(system, n_vars)| {
                    let opts = SolveOptions {
                        max_solutions: 1 << 12,
                        engine: SolverEngine::InheritedF4 { max_degree: 3 },
                        ..SolveOptions::default()
                    };
                    let before = f4_word_ops_thread();
                    let (roots, _) = solve_boolean_system(system, *n_vars, &opts);
                    (f4_word_ops_thread() - before, roots.len())
                })
                .collect()
        });
        for (ops, roots) in rows {
            println!("XORS {ops} {roots}");
        }
    }

    /// The counted word XORs of inherited F4 do not depend on the rayon
    /// pool size the caller runs in, nor on the hash layout of the engine's
    /// maps (two salts of the monomial hashers).  Replay-all of
    /// `research/ecbench_frontier_20261013` found the counter unreproducible
    /// across hosts; this pins the two within-host sources it could have been.
    /// Each configuration runs `inherited_f4_word_xors_probe` in a child
    /// process so the process-wide salt never leaks into other tests.
    #[test]
    fn inherited_f4_word_xors_ignore_thread_count_and_hash_salt() {
        let run = |threads: usize, salt: u64| -> Vec<(u64, usize)> {
            let out = std::process::Command::new(std::env::current_exe().unwrap())
                .args([
                    "--exact",
                    "--ignored",
                    "--test-threads=1",
                    "--nocapture",
                    "cryptanalysis::koblitz_groebner::tests::inherited_f4_word_xors_probe",
                ])
                .env("KIC_TEST_THREADS", threads.to_string())
                .env("KIC_TEST_SALT", salt.to_string())
                .output()
                .expect("spawn the probe");
            assert!(
                out.status.success(),
                "probe threads={threads} salt={salt:#x} failed:\n{}",
                String::from_utf8_lossy(&out.stderr)
            );
            let rows: Vec<(u64, usize)> = String::from_utf8_lossy(&out.stdout)
                .lines()
                // Under --nocapture libtest prints "test … ... " without a
                // newline before the test's own output, so the marker can
                // sit mid-line.
                .filter_map(|l| l.split("XORS ").nth(1))
                .map(|l| {
                    let mut it = l.split_whitespace();
                    (
                        it.next().unwrap().parse().unwrap(),
                        it.next().unwrap().parse().unwrap(),
                    )
                })
                .collect();
            assert_eq!(
                rows.len(),
                24,
                "probe threads={threads} salt={salt:#x}: rows"
            );
            rows
        };
        let base = run(1, 0);
        assert!(base.iter().any(|&(ops, _)| ops > 0), "counter never moved");
        assert_eq!(base, run(4, 0), "thread count changed the counters");
        assert_eq!(
            base,
            run(1, 0x9e37_79b9_7f4a_7c15),
            "hash salt changed the counters"
        );
        assert_eq!(
            base,
            run(4, 0x1234_5678_9abc_def1),
            "threads+salt changed the counters"
        );
    }

    /// Linear elimination changes the tree, never the roots: on random
    /// systems with linear generators mixed in, every engine and split
    /// rule, with either degree-drop rule, returns exactly the variety.
    #[test]
    fn linear_harvest_keeps_every_root() {
        // Underdetermined quadratic and cubic systems (gpv < 1, so the
        // default's gate fires): every harvest configuration must find
        // exactly the brute-force roots.
        let mut seed = 0x0a5e_57ed_11ea_7a11u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut harvested = 0u64;
        for trial in 0..60 {
            let n_vars = 7 + (trial % 6);
            let m = n_vars - 1 - (trial % 3);
            let system: Vec<F2BoolPoly> = (0..m)
                .map(|k| {
                    let deg = 2 + (k % 2) as u64;
                    let terms = 4 + (next() % 8) as usize;
                    let monos = (0..terms)
                        .map(|_| {
                            let d = (next() % (deg + 1)) as u32;
                            let mut mask = 0u64;
                            for _ in 0..d {
                                mask |= 1u64 << (next() % n_vars as u64);
                            }
                            F2BoolMono::from_mask(mask_from64(mask))
                        })
                        .collect();
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .filter(|p| !p.is_zero())
                .collect();
            let brute: Vec<u64> = (0..(1u64 << n_vars))
                .filter(|pt| system.iter().all(|e| e.eval(mask_from64(*pt)) == 0))
                .collect();
            for cfg in [
                None,
                Some(LINEAR_HARVEST_DEFAULT),
                Some(LINEAR_HARVEST_GPV),
                Some(LINEAR_HARVEST_R3),
                Some(LINEAR_HARVEST_EVERY_NODE),
                parse_linear_harvest("root"),
                parse_linear_harvest("k=2"),
                // The size gates alone (gpv gate closed).
                parse_linear_harvest("root,gpv=0,rank=1"),
                parse_linear_harvest("root,gpv=0,occ=1"),
            ] {
                set_linear_harvest(Some(cfg));
                linear_harvest_counts_reset();
                let opts = SolveOptions {
                    max_solutions: 1 << 13,
                    ..SolveOptions::default()
                };
                let (mut got, _) = solve_boolean_system(&system, n_vars, &opts);
                harvested += linear_harvest_counts_thread().0;
                set_linear_harvest(None);
                got.sort_unstable();
                got.dedup();
                assert_eq!(
                    masks_low64(&got),
                    brute,
                    "trial {trial} {cfg:?}: roots differ"
                );
            }
        }
        assert!(harvested > 0, "no harvest fired");
        assert_eq!(parse_linear_harvest("0"), None);
        assert_eq!(parse_linear_harvest("1"), Some(LINEAR_HARVEST_DEFAULT));
        assert_eq!(
            parse_linear_harvest("root,gpv=0,rank=331"),
            Some(LINEAR_HARVEST_DEFAULT)
        );
        assert_eq!(parse_linear_harvest("r3"), Some(LINEAR_HARVEST_R3));
        assert_eq!(
            parse_linear_harvest("root,gpv=0.9607,rank=331"),
            Some(LINEAR_HARVEST_R3)
        );
        assert_eq!(parse_linear_harvest("gpv"), Some(LINEAR_HARVEST_GPV));
        assert_eq!(
            parse_linear_harvest("root,gpv=0.9607"),
            Some(LINEAR_HARVEST_GPV)
        );
    }

    #[test]
    fn linear_elimination_keeps_every_root() {
        let mut seed = 0x51ce_d00d_0bad_f00du64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut eliminated = 0usize;
        for trial in 0..80 {
            let n_vars = 6 + (trial % 7);
            let m = 3 + (trial % 5);
            let system: Vec<F2BoolPoly> = (0..m)
                .map(|k| {
                    // Every third generator linear, the rest up to cubic.
                    let deg = if k % 3 == 1 { 1 } else { 2 + (k % 2) as u64 };
                    let terms = 3 + (next() % 7) as usize;
                    let monos = (0..terms)
                        .map(|_| {
                            let d = (next() % (deg + 1)) as u32;
                            let mut mask = 0u64;
                            for _ in 0..d {
                                mask |= 1u64 << (next() % n_vars as u64);
                            }
                            F2BoolMono::from_mask(mask_from64(mask))
                        })
                        .collect();
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .filter(|p| !p.is_zero())
                .collect();
            let brute: Vec<u64> = (0..(1u64 << n_vars))
                .filter(|pt| system.iter().all(|e| e.eval(mask_from64(*pt)) == 0))
                .collect();
            for engine in [
                SolverEngine::MatrixF4 { max_degree: 3 },
                SolverEngine::InheritedF4 { max_degree: 3 },
                SolverEngine::Closure { max_degree: 3 },
            ] {
                for split_rule in [SplitRule::LowestFree, SplitRule::HighestFree] {
                    for (rebuild_on_drop, support_local) in
                        [(false, false), (true, false), (false, true), (true, true)]
                    {
                        let opts = SolveOptions {
                            max_solutions: 1 << 13,
                            engine,
                            split_rule,
                            ..SolveOptions::default()
                        };
                        let policy = InheritPolicy {
                            rebuild_on_drop,
                            linear_elimination: true,
                            support_local,
                        };
                        let (mut got, stats) = solve_pinned(&system, n_vars, &opts, policy);
                        got.sort_unstable();
                        assert_eq!(
                            masks_low64(&got),
                            brute,
                            "trial {trial} {engine:?} {split_rule:?} {policy:?}: roots differ"
                        );
                        eliminated += stats.eliminated;
                    }
                }
            }
        }
        // The definitions path, not just propagation, was exercised.
        assert!(eliminated > 0, "no variable was ever defined by another");
    }

    /// Inconsistent linear generators refute; consistent ones fix or
    /// define their pivots, and the rewritten system has the same roots.
    #[test]
    fn eliminate_linear_generators_refutes_and_defines() {
        let n = 5;
        let lin = |vars: &[u32], c: bool| {
            let mut monos: Vec<F2BoolMono> = vars.iter().map(|&v| F2BoolMono::var(v)).collect();
            if c {
                monos.push(F2BoolMono::one());
            }
            F2BoolPoly::from_monos(monos, n)
        };
        let mut ops = 0u64;
        let refuted = [lin(&[0, 1], false), lin(&[1, 2], false), lin(&[0, 2], true)];
        assert!(matches!(
            eliminate_linear_generators(&refuted, &mut ops),
            LinearElimination::Refuted
        ));
        // x0 + x1 + x3 = 0, x1 + 1 = 0, and a quadratic in x0, x2, x4.
        let quad = F2BoolPoly::from_monos(
            vec![
                F2BoolMono::from_mask(0b00101),
                F2BoolMono::from_mask(0b10000),
                F2BoolMono::one(),
            ],
            n,
        );
        let system = [lin(&[0, 1, 3], false), lin(&[1], true), quad.clone()];
        let LinearElimination::Substituted {
            system: rewritten,
            forced,
            defined,
        } = eliminate_linear_generators(&system, &mut ops)
        else {
            panic!("expected a substitution");
        };
        assert_eq!(forced, vec![(1, true)]);
        assert_eq!(defined, vec![(0, 1 << 3, true)], "x0 = x3 + 1");
        assert!(rewritten
            .iter()
            .all(|p| p.terms.iter().all(|t| t.mask & 0b11 == 0)));
        assert!(ops > 0, "the elimination is charged");
        // Every root of the rewritten system, completed through the
        // definitions, is a root of the original, and every root of the
        // original arises that way.
        let mut via: Vec<Mask> = (0..(1u64 << n))
            .filter(|pt| pt & 0b11 == 0 && rewritten.iter().all(|e| e.eval(mask_from64(*pt)) == 0))
            .map(|pt| {
                // x1 forced, x0 a placeholder its definition overwrites,
                // the free variables read from `pt`.
                let assignment: Vec<Option<bool>> = (0..n)
                    .map(|i| Some(if i == 1 { true } else { pt >> i & 1 == 1 }))
                    .collect();
                point_with_definitions(&assignment, &defined)
            })
            .collect();
        via.sort_unstable();
        via.dedup();
        let direct: Vec<Mask> = (0..(1u64 << n))
            .filter(|pt| system.iter().all(|e| e.eval(mask_from64(*pt)) == 0))
            .map(mask_from64)
            .collect();
        assert_eq!(via, direct);
    }

    /// The interleaved order is a permutation that keeps each block
    /// contiguous and puts the last summand at the highest indices, each
    /// intermediate point just below the summand it closes a link with.
    #[test]
    fn interleaved_order_puts_the_last_summand_highest() {
        let shape = |m: usize, ell: usize, n: usize| DecompositionSystem {
            equations: Vec::new(),
            n_vars: m * ell + m.saturating_sub(2) * n,
            ell,
            m,
        };
        let identity: Vec<u32> = (0..10).collect();
        assert_eq!(shape(2, 5, 7).interleaved_order(7), identity);
        // m = 3, ℓ = 2, n = 3: layout x1 x1 x2 x2 x3 x3 e e e.
        let perm = shape(3, 2, 3).interleaved_order(3);
        assert_eq!(perm, vec![0, 1, 2, 3, 7, 8, 4, 5, 6]);
        let inverse = invert_permutation(&perm);
        for v in 0..9u32 {
            assert_eq!(inverse[perm[v as usize] as usize], v);
        }
        // m = 4, ℓ = 1, n = 2: layout x1 x2 x3 x4 e1 e1 e2 e2
        // → x1 x2 e1 e1 x3 e2 e2 x4.
        assert_eq!(
            shape(4, 1, 2).interleaved_order(2),
            vec![0, 1, 4, 7, 2, 3, 5, 6]
        );
        let p = F2BoolPoly::from_monos(
            vec![F2BoolMono::from_mask(0b1_0000_0011), F2BoolMono::one()],
            9,
        );
        let q = permute_poly(&p, &perm);
        assert_eq!(permute_poly(&q, &inverse), p);
    }

    /// A chain solved in the interleaved order under the shipped policy
    /// has exactly the roots the pre-round default finds in the layout order
    /// (the inherited engine without linear elimination, which the pinned
    /// same-tree tests above tie to the from-scratch engine).
    #[test]
    fn interleaved_chain_solve_has_the_same_roots() {
        let kc = KoblitzCurve::new(0, 9).unwrap();
        let fb = crate::cryptanalysis::koblitz_index_calculus::build_frobenius_factor_base(&kc, 0)
            .unwrap();
        let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
        let basis = &fb.subspace_basis;
        let opts = SolveOptions {
            max_solutions: 1 << 12,
            node_budget: 1 << 20,
            engine: SolverEngine::InheritedF4 { max_degree: 3 },
            split_rule: SplitRule::HighestFree,
        };
        let mut roots = 0usize;
        for (m, raws) in [(3usize, vec![1u64, 23, 300]), (4, vec![1u64, 23])] {
            for raw in raws {
                let sys =
                    build_decomposition_system(basis, &fe(raw, kc.n), &kc.curve.b, m, &st).unwrap();
                let before = InheritPolicy::default();
                let (mut want, want_stats) =
                    solve_pinned(&sys.equations, sys.n_vars, &opts, before);
                assert!(!want_stats.exhausted);
                want.sort_unstable();
                roots += want.len();
                let perm = sys.interleaved_order(kc.n);
                let inverse = invert_permutation(&perm);
                let permuted: Vec<F2BoolPoly> = sys
                    .equations
                    .iter()
                    .map(|e| permute_poly(e, &perm))
                    .collect();
                for (rebuild_on_drop, support_local) in
                    [(false, false), (true, false), (false, true), (true, true)]
                {
                    let policy = InheritPolicy {
                        rebuild_on_drop,
                        linear_elimination: true,
                        support_local,
                    };
                    let (got, stats) = solve_pinned(&permuted, sys.n_vars, &opts, policy);
                    assert!(!stats.exhausted);
                    let mut got: Vec<Mask> =
                        got.into_iter().map(|r| permute_mask(r, &inverse)).collect();
                    got.sort_unstable();
                    assert_eq!(got, want, "m={m} x_R={raw} {policy:?}: roots differ");
                    assert!(
                        got.iter()
                            .all(|&r| sys.equations.iter().all(|e| e.eval(r) == 0)),
                        "m={m} x_R={raw}: a returned point is not a root"
                    );
                }
            }
        }
        assert!(roots > 0, "no system had a root; the comparison is vacuous");
    }

    /// A parallel split returns the sequential solve's roots in the same
    /// order, stops at the same accepted root, and credits its workers'
    /// counted work to the calling thread.
    #[test]
    fn parallel_split_returns_the_sequential_roots_in_order() {
        let kc = KoblitzCurve::new(0, 9).unwrap();
        let fb = crate::cryptanalysis::koblitz_index_calculus::build_frobenius_factor_base(&kc, 0)
            .unwrap();
        let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
        let opts = SolveOptions {
            max_solutions: 1 << 12,
            node_budget: 1 << 20,
            engine: SolverEngine::InheritedF4 { max_degree: 3 },
            split_rule: SplitRule::HighestFree,
        }
        .resolve();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let mut roots = 0usize;
        pool.install(|| {
            for raw in [1u64, 23, 300, 77] {
                let sys = build_decomposition_system(
                    &fb.subspace_basis,
                    &fe(raw, kc.n),
                    &kc.curve.b,
                    3,
                    &st,
                )
                .unwrap();
                let policy = InheritPolicy::resolve(opts.engine);
                set_parallel_depth(Some(0));
                let (want, _) =
                    solve_with_policy(&sys.equations, sys.n_vars, &opts, policy, |_| false);
                roots += want.len();
                for depth in [1, 2, 3] {
                    set_parallel_depth(Some(depth));
                    let before = f4_word_ops_thread();
                    let (got, stats) =
                        solve_with_policy(&sys.equations, sys.n_vars, &opts, policy, |_| false);
                    assert!(!stats.exhausted);
                    assert_eq!(
                        got, want,
                        "x_R={raw} depth={depth}: roots or their order differ"
                    );
                    assert!(f4_word_ops_thread() > before, "workers' work not credited");
                    if want.len() >= 2 {
                        // Stop at the second root, as the sequential solve does.
                        let target = want[1];
                        let (stopped, _) =
                            solve_with_policy(&sys.equations, sys.n_vars, &opts, policy, |r| {
                                r == target
                            });
                        assert_eq!(stopped, want[..2].to_vec(), "x_R={raw} depth={depth}");
                    }
                }
                set_parallel_depth(None);
            }
        });
        assert!(roots > 0, "no system had a root; the comparison is vacuous");
    }

    /// Support-local multipliers build exactly the occurring-variable rows
    /// when every generator spans every variable, and otherwise a subset
    /// of them: every support-local row is a row of the occurring-variable
    /// Macaulay matrix.
    #[test]
    fn support_local_rows_are_occurring_rows() {
        let kc = KoblitzCurve::new(0, 9).unwrap();
        let fb = crate::cryptanalysis::koblitz_index_calculus::build_frobenius_factor_base(&kc, 0)
            .unwrap();
        let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
        let basis = &fb.subspace_basis;
        for (m, raw) in [(2usize, 23u64), (3, 23), (3, 300), (4, 1)] {
            let sys =
                build_decomposition_system(basis, &fe(raw, kc.n), &kc.curve.b, m, &st).unwrap();
            let occurring = occurring_vars(&sys.equations);
            let rows = |support_local: bool| -> std::collections::BTreeSet<Vec<Mask>> {
                let (columns, matrix) = if support_local {
                    build_inherited_macaulay_support_local(
                        &sys.equations,
                        sys.n_vars,
                        3,
                        occurring,
                        false,
                    )
                } else {
                    build_inherited_macaulay(&sys.equations, sys.n_vars, 3, occurring, false)
                }
                .unwrap();
                matrix
                    .iter()
                    .map(|row| {
                        (0..columns.len())
                            .filter(|&c| row[c / 64] >> (c % 64) & 1 == 1)
                            .map(|c| columns[c])
                            .collect()
                    })
                    .collect()
            };
            let (local, full) = (rows(true), rows(false));
            assert!(
                local.is_subset(&full),
                "m={m}: a support-local row is not a Macaulay row"
            );
            if m == 2 {
                assert_eq!(local, full, "m=2: every generator spans every variable");
            } else {
                assert!(local.len() < full.len(), "m={m}: nothing was left out");
            }
        }
    }

    /// An unsatisfiable system is rejected by the basis, not by search.
    #[test]
    fn infeasible_system_is_closed_by_the_basis() {
        let n_vars = 4;
        // v0 = 0, v0 = 1 — contradictory.
        let p = F2BoolPoly::from_monos(vec![F2BoolMono::var(0)], n_vars);
        let q = F2BoolPoly::from_monos(vec![F2BoolMono::var(0), F2BoolMono::one()], n_vars);
        let (sols, stats) = solve_boolean_system(&[p, q], n_vars, &SolveOptions::default());
        assert!(sols.is_empty());
        assert_eq!(stats.infeasible_branches, 1);
        // The algebra settled it; no splitting happened.
        assert_eq!(stats.splits, 0);
    }

    /// `FieldStructure` really is the multiplication table of the field.
    #[test]
    fn structure_constants_match_the_curve_field() {
        let curve = BinaryCurve::test_curve_f256();
        let st = FieldStructure::new(curve.m, &curve.irreducible);
        for i in 0..curve.m {
            for j in 0..curve.m {
                let zi = F2mElement::from_bit_positions(&[i], curve.m);
                let zj = F2mElement::from_bit_positions(&[j], curve.m);
                let want = zi.mul(&zj, &curve.irreducible);
                assert_eq!(st.reduced[i as usize][j as usize], want.raw_bits()[0]);
            }
        }
    }

    /// A splitting rule may change how fast the search closes, never
    /// what it finds: on random Boolean systems all three rules return
    /// the same solution set, and it is the true one.
    #[test]
    fn every_split_rule_finds_exactly_the_solutions() {
        use crate::cryptanalysis::pq_groebner_f2::{F2BoolMono, F2BoolPoly};
        let mut seed = 0x9E3779B97F4A7C15u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for case in 0..12 {
            let n_vars = 6 + (case % 3);
            let n_eqs = 3 + (case % 4);
            let equations: Vec<F2BoolPoly> = (0..n_eqs)
                .map(|_| {
                    let terms: Vec<F2BoolMono> = (0..4)
                        .map(|_| {
                            let r = next();
                            // A degree-≤2 monomial over the first n_vars.
                            let a = (r % n_vars as u64) as u32;
                            let b = ((r >> 8) % n_vars as u64) as u32;
                            if (r >> 16) & 1 == 0 {
                                F2BoolMono::var(a)
                            } else {
                                F2BoolMono {
                                    mask: mask_from64((1u64 << a) | (1u64 << b)),
                                }
                            }
                        })
                        .collect();
                    F2BoolPoly::from_monos(terms, n_vars)
                })
                .collect();

            // Truth by enumeration.
            let mut truth: Vec<u64> = Vec::new();
            for pt in 0u64..(1u64 << n_vars) {
                if equations.iter().all(|e| e.eval(mask_from64(pt)) == 0) {
                    truth.push(pt);
                }
            }

            for (rule, engine) in [
                (
                    SplitRule::LowestFree,
                    SolverEngine::MatrixF4 { max_degree: 3 },
                ),
                (
                    SplitRule::MostFrequent,
                    SolverEngine::MatrixF4 { max_degree: 3 },
                ),
                (
                    SplitRule::MinTermWeight,
                    SolverEngine::MatrixF4 { max_degree: 3 },
                ),
                (
                    SplitRule::HighestFree,
                    SolverEngine::MatrixF4 { max_degree: 3 },
                ),
                (
                    SplitRule::HighestFree,
                    SolverEngine::InheritedF4 { max_degree: 3 },
                ),
                (
                    SplitRule::LowestFree,
                    SolverEngine::Closure { max_degree: 3 },
                ),
                (
                    SplitRule::HighestFree,
                    SolverEngine::Closure { max_degree: 4 },
                ),
            ] {
                let opts = SolveOptions {
                    engine,
                    max_solutions: usize::MAX,
                    node_budget: 100_000,
                    split_rule: rule,
                };
                let (mut got, stats) = solve_boolean_system(&equations, n_vars, &opts);
                got.sort_unstable();
                got.dedup();
                assert!(
                    !stats.exhausted,
                    "case {case} rule {rule:?} ran out of budget"
                );
                assert_eq!(
                    masks_low64(&got),
                    truth,
                    "case {case} rule {rule:?} disagrees with enumeration"
                );
            }
        }
    }

    // ── Solving degree ─────────────────────────────────────────────

    /// Evaluate a boolean polynomial at the assignment packed in `a`.
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn eval_f2(p: &F2BoolPoly, a: u64) -> bool {
        p.terms
            .iter()
            .fold(false, |acc, t| acc ^ (t.mask & mask_from64(a) == t.mask))
    }

    /// Brute-force solution count over the cube — deliberately
    /// independent of every Macaulay code path.
    fn brute_force_solutions(polys: &[F2BoolPoly], n_vars: usize) -> usize {
        (0u64..1 << n_vars)
            .filter(|&a| polys.iter().all(|p| !eval_f2(p, a)))
            .count()
    }

    #[test]
    fn solving_degree_pins_a_linear_system() {
        let n = 3;
        let polys = vec![
            F2BoolPoly::from_monos(vec![F2BoolMono::var(0), F2BoolMono::one()], n),
            F2BoolPoly::from_monos(vec![F2BoolMono::var(1)], n),
            F2BoolPoly::from_monos(vec![F2BoolMono::var(2), F2BoolMono::one()], n),
        ];
        let (d, profs) = solving_degree(&polys, n, 4);
        assert_eq!(d, Some(1), "a linear system resolves at degree 1");
        let last = profs.last().unwrap();
        assert_eq!(last.vars_determined, 3);
        assert!(!last.refuted);
    }

    #[test]
    fn solving_degree_detects_refutation() {
        let n = 2;
        let polys = vec![
            F2BoolPoly::from_monos(vec![F2BoolMono::var(0)], n),
            F2BoolPoly::from_monos(vec![F2BoolMono::var(0), F2BoolMono::one()], n),
        ];
        let (d, profs) = solving_degree(&polys, n, 3);
        assert_eq!(d, Some(1));
        assert!(profs.last().unwrap().refuted, "x0 = 0 and x0 = 1 is 1 = 0");
        assert_eq!(brute_force_solutions(&polys, n), 0);
    }

    /// The soundness gate: whatever `solving_degree` claims has to
    /// agree with an exhaustive count over the cube.
    ///
    /// Two directions, both checkable without trusting the Macaulay
    /// path: a reported refutation means zero solutions; a reported
    /// resolution-by-pinning means at most one; and a system with two
    /// or more solutions must never be reported as resolved at any
    /// degree.
    #[test]
    fn solving_degree_agrees_with_brute_force() {
        let mut rng = StdRng::seed_from_u64(0xD_E6_5EED);
        let n_vars = 8usize;
        let mut resolved = 0usize;
        let mut multi = 0usize;
        for _ in 0..200 {
            let n_eqs = 2 + (rng.gen::<usize>() % 8);
            let polys: Vec<F2BoolPoly> = (0..n_eqs)
                .map(|_| {
                    let n_terms = 1 + rng.gen::<usize>() % 4;
                    let monos: Vec<F2BoolMono> = (0..n_terms)
                        .map(|_| {
                            // degree ≤ 3 monomial over `n_vars`
                            let mut mask = 0u64;
                            for _ in 0..(rng.gen::<u32>() % 4) {
                                mask |= 1u64 << (rng.gen::<u32>() % n_vars as u32);
                            }
                            F2BoolMono::from_mask(mask_from64(mask))
                        })
                        .collect();
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .collect();

            let truth = brute_force_solutions(&polys, n_vars);
            // A variable that never occurs is free, so it doubles the
            // cube count without making the system any less resolved.
            let free = n_vars - occurring_vars(&polys).count_ones() as usize;
            let unique = 1usize << free;
            let deg = system_degree(&polys);
            let (d, profs) = solving_degree(&polys, n_vars, n_vars as u32);
            assert!(
                profs.iter().all(|p| p.degree >= deg),
                "no profile may be built below the system degree"
            );

            match d {
                Some(_) => {
                    resolved += 1;
                    let p = profs.last().unwrap();
                    if p.refuted {
                        assert_eq!(truth, 0, "refutation claimed but {truth} solutions exist");
                    } else {
                        assert!(
                            truth <= unique,
                            "every occurring variable pinned, so at most \
                             {unique} solutions may exist, but {truth} do"
                        );
                    }
                }
                None => {
                    multi += 1;
                }
            }
            if truth > unique {
                assert!(
                    d.is_none(),
                    "{truth} solutions over {free} free variables must not \
                     be reported as resolved"
                );
            }
        }
        assert!(resolved > 0, "the sample must contain resolved systems");
        assert!(multi > 0, "and unresolved ones, or it proves nothing");
    }

    /// A variable that never occurs is free, not unsolvable: it must be
    /// excluded from the pinning target rather than blocking it.
    #[test]
    fn solving_degree_ignores_variables_that_never_occur() {
        let n = 5;
        let polys = vec![
            F2BoolPoly::from_monos(vec![F2BoolMono::var(0), F2BoolMono::one()], n),
            F2BoolPoly::from_monos(vec![F2BoolMono::var(1)], n),
        ];
        let (d, profs) = solving_degree(&polys, n, 3);
        assert_eq!(d, Some(1));
        let p = profs.last().unwrap();
        assert_eq!(p.vars_occurring, 2, "only x0 and x1 appear");
        assert_eq!(p.vars_determined, 2);
    }

    /// The sparse path must answer **exactly** what the dense path
    /// answers.
    ///
    /// This is the entire safety argument for
    /// [`solving_profile_sparse`]: it is an optimisation, not a second
    /// opinion, so any disagreement is a bug rather than a data point.
    /// Rank, refutation, pinned-variable count and the resolve verdict
    /// are all compared, over systems drawn to span every interesting
    /// case — refuted, uniquely solved, and underdetermined.
    #[test]
    fn solving_profile_agrees_with_sparse() {
        let mut rng = StdRng::seed_from_u64(0x5A11_0C17);
        let n_vars = 9usize;
        let mut compared = 0usize;
        let mut refutations = 0usize;
        let mut pinnings = 0usize;

        for _ in 0..150 {
            let n_eqs = 2 + rng.gen::<usize>() % 10;
            let polys: Vec<F2BoolPoly> = (0..n_eqs)
                .map(|_| {
                    let n_terms = 1 + rng.gen::<usize>() % 4;
                    let monos: Vec<F2BoolMono> = (0..n_terms)
                        .map(|_| {
                            let mut mask = 0u64;
                            for _ in 0..(rng.gen::<u32>() % 4) {
                                mask |= 1u64 << (rng.gen::<u32>() % n_vars as u32);
                            }
                            F2BoolMono::from_mask(mask_from64(mask))
                        })
                        .collect();
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .collect();

            for d in system_degree(&polys).max(1)..=5 {
                let dense = solving_profile(&polys, n_vars, d);
                let sparse = solving_profile_sparse(&polys, n_vars, d);
                match (dense, sparse) {
                    (Some(a), Some(b)) => {
                        assert_eq!(a.rank, b.rank, "rank at degree {d}");
                        assert_eq!(a.refuted, b.refuted, "refutation at degree {d}");
                        assert_eq!(
                            a.vars_determined, b.vars_determined,
                            "pinned variables at degree {d}"
                        );
                        assert_eq!(a.vars_occurring, b.vars_occurring);
                        assert_eq!(a.resolves(), b.resolves(), "verdict at degree {d}");
                        compared += 1;
                        refutations += usize::from(a.refuted);
                        pinnings += usize::from(!a.refuted && a.vars_determined > 0);
                    }
                    (None, None) => {}
                    (a, b) => panic!("paths disagree on availability at degree {d}: {a:?} / {b:?}"),
                }
            }
        }

        assert!(compared > 100, "the comparison must actually run");
        assert!(refutations > 0, "and must cover refuted systems");
        assert!(pinnings > 0, "and systems that pin variables");
    }

    /// `xor_sorted` is addition over `F_2`: shared indices cancel.
    #[test]
    fn sparse_row_addition_cancels_shared_indices() {
        use crate::cryptanalysis::sparse_macaulay::xor_sorted;
        assert_eq!(xor_sorted(&[1, 3, 5], &[3, 4]), vec![1, 4, 5]);
        assert_eq!(xor_sorted(&[2, 7], &[2, 7]), Vec::<u32>::new());
        assert_eq!(xor_sorted(&[], &[9]), vec![9]);
    }

    /// The boundary the elimination targets really does separate the
    /// degree-≤1 monomials into a suffix.  If monomial order ever stops
    /// being degree-first, the sparse path's central equivalence —
    /// leading index past the boundary implies a linear consequence —
    /// silently breaks, and it would break in the direction of reporting
    /// spurious resolutions.
    #[test]
    fn low_columns_are_a_suffix_in_monomial_order() {
        use crate::cryptanalysis::sparse_macaulay::low_column_start;
        let n = 6;
        let polys = vec![
            F2BoolPoly::from_monos(
                vec![
                    F2BoolMono::from_mask(0b000111),
                    F2BoolMono::var(2),
                    F2BoolMono::one(),
                ],
                n,
            ),
            F2BoolPoly::from_monos(vec![F2BoolMono::from_mask(0b011000), F2BoolMono::var(0)], n),
        ];
        let (cols, _) = build_macaulay_sparse(&polys, n, 4).unwrap();
        let start = low_column_start(&cols);
        for (i, m) in cols.iter().enumerate() {
            if i < start {
                assert!(m.count_ones() >= 2, "column {i} before the boundary is low");
            } else {
                assert!(m.count_ones() <= 1, "column {i} after the boundary is high");
            }
        }
    }

    /// The sparse rank must equal the dense rank, degree by degree.
    ///
    /// `first_fall_degree` is decided by comparing rank against rows and
    /// cols, so a rank that is off by one moves the reported fall degree
    /// and silently changes a headline number.
    #[test]
    fn macaulay_profile_agrees_with_sparse() {
        let mut rng = StdRng::seed_from_u64(0xFA11_5EED);
        let n_vars = 9usize;
        let mut compared = 0usize;
        for _ in 0..120 {
            let n_eqs = 2 + rng.gen::<usize>() % 8;
            let polys: Vec<F2BoolPoly> = (0..n_eqs)
                .map(|_| {
                    let n_terms = 1 + rng.gen::<usize>() % 4;
                    let monos: Vec<F2BoolMono> = (0..n_terms)
                        .map(|_| {
                            let mut mask = 0u64;
                            for _ in 0..(rng.gen::<u32>() % 4) {
                                mask |= 1u64 << (rng.gen::<u32>() % n_vars as u32);
                            }
                            F2BoolMono::from_mask(mask_from64(mask))
                        })
                        .collect();
                    F2BoolPoly::from_monos(monos, n_vars)
                })
                .collect();
            for d in 2..=5u32 {
                match (
                    macaulay_profile(&polys, n_vars, d),
                    macaulay_profile_sparse(&polys, n_vars, d),
                ) {
                    (Some(a), Some(b)) => {
                        assert_eq!(a.rows, b.rows, "rows at degree {d}");
                        assert_eq!(a.cols, b.cols, "cols at degree {d}");
                        assert_eq!(a.rank, b.rank, "rank at degree {d}");
                        compared += 1;
                    }
                    (None, None) => {}
                    (a, b) => panic!("availability differs at degree {d}: {a:?} / {b:?}"),
                }
            }
        }
        assert!(compared > 100, "the comparison must actually run");
    }

    #[test]
    fn degree_reporting_duplicate_rows_can_trigger_rank_proxy() {
        // xy + x has roots (0,0), (0,1), (1,1), and is already a
        // principal Boolean relation. Duplicating it adds no information.
        let p = F2BoolPoly::from_monos(vec![F2BoolMono::from_mask(3), F2BoolMono::var(0)], 2);
        let (single, _) = first_fall_degree(std::slice::from_ref(&p), 2, 2);
        let (duplicate, _) = first_fall_degree(&[p.clone(), p], 2, 2);
        assert_eq!(single, None);
        assert_eq!(duplicate, Some(2));
    }

    #[test]
    fn degree_reporting_multiple_roots_need_not_pin() {
        let p = F2BoolPoly::from_monos(vec![F2BoolMono::from_mask(3)], 2);
        // <xy> is a complete Boolean basis with three roots, but neither
        // variable is pinned. An unresolved diagnostic is expected.
        let (degree, profiles) = solving_degree(&[p], 2, 3);
        assert_eq!(degree, None);
        assert!(profiles
            .iter()
            .all(|p| !p.refuted && p.vars_determined == 0));
    }
}

/// The support-based arithmetic against verbatim copies of the routines it
/// replaced (994784af): the comparator merge of `F2BoolPoly::add`, the
/// pairwise `SymElement::mul`, the coordinate `S₃` and the template's chain
/// of additions.  The copies share no code with the new paths, so a
/// mismatch cannot cancel out; the inputs reach what the other tests do
/// not: monomials past the 57 variables a packed key covers inside a
/// product, `n` of 1, 2, 63 and 64, tables that are not a field's, and
/// operands on either side of [`DENSE_MUL_PAIRS`].
#[cfg(test)]
mod reference_equivalence_tests {
    use super::*;
    use crate::cryptanalysis::koblitz_index_calculus::{
        build_frobenius_factor_base, find_irreducible, KoblitzCurve,
    };
    use crate::cryptanalysis::polynomial_reuse::DecompositionTemplate;
    #[allow(unused_imports)]
    use crate::cryptanalysis::pq_groebner_f2::{
        bit, low_bits, mask_from64, mask_low64, masks_low64, Mask, MASK_BITS,
    };
    use std::cmp::Ordering;

    fn old_add(p: &F2BoolPoly, q: &F2BoolPoly) -> F2BoolPoly {
        let mut i = 0;
        let mut j = 0;
        let mut out: Vec<F2BoolMono> = Vec::with_capacity(p.terms.len() + q.terms.len());
        while i < p.terms.len() && j < q.terms.len() {
            match cmp_mono(p.terms[i], q.terms[j]) {
                Ordering::Greater => {
                    out.push(p.terms[i]);
                    i += 1;
                }
                Ordering::Less => {
                    out.push(q.terms[j]);
                    j += 1;
                }
                Ordering::Equal => {
                    i += 1;
                    j += 1;
                }
            }
        }
        out.extend(p.terms[i..].iter().copied());
        out.extend(q.terms[j..].iter().copied());
        F2BoolPoly {
            terms: out,
            n_vars: p.n_vars,
        }
    }

    fn old_poly_mul(p: &F2BoolPoly, q: &F2BoolPoly) -> F2BoolPoly {
        if p.is_zero() || q.is_zero() {
            return F2BoolPoly::zero(p.n_vars);
        }
        let (p, q) = if p.terms.len() <= q.terms.len() {
            (p, q)
        } else {
            (q, p)
        };
        let mut acc = F2BoolPoly::zero(p.n_vars);
        for m in &q.terms {
            acc = old_add(&acc, &p.mul_mono(*m));
        }
        acc
    }

    fn old_sym_add(a: &SymElement, b: &SymElement) -> SymElement {
        SymElement {
            coords: a
                .coords
                .iter()
                .zip(&b.coords)
                .map(|(p, q)| old_add(p, q))
                .collect(),
        }
    }

    fn old_mul(a: &SymElement, b: &SymElement, st: &FieldStructure) -> SymElement {
        let n = st.n as usize;
        let n_vars = a.coords[0].n_vars;
        let mut prod = vec![vec![F2BoolPoly::zero(n_vars); n]; n];
        for i in 0..n {
            if a.coords[i].is_zero() {
                continue;
            }
            for j in 0..n {
                if b.coords[j].is_zero() {
                    continue;
                }
                prod[i][j] = old_poly_mul(&a.coords[i], &b.coords[j]);
            }
        }
        let mut coords = vec![F2BoolPoly::zero(n_vars); n];
        for i in 0..n {
            for j in 0..n {
                if prod[i][j].is_zero() {
                    continue;
                }
                let red = st.reduced[i][j];
                for (k, coord) in coords.iter_mut().enumerate() {
                    if (red >> k) & 1 == 1 {
                        *coord = old_add(coord, &prod[i][j]);
                    }
                }
            }
        }
        SymElement { coords }
    }

    fn old_square(a: &SymElement, st: &FieldStructure) -> SymElement {
        let n = st.n as usize;
        let n_vars = a.coords[0].n_vars;
        let mut coords = vec![F2BoolPoly::zero(n_vars); n];
        for (k, c) in a.coords.iter().enumerate() {
            if c.is_zero() {
                continue;
            }
            let sq = st.squares[k];
            for (t, coord) in coords.iter_mut().enumerate() {
                if (sq >> t) & 1 == 1 {
                    *coord = old_add(coord, c);
                }
            }
        }
        SymElement { coords }
    }

    fn old_s3(
        x1: &SymElement,
        x2: &SymElement,
        x3: &SymElement,
        b: &F2mElement,
        st: &FieldStructure,
    ) -> Vec<F2BoolPoly> {
        let n_vars = x1.coords[0].n_vars;
        let sum_sq = old_square(&old_sym_add(x1, x2), st);
        let x3_sq = old_square(x3, st);
        let prod = old_mul(x1, x2, st);
        let mut acc = old_mul(&sum_sq, &x3_sq, st);
        acc = old_sym_add(&acc, &old_mul(&prod, x3, st));
        acc = old_sym_add(&acc, &old_square(&prod, st));
        acc = old_sym_add(&acc, &SymElement::constant(b, st.n, n_vars));
        acc.coords
    }

    type OldTemplate = (Vec<F2BoolPoly>, Vec<F2BoolPoly>, Vec<Vec<F2BoolPoly>>);

    /// `DecompositionTemplate::build` of 994784af, on the old arithmetic.
    fn old_build(
        basis: &[F2mElement],
        b: &F2mElement,
        m: usize,
        st: &FieldStructure,
    ) -> OldTemplate {
        let n = st.n;
        let ell = basis.len();
        let n_vars = m * ell + (m - 2) * n as usize;
        let xs: Vec<_> = (0..m)
            .map(|i| SymElement::from_subspace_vars(basis, i * ell, n, n_vars))
            .collect();
        let inter: Vec<_> = (0..m - 2)
            .map(|i| SymElement::from_free_vars(m * ell + i * n as usize, n, n_vars))
            .collect();
        let mut prefix = Vec::new();
        let (x, y) = if m == 2 {
            (&xs[0], &xs[1])
        } else {
            prefix.extend(old_s3(&xs[0], &xs[1], &inter[0], b, st));
            for i in 0..m - 3 {
                prefix.extend(old_s3(&inter[i], &xs[i + 2], &inter[i + 1], b, st));
            }
            (&inter[m - 3], &xs[m - 1])
        };
        let a = old_square(&old_sym_add(x, y), st);
        let c = old_mul(x, y, st);
        let constant = old_sym_add(&old_square(&c, st), &SymElement::constant(b, n, n_vars)).coords;
        let coefficients = (0..n)
            .map(|k| {
                let bit = SymElement::constant(&F2mElement::from_bit_positions(&[k], n), n, n_vars);
                old_sym_add(
                    &old_mul(&a, &old_square(&bit, st), st),
                    &old_mul(&c, &bit, st),
                )
                .coords
            })
            .collect();
        (prefix, constant, coefficients)
    }

    fn rng(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed;
        move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        }
    }

    /// Boundary masks: the constant, the top of the packed-key span and
    /// just past it, the top variable, and the full word.
    const EDGE_MASKS: [u64; 8] = [
        0,
        1,
        (1 << 56) | 1,
        (1 << 57) - 1,
        1 << 57,
        1 << 63,
        u64::MAX,
        u64::MAX >> 1,
    ];

    #[test]
    fn add_matches_the_old_merge_on_boundary_masks() {
        let mut next = rng(0xadd0_0000_0000_0001);
        for trial in 0..4_000 {
            let mut list = |len: u64| -> Vec<F2BoolMono> {
                (0..len)
                    .map(|_| {
                        let r = next();
                        F2BoolMono::from_mask(mask_from64(match r % 4 {
                            0 => EDGE_MASKS[(r >> 8) as usize % EDGE_MASKS.len()],
                            1 => next(),
                            2 => next() & next() & 0xff,
                            _ => next() | (1 << 60),
                        }))
                    })
                    .collect()
            };
            let (la, lb) = (
                [0, 1, 2, 7, 64, 200][trial % 6],
                [0, 1, 3, 65][trial / 6 % 4],
            );
            let (s, t) = (list(la), list(lb));
            // The raw pair differs from the canonical one in term order
            // only: `add` asserts equal widths in debug builds, as it did.
            for (p, q) in [
                (
                    F2BoolPoly::from_monos(s.clone(), 64),
                    F2BoolPoly::from_monos(t.clone(), 64),
                ),
                (
                    F2BoolPoly {
                        terms: s.clone(),
                        n_vars: 64,
                    },
                    F2BoolPoly {
                        terms: t.clone(),
                        n_vars: 64,
                    },
                ),
            ] {
                assert_eq!(p.add(&q), old_add(&p, &q));
                assert_eq!(q.add(&p), old_add(&q, &p));
                assert_eq!(p.add(&p), old_add(&p, &p));
            }
        }
    }

    /// A random structure table: `M` and squaring are defined by the
    /// table, whatever it holds, so old and new must agree on any.
    fn random_table(n: u32, next: &mut impl FnMut() -> u64) -> FieldStructure {
        let reach = if n == 64 { u64::MAX } else { (1u64 << n) - 1 };
        // high junk bits above `n` must be ignored by both
        let junk = |v: u64| if n == 64 { v } else { v | (v << n) };
        FieldStructure {
            n,
            reduced: (0..n)
                .map(|_| (0..n).map(|_| junk(next() & next() & reach)).collect())
                .collect(),
            squares: (0..n).map(|_| junk(next() & next() & reach)).collect(),
        }
    }

    fn random_element(
        n: u32,
        n_vars: usize,
        density: u64,
        raw: bool,
        next: &mut impl FnMut() -> u64,
    ) -> SymElement {
        let span = if n_vars >= 64 {
            u64::MAX
        } else {
            (1u64 << n_vars) - 1
        };
        // a few shared monomials so that coordinates repeat them
        let pool: Vec<u64> = (0..1 + density * 2)
            .map(|_| next() & next() & span)
            .collect();
        let coords = (0..n)
            .map(|_| {
                let terms: Vec<F2BoolMono> = (0..next() % (1 + density))
                    .map(|_| {
                        F2BoolMono::from_mask(if next().is_multiple_of(2) {
                            mask_from64(pool[(next() % pool.len() as u64) as usize])
                        } else {
                            mask_from64(next() & next() & span)
                        })
                    })
                    .collect();
                if raw {
                    F2BoolPoly { terms, n_vars }
                } else {
                    F2BoolPoly::from_monos(terms, n_vars)
                }
            })
            .collect();
        SymElement { coords }
    }

    #[test]
    fn mul_and_s3_match_the_old_code_on_any_table_and_width() {
        let mut next = rng(0x5e3a_0000_0000_0002);
        let mut dense_s3 = 0;
        for trial in 0..600u64 {
            let n = [1u32, 2, 3, 4, 5, 7, 8, 13, 31, 63, 64][(trial % 11) as usize];
            let st = if trial % 2 == 0 {
                random_table(n, &mut next)
            } else {
                match n {
                    64 => FieldStructure::new(
                        64,
                        &IrreduciblePoly {
                            degree: 64,
                            low_terms: vec![0, 1, 3, 4],
                        },
                    ),
                    63 => FieldStructure::new(
                        63,
                        &IrreduciblePoly {
                            degree: 63,
                            low_terms: vec![0, 1],
                        },
                    ),
                    1 => random_table(1, &mut next),
                    _ => FieldStructure::new(n, &find_irreducible(n).unwrap()),
                }
            };
            // widths on both sides of the 57-variable packed key
            let n_vars = [3usize, 20, 56, 57, 58, 64][(trial / 11 % 6) as usize];
            let density = if n >= 31 { next() % 3 } else { next() % 7 };
            let a = random_element(n, n_vars, density, false, &mut next);
            let b = random_element(n, n_vars, density, false, &mut next);
            let c = random_element(n, n_vars, density, false, &mut next);
            assert_eq!(
                a.mul(&b, &st).coords,
                old_mul(&a, &b, &st).coords,
                "trial {trial}"
            );
            assert_eq!(a.mul(&a, &st).coords, old_mul(&a, &a, &st).coords);
            // coordinates past `n` are ignored by both
            let mut long = b.clone();
            long.coords.push(F2BoolPoly::one(n_vars));
            assert_eq!(a.mul(&long, &st).coords, old_mul(&a, &long, &st).coords);
            // raw lists
            let raw = random_element(n, n_vars, density, true, &mut next);
            assert_eq!(raw.mul(&b, &st).coords, old_mul(&raw, &b, &st).coords);
            assert_eq!(b.mul(&raw, &st).coords, old_mul(&b, &raw, &st).coords);
            if n <= 13 || density <= 1 {
                let bf = F2mElement::from_biguint(
                    &num_bigint::BigUint::from(next() & ((1u64 << n.min(63)) - 1)),
                    n,
                );
                let x3 = if trial % 3 == 0 {
                    SymElement::constant(&bf, n, n_vars)
                } else {
                    c
                };
                let expected = old_s3(&a, &b, &x3, &bf, &st);
                if sym_semaev_s3_by_field_sums(&a, &b, &x3, &bf, &st, DENSE_MUL_PAIRS).is_some() {
                    dense_s3 += 1;
                }
                assert_eq!(
                    sym_semaev_s3(&a, &b, &x3, &bf, &st),
                    expected,
                    "s3 trial {trial}"
                );
                assert_eq!(
                    sym_semaev_s3(&a, &raw, &x3, &bf, &st),
                    old_s3(&a, &raw, &x3, &bf, &st)
                );
            }
        }
        assert!(dense_s3 > 200, "{dense_s3}");
    }

    /// Products on either side of the pair bound, where `mul` switches
    /// between the support sums and the pairwise sums.
    #[test]
    fn mul_matches_the_old_code_across_the_pair_bound() {
        let n = 16u32;
        let st = FieldStructure::new(n, &find_irreducible(n).unwrap());
        let n_vars = 40;
        for support in [255usize, 256, 257] {
            // `support` distinct monomials, each in a random half of the
            // coordinates, so the support has exactly that many
            let mut next = rng(0xb0_0000 + support as u64);
            let element = |next: &mut dyn FnMut() -> u64| {
                let masks: Vec<u64> = (0..support as u64)
                    .map(|k| (k << 20) | (1 << (k % 20)))
                    .collect();
                let mut coords = vec![Vec::new(); n as usize];
                for &u in &masks {
                    let mut spread = next() & 0xffff;
                    if spread == 0 {
                        spread = 1;
                    }
                    for (k, coord) in coords.iter_mut().enumerate() {
                        if spread >> k & 1 == 1 {
                            coord.push(F2BoolMono::from_mask(mask_from64(u)));
                        }
                    }
                }
                SymElement {
                    coords: coords
                        .into_iter()
                        .map(|ms| F2BoolPoly::from_monos(ms, n_vars))
                        .collect(),
                }
            };
            let a = element(&mut next);
            let b = element(&mut next);
            assert_eq!(
                a.mul_dense(&b, &st, DENSE_MUL_PAIRS).is_some(),
                support * support <= DENSE_MUL_PAIRS
            );
            assert_eq!(
                a.mul(&b, &st).coords,
                old_mul(&a, &b, &st).coords,
                "support {support}"
            );
        }
    }

    /// Bounds just wide enough for the pairs, so that the rows of the
    /// second operand, `n` words a monomial, are tabulated a block at a
    /// time (one monomial a block at the tightest).
    #[test]
    fn mul_matches_the_old_code_with_rows_in_blocks() {
        let mut next = rng(0xb10c_0000_0000_0005);
        let mut blocked = 0;
        for trial in 0..300u64 {
            let n = [3u32, 7, 13, 31, 64][(trial % 5) as usize];
            let st = random_table(n, &mut next);
            let n_vars = [20usize, 58][(trial / 5 % 2) as usize];
            let a = if trial % 3 == 0 {
                let bits = next() & coordinate_bits(&st);
                SymElement::constant(
                    &F2mElement::from_biguint(&num_bigint::BigUint::from(bits), n),
                    n,
                    n_vars,
                )
            } else {
                random_element(n, n_vars, next() % 4, false, &mut next)
            };
            let b = random_element(n, n_vars, 2 + next() % 5, false, &mut next);
            let (sa, sb) = (
                FieldSum::of(&a.coords).unwrap().0.len(),
                FieldSum::of(&b.coords).unwrap().0.len(),
            );
            let expected = old_mul(&a, &b, &st).coords;
            for max_pairs in [sa * sb, sa * sb + n as usize] {
                if sb > (max_pairs / n as usize).max(1) {
                    blocked += 1;
                }
                let dense = a.mul_dense(&b, &st, max_pairs).expect("within the bound");
                assert_eq!(dense.coords, expected, "trial {trial}, bound {max_pairs}");
            }
        }
        assert!(blocked > 200, "{blocked}");
    }

    #[test]
    fn active_suffix_rref_matches_full_width_gauss_jordan() {
        fn reference(matrix: &mut [Vec<u64>], n_cols: usize) -> usize {
            let words = n_cols.div_ceil(64);
            let mut pivot_row = 0usize;
            for column in 0..n_cols {
                let (word, bit) = (column / 64, 1u64 << (column % 64));
                let Some(pivot) =
                    (pivot_row..matrix.len()).find(|&row| matrix[row][word] & bit != 0)
                else {
                    continue;
                };
                matrix.swap(pivot_row, pivot);
                let pivot_bits = matrix[pivot_row].clone();
                for row in 0..matrix.len() {
                    if row != pivot_row && matrix[row][word] & bit != 0 {
                        for index in 0..words {
                            matrix[row][index] ^= pivot_bits[index];
                        }
                    }
                }
                pivot_row += 1;
                if pivot_row == matrix.len() {
                    break;
                }
            }
            pivot_row
        }

        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut random = || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_f491_4f6c_dd1d)
        };
        for columns in [1usize, 17, 63, 64, 65, 127, 193] {
            let words = columns.div_ceil(64);
            for rows in [1usize, 2, 7, 31, 129] {
                let mut input: Vec<Vec<u64>> = (0..rows)
                    .map(|_| (0..words).map(|_| random()).collect())
                    .collect();
                if columns % 64 != 0 {
                    let mask = (1u64 << (columns % 64)) - 1;
                    input.iter_mut().for_each(|row| row[words - 1] &= mask);
                }
                let mut expected = input.clone();
                let mut suffix = input.clone();
                let mut m4ri = input;
                let rank = reference(&mut expected, columns);
                assert_eq!(rref_f2_suffix(&mut suffix, columns), rank);
                assert_eq!(suffix, expected);
                assert_eq!(rref_f2_m4ri(&mut m4ri, columns), rank);
                assert_eq!(m4ri, expected);
            }
        }
    }

    /// The splitting solver finds exactly the roots, and closes
    /// infeasible branches by Gröbner rather than by enumeration.
    /// Operands shorter than `n` (the field is public).  The old product
    /// read `b`'s coordinates only under nonzero ones of `a`, so a zero
    /// times a short operand was zero, and an `S₃` whose `x₁x₂` is such a
    /// product was defined; both still are.  Every other short product
    /// failed, and still does.
    #[test]
    fn short_operands_match_the_old_code() {
        let n = 5u32;
        let st = FieldStructure::new(n, &find_irreducible(n).unwrap());
        let n_vars = 8;
        let full = SymElement::from_free_vars(0, n, n_vars);
        let zero = SymElement::zero(n, n_vars);
        let b = F2mElement::from_biguint(&num_bigint::BigUint::from(3u32), n);
        for len in 1..n as usize {
            let short = SymElement {
                coords: full.coords[..len].to_vec(),
            };
            assert!(zero.mul_dense(&short, &st, usize::MAX).is_none());
            assert_eq!(
                zero.mul(&short, &st).coords,
                old_mul(&zero, &short, &st).coords
            );
            assert_eq!(
                zero.mul(&short, &st).coords,
                zero.mul_pairwise(&short, &st).coords
            );
            assert_eq!(
                sym_semaev_s3(&zero, &short, &full, &b, &st),
                old_s3(&zero, &short, &full, &b, &st),
                "length {len}"
            );
        }
        let short = SymElement {
            coords: full.coords[..2].to_vec(),
        };
        for (x, y) in [(&short, &full), (&full, &short), (&short, &zero)] {
            assert!(std::panic::catch_unwind(|| old_mul(x, y, &st)).is_err());
            assert!(std::panic::catch_unwind(|| x.mul(y, &st)).is_err());
        }
    }

    /// Built templates against the old build and the old chain of adds,
    /// field for field and target for target.
    #[test]
    fn templates_match_the_old_build_and_instantiation() {
        let mut next = rng(0x7e3b_0000_0000_0003);
        for (a, n, m) in [
            (0u8, 7u32, 2usize),
            (1, 9, 2),
            (0, 9, 3),
            (1, 11, 3),
            (0, 13, 2),
            (0, 7, 4),
        ] {
            let kc = KoblitzCurve::new(a, n).unwrap();
            let fb = build_frobenius_factor_base(&kc, 0).unwrap();
            let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
            let t = DecompositionTemplate::build(&fb.subspace_basis, &kc.curve.b, m, &st).unwrap();
            let (prefix, constant, coefficients) =
                old_build(&fb.subspace_basis, &kc.curve.b, m, &st);
            assert_eq!(t.prefix, prefix, "K_{a}/2^{n} m={m}");
            assert_eq!(t.constant, constant);
            assert_eq!(t.coefficients, coefficients);
            for _ in 0..200 {
                let r = next() & ((1u64 << n) - 1);
                let x_r = F2mElement::from_biguint(&num_bigint::BigUint::from(r), n);
                let mut last = constant.clone();
                for k in 0..n as usize {
                    if r & (1u64 << k) != 0 {
                        for (p, c) in last.iter_mut().zip(&coefficients[k]) {
                            *p = old_add(p, c);
                        }
                    }
                }
                let mut expected = prefix.clone();
                expected.extend(last);
                let system = t.instantiate(&x_r);
                assert_eq!(system.equations, expected, "K_{a}/2^{n} m={m} r={r}");
                assert_eq!(system.n_vars, t.n_vars);
            }
        }
    }

    /// Templates read back from arbitrary encodings against the old chain
    /// of adds: random polynomials (canonical, or raw lists in any order
    /// with repeats), masks over the whole word, `n` from 1 to 64, and
    /// shapes the bitsets do and do not cover (extra target bits, fewer
    /// bits than `n`, a bit with one coefficient too many or too few).
    /// Each is also instantiated through a clone, as the algebra cache's
    /// in-process hits hand it out.
    #[test]
    fn deserialised_templates_match_the_old_chain_on_any_fields() {
        let mut next = rng(0x7e3b_0000_0000_00a1);
        let base = {
            let st = FieldStructure::new(5, &find_irreducible(5).unwrap());
            let fe5 = |v: u64| F2mElement::from_biguint(&num_bigint::BigUint::from(v), 5);
            DecompositionTemplate::build(&[fe5(1), fe5(6)], &fe5(1), 2, &st).unwrap()
        };
        let mut shapes = [0usize; 4];
        for trial in 0..3_000u64 {
            let n = [1u32, 2, 5, 13, 23, 57, 63, 64][(trial % 8) as usize];
            let eqs = (next() % 6) as usize;
            let n_vars = [4usize, 20, 57, 58, 64][(trial / 8 % 5) as usize];
            let span = if n_vars == 64 {
                u64::MAX
            } else {
                (1u64 << n_vars) - 1
            };
            let pool: Vec<u64> = (0..1 + next() % 24)
                .map(|_| next() & next() & span)
                .collect();
            let raw = trial % 5 == 0;
            let poly = |next: &mut dyn FnMut() -> u64| -> F2BoolPoly {
                let terms: Vec<F2BoolMono> = (0..next() % 12)
                    .map(|_| {
                        F2BoolMono::from_mask(if next().is_multiple_of(4) {
                            mask_from64(next() & span)
                        } else {
                            mask_from64(pool[(next() % pool.len() as u64) as usize])
                        })
                    })
                    .collect();
                if raw && next().is_multiple_of(3) {
                    F2BoolPoly { terms, n_vars }
                } else {
                    F2BoolPoly::from_monos(terms, n_vars)
                }
            };
            let constant: Vec<F2BoolPoly> = (0..eqs).map(|_| poly(&mut next)).collect();
            // 0: n bits; 1: two extra bits; 2: fewer bits than n; 3: one
            // bit with a coefficient too many or too few
            let shape = (trial / 40 % 4) as usize;
            let bits = match shape {
                1 => n as usize + 2,
                2 => (next() % u64::from(n)) as usize,
                _ => n as usize,
            };
            let mut coefficients: Vec<Vec<F2BoolPoly>> = (0..bits)
                .map(|_| (0..eqs).map(|_| poly(&mut next)).collect())
                .collect();
            if shape == 3 {
                let k = (next() % u64::from(n)) as usize;
                if next().is_multiple_of(2) {
                    coefficients[k].pop();
                } else {
                    coefficients[k].push(poly(&mut next));
                }
            }
            shapes[shape] += 1;
            let mut v = serde_json::to_value(&base).unwrap();
            v["n"] = n.into();
            v["n_vars"] = n_vars.into();
            v["constant"] = serde_json::to_value(&constant).unwrap();
            v["coefficients"] = serde_json::to_value(&coefficients).unwrap();
            let t: DecompositionTemplate = serde_json::from_value(v).unwrap();
            assert_eq!(t.constant, constant);
            assert_eq!(t.coefficients, coefficients);
            let copy = t.clone();
            // targets whose set bits all have coefficients (the old code
            // indexed past the end otherwise, and still does)
            let reach = bits.min(n as usize);
            let low = if reach >= 64 {
                u64::MAX
            } else {
                (1u64 << reach) - 1
            };
            for r in [0, low, next() & low, next() & next() & low] {
                let mut last = constant.clone();
                for k in 0..n as usize {
                    if r & (1u64 << k) != 0 {
                        for (p, c) in last.iter_mut().zip(&coefficients[k]) {
                            *p = old_add(p, c);
                        }
                    }
                }
                let mut expected = t.prefix.clone();
                expected.extend(last);
                let x_r = F2mElement::from_biguint(&num_bigint::BigUint::from(r), 64);
                assert_eq!(
                    t.instantiate(&x_r).equations,
                    expected,
                    "trial {trial}, n {n}, shape {shape}, r {r:#x}"
                );
                assert_eq!(copy.instantiate(&x_r).equations, expected);
            }
        }
        assert!(shapes.iter().all(|&c| c > 500), "{shapes:?}");
    }

    /// Operands with coordinates past `n` on either side, and `S₃` with
    /// such an operand anywhere: the old code read the first `n` of each
    /// and ignored the rest.
    #[test]
    fn long_operands_match_the_old_code_on_either_side() {
        let mut next = rng(0x1047_0000_0000_00b2);
        for trial in 0..200u64 {
            let n = [3u32, 5, 7, 13][(trial % 4) as usize];
            let st = FieldStructure::new(n, &find_irreducible(n).unwrap());
            let n_vars = [12usize, 58][(trial / 4 % 2) as usize];
            let density = next() % 5;
            let a = random_element(n, n_vars, density, false, &mut next);
            let b = random_element(n, n_vars, density, false, &mut next);
            let c = random_element(n, n_vars, density, false, &mut next);
            let mut long = a.clone();
            for _ in 0..1 + next() % 3 {
                long.coords
                    .push(random_element(1, n_vars, 3, false, &mut next).coords[0].clone());
            }
            assert_eq!(long.mul(&b, &st).coords, old_mul(&long, &b, &st).coords);
            assert_eq!(b.mul(&long, &st).coords, old_mul(&b, &long, &st).coords);
            assert_eq!(
                long.mul(&long, &st).coords,
                old_mul(&long, &long, &st).coords
            );
            let bf = F2mElement::from_biguint(&num_bigint::BigUint::from(next() & 0x7), n);
            for (x1, x2) in [(&long, &b), (&b, &long)] {
                assert_eq!(
                    sym_semaev_s3(x1, x2, &c, &bf, &st),
                    old_s3(x1, x2, &c, &bf, &st),
                    "trial {trial}"
                );
            }
            // a long x₃ is squared whole, so the old code indexed past the
            // squaring table on any nonzero extra coordinate, and still does
            if long.coords[n as usize..].iter().all(F2BoolPoly::is_zero) {
                assert_eq!(
                    sym_semaev_s3(&b, &c, &long, &bf, &st),
                    old_s3(&b, &c, &long, &bf, &st)
                );
            } else {
                assert!(std::panic::catch_unwind(|| old_s3(&b, &c, &long, &bf, &st)).is_err());
                assert!(
                    std::panic::catch_unwind(|| sym_semaev_s3(&b, &c, &long, &bf, &st)).is_err()
                );
            }
        }
    }
}

/// Collected on the calling thread while [`set_refutation_degree_trace`] is
/// on; read and cleared with [`refutation_degree_trace_take`].  Every field
/// counts nodes (attempts, for `root_first_refutation_degree`) and is
/// exact.  The `*_first_degree` fields are a diagnostic the trace pays for:
/// at every inherited-engine reduction the node's own system is also
/// reduced from scratch, with the engine's multiplier policy, at degree 2
/// and, unless that refutes, at the engine's top degree; the node is filed
/// under the first degree whose row space holds `1` (refuted) or, failing
/// that, a forced variable (forced), else as stalled.  The trace changes no
/// decision of the solver.
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct RefutationDegreeTrace {
    /// Inherited-engine reductions whose top basis was built from scratch
    /// at this node (the root, or a node whose linear elimination dropped
    /// its parent's bases), and those whose top basis was specialised from
    /// the parent's.
    pub reductions_fresh: u64,
    pub reductions_inherited: u64,
    /// The engine's own verdict at those reductions: `1` in the row space,
    /// a forced variable and no `1`, or neither (the solver splits).
    pub refuted_fresh: u64,
    pub refuted_inherited: u64,
    pub forced_fresh: u64,
    pub forced_inherited: u64,
    pub stalled_fresh: u64,
    pub stalled_inherited: u64,
    /// Diagnostic, indexed by degree (0 … 4): first degree of the node's
    /// own from-scratch Macaulay space holding `1`, split by whether the
    /// engine's basis at the node was fresh or inherited.
    pub refuted_first_degree_fresh: [u64; 5],
    pub refuted_first_degree_inherited: [u64; 5],
    /// Diagnostic: the same for a forced variable, at nodes no degree up
    /// to the top refutes; and the nodes neither decides.
    pub forced_first_degree: [u64; 5],
    pub stalled_from_scratch: u64,
    /// Diagnostic: the from-scratch top-degree space refutes a node the
    /// engine's basis did not, or the reverse (the inherited basis is a
    /// documented subspace of it under the production policy).
    pub scratch_refutes_engine_does_not: u64,
    pub engine_refutes_scratch_does_not: u64,
    /// Nodes refuted before any Macaulay matrix: the substituted system
    /// holds `1` (degree 0), or linear elimination found a contradiction
    /// (degree 1).
    pub refuted_constant: u64,
    pub refuted_linear: u64,
    /// A forced value read off a reduction or an elimination contradicts
    /// the assignment.
    pub refuted_forced_conflict: u64,
    /// Nodes the IC node oracle refuted.
    pub refuted_oracle: u64,
    /// Fully assigned points checked against the input, and how many were
    /// solutions (each is certified by evaluation, degree 1).
    pub leaves_checked: u64,
    pub leaves_solutions: u64,
    /// Early abort ([`early_abort_mode`]): degree-2 probes run, how many
    /// refuted their node, and the probes' word operations (charged to the
    /// stage unit like any reduction).
    pub early_abort_probes: u64,
    pub early_abort_refutations: u64,
    pub early_abort_word_ops: u64,
    /// Attempt-level diagnostic, once per inherited-engine solve: index `d`
    /// in 2 … 4 counts root systems whose degree-`d` support-local Macaulay
    /// space is the first to hold `1`; index 0 counts roots no degree ≤ 4
    /// refutes; index 1 roots whose matrix exceeded the size caps before a
    /// refutation.
    pub root_first_refutation_degree: [u64; 5],
    /// Where the stage unit goes: nodes that end refuted (any cause) and
    /// nodes that end in a split, with the word operations each class spent
    /// from node entry to its end (children excluded; with the trace on,
    /// the trace's own from-scratch reductions are not charged).
    pub nodes_refuted: u64,
    pub word_ops_refuted_nodes: u64,
    pub nodes_split: u64,
    pub word_ops_split_nodes: u64,
}

thread_local! {
    static REFUTATION_TRACE: std::cell::RefCell<Option<RefutationDegreeTrace>> =
        const { std::cell::RefCell::new(None) };
}

/// Turn the refutation-degree trace on or off on this thread (off drops it).
pub fn set_refutation_degree_trace(enabled: bool) {
    REFUTATION_TRACE.with(|t| *t.borrow_mut() = enabled.then(RefutationDegreeTrace::default));
}

/// The trace collected on this thread since the last take, leaving it
/// running and cleared; `None` when the trace is off.
pub fn refutation_degree_trace_take() -> Option<RefutationDegreeTrace> {
    REFUTATION_TRACE.with(|t| t.borrow_mut().as_mut().map(std::mem::take))
}

// KNOWN GAP (needs the W4 author): the engine call sites of these helpers (and
// of the early-abort probes) were added in acd95f18f (lit2026 W4) and dropped
// by the merge ca6c5d42e into the W4 branch, which took main's rewritten solver
// (#1714). Until they are re-wired, f4_refutation_degree_probe emits an empty
// trace. The allow is only to keep clippy -D warnings green, not a retirement.
#[allow(dead_code)]
fn trace_on() -> bool {
    REFUTATION_TRACE.with(|t| t.borrow().is_some())
}

/// Charge the stage-unit word operations a node spent since `w0` (its
/// entry, children excluded) to the refuted or the split nodes.
#[allow(dead_code)]
fn trace_cost(w0: Option<u64>, refuted: bool) {
    let Some(w0) = w0 else { return };
    let spent = f4_word_ops_thread().wrapping_sub(w0);
    trace(|t| {
        if refuted {
            t.nodes_refuted += 1;
            t.word_ops_refuted_nodes += spent;
        } else {
            t.nodes_split += 1;
            t.word_ops_split_nodes += spent;
        }
    });
}

#[allow(dead_code)]
fn trace(f: impl FnOnce(&mut RefutationDegreeTrace)) {
    REFUTATION_TRACE.with(|t| {
        if let Some(trace) = t.borrow_mut().as_mut() {
            f(trace);
        }
    });
}

/// Early abort at the refutation degree (lit2026 W4), `KIC_F4_EARLY_ABORT`,
/// read once per process:
///
/// - `0` or unset: off, the engine as it was.
/// - `1`: before a node builds its top-degree basis from scratch, and only
///   when its ladder skips degree 2 (wide systems run the top degree
///   alone), reduce the node's degree-2 Macaulay space with the same
///   multiplier policy; if it holds `1`, the node is refuted without the
///   top-degree build.  Exact and tree-preserving: the degree-2 rows are
///   rows of the degree-`D` matrix under either policy, so the top build
///   refutes the same node; a probe that does not refute is dropped and
///   the build runs as before.
/// - `2`: a child about to specialise its parent's bases, whose first act
///   would be that reduction, first reduces its own degree-2 Macaulay
///   space; `1` there refutes it without the specialisation, and the probe
///   is counted as the node's reduction.  Exact (`1` in a sub-ideal is `1`
///   in the ideal).  The tree is the same wherever the inherited top basis
///   refutes every node the degree-2 space does; the inherited basis is a
///   documented subspace of the from-scratch one, so where it does not, the
///   tree only loses refuted subtrees
///   (`RefutationDegreeTrace::scratch_refutes_engine_does_not`).
/// - `3`: both.
///
/// [`set_early_abort_mode`] overrides the environment on the calling thread.
pub fn early_abort_mode() -> u8 {
    if let Some(mode) = EARLY_ABORT_OVERRIDE.with(|m| m.get()) {
        return mode;
    }
    static MODE: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| {
        std::env::var("KIC_F4_EARLY_ABORT")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(0)
    })
}

thread_local! {
    static EARLY_ABORT_OVERRIDE: std::cell::Cell<Option<u8>> = const { std::cell::Cell::new(None) };
}

/// Set (`Some`) or clear (`None`) this thread's override of
/// `KIC_F4_EARLY_ABORT`; a same-binary control for tests and harnesses.
pub fn set_early_abort_mode(mode: Option<u8>) {
    EARLY_ABORT_OVERRIDE.with(|m| m.set(mode));
}

#[cfg(test)]
mod eliminated_s4_tests {
    use super::*;
    use crate::cryptanalysis::binary_semaev::binary_semaev_s4;
    use crate::cryptanalysis::koblitz_bench::random_subspace_basis;
    use crate::cryptanalysis::koblitz_index_calculus::find_irreducible_sparse;
    use crate::cryptanalysis::pq_groebner_f2::mask_from64;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    fn word(e: &F2mElement) -> u64 {
        e.raw_bits().first().copied().unwrap_or(0)
    }

    /// Every Boolean assignment: the system's equations evaluate to the
    /// coordinates of `binary_semaev_s4` at the assigned (twisted) points.
    fn check(n: u32, ell: usize, twists: [u32; 4], with_target: bool) {
        let irr = find_irreducible_sparse(n).expect("field");
        let st = FieldStructure::new(n, &irr);
        let b = F2mElement::one(n);
        let mut rng = StdRng::seed_from_u64(2000 + n as u64 * 10 + ell as u64);
        let basis = random_subspace_basis(n, ell, &mut rng);
        let x_r = element_from_mask(0b1011_0110 & ((1u64 << n) - 1) | 1, n);
        let target = with_target.then_some(&x_r);
        let sys = build_eliminated_s4_system(&basis, &b, target, twists, &st).expect("system");
        let k = if with_target { 3 } else { 4 };
        assert_eq!(sys.n_vars, k * ell);
        assert_eq!(sys.equations.len(), n as usize);
        let spans: Vec<Vec<u64>> = (0..4)
            .map(|i| {
                let w: Vec<u64> = basis
                    .iter()
                    .map(|v| frobenius_mask(word(v), twists[i], &st))
                    .collect();
                (0..1u64 << ell)
                    .map(|c| {
                        (0..ell)
                            .filter(|t| c >> t & 1 == 1)
                            .fold(0, |a, t| a ^ w[t])
                    })
                    .collect()
            })
            .collect();
        let mask = (1u64 << ell) - 1;
        let mut zeros = 0;
        for a in 0..1u64 << sys.n_vars {
            let pt: Vec<F2mElement> = (0..4)
                .map(|i| {
                    if i == 3 && with_target {
                        x_r.clone()
                    } else {
                        element_from_mask(spans[i][((a >> (i * ell)) & mask) as usize], n)
                    }
                })
                .collect();
            let want = word(&binary_semaev_s4(&pt[0], &pt[1], &pt[2], &pt[3], &b, &irr));
            let got = sys.equations.iter().enumerate().fold(0u64, |acc, (j, p)| {
                acc | (p.eval(mask_from64(a)) as u64) << j
            });
            assert_eq!(got, want, "n={n} ell={ell} twists={twists:?} a={a:#x}");
            zeros += (want == 0) as usize;
        }
        if !with_target && twists == [0, 0, 0, 0] {
            // P₁ + P₂ = P₁ + P₂: every (x₁, x₂, x₁, x₂) is a zero.
            assert!(zeros >= 1 << (2 * ell));
        }
    }

    #[test]
    fn eliminated_s4_matches_the_field_formula() {
        check(7, 2, [0, 0, 0, 0], false);
        check(8, 3, [0, 0, 0, 0], false);
        check(8, 3, [0, 1, 2, 3], false);
        check(9, 3, [0, 0, 0, 0], true);
        check(9, 2, [0, 1, 2, 0], true);
    }
}

#[cfg(test)]
mod target_free_tests {
    use super::*;
    use crate::cryptanalysis::koblitz_bench::{random_subspace_basis, S3LinkRoots};
    use crate::cryptanalysis::koblitz_index_calculus::find_irreducible_sparse;
    use crate::cryptanalysis::pq_groebner_f2::mask_from64;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    fn word(e: &F2mElement) -> u64 {
        e.raw_bits().first().copied().unwrap_or(0)
    }

    fn check(n: u32, ell: usize, twists: [u32; 4]) {
        let irr = find_irreducible_sparse(n).expect("field");
        let st = FieldStructure::new(n, &irr);
        let b = F2mElement::one(n);
        let mut rng = StdRng::seed_from_u64(1000 + n as u64 * 10 + ell as u64);
        let basis = random_subspace_basis(n, ell, &mut rng);
        let sys = build_target_free_system(&basis, &b, twists, &st).expect("system");
        assert_eq!(sys.n_vars, 4 * ell + n as usize);
        assert_eq!(sys.equations.len(), 2 * n as usize);
        // Span of V with the twist applied, indexed by coefficient vector.
        let spans: Vec<Vec<u64>> = (0..4)
            .map(|i| {
                let w: Vec<u64> = basis
                    .iter()
                    .map(|v| frobenius_mask(word(v), twists[i], &st))
                    .collect();
                (0..1u64 << ell)
                    .map(|c| {
                        (0..ell)
                            .filter(|t| c >> t & 1 == 1)
                            .fold(0, |a, t| a ^ w[t])
                    })
                    .collect()
            })
            .collect();
        let solver = S3LinkRoots::new(&irr, 1);
        // Expected solution set, as full assignments.
        let mut expected = std::collections::BTreeSet::new();
        for c in 0..1u64 << (4 * ell) {
            let cs: Vec<usize> = (0..4)
                .map(|i| ((c >> (i * ell)) & ((1 << ell) - 1)) as usize)
                .collect();
            let r1 = solver.roots(spans[0][cs[0]], spans[1][cs[1]]);
            if r1.is_empty() {
                continue;
            }
            let r2 = solver.roots(spans[2][cs[2]], spans[3][cs[3]]);
            for u in r1.iter().filter(|u| r2.contains(u)) {
                expected.insert(c | (u << (4 * ell)));
            }
        }
        let mut got = std::collections::BTreeSet::new();
        for a in 0..1u64 << sys.n_vars {
            if sys.equations.iter().all(|p| p.eval(mask_from64(a)) == 0) {
                got.insert(a);
            }
        }
        assert_eq!(got, expected, "n={n} ell={ell} twists={twists:?}");
        if twists == [0, 0, 0, 0] {
            // x1=x3, x2=x4 and x1=x4, x2=x3 with u a root of the first link.
            let mask = (1u64 << ell) - 1;
            let mut trivial = 0;
            for c1 in 0..1u64 << ell {
                for c2 in 0..1u64 << ell {
                    for u in solver.roots(spans[0][c1 as usize], spans[1][c2 as usize]) {
                        for (c3, c4) in [(c1, c2), (c2, c1)] {
                            let a =
                                c1 | c2 << ell | c3 << (2 * ell) | c4 << (3 * ell) | u << (4 * ell);
                            assert!(got.contains(&a), "trivial assignment missing");
                            trivial += 1;
                        }
                    }
                }
            }
            let _ = mask;
            assert!(trivial > 0);
        }
        eprintln!(
            "target_free n={n} ell={ell} twists={twists:?}: {} solutions",
            got.len()
        );
    }

    #[test]
    fn target_free_matches_link_roots_plain() {
        for (n, ell) in [(7, 2), (9, 2), (9, 3)] {
            check(n, ell, [0, 0, 0, 0]);
        }
    }

    #[test]
    fn target_free_matches_link_roots_twisted() {
        for (n, ell) in [(7, 2), (9, 2), (9, 3)] {
            check(n, ell, [0, 1, 2, 3]);
        }
    }
}

/// Systems with more than 64 unknowns, which only the `wide-vars` build
/// accepts.
#[cfg(all(test, feature = "wide-vars"))]
mod wide_tests {
    use super::*;
    use crate::cryptanalysis::pq_groebner_f2::{
        bit, mask_from64, sort_masks_descending, sum_by_monomial, Mask,
    };

    const N: usize = 100;

    /// x_0 = 1, x_1 = 1, x_2 = 0 and x_i = x_{i-1} + x_{i-2}·x_{i-3} + 1:
    /// a triangular quadratic system whose unique root has bits above 64.
    fn planted() -> (Vec<F2BoolPoly>, Mask) {
        let v = |k: usize| F2BoolMono::var(k as u32);
        let mut eqs = vec![
            F2BoolPoly::from_monos(vec![v(0), F2BoolMono::one()], N),
            F2BoolPoly::from_monos(vec![v(1), F2BoolMono::one()], N),
            F2BoolPoly::from_monos(vec![v(2)], N),
        ];
        let mut x = vec![1u8, 1, 0];
        for i in 3..N {
            eqs.push(F2BoolPoly::from_monos(
                vec![
                    v(i),
                    v(i - 1),
                    F2BoolMono::from_mask(bit(i as u32 - 2) | bit(i as u32 - 3)),
                    F2BoolMono::one(),
                ],
                N,
            ));
            x.push(x[i - 1] ^ (x[i - 2] & x[i - 3]) ^ 1);
        }
        let root = x.iter().enumerate().fold(
            0 as Mask,
            |m, (i, &b)| if b == 1 { m | bit(i as u32) } else { m },
        );
        (eqs, root)
    }

    #[test]
    fn a_hundred_unknown_triangular_system_has_its_planted_root() {
        let (eqs, root) = planted();
        assert!(root >> 64 != 0, "the planted root must use bits above 64");
        for e in &eqs {
            assert_eq!(e.eval(root), 0);
        }
        let (sols, stats) = solve_boolean_system(&eqs, N, &SolveOptions::default());
        assert!(!stats.unsupported);
        assert_eq!(sols, vec![root]);
    }

    #[test]
    fn monomial_keys_and_sums_respect_bits_above_64() {
        let a = bit(70);
        let b = bit(3) | bit(65);
        let mut masks = vec![mask_from64(5), b, a, bit(64)];
        sort_masks_descending(&mut masks);
        assert_eq!(masks.len(), 4);
        for w in masks.windows(2) {
            // graded order: sorted descending means never `Less`
            let o = cmp_mono(F2BoolMono::from_mask(w[0]), F2BoolMono::from_mask(w[1]));
            assert_ne!(o, std::cmp::Ordering::Less, "{:?}", masks);
        }
        for m in [a, b, bit(64), mask_from64(5)] {
            assert!(masks.contains(&m));
        }
        let mut terms = vec![(a, 1u64), (b, 1), (a, 1), (b, 1), (bit(99), 1)];
        sum_by_monomial(&mut terms);
        assert_eq!(terms, vec![(bit(99), 1)]);
    }
}

#[cfg(test)]
mod t18_rank_indexed_tests {
    use super::*;
    use crate::cryptanalysis::pq_groebner_f2::mask_from64;

    #[test]
    fn rank_indexed_matches_matrix_f4_decisions() {
        let decide = |rows: &Option<Vec<F2BoolPoly>>| -> (bool, Vec<(u32, bool)>) {
            match rows {
                None => (false, Vec::new()),
                Some(rs) => {
                    let refuted = rs.iter().any(is_constant_one);
                    let forced = rs.iter().filter_map(forced_assignment).collect();
                    (refuted, forced)
                }
            }
        };
        for n in 3..=6usize {
            let equations: Vec<_> = (0..4u64)
                .map(|salt| {
                    F2BoolPoly::from_monos(
                        (0..1u64 << n)
                            .filter(|mask| {
                                mask.count_ones() <= 2 && (mask.wrapping_mul(13) + salt) % 5 < 2
                            })
                            .map(|mask| F2BoolMono::from_mask(mask_from64(mask)))
                            .collect(),
                        n,
                    )
                })
                .collect();
            let mut stats_matrix = SolveStats::default();
            let mut stats_rank = SolveStats::default();
            let matrix = reduce_system_uncached(
                &equations,
                n,
                SolverEngine::MatrixF4 { max_degree: 3 },
                &mut stats_matrix,
            );
            let rank = reduce_system_uncached(
                &equations,
                n,
                SolverEngine::RankIndexed { max_degree: 3 },
                &mut stats_rank,
            );
            let (refuted_m, forced_m) = decide(&matrix);
            let (refuted_r, forced_r) = decide(&rank);
            assert_eq!(refuted_m, refuted_r, "refuted n = {n}");
            if !refuted_m {
                assert_eq!(forced_m, forced_r, "forced n = {n}");
            }
        }
    }
}
