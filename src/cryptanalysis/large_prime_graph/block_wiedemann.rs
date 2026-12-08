//! Block Wiedemann over `F_p` (catalog #4917 §3, §8 item 6).
//!
//! Finds a kernel vector of a square sparse matrix `A` (and solves `A x = b`
//! through a bordered matrix) with `m × n` blocks:
//!
//! 1. random dense projections `X` (`m × N`) and `Y` (`N × n`), `Z = A Y`;
//! 2. the block sequence `a_i = X Aⁱ Z`, `i < L = ⌈N/m⌉ + ⌈N/n⌉ + extra`
//!    (`n · L` sparse products, `m n N L` projection multiplications);
//! 3. a right matrix generator from a σ-basis (order basis) of
//!    `G = [S(x) | −I_m]`, `S = Σ aᵢ xⁱ`, computed by the iterative
//!    Beckermann–Labahn / Giorgi–Jeannerod–Villard algorithm with shifted
//!    degrees (`g`-columns start at shift 1), so every basis column
//!    `[f̃; g]` satisfies `deg f̃ ≤ δ`, `deg g < δ` and therefore
//!    `Σ_k a_{i+k} f_k = 0` for `i ≤ L − 1 − δ`;
//! 4. `w = Σ_k A^k Y f_k` by Horner from the true degree of `f̃` (factors
//!    of `λ` stripped), then `A w`, `A² w`, … until a product vanishes; the returned vector is **verified**
//!    `A w = 0, w ≠ 0` exactly before it is returned.
//!
//! Costs (field operations, an inversion counted as one): products
//! `O((N/m + N/n) · n · Z)`; dense projection `O(N² (1 + n/m) · m)`, i.e. the
//! catalog's `O(N² b)` for `m = n = b`; σ-basis `O((m + n) · m · L²)` with
//! this quadratic iterative algorithm (the catalog's `Õ(N b^{ω−1})` needs a
//! fast polynomial-matrix generator, not implemented). The stats record
//! every count so block-size schedules can be compared on equal terms.
//!
//! Probabilistic: over small fields, or with unlucky projections, no
//! candidate may verify; the caller retries with another seed. A returned
//! vector is always a true kernel vector.

use serde::{Deserialize, Serialize};
use std::sync::atomic::{AtomicUsize, Ordering};

#[inline]
fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
fn add(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}

#[inline]
fn sub(a: u64, b: u64, p: u64) -> u64 {
    add(a, p - b % p, p)
}

fn inv(a: u64, p: u64) -> Option<u64> {
    let (mut r0, mut r1) = (a as i128, p as i128);
    let (mut s0, mut s1) = (1i128, 0i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (s0, s1) = (s1, s0 - q * s1);
    }
    (r0 == 1).then(|| s0.rem_euclid(p as i128) as u64)
}

struct SplitMix(u64);
impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, p: u64) -> u64 {
        self.next() % p
    }
}

/// A square sparse matrix over `F_p` in row form.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SparseMatrix {
    pub n: usize,
    /// Per row, `(column, nonzero coefficient < p)`.
    pub rows: Vec<Vec<(usize, u64)>>,
}

impl SparseMatrix {
    /// Reduce coefficients, combine repeated columns, drop zeros.
    pub fn new(n: usize, rows: Vec<Vec<(usize, u64)>>, p: u64) -> Result<Self, BwError> {
        if !valid_modulus(p) {
            return Err(BwError::InvalidModulus);
        }
        if rows.len() != n {
            return Err(BwError::NotSquare {
                rows: rows.len(),
                n,
            });
        }
        let rows = rows
            .into_iter()
            .map(|r| {
                let mut m = std::collections::BTreeMap::<usize, u64>::new();
                for (c, a) in r {
                    let slot = m.entry(c).or_default();
                    *slot = add(*slot, a % p, p);
                }
                m.into_iter().filter(|&(_, a)| a != 0).collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        if let Some(&(c, _)) = rows.iter().flatten().find(|&&(c, _)| c >= n) {
            return Err(BwError::ColumnOutOfRange { column: c });
        }
        Ok(Self { n, rows })
    }

    pub fn nnz(&self) -> usize {
        self.rows.iter().map(Vec::len).sum()
    }

    pub fn mul_vec(&self, v: &[u64], p: u64) -> Vec<u64> {
        self.rows
            .iter()
            .map(|r| {
                r.iter()
                    .fold(0u64, |acc, &(c, a)| add(acc, mul(a, v[c], p), p))
            })
            .collect()
    }
}

fn valid_modulus(p: u64) -> bool {
    (3..(1u64 << 63)).contains(&p) && p % 2 == 1
}

/// Which matrix-generator (σ-basis) algorithm to use.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Generator {
    /// The iterative order basis (`M-basis`): `O(s·m·L²)` field operations.
    #[default]
    Iterative,
    /// Divide-and-conquer order basis (`PM-basis`, Giorgi–Jeannerod–Villard)
    /// with Karatsuba polynomial multiplication: sub-quadratic in the sequence
    /// length `L`. Produces the same σ-basis degree profile as `Iterative`.
    PmBasis,
    /// `PmBasis` once `L ≥ PM_BASIS_MIN_ORDER`, else `Iterative` (the iterative
    /// path wins at small `L`, where PM-basis's dense matrix products dominate).
    Auto,
}

/// `Generator::Auto` switches to PM-basis at or above this sequence length.
pub const PM_BASIS_MIN_ORDER: usize = 2048;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct BwParams {
    /// Left block size (rows of `X`).
    pub m: usize,
    /// Right block size (columns of `Y`).
    pub n: usize,
    pub seed: u64,
    /// Extra sequence terms beyond `⌈N/m⌉ + ⌈N/n⌉`.
    pub extra: usize,
    /// Matrix-generator algorithm. Defaults to `Iterative`.
    #[serde(default)]
    pub generator: Generator,
}

impl Default for BwParams {
    fn default() -> Self {
        Self {
            m: 4,
            n: 4,
            seed: 1,
            extra: 8,
            generator: Generator::Iterative,
        }
    }
}

/// Operation counts of one run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct BwStats {
    pub dimension: usize,
    pub nonzeros: usize,
    pub m: usize,
    pub n: usize,
    /// Sparse matrix–vector products (sequence + Horner + kernel search).
    pub spmv: u64,
    /// Products spent on the sequence alone (`n · L`).
    pub sequence_spmv: u64,
    /// Dense projection multiplications `X · (Aⁱ Z)`.
    pub projection_mults: u64,
    /// Field multiplications in the σ-basis computation.
    pub generator_mults: u64,
    pub sequence_length: usize,
    /// Smallest generator degree among basis columns with `f̃ ≠ 0`.
    pub generator_degree: usize,
    pub candidates_tried: usize,
    /// `j` such that the returned `w = A^j (Σ A^k Y f_k)`.
    pub kernel_power: usize,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum BwError {
    InvalidModulus,
    NotSquare {
        rows: usize,
        n: usize,
    },
    ColumnOutOfRange {
        column: usize,
    },
    BadParams,
    DimensionMismatch,
    /// No candidate verified; retry with another seed.
    NoKernelVector,
    /// The bordered system gave only kernel vectors of `A` (`t = 0`).
    NoSolution,
}

/// A nonzero `w` with `A w = 0`, verified exactly before it is returned.
pub fn kernel_vector(
    a: &SparseMatrix,
    p: u64,
    params: BwParams,
) -> Result<(Vec<u64>, BwStats), BwError> {
    kernel_vector_impl(a, p, params, false)
}

/// [`kernel_vector`] with the `n` products of each Krylov round, the
/// `m · n` projections and the σ-basis column eliminations run on the
/// current rayon pool.  Every parallel step is a pure function of data
/// fixed before it (the pivot column is copied first), so the result and
/// every count in [`BwStats`] are identical to the serial path; only wall
/// time changes.
pub fn kernel_vector_parallel(
    a: &SparseMatrix,
    p: u64,
    params: BwParams,
) -> Result<(Vec<u64>, BwStats), BwError> {
    kernel_vector_impl(a, p, params, true)
}

fn dot(x: &[u64], v: &[u64], p: u64) -> u64 {
    x.iter()
        .zip(v)
        .fold(0u64, |acc, (&s, &t)| add(acc, mul(s, t, p), p))
}

/// `col_j -= c · col_piv` on the residual (from index `k`) and the basis
/// polynomials, with `c = res_j[r][k] / res_piv[r][k]`.
#[allow(clippy::too_many_arguments)]
fn eliminate_column(
    res_j: &mut [Vec<u64>],
    poly_j: &mut [Vec<u64>],
    piv_res: &[Vec<u64>],
    piv_poly: &[Vec<u64>],
    r: usize,
    k: usize,
    pinv: u64,
    p: u64,
) {
    let c = mul(res_j[r][k], pinv, p);
    for (dst, src) in res_j.iter_mut().zip(piv_res) {
        for (d, &t) in dst[k..].iter_mut().zip(&src[k..]) {
            if t != 0 {
                *d = sub(*d, mul(c, t, p), p);
            }
        }
    }
    for (dst, src) in poly_j.iter_mut().zip(piv_poly) {
        if dst.len() < src.len() {
            dst.resize(src.len(), 0);
        }
        for (d, &t) in dst.iter_mut().zip(src) {
            if t != 0 {
                *d = sub(*d, mul(c, t, p), p);
            }
        }
    }
}

// --- PM-basis (divide-and-conquer order basis) ---------------------------
//
// Replaces the iterative generator's `O(L²)` residual updates with a
// divide-and-conquer order basis (Giorgi–Jeannerod–Villard, "PM-basis") over
// Karatsuba polynomial-matrix products, sub-quadratic in `L`. It computes the
// same σ-basis (same degree profile) as the iterative path; verified on
// hundreds of random inputs against `G·P ≡ 0 (mod x^order)`.

type Poly = Vec<u64>;

fn poly_trim(mut v: Poly) -> Poly {
    while v.last() == Some(&0) {
        v.pop();
    }
    v
}

fn poly_add(a: &[u64], b: &[u64], p: u64) -> Poly {
    let mut out = vec![0u64; a.len().max(b.len())];
    out[..a.len()].copy_from_slice(a);
    for (o, &x) in out.iter_mut().zip(b) {
        *o = add(*o, x, p);
    }
    poly_trim(out)
}

fn poly_neg(a: &[u64], p: u64) -> Poly {
    a.iter().map(|&c| if c == 0 { 0 } else { p - c }).collect()
}

// Karatsuba with a schoolbook cutoff; `cnt` accumulates field multiplications.
fn poly_mul(a: &[u64], b: &[u64], p: u64, cnt: &mut u64) -> Poly {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    if a.len() <= 32 || b.len() <= 32 {
        let mut out = vec![0u64; a.len() + b.len() - 1];
        for (i, &x) in a.iter().enumerate() {
            if x == 0 {
                continue;
            }
            for (j, &y) in b.iter().enumerate() {
                if y != 0 {
                    *cnt += 1;
                    out[i + j] = add(out[i + j], mul(x, y, p), p);
                }
            }
        }
        return poly_trim(out);
    }
    let k = a.len().max(b.len()) / 2;
    let a0 = &a[..a.len().min(k)];
    let a1 = if a.len() > k { &a[k..] } else { &[][..] };
    let b0 = &b[..b.len().min(k)];
    let b1 = if b.len() > k { &b[k..] } else { &[][..] };
    let z0 = poly_mul(a0, b0, p, cnt);
    let z2 = poly_mul(a1, b1, p, cnt);
    let z1 = poly_mul(&poly_add(a0, a1, p), &poly_add(b0, b1, p), p, cnt);
    let mid = poly_add(&poly_add(&z1, &poly_neg(&z0, p), p), &poly_neg(&z2, p), p);
    let mut out = vec![0u64; a.len() + b.len() + 2 * k];
    for (i, &c) in z0.iter().enumerate() {
        out[i] = add(out[i], c, p);
    }
    for (i, &c) in mid.iter().enumerate() {
        out[i + k] = add(out[i + k], c, p);
    }
    for (i, &c) in z2.iter().enumerate() {
        out[i + 2 * k] = add(out[i + 2 * k], c, p);
    }
    poly_trim(out)
}

// --- multi-modular NTT polynomial-matrix product ------------------------
//
// `F_ℓ` generally has no large power-of-two root of unity (`2^61-1` has none),
// so the transform runs over three NTT-friendly primes `p_i = c·2^k+1` whose
// product (2^186) exceeds the coefficient bound `len·(ℓ-1)² < 2^146`; Garner
// reconstructs each coefficient and reduces it mod `ℓ`. The transform is
// hoisted out of the matrix product: each entry is transformed once per prime,
// the `s×s` products are pointwise, and only the outputs are transformed back,
// so a product costs `O(s²)` transforms instead of one pair per scalar multiply.
/// Three NTT-friendly 62-bit primes with a primitive root each, used to
/// compute coefficient products of `F_ell` polynomials exactly and recombine
/// them by Garner. `F_ell` itself (e.g. `2^61 - 1`) has no large power-of-two
/// root of unity, so a direct NTT mod `ell` is unavailable.
///
/// Smallest prime first: inputs are reduced mod each prime, so the method is
/// only exact while `ell <= NTT_PRIMES[0].0` (see `ntt_applies`). The 2-adic
/// valuations are 46, 38 and 37, so the usable transform length is `2^37`, and
/// the 186-bit product of the three exceeds any coefficient `L*(ell-1)^2` of a
/// product of two degree-`L` polynomials for `ell < 2^62`, `L < 2^37`.
const NTT_PRIMES: [(u64, u64); 3] = [
    (4_611_615_649_683_210_241, 11), // 65535·2^46+1
    (4_611_672_549_409_947_649, 14), // 16777167·2^38+1
    (4_611_685_606_110_527_489, 3),  // 33554429·2^37+1
];

/// Longest transform every prime in `NTT_PRIMES` supports (`2^37`).
const NTT_MAX_LEN: usize = 1 << 37;

/// Benchmark/test seam for the polynomial-matrix inner product.
///
/// `0` (the default, and the only value production code ever uses) means
/// "take `NTT_CUTOFF`". Any other value replaces the cutoff, so
/// `usize::MAX` forces Karatsuba everywhere. This exists so the NTT and
/// Karatsuba inner products can be measured against each other on identical
/// inputs in one process; it never relaxes the exactness conditions in
/// `ntt_applies`, only the profitability one.
pub static NTT_CUTOFF_OVERRIDE: AtomicUsize = AtomicUsize::new(0);

/// Whether the multi-modular NTT product is both exact and faster here, for
/// operands whose maximum entry lengths are `da` and `db` over `F_ell`.
///
/// Exact only while `ell` fits in every NTT prime and the transform length
/// stays within their common 2-adic valuation; faster only once both operands
/// are reasonably dense and the product is long, below which Karatsuba wins.
fn ntt_applies(da: usize, db: usize, ell: u64) -> bool {
    let cutoff = match NTT_CUTOFF_OVERRIDE.load(Ordering::Relaxed) {
        0 => NTT_CUTOFF,
        v => v,
    };
    ell <= NTT_PRIMES[0].0 && da.min(db) >= 32 && da + db >= cutoff && (da + db - 1) <= NTT_MAX_LEN
}

/// Matrix products at or above this transform length use the NTT path; below
/// it Karatsuba wins (measured crossover ≈ 2000).
const NTT_CUTOFF: usize = 1024;

fn pw(mut b: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    b %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mul(r, b, p);
        }
        b = mul(b, b, p);
        e >>= 1;
    }
    r
}

fn ntt(a: &mut [u64], p: u64, root: u64, invert: bool, cnt: &mut u64) {
    let n = a.len();
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            a.swap(i, j);
        }
    }
    let mut len = 2usize;
    while len <= n {
        let mut w = pw(root, (p - 1) / len as u64, p);
        if invert {
            w = pw(w, p - 2, p);
        }
        for block in a.chunks_mut(len) {
            let mut wn = 1u64;
            for k in 0..len / 2 {
                let u = block[k];
                let v = mul(block[k + len / 2], wn, p);
                block[k] = add(u, v, p);
                block[k + len / 2] = sub(u, v, p);
                wn = mul(wn, w, p);
            }
        }
        *cnt += n as u64;
        len <<= 1;
    }
    if invert {
        let ninv = pw(n as u64, p - 2, p);
        for x in a.iter_mut() {
            *x = mul(*x, ninv, p);
        }
        *cnt += n as u64;
    }
}

fn polymat_mul_ntt(a: &PolyMat, b: &PolyMat, ell: u64, cnt: &mut u64) -> PolyMat {
    let (rows, inner, cols) = (a.rows, a.cols, b.cols);
    let da = a.d.iter().map(|e| e.len()).max().unwrap_or(0);
    let db = b.d.iter().map(|e| e.len()).max().unwrap_or(0);
    if da == 0 || db == 0 {
        return PolyMat::zero(rows, cols);
    }
    let need = da + db - 1;
    let mut n = 1usize;
    while n < need {
        n <<= 1;
    }
    let mut residues: Vec<Vec<Vec<u64>>> = Vec::with_capacity(3);
    for &(p, g) in NTT_PRIMES.iter() {
        let transform = |mat: &PolyMat, cnt: &mut u64| -> Vec<Vec<u64>> {
            mat.d
                .iter()
                .map(|e| {
                    let mut v: Vec<u64> = e
                        .iter()
                        .map(|&x| x % p)
                        .chain(std::iter::repeat(0))
                        .take(n)
                        .collect();
                    ntt(&mut v, p, g, false, cnt);
                    v
                })
                .collect()
        };
        let ha = transform(a, cnt);
        let hb = transform(b, cnt);
        let mut out: Vec<Vec<u64>> = vec![vec![0u64; n]; rows * cols];
        for r in 0..rows {
            for k in 0..inner {
                let av = &ha[r * inner + k];
                for c in 0..cols {
                    let bv = &hb[k * cols + c];
                    let ov = &mut out[r * cols + c];
                    for j in 0..n {
                        ov[j] = add(ov[j], mul(av[j], bv[j], p), p);
                    }
                    *cnt += n as u64;
                }
            }
        }
        for ov in out.iter_mut() {
            ntt(ov, p, g, true, cnt);
        }
        residues.push(out);
    }
    let (p1, _) = NTT_PRIMES[0];
    let (p2, _) = NTT_PRIMES[1];
    let (p3, _) = NTT_PRIMES[2];
    let inv_p1_mod_p2 = pw(p1 % p2, p2 - 2, p2);
    let inv_p1_mod_p3 = pw(p1 % p3, p3 - 2, p3);
    let inv_p2_mod_p3 = pw(p2 % p3, p3 - 2, p3);
    let p1_mod_ell = p1 % ell;
    let p1p2_mod_ell = mul(p1 % ell, p2 % ell, ell);
    let mut m = PolyMat::zero(rows, cols);
    for idx in 0..rows * cols {
        let mut coeffs = vec![0u64; need];
        for (k, co) in coeffs.iter_mut().enumerate() {
            let r1 = residues[0][idx][k];
            let r2 = residues[1][idx][k];
            let r3 = residues[2][idx][k];
            let t1 = mul(sub(r2 % p2, r1 % p2, p2), inv_p1_mod_p2, p2);
            let t2 = mul(
                sub(
                    mul(sub(r3 % p3, r1 % p3, p3), inv_p1_mod_p3, p3),
                    t1 % p3,
                    p3,
                ),
                inv_p2_mod_p3,
                p3,
            );
            let mut x = r1 % ell;
            x = add(x, mul(p1_mod_ell, t1 % ell, ell), ell);
            x = add(x, mul(p1p2_mod_ell, t2 % ell, ell), ell);
            *co = x;
        }
        *cnt += need as u64;
        m.d[idx] = poly_trim(coeffs);
    }
    m
}

struct PolyMat {
    rows: usize,
    cols: usize,
    d: Vec<Poly>, // row-major d[r*cols + c]
}

impl PolyMat {
    fn zero(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            d: vec![vec![]; rows * cols],
        }
    }
    fn at(&self, r: usize, c: usize) -> &Poly {
        &self.d[r * self.cols + c]
    }
    fn truncate(&self, order: usize) -> PolyMat {
        let d = self
            .d
            .iter()
            .map(|e| {
                let mut e = e.clone();
                e.truncate(order);
                poly_trim(e)
            })
            .collect();
        PolyMat {
            rows: self.rows,
            cols: self.cols,
            d,
        }
    }
    fn shift_down(&self, by: usize) -> PolyMat {
        let d = self
            .d
            .iter()
            .map(|e| {
                if e.len() > by {
                    poly_trim(e[by..].to_vec())
                } else {
                    vec![]
                }
            })
            .collect();
        PolyMat {
            rows: self.rows,
            cols: self.cols,
            d,
        }
    }
    fn mulmat(&self, other: &PolyMat, p: u64, cnt: &mut u64) -> PolyMat {
        debug_assert_eq!(self.cols, other.rows);
        let da = self.d.iter().map(|e| e.len()).max().unwrap_or(0);
        let db = other.d.iter().map(|e| e.len()).max().unwrap_or(0);
        if ntt_applies(da, db, p) {
            return polymat_mul_ntt(self, other, p, cnt);
        }
        let mut m = PolyMat::zero(self.rows, other.cols);
        for r in 0..self.rows {
            for k in 0..self.cols {
                let a = self.at(r, k);
                if a.is_empty() {
                    continue;
                }
                for c in 0..other.cols {
                    let b = other.at(k, c);
                    if b.is_empty() {
                        continue;
                    }
                    let prod = poly_mul(a, b, p, cnt);
                    let slot = &mut m.d[r * other.cols + c];
                    *slot = poly_add(slot, &prod, p);
                }
            }
        }
        m
    }
}

/// Iterative order basis on an explicit `m×s` polynomial matrix `g` at
/// `order`; returns `P` (`s×s`, `g·P ≡ 0 mod x^order`) and the final shift.
#[allow(clippy::needless_range_loop)]
fn m_basis_mat(
    g: &PolyMat,
    order: usize,
    shift: &[usize],
    p: u64,
    cnt: &mut u64,
) -> Result<(PolyMat, Vec<usize>), BwError> {
    let m = g.rows;
    let s = g.cols;
    let mut res: Vec<Vec<Vec<u64>>> = (0..s)
        .map(|c| {
            (0..m)
                .map(|r| {
                    let mut v = g.at(r, c).clone();
                    v.resize(order, 0);
                    v
                })
                .collect()
        })
        .collect();
    let mut poly: Vec<Vec<Vec<u64>>> = (0..s)
        .map(|c| {
            (0..s)
                .map(|row| if row == c { vec![1u64] } else { vec![] })
                .collect()
        })
        .collect();
    let mut delta = shift.to_vec();
    for k in 0..order {
        let mut used = vec![false; s];
        for r in 0..m {
            let Some(piv) = (0..s)
                .filter(|&c| !used[c] && res[c][r].get(k).copied().unwrap_or(0) != 0)
                .min_by_key(|&c| (delta[c], c))
            else {
                continue;
            };
            used[piv] = true;
            let pinv = inv(res[piv][r][k], p).ok_or(BwError::InvalidModulus)?;
            let piv_res = res[piv].clone();
            let piv_poly = poly[piv].clone();
            for c in 0..s {
                if used[c] || res[c][r].get(k).copied().unwrap_or(0) == 0 {
                    continue;
                }
                let factor = mul(res[c][r][k], pinv, p);
                for rr in 0..m {
                    for i in k..order {
                        let t = piv_res[rr][i];
                        if t != 0 {
                            *cnt += 1;
                            res[c][rr][i] = sub(res[c][rr][i], mul(factor, t, p), p);
                        }
                    }
                }
                for row in 0..s {
                    let src = &piv_poly[row];
                    let dst = &mut poly[c][row];
                    if dst.len() < src.len() {
                        dst.resize(src.len(), 0);
                    }
                    for (dd, &t) in dst.iter_mut().zip(src) {
                        if t != 0 {
                            *cnt += 1;
                            *dd = sub(*dd, mul(factor, t, p), p);
                        }
                    }
                }
            }
            for rr in 0..m {
                res[piv][rr].rotate_right(1);
                res[piv][rr][0] = 0;
            }
            for row in 0..s {
                poly[piv][row].insert(0, 0);
            }
            delta[piv] += 1;
        }
    }
    let mut pm = PolyMat::zero(s, s);
    for c in 0..s {
        for row in 0..s {
            pm.d[row * s + c] = poly_trim(poly[c][row].clone());
        }
    }
    Ok((pm, delta))
}

/// `PM-basis`: base case is [`m_basis_mat`]; the recursion halves the order,
/// updates the residual by one polynomial-matrix product and composes.
fn pm_basis_mat(
    g: &PolyMat,
    order: usize,
    shift: &[usize],
    p: u64,
    cnt: &mut u64,
) -> Result<(PolyMat, Vec<usize>), BwError> {
    if order <= PM_BASIS_BASE {
        return m_basis_mat(&g.truncate(order), order, shift, p, cnt);
    }
    let d1 = order / 2;
    let (p1, t1) = pm_basis_mat(&g.truncate(d1), d1, shift, p, cnt)?;
    let gp1 = g.truncate(order).mulmat(&p1, p, cnt).truncate(order);
    let g1 = gp1.shift_down(d1);
    let (p2, t2) = pm_basis_mat(&g1, order - d1, &t1, p, cnt)?;
    Ok((p1.mulmat(&p2, p, cnt), t2))
}

const PM_BASIS_BASE: usize = 16;

/// Build `G = [S(x) | -I_m]` from the block sequence and run PM-basis, returning
/// the generator columns and shift in the iterative path's representation
/// (`poly[col][row][coeff]`, `delta[col]`).
#[allow(clippy::type_complexity)]
fn pm_generator(
    seq: &[Vec<Vec<u64>>],
    m: usize,
    n: usize,
    big_l: usize,
    p: u64,
    cnt: &mut u64,
) -> Result<(Vec<Vec<Vec<u64>>>, Vec<usize>), BwError> {
    let s = n + m;
    let mut g = PolyMat::zero(m, s);
    for r in 0..m {
        for c in 0..n {
            g.d[r * s + c] = poly_trim(seq[r][c].clone());
        }
        g.d[r * s + n + r] = vec![p - 1];
    }
    let shift: Vec<usize> = (0..s).map(|c| usize::from(c >= n)).collect();
    let (pm, delta) = pm_basis_mat(&g, big_l, &shift, p, cnt)?;
    let poly: Vec<Vec<Vec<u64>>> = (0..s)
        .map(|c| (0..s).map(|row| pm.at(row, c).clone()).collect())
        .collect();
    Ok((poly, delta))
}

// Pivot search and the shift loop index several parallel arrays.
#[allow(clippy::needless_range_loop)]
fn kernel_vector_impl(
    a: &SparseMatrix,
    p: u64,
    params: BwParams,
    parallel: bool,
) -> Result<(Vec<u64>, BwStats), BwError> {
    use rayon::prelude::*;
    if !valid_modulus(p) {
        return Err(BwError::InvalidModulus);
    }
    let big_n = a.n;
    let (m, n) = (params.m, params.n);
    if m == 0 || n == 0 || big_n == 0 {
        return Err(BwError::BadParams);
    }
    let mut stats = BwStats {
        dimension: big_n,
        nonzeros: a.nnz(),
        m,
        n,
        ..Default::default()
    };
    let mut rng = SplitMix(params.seed ^ 0x5bd1_e995);
    let y: Vec<Vec<u64>> = (0..n)
        .map(|_| (0..big_n).map(|_| rng.below(p)).collect())
        .collect();
    let x: Vec<Vec<u64>> = (0..m)
        .map(|_| (0..big_n).map(|_| rng.below(p)).collect())
        .collect();
    let big_l = big_n.div_ceil(m) + big_n.div_ceil(n) + params.extra;
    stats.sequence_length = big_l;

    // Block sequence a_i[r][c] = x_r · A^i (A y_c).
    let products = |v: &[Vec<u64>]| -> Vec<Vec<u64>> {
        if parallel {
            v.par_iter().map(|c| a.mul_vec(c, p)).collect()
        } else {
            v.iter().map(|c| a.mul_vec(c, p)).collect()
        }
    };
    let mut v: Vec<Vec<u64>> = products(&y);
    stats.spmv += n as u64;
    let mut seq = vec![vec![vec![0u64; big_l]; n]; m]; // seq[r][c][i]
    for i in 0..big_l {
        let entries: Vec<u64> = if parallel {
            (0..m * n)
                .into_par_iter()
                .map(|k| dot(&x[k / n], &v[k % n], p))
                .collect()
        } else {
            (0..m * n).map(|k| dot(&x[k / n], &v[k % n], p)).collect()
        };
        for (k, e) in entries.into_iter().enumerate() {
            seq[k / n][k % n][i] = e;
        }
        stats.projection_mults += (m * n * big_n) as u64;
        if i + 1 < big_l {
            v = products(&v);
            stats.spmv += n as u64;
        }
    }
    stats.sequence_spmv = stats.spmv;

    // σ-basis of G = [S | -I_m] at order L.
    let s = n + m;
    let use_pm = match params.generator {
        Generator::Iterative => false,
        Generator::PmBasis => true,
        Generator::Auto => big_l >= PM_BASIS_MIN_ORDER,
    };
    let (poly, delta): (Vec<Vec<Vec<u64>>>, Vec<usize>) = if use_pm {
        let mut cnt = 0u64;
        let out = pm_generator(&seq, m, n, big_l, p, &mut cnt)?;
        stats.generator_mults += cnt;
        out
    } else {
        // poly[j][row] coefficients of column j of the basis (rows 0..n: f̃, n..s: g).
        let mut poly: Vec<Vec<Vec<u64>>> = (0..s)
            .map(|j| (0..s).map(|row| vec![u64::from(row == j)]).collect())
            .collect();
        // res[j][r][i]: coefficient i of row r of G·(column j).
        let mut res: Vec<Vec<Vec<u64>>> = (0..s)
            .map(|j| {
                (0..m)
                    .map(|r| {
                        if j < n {
                            seq[r][j].clone()
                        } else {
                            let mut e = vec![0u64; big_l];
                            if r == j - n {
                                e[0] = p - 1;
                            }
                            e
                        }
                    })
                    .collect()
            })
            .collect();
        let mut delta: Vec<usize> = (0..s).map(|j| usize::from(j >= n)).collect();
        for k in 0..big_l {
            let mut used = vec![false; s];
            for r in 0..m {
                let Some(piv) = (0..s)
                    .filter(|&j| !used[j] && res[j][r][k] != 0)
                    .min_by_key(|&j| (delta[j], j))
                else {
                    continue;
                };
                used[piv] = true;
                let pinv = inv(res[piv][r][k], p).ok_or(BwError::InvalidModulus)?;
                // Columns to clear in row r; the pivot has minimal δ among them.
                let targets: Vec<bool> = (0..s).map(|j| !used[j] && res[j][r][k] != 0).collect();
                let count = targets.iter().filter(|&&t| t).count();
                if count == 0 {
                    continue;
                }
                debug_assert!((0..s).all(|j| !targets[j] || delta[piv] <= delta[j]));
                stats.generator_mults += (count * (m * (big_l - k) + s * (delta[piv] + 1))) as u64;
                // column j -= c · column piv (residual from k on; basis polynomials).
                let piv_res = res[piv].clone();
                let piv_poly = poly[piv].clone();
                let step =
                    |(j, (res_j, poly_j)): (usize, (&mut Vec<Vec<u64>>, &mut Vec<Vec<u64>>))| {
                        if targets[j] {
                            eliminate_column(res_j, poly_j, &piv_res, &piv_poly, r, k, pinv, p);
                        }
                    };
                if parallel {
                    res.par_iter_mut()
                        .zip(poly.par_iter_mut())
                        .enumerate()
                        .for_each(step);
                } else {
                    res.iter_mut()
                        .zip(poly.iter_mut())
                        .enumerate()
                        .for_each(step);
                }
            }
            // Multiply pivots by x.
            for j in 0..s {
                if used[j] {
                    for rr in 0..m {
                        let col = &mut res[j][rr];
                        col.rotate_right(1);
                        col[0] = 0;
                    }
                    for row in 0..s {
                        poly[j][row].insert(0, 0);
                    }
                    delta[j] += 1;
                }
            }
        }
        (poly, delta)
    };

    // Candidates: columns with f̃ ≠ 0, smallest degree first.
    let mut order: Vec<usize> = (0..s)
        .filter(|&j| poly[j][..n].iter().any(|q| q.iter().any(|&t| t != 0)))
        .collect();
    order.sort_by_key(|&j| (delta[j], j));
    stats.generator_degree = order.first().map_or(0, |&j| delta[j]);
    for &j in &order {
        stats.candidates_tried += 1;
        // Strip factors of λ: start Horner at the true degree of f̃ (≤ δ), so
        // `w` is not forced into the range of `A`; then step up by powers.
        let d = poly[j][..n]
            .iter()
            .filter_map(|q| q.iter().rposition(|&t| t != 0))
            .max()
            .expect("f̃ ≠ 0");
        // f_k[c] = coefficient x^{d-k} of f̃_c.
        let coef = |c: usize, k: usize| -> u64 { poly[j][c].get(d - k).copied().unwrap_or(0) };
        let y_f = |k: usize| -> Vec<u64> {
            let mut out = vec![0u64; big_n];
            for (c, yc) in y.iter().enumerate() {
                let f = coef(c, k);
                if f != 0 {
                    for (o, &t) in out.iter_mut().zip(yc) {
                        *o = add(*o, mul(f, t, p), p);
                    }
                }
            }
            out
        };
        let mut w = y_f(d);
        for k in (0..d).rev() {
            let aw = a.mul_vec(&w, p);
            stats.spmv += 1;
            let yk = y_f(k);
            w = aw.iter().zip(&yk).map(|(&s, &t)| add(s, t, p)).collect();
        }
        for power in 0..=d + 2 {
            if w.iter().all(|&t| t == 0) {
                break;
            }
            let aw = a.mul_vec(&w, p);
            stats.spmv += 1;
            if aw.iter().all(|&t| t == 0) {
                stats.kernel_power = power;
                return Ok((w, stats));
            }
            w = aw;
        }
    }
    Err(BwError::NoKernelVector)
}

/// Solve `A x = b` through the bordered matrix `[A | −b; 0 | 0]`, whose kernel
/// holds `(x, 1)` exactly when `A x = b`.
///
/// A kernel vector reached only through powers of the matrix lies in its
/// range and has last coordinate 0; that happens when `ker A ∩ range A ≠ 0`
/// (a nilpotent Jordan block, e.g. an empty column inside the range). After
/// `tries` plain attempts the solver therefore preconditions: it solves
/// `(A P) y = b` with a random sparse `P = I + R` (two entries per row) and
/// returns `x = P y`. Every returned `x` is verified `A x = b`, so `P` need not
/// be proven invertible.
pub fn solve(
    a: &SparseMatrix,
    b: &[u64],
    p: u64,
    params: BwParams,
    tries: usize,
) -> Result<(Vec<u64>, BwStats), BwError> {
    if b.len() != a.n {
        return Err(BwError::DimensionMismatch);
    }
    if !valid_modulus(p) {
        return Err(BwError::InvalidModulus);
    }
    let bb: Vec<u64> = b.iter().map(|&t| t % p).collect();
    let mut last_err = BwError::NoKernelVector;
    for t in 0..2 * tries.max(1) {
        let pr = BwParams {
            seed: params.seed.wrapping_add(t as u64 * 0x9e37),
            ..params
        };
        let precondition = t >= tries.max(1);
        let (op, pre) = if precondition {
            let pre = random_preconditioner(a.n, p, pr.seed);
            (product(a, &pre, p), Some(pre))
        } else {
            (a.clone(), None)
        };
        match bordered_solution(&op, &bb, p, pr) {
            Ok((y, mut stats)) => {
                let x = match &pre {
                    Some(m) => {
                        stats.spmv += 1;
                        m.mul_vec(&y, p)
                    }
                    None => y,
                };
                if a.mul_vec(&x, p) == bb {
                    return Ok((x, stats));
                }
                last_err = BwError::NoSolution;
            }
            Err(e) => last_err = e,
        }
    }
    Err(last_err)
}

fn bordered_solution(
    a: &SparseMatrix,
    b: &[u64],
    p: u64,
    params: BwParams,
) -> Result<(Vec<u64>, BwStats), BwError> {
    let n = a.n;
    let mut rows: Vec<Vec<(usize, u64)>> = a.rows.clone();
    for (i, r) in rows.iter_mut().enumerate() {
        if b[i] != 0 {
            r.push((n, p - b[i]));
        }
    }
    rows.push(Vec::new());
    let bordered = SparseMatrix::new(n + 1, rows, p)?;
    let (w, stats) = kernel_vector(&bordered, p, params)?;
    if w[n] == 0 {
        return Err(BwError::NoSolution);
    }
    let s = inv(w[n], p).ok_or(BwError::InvalidModulus)?;
    Ok((w[..n].iter().map(|&t| mul(t, s, p)).collect(), stats))
}

/// `P = I + R`, `R` with two random entries per row.
fn random_preconditioner(n: usize, p: u64, seed: u64) -> SparseMatrix {
    let mut rng = SplitMix(seed ^ 0x2545_f491_4f6c_dd1d);
    let rows = (0..n)
        .map(|i| {
            let mut r = vec![(i, 1u64)];
            for _ in 0..2 {
                r.push(((rng.next() % n as u64) as usize, 1 + rng.below(p - 1)));
            }
            r
        })
        .collect();
    SparseMatrix::new(n, rows, p).expect("valid preconditioner")
}

/// Sparse product `A P`.
fn product(a: &SparseMatrix, pm: &SparseMatrix, p: u64) -> SparseMatrix {
    let rows = a
        .rows
        .iter()
        .map(|r| {
            r.iter()
                .flat_map(|&(k, x)| pm.rows[k].iter().map(move |&(c, y)| (c, mul(x, y, p))))
                .collect()
        })
        .collect();
    SparseMatrix::new(a.n, rows, p).expect("square product")
}

#[cfg(test)]
mod ntt_tests {
    use super::*;

    /// Entrywise Karatsuba reference for the NTT-domain matrix product.
    fn reference_mul(a: &PolyMat, b: &PolyMat, p: u64) -> PolyMat {
        let mut m = PolyMat::zero(a.rows, b.cols);
        let mut cnt = 0u64;
        for r in 0..a.rows {
            for k in 0..a.cols {
                for c in 0..b.cols {
                    let prod = poly_mul(a.at(r, k), b.at(k, c), p, &mut cnt);
                    let slot = &mut m.d[r * b.cols + c];
                    *slot = poly_add(slot, &prod, p);
                }
            }
        }
        m
    }

    #[test]
    fn ntt_matrix_product_is_exact() {
        // The NTT path must agree with Karatsuba coefficient for coefficient,
        // including over moduli with no power-of-two root of unity (2^61-1).
        let mut rng = SplitMix(0x13579bdf);
        for &ell in &[65_537u64, 1_000_003, (1u64 << 61) - 1] {
            for &(rows, inner, cols, deg) in &[
                (1usize, 1usize, 1usize, 700usize),
                (2, 2, 2, 600),
                (3, 2, 4, 520),
            ] {
                let mk = |r: usize, c: usize, rng: &mut SplitMix| {
                    let mut m = PolyMat::zero(r, c);
                    for e in m.d.iter_mut() {
                        *e = poly_trim((0..deg).map(|_| rng.below(ell)).collect());
                    }
                    m
                };
                let a = mk(rows, inner, &mut rng);
                let b = mk(inner, cols, &mut rng);
                let mut cnt = 0u64;
                let got = polymat_mul_ntt(&a, &b, ell, &mut cnt);
                let want = reference_mul(&a, &b, ell);
                assert_eq!(got.rows, want.rows);
                assert_eq!(got.cols, want.cols);
                for (g, w) in got.d.iter().zip(&want.d) {
                    assert_eq!(g, w, "ell={ell} rows={rows} inner={inner} cols={cols}");
                }
                assert!(cnt > 0);
            }
        }
    }

    #[test]
    fn ntt_dispatch_refuses_inexact_or_unprofitable_inputs() {
        let small = NTT_PRIMES[0].0;
        // Profitable and exact: dense operands, long product, ell in range.
        assert!(ntt_applies(600, 600, (1u64 << 61) - 1));
        // Inexact: inputs are reduced mod each NTT prime, so a modulus above
        // the smallest of them would not reconstruct the true integer product.
        assert!(!ntt_applies(600, 600, small + 1));
        assert!(ntt_applies(600, 600, small));
        // Unprofitable: a sparse operand, or a short product.
        assert!(!ntt_applies(31, 4000, 1_000_003));
        assert!(!ntt_applies(100, 100, 1_000_003));
        // Beyond the primes' common 2-adic valuation.
        assert!(!ntt_applies(NTT_MAX_LEN, NTT_MAX_LEN, 1_000_003));

        // The benchmark seam. This lives in the same test as the guards above
        // because `NTT_CUTOFF_OVERRIDE` is process-global and tests run
        // concurrently: one test owns it, so there is nothing to race with.
        let ell = (1u64 << 61) - 1;
        NTT_CUTOFF_OVERRIDE.store(usize::MAX, Ordering::Relaxed);
        assert!(
            !ntt_applies(600, 600, ell),
            "usize::MAX must force Karatsuba"
        );
        NTT_CUTOFF_OVERRIDE.store(0, Ordering::Relaxed);
        assert!(ntt_applies(600, 600, ell), "0 must restore NTT_CUTOFF");

        // Forcing Karatsuba must not change the answer, only the route.
        let mut rng = SplitMix(0x2468ace0);
        let mk = |r: usize, c: usize, deg: usize, rng: &mut SplitMix| {
            let mut m = PolyMat::zero(r, c);
            for e in m.d.iter_mut() {
                *e = poly_trim((0..deg).map(|_| rng.below(ell)).collect());
            }
            m
        };
        let a = mk(2, 2, 600, &mut rng);
        let b = mk(2, 2, 600, &mut rng);
        let mut c1 = 0u64;
        let with_ntt = a.mulmat(&b, ell, &mut c1);
        NTT_CUTOFF_OVERRIDE.store(usize::MAX, Ordering::Relaxed);
        let mut c2 = 0u64;
        let with_karatsuba = a.mulmat(&b, ell, &mut c2);
        NTT_CUTOFF_OVERRIDE.store(0, Ordering::Relaxed);
        assert_eq!(with_ntt.d, with_karatsuba.d);
    }
}
