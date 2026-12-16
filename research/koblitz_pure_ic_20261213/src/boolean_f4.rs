//! Bit-packed `F_2` Boolean polynomial / Weil-descent Macaulay & MutantXL/F4 engine for Tracks K1-K4:
//! - Exact `F_2[x_0, ..., x_{V-1}] / <x_i^2 + x_i>` polynomial arithmetic (monomials as `u64` masks);
//! - Exact grevlex Macaulay / MutantXL degree-by-degree closure measuring **First-Fall Degree (FFD)**,
//!   **Solving / Closure Degree (`d_solv`)**, max Macaulay matrix dimensions (`rows x cols`), and
//!   counted `u64` word-XOR operations;
//! - **Track K1:** Chain-Free Symmetrized `S_4(e_1,e_2,e_3;x_R)` & `S_5(e_1,e_2,e_3,e_4;x_R)` vs
//!   Chained-`S_3`, Balanced-Tree `S_3`, and Binary Artin-Schreier Collapse (`Bin_2T_AS_Sym`);
//! - **Track K3:** Type-II Optimal Normal Basis (`ONB-II`) vs Polynomial Basis Weil-descent equation
//!   density, FFD, `d_solv`, and XOR work (including `ECC2K-130` `n = 131` density certification!) +
//!   Cyclotomic Frobenius-window vs Prefix subspace control;
//! - **Track K4:** Target-Free Precomputed Relative Macaulay Basis reuse across `K` targets +
//!   Fixed-`n` Surplus `(m*l - n)` Hybrid-Guess degree separation!

use std::collections::{BTreeMap, HashMap};

use crate::gf2n::{Gf2n, Gf2n131, OnbType2};

/// Boolean polynomial over `F_2[x_0..x_{V-1}] / <x_i^2 + x_i>` represented as a sorted (ascending)
/// list of distinct `u64` monomial bitmasks (`0` = constant `1`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BoolPoly {
    pub terms: Vec<u64>,
}

impl BoolPoly {
    pub fn zero() -> Self {
        Self { terms: Vec::new() }
    }

    pub fn one() -> Self {
        Self { terms: vec![0] }
    }

    pub fn var(idx: usize) -> Self {
        debug_assert!(idx < 64);
        Self {
            terms: vec![1u64 << idx],
        }
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn degree(&self) -> usize {
        self.terms
            .iter()
            .map(|m| m.count_ones() as usize)
            .max()
            .unwrap_or(0)
    }

    pub fn add(&self, other: &Self) -> Self {
        let mut out = Vec::with_capacity(self.terms.len() + other.terms.len());
        let (mut i, mut j) = (0, 0);
        while i < self.terms.len() && j < other.terms.len() {
            match self.terms[i].cmp(&other.terms[j]) {
                std::cmp::Ordering::Less => {
                    out.push(self.terms[i]);
                    i += 1;
                }
                std::cmp::Ordering::Greater => {
                    out.push(other.terms[j]);
                    j += 1;
                }
                std::cmp::Ordering::Equal => {
                    i += 1;
                    j += 1;
                }
            }
        }
        out.extend_from_slice(&self.terms[i..]);
        out.extend_from_slice(&other.terms[j..]);
        Self { terms: out }
    }

    pub fn add_assign(&mut self, other: &Self) {
        *self = self.add(other);
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut raw = Vec::with_capacity(self.terms.len() * other.terms.len());
        for &a in &self.terms {
            for &b in &other.terms {
                raw.push(a | b);
            }
        }
        raw.sort_unstable();
        let mut out = Vec::with_capacity(raw.len());
        let mut idx = 0;
        while idx < raw.len() {
            let m = raw[idx];
            let mut cnt = 1usize;
            while idx + cnt < raw.len() && raw[idx + cnt] == m {
                cnt += 1;
            }
            if cnt % 2 == 1 {
                out.push(m);
            }
            idx += cnt;
        }
        Self { terms: out }
    }

    pub fn eval(&self, assignment: u64) -> u64 {
        let mut acc = 0u64;
        for &m in &self.terms {
            if (assignment & m) == m {
                acc ^= 1;
            }
        }
        acc
    }
}

/// Element of `F_{2^n}` whose `n` coordinates are Boolean polynomials (`BoolPoly`), supporting
/// Weil descent in either Polynomial Basis (`BasisMode::Poly`) or Type-II Optimal Normal Basis
/// (`BasisMode::OnbType2`).
#[derive(Clone, Debug)]
pub struct PolyGf2nElem {
    pub coords: Vec<BoolPoly>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BasisMode {
    Poly,
    OnbType2,
}

impl PolyGf2nElem {
    pub fn zero(n: usize) -> Self {
        Self {
            coords: vec![BoolPoly::zero(); n],
        }
    }

    pub fn from_const(val: u64, n: usize) -> Self {
        let mut coords = vec![BoolPoly::zero(); n];
        for (i, c) in coords.iter_mut().enumerate() {
            if ((val >> i) & 1) != 0 {
                *c = BoolPoly::one();
            }
        }
        Self { coords }
    }

    /// Symbolic element `sum_{j=0}^{basis_vecs.len()-1} x_{var_offset + j} * basis_vecs[j]`.
    pub fn from_subspace(basis_vecs: &[u64], var_offset: usize, n: usize) -> Self {
        let mut coords = vec![BoolPoly::zero(); n];
        for (j, &bv) in basis_vecs.iter().enumerate() {
            let v = BoolPoly::var(var_offset + j);
            for (bit, c) in coords.iter_mut().enumerate() {
                if ((bv >> bit) & 1) != 0 {
                    c.add_assign(&v);
                }
            }
        }
        Self { coords }
    }

    pub fn add(&self, other: &Self) -> Self {
        Self {
            coords: self
                .coords
                .iter()
                .zip(other.coords.iter())
                .map(|(a, b)| a.add(b))
                .collect(),
        }
    }

    /// Exact squaring in `F_{2^n}` (`(sum a_i e_i)^2 = sum a_i e_i^2` since `a_i^2 = a_i` in `F_2`!).
    /// Notice squaring is ALWAYS degree-preserving (linear!) in Boolean coordinates!
    pub fn sqr(&self, field: &Gf2n, onb: Option<&OnbType2>) -> Self {
        let n = field.n;
        let mut out = vec![BoolPoly::zero(); n];
        if onb.is_some() {
            // In ONB-II: squaring is a 0-gate cyclic shift `out[(i+1) % n] = coords[i]`!
            for i in 0..n {
                out[(i + 1) % n] = self.coords[i].clone();
            }
        } else {
            for i in 0..n {
                if self.coords[i].is_zero() {
                    continue;
                }
                let sq = field.sqr_raw(1u64 << i);
                for (bit, o) in out.iter_mut().enumerate() {
                    if ((sq >> bit) & 1) != 0 {
                        o.add_assign(&self.coords[i]);
                    }
                }
            }
        }
        Self { coords: out }
    }

    /// Exact multiplication in `F_{2^n}` in either Polynomial Basis or ONB-II.
    pub fn mul(&self, other: &Self, field: &Gf2n, onb: Option<&OnbType2>) -> Self {
        let n = field.n;
        let mut out = vec![BoolPoly::zero(); n];
        if let Some(o) = onb {
            for k in 0..n {
                let mut acc = BoolPoly::zero();
                for &(i, j) in &o.mul_pairs {
                    let a = &self.coords[(i + k) % n];
                    let b = &other.coords[(j + k) % n];
                    if !a.is_zero() && !b.is_zero() {
                        acc.add_assign(&a.mul(b));
                    }
                }
                out[k] = acc;
            }
        } else {
            for i in 0..n {
                if self.coords[i].is_zero() {
                    continue;
                }
                for j in 0..n {
                    if other.coords[j].is_zero() {
                        continue;
                    }
                    let prod_poly = self.coords[i].mul(&other.coords[j]);
                    if prod_poly.is_zero() {
                        continue;
                    }
                    let basis_prod = field.mul_raw(1u64 << i, 1u64 << j);
                    for (bit, o) in out.iter_mut().enumerate() {
                        if ((basis_prod >> bit) & 1) != 0 {
                            o.add_assign(&prod_poly);
                        }
                    }
                }
            }
        }
        Self { coords: out }
    }

    /// Exact Weil descent of `S_3(A, B, C) = (A*B + A*C + B*C)^2 + A*B*C + 1 = 0`.
    /// Note: constant `1` in ONB-II is the all-ones vector `(1, 1, ..., 1)`!
    pub fn semaev_s3(a: &Self, b: &Self, c: &Self, field: &Gf2n, onb: Option<&OnbType2>) -> Self {
        let ab = a.mul(b, field, onb);
        let ac = a.mul(c, field, onb);
        let bc = b.mul(c, field, onb);
        let e2 = ab.add(&ac).add(&bc);
        let e2_sq = e2.sqr(field, onb);
        let e3 = ab.mul(c, field, onb);
        let one_val = if onb.is_some() { field.mask } else { 1u64 };
        let one = Self::from_const(one_val, field.n);
        e2_sq.add(&e3).add(&one)
    }

    /// Exact Weil descent of symmetrized `S_4(E1, E3, E4) = (E3^2 + E1^2)^2 + (E3^2 + E1^2*E4)*(E4 + 1)`
    /// given `(e1, e2, e3)` of `(x1, x2, x3)` and constant target `x_R`!
    pub fn semaev_s4_sym(
        e1: &Self,
        e2: &Self,
        e3: &Self,
        xr: &Self,
        field: &Gf2n,
        onb: Option<&OnbType2>,
    ) -> Self {
        let one_val = if onb.is_some() { field.mask } else { 1u64 };
        let one = Self::from_const(one_val, field.n);
        let big_e1 = e1.add(xr);
        let big_e3 = e3.add(&e2.mul(xr, field, onb));
        let big_e4 = e3.mul(xr, field, onb);
        let e1_2 = big_e1.sqr(field, onb);
        let e3_2 = big_e3.sqr(field, onb);
        let t1 = e3_2.add(&e1_2).sqr(field, onb);
        let t2 = e3_2
            .add(&e1_2.mul(&big_e4, field, onb))
            .mul(&big_e4.add(&one), field, onb);
        t1.add(&t2)
    }
}

/// Metrics returned by the exact bit-packed `F_2` Macaulay / MutantXL / F4 solver.
#[derive(Clone, Debug)]
pub struct MacaulayReport {
    pub num_vars: usize,
    pub num_eqs: usize,
    pub input_max_deg: usize,
    pub total_input_monomials: usize,
    pub first_fall_degree: Option<usize>,
    pub solving_degree: usize,
    pub max_rows: usize,
    pub max_cols: usize,
    pub xor_word_ops: u64,
    pub status: String, // "SOLVED_UNIQUE", "UNSAT", "UNDERDETERMINED", "CAP_REACHED"
    pub solution: Option<u64>,
}

/// Monomial ordering key: graded reverse lexicographic (total degree ascending, then mask ascending).
fn grevlex_key(m: u64) -> (u32, u64) {
    (m.count_ones(), m)
}

/// Dense bit-packed row-echelon engine over `F_2` with exact `u64` word-XOR counting.
struct BitEchelon {
    monomials: Vec<u64>, // descending order (col 0 = highest monomial)
    mon_to_col: HashMap<u64, usize>,
    pivots: BTreeMap<usize, Vec<u64>>, // pivot_col -> bitset row
    words: usize,
    xor_word_ops: u64,
}

impl BitEchelon {
    fn new(monomials_asc: Vec<u64>) -> Self {
        let mut monomials = monomials_asc;
        monomials.sort_unstable_by_key(|a| std::cmp::Reverse(grevlex_key(*a)));
        monomials.dedup();
        let mut mon_to_col = HashMap::with_capacity(monomials.len() * 2);
        for (idx, &m) in monomials.iter().enumerate() {
            mon_to_col.insert(m, idx);
        }
        let words = monomials.len().div_ceil(64).max(1);
        Self {
            monomials,
            mon_to_col,
            pivots: BTreeMap::new(),
            words,
            xor_word_ops: 0,
        }
    }

    fn poly_to_row(&self, p: &BoolPoly) -> Vec<u64> {
        let mut row = vec![0u64; self.words];
        for &m in &p.terms {
            if let Some(&col) = self.mon_to_col.get(&m) {
                row[col / 64] |= 1u64 << (col % 64);
            }
        }
        row
    }

    fn first_set_bit(row: &[u64]) -> Option<usize> {
        for (wi, &w) in row.iter().enumerate() {
            if w != 0 {
                return Some(wi * 64 + w.trailing_zeros() as usize);
            }
        }
        None
    }

    /// Inserts `row`, returning `Some((pivot_col, reduced_degree))` if linearly independent.
    fn insert_row(&mut self, mut row: Vec<u64>) -> Option<(usize, usize)> {
        while let Some(col) = Self::first_set_bit(&row) {
            if let Some(piv_row) = self.pivots.get(&col) {
                let start_w = col / 64;
                for w in start_w..self.words {
                    row[w] ^= piv_row[w];
                }
                self.xor_word_ops += (self.words - start_w) as u64;
            } else {
                let deg = self.monomials[col].count_ones() as usize;
                self.pivots.insert(col, row);
                return Some((col, deg));
            }
        }
        None
    }

    /// Back-reduces all pivot rows so linear/constant relations are directly readable.
    fn rref_linear_and_const(&mut self) -> (bool, Vec<(usize, u64)>) {
        // Check if constant column (monomial == 0) is a pivot => UNSAT (1 == 0).
        if let Some(&const_col) = self.mon_to_col.get(&0) {
            if self.pivots.contains_key(&const_col) {
                return (true, Vec::new());
            }
        }
        // Back-substitute pivots of degree <= 1 from highest col down.
        let cols_desc: Vec<usize> = self.pivots.keys().copied().rev().collect();
        for &c in &cols_desc {
            if self.monomials[c].count_ones() > 1 {
                continue;
            }
            let piv_row = self.pivots[&c].clone();
            let upper_cols: Vec<usize> = self
                .pivots
                .keys()
                .copied()
                .filter(|&u| u < c && self.monomials[u].count_ones() <= 1)
                .collect();
            for u in upper_cols {
                let has_c = ((self.pivots[&u][c / 64] >> (c % 64)) & 1) != 0;
                if has_c {
                    let row = self.pivots.get_mut(&u).unwrap();
                    let start_w = c / 64;
                    for w in start_w..self.words {
                        row[w] ^= piv_row[w];
                    }
                    self.xor_word_ops += (self.words - start_w) as u64;
                }
            }
        }
        let mut solved_vars = Vec::new();
        let const_col = self.mon_to_col.get(&0).copied();
        for (&c, row) in &self.pivots {
            let m = self.monomials[c];
            if m.count_ones() == 1 {
                // Check that no other degree-1 variable bit is set in `row`.
                let mut pure_var = true;
                let mut rhs = 0u64;
                for (wi, &w) in row.iter().enumerate() {
                    let mut tmp = w;
                    while tmp != 0 {
                        let bit = tmp.trailing_zeros() as usize;
                        let col = wi * 64 + bit;
                        if col != c {
                            if Some(col) == const_col {
                                rhs = 1;
                            } else {
                                pure_var = false;
                            }
                        }
                        tmp &= tmp - 1;
                    }
                }
                if pure_var {
                    solved_vars.push((m.trailing_zeros() as usize, rhs));
                }
            }
        }
        (false, solved_vars)
    }

    fn export_polys(&self) -> Vec<BoolPoly> {
        let mut out = Vec::with_capacity(self.pivots.len());
        for row in self.pivots.values() {
            let mut terms = Vec::new();
            for (wi, &w) in row.iter().enumerate() {
                let mut tmp = w;
                while tmp != 0 {
                    let bit = tmp.trailing_zeros() as usize;
                    terms.push(self.monomials[wi * 64 + bit]);
                    tmp &= tmp - 1;
                }
            }
            terms.sort_unstable();
            out.push(BoolPoly { terms });
        }
        out
    }
}

/// Enumerates all square-free Boolean monomials of degree `<= max_deg` in `num_vars` variables.
fn enum_monomials(num_vars: usize, max_deg: usize) -> Vec<u64> {
    let mut out = vec![0u64];
    for d in 1..=max_deg.min(num_vars) {
        let mut comb = (1u64 << d) - 1;
        let limit = 1u64 << num_vars;
        while comb < limit {
            out.push(comb);
            // Gosper's hack for next k-combination
            let c = comb.isolate_lowest_one();
            let r = comb + c;
            comb = (((r ^ comb) >> 2) / c) | r;
        }
    }
    out
}

/// Runs exact degree-by-degree Macaulay / MutantXL closure on a Boolean polynomial system up to
/// `max_deg_cap`, recording exact FFD (first degree where a row drops strictly below its shift
/// degree), solving degree `d_solv`, max Macaulay dimensions, and `u64` word-XOR operations.
pub fn solve_boolean_macaulay(
    eqs: &[BoolPoly],
    num_vars: usize,
    max_deg_cap: usize,
) -> MacaulayReport {
    let non_zero: Vec<BoolPoly> = eqs.iter().filter(|p| !p.is_zero()).cloned().collect();
    let input_max_deg = non_zero.iter().map(|p| p.degree()).max().unwrap_or(0);
    let total_input_monomials = non_zero.iter().map(|p| p.terms.len()).sum();

    let mut ffd: Option<usize> = None;
    let mut max_rows = 0usize;
    let mut max_cols = 0usize;
    let mut total_xors = 0u64;

    // Degree-by-degree Macaulay with MutantXL feedback (lower-degree mutants re-multiplied).
    for d in input_max_deg.max(1)..=max_deg_cap {
        let mons = enum_monomials(num_vars, d);
        max_cols = max_cols.max(mons.len());
        let mut ech = BitEchelon::new(mons);
        let mut rows_inserted = 0usize;

        // Collect shifts of all input polynomials up to total degree `d`.
        let mut queue: Vec<(BoolPoly, usize)> = Vec::new();
        for p in &non_zero {
            let pd = p.degree();
            if pd <= d {
                queue.push((p.clone(), pd));
                let mult_deg = d - pd;
                if mult_deg > 0 {
                    for m in enum_monomials(num_vars, mult_deg) {
                        if m == 0 {
                            continue;
                        }
                        let shifted = p.mul(&BoolPoly { terms: vec![m] });
                        let sdeg = shifted.degree();
                        if sdeg <= d {
                            queue.push((shifted, sdeg));
                        }
                    }
                }
            }
        }

        // Process queue with MutantXL feedback: whenever a new pivot drops strictly below `shift_deg`,
        // record `ffd` and immediately multiply the mutant up to degree `d`!
        let mut q_idx = 0usize;
        let mut mutants_added = 0usize;
        while q_idx < queue.len() {
            let (poly, shift_deg) = queue[q_idx].clone();
            q_idx += 1;
            let row = ech.poly_to_row(&poly);
            rows_inserted += 1;
            if let Some((piv_col, red_deg)) = ech.insert_row(row) {
                if red_deg < shift_deg {
                    if ffd.is_none() {
                        ffd = Some(d);
                    }
                    // Extract mutant polynomial and shift up to degree `d` (capped for speed).
                    if red_deg < d && mutants_added < 256 {
                        mutants_added += 1;
                        let piv_row = &ech.pivots[&piv_col];
                        let mut m_terms = Vec::new();
                        for (wi, &w) in piv_row.iter().enumerate() {
                            let mut tmp = w;
                            while tmp != 0 {
                                let bit = tmp.trailing_zeros() as usize;
                                m_terms.push(ech.monomials[wi * 64 + bit]);
                                tmp &= tmp - 1;
                            }
                        }
                        m_terms.sort_unstable();
                        let mutant = BoolPoly { terms: m_terms };
                        let max_shift = (d - red_deg).min(1);
                        for v in 0..num_vars {
                            if max_shift >= 1 {
                                let shifted = mutant.mul(&BoolPoly::var(v));
                                let sdeg = shifted.degree();
                                if sdeg <= d {
                                    queue.push((shifted, sdeg));
                                }
                            }
                        }
                    }
                }
            }
        }
        max_rows = max_rows.max(rows_inserted);
        let (unsat, solved_vars) = ech.rref_linear_and_const();
        total_xors += ech.xor_word_ops;

        if unsat {
            return MacaulayReport {
                num_vars,
                num_eqs: non_zero.len(),
                input_max_deg,
                total_input_monomials,
                first_fall_degree: ffd,
                solving_degree: d,
                max_rows,
                max_cols,
                xor_word_ops: total_xors,
                status: "UNSAT".to_string(),
                solution: None,
            };
        }
        if solved_vars.len() == num_vars {
            let mut sol = 0u64;
            for (v, val) in solved_vars {
                if val != 0 {
                    sol |= 1u64 << v;
                }
            }
            // Verify solution satisfies every input equation!
            let ok = non_zero.iter().all(|p| p.eval(sol) == 0);
            if ok {
                return MacaulayReport {
                    num_vars,
                    num_eqs: non_zero.len(),
                    input_max_deg,
                    total_input_monomials,
                    first_fall_degree: ffd,
                    solving_degree: d,
                    max_rows,
                    max_cols,
                    xor_word_ops: total_xors,
                    status: "SOLVED_UNIQUE".to_string(),
                    solution: Some(sol),
                };
            }
        }
    }

    MacaulayReport {
        num_vars,
        num_eqs: non_zero.len(),
        input_max_deg,
        total_input_monomials,
        first_fall_degree: ffd,
        solving_degree: max_deg_cap,
        max_rows,
        max_cols,
        xor_word_ops: total_xors,
        status: "CAP_REACHED".to_string(),
        solution: None,
    }
}

/// **Track K4 (`binary-koblitz.md §E.2`)**: Precomputed Target-Free Relative Macaulay Basis
/// for the target-free link `S_3(x_1, x_2, u) = 0` (`I_free`), reusable across `K` targets `x_R`!
pub struct PrecomputedTargetFreeBasis {
    pub num_vars: usize,
    pub precomp_deg: usize,
    pub reduced_free_polys: Vec<BoolPoly>,
    pub precomp_xor_word_ops: u64,
}

impl PrecomputedTargetFreeBasis {
    /// Precomputes the reduced echelon basis of `free_eqs` up to degree `precomp_deg` ONCE.
    pub fn build(free_eqs: &[BoolPoly], num_vars: usize, precomp_deg: usize) -> Self {
        let mons = enum_monomials(num_vars, precomp_deg);
        let mut ech = BitEchelon::new(mons);
        for p in free_eqs {
            if p.is_zero() {
                continue;
            }
            let pd = p.degree();
            if pd <= precomp_deg {
                let r0 = ech.poly_to_row(p);
                let _ = ech.insert_row(r0);
                let md = precomp_deg - pd;
                if md > 0 {
                    for m in enum_monomials(num_vars, md) {
                        if m == 0 {
                            continue;
                        }
                        let sh = p.mul(&BoolPoly { terms: vec![m] });
                        if sh.degree() <= precomp_deg {
                            let row = ech.poly_to_row(&sh);
                            let _ = ech.insert_row(row);
                        }
                    }
                }
            }
        }
        let reduced_free_polys = ech.export_polys();
        Self {
            num_vars,
            precomp_deg,
            reduced_free_polys,
            precomp_xor_word_ops: ech.xor_word_ops,
        }
    }

    /// Specializes the precomputed target-free echelon table to a new target link `target_eqs`
    /// without re-reducing the target-free equations!
    pub fn solve_target(&self, target_eqs: &[BoolPoly], max_deg_cap: usize) -> MacaulayReport {
        // Seed echelon table directly from already-reduced `reduced_free_polys` (each has a distinct
        // leading monomial => O(1) pivot insertion with 0 XORs at `d == precomp_deg`!), then insert
        // shifts of `target_eqs` only.
        let d = self.precomp_deg.min(max_deg_cap);
        let mons = enum_monomials(self.num_vars, d);
        let mut ech = BitEchelon::new(mons);
        // Zero-XOR direct load of precomputed pivots!
        for p in &self.reduced_free_polys {
            if p.degree() <= d {
                let row = ech.poly_to_row(p);
                if let Some(col) = BitEchelon::first_set_bit(&row) {
                    ech.pivots.insert(col, row);
                }
            }
        }
        let mut rows_inserted = ech.pivots.len();
        let mut ffd = None;
        for p in target_eqs {
            if p.is_zero() {
                continue;
            }
            let pd = p.degree();
            if pd <= d {
                let r0 = ech.poly_to_row(p);
                rows_inserted += 1;
                if let Some((_, rd)) = ech.insert_row(r0) {
                    if rd < pd && ffd.is_none() {
                        ffd = Some(d);
                    }
                }
                let md = d - pd;
                if md > 0 {
                    for m in enum_monomials(self.num_vars, md) {
                        if m == 0 {
                            continue;
                        }
                        let sh = p.mul(&BoolPoly { terms: vec![m] });
                        let sdeg = sh.degree();
                        if sdeg <= d {
                            let row = ech.poly_to_row(&sh);
                            rows_inserted += 1;
                            if let Some((_, rd)) = ech.insert_row(row) {
                                if rd < sdeg && ffd.is_none() {
                                    ffd = Some(d);
                                }
                            }
                        }
                    }
                }
            }
        }
        let (unsat, solved_vars) = ech.rref_linear_and_const();
        if unsat {
            return MacaulayReport {
                num_vars: self.num_vars,
                num_eqs: self.reduced_free_polys.len() + target_eqs.len(),
                input_max_deg: d,
                total_input_monomials: 0,
                first_fall_degree: ffd,
                solving_degree: d,
                max_rows: rows_inserted,
                max_cols: ech.monomials.len(),
                xor_word_ops: ech.xor_word_ops,
                status: "UNSAT".to_string(),
                solution: None,
            };
        }
        if solved_vars.len() == self.num_vars {
            let mut sol = 0u64;
            for (v, val) in solved_vars {
                if val != 0 {
                    sol |= 1u64 << v;
                }
            }
            let ok = self
                .reduced_free_polys
                .iter()
                .chain(target_eqs.iter())
                .all(|p| p.eval(sol) == 0);
            if ok {
                return MacaulayReport {
                    num_vars: self.num_vars,
                    num_eqs: self.reduced_free_polys.len() + target_eqs.len(),
                    input_max_deg: d,
                    total_input_monomials: 0,
                    first_fall_degree: ffd,
                    solving_degree: d,
                    max_rows: rows_inserted,
                    max_cols: ech.monomials.len(),
                    xor_word_ops: ech.xor_word_ops,
                    status: "SOLVED_UNIQUE".to_string(),
                    solution: Some(sol),
                };
            }
        }
        // Fallback to higher degree if needed.
        let mut combined = self.reduced_free_polys.clone();
        combined.extend_from_slice(target_eqs);
        let mut rep = solve_boolean_macaulay(&combined, self.num_vars, max_deg_cap);
        rep.xor_word_ops += ech.xor_word_ops;
        rep
    }
}

/// **Track K3 (`ECC2K-130`, `n = 131`) Exact Bilinear Weil-Descent Density Census**:
/// Compares the exact nonzero quadratic monomial density of `x * y` (and `S_3(x, y, x_R)`)
/// over `F_{2^131}` in:
/// - Standard polynomial basis `z^131 + z^13 + z^2 + z + 1` on prefix `V_poly = span{1, z, ..., z^{l-1}}`, vs
/// - Type-II Optimal Normal Basis (`2*131 + 1 = 263` prime) on cyclotomic window `V_onb = span{beta_0, ..., beta_{l-1}}`!
#[derive(Clone, Debug)]
pub struct Ecc2k130DensityReport {
    pub n: usize,
    pub ell: usize,
    pub poly_total_quad_terms: usize,
    pub onb_total_quad_terms: usize,
    pub poly_avg_terms_per_eq: f64,
    pub onb_avg_terms_per_eq: f64,
    pub poly_nonzero_eqs: usize,
    pub onb_nonzero_eqs: usize,
    pub onb_mul_complexity: usize,
    pub density_ratio_poly_over_onb: f64,
}

pub fn audit_ecc2k130_onb_vs_poly_density(ell: usize) -> Ecc2k130DensityReport {
    let n = Gf2n131::N;
    assert!(ell <= n);
    let onb = OnbType2::new(n);

    // 1. Polynomial basis `z^131 + z^13 + z^2 + z + 1`: compute exact quadratic term count of
    // `(sum_{i=0}^{l-1} a_i z^i) * (sum_{j=0}^{l-1} b_j z^j)` across all 131 output coordinates!
    let mut poly_counts = vec![0usize; n];
    for i in 0..ell {
        let zi = Gf2n131::from_bit(i);
        for j in 0..ell {
            let zj = Gf2n131::from_bit(j);
            let prod = zi.mul(zj);
            for (k, cnt) in poly_counts.iter_mut().enumerate() {
                if prod.get_bit(k) != 0 {
                    *cnt += 1;
                }
            }
        }
    }
    let poly_total_quad_terms: usize = poly_counts.iter().sum();
    let poly_nonzero_eqs = poly_counts.iter().filter(|&&c| c > 0).count();

    // 2. ONB-II (`2*131 + 1 = 263` prime): count exact quadratic terms `(i, j) in [0..l) x [0..l)`
    // contributing to each coordinate `k in 0..131` of `x * y`!
    let mut onb_counts = vec![0usize; n];
    for k in 0..n {
        let mut c = 0usize;
        for &(di, dj) in &onb.mul_pairs {
            let i = (di + k) % n;
            let j = (dj + k) % n;
            if i < ell && j < ell {
                c += 1;
            }
        }
        onb_counts[k] = c;
    }
    let onb_total_quad_terms: usize = onb_counts.iter().sum();
    let onb_nonzero_eqs = onb_counts.iter().filter(|&&c| c > 0).count();

    Ecc2k130DensityReport {
        n,
        ell,
        poly_total_quad_terms,
        onb_total_quad_terms,
        poly_avg_terms_per_eq: poly_total_quad_terms as f64 / n as f64,
        onb_avg_terms_per_eq: onb_total_quad_terms as f64 / n as f64,
        poly_nonzero_eqs,
        onb_nonzero_eqs,
        onb_mul_complexity: onb.mul_pairs.len(),
        density_ratio_poly_over_onb: if onb_total_quad_terms > 0 {
            poly_total_quad_terms as f64 / onb_total_quad_terms as f64
        } else {
            0.0
        },
    }
}
