use std::collections::BTreeMap;
use std::env;
use std::io::{self, BufWriter, Write};

const P: u64 = 2_147_483_647;
const A: u64 = 2_147_483_644;
const B: u64 = 21;
const G_X: u64 = 1_391_443_431;
const G17_X: u64 = 1_960_828_035;
const DEPTHS: [usize; 3] = [1, 2, 4];

#[derive(Clone, Copy, Default)]
struct Work {
    add: u128,
    mul: u128,
    inv: u128,
}

impl Work {
    fn delta(self, old: Self) -> Self {
        Self {
            add: self.add - old.add,
            mul: self.mul - old.mul,
            inv: self.inv - old.inv,
        }
    }
}

#[derive(Default)]
struct Ledger {
    work: Work,
    peak_factor_rank: usize,
    peak_factor_scalars: usize,
    peak_pending_scalars: usize,
    peak_core_scalars: usize,
    norm_matrix_scalars: usize,
    offdiag_workspace: usize,
    block_workspace: usize,
    trace_workspace: usize,
}

fn add_raw(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= P {
        s - P
    } else {
        s
    }
}

fn neg_raw(a: u64) -> u64 {
    if a == 0 {
        0
    } else {
        P - a
    }
}

fn sub_raw(a: u64, b: u64) -> u64 {
    add_raw(a, neg_raw(b))
}

fn mul_raw(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % P as u128) as u64
}

fn pow_raw(mut a: u64, mut e: u64) -> u64 {
    let mut out = 1;
    while e != 0 {
        if e & 1 == 1 {
            out = mul_raw(out, a);
        }
        a = mul_raw(a, a);
        e >>= 1;
    }
    out
}

fn fadd(a: u64, b: u64, l: &mut Ledger) -> u64 {
    l.work.add += 1;
    add_raw(a, b)
}

fn fsub(a: u64, b: u64, l: &mut Ledger) -> u64 {
    l.work.add += 1;
    sub_raw(a, b)
}

fn fmul(a: u64, b: u64, l: &mut Ledger) -> u64 {
    l.work.mul += 1;
    mul_raw(a, b)
}

fn finv(a: u64, l: &mut Ledger) -> u64 {
    assert_ne!(a, 0);
    l.work.inv += 1;
    pow_raw(a, P - 2)
}

#[derive(Clone, Default)]
struct Sparse<const N: usize> {
    terms: BTreeMap<[u8; N], u64>,
}

impl<const N: usize> Sparse<N> {
    fn zero() -> Self {
        Self::default()
    }

    fn constant(c: u64) -> Self {
        let mut out = Self::zero();
        if c != 0 {
            out.terms.insert([0; N], c);
        }
        out
    }

    fn variable(i: usize) -> Self {
        let mut e = [0; N];
        e[i] = 1;
        let mut out = Self::zero();
        out.terms.insert(e, 1);
        out
    }

    fn plus(&self, rhs: &Self, l: &mut Ledger) -> Self {
        let mut out = self.clone();
        for (&e, &c) in &rhs.terms {
            let v = fadd(out.terms.get(&e).copied().unwrap_or(0), c, l);
            if v == 0 {
                out.terms.remove(&e);
            } else {
                out.terms.insert(e, v);
            }
        }
        out
    }

    fn neg(&self) -> Self {
        Self {
            terms: self.terms.iter().map(|(&e, &c)| (e, neg_raw(c))).collect(),
        }
    }

    fn minus(&self, rhs: &Self, l: &mut Ledger) -> Self {
        self.plus(&rhs.neg(), l)
    }

    fn scale(&self, c: u64, l: &mut Ledger) -> Self {
        if c == 0 {
            return Self::zero();
        }
        if c == 1 {
            return self.clone();
        }
        Self {
            terms: self
                .terms
                .iter()
                .filter_map(|(&e, &v)| {
                    let w = fmul(c, v, l);
                    (w != 0).then_some((e, w))
                })
                .collect(),
        }
    }

    fn times(&self, rhs: &Self, l: &mut Ledger) -> Self {
        let mut out = BTreeMap::new();
        for (&a, &ca) in &self.terms {
            for (&b, &cb) in &rhs.terms {
                let mut e = [0; N];
                for i in 0..N {
                    e[i] = a[i].checked_add(b[i]).expect("formal exponent overflow");
                }
                let product = fmul(ca, cb, l);
                let value = fadd(out.get(&e).copied().unwrap_or(0), product, l);
                if value == 0 {
                    out.remove(&e);
                } else {
                    out.insert(e, value);
                }
            }
        }
        Self { terms: out }
    }
}

type P5 = Sparse<5>;

fn pair_coefficients(s: &P5, q: &P5, l: &mut Ledger) -> [P5; 3] {
    let c2 = s.times(s, l).minus(&q.scale(4, l), l);
    let qa = q.plus(&P5::constant(A), l);
    let c1 = s
        .times(&qa, l)
        .plus(&P5::constant(mul_raw(2, B)), l)
        .scale(neg_raw(2), l);
    let qma = q.minus(&P5::constant(A), l);
    let c0 = qma.times(&qma, l).minus(&s.scale(mul_raw(4, B), l), l);
    [c0, c1, c2]
}

fn vec_sub(a: &[P5], b: &[P5], l: &mut Ledger) -> Vec<P5> {
    let size = a.len().max(b.len());
    (0..size)
        .map(|i| {
            a.get(i)
                .cloned()
                .unwrap_or_else(P5::zero)
                .minus(b.get(i).unwrap_or(&P5::zero()), l)
        })
        .collect()
}

fn vec_scale(a: &[P5], c: &P5, l: &mut Ledger) -> Vec<P5> {
    a.iter().map(|v| v.times(c, l)).collect()
}

fn convolution(a: &[P5], b: &[P5], l: &mut Ledger) -> Vec<P5> {
    let mut out = vec![P5::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = out[i + j].plus(&x.times(y, l), l);
        }
    }
    out
}

fn s4_coefficients(pair: &[P5; 3], r: &P5, l: &mut Ledger) -> Vec<P5> {
    let r2 = r.times(r, l);
    let b2 = vec![r2.clone(), r.scale(neg_raw(2), l), P5::constant(1)];
    let b1 = vec![
        r.scale(A, l)
            .plus(&P5::constant(mul_raw(2, B)), l)
            .scale(neg_raw(2), l),
        r2.plus(&P5::constant(A), l).scale(neg_raw(2), l),
        r.scale(neg_raw(2), l),
    ];
    let b0 = vec![
        P5::constant(mul_raw(A, A)).minus(&r.scale(mul_raw(4, B), l), l),
        r.scale(mul_raw(2, A), l)
            .plus(&P5::constant(mul_raw(4, B)), l)
            .neg(),
        r2,
    ];
    let at = vec_sub(
        &vec_scale(&b0, &pair[2], l),
        &vec_scale(&b2, &pair[0], l),
        l,
    );
    let bt = vec_sub(
        &vec_scale(&b1, &pair[2], l),
        &vec_scale(&b2, &pair[1], l),
        l,
    );
    let ct = vec_sub(
        &vec_scale(&b0, &pair[1], l),
        &vec_scale(&b1, &pair[0], l),
        l,
    );
    vec_sub(&convolution(&at, &at, l), &convolution(&bt, &ct, l), l)
}

fn sylvester(quartic: &[P5], quadratic: &[P5]) -> Vec<Vec<P5>> {
    let mut matrix = vec![vec![P5::zero(); 6]; 6];
    for shift in 0..2 {
        for i in 0..5 {
            matrix[shift][shift + i] = quartic[4 - i].clone();
        }
    }
    for shift in 0..4 {
        for i in 0..3 {
            matrix[2 + shift][shift + i] = quadratic[2 - i].clone();
        }
    }
    matrix
}

fn subset_determinant(matrix: &[Vec<P5>], l: &mut Ledger) -> P5 {
    let n = matrix.len();
    let mut states = vec![P5::zero(); 1 << n];
    states[0] = P5::constant(1);
    for mask in 0usize..(1usize << n) {
        let row = mask.count_ones() as usize;
        if row == n || states[mask].terms.is_empty() {
            continue;
        }
        for col in 0..n {
            if mask & (1 << col) != 0 || matrix[row][col].terms.is_empty() {
                continue;
            }
            let mut term = states[mask].times(&matrix[row][col], l);
            if (mask >> (col + 1)).count_ones() & 1 == 1 {
                term = term.neg();
            }
            let next = mask | (1 << col);
            states[next] = states[next].plus(&term, l);
        }
    }
    states[(1 << n) - 1].clone()
}

fn build_s5(l: &mut Ledger) -> P5 {
    let left = pair_coefficients(&P5::variable(0), &P5::variable(1), l);
    let right = pair_coefficients(&P5::variable(2), &P5::variable(3), l);
    let quartic = s4_coefficients(&right, &P5::variable(4), l);
    subset_determinant(&sylvester(&quartic, &left), l)
}

fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn dickson(n: usize, l: &mut Ledger) -> Vec<u64> {
    if n == 0 {
        return vec![2];
    }
    let mut d0 = vec![2];
    let mut d1 = vec![0, 1];
    for _ in 1..n {
        let mut next = vec![0; d1.len() + 1];
        next[1..].copy_from_slice(&d1);
        if next.len() < d0.len() {
            next.resize(d0.len(), 0);
        }
        for i in 0..d0.len() {
            next[i] = fsub(next[i], d0[i], l);
        }
        poly_trim(&mut next);
        d0 = d1;
        d1 = next;
    }
    d1
}

fn reduce(mut a: Vec<u64>, modulus: &[u64], l: &mut Ledger) -> Vec<u64> {
    let n = modulus.len() - 1;
    while a.len() > n {
        let degree = a.len() - 1;
        let c = a[degree];
        if c != 0 {
            let shift = degree - n;
            for j in 0..n {
                let product = fmul(c, modulus[j], l);
                a[shift + j] = fsub(a[shift + j], product, l);
            }
        }
        a.pop();
    }
    a.resize(n, 0);
    a
}

fn monomial(n: usize, degree: usize, modulus: &[u64], l: &mut Ledger) -> Vec<u64> {
    let mut a = vec![0; degree + 1];
    a[degree] = 1;
    let mut out = reduce(a, modulus, l);
    out.resize(n, 0);
    out
}

fn poly_mul_mod(a: &[u64], b: &[u64], modulus: &[u64], l: &mut Ledger) -> Vec<u64> {
    let n = modulus.len() - 1;
    let mut c = vec![0; a.len() + b.len().saturating_sub(1)];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            if y == 0 {
                continue;
            }
            let product = fmul(x, y, l);
            c[i + j] = fadd(c[i + j], product, l);
        }
    }
    let mut out = reduce(c, modulus, l);
    out.resize(n, 0);
    out
}

fn poly_eval(a: &[u64], x: u64, l: &mut Ledger) -> u64 {
    a.iter()
        .rev()
        .fold(0, |acc, &c| fadd(fmul(acc, x, l), c, l))
}

fn is_zero_vector(v: &[u64]) -> bool {
    v.iter().all(|&x| x == 0)
}

fn solve_span(basis: &[Vec<u64>], value: &[u64], l: &mut Ledger) -> Option<Vec<u64>> {
    let rows = value.len();
    let cols = basis.len();
    if cols == 0 {
        return is_zero_vector(value).then(Vec::new);
    }
    let mut a = vec![vec![0; cols + 1]; rows];
    for r in 0..rows {
        for c in 0..cols {
            a[r][c] = basis[c][r];
        }
        a[r][cols] = value[r];
    }
    let mut pivot_rows = vec![usize::MAX; cols];
    let mut row = 0;
    for col in 0..cols {
        let pivot = (row..rows).find(|&r| a[r][col] != 0)?;
        a.swap(row, pivot);
        let inv = finv(a[row][col], l);
        for j in col..=cols {
            a[row][j] = fmul(a[row][j], inv, l);
        }
        for r in 0..rows {
            if r == row || a[r][col] == 0 {
                continue;
            }
            let factor = a[r][col];
            for j in col..=cols {
                a[r][j] = fsub(a[r][j], fmul(factor, a[row][j], l), l);
            }
        }
        pivot_rows[col] = row;
        row += 1;
    }
    for r in row..rows {
        if a[r][..cols].iter().all(|&x| x == 0) && a[r][cols] != 0 {
            return None;
        }
    }
    Some((0..cols).map(|c| a[pivot_rows[c]][cols]).collect())
}

fn span_basis(columns: &[Vec<u64>], l: &mut Ledger) -> (Vec<Vec<u64>>, Vec<Vec<u64>>) {
    let mut basis: Vec<Vec<u64>> = Vec::new();
    let mut coords: Vec<Vec<u64>> = Vec::new();
    for column in columns {
        if let Some(c) = solve_span(&basis, column, l) {
            coords.push(c);
        } else {
            for old in &mut coords {
                old.push(0);
            }
            basis.push(column.clone());
            let mut c = vec![0; basis.len()];
            c[basis.len() - 1] = 1;
            coords.push(c);
        }
    }
    (basis, coords)
}

#[derive(Clone)]
struct Tensor {
    n: usize,
    left: Vec<Vec<u64>>,
    right: Vec<Vec<u64>>,
}

impl Tensor {
    fn zero(n: usize) -> Self {
        Self {
            n,
            left: Vec::new(),
            right: Vec::new(),
        }
    }

    fn one(n: usize, l: &mut Ledger) -> Self {
        let mut e = vec![0; n];
        e[0] = 1;
        Self::from_rank_one(e.clone(), e, l)
    }

    fn from_rank_one(left: Vec<u64>, right: Vec<u64>, l: &mut Ledger) -> Self {
        let n = left.len();
        if is_zero_vector(&left) || is_zero_vector(&right) {
            return Self::zero(n);
        }
        let out = Self {
            n,
            left: vec![left],
            right: vec![right],
        };
        out.observe(l);
        out
    }

    fn rank(&self) -> usize {
        self.left.len()
    }

    fn storage(&self) -> usize {
        2 * self.n * self.rank()
    }

    fn observe(&self, l: &mut Ledger) {
        l.peak_factor_rank = l.peak_factor_rank.max(self.rank());
        l.peak_factor_scalars = l.peak_factor_scalars.max(self.storage());
    }

    fn compress(n: usize, left: Vec<Vec<u64>>, right: Vec<Vec<u64>>, l: &mut Ledger) -> Self {
        let mut u = Vec::new();
        let mut v = Vec::new();
        for (a, b) in left.into_iter().zip(right) {
            if !is_zero_vector(&a) && !is_zero_vector(&b) {
                u.push(a);
                v.push(b);
            }
        }
        l.peak_pending_scalars = l.peak_pending_scalars.max(2 * n * u.len());
        if u.is_empty() {
            return Self::zero(n);
        }
        let (ub, uc) = span_basis(&u, l);
        let (vb, vc) = span_basis(&v, l);
        let mut core = vec![vec![0; vb.len()]; ub.len()];
        for t in 0..u.len() {
            for i in 0..ub.len() {
                if uc[t][i] == 0 {
                    continue;
                }
                for j in 0..vb.len() {
                    if vc[t][j] == 0 {
                        continue;
                    }
                    core[i][j] = fadd(core[i][j], fmul(uc[t][i], vc[t][j], l), l);
                }
            }
        }
        l.peak_core_scalars = l.peak_core_scalars.max(ub.len() * vb.len());
        let core_columns: Vec<Vec<u64>> = (0..vb.len())
            .map(|j| (0..ub.len()).map(|i| core[i][j]).collect())
            .collect();
        let (lc, xc) = span_basis(&core_columns, l);
        let rank = lc.len();
        if rank == 0 {
            return Self::zero(n);
        }
        let mut out_left = vec![vec![0; n]; rank];
        for k in 0..rank {
            for i in 0..ub.len() {
                for row in 0..n {
                    out_left[k][row] = fadd(out_left[k][row], fmul(ub[i][row], lc[k][i], l), l);
                }
            }
        }
        let mut out_right = vec![vec![0; n]; rank];
        for j in 0..vb.len() {
            for k in 0..rank {
                let c = xc[j][k];
                if c == 0 {
                    continue;
                }
                for row in 0..n {
                    out_right[k][row] = fadd(out_right[k][row], fmul(vb[j][row], c, l), l);
                }
            }
        }
        let out = Self {
            n,
            left: out_left,
            right: out_right,
        };
        out.observe(l);
        out
    }

    fn add_rank_one(&mut self, left: Vec<u64>, right: Vec<u64>, l: &mut Ledger) {
        if is_zero_vector(&left) || is_zero_vector(&right) {
            return;
        }
        let mut u = self.left.clone();
        let mut v = self.right.clone();
        u.push(left);
        v.push(right);
        *self = Self::compress(self.n, u, v, l);
    }

    fn plus(&self, rhs: &Self, l: &mut Ledger) -> Self {
        assert_eq!(self.n, rhs.n);
        let mut out = self.clone();
        for i in 0..rhs.rank() {
            out.add_rank_one(rhs.left[i].clone(), rhs.right[i].clone(), l);
        }
        out
    }

    fn scale(&self, c: u64, l: &mut Ledger) -> Self {
        if c == 0 || self.rank() == 0 {
            return Self::zero(self.n);
        }
        let mut out = self.clone();
        for column in &mut out.left {
            for x in column {
                *x = fmul(*x, c, l);
            }
        }
        out.observe(l);
        out
    }

    fn minus(&self, rhs: &Self, l: &mut Ledger) -> Self {
        self.plus(&rhs.scale(neg_raw(1), l), l)
    }

    fn times(&self, rhs: &Self, modulus: &[u64], l: &mut Ledger) -> Self {
        let mut out = Self::zero(self.n);
        for i in 0..self.rank() {
            for j in 0..rhs.rank() {
                let a = poly_mul_mod(&self.left[i], &rhs.left[j], modulus, l);
                let b = poly_mul_mod(&self.right[i], &rhs.right[j], modulus, l);
                out.add_rank_one(a, b, l);
            }
        }
        out
    }

    fn coefficient(&self, row: usize, col: usize, l: &mut Ledger) -> u64 {
        let mut out = 0;
        for i in 0..self.rank() {
            out = fadd(out, fmul(self.left[i][row], self.right[i][col], l), l);
        }
        out
    }

    fn evaluate(&self, x: u64, y: u64, l: &mut Ledger) -> u64 {
        let mut out = 0;
        for i in 0..self.rank() {
            let a = poly_eval(&self.left[i], x, l);
            let b = poly_eval(&self.right[i], y, l);
            out = fadd(out, fmul(a, b, l), l);
        }
        out
    }
}

fn binomial(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let mut out = 1u64;
    for i in 0..k.min(n - k) {
        out = out * (n - i) as u64 / (i + 1) as u64;
    }
    out % P
}

fn build_f_coefficients(
    formal: &P5,
    target: u64,
    fixed: u64,
    n: usize,
    modulus: &[u64],
    l: &mut Ledger,
) -> Vec<Tensor> {
    let mut out: Vec<Tensor> = Vec::new();
    for (&e, &coefficient) in &formal.terms {
        let sl = e[0] as usize;
        let ql = e[1] as usize;
        let sr = e[2] as usize;
        let qr = e[3] as usize;
        let tr = e[4] as u64;
        let target_part = fmul(coefficient, pow_raw(target, tr), l);
        for i in 0..=sl {
            let left_degree = ql + i;
            let mut left_scale = mul_raw(binomial(sl, i), pow_raw(fixed, (sl - i + ql) as u64));
            left_scale = fmul(left_scale, target_part, l);
            let mut left = monomial(n, left_degree, modulus, l);
            for x in &mut left {
                *x = fmul(*x, left_scale, l);
            }
            for j in 0..=sr {
                let right_degree = qr + j;
                let x4_degree = qr + sr - j;
                if out.len() <= x4_degree {
                    out.resize_with(x4_degree + 1, || Tensor::zero(n));
                }
                let mut right = monomial(n, right_degree, modulus, l);
                let c = binomial(sr, j);
                for x in &mut right {
                    *x = fmul(*x, c, l);
                }
                out[x4_degree].add_rank_one(left.clone(), right, l);
            }
        }
    }
    out
}

fn reduce_x4(coefficients: &[Tensor], modulus: &[u64], l: &mut Ledger) -> Vec<Tensor> {
    let n = modulus.len() - 1;
    let mut out = vec![Tensor::zero(n); n];
    for (degree, coefficient) in coefficients.iter().enumerate() {
        let reduction = monomial(n, degree, modulus, l);
        for i in 0..n {
            if reduction[i] != 0 {
                out[i] = out[i].plus(&coefficient.scale(reduction[i], l), l);
            }
        }
    }
    out
}

fn multiplication_matrix(
    coefficients: &[Tensor],
    modulus: &[u64],
    l: &mut Ledger,
) -> Vec<Vec<Tensor>> {
    let n = modulus.len() - 1;
    let reduced = reduce_x4(coefficients, modulus, l);
    let mut matrix = vec![vec![Tensor::zero(n); n]; n];
    for col in 0..n {
        for degree in 0..n {
            let power = monomial(n, degree + col, modulus, l);
            for row in 0..n {
                if power[row] != 0 {
                    matrix[row][col] =
                        matrix[row][col].plus(&reduced[degree].scale(power[row], l), l);
                }
            }
        }
    }
    let storage: usize = matrix
        .iter()
        .flat_map(|r| r.iter())
        .map(Tensor::storage)
        .sum();
    l.norm_matrix_scalars = l.norm_matrix_scalars.max(storage);
    matrix
}

fn permutations(n: usize) -> Vec<Vec<usize>> {
    fn visit(at: usize, p: &mut [usize], out: &mut Vec<Vec<usize>>) {
        if at == p.len() {
            out.push(p.to_vec());
            return;
        }
        for i in at..p.len() {
            p.swap(at, i);
            visit(at + 1, p, out);
            p.swap(at, i);
        }
    }
    let mut p: Vec<_> = (0..n).collect();
    let mut out = Vec::new();
    visit(0, &mut p, &mut out);
    out
}

fn norm_permutation(coefficients: &[Tensor], modulus: &[u64], l: &mut Ledger) -> Tensor {
    let matrix = multiplication_matrix(coefficients, modulus, l);
    let n = matrix.len();
    let mut determinant = Tensor::zero(n);
    for p in permutations(n) {
        let mut term = Tensor::one(n, l);
        for row in 0..n {
            term = term.times(&matrix[row][p[row]], modulus, l);
        }
        let inversions = (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .filter(|&(i, j)| p[i] > p[j])
            .count();
        if inversions & 1 == 1 {
            term = term.scale(neg_raw(1), l);
        }
        determinant = determinant.plus(&term, l);
    }
    determinant
}

fn trace_basis(n: usize, modulus: &[u64], l: &mut Ledger) -> Vec<u64> {
    (0..n)
        .map(|degree| {
            let mut trace = 0;
            for col in 0..n {
                let image = monomial(n, degree + col, modulus, l);
                trace = fadd(trace, image[col], l);
            }
            trace
        })
        .collect()
}

fn tensor_trace(q: &Tensor, traces: &[u64], l: &mut Ledger) -> u64 {
    let mut out = 0;
    for i in 0..q.rank() {
        let mut a = 0;
        let mut b = 0;
        for j in 0..q.n {
            a = fadd(a, fmul(q.left[i][j], traces[j], l), l);
            b = fadd(b, fmul(q.right[i][j], traces[j], l), l);
        }
        out = fadd(out, fmul(a, b, l), l);
    }
    out
}

fn acted_coefficient(
    q: &Tensor,
    input: usize,
    output: usize,
    modulus: &[u64],
    l: &mut Ledger,
) -> u64 {
    let n = q.n;
    let ia = input / n;
    let ib = input % n;
    let oa = output / n;
    let ob = output % n;
    let ma = monomial(n, ia, modulus, l);
    let mb = monomial(n, ib, modulus, l);
    let mut out = 0;
    for k in 0..q.rank() {
        let a = poly_mul_mod(&q.left[k], &ma, modulus, l);
        let b = poly_mul_mod(&q.right[k], &mb, modulus, l);
        out = fadd(out, fmul(a[oa], b[ob], l), l);
    }
    out
}

fn berlekamp_massey(sequence: &[u64], l: &mut Ledger) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut degree = 0usize;
    let mut shift = 1usize;
    let mut discrepancy_scale = 1u64;
    for index in 0..sequence.len() {
        let mut discrepancy = sequence[index];
        for j in 1..=degree {
            discrepancy = fadd(discrepancy, fmul(c[j], sequence[index - j], l), l);
        }
        if discrepancy == 0 {
            shift += 1;
            continue;
        }
        let old = c.clone();
        let factor = fmul(discrepancy, finv(discrepancy_scale, l), l);
        if c.len() < b.len() + shift {
            c.resize(b.len() + shift, 0);
        }
        for j in 0..b.len() {
            c[j + shift] = fsub(c[j + shift], fmul(factor, b[j], l), l);
        }
        if 2 * degree <= index {
            degree = index + 1 - degree;
            b = old;
            discrepancy_scale = discrepancy;
            shift = 1;
        } else {
            shift += 1;
        }
    }
    c.resize(degree + 1, 0);
    let mut polynomial = vec![0; degree + 1];
    for i in 0..=degree {
        polynomial[degree - i] = c[i];
    }
    polynomial
}

fn evaluate_tensor_polynomial(
    polynomial: &[u64],
    q: &Tensor,
    modulus: &[u64],
    l: &mut Ledger,
) -> Tensor {
    let mut out = Tensor::zero(q.n);
    for &c in polynomial.iter().rev() {
        out = out.times(q, modulus, l);
        if c != 0 {
            out = out.plus(&Tensor::one(q.n, l).scale(c, l), l);
        }
    }
    out
}

fn inverse_from_minpoly(
    polynomial: &[u64],
    q: &Tensor,
    modulus: &[u64],
    l: &mut Ledger,
) -> Option<Tensor> {
    if polynomial.first().copied().unwrap_or(0) == 0 {
        return None;
    }
    let mut out = Tensor::zero(q.n);
    for &c in polynomial[1..].iter().rev() {
        out = out.times(q, modulus, l);
        if c != 0 {
            out = out.plus(&Tensor::one(q.n, l).scale(c, l), l);
        }
    }
    Some(out.scale(neg_raw(finv(polynomial[0], l)), l))
}

struct Ranker {
    width: usize,
    rows: Vec<(usize, Vec<u64>)>,
}

impl Ranker {
    fn new(width: usize) -> Self {
        Self {
            width,
            rows: Vec::new(),
        }
    }

    fn add(&mut self, mut row: Vec<u64>, l: &mut Ledger) {
        assert_eq!(row.len(), self.width);
        for (pivot, basis) in &self.rows {
            let factor = row[*pivot];
            if factor == 0 {
                continue;
            }
            for j in *pivot..self.width {
                row[j] = fsub(row[j], fmul(factor, basis[j], l), l);
            }
        }
        let Some(pivot) = row.iter().position(|&x| x != 0) else {
            return;
        };
        let inv = finv(row[pivot], l);
        for x in &mut row[pivot..] {
            *x = fmul(*x, inv, l);
        }
        self.rows.push((pivot, row));
        self.rows.sort_by_key(|(p, _)| *p);
    }

    fn rank(&self) -> usize {
        self.rows.len()
    }
    fn storage(&self) -> usize {
        self.rows.len() * self.width
    }
}

fn offdiagonal_profile(q: &Tensor, modulus: &[u64], l: &mut Ledger) -> (Vec<usize>, Vec<usize>) {
    let size = q.n * q.n;
    let mut upper = Vec::new();
    let mut lower = Vec::new();
    for cut in 1..size {
        let mut up = Ranker::new(size - cut);
        for row in 0..cut {
            let values = (cut..size)
                .map(|col| acted_coefficient(q, col, row, modulus, l))
                .collect();
            up.add(values, l);
        }
        l.offdiag_workspace = l.offdiag_workspace.max(up.storage());
        upper.push(up.rank());
        let mut lo = Ranker::new(cut);
        for row in cut..size {
            let values = (0..cut)
                .map(|col| acted_coefficient(q, col, row, modulus, l))
                .collect();
            lo.add(values, l);
        }
        l.offdiag_workspace = l.offdiag_workspace.max(lo.storage());
        lower.push(lo.rank());
    }
    (upper, lower)
}

fn block_hankel_rank(blocks: &[Vec<u64>], block: usize, size: usize, l: &mut Ledger) -> usize {
    let width = block * size;
    let mut ranker = Ranker::new(width);
    for block_row in 0..size {
        for inner_row in 0..block {
            let mut row = Vec::with_capacity(width);
            for block_col in 0..size {
                let moment = &blocks[block_row + block_col];
                for inner_col in 0..block {
                    row.push(moment[inner_row * block + inner_col]);
                }
            }
            ranker.add(row, l);
            l.block_workspace = l.block_workspace.max(ranker.storage());
        }
    }
    ranker.rank()
}

fn trace_hankel_rank(trace: &[u64], size: usize, l: &mut Ledger) -> usize {
    let mut ranker = Ranker::new(size);
    for row in 0..size {
        ranker.add(trace[row..row + size].to_vec(), l);
    }
    ranker.rank()
}

fn roots(n: usize) -> Vec<u64> {
    let sqrt = |a: u64| {
        let r = pow_raw(a, (P + 1) / 4);
        assert_eq!(mul_raw(r, r), a);
        r
    };
    let mut out = match n {
        1 => vec![0],
        2 => {
            let r = sqrt(2);
            vec![r, neg_raw(r)]
        }
        4 => {
            let r = sqrt(2);
            let s = sqrt(add_raw(2, r));
            let t = sqrt(sub_raw(2, r));
            vec![s, neg_raw(s), t, neg_raw(t)]
        }
        _ => panic!("unfrozen Dickson degree"),
    };
    out.sort_unstable();
    out
}

fn poly_divrem(mut a: Vec<u64>, b: &[u64], l: &mut Ledger) -> Vec<u64> {
    poly_trim(&mut a);
    let mut divisor = b.to_vec();
    poly_trim(&mut divisor);
    assert!(!divisor.is_empty());
    let inv = finv(*divisor.last().unwrap(), l);
    while a.len() >= divisor.len() && !a.is_empty() {
        let shift = a.len() - divisor.len();
        let factor = fmul(*a.last().unwrap(), inv, l);
        for i in 0..divisor.len() {
            a[i + shift] = fsub(a[i + shift], fmul(factor, divisor[i], l), l);
        }
        poly_trim(&mut a);
    }
    a
}

fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, l: &mut Ledger) -> Vec<u64> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !b.is_empty() {
        let r = poly_divrem(a, &b, l);
        a = b;
        b = r;
    }
    if let Some(&lead) = a.last() {
        let inv = finv(lead, l);
        for x in &mut a {
            *x = fmul(*x, inv, l);
        }
    }
    a
}

fn recover_witness(
    q: &Tensor,
    f_coefficients: &[Tensor],
    root_values: &[u64],
    modulus: &[u64],
    l: &mut Ledger,
) -> Option<(u64, u64, u64)> {
    for &x2 in root_values {
        let mut polynomial = vec![0; q.n];
        for k in 0..q.rank() {
            let scale = poly_eval(&q.left[k], x2, l);
            for j in 0..q.n {
                polynomial[j] = fadd(polynomial[j], fmul(scale, q.right[k][j], l), l);
            }
        }
        let gcd = poly_gcd(polynomial, modulus.to_vec(), l);
        if gcd.len() <= 1 {
            continue;
        }
        let x3 = *root_values.iter().find(|&&x| poly_eval(&gcd, x, l) == 0)?;
        let mut in_x4 = Vec::with_capacity(f_coefficients.len());
        for coefficient in f_coefficients {
            in_x4.push(coefficient.evaluate(x2, x3, l));
        }
        let gcd4 = poly_gcd(in_x4.clone(), modulus.to_vec(), l);
        if gcd4.len() <= 1 {
            continue;
        }
        let x4 = *root_values.iter().find(|&&x| poly_eval(&gcd4, x, l) == 0)?;
        if poly_eval(&in_x4, x4, l) == 0 {
            return Some((x2, x3, x4));
        }
    }
    None
}

fn tensor_digest(q: &Tensor, l: &mut Ledger) -> u128 {
    let mut state = 0x6a09e667f3bcc908bb67ae8584caa73bu128;
    for i in 0..q.n {
        for j in 0..q.n {
            let value = q.coefficient(i, j, l);
            state ^= value as u128;
            state = state.rotate_left(17).wrapping_mul(0x100000001b3);
            state ^= (i * q.n + j) as u128;
            state = state.rotate_left(11).wrapping_mul(0x9e3779b185ebca87);
        }
    }
    state
}

fn vector_digest(values: &[u64]) -> u128 {
    let mut state = 0x510e527fade682d19b05688c2b3e6c1fu128;
    for (i, &value) in values.iter().enumerate() {
        state ^= value as u128;
        state = state.rotate_left(13).wrapping_mul(0x100000001b3);
        state ^= i as u128;
    }
    state
}

struct Query {
    trace: Vec<u64>,
    minpoly: Vec<u64>,
    power_ranks: Vec<usize>,
    blocks: Vec<Vec<u64>>,
    trace_rank: usize,
    block_rank: usize,
    annihilator: bool,
    inverse: bool,
    witness: Option<(u64, u64, u64)>,
}

fn query(
    q: &Tensor,
    f_coefficients: &[Tensor],
    root_values: &[u64],
    modulus: &[u64],
    with_block: bool,
    l: &mut Ledger,
) -> Query {
    let size = q.n * q.n;
    let block = 2.min(size);
    let traces = trace_basis(q.n, modulus, l);
    let mut power = Tensor::one(q.n, l);
    let mut trace = Vec::with_capacity(2 * size + 1);
    let mut blocks = Vec::with_capacity(2 * size + 1);
    let mut power_ranks = Vec::with_capacity(2 * size + 1);
    for _ in 0..=2 * size {
        trace.push(tensor_trace(&power, &traces, l));
        power_ranks.push(power.rank());
        if with_block {
            let mut moment = Vec::with_capacity(block * block);
            for row in 0..block {
                for col in 0..block {
                    moment.push(acted_coefficient(&power, col, row, modulus, l));
                }
            }
            blocks.push(moment);
        }
        l.trace_workspace = l
            .trace_workspace
            .max(power.storage() + trace.len() + blocks.iter().map(Vec::len).sum::<usize>());
        power = power.times(q, modulus, l);
    }
    let minpoly = berlekamp_massey(&trace, l);
    let trace_rank = trace_hankel_rank(&trace, size, l);
    let block_rank = if with_block {
        block_hankel_rank(&blocks, block, size, l)
    } else {
        0
    };
    let annihilator = evaluate_tensor_polynomial(&minpoly, q, modulus, l).rank() == 0;
    let (inverse, witness) = if minpoly[0] == 0 {
        (
            false,
            recover_witness(q, f_coefficients, root_values, modulus, l),
        )
    } else {
        let inv = inverse_from_minpoly(&minpoly, q, modulus, l).expect("nonzero constant");
        let product = q.times(&inv, modulus, l).minus(&Tensor::one(q.n, l), l);
        (product.rank() == 0, None)
    };
    Query {
        trace,
        minpoly,
        power_ranks,
        blocks,
        trace_rank,
        block_rank,
        annihilator,
        inverse,
        witness,
    }
}

fn modified_positive(
    coefficients: &[Tensor],
    fixed: u64,
    modulus: &[u64],
    l: &mut Ledger,
) -> Vec<Tensor> {
    let n = modulus.len() - 1;
    let mut factor = vec![0; 2];
    factor[0] = neg_raw(fixed);
    factor[1] = 1;
    let factor = reduce(factor, modulus, l);
    let mut one = vec![0; n];
    one[0] = 1;
    let multiplier = Tensor::from_rank_one(factor, one, l);
    coefficients
        .iter()
        .map(|c| c.times(&multiplier, modulus, l))
        .collect()
}

fn join_u64(values: &[u64]) -> String {
    values
        .iter()
        .map(u64::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn join_usize(values: &[usize]) -> String {
    values
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn main() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 3 || args[1] != "--target" {
        return Err("usage: dickson-krylov-candidate --target g|g17".to_string());
    }
    let (target_name, target) = match args[2].as_str() {
        "g" => ("g", G_X),
        "g17" => ("g17", G17_X),
        _ => return Err("target must be g or g17".to_string()),
    };
    let mut ledger = Ledger::default();
    let formal = build_s5(&mut ledger);
    let stdout = io::stdout();
    let mut out = BufWriter::new(stdout.lock());
    writeln!(out, "META schema=pplus-s5-dickson-krylov-v1 role=candidate target={target_name} target_x={target} seed_manifest=null cross_target_cache=0 pair_tensor_materialized=0 root_grid_materialized=0 operator_dense_materialized=0 s3_oracle=0 zkp=0 proof_model=public_replay").map_err(|e| e.to_string())?;
    writeln!(out, "SOURCE formal_terms={}", formal.terms.len()).map_err(|e| e.to_string())?;
    for n in DEPTHS {
        let before = ledger.work;
        let modulus = dickson(n, &mut ledger);
        let root_values = roots(n);
        if root_values.len() != n
            || root_values
                .iter()
                .any(|&x| poly_eval(&modulus, x, &mut ledger) != 0)
        {
            return Err("Dickson root check failed".to_string());
        }
        let fixed = root_values[0];
        let coefficients = build_f_coefficients(&formal, target, fixed, n, &modulus, &mut ledger);
        let q = norm_permutation(&coefficients, &modulus, &mut ledger);
        let actual = query(&q, &coefficients, &root_values, &modulus, true, &mut ledger);

        let negative_coefficients = vec![Tensor::one(n, &mut ledger)];
        let q_negative = norm_permutation(&negative_coefficients, &modulus, &mut ledger);
        let negative = query(
            &q_negative,
            &negative_coefficients,
            &root_values,
            &modulus,
            false,
            &mut ledger,
        );

        let positive_coefficients = modified_positive(&coefficients, fixed, &modulus, &mut ledger);
        let q_positive = norm_permutation(&positive_coefficients, &modulus, &mut ledger);
        let positive = query(
            &q_positive,
            &positive_coefficients,
            &root_values,
            &modulus,
            false,
            &mut ledger,
        );

        let (upper, lower) = offdiagonal_profile(&q, &modulus, &mut ledger);
        let order = upper.iter().chain(&lower).copied().max().unwrap_or(0);
        let middle = n * n / 2;
        let middle_upper = if n * n <= 1 { 0 } else { upper[middle - 1] };
        let middle_lower = if n * n <= 1 { 0 } else { lower[middle - 1] };
        let digest = tensor_digest(&q, &mut ledger);
        let spent = ledger.work.delta(before);
        let zero = usize::from(actual.minpoly[0] == 0);
        let witness_ok = usize::from(if zero == 1 {
            actual.witness.is_some()
        } else {
            actual.inverse
        });
        let positive_ok = usize::from(positive.minpoly[0] == 0 && positive.witness.is_some());
        let negative_ok = usize::from(negative.minpoly[0] != 0 && negative.inverse);
        writeln!(out, "DEPTH M={} n={n} N={} fixed={fixed} q_rank={} q_digest={digest:032x} mu_degree={} mu_constant={} zero={zero} trace_rank={} block_rank={} block_complete={} annihilator={} witness_miss_complete={witness_ok} offdiag_order={order} middle_upper={middle_upper} middle_lower={middle_lower} negative_ok={negative_ok} positive_ok={positive_ok} peak_factor_rank={} peak_factor_scalars={} peak_pending_scalars={} peak_core_scalars={} norm_matrix_scalars={} trace_workspace={} block_workspace={} offdiag_workspace={} additions={} multiplications={} inversions={}", 2*n, n*n, q.rank(), actual.minpoly.len()-1, actual.minpoly[0], actual.trace_rank, actual.block_rank, usize::from(actual.block_rank == actual.minpoly.len()-1), usize::from(actual.annihilator), ledger.peak_factor_rank, ledger.peak_factor_scalars, ledger.peak_pending_scalars, ledger.peak_core_scalars, ledger.norm_matrix_scalars, ledger.trace_workspace, ledger.block_workspace, ledger.offdiag_workspace, spent.add, spent.mul, spent.inv).map_err(|e| e.to_string())?;
        writeln!(
            out,
            "MU M={} coefficients={}",
            2 * n,
            join_u64(&actual.minpoly)
        )
        .map_err(|e| e.to_string())?;
        writeln!(
            out,
            "TRACE M={} values={} digest={:032x}",
            2 * n,
            join_u64(&actual.trace),
            vector_digest(&actual.trace)
        )
        .map_err(|e| e.to_string())?;
        writeln!(
            out,
            "POW_RANK M={} values={}",
            2 * n,
            join_usize(&actual.power_ranks)
        )
        .map_err(|e| e.to_string())?;
        let flat_blocks: Vec<u64> = actual.blocks.iter().flatten().copied().collect();
        writeln!(
            out,
            "BLOCK M={} width={} values={} digest={:032x}",
            2 * n,
            2.min(n * n),
            join_u64(&flat_blocks),
            vector_digest(&flat_blocks)
        )
        .map_err(|e| e.to_string())?;
        writeln!(
            out,
            "OFFDIAG M={} upper={} lower={}",
            2 * n,
            join_usize(&upper),
            join_usize(&lower)
        )
        .map_err(|e| e.to_string())?;
        match actual.witness {
            Some((x2, x3, x4)) => writeln!(
                out,
                "WITNESS M={} kind=actual x1={fixed} x2={x2} x3={x3} x4={x4} verified=1",
                2 * n
            ),
            None => writeln!(
                out,
                "WITNESS M={} kind=actual none=1 inverse_verified={}",
                2 * n,
                usize::from(actual.inverse)
            ),
        }
        .map_err(|e| e.to_string())?;
        let (px2, px3, px4) = positive
            .witness
            .ok_or_else(|| "planted witness missing".to_string())?;
        writeln!(out, "CONTROL M={} negative_degree={} negative_inverse={} positive_degree={} positive_x2={px2} positive_x3={px3} positive_x4={px4} positive_verified=1", 2*n, negative.minpoly.len()-1, usize::from(negative.inverse), positive.minpoly.len()-1).map_err(|e| e.to_string())?;
    }
    writeln!(
        out,
        "END target={target_name} exact_internal=1 additions={} multiplications={} inversions={}",
        ledger.work.add, ledger.work.mul, ledger.work.inv
    )
    .map_err(|e| e.to_string())?;
    out.flush().map_err(|e| e.to_string())?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn factorized_product_matches_entries() {
        let mut l = Ledger::default();
        let modulus = dickson(4, &mut l);
        let mut a = Tensor::zero(4);
        a.add_rank_one(vec![1, 2, 3, 4], vec![5, 6, 7, 8], &mut l);
        a.add_rank_one(vec![9, 10, 11, 12], vec![13, 14, 15, 16], &mut l);
        let product = a.times(&a, &modulus, &mut l);
        assert!(product.rank() <= 4);
        for x in roots(4) {
            for y in roots(4) {
                assert_eq!(
                    product.evaluate(x, y, &mut l),
                    mul_raw(a.evaluate(x, y, &mut l), a.evaluate(x, y, &mut l))
                );
            }
        }
    }

    #[test]
    fn trace_minpoly_controls() {
        let mut l = Ledger::default();
        for n in DEPTHS {
            let modulus = dickson(n, &mut l);
            let roots = roots(n);
            let one = Tensor::one(n, &mut l);
            let coefficients = vec![one.clone()];
            let result = query(&one, &coefficients, &roots, &modulus, false, &mut l);
            assert_eq!(result.minpoly, vec![P - 1, 1]);
            assert!(result.inverse && result.annihilator);
        }
    }
}
