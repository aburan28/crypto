use std::collections::BTreeMap;
use std::env;
use std::io::{self, BufWriter, Write};

const P: u64 = 2_147_483_647;
const A: u64 = 2_147_483_644;
const B: u64 = 21;
const G_X: u64 = 1_391_443_431;
const G17_X: u64 = 1_960_828_035;
const DEGREES: [usize; 3] = [1, 2, 4];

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
    peak_rank: usize,
    peak_factor_scalars: usize,
    peak_pending_scalars: usize,
    peak_core_scalars: usize,
    norm_matrix_scalars: usize,
    trace_workspace: usize,
    block_workspace: usize,
    offdiag_workspace: usize,
}

fn add0(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= P {
        s - P
    } else {
        s
    }
}
fn neg0(a: u64) -> u64 {
    if a == 0 {
        0
    } else {
        P - a
    }
}
fn sub0(a: u64, b: u64) -> u64 {
    add0(a, neg0(b))
}
fn mul0(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % P as u128) as u64
}
fn pow0(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1;
    while e > 0 {
        if e & 1 == 1 {
            r = mul0(r, a)
        }
        a = mul0(a, a);
        e >>= 1;
    }
    r
}
fn fa(a: u64, b: u64, l: &mut Ledger) -> u64 {
    l.work.add += 1;
    add0(a, b)
}
fn fs(a: u64, b: u64, l: &mut Ledger) -> u64 {
    l.work.add += 1;
    sub0(a, b)
}
fn fm(a: u64, b: u64, l: &mut Ledger) -> u64 {
    l.work.mul += 1;
    mul0(a, b)
}
fn fi(a: u64, l: &mut Ledger) -> u64 {
    assert_ne!(a, 0);
    l.work.inv += 1;
    pow0(a, P - 2)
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
        let mut r = Self::zero();
        if c != 0 {
            r.terms.insert([0; N], c);
        }
        r
    }
    fn variable(i: usize) -> Self {
        let mut e = [0; N];
        e[i] = 1;
        let mut r = Self::zero();
        r.terms.insert(e, 1);
        r
    }
    fn plus(&self, o: &Self, l: &mut Ledger) -> Self {
        let mut r = self.clone();
        for (&e, &c) in &o.terms {
            let v = fa(r.terms.get(&e).copied().unwrap_or(0), c, l);
            if v == 0 {
                r.terms.remove(&e);
            } else {
                r.terms.insert(e, v);
            }
        }
        r
    }
    fn neg(&self) -> Self {
        Self {
            terms: self.terms.iter().map(|(&e, &c)| (e, neg0(c))).collect(),
        }
    }
    fn minus(&self, o: &Self, l: &mut Ledger) -> Self {
        self.plus(&o.neg(), l)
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
                    let w = fm(c, v, l);
                    (w != 0).then_some((e, w))
                })
                .collect(),
        }
    }
    fn times(&self, o: &Self, l: &mut Ledger) -> Self {
        let mut r = BTreeMap::new();
        for (&a, &ca) in &self.terms {
            for (&b, &cb) in &o.terms {
                let mut e = [0; N];
                for i in 0..N {
                    e[i] = a[i].checked_add(b[i]).unwrap();
                }
                let v = fa(r.get(&e).copied().unwrap_or(0), fm(ca, cb, l), l);
                if v == 0 {
                    r.remove(&e);
                } else {
                    r.insert(e, v);
                }
            }
        }
        Self { terms: r }
    }
}

type P5 = Sparse<5>;

fn pair(s: &P5, q: &P5, l: &mut Ledger) -> [P5; 3] {
    let c2 = s.times(s, l).minus(&q.scale(4, l), l);
    let c1 = s
        .times(&q.plus(&P5::constant(A), l), l)
        .plus(&P5::constant(mul0(2, B)), l)
        .scale(neg0(2), l);
    let t = q.minus(&P5::constant(A), l);
    let c0 = t.times(&t, l).minus(&s.scale(mul0(4, B), l), l);
    [c0, c1, c2]
}
fn vsub(a: &[P5], b: &[P5], l: &mut Ledger) -> Vec<P5> {
    (0..a.len().max(b.len()))
        .map(|i| {
            a.get(i)
                .cloned()
                .unwrap_or_else(P5::zero)
                .minus(b.get(i).unwrap_or(&P5::zero()), l)
        })
        .collect()
}
fn vscale(a: &[P5], c: &P5, l: &mut Ledger) -> Vec<P5> {
    a.iter().map(|x| x.times(c, l)).collect()
}
fn conv(a: &[P5], b: &[P5], l: &mut Ledger) -> Vec<P5> {
    let mut r = vec![P5::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            r[i + j] = r[i + j].plus(&x.times(y, l), l);
        }
    }
    r
}
fn quartic(pair: &[P5; 3], r: &P5, l: &mut Ledger) -> Vec<P5> {
    let r2 = r.times(r, l);
    let b2 = vec![r2.clone(), r.scale(neg0(2), l), P5::constant(1)];
    let b1 = vec![
        r.scale(A, l)
            .plus(&P5::constant(mul0(2, B)), l)
            .scale(neg0(2), l),
        r2.plus(&P5::constant(A), l).scale(neg0(2), l),
        r.scale(neg0(2), l),
    ];
    let b0 = vec![
        P5::constant(mul0(A, A)).minus(&r.scale(mul0(4, B), l), l),
        r.scale(mul0(2, A), l)
            .plus(&P5::constant(mul0(4, B)), l)
            .neg(),
        r2,
    ];
    let at = vsub(&vscale(&b0, &pair[2], l), &vscale(&b2, &pair[0], l), l);
    let bt = vsub(&vscale(&b1, &pair[2], l), &vscale(&b2, &pair[1], l), l);
    let ct = vsub(&vscale(&b0, &pair[1], l), &vscale(&b1, &pair[0], l), l);
    vsub(&conv(&at, &at, l), &conv(&bt, &ct, l), l)
}
fn sylvester(q: &[P5], p: &[P5]) -> Vec<Vec<P5>> {
    let mut m = vec![vec![P5::zero(); 6]; 6];
    for s in 0..2 {
        for i in 0..5 {
            m[s][s + i] = q[4 - i].clone();
        }
    }
    for s in 0..4 {
        for i in 0..3 {
            m[2 + s][s + i] = p[2 - i].clone();
        }
    }
    m
}
fn det_permutation(matrix: &[Vec<P5>], l: &mut Ledger) -> P5 {
    fn visit(
        row: usize,
        used: u64,
        odd: bool,
        m: &[Vec<P5>],
        acc: &P5,
        out: &mut P5,
        l: &mut Ledger,
    ) {
        if row == m.len() {
            let term = if odd { acc.neg() } else { acc.clone() };
            *out = out.plus(&term, l);
            return;
        }
        for col in 0..m.len() {
            if used & (1 << col) != 0 {
                continue;
            }
            let inversions = (used >> (col + 1)).count_ones() & 1 == 1;
            let next = acc.times(&m[row][col], l);
            visit(
                row + 1,
                used | (1 << col),
                odd ^ inversions,
                m,
                &next,
                out,
                l,
            );
        }
    }
    let mut out = P5::zero();
    visit(0, 0, false, matrix, &P5::constant(1), &mut out, l);
    out
}
fn build_s5(l: &mut Ledger) -> P5 {
    // Verifier groups (X1,X3)|(X2,X4), unlike the candidate's expansion.
    let left = pair(&P5::variable(0), &P5::variable(1), l);
    let right = pair(&P5::variable(2), &P5::variable(3), l);
    let q = quartic(&right, &P5::variable(4), l);
    det_permutation(&sylvester(&q, &left), l)
}

fn trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}
fn dickson(n: usize, l: &mut Ledger) -> Vec<u64> {
    if n == 1 {
        return vec![0, 1];
    }
    let mut a = vec![2];
    let mut b = vec![0, 1];
    for _ in 1..n {
        let mut c = vec![0; b.len() + 1];
        c[1..].copy_from_slice(&b);
        for i in 0..a.len() {
            c[i] = fs(c[i], a[i], l);
        }
        trim(&mut c);
        a = b;
        b = c;
    }
    b
}
fn reduce(mut a: Vec<u64>, m: &[u64], l: &mut Ledger) -> Vec<u64> {
    let n = m.len() - 1;
    while a.len() > n {
        let d = a.len() - 1;
        let c = a[d];
        if c != 0 {
            let s = d - n;
            for j in 0..n {
                a[s + j] = fs(a[s + j], fm(c, m[j], l), l);
            }
        }
        a.pop();
    }
    a.resize(n, 0);
    a
}
fn monomial(_n: usize, d: usize, m: &[u64], l: &mut Ledger) -> Vec<u64> {
    let mut a = vec![0; d + 1];
    a[d] = 1;
    reduce(a, m, l)
}
fn pmul(a: &[u64], b: &[u64], m: &[u64], l: &mut Ledger) -> Vec<u64> {
    let mut c = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            c[i + j] = fa(c[i + j], fm(x, y, l), l);
        }
    }
    reduce(c, m, l)
}
fn peval(a: &[u64], x: u64, l: &mut Ledger) -> u64 {
    a.iter().rev().fold(0, |r, &c| fa(fm(r, x, l), c, l))
}
fn zero(v: &[u64]) -> bool {
    v.iter().all(|&x| x == 0)
}

fn solve_span(basis: &[Vec<u64>], v: &[u64], l: &mut Ledger) -> Option<Vec<u64>> {
    if basis.is_empty() {
        return zero(v).then(Vec::new);
    }
    let rows = v.len();
    let cols = basis.len();
    let mut a = vec![vec![0; cols + 1]; rows];
    for r in 0..rows {
        for c in 0..cols {
            a[r][c] = basis[c][r];
        }
        a[r][cols] = v[r];
    }
    let mut piv = vec![usize::MAX; cols];
    let mut row = 0;
    for col in 0..cols {
        let p = (row..rows).find(|&r| a[r][col] != 0)?;
        a.swap(row, p);
        let z = fi(a[row][col], l);
        for j in col..=cols {
            a[row][j] = fm(a[row][j], z, l);
        }
        for r in 0..rows {
            if r == row {
                continue;
            }
            let f = a[r][col];
            if f != 0 {
                for j in col..=cols {
                    a[r][j] = fs(a[r][j], fm(f, a[row][j], l), l);
                }
            }
        }
        piv[col] = row;
        row += 1;
    }
    for r in row..rows {
        if a[r][..cols].iter().all(|&x| x == 0) && a[r][cols] != 0 {
            return None;
        }
    }
    Some((0..cols).map(|c| a[piv[c]][cols]).collect())
}
fn basis(columns: &[Vec<u64>], l: &mut Ledger) -> (Vec<Vec<u64>>, Vec<Vec<u64>>) {
    let mut b = Vec::new();
    let mut c: Vec<Vec<u64>> = Vec::new();
    for v in columns {
        if let Some(x) = solve_span(&b, v, l) {
            c.push(x)
        } else {
            for x in &mut c {
                x.push(0)
            }
            b.push(v.clone());
            let mut x = vec![0; b.len()];
            x[b.len() - 1] = 1;
            c.push(x)
        }
    }
    (b, c)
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
    fn one_values(n: usize, l: &mut Ledger) -> Self {
        Self::rank_one(vec![1; n], vec![1; n], l)
    }
    fn rank_one(a: Vec<u64>, b: Vec<u64>, l: &mut Ledger) -> Self {
        let n = a.len();
        if zero(&a) || zero(&b) {
            return Self::zero(n);
        }
        let r = Self {
            n,
            left: vec![a],
            right: vec![b],
        };
        r.observe(l);
        r
    }
    fn rank(&self) -> usize {
        self.left.len()
    }
    fn storage(&self) -> usize {
        2 * self.n * self.rank()
    }
    fn observe(&self, l: &mut Ledger) {
        l.peak_rank = l.peak_rank.max(self.rank());
        l.peak_factor_scalars = l.peak_factor_scalars.max(self.storage());
    }
    fn compress(n: usize, left: Vec<Vec<u64>>, right: Vec<Vec<u64>>, l: &mut Ledger) -> Self {
        let mut u = Vec::new();
        let mut v = Vec::new();
        for (a, b) in left.into_iter().zip(right) {
            if !zero(&a) && !zero(&b) {
                u.push(a);
                v.push(b)
            }
        }
        l.peak_pending_scalars = l.peak_pending_scalars.max(2 * n * u.len());
        if u.is_empty() {
            return Self::zero(n);
        }
        let (ub, uc) = basis(&u, l);
        let (vb, vc) = basis(&v, l);
        let mut core = vec![vec![0; vb.len()]; ub.len()];
        for t in 0..u.len() {
            for i in 0..ub.len() {
                for j in 0..vb.len() {
                    core[i][j] = fa(core[i][j], fm(uc[t][i], vc[t][j], l), l);
                }
            }
        }
        l.peak_core_scalars = l.peak_core_scalars.max(ub.len() * vb.len());
        let columns: Vec<Vec<u64>> = (0..vb.len())
            .map(|j| (0..ub.len()).map(|i| core[i][j]).collect())
            .collect();
        let (lc, xc) = basis(&columns, l);
        let r = lc.len();
        if r == 0 {
            return Self::zero(n);
        }
        let mut ol = vec![vec![0; n]; r];
        for k in 0..r {
            for i in 0..ub.len() {
                for z in 0..n {
                    ol[k][z] = fa(ol[k][z], fm(ub[i][z], lc[k][i], l), l);
                }
            }
        }
        let mut or = vec![vec![0; n]; r];
        for j in 0..vb.len() {
            for k in 0..r {
                for z in 0..n {
                    or[k][z] = fa(or[k][z], fm(vb[j][z], xc[j][k], l), l);
                }
            }
        }
        let out = Self {
            n,
            left: ol,
            right: or,
        };
        out.observe(l);
        out
    }
    fn add_rank_one(&mut self, a: Vec<u64>, b: Vec<u64>, l: &mut Ledger) {
        if zero(&a) || zero(&b) {
            return;
        }
        let mut u = self.left.clone();
        let mut v = self.right.clone();
        u.push(a);
        v.push(b);
        *self = Self::compress(self.n, u, v, l)
    }
    fn plus(&self, o: &Self, l: &mut Ledger) -> Self {
        let mut r = self.clone();
        for i in 0..o.rank() {
            r.add_rank_one(o.left[i].clone(), o.right[i].clone(), l)
        }
        r
    }
    fn scale(&self, c: u64, l: &mut Ledger) -> Self {
        if c == 0 {
            return Self::zero(self.n);
        }
        let mut r = self.clone();
        for column in &mut r.left {
            for x in column {
                *x = fm(*x, c, l)
            }
        }
        r.observe(l);
        r
    }
    fn minus(&self, o: &Self, l: &mut Ledger) -> Self {
        self.plus(&o.scale(neg0(1), l), l)
    }
    fn times_values(&self, o: &Self, l: &mut Ledger) -> Self {
        let mut r = Self::zero(self.n);
        for i in 0..self.rank() {
            for j in 0..o.rank() {
                let a = (0..self.n)
                    .map(|k| fm(self.left[i][k], o.left[j][k], l))
                    .collect();
                let b = (0..self.n)
                    .map(|k| fm(self.right[i][k], o.right[j][k], l))
                    .collect();
                r.add_rank_one(a, b, l);
            }
        }
        r
    }
    fn value(&self, i: usize, j: usize, l: &mut Ledger) -> u64 {
        let mut r = 0;
        for k in 0..self.rank() {
            r = fa(r, fm(self.left[k][i], self.right[k][j], l), l)
        }
        r
    }
}

fn roots(n: usize) -> Vec<u64> {
    let sqrt = |a: u64| {
        let r = pow0(a, (P + 1) / 4);
        assert_eq!(mul0(r, r), a);
        r
    };
    let mut r = match n {
        1 => vec![0],
        2 => {
            let x = sqrt(2);
            vec![x, neg0(x)]
        }
        4 => {
            let x = sqrt(2);
            let y = sqrt(add0(2, x));
            let z = sqrt(sub0(2, x));
            vec![y, neg0(y), z, neg0(z)]
        }
        _ => panic!(),
    };
    r.sort_unstable();
    r
}
fn binomial(n: usize, k: usize) -> u64 {
    let mut r = 1u64;
    for i in 0..k.min(n - k) {
        r = r * (n - i) as u64 / (i + 1) as u64;
    }
    r % P
}
fn values_monomial(roots: &[u64], degree: usize) -> Vec<u64> {
    roots.iter().map(|&x| pow0(x, degree as u64)).collect()
}

fn build_f_values(
    formal: &P5,
    target: u64,
    fixed: u64,
    roots: &[u64],
    l: &mut Ledger,
) -> Vec<Tensor> {
    // Here formal (sL,qL,sR,qR) means (X1,X3)|(X2,X4).
    let n = roots.len();
    let mut out = Vec::<Tensor>::new();
    for (&e, &coefficient) in &formal.terms {
        let sl = e[0] as usize;
        let ql = e[1] as usize;
        let sr = e[2] as usize;
        let qr = e[3] as usize;
        let base = fm(coefficient, pow0(target, e[4] as u64), l);
        for i in 0..=sl {
            let x3_degree = ql + i;
            let c3 = mul0(binomial(sl, i), pow0(fixed, (sl - i + ql) as u64));
            for j in 0..=sr {
                let x2_degree = qr + j;
                let x4_degree = qr + sr - j;
                if out.len() <= x4_degree {
                    out.resize_with(x4_degree + 1, || Tensor::zero(n));
                }
                let mut left = values_monomial(roots, x2_degree);
                let right = values_monomial(roots, x3_degree);
                let scale = fm(base, mul0(c3, binomial(sr, j)), l);
                for x in &mut left {
                    *x = fm(*x, scale, l)
                }
                out[x4_degree].add_rank_one(left, right, l);
            }
        }
    }
    out
}

fn reduce_x4_values(coefficients: &[Tensor], modulus: &[u64], l: &mut Ledger) -> Vec<Tensor> {
    let n = modulus.len() - 1;
    let mut r = vec![Tensor::zero(n); n];
    for (d, c) in coefficients.iter().enumerate() {
        let p = monomial(n, d, modulus, l);
        for i in 0..n {
            if p[i] != 0 {
                r[i] = r[i].plus(&c.scale(p[i], l), l)
            }
        }
    }
    r
}
fn multiplication_matrix(
    coefficients: &[Tensor],
    modulus: &[u64],
    l: &mut Ledger,
) -> Vec<Vec<Tensor>> {
    let n = modulus.len() - 1;
    let c = reduce_x4_values(coefficients, modulus, l);
    let mut m = vec![vec![Tensor::zero(n); n]; n];
    for col in 0..n {
        for d in 0..n {
            let p = monomial(n, d + col, modulus, l);
            for row in 0..n {
                if p[row] != 0 {
                    m[row][col] = m[row][col].plus(&c[d].scale(p[row], l), l)
                }
            }
        }
    }
    l.norm_matrix_scalars = l
        .norm_matrix_scalars
        .max(m.iter().flatten().map(Tensor::storage).sum());
    m
}
fn norm_subset(coefficients: &[Tensor], modulus: &[u64], l: &mut Ledger) -> Tensor {
    let m = multiplication_matrix(coefficients, modulus, l);
    let n = m.len();
    let mut states = vec![Tensor::zero(n); 1 << n];
    states[0] = Tensor::one_values(n, l);
    for mask in 0usize..1usize << n {
        let row = mask.count_ones() as usize;
        if row == n {
            continue;
        }
        let state = states[mask].clone();
        for col in 0..n {
            if mask & (1 << col) != 0 {
                continue;
            }
            let mut term = state.times_values(&m[row][col], l);
            if (mask >> (col + 1)).count_ones() & 1 == 1 {
                term = term.scale(neg0(1), l)
            }
            let next = mask | (1 << col);
            states[next] = states[next].plus(&term, l);
        }
    }
    states[(1 << n) - 1].clone()
}
fn norm_root_product(coefficients: &[Tensor], roots: &[u64], l: &mut Ledger) -> Tensor {
    let n = roots.len();
    let mut out = Tensor::one_values(n, l);
    for &x in roots {
        let mut value = Tensor::zero(n);
        let mut power = 1;
        for c in coefficients {
            value = value.plus(&c.scale(power, l), l);
            power = fm(power, x, l);
        }
        out = out.times_values(&value, l);
    }
    out
}

fn solve_square(mut a: Vec<Vec<u64>>, mut b: Vec<u64>, l: &mut Ledger) -> Option<Vec<u64>> {
    let n = b.len();
    for col in 0..n {
        let p = (col..n).find(|&r| a[r][col] != 0)?;
        a.swap(col, p);
        b.swap(col, p);
        let z = fi(a[col][col], l);
        for j in col..n {
            a[col][j] = fm(a[col][j], z, l)
        }
        b[col] = fm(b[col], z, l);
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = a[r][col];
            if f == 0 {
                continue;
            }
            for j in col..n {
                a[r][j] = fs(a[r][j], fm(f, a[col][j], l), l)
            }
            b[r] = fs(b[r], fm(f, b[col], l), l);
        }
    }
    Some(b)
}
fn interpolate(values: &[u64], roots: &[u64], l: &mut Ledger) -> Vec<u64> {
    let n = roots.len();
    let a = (0..n)
        .map(|i| (0..n).map(|j| pow0(roots[i], j as u64)).collect())
        .collect();
    solve_square(a, values.to_vec(), l).unwrap()
}
fn to_coefficients(q: &Tensor, roots: &[u64], l: &mut Ledger) -> Tensor {
    let mut r = Tensor::zero(q.n);
    for i in 0..q.rank() {
        r.add_rank_one(
            interpolate(&q.left[i], roots, l),
            interpolate(&q.right[i], roots, l),
            l,
        )
    }
    r
}
fn coefficient(q: &Tensor, row: usize, col: usize, l: &mut Ledger) -> u64 {
    let mut r = 0;
    for k in 0..q.rank() {
        r = fa(r, fm(q.left[k][row], q.right[k][col], l), l)
    }
    r
}
fn tensor_digest(q: &Tensor, l: &mut Ledger) -> u128 {
    let mut s = 0x6a09e667f3bcc908bb67ae8584caa73bu128;
    for i in 0..q.n {
        for j in 0..q.n {
            let v = coefficient(q, i, j, l);
            s ^= v as u128;
            s = s.rotate_left(17).wrapping_mul(0x100000001b3);
            s ^= (i * q.n + j) as u128;
            s = s.rotate_left(11).wrapping_mul(0x9e3779b185ebca87);
        }
    }
    s
}
fn vector_digest(v: &[u64]) -> u128 {
    let mut s = 0x510e527fade682d19b05688c2b3e6c1fu128;
    for (i, &x) in v.iter().enumerate() {
        s ^= x as u128;
        s = s.rotate_left(13).wrapping_mul(0x100000001b3);
        s ^= i as u128;
    }
    s
}

struct Ranker {
    width: usize,
    rows: Vec<(usize, Vec<u64>)>,
}
impl Ranker {
    fn new(w: usize) -> Self {
        Self {
            width: w,
            rows: Vec::new(),
        }
    }
    fn add(&mut self, mut row: Vec<u64>, l: &mut Ledger) {
        for (p, b) in &self.rows {
            let f = row[*p];
            if f != 0 {
                for j in *p..self.width {
                    row[j] = fs(row[j], fm(f, b[j], l), l)
                }
            }
        }
        let Some(p) = row.iter().position(|&x| x != 0) else {
            return;
        };
        let z = fi(row[p], l);
        for x in &mut row[p..] {
            *x = fm(*x, z, l)
        }
        self.rows.push((p, row));
        self.rows.sort_by_key(|x| x.0)
    }
    fn rank(&self) -> usize {
        self.rows.len()
    }
    fn storage(&self) -> usize {
        self.width * self.rows.len()
    }
}
fn hankel_rank(s: &[u64], n: usize, l: &mut Ledger) -> usize {
    let mut r = Ranker::new(n);
    for i in 0..n {
        r.add(s[i..i + n].to_vec(), l)
    }
    r.rank()
}
fn minpoly_from_hankel(trace: &[u64], n: usize, l: &mut Ledger) -> Vec<u64> {
    let d = hankel_rank(trace, n, l);
    if d == 0 {
        return vec![1];
    }
    let a = (0..d)
        .map(|i| (0..d).map(|j| trace[i + j]).collect())
        .collect();
    let b = (0..d).map(|i| neg0(trace[i + d])).collect();
    let mut c = solve_square(a, b, l).expect("nonsingular leading Hankel");
    c.push(1);
    c
}
fn eval_poly_values(poly: &[u64], q: &Tensor, l: &mut Ledger) -> Tensor {
    let mut r = Tensor::zero(q.n);
    for &c in poly.iter().rev() {
        r = r.times_values(q, l);
        if c != 0 {
            r = r.plus(&Tensor::one_values(q.n, l).scale(c, l), l)
        }
    }
    r
}
fn inverse_values(poly: &[u64], q: &Tensor, l: &mut Ledger) -> Option<Tensor> {
    if poly[0] == 0 {
        return None;
    }
    let mut r = Tensor::zero(q.n);
    for &c in poly[1..].iter().rev() {
        r = r.times_values(q, l);
        if c != 0 {
            r = r.plus(&Tensor::one_values(q.n, l).scale(c, l), l)
        }
    }
    Some(r.scale(neg0(fi(poly[0], l)), l))
}
fn trace_values(q: &Tensor, l: &mut Ledger) -> u64 {
    let mut r = 0;
    for k in 0..q.rank() {
        let a = q.left[k].iter().fold(0, |x, &y| fa(x, y, l));
        let b = q.right[k].iter().fold(0, |x, &y| fa(x, y, l));
        r = fa(r, fm(a, b, l), l)
    }
    r
}
fn acted(q: &Tensor, input: usize, output: usize, modulus: &[u64], l: &mut Ledger) -> u64 {
    let n = q.n;
    let ia = input / n;
    let ib = input % n;
    let oa = output / n;
    let ob = output % n;
    let ma = monomial(n, ia, modulus, l);
    let mb = monomial(n, ib, modulus, l);
    let mut r = 0;
    for k in 0..q.rank() {
        let a = pmul(&q.left[k], &ma, modulus, l);
        let b = pmul(&q.right[k], &mb, modulus, l);
        r = fa(r, fm(a[oa], b[ob], l), l)
    }
    r
}
fn block_rank(blocks: &[Vec<u64>], b: usize, n: usize, l: &mut Ledger) -> usize {
    let mut r = Ranker::new(b * n);
    for i in 0..n {
        for x in 0..b {
            let mut row = Vec::new();
            for j in 0..n {
                for y in 0..b {
                    row.push(blocks[i + j][x * b + y]);
                }
            }
            r.add(row, l);
            l.block_workspace = l.block_workspace.max(r.storage());
        }
    }
    r.rank()
}
fn offdiag(q: &Tensor, modulus: &[u64], l: &mut Ledger) -> (Vec<usize>, Vec<usize>) {
    let n = q.n * q.n;
    let mut u = Vec::new();
    let mut d = Vec::new();
    for c in 1..n {
        let mut a = Ranker::new(n - c);
        for row in 0..c {
            a.add(
                (c..n).map(|col| acted(q, col, row, modulus, l)).collect(),
                l,
            )
        }
        l.offdiag_workspace = l.offdiag_workspace.max(a.storage());
        u.push(a.rank());
        let mut b = Ranker::new(c);
        for row in c..n {
            b.add(
                (0..c).map(|col| acted(q, col, row, modulus, l)).collect(),
                l,
            )
        }
        l.offdiag_workspace = l.offdiag_workspace.max(b.storage());
        d.push(b.rank());
    }
    (u, d)
}

fn recover(
    q: &Tensor,
    coefficients: &[Tensor],
    roots: &[u64],
    l: &mut Ledger,
) -> Option<(u64, u64, u64)> {
    for (i, &x2) in roots.iter().enumerate() {
        for (j, &x3) in roots.iter().enumerate() {
            if q.value(i, j, l) != 0 {
                continue;
            }
            let mut values = Vec::new();
            for &x4 in roots {
                let mut v = 0;
                let mut power = 1;
                for c in coefficients {
                    v = fa(v, fm(c.value(i, j, l), power, l), l);
                    power = fm(power, x4, l);
                }
                values.push(v);
            }
            if let Some(k) = values.iter().position(|&v| v == 0) {
                return Some((x2, x3, roots[k]));
            }
        }
    }
    None
}

struct Query {
    trace: Vec<u64>,
    minpoly: Vec<u64>,
    ranks: Vec<usize>,
    blocks: Vec<Vec<u64>>,
    trace_rank: usize,
    block_rank: usize,
    annihilator: bool,
    inverse: bool,
    witness: Option<(u64, u64, u64)>,
}
fn query(
    q: &Tensor,
    coefficients: &[Tensor],
    roots: &[u64],
    modulus: &[u64],
    with_block: bool,
    l: &mut Ledger,
) -> Query {
    let n = q.n * q.n;
    let b = 2.min(n);
    let mut power = Tensor::one_values(q.n, l);
    let mut trace = Vec::new();
    let mut ranks = Vec::new();
    let mut blocks = Vec::new();
    for _ in 0..=2 * n {
        trace.push(trace_values(&power, l));
        ranks.push(power.rank());
        if with_block {
            let coeff = to_coefficients(&power, roots, l);
            let mut m = Vec::new();
            for i in 0..b {
                for j in 0..b {
                    m.push(acted(&coeff, j, i, modulus, l));
                }
            }
            blocks.push(m);
        }
        l.trace_workspace = l
            .trace_workspace
            .max(power.storage() + trace.len() + blocks.iter().map(Vec::len).sum::<usize>());
        power = power.times_values(q, l);
    }
    let minpoly = minpoly_from_hankel(&trace, n, l);
    let trace_rank = hankel_rank(&trace, n, l);
    let br = if with_block {
        block_rank(&blocks, b, n, l)
    } else {
        0
    };
    let annihilator = eval_poly_values(&minpoly, q, l).rank() == 0;
    let (inverse, witness) = if minpoly[0] == 0 {
        (false, recover(q, coefficients, roots, l))
    } else {
        let inv = inverse_values(&minpoly, q, l).unwrap();
        let one = Tensor::one_values(q.n, l);
        (q.times_values(&inv, l).minus(&one, l).rank() == 0, None)
    };
    Query {
        trace,
        minpoly,
        ranks,
        blocks,
        trace_rank,
        block_rank: br,
        annihilator,
        inverse,
        witness,
    }
}
fn positive(coefficients: &[Tensor], fixed: u64, roots: &[u64], l: &mut Ledger) -> Vec<Tensor> {
    let factor: Vec<u64> = roots.iter().map(|&x| sub0(x, fixed)).collect();
    let one = vec![1; roots.len()];
    let m = Tensor::rank_one(factor, one, l);
    coefficients.iter().map(|c| c.times_values(&m, l)).collect()
}
fn join64(v: &[u64]) -> String {
    v.iter().map(u64::to_string).collect::<Vec<_>>().join(",")
}
fn joinz(v: &[usize]) -> String {
    v.iter().map(usize::to_string).collect::<Vec<_>>().join(",")
}

fn main() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 3 || args[1] != "--target" {
        return Err("usage: dickson-krylov-verify --target g|g17".into());
    }
    let (name, target) = match args[2].as_str() {
        "g" => ("g", G_X),
        "g17" => ("g17", G17_X),
        _ => return Err("target must be g or g17".into()),
    };
    let mut l = Ledger::default();
    let formal = build_s5(&mut l);
    let stdout = io::stdout();
    let mut out = BufWriter::new(stdout.lock());
    writeln!(out,"META schema=pplus-s5-dickson-krylov-v1 role=verifier target={name} target_x={target} seed_manifest=null cross_target_cache=0 pair_tensor_materialized=0 root_grid_materialized=0 operator_dense_materialized=0 s3_oracle=0 zkp=0 proof_model=public_replay").map_err(|e|e.to_string())?;
    writeln!(out, "SOURCE formal_terms={}", formal.terms.len()).map_err(|e| e.to_string())?;
    for n in DEGREES {
        let before = l.work;
        let modulus = dickson(n, &mut l);
        let root_values = roots(n);
        if root_values.iter().any(|&x| peval(&modulus, x, &mut l) != 0) {
            return Err("root check failed".into());
        }
        let fixed = root_values[0];
        let coefficients = build_f_values(&formal, target, fixed, &root_values, &mut l);
        let q = norm_subset(&coefficients, &modulus, &mut l);
        let q_product = norm_root_product(&coefficients, &root_values, &mut l);
        if q.minus(&q_product, &mut l).rank() != 0 {
            return Err("independent norm mismatch".into());
        }
        let actual = query(&q, &coefficients, &root_values, &modulus, true, &mut l);
        let negative_coefficients = vec![Tensor::one_values(n, &mut l)];
        let qn = norm_subset(&negative_coefficients, &modulus, &mut l);
        let negative = query(
            &qn,
            &negative_coefficients,
            &root_values,
            &modulus,
            false,
            &mut l,
        );
        let positive_coefficients = positive(&coefficients, fixed, &root_values, &mut l);
        let qp = norm_subset(&positive_coefficients, &modulus, &mut l);
        let positive = query(
            &qp,
            &positive_coefficients,
            &root_values,
            &modulus,
            false,
            &mut l,
        );
        let coeff_q = to_coefficients(&q, &root_values, &mut l);
        let (u, d) = offdiag(&coeff_q, &modulus, &mut l);
        let order = u.iter().chain(&d).copied().max().unwrap_or(0);
        let middle = n * n / 2;
        let mu = if n * n <= 1 { 0 } else { u[middle - 1] };
        let md = if n * n <= 1 { 0 } else { d[middle - 1] };
        let digest = tensor_digest(&coeff_q, &mut l);
        let spent = l.work.delta(before);
        let zero = usize::from(actual.minpoly[0] == 0);
        let complete = usize::from(if zero == 1 {
            actual.witness.is_some()
        } else {
            actual.inverse
        });
        let pos = usize::from(positive.minpoly[0] == 0 && positive.witness.is_some());
        let neg = usize::from(negative.minpoly[0] != 0 && negative.inverse);
        writeln!(out,"DEPTH M={} n={n} N={} fixed={fixed} q_rank={} q_digest={digest:032x} mu_degree={} mu_constant={} zero={zero} trace_rank={} block_rank={} block_complete={} annihilator={} witness_miss_complete={complete} offdiag_order={order} middle_upper={mu} middle_lower={md} negative_ok={neg} positive_ok={pos} peak_factor_rank={} peak_factor_scalars={} peak_pending_scalars={} peak_core_scalars={} norm_matrix_scalars={} trace_workspace={} block_workspace={} offdiag_workspace={} additions={} multiplications={} inversions={}",2*n,n*n,coeff_q.rank(),actual.minpoly.len()-1,actual.minpoly[0],actual.trace_rank,actual.block_rank,usize::from(actual.block_rank==actual.minpoly.len()-1),usize::from(actual.annihilator),l.peak_rank,l.peak_factor_scalars,l.peak_pending_scalars,l.peak_core_scalars,l.norm_matrix_scalars,l.trace_workspace,l.block_workspace,l.offdiag_workspace,spent.add,spent.mul,spent.inv).map_err(|e|e.to_string())?;
        writeln!(
            out,
            "MU M={} coefficients={}",
            2 * n,
            join64(&actual.minpoly)
        )
        .map_err(|e| e.to_string())?;
        writeln!(
            out,
            "TRACE M={} values={} digest={:032x}",
            2 * n,
            join64(&actual.trace),
            vector_digest(&actual.trace)
        )
        .map_err(|e| e.to_string())?;
        writeln!(out, "POW_RANK M={} values={}", 2 * n, joinz(&actual.ranks))
            .map_err(|e| e.to_string())?;
        let flat: Vec<u64> = actual.blocks.iter().flatten().copied().collect();
        writeln!(
            out,
            "BLOCK M={} width={} values={} digest={:032x}",
            2 * n,
            2.min(n * n),
            join64(&flat),
            vector_digest(&flat)
        )
        .map_err(|e| e.to_string())?;
        writeln!(
            out,
            "OFFDIAG M={} upper={} lower={}",
            2 * n,
            joinz(&u),
            joinz(&d)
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
        let (px2, px3, px4) = positive.witness.ok_or("planted witness missing")?;
        writeln!(out,"CONTROL M={} negative_degree={} negative_inverse={} positive_degree={} positive_x2={px2} positive_x3={px3} positive_x4={px4} positive_verified=1",2*n,negative.minpoly.len()-1,usize::from(negative.inverse),positive.minpoly.len()-1).map_err(|e|e.to_string())?;
    }
    writeln!(
        out,
        "END target={name} exact_internal=1 additions={} multiplications={} inversions={}",
        l.work.add, l.work.mul, l.work.inv
    )
    .map_err(|e| e.to_string())?;
    out.flush().map_err(|e| e.to_string())?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn interpolation_roundtrip() {
        let mut l = Ledger::default();
        for n in DEGREES {
            let r = roots(n);
            let c: Vec<u64> = (0..n).map(|i| (3 + 7 * i) as u64).collect();
            let v: Vec<u64> = r.iter().map(|&x| peval(&c, x, &mut l)).collect();
            assert_eq!(interpolate(&v, &r, &mut l), c)
        }
    }
    #[test]
    fn subset_norm_matches_root_product() {
        let mut l = Ledger::default();
        let n = 4;
        let r = roots(n);
        let m = dickson(n, &mut l);
        let a = Tensor::rank_one(
            r.iter().map(|&x| add0(x, 3)).collect(),
            r.iter().map(|&x| add0(x, 5)).collect(),
            &mut l,
        );
        let coeff = vec![a, Tensor::one_values(n, &mut l)];
        let x = norm_subset(&coeff, &m, &mut l);
        let y = norm_root_product(&coeff, &r, &mut l);
        assert_eq!(x.minus(&y, &mut l).rank(), 0)
    }
}
