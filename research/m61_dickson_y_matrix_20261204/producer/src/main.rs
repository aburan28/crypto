//! Coordinate-input Dickson y-chart quotient evaluator and lifted F4 caller.
//! `field_ops` from F4 counts row reduction only. All other counted phases
//! and incomplete search verdicts are kept distinct.

use crypto_lib::cryptanalysis::f4_fp::{normalise, solve, F4Options, Ordering, Poly, Verdict};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::cell::Cell;
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::{Duration, Instant};

#[derive(Clone, Copy, Debug, Default)]
struct FieldOps {
    adds: u128,
    muls: u128,
    inversions: u128,
    pow_steps: u128,
    pow_calls: u128,
    quotient_mul_calls: u128,
    quotient_pow_steps: u128,
}

#[derive(Debug)]
struct Field {
    p: u64,
    ops: Cell<FieldOps>,
}

impl Field {
    fn new(p: u64) -> Self {
        Self {
            p,
            ops: Cell::new(FieldOps::default()),
        }
    }
    fn add(&self, a: u64, b: u64) -> u64 {
        let mut ops = self.ops.get();
        ops.adds += 1;
        self.ops.set(ops);
        ((a as u128 + b as u128) % self.p as u128) as u64
    }
    fn sub(&self, a: u64, b: u64) -> u64 {
        let mut ops = self.ops.get();
        ops.adds += 1;
        self.ops.set(ops);
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }
    fn mul(&self, a: u64, b: u64) -> u64 {
        let mut ops = self.ops.get();
        ops.muls += 1;
        self.ops.set(ops);
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut ops = self.ops.get();
        ops.pow_calls += 1;
        self.ops.set(ops);
        let mut out = 1;
        while e != 0 {
            let mut ops = self.ops.get();
            ops.pow_steps += 1;
            self.ops.set(ops);
            if e & 1 != 0 {
                out = self.mul(out, a);
            }
            e >>= 1;
            if e != 0 {
                a = self.mul(a, a);
            }
        }
        out
    }
    fn inv(&self, a: u64) -> Result<u64, String> {
        if a == 0 {
            return Err("division by zero".into());
        }
        let mut ops = self.ops.get();
        ops.inversions += 1;
        self.ops.set(ops);
        Ok(self.pow(a, self.p - 2))
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Fp2(u64, u64);

fn fp2_mul(a: Fp2, b: Fp2, f: &Field) -> Fp2 {
    let ac = f.mul(a.0, b.0);
    let bd = f.mul(a.1, b.1);
    let ad = f.mul(a.0, b.1);
    let bc = f.mul(a.1, b.0);
    Fp2(f.sub(ac, bd), f.add(ad, bc))
}

fn fp2_pow(mut a: Fp2, mut e: u64, f: &Field) -> Fp2 {
    let mut out = Fp2(1, 0);
    while e != 0 {
        if e & 1 != 0 {
            out = fp2_mul(out, a, f);
        }
        e >>= 1;
        if e != 0 {
            a = fp2_mul(a, a, f);
        }
    }
    out
}

fn dickson(mut x: u64, degree: u64, f: &Field) -> u64 {
    let mut power = degree;
    while power > 1 {
        x = f.sub(f.mul(x, x), 2);
        power >>= 1;
    }
    x
}

fn dickson_roots(degree: u64, f: &Field, torus_candidates: &mut u64) -> Result<Vec<u64>, String> {
    if (f.p + 1) % (4 * degree) != 0 {
        return Err("4B does not divide p+1".into());
    }
    // For p = 3 mod 4, i^2 = -1 gives F_{p^2}. The Cayley transform
    // (u+i)/(u-i) lies in its norm-one torus. Search a primitive 4B part.
    if f.p % 4 != 3 {
        return Err("torus root construction requires p = 3 mod 4".into());
    }
    let mut primitive = None;
    for u in 2..1000 {
        *torus_candidates += 1;
        let u = u % f.p;
        let u2 = f.mul(u, u);
        let denominator = f.add(u2, 1);
        if denominator == 0 {
            continue;
        }
        let inv = f.inv(denominator)?;
        let z = Fp2(f.mul(f.sub(u2, 1), inv), f.mul(f.mul(2, u), inv));
        let w = fp2_pow(z, (f.p + 1) / (4 * degree), f);
        if fp2_pow(w, 2 * degree, f) == Fp2(f.p - 1, 0) {
            primitive = Some(w);
            break;
        }
    }
    let w = primitive.ok_or("no primitive 4B torus element in searched range")?;
    let w2 = fp2_mul(w, w, f);
    let mut z = w;
    let mut roots = Vec::with_capacity(degree as usize);
    for _ in 0..degree {
        let trace = f.add(z.0, z.0);
        if dickson(trace, degree, f) != 0 {
            return Err("torus trace failed Dickson equation".into());
        }
        roots.push(trace);
        z = fp2_mul(z, w2, f);
    }
    roots.sort_unstable();
    roots.dedup();
    if roots.len() != degree as usize {
        return Err("torus traces were not distinct".into());
    }
    Ok(roots)
}

fn rational_columns(roots: &[u64], f: &Field) -> Result<Vec<Point>, String> {
    let mut base = Vec::new();
    for &x in roots {
        let value = rhs(x, f);
        if value == 0 {
            base.push(Point { x, y: 0 });
            continue;
        }
        if f.pow(value, (f.p - 1) / 2) != 1 {
            continue;
        }
        let y = f.pow(value, (f.p + 1) / 4);
        let y = y.min(f.p - y);
        let point = Point { x, y };
        if !on_curve(point, f) {
            return Err("canonical rational column failed curve check".into());
        }
        base.push(point);
    }
    Ok(base)
}

fn exact_curve_order(f: &Field) -> u64 {
    let mut order = 1u64; // point at infinity
    for x in 0..f.p {
        let value = rhs(x, f);
        order += if value == 0 {
            1
        } else if f.pow(value, (f.p - 1) / 2) == 1 {
            2
        } else {
            0
        };
    }
    order
}

fn rhs(x: u64, f: &Field) -> u64 {
    let x2 = f.mul(x, x);
    let x3 = f.mul(x2, x);
    let alpha_x = f.mul(f.p - 3, x);
    let first = f.add(x3, alpha_x);
    f.add(first, 40 % f.p)
}

fn on_curve(q: Point, f: &Field) -> bool {
    f.mul(q.y, q.y) == rhs(q.x, f)
}

fn point_add(a: Option<Point>, b: Option<Point>, f: &Field) -> Result<Option<Point>, String> {
    let (Some(a), Some(b)) = (a, b) else {
        return Ok(a.or(b));
    };
    if a.x == b.x && f.add(a.y, b.y) == 0 {
        return Ok(None);
    }
    let slope = if a.x == b.x {
        let x2 = f.mul(a.x, a.x);
        let triple = f.mul(3, x2);
        let numerator = f.sub(triple, 3);
        let denom = f.mul(2, a.y);
        let inv = f.inv(denom)?;
        f.mul(numerator, inv)
    } else {
        let numerator = f.sub(b.y, a.y);
        let denominator = f.sub(b.x, a.x);
        let inv = f.inv(denominator)?;
        f.mul(numerator, inv)
    };
    let slope2 = f.mul(slope, slope);
    let x = f.sub(f.sub(slope2, a.x), b.x);
    let delta = f.sub(a.x, x);
    let y = f.sub(f.mul(slope, delta), a.y);
    Ok(Some(Point { x, y }))
}

fn elapsed_ns(start: Instant) -> u64 {
    start.elapsed().as_nanos().min(u64::MAX as u128) as u64
}

fn cpu_ns() -> u64 {
    let mut t = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    if unsafe { libc::clock_gettime(libc::CLOCK_PROCESS_CPUTIME_ID, &mut t) } != 0 {
        return 0;
    }
    (t.tv_sec as u64)
        .saturating_mul(1_000_000_000)
        .saturating_add(t.tv_nsec as u64)
}

fn peak_rss_kib() -> u64 {
    let mut usage = unsafe { std::mem::zeroed::<libc::rusage>() };
    if unsafe { libc::getrusage(libc::RUSAGE_SELF, &mut usage) } != 0 {
        return 0;
    }
    usage.ru_maxrss.max(0) as u64
}

fn parse_u64(name: &str, text: &str) -> Result<u64, String> {
    text.parse().map_err(|_| format!("invalid {name}: {text}"))
}

// The resultant is evaluated from the determinant of multiplication by F in
// Fp[y][x]/(x^3-3x+40-y^2), simplified to a division-free expression:
// e(e+3a)^2 - 3ed^2 + 3adeh + 3a^2dh + a^3h^2 - d^3h,
// where d=y+b, e=c+vy, h=40-y^2. The verifier uses the unsimplified matrix.
fn ny_trim(mut v: Vec<u64>) -> Vec<u64> {
    while v.len() > 1 && v.last() == Some(&0) {
        v.pop();
    }
    v
}

fn ny_add(a: &[u64], b: &[u64], f: &Field) -> Vec<u64> {
    let mut out = vec![0; a.len().max(b.len())];
    for i in 0..out.len() {
        out[i] = f.add(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0));
    }
    ny_trim(out)
}

fn ny_sub(a: &[u64], b: &[u64], f: &Field) -> Vec<u64> {
    let mut out = vec![0; a.len().max(b.len())];
    for i in 0..out.len() {
        out[i] = f.sub(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0));
    }
    ny_trim(out)
}

fn ny_mul(a: &[u64], b: &[u64], f: &Field) -> Vec<u64> {
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] = f.add(out[i + j], f.mul(ai, bj));
        }
    }
    ny_trim(out)
}

fn ny_scale(a: &[u64], c: u64, f: &Field) -> Vec<u64> {
    ny_trim(a.iter().map(|&ai| f.mul(ai, c)).collect())
}

fn target_c(target: Point, a: u64, b: u64, v: u64, f: &Field) -> u64 {
    let r2 = f.mul(target.x, target.x);
    f.sub(
        f.sub(f.mul(target.y, f.add(target.x, v)), f.mul(a, r2)),
        f.mul(b, target.x),
    )
}

fn h_numeric(target: Point, a: u64, b: u64, v: u64, f: &Field) -> Result<([u64; 4], u64), String> {
    let c = target_c(target, a, b, v, f);
    let d = vec![b, 1];
    let e = vec![c, v];
    let h = vec![40 % f.p, 0, f.p - 1];
    let g = ny_add(&e, &[f.mul(3, a)], f);
    let d2 = ny_mul(&d, &d, f);
    let d3 = ny_mul(&d2, &d, f);
    let first = ny_mul(&e, &ny_mul(&g, &g, f), f);
    let second = ny_scale(&ny_mul(&e, &d2, f), 3, f);
    let third = ny_scale(&ny_mul(&ny_mul(&d, &e, f), &h, f), f.mul(3, a), f);
    let fourth = ny_scale(&ny_mul(&d, &h, f), f.mul(3, f.mul(a, a)), f);
    let fifth = ny_scale(&ny_mul(&h, &h, f), f.mul(f.mul(a, a), a), f);
    let sixth = ny_mul(&d3, &h, f);
    let j = ny_sub(
        &ny_add(&ny_add(&ny_sub(&first, &second, f), &third, f), &fourth, f),
        &ny_sub(&sixth, &fifth, f),
        f,
    );
    if j.len() != 6 || j[5] != 1 {
        return Err(format!("resultant not monic quintic: {j:?}"));
    }
    // J(y)=(y+s)H(y), with s the target ordinate.
    let mut q = [0u64; 4];
    q[3] = f.sub(j[4], target.y);
    for i in (0..3).rev() {
        q[i] = f.sub(j[i + 1], f.mul(target.y, q[i + 1]));
    }
    if j[0] != f.mul(target.y, q[0]) {
        return Err("target factor y+s does not divide resultant".into());
    }
    Ok((q, c))
}

fn qmul(a: &[u64; 4], b: &[u64; 4], h: &[u64; 4], f: &Field) -> [u64; 4] {
    let mut ops = f.ops.get();
    ops.quotient_mul_calls += 1;
    f.ops.set(ops);
    let mut product = [0u64; 7];
    for i in 0..4 {
        for j in 0..4 {
            product[i + j] = f.add(product[i + j], f.mul(a[i], b[j]));
        }
    }
    for k in (4..=6).rev() {
        let leading = product[k];
        for j in 0..4 {
            product[k - 4 + j] = f.sub(product[k - 4 + j], f.mul(leading, h[j]));
        }
    }
    [product[0], product[1], product[2], product[3]]
}

fn qpow(mut a: [u64; 4], mut e: u64, h: &[u64; 4], f: &Field) -> [u64; 4] {
    let mut out = [1, 0, 0, 0];
    while e != 0 {
        let mut ops = f.ops.get();
        ops.quotient_pow_steps += 1;
        f.ops.set(ops);
        if e & 1 != 0 {
            out = qmul(&out, &a, h, f);
        }
        e >>= 1;
        if e != 0 {
            a = qmul(&a, &a, h, f);
        }
    }
    out
}

fn qdickson_dyadic(mut a: [u64; 4], b: u64, h: &[u64; 4], f: &Field) -> [u64; 4] {
    let mut degree = b;
    while degree > 1 {
        a = qmul(&a, &a, h, f);
        a[0] = f.sub(a[0], 2);
        degree >>= 1;
    }
    a
}

// D_n(z)=z^n+z^{-n} for z+z^{-1}=u. Binary composition uses
// D_{2n}=D_n^2-2 and D_{2n+1}=D_n D_{n+1}-u.
fn qdickson_any(u: [u64; 4], n: u64, h: &[u64; 4], f: &Field) -> [u64; 4] {
    if n == 0 {
        return [2, 0, 0, 0];
    }
    if n == 1 {
        return u;
    }
    fn pair(u: &[u64; 4], n: u64, h: &[u64; 4], f: &Field) -> ([u64; 4], [u64; 4]) {
        if n == 0 {
            return ([2, 0, 0, 0], *u);
        }
        let (a, b) = pair(u, n / 2, h, f);
        let mut d2n = qmul(&a, &a, h, f);
        d2n[0] = f.sub(d2n[0], 2);
        let mut d2n1 = qmul(&a, &b, h, f);
        for i in 0..4 {
            d2n1[i] = f.sub(d2n1[i], u[i]);
        }
        if n & 1 == 0 {
            (d2n, d2n1)
        } else {
            let mut d2n2 = qmul(&b, &b, h, f);
            d2n2[0] = f.sub(d2n2[0], 2);
            (d2n1, d2n2)
        }
    }
    pair(&u, n, h, f).0
}

fn inverse_three_mod_four_b(b: u64) -> Result<u64, String> {
    let m = 4u128.checked_mul(b as u128).ok_or("4B overflow")?;
    let k = match m % 3 {
        1 => (2 * m + 1) / 3,
        2 => (m + 1) / 3,
        _ => return Err("3 has no inverse mod 4B".into()),
    };
    if (3 * k) % m != 1 {
        return Err("inverse-three arithmetic check failed".into());
    }
    u64::try_from(k).map_err(|_| "inverse-three does not fit u64".into())
}

fn multiplication_matrix(x: &[u64; 4], h: &[u64; 4], f: &Field) -> [[u64; 4]; 4] {
    let mut columns = [[0u64; 4]; 4];
    columns[0] = *x;
    let y = [0, 1, 0, 0];
    for j in 1..4 {
        columns[j] = qmul(&columns[j - 1], &y, h, f);
    }
    let mut out = [[0u64; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            out[i][j] = columns[j][i];
        }
    }
    out
}

fn matmul4(a: &[[u64; 4]; 4], b: &[[u64; 4]; 4], f: &Field) -> [[u64; 4]; 4] {
    let mut out = [[0u64; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                out[i][j] = f.add(out[i][j], f.mul(a[i][k], b[k][j]));
            }
        }
    }
    out
}

fn trace4(m: &[[u64; 4]; 4], f: &Field) -> u64 {
    (0..4).fold(0, |acc, i| f.add(acc, m[i][i]))
}

fn characteristic_quartic(m: &[[u64; 4]; 4], f: &Field) -> Result<[u64; 5], String> {
    let p1 = trace4(m, f);
    let m2 = matmul4(m, m, f);
    let p2 = trace4(&m2, f);
    let m3 = matmul4(&m2, m, f);
    let p3 = trace4(&m3, f);
    let m4 = matmul4(&m3, m, f);
    let p4 = trace4(&m4, f);
    let e1 = p1;
    let e2 = f.mul(f.sub(f.mul(e1, p1), p2), f.inv(2)?);
    let e3 = f.mul(f.add(f.sub(f.mul(e2, p1), f.mul(e1, p2)), p3), f.inv(3)?);
    let e4 = f.mul(
        f.sub(
            f.add(f.sub(f.mul(e3, p1), f.mul(e2, p2)), f.mul(e1, p3)),
            p4,
        ),
        f.inv(4)?,
    );
    Ok([e4, f.sub(0, e3), e2, f.sub(0, e1), 1])
}

fn resultant_quartic_derivative(g: &[u64; 5], f: &Field) -> Result<u64, String> {
    // Sylvester determinant for degrees 4 and 3; sign is + for a quartic.
    let mut m = [[0u64; 7]; 7];
    let desc = [g[4], g[3], g[2], g[1], g[0]];
    let deriv = [f.mul(4, g[4]), f.mul(3, g[3]), f.mul(2, g[2]), g[1]];
    for i in 0..3 {
        m[i][i..i + 5].copy_from_slice(&desc);
    }
    for i in 0..4 {
        m[i + 3][i..i + 4].copy_from_slice(&deriv);
    }
    let mut det = 1;
    for col in 0..7 {
        let Some(pivot) = (col..7).find(|&r| m[r][col] != 0) else {
            return Ok(0);
        };
        if pivot != col {
            m.swap(pivot, col);
            det = f.sub(0, det);
        }
        let x = m[col][col];
        det = f.mul(det, x);
        let inv = f.inv(x)?;
        for row in col + 1..7 {
            let z = f.mul(m[row][col], inv);
            for j in col + 1..7 {
                m[row][j] = f.sub(m[row][j], f.mul(z, m[col][j]));
            }
            m[row][col] = 0;
        }
    }
    Ok(det)
}

fn distinct_guard_polynomial(h: &[u64; 4], f: &Field) -> u64 {
    // A split squarefree H has a ±y pair iff this scalar vanishes.
    f.add(
        f.sub(f.mul(h[1], h[1]), f.mul(f.mul(h[1], h[2]), h[3])),
        f.mul(h[0], f.mul(h[3], h[3])),
    )
}

type Mono = Vec<u8>;

#[derive(Clone, Debug, Default)]
struct SP(BTreeMap<Mono, u64>);

#[derive(Clone, Copy, Debug, Default)]
struct SymStats {
    adds: u128,
    muls: u128,
    created: u128,
    max_terms_single: usize,
    max_total_degree: u32,
    reduction_leading_terms: u128,
}

impl SP {
    fn c(c: u64, n: usize) -> Self {
        let mut out = BTreeMap::new();
        if c != 0 {
            out.insert(vec![0; n], c);
        }
        Self(out)
    }
    fn var(i: usize, n: usize) -> Self {
        let mut m = vec![0; n];
        m[i] = 1;
        Self(BTreeMap::from([(m, 1)]))
    }
    fn observe(self, st: &mut SymStats) -> Self {
        st.created += 1;
        st.max_terms_single = st.max_terms_single.max(self.0.len());
        for m in self.0.keys() {
            st.max_total_degree = st.max_total_degree.max(m.iter().map(|&x| x as u32).sum());
        }
        self
    }
    fn add(&self, rhs: &Self, p: u64, st: &mut SymStats) -> Self {
        let mut out = self.0.clone();
        for (m, &v) in &rhs.0 {
            let old = *out.get(m).unwrap_or(&0);
            st.adds += 1;
            let z = ((old as u128 + v as u128) % p as u128) as u64;
            if z == 0 {
                out.remove(m);
            } else {
                out.insert(m.clone(), z);
            }
        }
        Self(out).observe(st)
    }
    fn sub(&self, rhs: &Self, p: u64, st: &mut SymStats) -> Self {
        let mut out = self.0.clone();
        for (m, &v) in &rhs.0 {
            let old = *out.get(m).unwrap_or(&0);
            st.adds += 1;
            let z = if old >= v { old - v } else { p - (v - old) };
            if z == 0 {
                out.remove(m);
            } else {
                out.insert(m.clone(), z);
            }
        }
        Self(out).observe(st)
    }
    fn mul(&self, rhs: &Self, p: u64, st: &mut SymStats) -> Self {
        let mut out = BTreeMap::new();
        for (ma, &va) in &self.0 {
            for (mb, &vb) in &rhs.0 {
                let m = ma
                    .iter()
                    .zip(mb)
                    .map(|(&a, &b)| a.checked_add(b).expect("symbol degree fits u8"))
                    .collect::<Vec<_>>();
                let product = ((va as u128 * vb as u128) % p as u128) as u64;
                let old = *out.get(&m).unwrap_or(&0);
                let z = ((old as u128 + product as u128) % p as u128) as u64;
                st.muls += 1;
                st.adds += 1;
                if z == 0 {
                    out.remove(&m);
                } else {
                    out.insert(m, z);
                }
            }
        }
        Self(out).observe(st)
    }
    fn to_f4(&self) -> Vec<(Vec<u32>, u64)> {
        self.0
            .iter()
            .map(|(m, &c)| (m.iter().map(|&e| e as u32).collect(), c))
            .collect()
    }
}

fn sy_trim(mut v: Vec<SP>) -> Vec<SP> {
    while v.len() > 1 && v.last().is_some_and(|s| s.0.is_empty()) {
        v.pop();
    }
    v
}

fn sy_add(a: &[SP], b: &[SP], p: u64, st: &mut SymStats) -> Vec<SP> {
    sy_trim(
        (0..a.len().max(b.len()))
            .map(|i| {
                a.get(i).cloned().unwrap_or_default().add(
                    &b.get(i).cloned().unwrap_or_default(),
                    p,
                    st,
                )
            })
            .collect(),
    )
}

fn sy_sub(a: &[SP], b: &[SP], p: u64, st: &mut SymStats) -> Vec<SP> {
    sy_trim(
        (0..a.len().max(b.len()))
            .map(|i| {
                a.get(i).cloned().unwrap_or_default().sub(
                    &b.get(i).cloned().unwrap_or_default(),
                    p,
                    st,
                )
            })
            .collect(),
    )
}

fn sy_mul(a: &[SP], b: &[SP], p: u64, st: &mut SymStats) -> Vec<SP> {
    let mut out = vec![SP::default(); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        for (j, bj) in b.iter().enumerate() {
            let product = ai.mul(bj, p, st);
            out[i + j] = out[i + j].add(&product, p, st);
        }
    }
    sy_trim(out)
}

fn sy_scale(a: &[SP], factor: &SP, p: u64, st: &mut SymStats) -> Vec<SP> {
    sy_trim(a.iter().map(|ai| ai.mul(factor, p, st)).collect())
}

fn h_symbolic(target: Point, n: usize, p: u64, st: &mut SymStats) -> Result<[SP; 4], String> {
    let a = SP::var(0, n);
    let b = SP::var(1, n);
    let v = SP::var(2, n);
    let c0 = SP::c(0, n);
    let one = SP::c(1, n);
    let three = SP::c(3, n);
    let s = SP::c(target.y, n);
    let r = SP::c(target.x, n);
    let r2 = SP::c(
        ((target.x as u128 * target.x as u128) % p as u128) as u64,
        n,
    );
    let c = s
        .mul(&r.add(&v, p, st), p, st)
        .sub(&a.mul(&r2, p, st), p, st)
        .sub(&b.mul(&r, p, st), p, st);
    let d = vec![b.clone(), one];
    let e = vec![c, v.clone()];
    let h = vec![SP::c(40 % p, n), c0, SP::c(p - 1, n)];
    let g = sy_add(&e, &[three.mul(&a, p, st)], p, st);
    let d2 = sy_mul(&d, &d, p, st);
    let d3 = sy_mul(&d2, &d, p, st);
    let first = sy_mul(&e, &sy_mul(&g, &g, p, st), p, st);
    let second = sy_scale(&sy_mul(&e, &d2, p, st), &three, p, st);
    let third = sy_scale(
        &sy_mul(&sy_mul(&d, &e, p, st), &h, p, st),
        &three.mul(&a, p, st),
        p,
        st,
    );
    let fourth = sy_scale(
        &sy_mul(&d, &h, p, st),
        &three.mul(&a.mul(&a, p, st), p, st),
        p,
        st,
    );
    let fifth = sy_scale(
        &sy_mul(&h, &h, p, st),
        &a.mul(&a, p, st).mul(&a, p, st),
        p,
        st,
    );
    let sixth = sy_mul(&d3, &h, p, st);
    let j = sy_sub(
        &sy_add(
            &sy_add(&sy_sub(&first, &second, p, st), &third, p, st),
            &fourth,
            p,
            st,
        ),
        &sy_sub(&sixth, &fifth, p, st),
        p,
        st,
    );
    if j.len() != 6 || j[5].0 != SP::c(1, n).0 {
        return Err("symbolic resultant not monic quintic".into());
    }
    let mut q: [SP; 4] = std::array::from_fn(|_| SP::default());
    q[3] = j[4].sub(&s, p, st);
    for i in (0..3).rev() {
        q[i] = j[i + 1].sub(&s.mul(&q[i + 1], p, st), p, st);
    }
    if j[0].0 != s.mul(&q[0], p, st).0 {
        return Err("symbolic target factor fails".into());
    }
    Ok(q)
}

fn sq_symbolic(u: &[SP; 4], h: &[SP; 4], p: u64, st: &mut SymStats) -> [SP; 4] {
    let mut out: [SP; 7] = std::array::from_fn(|_| SP::default());
    for i in 0..4 {
        for j in 0..4 {
            let product = u[i].mul(&u[j], p, st);
            out[i + j] = out[i + j].add(&product, p, st);
        }
    }
    for k in (4..=6).rev() {
        let lead = out[k].clone();
        st.reduction_leading_terms += lead.0.len() as u128;
        for j in 0..4 {
            out[k - 4 + j] = out[k - 4 + j].sub(&lead.mul(&h[j], p, st), p, st);
        }
    }
    std::array::from_fn(|i| out[i].clone())
}

struct Circuit {
    input: Vec<Poly>,
    stats: SymStats,
    n_vars: usize,
    input_terms: usize,
    input_degree: u32,
    input_polynomials: usize,
    construction_ns: u64,
    normalization_ns: u64,
    h_coeff_terms: [usize; 4],
}

fn lifted_circuit(p: u64, b: u64, target: Point) -> Result<Circuit, String> {
    let start = Instant::now();
    let t = b.trailing_zeros() as usize;
    let n = 3 + 4 * t;
    let mut st = SymStats::default();
    let h = h_symbolic(target, n, p, &mut st)?;
    let h_coeff_terms = std::array::from_fn(|i| h[i].0.len());
    let zero = SP::default();
    let mut prev = [SP::c((p - 40 % p) % p, n), zero.clone(), SP::c(1, n), zero];
    let mut equations = Vec::new();
    for stage in 0..t {
        let mut square = sq_symbolic(&prev, &h, p, &mut st);
        square[0] = square[0].sub(&SP::c(2, n), p, &mut st);
        let vars: [SP; 4] = std::array::from_fn(|i| SP::var(3 + 4 * stage + i, n));
        for i in 0..4 {
            equations.push(vars[i].sub(&square[i], p, &mut st));
        }
        prev = vars;
    }
    for x in prev {
        equations.push(x);
    }
    let input_terms = equations.iter().map(|e| e.0.len()).sum();
    let input_degree = equations
        .iter()
        .flat_map(|e| e.0.keys())
        .map(|m| m.iter().map(|&x| x as u32).sum())
        .max()
        .unwrap_or(0);
    let construction_ns = elapsed_ns(start);
    let normalize_start = Instant::now();
    let input = equations
        .iter()
        .filter(|e| !e.0.is_empty())
        .map(|e| normalise(&e.to_f4(), p, Ordering::Grevlex))
        .collect();
    let normalization_ns = elapsed_ns(normalize_start);
    Ok(Circuit {
        input,
        stats: st,
        n_vars: n,
        input_terms,
        input_degree,
        input_polynomials: equations.iter().filter(|e| !e.0.is_empty()).count(),
        construction_ns,
        normalization_ns,
        h_coeff_terms,
    })
}

fn ny_rem(a: &[u64], b: &[u64], f: &Field) -> Result<Vec<u64>, String> {
    if b.is_empty() || b.iter().all(|&x| x == 0) {
        return Err("zero polynomial divisor".into());
    }
    let mut r = ny_trim(a.to_vec());
    let b = ny_trim(b.to_vec());
    let inv = f.inv(*b.last().unwrap())?;
    while r.len() >= b.len() && r.iter().any(|&x| x != 0) {
        let offset = r.len() - b.len();
        let factor = f.mul(*r.last().unwrap(), inv);
        for (i, &bi) in b.iter().enumerate() {
            r[offset + i] = f.sub(r[offset + i], f.mul(factor, bi));
        }
        r = ny_trim(r);
    }
    Ok(r)
}

fn ny_gcd_degree(a: &[u64], b: &[u64], f: &Field) -> Result<usize, String> {
    let mut a = ny_trim(a.to_vec());
    let mut b = ny_trim(b.to_vec());
    while b.iter().any(|&x| x != 0) {
        let r = ny_rem(&a, &b, f)?;
        a = b;
        b = r;
    }
    Ok(a.len() - 1)
}

fn ny_div_exact(a: &[u64], b: &[u64], f: &Field) -> Result<Vec<u64>, String> {
    let b = ny_trim(b.to_vec());
    if b.iter().all(|&x| x == 0) {
        return Err("zero polynomial divisor".into());
    }
    let mut rem = ny_trim(a.to_vec());
    let mut quotient = vec![0; rem.len().saturating_sub(b.len()) + 1];
    let inv = f.inv(*b.last().unwrap())?;
    while rem.len() >= b.len() && rem.iter().any(|&x| x != 0) {
        let off = rem.len() - b.len();
        let z = f.mul(*rem.last().unwrap(), inv);
        quotient[off] = z;
        for (i, &v) in b.iter().enumerate() {
            rem[off + i] = f.sub(rem[off + i], f.mul(z, v));
        }
        rem = ny_trim(rem);
    }
    if rem.iter().any(|&x| x != 0) {
        return Err("polynomial factor did not divide".into());
    }
    Ok(ny_trim(quotient))
}

fn ny_gcd_monic(a: &[u64], b: &[u64], f: &Field) -> Result<Vec<u64>, String> {
    let mut a = ny_trim(a.to_vec());
    let mut b = ny_trim(b.to_vec());
    while b.iter().any(|&x| x != 0) {
        let r = ny_rem(&a, &b, f)?;
        a = b;
        b = r;
    }
    let inv = f.inv(*a.last().unwrap())?;
    Ok(ny_scale(&a, inv, f))
}

fn ny_pow_mod(mut x: Vec<u64>, mut n: u64, modulus: &[u64], f: &Field) -> Result<Vec<u64>, String> {
    let mut out = vec![1];
    while n > 0 {
        if n & 1 != 0 {
            out = ny_rem(&ny_mul(&out, &x, f), modulus, f)?;
        }
        n >>= 1;
        if n != 0 {
            x = ny_rem(&ny_mul(&x, &x, f), modulus, f)?;
        }
    }
    Ok(out)
}

#[derive(Default)]
struct RootStats {
    split_attempts: u64,
    fallback_y_tests: u64,
}

fn split_roots_rec(poly: &[u64], f: &Field, stats: &mut RootStats) -> Result<Vec<u64>, String> {
    let poly = ny_trim(poly.to_vec());
    let degree = poly.len() - 1;
    if degree == 0 {
        return Ok(Vec::new());
    }
    if degree == 1 {
        let root = f.mul(f.sub(0, poly[0]), f.inv(poly[1])?);
        return Ok(vec![root]);
    }
    let trials = f.p.min(64);
    for shift in 0..trials {
        stats.split_attempts += 1;
        let linear = [shift, 1];
        let direct = ny_gcd_monic(&poly, &linear, f)?;
        if direct.len() > 1 && direct.len() < poly.len() {
            let quotient = ny_div_exact(&poly, &direct, f)?;
            let mut a = split_roots_rec(&direct, f, stats)?;
            a.extend(split_roots_rec(&quotient, f, stats)?);
            return Ok(a);
        }
        let mut power = ny_pow_mod(linear.to_vec(), (f.p - 1) / 2, &poly, f)?;
        power[0] = f.sub(power[0], 1);
        let factor = ny_gcd_monic(&poly, &power, f)?;
        if factor.len() > 1 && factor.len() < poly.len() {
            let quotient = ny_div_exact(&poly, &factor, f)?;
            let mut a = split_roots_rec(&factor, f, stats)?;
            a.extend(split_roots_rec(&quotient, f, stats)?);
            return Ok(a);
        }
    }
    if f.p >= (1u64 << 32) {
        return Err(
            "large-prime root splitter exhausted 64 fixed shifts; no uncharged scan".into(),
        );
    }
    // Guaranteed exact completion for the public toy fields, charged and
    // reported. This retains O(p) worst-case recovery, not a polylog bound.
    let mut roots = Vec::new();
    for y in 0..f.p {
        stats.fallback_y_tests += 1;
        if eval_poly(&poly, y, f) == 0 {
            roots.push(y);
        }
    }
    if roots.len() != degree {
        return Err("split root fallback found wrong root count".into());
    }
    Ok(roots)
}

fn split_quartic_roots(h: &[u64; 4], f: &Field) -> Result<(Vec<u64>, RootStats), String> {
    let mut hp = h.to_vec();
    hp.push(1);
    let mut stats = RootStats::default();
    let mut roots = split_roots_rec(&hp, f, &mut stats)?;
    roots.sort_unstable();
    roots.dedup();
    if roots.len() != 4 {
        return Err("quartic split root extraction not squarefree".into());
    }
    Ok((roots, stats))
}

fn eval_poly(coeff: &[u64], x: u64, f: &Field) -> u64 {
    coeff
        .iter()
        .rev()
        .fold(0, |acc, &c| f.add(f.mul(acc, x), c))
}

fn f_eval(point: Point, a: u64, b: u64, c: u64, v: u64, f: &Field) -> u64 {
    let ax2 = f.mul(a, f.mul(point.x, point.x));
    let xy = f.mul(f.add(b, point.y), point.x);
    f.add(f.add(ax2, xy), f.add(c, f.mul(v, point.y)))
}

#[derive(Clone, Debug)]
struct Candidate {
    a: u64,
    b: u64,
    v: u64,
    c: u64,
    h: [u64; 4],
    u_zero: bool,
    v_zero: bool,
    x_discriminant: Option<u64>,
    guard_g: u64,
    section_guard: u64,
    bilinear_guard: u64,
    subresultant_gcd_degree: usize,
    k: u64,
    accepted: bool,
    points: Vec<Point>,
    reason: String,
    recovery_y_tests: u64,
    root_split_attempts: u64,
    h_ops: FieldOps,
    quotient_ops: FieldOps,
    guard_ops: FieldOps,
    recovery_ops: FieldOps,
}

fn ops_delta(after: FieldOps, before: FieldOps) -> FieldOps {
    FieldOps {
        adds: after.adds - before.adds,
        muls: after.muls - before.muls,
        inversions: after.inversions - before.inversions,
        pow_steps: after.pow_steps - before.pow_steps,
        pow_calls: after.pow_calls - before.pow_calls,
        quotient_mul_calls: after.quotient_mul_calls - before.quotient_mul_calls,
        quotient_pow_steps: after.quotient_pow_steps - before.quotient_pow_steps,
    }
}

fn evaluate_candidate(
    target: Point,
    a: u64,
    b: u64,
    v: u64,
    degree: u64,
    f: &Field,
) -> Result<Candidate, String> {
    let start = f.ops.get();
    let (h, c) = h_numeric(target, a, b, v, f)?;
    let h_end = f.ops.get();
    let u0 = [f.sub(0, 40 % f.p), 0, 1, 0];
    let u = qdickson_dyadic(u0, degree, &h, f);
    let u_zero = u == [0; 4];
    let mut vq = qpow([0, 1, 0, 0], f.p, &h, f);
    vq[1] = f.sub(vq[1], 1);
    let v_zero = vq == [0; 4];
    let quotient_end = f.ops.get();
    let k = inverse_three_mod_four_b(degree)?;
    let guard_g = distinct_guard_polynomial(&h, f);
    let section_guard = f.add(f.mul(v, f.sub(f.mul(a, v), b)), c);
    let bilinear_guard = f.add(f.sub(target.y, b), f.mul(a, f.sub(v, target.x)));
    let l = [
        f.sub(f.sub(f.mul(b, b), f.mul(a, c)), f.mul(3, f.mul(a, a))),
        f.sub(f.mul(2, b), f.mul(a, v)),
        1,
    ];
    let mut hp = h.to_vec();
    hp.push(1);
    let gcd_degree = ny_gcd_degree(&l, &hp, f)?;
    let (x_discriminant, x) = if v_zero {
        let x = qdickson_any(u0, k, &h, f);
        let mx = multiplication_matrix(&x, &h, f);
        let chi = characteristic_quartic(&mx, f)?;
        (Some(resultant_quartic_derivative(&chi, f)?), Some(x))
    } else {
        (None, None)
    };
    let guard_end = f.ops.get();
    let mut points = Vec::new();
    let mut reason = String::new();
    let mut y_tests = 0u64;
    let mut split_attempts = 0u64;
    if !v_zero {
        reason = "H_not_split_squarefree".into();
    } else if !u_zero {
        reason = "D_B_y_quotient_nonzero".into();
    } else if gcd_degree != 0 {
        reason = "subresultant_L_noninvertible".into();
    } else if x_discriminant == Some(0) {
        reason = "duplicate_x_column".into();
    } else if guard_g == 0 {
        reason = "cheap_pair_guard_zero".into();
    } else {
        let x = x.ok_or("missing x map")?;
        // Fixed-degree splitting is charged separately from the quotient
        // decision. A complete, charged toy scan is the exact fallback.
        let (roots, root_stats) = split_quartic_roots(&h, f)?;
        y_tests = root_stats.fallback_y_tests;
        split_attempts = root_stats.split_attempts;
        for y in roots {
            let xx = eval_poly(&x, y, f);
            let point = Point { x: xx, y };
            if !on_curve(point, f) {
                reason = "recovered_point_off_curve".into();
                break;
            }
            if f_eval(point, a, b, c, v, f) != 0 {
                reason = "recovered_point_off_section".into();
                break;
            }
            if dickson(xx, degree, f) != 0 {
                reason = "recovered_point_outside_base".into();
                break;
            }
            points.push(point);
        }
        if reason.is_empty() && points.len() != 4 {
            reason = format!("H_has_{}_rational_roots", points.len());
        }
        if reason.is_empty() {
            let mut xs = points.iter().map(|q| q.x).collect::<Vec<_>>();
            xs.sort_unstable();
            xs.dedup();
            if xs.len() != 4 {
                reason = "duplicate_x_after_recovery".into();
            }
        }
        if reason.is_empty() {
            let mut sum = None;
            for &point in &points {
                sum = point_add(sum, Some(point), f)?;
            }
            if sum != Some(target) {
                reason = "point_sum_mismatch".into();
            }
        }
    }
    let recovery_end = f.ops.get();
    let accepted = reason.is_empty();
    if !accepted {
        points.clear();
    }
    Ok(Candidate {
        a,
        b,
        v,
        c,
        h,
        u_zero,
        v_zero,
        x_discriminant,
        guard_g,
        section_guard,
        bilinear_guard,
        subresultant_gcd_degree: gcd_degree,
        k,
        accepted,
        points,
        reason,
        recovery_y_tests: y_tests,
        root_split_attempts: split_attempts,
        h_ops: ops_delta(h_end, start),
        quotient_ops: ops_delta(quotient_end, h_end),
        guard_ops: ops_delta(guard_end, quotient_end),
        recovery_ops: ops_delta(recovery_end, guard_end),
    })
}

fn candidate_tsv(id: &str, c: &Candidate) -> String {
    let disc = c
        .x_discriminant
        .map(|x| x.to_string())
        .unwrap_or_else(|| "-".into());
    let mut out = format!(
        "candidate\t{id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{disc}\t{}",
        c.a,
        c.b,
        c.v,
        c.c,
        c.h[0],
        c.h[1],
        c.h[2],
        c.h[3],
        u8::from(c.u_zero),
        u8::from(c.v_zero),
        u8::from(c.accepted)
    );
    for i in 0..4 {
        if let Some(point) = c.points.get(i) {
            out.push_str(&format!("\t{}\t{}", point.x, point.y));
        } else {
            out.push_str("\t-\t-");
        }
    }
    out.push('\n');
    out
}

fn candidate_json(c: &Candidate) -> serde_json::Value {
    fn ops(o: FieldOps) -> serde_json::Value {
        json!({"adds":o.adds.to_string(),"muls":o.muls.to_string(),
        "inversions":o.inversions.to_string(),"pow_steps":o.pow_steps.to_string(),"pow_calls":o.pow_calls.to_string(),
        "quotient_mul_calls":o.quotient_mul_calls.to_string(),"quotient_pow_steps":o.quotient_pow_steps.to_string()})
    }
    json!({"a":c.a,"b":c.b,"v":c.v,"c":c.c,"h":c.h,"u_zero":c.u_zero,
        "v_zero":c.v_zero,"x_discriminant":c.x_discriminant,"guard_g":c.guard_g,
        "section_guard":c.section_guard,"bilinear_guard":c.bilinear_guard,
        "subresultant_gcd_degree":c.subresultant_gcd_degree,"k":c.k,
        "accepted":c.accepted,"points":c.points.iter().map(|q|json!({"x":q.x,"y":q.y})).collect::<Vec<_>>(),
        "reason":c.reason,"recovery_y_tests":c.recovery_y_tests,
        "root_split_attempts":c.root_split_attempts,
        "ops":{"resultant":ops(c.h_ops),"quotient":ops(c.quotient_ops),
            "guard":ops(c.guard_ops),"recovery":ops(c.recovery_ops)}})
}

fn frozen_input(id: &str) -> Option<(u64, u64, u64, u64, u64)> {
    Some(match id {
        "p367_b4_pos" => (367, 4, 26, 350, 120),
        "p367_b4_miss" => (367, 4, 4, 183, 120),
        "p8191_b4_miss" => (8191, 4, 0, 2791, 120),
        "p8191_b8_pos" => (8191, 8, 6414, 4782, 120),
        "p8191_b8_miss" => (8191, 8, 0, 2791, 120),
        "p8191_b8_legacy" => (8191, 8, 5653, 7768, 120),
        "p8191_b16_pos" => (8191, 16, 8109, 7732, 180),
        "p8191_b16_miss" => (8191, 16, 1, 1857, 180),
        "p131071_b4_miss" => (131071, 4, 0, 49533, 120),
        "p131071_b8_pos" => (131071, 8, 108224, 47405, 120),
        "p131071_b8_miss" => (131071, 8, 0, 49533, 120),
        "p131071_b16_pos" => (131071, 16, 127649, 31352, 180),
        "p131071_b16_miss" => (131071, 16, 0, 49533, 180),
        _ => return None,
    })
}

fn expected_columns(p: u64, b: u64) -> Option<usize> {
    Some(match (p, b) {
        (367, 4) => 4,
        (8191, 4) => 2,
        (8191, 8) => 5,
        (8191, 16) => 9,
        (131071, 4) => 3,
        (131071, 8) => 4,
        (131071, 16) => 8,
        _ => return None,
    })
}

fn source_sha256() -> String {
    let mut hasher = Sha256::new();
    hasher.update(include_bytes!("main.rs"));
    hasher.update([0]);
    hasher.update(include_bytes!("../Cargo.toml"));
    hasher.update([0]);
    hasher.update(include_bytes!("../Cargo.lock"));
    format!("{:x}", hasher.finalize())
}

fn write_output(prefix: &str, tsv: &str, receipt: &serde_json::Value) -> Result<(), String> {
    let prefix = Path::new(prefix);
    if let Some(parent) = prefix.parent() {
        fs::create_dir_all(parent).map_err(|e| format!("mkdir: {e}"))?;
    }
    fs::write(prefix.with_extension("tsv"), tsv).map_err(|e| format!("write tsv: {e}"))?;
    fs::write(prefix.with_extension("json"), format!("{receipt}\n"))
        .map_err(|e| format!("write json: {e}"))?;
    println!("{receipt}");
    Ok(())
}

fn run_fixture(args: &[String]) -> Result<(), String> {
    if !(args.len() == 9 || (args.len() == 10 && args[9] == "--construction-only")) {
        return Err(
            "usage: --fixture ID P B X Y BUDGET_SECONDS 32 OUT_PREFIX [--construction-only]".into(),
        );
    }
    let start = Instant::now();
    let cpu_start = cpu_ns();
    let id = &args[1];
    let p = parse_u64("p", &args[2])?;
    let degree = parse_u64("B", &args[3])?;
    let target = Point {
        x: parse_u64("x", &args[4])?,
        y: parse_u64("y", &args[5])?,
    };
    let budget = parse_u64("budget", &args[6])?;
    let max_degree = parse_u64("max_degree", &args[7])?;
    let out = &args[8];
    let construction_only = args.len() == 10;
    if frozen_input(id).ok_or("fixture not in frozen panel")?
        != (p, degree, target.x, target.y, budget)
        || max_degree != 32
        || (construction_only && degree != 16)
    {
        return Err("fixture or cap differs from frozen protocol".into());
    }
    if p >= 1u64 << 32 {
        return Err(
            "native f4_fp search backend requires p<2^32; M61 search is not supported".into(),
        );
    }
    if p % 12 != 7
        || p == 7
        || p == 19
        || !degree.is_power_of_two()
        || degree < 4
        || p <= 19
        || target.x >= p
        || target.y >= p
        || (p + 1) % (4 * degree) != 0
    {
        return Err("invalid curve/prime class/base/target contract".into());
    }
    let f = Field::new(p);
    if !on_curve(target, &f) {
        return Err("target not on E40".into());
    }
    if dickson(target.x, degree, &f) == 0 {
        return Err("target x in Dickson base".into());
    }
    let target_end = f.ops.get();
    let root_start = Instant::now();
    let mut torus_candidates = 0;
    let roots = dickson_roots(degree, &f, &mut torus_candidates)?;
    let columns = rational_columns(&roots, &f)?;
    if columns.len() != expected_columns(p, degree).ok_or("panel base absent")? {
        return Err("rational base column count differs from frozen preflight".into());
    }
    let root_ns = elapsed_ns(root_start);
    let root_end = f.ops.get();
    let geometric = columns.len() < 4;
    let order_start = Instant::now();
    let order = if geometric {
        None
    } else {
        Some(exact_curve_order(&f))
    };
    if let Some(n) = order {
        let expected = match p {
            367 => 399,
            8191 => 8024,
            131071 => 131017,
            _ => unreachable!(),
        };
        if n != expected {
            return Err("curve order differs from frozen fixture".into());
        }
    }
    let order_ns = if geometric {
        0
    } else {
        elapsed_ns(order_start)
    };
    let setup_end = f.ops.get();
    let circuit = if geometric {
        None
    } else {
        Some(lifted_circuit(p, degree, target)?)
    };
    let remaining = Duration::from_secs(budget)
        .saturating_sub(start.elapsed())
        .saturating_sub(Duration::from_millis(500));
    let f4_start = Instant::now();
    let report = if geometric || construction_only || remaining.is_zero() {
        None
    } else {
        Some(solve(
            &circuit.as_ref().unwrap().input,
            circuit.as_ref().unwrap().n_vars,
            p,
            &F4Options::new(Ordering::Grevlex, 32).with_budget(remaining),
        ))
    };
    let f4_ns = elapsed_ns(f4_start);
    let recovery_start = Instant::now();
    let mut candidates = Vec::new();
    let mut complete = false;
    let verdict;
    let mut censor_reason: Option<String> = None;
    let mut raw_solution_count = 0usize;
    if geometric {
        verdict = "geometric_refusal";
        complete = true;
    } else if construction_only {
        verdict = "construction_only";
        censor_reason = Some("b8_pair_not_verified_complete".into());
    } else if let Some(rep) = &report {
        if rep.timed_out {
            verdict = "undetermined";
            censor_reason = Some("f4_deadline".into());
        } else {
            match &rep.verdict {
                Verdict::Inconsistent => {
                    verdict = "miss";
                    complete = true;
                }
                Verdict::Undetermined => {
                    verdict = "undetermined";
                    censor_reason = Some("degree_or_incomplete_extraction".into());
                }
                Verdict::Solutions(solutions) => {
                    raw_solution_count = solutions.len();
                    let mut triples = solutions
                        .iter()
                        .map(|v| {
                            if v.len() != circuit.as_ref().unwrap().n_vars {
                                return Err("F4 solution length mismatch".to_string());
                            }
                            Ok((v[0], v[1], v[2]))
                        })
                        .collect::<Result<Vec<_>, _>>()?;
                    triples.sort_unstable();
                    triples.dedup();
                    for (a, b, v) in triples {
                        if start.elapsed() + Duration::from_millis(350)
                            >= Duration::from_secs(budget)
                        {
                            censor_reason = Some("candidate_recovery_deadline".into());
                            break;
                        }
                        candidates.push(evaluate_candidate(target, a, b, v, degree, &f)?);
                    }
                    if censor_reason.is_some() {
                        verdict = "undetermined";
                    } else {
                        verdict = if candidates.iter().any(|q| q.accepted) {
                            "solutions"
                        } else {
                            "miss"
                        };
                        complete = true;
                    }
                }
            }
        }
    } else {
        verdict = "undetermined";
        censor_reason = Some("no_time_for_f4".into());
    }
    let recovery_ns = elapsed_ns(recovery_start);
    let mut tsv = format!(
        "case\t{id}\t{p}\t{degree}\t{}\t{}\t{verdict}\t{}\t{}\n",
        target.x,
        target.y,
        candidates.len(),
        u8::from(complete)
    );
    for c in &candidates {
        tsv.push_str(&candidate_tsv(id, c));
    }
    let c = circuit.as_ref();
    let r = report.as_ref();
    let receipt = json!({
        "schema":"m61-dickson-y-matrix-producer/v1","source_sha256":source_sha256(),
        "fixture_id":id,"p":p,"b":degree,"target":{"x":target.x,"y":target.y},
        "verdict":verdict,"complete":complete,"candidate_count":candidates.len(),
        "raw_f4_solution_count":raw_solution_count,"censor_reason":censor_reason,
        "candidates":candidates.iter().map(candidate_json).collect::<Vec<_>>(),
        "limits":{"budget_seconds":budget,"max_pair_degree":max_degree,"virtual_memory_bytes":2147483648u64},
        "setup":{"method":"norm_one_torus_cayley","torus_candidates_tested":torus_candidates,
            "root_x_values_tested":degree,"dickson_roots":roots.len(),"rational_columns":columns.len(),
            "curve_order":order,"group_order_x_values_tested":if geometric{0}else{p},
            "target_ops":candidate_json_ops(ops_delta(target_end,FieldOps::default())),
            "roots_ops":candidate_json_ops(ops_delta(root_end,target_end)),
            "group_order_ops":candidate_json_ops(ops_delta(setup_end,root_end))},
        "construction":c.map(|z|json!({"n_vars":z.n_vars,"n_equations":z.input_polynomials,
            "input_terms":z.input_terms,"normalized_input_terms":z.input.iter().map(Vec::len).sum::<usize>(),
            "input_total_degree":z.input_degree,"h_coefficient_terms":z.h_coeff_terms,
            "symbolic_adds":z.stats.adds.to_string(),"symbolic_muls":z.stats.muls.to_string(),
            "created_polynomials":z.stats.created.to_string(),"max_terms_single":z.stats.max_terms_single,
            "max_total_degree_seen":z.stats.max_total_degree,
            "reduction_leading_terms":z.stats.reduction_leading_terms.to_string(),
            "normalization_inversions":z.input.len(),
            "normalization_muls":z.input.iter().map(Vec::len).sum::<usize>(),
            "kernel_packed_grevlex_eligible":z.n_vars<=15})),
        "f4":{"row_reduction_muls":r.map(|q|q.field_ops),"f4_runs":r.map(|q|q.f4_runs),
            "solving_degree":r.map(|q|q.solving_degree),"degree_reached":r.map(|q|q.degree_reached),
            "max_rows":r.map(|q|q.max_rows),"max_cols":r.map(|q|q.max_cols),
            "candidates_rejected":r.map(|q|q.candidates_rejected),"timed_out":r.map(|q|q.timed_out),
            "root_selection_ns":r.map(|q|q.root_selection_ns),
            "specialization_ns":r.map(|q|q.specialization_ns),
            "final_filter_ns":r.map(|q|q.final_filter_ns),
            "field_ops_note":"row reduction multiplication equivalents only; pre-processing, root extraction, specialization not fully field-metered"},
        "given_triple":{"candidate_count":candidates.len(),"all_accepted":candidates.iter().all(|q|q.accepted),
            "recovery_y_tests":candidates.iter().map(|q|q.recovery_y_tests).sum::<u64>(),
            "root_split_attempts":candidates.iter().map(|q|q.root_split_attempts).sum::<u64>(),
            "recovery_note":"fixed-degree deterministic character/gcd splitting with a charged O(p) exact fallback; no worst-case polylog witness recovery claim"},
        "timing":{"wall_ns":elapsed_ns(start),"process_cpu_ns":cpu_ns().saturating_sub(cpu_start),
            "root_setup_ns":root_ns,"group_order_ns":order_ns,
            "construction_ns":c.map(|q|q.construction_ns),"normalization_ns":c.map(|q|q.normalization_ns),
            "f4_ns":f4_ns,"candidate_recovery_ns":recovery_ns},
        "peak_rss_kib":peak_rss_kib(),
        "limitations":["native f4_fp supports p<2^32 only; no M61 search run",
            "B16 n_vars=19 crosses packed Grevlex eligibility n_vars<=15",
            "root extraction has a charged O(p) deterministic fallback",
            "lifted circuit is a definitional extension of expanded remainder ideal"]
    });
    write_output(out, &tsv, &receipt)
}

fn candidate_json_ops(o: FieldOps) -> serde_json::Value {
    json!({"adds":o.adds.to_string(),"muls":o.muls.to_string(),
        "inversions":o.inversions.to_string(),"pow_steps":o.pow_steps.to_string(),
        "pow_calls":o.pow_calls.to_string(),"quotient_mul_calls":o.quotient_mul_calls.to_string(),
        "quotient_pow_steps":o.quotient_pow_steps.to_string()})
}

fn control_manifest(id: &str) -> Option<(u64, u64, Point, u64, u64, u64)> {
    Some(match id {
        "planted" => (8191, 8, Point { x: 5653, y: 7768 }, 1557, 1926, 7501),
        "duplicate_column" => (8191, 8, Point { x: 7334, y: 6051 }, 4646, 3550, 6154),
        "nonrational_fibre" => (8191, 8, Point { x: 5653, y: 7768 }, 1, 7871, 976),
        "noninvertible" => (8191, 8, Point { x: 5653, y: 7768 }, 1, 945, 16),
        "zero_y_valid" => (31, 8, Point { x: 14, y: 13 }, 12, 2, 2),
        "zero_y_duplicate" => (31, 8, Point { x: 25, y: 11 }, 26, 5, 20),
        _ => return None,
    })
}

fn check_control(id: &str, c: &Candidate, p: u64, f: &Field) -> bool {
    let matches_h = |want: [u64; 4]| c.h == want;
    match id {
        "planted" => {
            c.c == 6294
                && matches_h([3182, p - 367, 2931, p - 2608])
                && c.guard_g == 2121
                && c.section_guard == 2301
                && c.u_zero
                && c.v_zero
                && c.x_discriminant == Some(388)
                && c.subresultant_gcd_degree == 0
                && c.accepted
        }
        "duplicate_column" => {
            c.c == 1934
                && matches_h([2371, p - 732, 1234, p - 1898])
                && c.u_zero
                && c.v_zero
                && c.x_discriminant == Some(0)
                && c.guard_g == 0
                && c.section_guard == 0
                && !c.accepted
        }
        "nonrational_fibre" => {
            let mut hp = c.h.to_vec();
            hp.push(1);
            let y = 1614;
            let deriv = [hp[1], f.mul(2, hp[2]), f.mul(3, hp[3]), 4 % p];
            c.c == 877
                && eval_poly(&hp, y, f) == 0
                && eval_poly(&deriv, y, f) == 0
                && !c.v_zero
                && !c.accepted
        }
        "noninvertible" => {
            c.c == 5296
                && matches_h([3170, 2126, p - 741, 3211])
                && c.v_zero
                && !c.u_zero
                && c.subresultant_gcd_degree == 1
                && !c.accepted
        }
        "zero_y_valid" => {
            c.c == 29
                && matches_h([0, p - 8, 12, 6])
                && c.u_zero
                && c.v_zero
                && c.guard_g == 20
                && c.section_guard == 11
                && c.x_discriminant.is_some_and(|d| d != 0)
                && c.accepted
                && c.points.iter().any(|q| q.y == 0)
        }
        "zero_y_duplicate" => {
            c.c == 23
                && matches_h([0, 4, p - 5, p - 7])
                && c.u_zero
                && c.v_zero
                && c.guard_g == 0
                && c.section_guard == 0
                && c.x_discriminant == Some(0)
                && !c.accepted
        }
        _ => false,
    }
}

fn run_control(args: &[String]) -> Result<(), String> {
    if args.len() != 3 {
        return Err("usage: --control NAME OUT_PREFIX".into());
    }
    let start = Instant::now();
    let cpu_start = cpu_ns();
    let name = &args[1];
    let out = &args[2];
    let id = format!("control_{name}");
    let mut bridge_extra = None;
    let (p, degree, target, candidates, passed, triples_tested, notes, control_ops) = if name
        == "m61_bridge"
    {
        let p = (1u64 << 61) - 1;
        let degree = 4096;
        let target = Point {
            x: 1828457499931826038,
            y: 1239401429278660386,
        };
        let (a, b, v) = (
            1902134277519223836,
            1615373725029876117,
            1058914580577802415,
        );
        let f = Field::new(p);
        if !on_curve(target, &f) || dickson(target.x, degree, &f) == 0 {
            return Err("selected M61 target invalid/outside-base contract".into());
        }
        let a0 = 4u64;
        let inv17 = f.inv(f.add(f.mul(a0, a0), 1))?;
        let g = Fp2(
            f.mul(f.sub(f.mul(a0, a0), 1), inv17),
            f.mul(f.mul(2, a0), inv17),
        );
        let z = fp2_pow(g, 1u64 << 47, &f);
        let expected_z = Fp2(1956871666301528361, 1817534817091370585);
        let z_ok = z == expected_z
            && fp2_pow(z, 2 * degree, &f) == Fp2(p - 1, 0)
            && fp2_pow(z, 4 * degree, &f) == Fp2(1, 0);
        let mut torus_candidates = 0;
        let roots = dickson_roots(degree, &f, &mut torus_candidates)?;
        let columns = rational_columns(&roots, &f)?;
        let expected_points = [
            Point {
                x: 842095219061443,
                y: 487383198153964255,
            },
            Point {
                x: 951067144996755,
                y: 690846449868707306,
            },
            Point {
                x: 2895607918236197,
                y: 146346831070724671,
            },
            Point {
                x: 4356267752523923,
                y: 1015528253174638712,
            },
        ];
        let base_ok = roots.len() == 4096
            && columns.len() == 2031
            && columns.iter().all(|q| q.y != 0)
            && columns.get(0..4) == Some(&expected_points);
        let candidate = evaluate_candidate(target, a, b, v, degree, &f)?;
        let mut witness = candidate.points.clone();
        witness.sort_unstable_by_key(|q| q.x);
        let guard_ok = candidate.c == 1649224170353772160
            && candidate.h
                == [
                    2031157834278842530,
                    589479623367389202,
                    1387864677060207328,
                    2271581286159352958,
                ]
            && candidate.u_zero
            && candidate.v_zero
            && candidate.k == 10923
            && candidate.bilinear_guard == 250399504100672884
            && candidate.guard_g == 190041972999836783
            && candidate.x_discriminant == Some(427141883309276191)
            && candidate.accepted
            && witness == expected_points;
        let passed = z_ok && base_ok && guard_ok;
        bridge_extra = Some(json!({"declared_curve_order":2305843009662956113u64,
                "torus_seed_a0":a0,"torus_z":[z.0,z.1],"torus_candidates_tested":torus_candidates,
                "torus_order_ok":z_ok,"dickson_roots":roots.len(),"rational_columns":columns.len(),
                "zero_ordinate_columns":columns.iter().filter(|q|q.y==0).count(),
                "first_four_canonical":columns.iter().take(4).map(|q|json!([q.x,q.y])).collect::<Vec<_>>(),
                "base_ok":base_ok,"guard_ok":guard_ok,
                "search_qualification":"supplied section only; native f4_fp cannot search p>=2^32"}));
        (
            p,
            degree,
            target,
            vec![candidate],
            passed,
            1,
            "selected M61 supplied-section bridge; no parameter search or miss certificate",
            f.ops.get(),
        )
    } else if name == "prime_class" {
        let f = Field::new(47);
        let u = 44;
        let ys = [15, 32];
        let xs = [9, 18, 20];
        let good = dickson(u, 4, &f) == 0
            && ys.iter().all(|&y| f.sub(f.mul(y, y), 40 % 47) == u)
            && xs.iter().all(|&x| rhs(x, &f) == f.mul(15, 15))
            && xs.iter().map(|&x| dickson(x, 4, &f)).collect::<Vec<_>>() == [35, 0, 12]
            && 47 % 12 != 7;
        (
            47,
            4,
            Point { x: 0, y: 0 },
            Vec::new(),
            good,
            0,
            "y-only predicate overaccepts outside p=7 mod 12 prime class",
            f.ops.get(),
        )
    } else if name == "guard_miss" {
        let p = 31;
        let degree = 8;
        let target = Point { x: 13, y: 11 };
        let f = Field::new(p);
        if !on_curve(target, &f) {
            return Err("guard-miss target invalid".into());
        }
        let mut survivors = Vec::new();
        for a in 0..p {
            for b in 0..p {
                for v in 0..p {
                    let c = evaluate_candidate(target, a, b, v, degree, &f)?;
                    if c.u_zero && c.v_zero {
                        survivors.push(c);
                    }
                }
            }
        }
        let good = survivors.len() == 5
            && survivors.iter().all(|c| {
                !c.accepted
                    && c.guard_g == 0
                    && c.section_guard == 0
                    && c.bilinear_guard == 0
                    && c.x_discriminant == Some(0)
            });
        (
            p,
            degree,
            target,
            survivors,
            good,
            p * p * p,
            "exhaustive 31^3 parameter scan; only U=V survivors emitted",
            f.ops.get(),
        )
    } else {
        let (p, degree, target, a, b, v) =
            control_manifest(name).ok_or("unknown frozen control")?;
        let f = Field::new(p);
        if !on_curve(target, &f) {
            return Err("control target not on E40".into());
        }
        let c = evaluate_candidate(target, a, b, v, degree, &f)?;
        let good = check_control(name, &c, p, &f);
        (
            p,
            degree,
            target,
            vec![c],
            good,
            1,
            "fixed supplied section; no global search",
            f.ops.get(),
        )
    };
    let mut tsv = format!(
        "case\t{id}\t{p}\t{degree}\t{}\t{}\tcontrol\t{}\t0\n",
        target.x,
        target.y,
        candidates.len()
    );
    for c in &candidates {
        tsv.push_str(&candidate_tsv(&id, c));
    }
    let receipt = json!({"schema":"m61-dickson-y-matrix-producer/v1","source_sha256":source_sha256(),
        "control_id":name,"fixture_id":id,"p":p,"b":degree,
        "target":{"x":target.x,"y":target.y},"verdict":"control","complete":false,
        "candidate_count":candidates.len(),"candidates":candidates.iter().map(candidate_json).collect::<Vec<_>>(),
        "passed":passed,"triples_tested":triples_tested,"notes":notes,
        "control_ops":candidate_json_ops(control_ops),"bridge":bridge_extra,
        "timing":{"wall_ns":elapsed_ns(start),"process_cpu_ns":cpu_ns().saturating_sub(cpu_start)},
        "peak_rss_kib":peak_rss_kib()});
    write_output(out, &tsv, &receipt)?;
    if passed {
        Ok(())
    } else {
        Err(format!("fixed control {name} failed"))
    }
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let result = match args.first().map(String::as_str) {
        Some("--fixture") => run_fixture(&args),
        Some("--control") => run_control(&args),
        _ => Err("usage: --fixture ... | --control NAME OUT_PREFIX".into()),
    };
    if let Err(error) = result {
        eprintln!("PRODUCER_ERROR: {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn eval_sp(s: &SP, values: &[u64], p: u64) -> u64 {
        s.0.iter().fold(0, |acc, (m, &c)| {
            let term = m.iter().enumerate().fold(c, |t, (i, &e)| {
                let power = (0..e).fold(1u64, |z, _| {
                    ((z as u128 * values[i] as u128) % p as u128) as u64
                });
                ((t as u128 * power as u128) % p as u128) as u64
            });
            ((acc as u128 + term as u128) % p as u128) as u64
        })
    }

    #[test]
    fn resultant_numeric_symbolic_and_target_factor_agree() {
        let cases = [
            (8191, Point { x: 5653, y: 7768 }, 1557, 1926, 7501),
            (8191, Point { x: 7334, y: 6051 }, 4646, 3550, 6154),
            (31, Point { x: 14, y: 13 }, 12, 2, 2),
            (31, Point { x: 25, y: 11 }, 26, 5, 20),
            (367, Point { x: 26, y: 350 }, 0, 1, 2),
        ];
        for (p, target, a, b, v) in cases {
            let f = Field::new(p);
            let (numeric, _) = h_numeric(target, a, b, v, &f).unwrap();
            let mut st = SymStats::default();
            let symbolic = h_symbolic(target, 3, p, &mut st).unwrap();
            let values = [a, b, v];
            assert_eq!(
                numeric,
                std::array::from_fn(|i| eval_sp(&symbolic[i], &values, p))
            );
        }
        let f = Field::new(367);
        assert!(h_numeric(Point { x: 26, y: 0 }, 10, 252, 37, &f).is_err());
    }

    #[test]
    fn planted_and_duplicate_have_distinct_guard_outcomes() {
        let f = Field::new(8191);
        let planted =
            evaluate_candidate(Point { x: 5653, y: 7768 }, 1557, 1926, 7501, 8, &f).unwrap();
        assert!(planted.u_zero && planted.v_zero && planted.accepted);
        assert_eq!(planted.c, 6294);
        assert_eq!(planted.x_discriminant, Some(388));
        assert_eq!(planted.points.len(), 4);
        let duplicate =
            evaluate_candidate(Point { x: 7334, y: 6051 }, 4646, 3550, 6154, 8, &f).unwrap();
        assert!(duplicate.u_zero && duplicate.v_zero && !duplicate.accepted);
        assert_eq!(duplicate.x_discriminant, Some(0));
        assert_eq!(duplicate.guard_g, 0);
    }

    #[test]
    fn zero_ordinate_controls_use_squarefree_guard() {
        let f = Field::new(31);
        let valid = evaluate_candidate(Point { x: 14, y: 13 }, 12, 2, 2, 8, &f).unwrap();
        let duplicate = evaluate_candidate(Point { x: 25, y: 11 }, 26, 5, 20, 8, &f).unwrap();
        assert!(valid.accepted && valid.points.iter().any(|q| q.y == 0));
        assert_eq!(valid.guard_g, 20);
        assert_eq!(duplicate.guard_g, 0);
        assert!(!duplicate.accepted);
    }

    #[test]
    fn lifted_equations_match_numeric_states_at_witness() {
        let p = 367;
        let target = Point { x: 26, y: 350 };
        let circuit = lifted_circuit(p, 4, target).unwrap();
        assert_eq!(circuit.n_vars, 11);
        assert_eq!(circuit.input_polynomials, 12);
        let f = Field::new(p);
        let (h, _) = h_numeric(target, 10, 252, 37, &f).unwrap();
        let u0 = [p - 40, 0, 1, 0];
        let mut s1 = qmul(&u0, &u0, &h, &f);
        s1[0] = f.sub(s1[0], 2);
        let mut s2 = qmul(&s1, &s1, &h, &f);
        s2[0] = f.sub(s2[0], 2);
        let mut values = vec![10, 252, 37];
        values.extend_from_slice(&s1);
        values.extend_from_slice(&s2);
        for poly in &circuit.input {
            let sum = poly.iter().fold(0u64, |acc, (mon, c)| {
                let term = mon.iter().enumerate().fold(*c, |t, (i, &e)| {
                    let power = (0..e).fold(1u64, |z, _| {
                        ((z as u128 * values[i] as u128) % p as u128) as u64
                    });
                    ((t as u128 * power as u128) % p as u128) as u64
                });
                ((acc as u128 + term as u128) % p as u128) as u64
            });
            assert_eq!(sum, 0);
        }
        assert_eq!(s2, [0; 4]);
    }

    #[test]
    fn lifted_b8_b16_recurrence_uses_parameter_dependent_reduction() {
        for (p, degree, target, a, b, v) in [
            (8191, 8, Point { x: 5653, y: 7768 }, 1557, 1926, 7501),
            (8191, 16, Point { x: 8109, y: 7732 }, 17, 29, 43),
        ] {
            let circuit = lifted_circuit(p, degree, target).unwrap();
            assert_eq!(circuit.n_vars, 3 + 4 * degree.trailing_zeros() as usize);
            assert_eq!(
                circuit.input_polynomials,
                4 * degree.trailing_zeros() as usize + 4
            );
            assert!(circuit.input_degree > 2);
            let f = Field::new(p);
            let (h, _) = h_numeric(target, a, b, v, &f).unwrap();
            let mut state = [p - 40, 0, 1, 0];
            let mut values = vec![a, b, v];
            for _ in 0..degree.trailing_zeros() {
                state = qmul(&state, &state, &h, &f);
                state[0] = f.sub(state[0], 2);
                values.extend_from_slice(&state);
            }
            for (i, poly) in circuit.input.iter().enumerate() {
                let sum = poly.iter().fold(0u64, |acc, (mono, coeff)| {
                    let term = mono.iter().enumerate().fold(*coeff, |t, (j, &power)| {
                        let x = (0..power).fold(1u64, |z, _| {
                            ((z as u128 * values[j] as u128) % p as u128) as u64
                        });
                        ((t as u128 * x as u128) % p as u128) as u64
                    });
                    ((acc as u128 + term as u128) % p as u128) as u64
                });
                let final_start = 4 * degree.trailing_zeros() as usize;
                assert_eq!(
                    sum,
                    if i < final_start {
                        0
                    } else {
                        state[i - final_start]
                    }
                );
            }
        }
    }
}
