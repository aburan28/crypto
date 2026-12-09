//! Compact coordinate-only five-column Dickson residue-chain candidate.
//! Complete field-work accounting is NOT supplied by f4_fp::solve: its
//! field_ops counter counts row reduction only. All such values stay partial.

use crypto_lib::cryptanalysis::f4_fp::{
    f4, normalise, solve, F4Options, F4ResourceLimits, Ordering, Poly, Verdict,
};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::cell::Cell;
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::time::{Duration, Instant};

const MAX_SYMBOLIC_PRODUCTS: u64 = 30_000_000;
const MAX_SYMBOLIC_TERMS: usize = 250_000;
const MAX_DEGREE: u32 = 64;
const F4_LIMITS: F4ResourceLimits = F4ResourceLimits {
    max_pairs: 100_000,
    max_symbolic_monomials: 250_000,
    max_matrix_entries: 8_000_000,
};

type Mono = Vec<u32>;

#[derive(Clone, Copy, Debug, Default)]
struct Ops {
    adds: u128,
    muls: u128,
    invs: u128,
}

#[derive(Debug)]
struct Field {
    p: u64,
    ops: Cell<Ops>,
}

impl Field {
    fn new(p: u64) -> Self {
        Self {
            p,
            ops: Cell::new(Ops::default()),
        }
    }
    fn add(&self, a: u64, b: u64) -> u64 {
        let mut q = self.ops.get();
        q.adds += 1;
        self.ops.set(q);
        ((a as u128 + b as u128) % self.p as u128) as u64
    }
    fn sub(&self, a: u64, b: u64) -> u64 {
        let mut q = self.ops.get();
        q.adds += 1;
        self.ops.set(q);
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }
    fn mul(&self, a: u64, b: u64) -> u64 {
        let mut q = self.ops.get();
        q.muls += 1;
        self.ops.set(q);
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut z = 1;
        while e != 0 {
            if e & 1 != 0 {
                z = self.mul(z, a);
            }
            e >>= 1;
            if e != 0 {
                a = self.mul(a, a);
            }
        }
        z
    }
    fn inv(&self, a: u64) -> Result<u64, String> {
        if a == 0 {
            return Err("inverse of zero".into());
        }
        let mut q = self.ops.get();
        q.invs += 1;
        self.ops.set(q);
        Ok(self.pow(a, self.p - 2))
    }
    fn counts(&self) -> Value {
        let q = self.ops.get();
        json!({"adds":q.adds.to_string(),"muls":q.muls.to_string(),"inversions":q.invs.to_string()})
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Fp2(u64, u64);
fn fp2_mul(a: Fp2, b: Fp2, f: &Field) -> Fp2 {
    Fp2(
        f.sub(f.mul(a.0, b.0), f.mul(a.1, b.1)),
        f.add(f.mul(a.0, b.1), f.mul(a.1, b.0)),
    )
}
fn fp2_pow(mut a: Fp2, mut e: u64, f: &Field) -> Fp2 {
    let mut z = Fp2(1, 0);
    while e != 0 {
        if e & 1 != 0 {
            z = fp2_mul(z, a, f);
        }
        e >>= 1;
        if e != 0 {
            a = fp2_mul(a, a, f);
        }
    }
    z
}
fn dickson(mut x: u64, b: u64, f: &Field) -> u64 {
    let mut n = b;
    while n > 1 {
        x = f.sub(f.mul(x, x), 2);
        n >>= 1;
    }
    x
}
fn torus_roots(p: u64, b: u64, f: &Field) -> Result<(Vec<u64>, usize), String> {
    let seed = match p {
        8191 => 4,
        131071 => 5,
        _ => return Err("unsupported prime".into()),
    };
    if (p + 1) % (4 * b) != 0 {
        return Err("4B does not divide p+1".into());
    }
    let a2 = f.mul(seed, seed);
    let den = f.inv(f.add(a2, 1))?;
    let g = Fp2(f.mul(f.sub(a2, 1), den), f.mul(f.mul(2, seed), den));
    if fp2_pow(g, p + 1, f) != Fp2(1, 0) || fp2_pow(g, (p + 1) / 2, f) != Fp2(p - 1, 0) {
        return Err("frozen torus seed has wrong order".into());
    }
    let z = fp2_pow(g, (p + 1) / (4 * b), f);
    if fp2_pow(z, 2 * b, f) != Fp2(p - 1, 0) {
        return Err("4B torus root has wrong order".into());
    }
    let step = fp2_mul(z, z, f);
    let mut cur = z;
    let mut roots = Vec::with_capacity(b as usize);
    for _ in 0..b {
        let x = f.add(cur.0, cur.0);
        if dickson(x, b, f) != 0 {
            return Err("Dickson torus trace failed".into());
        }
        roots.push(x);
        cur = fp2_mul(cur, step, f);
    }
    roots.sort_unstable();
    roots.dedup();
    if roots.len() != b as usize {
        return Err("torus roots not distinct".into());
    }
    let mut l = 0;
    for &x in &roots {
        let y2 = rhs(x, f);
        if y2 == 0 {
            l += 1;
            continue;
        }
        if f.pow(y2, (p - 1) / 2) == 1 {
            l += 1;
        }
    }
    Ok((roots, l))
}
fn rhs(x: u64, f: &Field) -> u64 {
    f.add(f.sub(f.mul(f.mul(x, x), x), f.mul(3, x)), 40 % f.p)
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Pn {
    n_vars: usize,
    terms: BTreeMap<Mono, u64>,
}
#[derive(Debug)]
struct Sym {
    p: u64,
    adds: u128,
    muls: u128,
    created: u64,
    max_terms: usize,
    max_degree: u32,
    eliminated_terms: u64,
    max_x_terms: usize,
    budget: Duration,
    start: Instant,
}
impl Sym {
    fn new(p: u64, budget: Duration) -> Self {
        Self {
            p,
            adds: 0,
            muls: 0,
            created: 0,
            max_terms: 0,
            max_degree: 0,
            eliminated_terms: 0,
            max_x_terms: 0,
            budget,
            start: Instant::now(),
        }
    }
    fn check(&self) -> Result<(), String> {
        if self.muls > u128::from(MAX_SYMBOLIC_PRODUCTS) {
            return Err("symbolic_product_limit".into());
        }
        if self.start.elapsed() >= self.budget {
            return Err("symbolic_deadline".into());
        }
        Ok(())
    }
    fn observe(&mut self, v: Pn) -> Result<Pn, String> {
        self.created += 1;
        self.max_terms = self.max_terms.max(v.terms.len());
        if v.terms.len() > MAX_SYMBOLIC_TERMS {
            return Err("symbolic_term_limit".into());
        }
        for k in v.terms.keys() {
            self.max_degree = self.max_degree.max(k.iter().sum());
        }
        self.check()?;
        Ok(v)
    }
    fn counts(&self) -> Value {
        json!({"adds":self.adds.to_string(),"muls":self.muls.to_string(),
            "created_polynomials":self.created,"max_terms_single":self.max_terms,
            "max_parameter_degree_seen":self.max_degree,
            "eliminated_x_terms":self.eliminated_terms,"max_x_polynomial_terms":self.max_x_terms,
            "product_limit":MAX_SYMBOLIC_PRODUCTS,"term_limit":MAX_SYMBOLIC_TERMS})
    }
}
impl Pn {
    fn zero(n_vars: usize) -> Self {
        Self {
            n_vars,
            terms: BTreeMap::new(),
        }
    }
    fn constant(n_vars: usize, c: u64) -> Self {
        if c == 0 {
            Self::zero(n_vars)
        } else {
            Self {
                n_vars,
                terms: BTreeMap::from([(vec![0; n_vars], c)]),
            }
        }
    }
    fn var(n_vars: usize, i: usize) -> Self {
        let mut m = vec![0; n_vars];
        m[i] = 1;
        Self {
            n_vars,
            terms: BTreeMap::from([(m, 1)]),
        }
    }
    fn add(&self, b: &Self, s: &mut Sym) -> Result<Self, String> {
        if self.n_vars != b.n_vars {
            return Err("polynomial arity mismatch".into());
        }
        let mut z = self.terms.clone();
        for (m, &c) in &b.terms {
            s.adds += 1;
            let v = ((z.get(m).copied().unwrap_or(0) as u128 + c as u128) % s.p as u128) as u64;
            if v == 0 {
                z.remove(m);
            } else {
                z.insert(m.clone(), v);
            }
        }
        s.observe(Self {
            n_vars: self.n_vars,
            terms: z,
        })
    }
    fn sub(&self, b: &Self, s: &mut Sym) -> Result<Self, String> {
        if self.n_vars != b.n_vars {
            return Err("polynomial arity mismatch".into());
        }
        let mut z = self.terms.clone();
        for (m, &c) in &b.terms {
            s.adds += 1;
            let a = z.get(m).copied().unwrap_or(0);
            let v = if a >= c { a - c } else { s.p - (c - a) };
            if v == 0 {
                z.remove(m);
            } else {
                z.insert(m.clone(), v);
            }
        }
        s.observe(Self {
            n_vars: self.n_vars,
            terms: z,
        })
    }
    fn mul(&self, b: &Self, s: &mut Sym) -> Result<Self, String> {
        if self.n_vars != b.n_vars {
            return Err("polynomial arity mismatch".into());
        }
        let mut z = BTreeMap::<Mono, u64>::new();
        for (a, &c) in &self.terms {
            for (d, &e) in &b.terms {
                let m = a.iter().zip(d).map(|(x, y)| x + y).collect::<Vec<_>>();
                s.muls += 1;
                s.adds += 1;
                let product = ((c as u128 * e as u128) % s.p as u128) as u64;
                let old = z.get(&m).copied().unwrap_or(0);
                let v = ((old as u128 + product as u128) % s.p as u128) as u64;
                if v == 0 {
                    z.remove(&m);
                } else {
                    z.insert(m, v);
                }
                if s.muls % 4096 == 0 {
                    if z.len() > MAX_SYMBOLIC_TERMS {
                        return Err("symbolic_term_limit".into());
                    }
                    s.check()?;
                }
            }
        }
        s.observe(Self {
            n_vars: self.n_vars,
            terms: z,
        })
    }
    fn to_f4(&self) -> Poly {
        self.terms.iter().map(|(m, &c)| (m.clone(), c)).collect()
    }
    fn eval(&self, v: &[u64], p: u64) -> u64 {
        assert_eq!(v.len(), self.n_vars);
        self.terms
            .iter()
            .map(|(m, &c)| {
                let mut z = c as u128;
                for i in 0..self.n_vars {
                    z = z * pow_plain(v[i], m[i], p) as u128 % p as u128;
                }
                z as u64
            })
            .fold(0, |a, b| ((a as u128 + b as u128) % p as u128) as u64)
    }
}
fn pow_plain(mut x: u64, mut e: u32, p: u64) -> u64 {
    let mut z = 1;
    while e != 0 {
        if e & 1 != 0 {
            z = ((z as u128 * x as u128) % p as u128) as u64;
        }
        x = ((x as u128 * x as u128) % p as u128) as u64;
        e >>= 1;
    }
    z
}
fn poly_mul(a: &[Pn], b: &[Pn], s: &mut Sym) -> Result<Vec<Pn>, String> {
    let n_vars = a
        .first()
        .or_else(|| b.first())
        .ok_or("empty coefficient polynomial")?
        .n_vars;
    let mut z = vec![Pn::zero(n_vars); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let t = x.mul(y, s)?;
            z[i + j] = z[i + j].add(&t, s)?;
        }
    }
    Ok(z)
}
fn poly_sub(a: &[Pn], b: &[Pn], s: &mut Sym) -> Result<Vec<Pn>, String> {
    let n_vars = a
        .first()
        .or_else(|| b.first())
        .ok_or("empty coefficient polynomial")?
        .n_vars;
    let mut z = Vec::new();
    for i in 0..a.len().max(b.len()) {
        let x = a.get(i).cloned().unwrap_or_else(|| Pn::zero(n_vars));
        let y = b.get(i).cloned().unwrap_or_else(|| Pn::zero(n_vars));
        z.push(x.sub(&y, s)?);
    }
    Ok(z)
}
struct System {
    input: Vec<Poly>,
    equations: Vec<Pn>,
    q: Vec<Pn>,
    final_remainder: Vec<Pn>,
    stage_terms: Vec<Value>,
    n_vars: usize,
    state_blocks: usize,
    terms: usize,
    degree: u32,
    construction_ns: u128,
    normalization_ns: u128,
}
fn build_q(p: u64, r: u64, y: u64, n_vars: usize, s: &mut Sym) -> Result<Vec<Pn>, String> {
    let bv = Pn::var(n_vars, 0);
    let cv = Pn::var(n_vars, 1);
    let uv = Pn::var(n_vars, 2);
    let vv = Pn::var(n_vars, 3);
    let cr = Pn::constant(n_vars, r);
    let cs = Pn::constant(n_vars, y);
    let r2 = ((r as u128 * r as u128) % p as u128) as u64;
    let r3 = ((r2 as u128 * r as u128) % p as u128) as u64;
    let ur = uv.mul(&cr, s)?;
    let urv = ur.add(&vv, s)?;
    let su = urv.mul(&cs, s)?;
    let br2 = bv.mul(&Pn::constant(n_vars, r2), s)?;
    let cr1 = cv.mul(&cr, s)?;
    let d = su
        .sub(&Pn::constant(n_vars, r3), s)?
        .sub(&br2, s)?
        .sub(&cr1, s)?;
    let a = vec![d, cv, bv, Pn::constant(n_vars, 1)];
    let line = vec![vv, uv];
    let f = vec![
        Pn::constant(n_vars, 40 % p),
        Pn::constant(n_vars, p - 3),
        Pn::zero(n_vars),
        Pn::constant(n_vars, 1),
    ];
    let a2 = poly_mul(&a, &a, s)?;
    let line2 = poly_mul(&line, &line, s)?;
    let fl2 = poly_mul(&f, &line2, s)?;
    let w = poly_sub(&a2, &fl2, s)?;
    if w.len() != 7 || w[6] != Pn::constant(n_vars, 1) {
        return Err("sextic not monic".into());
    }
    let mut q = vec![Pn::zero(n_vars); 6];
    q[5] = Pn::constant(n_vars, 1);
    for i in (1..=5).rev() {
        let t = q[i].mul(&cr, s)?;
        q[i - 1] = w[i].add(&t, s)?;
    }
    let constant_check = q[0].mul(&cr, s)?.add(&w[0], s)?;
    if constant_check != Pn::zero(n_vars) {
        return Err("target root synthetic division failed".into());
    }
    Ok(q)
}

fn reduce_square(current: &[Pn], q: &[Pn], s: &mut Sym) -> Result<Vec<Pn>, String> {
    let n_vars = current.first().ok_or("empty residue")?.n_vars;
    let mut square = poly_mul(current, current, s)?;
    s.max_x_terms = s
        .max_x_terms
        .max(square.iter().map(|v| v.terms.len()).sum());
    for k in (5..square.len()).rev() {
        let lead = square[k].clone();
        s.eliminated_terms += lead.terms.len() as u64;
        for j in 0..5 {
            let product = lead.mul(&q[j], s)?;
            square[k - 5 + j] = square[k - 5 + j].sub(&product, s)?;
        }
        square[k] = Pn::zero(n_vars);
    }
    let mut out = square[..5].to_vec();
    out[0] = out[0].sub(&Pn::constant(n_vars, 2), s)?;
    s.max_x_terms = s.max_x_terms.max(out.iter().map(|v| v.terms.len()).sum());
    Ok(out)
}

fn build_system(p: u64, b: u64, r: u64, y: u64, s: &mut Sym) -> Result<System, String> {
    let start = Instant::now();
    if b < 8 || !b.is_power_of_two() {
        return Err("B must be a dyadic degree at least eight".into());
    }
    let depth = b.trailing_zeros() as usize;
    let state_blocks = depth - 3;
    let n_vars = 4 + 5 * state_blocks;
    let q = build_q(p, r, y, n_vars, s)?;
    let mut previous = vec![
        Pn::constant(n_vars, 2),
        Pn::zero(n_vars),
        Pn::constant(n_vars, p - 4),
        Pn::zero(n_vars),
        Pn::constant(n_vars, 1),
    ];
    let mut equations = Vec::<Pn>::new();
    let mut stage_terms = Vec::<Value>::new();
    for block in 0..state_blocks {
        let stage = block + 3;
        let reduced = reduce_square(&previous, &q, s)?;
        let next = (0..5)
            .map(|coefficient| Pn::var(n_vars, 4 + 5 * block + coefficient))
            .collect::<Vec<_>>();
        let begin = equations.len();
        for coefficient in 0..5 {
            equations.push(next[coefficient].sub(&reduced[coefficient], s)?);
        }
        stage_terms.push(json!({
            "stage":stage,
            "kind":"state_assignment",
            "equation_terms":equations[begin..].iter().map(|v|v.terms.len()).collect::<Vec<_>>()
        }));
        previous = next;
    }
    let final_remainder = reduce_square(&previous, &q, s)?;
    stage_terms.push(json!({
        "stage":depth,
        "kind":"final_zero",
        "equation_terms":final_remainder.iter().map(|v|v.terms.len()).collect::<Vec<_>>()
    }));
    equations.extend(final_remainder.iter().cloned());
    let terms = equations.iter().map(|v| v.terms.len()).sum();
    let degree = equations
        .iter()
        .flat_map(|v| v.terms.keys())
        .map(|m| m.iter().sum())
        .max()
        .unwrap_or(0);
    let construction_ns = start.elapsed().as_nanos();
    let norm_start = Instant::now();
    let input = equations
        .iter()
        .map(|v| normalise(&v.to_f4(), p, Ordering::Grevlex))
        .filter(|v| !v.is_empty())
        .collect();
    let normalization_ns = norm_start.elapsed().as_nanos();
    Ok(System {
        input,
        equations,
        q,
        final_remainder,
        stage_terms,
        n_vars,
        state_blocks,
        terms,
        degree,
        construction_ns,
        normalization_ns,
    })
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Point {
    x: u64,
    y: u64,
}
fn point_add(
    a: Option<Point>,
    b: Option<Point>,
    f: &Field,
    calls: &mut u64,
) -> Result<Option<Point>, String> {
    *calls += 1;
    let (Some(a), Some(b)) = (a, b) else {
        return Ok(a.or(b));
    };
    if a.x == b.x && f.add(a.y, b.y) == 0 {
        return Ok(None);
    }
    let slope = if a.x == b.x {
        if a.y == 0 {
            return Ok(None);
        }
        let num = f.sub(f.mul(3, f.mul(a.x, a.x)), 3);
        f.mul(num, f.inv(f.mul(2, a.y))?)
    } else {
        f.mul(f.sub(b.y, a.y), f.inv(f.sub(b.x, a.x))?)
    };
    let x = f.sub(f.sub(f.mul(slope, slope), a.x), b.x);
    let y = f.sub(f.mul(slope, f.sub(a.x, x)), a.y);
    Ok(Some(Point { x, y }))
}
fn q_numeric(
    f: &Field,
    r: u64,
    y: u64,
    values: [u64; 4],
) -> Result<([u64; 6], [u64; 4], u64), String> {
    let [b, c, u, v] = values;
    let r2 = f.mul(r, r);
    let r3 = f.mul(r2, r);
    let d = f.sub(
        f.sub(f.sub(f.mul(y, f.add(f.mul(u, r), v)), r3), f.mul(b, r2)),
        f.mul(c, r),
    );
    let a = [d, c, b, 1u64];
    let line = [v, u];
    let curve = [40 % f.p, f.p - 3, 0, 1];
    let mut w = [0u64; 7];
    for i in 0..4 {
        for j in 0..4 {
            w[i + j] = f.add(w[i + j], f.mul(a[i], a[j]));
        }
    }
    for i in 0..4 {
        for j in 0..2 {
            for k in 0..2 {
                w[i + j + k] = f.sub(w[i + j + k], f.mul(curve[i], f.mul(line[j], line[k])));
            }
        }
    }
    if w[6] != 1 {
        return Err("numeric sextic not monic".into());
    }
    let mut q = [0u64; 6];
    q[5] = 1;
    for i in (1..=5).rev() {
        q[i - 1] = f.add(w[i], f.mul(r, q[i]));
    }
    if w[0] != f.sub(0, f.mul(r, q[0])) {
        return Err("numeric target root failed".into());
    }
    Ok((q, a, d))
}
fn q_eval(q: &[u64; 6], x: u64, f: &Field) -> u64 {
    let mut z = 0;
    for &c in q.iter().rev() {
        z = f.add(f.mul(z, x), c);
    }
    z
}
fn recover(f: &Field, roots: &[u64], target: Point, v: [u64; 4]) -> Value {
    let start = f.ops.get();
    let mut group_calls = 0;
    let (q, _a, d) = match q_numeric(f, target.x, target.y, v) {
        Ok(z) => z,
        Err(e) => return json!({"values":v,"valid":false,"reason":e}),
    };
    let mut points = Vec::<Point>::new();
    for &x in roots {
        if q_eval(&q, x, f) != 0 {
            continue;
        }
        let denom = f.add(f.mul(v[2], x), v[3]);
        if denom == 0 {
            return json!({"values":v,"valid":false,"reason":"zero_denominator","q":q});
        }
        let ax = f.add(f.mul(f.add(f.mul(f.add(x, v[0]), x), v[1]), x), d);
        // ax=x^3+b*x^2+c*x+d via Horner, with b=v[0],c=v[1].
        let y = f.mul(
            f.sub(0, ax),
            match f.inv(denom) {
                Ok(i) => i,
                Err(e) => return json!({"values":v,"valid":false,"reason":e}),
            },
        );
        if f.mul(y, y) != rhs(x, f) {
            return json!({"values":v,"valid":false,"reason":"off_curve","q":q});
        }
        points.push(Point { x, y });
    }
    if points.len() != 5 {
        return json!({"values":v,"valid":false,"reason":"wrong_distinct_root_count","root_count":points.len(),"q":q});
    }
    let mut sum = None;
    for &p in &points {
        sum = match point_add(sum, Some(p), f, &mut group_calls) {
            Ok(q) => q,
            Err(e) => return json!({"values":v,"valid":false,"reason":e}),
        };
    }
    if sum != Some(target) {
        return json!({"values":v,"valid":false,"reason":"wrong_group_sum","q":q});
    }
    let end = f.ops.get();
    json!({"values":v,"d":d,"q":q,"points":points.iter().map(|p|json!([p.x,p.y])).collect::<Vec<_>>(),
        "valid":true,"group_add_calls":group_calls,
        "field_adds":(end.adds-start.adds).to_string(),"field_muls":(end.muls-start.muls).to_string(),
        "field_inversions":(end.invs-start.invs).to_string()})
}

fn parse(name: &str, s: &str) -> Result<u64, String> {
    s.parse::<u64>().map_err(|_| format!("invalid {name}"))
}
fn run(args: &[String]) -> Result<Value, String> {
    if args.len() != 8 {
        return Err("usage: m5-residue-chain-solver ID p B r s budget_seconds output.json".into());
    }
    let id = &args[1];
    if id.is_empty()
        || !id
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
    {
        return Err("invalid ID".into());
    }
    let p = parse("p", &args[2])?;
    let b = parse("B", &args[3])?;
    let r = parse("r", &args[4])?;
    let y = parse("s", &args[5])?;
    let budget_s = parse("budget_seconds", &args[6])?;
    if !matches!((p, b), (8191, 8) | (8191, 16) | (131071, 16) | (131071, 32))
        || r >= p
        || y >= p
        || budget_s == 0
        || budget_s > 180
    {
        return Err("input outside frozen public toy panel or budget range".into());
    }
    let wall_start = Instant::now();
    let f = Field::new(p);
    let target = Point { x: r, y };
    if f.mul(y, y) != rhs(r, &f) {
        return Err("target off E40".into());
    }
    let (roots, l) = torus_roots(p, b, &f)?;
    if roots.binary_search(&r).is_ok() {
        return Err("target in Dickson base; direct lookup branch".into());
    }
    let expected_l = match (p, b) {
        (8191, 8) => 5,
        (8191, 16) => 9,
        (131071, 16) => 8,
        (131071, 32) => 11,
        _ => unreachable!(),
    };
    if l != expected_l {
        return Err("rational column census mismatch".into());
    }
    let setup_counts = f.counts();
    let setup_ns = wall_start.elapsed().as_nanos();
    let mut sym = Sym::new(
        p,
        Duration::from_secs(budget_s).saturating_sub(wall_start.elapsed()),
    );
    let mut status = "undetermined";
    let mut reason: Option<String> = None;
    let mut construction = Value::Null;
    let mut f4_preflight = Value::Null;
    let mut solving = Value::Null;
    let mut witnesses: Vec<Value> = Vec::new();
    let mut complete = false;
    match build_system(p, b, r, y, &mut sym) {
        Err(e) => reason = Some(e),
        Ok(system) => {
            let input_terms_normalized: usize = system.input.iter().map(|v| v.len()).sum();
            construction = json!({"input_terms":system.terms,"input_terms_normalized":input_terms_normalized,
                "input_degree":system.degree,"n_vars":system.n_vars,"n_equations":system.input.len(),
                "state_blocks":system.state_blocks,
                "variable_order":"b,c,u,v,then residue blocks C3,C4,... coefficient-low-to-high",
                "q_terms":system.q.iter().map(|x|x.terms.len()).collect::<Vec<_>>(),
                "final_remainder_terms":system.final_remainder.iter().map(|x|x.terms.len()).collect::<Vec<_>>(),
                "stage_terms":system.stage_terms,
                "construction_ns":system.construction_ns.to_string(),
                "normalization_ns":system.normalization_ns.to_string(),"symbolic":sym.counts()});
            let remaining = Duration::from_secs(budget_s)
                .saturating_sub(wall_start.elapsed())
                .saturating_sub(Duration::from_millis(500));
            if remaining.is_zero() {
                reason = Some("budget_consumed_by_construction".into());
            } else {
                let mut opts = F4Options::new(Ordering::Grevlex, MAX_DEGREE).with_budget(remaining);
                opts.resource_limits = Some(F4_LIMITS);
                let pre = f4(&system.input, system.n_vars, p, &opts);
                f4_preflight = json!({"inconsistent":pre.inconsistent,"timed_out":pre.timed_out,
                    "resource_limit":pre.resource_limit,"pairs_above_bound":pre.pairs_above_bound,
                    "degree_reached":pre.degree_reached,"solving_degree":pre.solving_degree,
                    "steps":pre.steps,"max_rows":pre.max_rows,"max_cols":pre.max_cols,
                    "row_reduction_muls_partial":pre.field_ops});
                if pre.timed_out {
                    reason = Some("f4_preflight_deadline".into());
                } else if pre.resource_limit.is_some() {
                    reason = Some("f4_preflight_resource_limit".into());
                } else if pre.inconsistent {
                    status = "miss";
                    complete = true;
                } else {
                    let left = Duration::from_secs(budget_s)
                        .saturating_sub(wall_start.elapsed())
                        .saturating_sub(Duration::from_millis(500));
                    if left.is_zero() {
                        reason = Some("budget_consumed_by_f4_preflight".into());
                    } else {
                        let mut search_opts =
                            F4Options::new(Ordering::Grevlex, MAX_DEGREE).with_budget(left);
                        search_opts.resource_limits = Some(F4_LIMITS);
                        let report = solve(&system.input, system.n_vars, p, &search_opts);
                        solving = json!({"verdict":match &report.verdict{Verdict::Solutions(_)=>"solutions",Verdict::Inconsistent=>"inconsistent",Verdict::Undetermined=>"undetermined"},
                            "timed_out":report.timed_out,"f4_runs":report.f4_runs,
                            "degree_reached":report.degree_reached,"solving_degree":report.solving_degree,
                            "max_rows":report.max_rows,"max_cols":report.max_cols,
                            "row_reduction_muls_partial":report.field_ops,
                            "root_selection_ns":report.root_selection_ns,
                            "specialization_ns":report.specialization_ns,
                            "final_filter_ns":report.final_filter_ns,
                            "candidates_rejected":report.candidates_rejected});
                        if report.timed_out {
                            reason = Some("solve_deadline".into());
                        } else {
                            match report.verdict {
                                Verdict::Inconsistent => {
                                    status = "miss";
                                    complete = true;
                                }
                                Verdict::Undetermined => {
                                    reason = Some("solve_incomplete_or_resource_limit".into())
                                }
                                Verdict::Solutions(solutions) => {
                                    for v in solutions {
                                        if v.len() != system.n_vars {
                                            return Err("F4 returned wrong assignment arity".into());
                                        }
                                        let polynomial_system_valid = system
                                            .equations
                                            .iter()
                                            .all(|equation| equation.eval(&v, p) == 0);
                                        let mut witness = if polynomial_system_valid {
                                            recover(&f, &roots, target, [v[0], v[1], v[2], v[3]])
                                        } else {
                                            json!({
                                                "values":[v[0],v[1],v[2],v[3]],
                                                "valid":false,
                                                "reason":"assignment_failed_polynomial_replay"
                                            })
                                        };
                                        if let Some(object) = witness.as_object_mut() {
                                            object.insert("aux_values".into(), json!(&v[4..]));
                                            object.insert(
                                                "polynomial_system_valid".into(),
                                                json!(polynomial_system_valid),
                                            );
                                        }
                                        witnesses.push(witness);
                                    }
                                    if witnesses.iter().any(|w| w["valid"] == true) {
                                        complete = true;
                                        status = "relation";
                                    } else if !witnesses.is_empty() {
                                        reason = Some("all_f4_candidates_failed_recovery".into());
                                    } else {
                                        complete = true;
                                        status = "miss";
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    let mut sha = Sha256::new();
    sha.update(include_bytes!("main.rs"));
    sha.update([0]);
    sha.update(include_bytes!("../Cargo.toml"));
    sha.update([0]);
    sha.update(include_bytes!("../../PROTOCOL.md"));
    let source_sha = format!("{:x}", sha.finalize());
    Ok(
        json!({"schema":"m5-residue-chain-solver/v1","source_sha256":source_sha,"id":id,
        "p":p,"B":b,"target":[r,y],"status":status,"complete":complete,"censor_reason":reason,
        "limits":{"wall_seconds":budget_s,"max_degree":MAX_DEGREE,"external_rlimit_as_bytes":2147483648u64,
            "max_pairs":F4_LIMITS.max_pairs,"max_symbolic_monomials":F4_LIMITS.max_symbolic_monomials,
            "max_matrix_entries":F4_LIMITS.max_matrix_entries,"max_symbolic_products":MAX_SYMBOLIC_PRODUCTS,
            "max_symbolic_terms":MAX_SYMBOLIC_TERMS},
        "setup":{"dickson_roots":roots.len(),"rational_columns":l,"field_ops":setup_counts,"wall_ns":setup_ns.to_string()},
        "construction":construction,"symbolic_prefix":sym.counts(),"f4_preflight":f4_preflight,
        "solve":solving,"witnesses":witnesses,"total_numeric_field_ops":f.counts(),
        "total_wall_ns":wall_start.elapsed().as_nanos().to_string(),
        "cost_status":"construction counts are exact for this builder; F4 row counts are partial; complete field-work total unavailable; O(B) gate unpriced"}),
    )
}
fn main() {
    let args: Vec<String> = env::args().collect();
    match run(&args) {
        Ok(receipt) => {
            let path = &args[7];
            let value = serde_json::to_vec_pretty(&receipt).expect("serialize receipt");
            if let Err(e) = fs::write(path, value) {
                eprintln!("write receipt: {e}");
                std::process::exit(2);
            }
            println!(
                "status={} complete={} reason={}",
                receipt["status"].as_str().unwrap_or("?"),
                receipt["complete"],
                receipt["censor_reason"]
            );
        }
        Err(e) => {
            eprintln!("m5 residue-chain solver error: {e}");
            std::process::exit(1);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    fn numeric_reduce_square(current: [u64; 5], q: [u64; 6], f: &Field) -> [u64; 5] {
        let mut square = [0u64; 9];
        for i in 0..5 {
            for j in 0..5 {
                square[i + j] = f.add(square[i + j], f.mul(current[i], current[j]));
            }
        }
        for k in (5..9).rev() {
            let lead = square[k];
            for j in 0..5 {
                square[k - 5 + j] = f.sub(square[k - 5 + j], f.mul(lead, q[j]));
            }
            square[k] = 0;
        }
        square[0] = f.sub(square[0], 2);
        [square[0], square[1], square[2], square[3], square[4]]
    }

    fn compact_assignment(
        p: u64,
        b: u64,
        target: (u64, u64),
        values: [u64; 4],
    ) -> (Vec<u64>, [u64; 6], [u64; 5]) {
        let f = Field::new(p);
        let (q, _, _) = q_numeric(&f, target.0, target.1, values).unwrap();
        let mut current = [2, 0, p - 4, 0, 1];
        let mut assignment = values.to_vec();
        for _ in 0..(b.trailing_zeros() as usize - 3) {
            current = numeric_reduce_square(current, q, &f);
            assignment.extend(current);
        }
        let final_remainder = numeric_reduce_square(current, q, &f);
        (assignment, q, final_remainder)
    }

    fn expanded_b8(p: u64, r: u64, y: u64) -> Vec<Pn> {
        let mut sym = Sym::new(p, Duration::from_secs(10));
        let q = build_q(p, r, y, 4, &mut sym).unwrap();
        let mut current = vec![
            Pn::zero(4),
            Pn::constant(4, 1),
            Pn::zero(4),
            Pn::zero(4),
            Pn::zero(4),
        ];
        for _ in 0..3 {
            current = reduce_square(&current, &q, &mut sym).unwrap();
        }
        current
    }

    #[test]
    fn b8_is_exact_no_lift_regression() {
        let mut s = Sym::new(8191, Duration::from_secs(10));
        let sys = build_system(8191, 8, 7706, 1806, &mut s).unwrap();
        assert_eq!(sys.n_vars, 4);
        assert_eq!(sys.state_blocks, 0);
        assert_eq!(sys.terms, 467);
        let vals = [6050, 2776, 7992, 5988];
        let assignment = vals.to_vec();
        assert_eq!(
            sys.q
                .iter()
                .map(|x| x.eval(&assignment, 8191))
                .collect::<Vec<_>>(),
            vec![6379, 7324, 5307, 2839, 4778, 1]
        );
        assert_eq!(sys.final_remainder, expanded_b8(8191, 7706, 1806));
        assert!(sys.equations.iter().all(|x| x.eval(&assignment, 8191) == 0));
    }

    #[test]
    fn compact_chain_matches_direct_numeric_grid() {
        for &(p, b, r, y) in &[
            (8191, 8, 7706, 1806),
            (8191, 16, 1283, 3333),
            (131071, 16, 79498, 55590),
            (131071, 32, 48707, 113968),
        ] {
            let mut sym = Sym::new(p, Duration::from_secs(30));
            let system = build_system(p, b, r, y, &mut sym).unwrap();
            let mut set = vec![0, 1, p - 1, r, y];
            set.sort_unstable();
            set.dedup();
            for &bv in &set {
                for &cv in &set {
                    for &uv in &set {
                        for &vv in &set {
                            let (assignment, _, direct) =
                                compact_assignment(p, b, (r, y), [bv, cv, uv, vv]);
                            assert_eq!(assignment.len(), system.n_vars);
                            let values = system
                                .equations
                                .iter()
                                .map(|equation| equation.eval(&assignment, p))
                                .collect::<Vec<_>>();
                            assert!(values[..5 * system.state_blocks]
                                .iter()
                                .all(|&value| value == 0));
                            assert_eq!(&values[5 * system.state_blocks..], &direct);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn supplied_sections_and_auxiliary_mutations_are_checked() {
        let controls = [
            (
                8191,
                8,
                7706,
                1806,
                [6050, 2776, 7992, 5988],
                [6379, 7324, 5307, 2839, 4778, 1],
            ),
            (
                8191,
                16,
                1283,
                3333,
                [6441, 139, 962, 2815],
                [3299, 2009, 5673, 1727, 6113, 1],
            ),
            (
                131071,
                16,
                79498,
                55590,
                [3902, 30434, 74616, 1969],
                [72722, 53001, 73984, 47287, 42713, 1],
            ),
            (
                131071,
                32,
                48707,
                113968,
                [123778, 16699, 37669, 126385],
                [37635, 50197, 121698, 63163, 55206, 1],
            ),
        ];
        for (p, b, r, y, values, expected_q) in controls {
            let mut sym = Sym::new(p, Duration::from_secs(30));
            let system = build_system(p, b, r, y, &mut sym).unwrap();
            let (assignment, q, direct) = compact_assignment(p, b, (r, y), values);
            assert_eq!(q, expected_q);
            assert_eq!(direct, [0; 5]);
            assert!(system
                .equations
                .iter()
                .all(|equation| equation.eval(&assignment, p) == 0));
            assert_eq!(
                system
                    .q
                    .iter()
                    .map(|coefficient| coefficient.eval(&assignment, p))
                    .collect::<Vec<_>>(),
                expected_q
            );
            for auxiliary in 4..assignment.len() {
                let mut mutated = assignment.clone();
                mutated[auxiliary] = (mutated[auxiliary] + 1) % p;
                assert!(system
                    .equations
                    .iter()
                    .any(|equation| equation.eval(&mutated, p) != 0));
            }
        }
    }

    #[test]
    fn torus_roots_match_frozen_census() {
        for &(p, b, l) in &[
            (8191, 8, 5),
            (8191, 16, 9),
            (131071, 16, 8),
            (131071, 32, 11),
        ] {
            let f = Field::new(p);
            let (roots, columns) = torus_roots(p, b, &f).unwrap();
            assert_eq!(roots.len(), b as usize);
            assert_eq!(columns, l);
        }
    }
}
