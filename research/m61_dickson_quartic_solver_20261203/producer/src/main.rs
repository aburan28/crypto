//! Coordinate-input Dickson quartic system builder and native F4 caller.
//! All arithmetic here is over F_p. The F4 field_ops metric counts only row
//! reduction; symbolic and witness arithmetic are counted separately.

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
        let mut out = 1;
        while e != 0 {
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

#[derive(Debug, Default)]
struct SymbolStats {
    ops: Cell<FieldOps>,
    max_terms_single: Cell<usize>,
    max_degree: Cell<u32>,
    max_x_polynomial_terms: Cell<usize>,
    created_polynomials: Cell<u64>,
    eliminated_x_terms: Cell<u64>,
}

impl SymbolStats {
    fn add(&self) {
        let mut ops = self.ops.get();
        ops.adds += 1;
        self.ops.set(ops);
    }
    fn mul(&self) {
        let mut ops = self.ops.get();
        ops.muls += 1;
        self.ops.set(ops);
    }
}

type Monomial = [u32; 3];

#[derive(Clone, Debug, Default)]
struct P3(BTreeMap<Monomial, u64>);

impl P3 {
    fn constant(c: u64) -> Self {
        if c == 0 {
            Self::default()
        } else {
            Self(BTreeMap::from([([0; 3], c)]))
        }
    }
    fn var(j: usize) -> Self {
        let mut m = [0; 3];
        m[j] = 1;
        Self(BTreeMap::from([(m, 1)]))
    }
    fn observe(self, s: &SymbolStats) -> Self {
        s.created_polynomials.set(s.created_polynomials.get() + 1);
        s.max_terms_single
            .set(s.max_terms_single.get().max(self.0.len()));
        for m in self.0.keys() {
            s.max_degree.set(s.max_degree.get().max(m.iter().sum()));
        }
        self
    }
    fn add(&self, other: &Self, p: u64, s: &SymbolStats) -> Self {
        let mut out = self.0.clone();
        for (&m, &c) in &other.0 {
            s.add();
            let a = out.get(&m).copied().unwrap_or(0);
            let v = ((a as u128 + c as u128) % p as u128) as u64;
            if v == 0 {
                out.remove(&m);
            } else {
                out.insert(m, v);
            }
        }
        Self(out).observe(s)
    }
    fn sub(&self, other: &Self, p: u64, s: &SymbolStats) -> Self {
        let mut out = self.0.clone();
        for (&m, &c) in &other.0 {
            s.add();
            let a = out.get(&m).copied().unwrap_or(0);
            let v = if a >= c { a - c } else { p - (c - a) };
            if v == 0 {
                out.remove(&m);
            } else {
                out.insert(m, v);
            }
        }
        Self(out).observe(s)
    }
    fn mul(&self, other: &Self, p: u64, s: &SymbolStats) -> Self {
        let mut out = BTreeMap::<Monomial, u64>::new();
        for (&a, &c) in &self.0 {
            for (&b, &d) in &other.0 {
                let m = [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
                s.mul();
                let product = ((c as u128 * d as u128) % p as u128) as u64;
                s.add();
                let prior = out.get(&m).copied().unwrap_or(0);
                let v = ((prior as u128 + product as u128) % p as u128) as u64;
                if v == 0 {
                    out.remove(&m);
                } else {
                    out.insert(m, v);
                }
            }
        }
        Self(out).observe(s)
    }
    fn to_f4(&self) -> Poly {
        self.0.iter().map(|(&m, &c)| (m.to_vec(), c)).collect()
    }
}

fn q_symbolic(p: u64, r: u64, y: u64, s: &SymbolStats) -> [P3; 4] {
    let a = P3::var(0).observe(s);
    let b = P3::var(1).observe(s);
    let v = P3::var(2).observe(s);
    let r0 = P3::constant(r).observe(s);
    let y0 = P3::constant(y).observe(s);
    let two = P3::constant(2).observe(s);
    let alpha = P3::constant(p - 3).observe(s);
    let beta = P3::constant(40 % p).observe(s);
    s.mul();
    let r2 = P3::constant(((r as u128 * r as u128) % p as u128) as u64).observe(s);
    let c = y0
        .mul(&r0.add(&v, p, s), p, s)
        .sub(&a.mul(&r2, p, s), p, s)
        .sub(&b.mul(&r0, p, s), p, s);
    let q3 = r0.add(&two.mul(&v, p, s), p, s).sub(&a.mul(&a, p, s), p, s);
    let q2 = r0
        .mul(&q3, p, s)
        .add(&v.mul(&v, p, s), p, s)
        .add(&alpha, p, s)
        .sub(&two.mul(&a.mul(&b, p, s), p, s), p, s);
    let q1 = r0
        .mul(&q2, p, s)
        .add(&two.mul(&alpha.mul(&v, p, s), p, s), p, s)
        .add(&beta, p, s)
        .sub(&b.mul(&b, p, s), p, s)
        .sub(&two.mul(&a.mul(&c, p, s), p, s), p, s);
    let q0 = r0
        .mul(&q1, p, s)
        .add(&alpha.mul(&v.mul(&v, p, s), p, s), p, s)
        .add(&two.mul(&beta.mul(&v, p, s), p, s), p, s)
        .sub(&two.mul(&b.mul(&c, p, s), p, s), p, s);
    [q0, q1, q2, q3]
}

fn system(
    p: u64,
    degree: u64,
    r: u64,
    y: u64,
) -> (Vec<Poly>, SymbolStats, u64, u64, usize, u32, usize) {
    let start = Instant::now();
    let stats = SymbolStats::default();
    let q = q_symbolic(p, r, y, &stats);
    let zero = P3::default();
    let mut u = [zero.clone(), P3::constant(1), zero.clone(), zero.clone()];
    let mut power = degree;
    while power > 1 {
        let mut square: [P3; 7] = std::array::from_fn(|_| P3::default());
        for i in 0..4 {
            for j in 0..4 {
                square[i + j] = square[i + j].add(&u[i].mul(&u[j], p, &stats), p, &stats);
            }
        }
        stats.max_x_polynomial_terms.set(
            stats
                .max_x_polynomial_terms
                .get()
                .max(square.iter().map(|g| g.0.len()).sum()),
        );
        for k in (4..=6).rev() {
            let leading = square[k].clone();
            stats
                .eliminated_x_terms
                .set(stats.eliminated_x_terms.get() + leading.0.len() as u64);
            for j in 0..4 {
                square[k - 4 + j] =
                    square[k - 4 + j].sub(&leading.mul(&q[j], p, &stats), p, &stats);
            }
            square[k] = zero.clone();
            stats.max_x_polynomial_terms.set(
                stats
                    .max_x_polynomial_terms
                    .get()
                    .max(square.iter().map(|g| g.0.len()).sum()),
            );
        }
        u = std::array::from_fn(|j| square[j].clone());
        u[0] = u[0].sub(&P3::constant(2), p, &stats);
        stats.max_x_polynomial_terms.set(
            stats
                .max_x_polynomial_terms
                .get()
                .max(u.iter().map(|g| g.0.len()).sum()),
        );
        power >>= 1;
    }
    let input_terms: usize = u.iter().map(|g| g.0.len()).sum();
    let input_degree = u
        .iter()
        .flat_map(|g| g.0.keys())
        .map(|m| m.iter().sum())
        .max()
        .unwrap_or(0);
    let symbolic_ns = elapsed_ns(start);
    let conversion_start = Instant::now();
    let polys = u
        .iter()
        .map(|g| normalise(&g.to_f4(), p, Ordering::Grevlex))
        .filter(|g| !g.is_empty())
        .collect::<Vec<_>>();
    let conversion_ns = elapsed_ns(conversion_start);
    (
        polys,
        stats,
        symbolic_ns,
        conversion_ns,
        input_terms,
        input_degree,
        u.iter().filter(|g| !g.0.is_empty()).count(),
    )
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
        if value == 0 || f.pow(value, (f.p - 1) / 2) != 1 {
            continue;
        }
        let y = f.pow(value, (f.p + 1) / 4);
        let y = y.min(f.p - y);
        let point = Point { x, y };
        if y == 0 || !on_curve(point, f) {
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

fn q_numeric(target: Point, a: u64, b: u64, v: u64, f: &Field) -> ([u64; 4], u64) {
    let r = target.x;
    let y = target.y;
    let rv = f.add(r, v);
    let yr = f.mul(y, rv);
    let r2 = f.mul(r, r);
    let ar2 = f.mul(a, r2);
    let br = f.mul(b, r);
    let c = f.sub(f.sub(yr, ar2), br);
    let two_v = f.mul(2, v);
    let a2 = f.mul(a, a);
    let q3 = f.sub(f.add(r, two_v), a2);
    let rq3 = f.mul(r, q3);
    let v2 = f.mul(v, v);
    let ab2 = f.mul(2, f.mul(a, b));
    let q2 = f.sub(f.sub(f.add(rq3, v2), 3), ab2);
    let rq2 = f.mul(r, q2);
    let av = f.mul(f.p - 3, v);
    let two_av = f.mul(2, av);
    let b2 = f.mul(b, b);
    let ac2 = f.mul(2, f.mul(a, c));
    let q1 = f.sub(f.sub(f.add(f.add(rq2, two_av), 40 % f.p), b2), ac2);
    let rq1 = f.mul(r, q1);
    let alpha_v2 = f.mul(f.p - 3, v2);
    let beta_v2 = f.mul(80 % f.p, v);
    let bc2 = f.mul(2, f.mul(b, c));
    let q0 = f.sub(f.add(f.add(rq1, alpha_v2), beta_v2), bc2);
    ([q0, q1, q2, q3], c)
}

fn quartic_eval(q: &[u64; 4], x: u64, f: &Field) -> u64 {
    let mut y = f.add(x, q[3]);
    for c in q[..3].iter().rev() {
        y = f.add(f.mul(y, x), *c);
    }
    y
}

fn square_mod_quartic(u: &[u64; 4], q: &[u64; 4], f: &Field) -> [u64; 4] {
    let mut product = [0u64; 7];
    for i in 0..4 {
        for j in 0..4 {
            product[i + j] = f.add(product[i + j], f.mul(u[i], u[j]));
        }
    }
    for k in (4..=6).rev() {
        let leading = product[k];
        for j in 0..4 {
            product[k - 4 + j] = f.sub(product[k - 4 + j], f.mul(leading, q[j]));
        }
        product[k] = 0;
    }
    [product[0], product[1], product[2], product[3]]
}

#[derive(Debug)]
struct Witness {
    a: u64,
    b: u64,
    v: u64,
    q: [u64; 4],
    points: Vec<Point>,
    valid: bool,
    error: Option<String>,
}

fn recover(
    target: Point,
    a: u64,
    b: u64,
    v: u64,
    degree: u64,
    roots: &[u64],
    f: &Field,
) -> Witness {
    let (q, c) = q_numeric(target, a, b, v, f);
    let checked = (|| -> Result<Vec<Point>, String> {
        let mut residue = [0, 1, 0, 0];
        let mut power = degree;
        while power > 1 {
            residue = square_mod_quartic(&residue, &q, f);
            residue[0] = f.sub(residue[0], 2);
            power >>= 1;
        }
        if residue != [0; 4] {
            return Err("D_B mod Q is nonzero".into());
        }
        let mut points = Vec::new();
        for &x in roots {
            if quartic_eval(&q, x, f) != 0 {
                continue;
            }
            let denom = f.add(x, v);
            let inv = f.inv(denom)?;
            let x2 = f.mul(x, x);
            let ax2 = f.mul(a, x2);
            let bx = f.mul(b, x);
            let poly_a = f.add(f.add(ax2, bx), c);
            let y = f.mul(f.sub(0, poly_a), inv);
            let point = Point { x, y };
            if !on_curve(point, f) {
                return Err("recovered point not on curve".into());
            }
            points.push(point);
        }
        if points.len() != 4 {
            return Err(format!(
                "quartic had {} distinct Dickson roots",
                points.len()
            ));
        }
        let mut sum = None;
        for &point in &points {
            sum = point_add(sum, Some(point), f)?;
        }
        if sum != Some(target) {
            return Err("recovered four-point sum differs from target".into());
        }
        Ok(points)
    })();
    match checked {
        Ok(points) => Witness {
            a,
            b,
            v,
            q,
            points,
            valid: true,
            error: None,
        },
        Err(error) => Witness {
            a,
            b,
            v,
            q,
            points: Vec::new(),
            valid: false,
            error: Some(error),
        },
    }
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

fn run(args: &[String]) -> Result<(), String> {
    if !(args.len() == 9 || (args.len() == 10 && args[9] == "--expansion-only"))
        || args[0] != "--fixture"
    {
        return Err("usage: m61-dickson-quartic-producer --fixture ID P B X Y BUDGET_SECONDS MAX_DEGREE OUT_PREFIX [--expansion-only]".into());
    }
    let process_start = Instant::now();
    let cpu_start = cpu_ns();
    let id = &args[1];
    if id.is_empty() || id.contains(|c: char| !(c.is_ascii_alphanumeric() || c == '-' || c == '_'))
    {
        return Err("fixture ID must be nonempty ASCII alphanumeric, - or _".into());
    }
    let p = parse_u64("p", &args[2])?;
    let degree = parse_u64("B", &args[3])?;
    let target = Point {
        x: parse_u64("target x", &args[4])?,
        y: parse_u64("target y", &args[5])?,
    };
    let budget_seconds = parse_u64("budget seconds", &args[6])?;
    let max_degree_u64 = parse_u64("max degree", &args[7])?;
    let max_degree = u32::try_from(max_degree_u64).map_err(|_| "max degree exceeds u32")?;
    let out_prefix = &args[8];
    let expansion_only = args.len() == 10;
    if expansion_only && degree != 16 {
        return Err("--expansion-only is reserved for preregistered B16 censorship".into());
    }
    if frozen_input(id).ok_or("fixture ID outside frozen manifest")?
        != (p, degree, target.x, target.y, budget_seconds)
        || max_degree != 32
    {
        return Err("fixture coordinates or solver caps differ from frozen manifest".into());
    }
    if p <= 40
        || p > (1u64 << 61) - 1
        || p % 4 != 3
        || !degree.is_power_of_two()
        || degree < 4
        || 4 * degree > p + 1
        || target.x >= p
        || target.y >= p
        || budget_seconds == 0
    {
        return Err("invalid field, degree, target or budget parameters".into());
    }
    let numeric = Field::new(p);
    let target_check_start = Instant::now();
    if !on_curve(target, &numeric) {
        return Err("target is not on E40".into());
    }
    let target_check_ns = elapsed_ns(target_check_start);
    let target_ops = numeric.ops.get();
    let setup_start = Instant::now();
    let mut torus_candidates = 0;
    let roots = dickson_roots(degree, &numeric, &mut torus_candidates)?;
    if roots.binary_search(&target.x).is_ok() {
        return Err("target x lies in Dickson base; outside affine contract".into());
    }
    let root_ops = numeric.ops.get();
    let root_ns = elapsed_ns(setup_start);
    let column_start = Instant::now();
    let base = rational_columns(&roots, &numeric)?;
    let column_ops = numeric.ops.get();
    let column_ns = elapsed_ns(column_start);
    let expected_columns = match (p, degree) {
        (367, 4) => 4,
        (8191, 4) => 2,
        (8191, 8) => 5,
        (8191, 16) => 9,
        (131071, 4) => 3,
        (131071, 8) => 4,
        (131071, 16) => 8,
        _ => return Err("input outside frozen public toy manifest".into()),
    };
    if base.len() != expected_columns {
        return Err(format!(
            "rational column count {} differs from frozen {}",
            base.len(),
            expected_columns
        ));
    }
    let geometric = base.len() < 4;
    let order_start = Instant::now();
    let order = if geometric {
        None
    } else {
        let actual = exact_curve_order(&numeric);
        let expected = match p {
            367 => 399,
            8191 => 8024,
            131071 => 131017,
            _ => unreachable!(),
        };
        if actual != expected {
            return Err(format!(
                "curve order {actual} differs from frozen {expected}"
            ));
        }
        Some(actual)
    };
    let order_ops = numeric.ops.get();
    let order_ns = if geometric {
        0
    } else {
        elapsed_ns(order_start)
    };
    let root_setup_ns = elapsed_ns(setup_start);
    let setup_ops = numeric.ops.get();

    let (input, symbolic, symbolic_ns, conversion_ns, input_terms, input_degree, input_polys) =
        if geometric {
            (Vec::new(), SymbolStats::default(), 0, 0, 0, 0, 0)
        } else {
            system(p, degree, target.x, target.y)
        };
    let normalized_terms: usize = input.iter().map(Vec::len).sum();
    let f4_start = Instant::now();
    // Reserve half a second under the external wall deadline for the result
    // write. A cooperative F4 stop at the exact wall cap may otherwise be
    // killed before it can emit a censored receipt.
    let remaining = Duration::from_secs(budget_seconds)
        .saturating_sub(process_start.elapsed())
        .saturating_sub(Duration::from_millis(500));
    let report = if geometric || expansion_only || remaining.is_zero() {
        None
    } else {
        let options = F4Options::new(Ordering::Grevlex, max_degree).with_budget(remaining);
        Some(solve(&input, 3, p, &options))
    };
    let f4_wall_ns = elapsed_ns(f4_start);
    let recovery_start = Instant::now();
    let mut witnesses = Vec::new();
    let verdict = if geometric {
        "inconsistent"
    } else if expansion_only {
        "undetermined"
    } else {
        match report.as_ref().map(|r| &r.verdict) {
            Some(Verdict::Solutions(solutions)) if !report.as_ref().unwrap().timed_out => {
                let mut solutions = solutions.clone();
                solutions.sort();
                solutions.dedup();
                for values in solutions {
                    if values.len() != 3 {
                        return Err("F4 returned a non-three-variable solution".into());
                    }
                    witnesses.push(recover(
                        target, values[0], values[1], values[2], degree, &roots, &numeric,
                    ));
                }
                "solutions"
            }
            Some(Verdict::Inconsistent) if !report.as_ref().unwrap().timed_out => "inconsistent",
            _ => "undetermined",
        }
    };
    let recovery_ns = elapsed_ns(recovery_start);
    let total_ns = elapsed_ns(process_start);
    let timed_out = if geometric || expansion_only {
        false
    } else {
        report.as_ref().map(|r| r.timed_out).unwrap_or(true)
    };
    let mut tsv = format!(
        "case\t{id}\t{p}\t{degree}\t{}\t{}\t{verdict}\t{}\t{}\n",
        target.x,
        target.y,
        u8::from(timed_out),
        witnesses.len()
    );
    for w in &witnesses {
        tsv.push_str(&format!(
            "solution\t{id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            w.a, w.b, w.v, w.q[0], w.q[1], w.q[2], w.q[3]
        ));
        if w.valid {
            for point in &w.points {
                tsv.push_str(&format!("\t{}\t{}", point.x, point.y));
            }
        } else {
            tsv.push_str("\t-\t-\t-\t-\t-\t-\t-\t-");
        }
        tsv.push_str(&format!("\t{}\n", u8::from(w.valid)));
    }
    let invalid: Vec<_> = witnesses.iter().filter_map(|w| w.error.as_ref()).collect();
    let f4 = report.as_ref();
    let mut source_hasher = Sha256::new();
    source_hasher.update(include_bytes!("main.rs"));
    source_hasher.update([0]);
    source_hasher.update(include_bytes!("../Cargo.toml"));
    let source_sha256 = format!("{:x}", source_hasher.finalize());
    let receipt = json!({
        "schema":"m61-dickson-quartic-producer/v1",
        "source_sha256":source_sha256,
        "fixture_id":id,
        "p":p,
        "b":degree,
        "target":{"x":target.x,"y":target.y},
        "verdict":verdict,
        "timed_out":timed_out,
        "preregistered_censor":expansion_only,
        "censor_reason":if expansion_only { Some("same_prime_b8_pair_not_complete_verified") } else if timed_out { Some("deadline") } else if verdict == "undetermined" { Some("unknown_incomplete") } else { None },
        "solution_count":witnesses.len(),
        "invalid_witnesses":invalid,
        "refusal_method":if geometric { Some("fewer_than_four_rational_columns") } else if verdict == "inconsistent" { Some("f4_complete") } else { None },
        "limits":{"budget_seconds":budget_seconds,"max_pair_degree":max_degree},
        "symbolic":{"adds":symbolic.ops.get().adds.to_string(),"muls":symbolic.ops.get().muls.to_string(),
            "max_terms_single":symbolic.max_terms_single.get(),"max_degree":symbolic.max_degree.get(),
            "max_x_polynomial_terms":symbolic.max_x_polynomial_terms.get(),
            "created_polynomials":symbolic.created_polynomials.get(),
            "eliminated_x_terms":symbolic.eliminated_x_terms.get(),"input_terms":input_terms,
            "input_degree":input_degree,"normalized_input_terms":normalized_terms,
            "normalization_muls":normalized_terms,"normalization_inversions":input_polys,
            "normalization_note":"Exact scale_monic API calls: one invmod and one coefficient multiplication per term in each nonempty normalized polynomial; inner inverse algorithm arithmetic is not counted here."},
        "setup":{"method":"norm_one_torus_cayley","torus_candidates_tested":torus_candidates,
            "root_x_values_tested":degree,"square_x_values_tested":degree,
            "group_order_x_values_tested":if geometric { 0 } else { p },"dickson_roots":roots.len(),"rational_columns":base.len(),
            "curve_order":order,"root_adds":(root_ops.adds-target_ops.adds).to_string(),
            "root_muls":(root_ops.muls-target_ops.muls).to_string(),
            "root_inversions":(root_ops.inversions-target_ops.inversions).to_string(),
            "column_adds":(column_ops.adds-root_ops.adds).to_string(),
            "column_muls":(column_ops.muls-root_ops.muls).to_string(),
            "column_inversions":(column_ops.inversions-root_ops.inversions).to_string(),
            "group_order_adds":(order_ops.adds-column_ops.adds).to_string(),
            "group_order_muls":(order_ops.muls-column_ops.muls).to_string(),
            "group_order_inversions":(order_ops.inversions-column_ops.inversions).to_string()},
        "numeric":{"target_check_adds":target_ops.adds.to_string(),
            "target_check_muls":target_ops.muls.to_string(),
            "target_check_inversions":target_ops.inversions.to_string(),
            "root_setup_adds":(setup_ops.adds-target_ops.adds).to_string(),
            "root_setup_muls":(setup_ops.muls-target_ops.muls).to_string(),
            "root_setup_inversions":(setup_ops.inversions-target_ops.inversions).to_string(),
            "recovery_adds":(numeric.ops.get().adds-setup_ops.adds).to_string(),
            "recovery_muls":(numeric.ops.get().muls-setup_ops.muls).to_string(),
            "recovery_inversions":(numeric.ops.get().inversions-setup_ops.inversions).to_string(),
            "all_adds":numeric.ops.get().adds.to_string(),"all_muls":numeric.ops.get().muls.to_string(),
            "all_inversions":numeric.ops.get().inversions.to_string()},
        "f4":{"row_reduction_muls":f4.map(|r| r.field_ops),"f4_runs":f4.map(|r| r.f4_runs),
            "solving_degree":f4.map(|r| r.solving_degree),"degree_reached":f4.map(|r| r.degree_reached),
            "max_rows":f4.map(|r| r.max_rows),"max_cols":f4.map(|r| r.max_cols),
            "candidates_rejected":f4.map(|r| r.candidates_rejected),
            "root_selection_ns":f4.map(|r| r.root_selection_ns),
            "specialization_ns":f4.map(|r| r.specialization_ns),
            "final_filter_ns":f4.map(|r| r.final_filter_ns)},
        "timing":{"wall_ns":total_ns,"process_cpu_ns":cpu_ns().saturating_sub(cpu_start),
            "target_check_ns":target_check_ns,"root_setup_ns":root_setup_ns,
            "root_ns":root_ns,"column_ns":column_ns,"group_order_ns":order_ns,
            "symbolic_ns":symbolic_ns,"input_conversion_ns":conversion_ns,"f4_wall_ns":f4_wall_ns,
            "recovery_ns":recovery_ns},
        "peak_rss_kib":peak_rss_kib(),
        "accounting_note":"F4 row_reduction_muls excludes F4 preprocessing, root extraction and substitution arithmetic; wall/CPU include all stages. Symbolic and numeric field arithmetic are counted separately."
    });
    let prefix = Path::new(out_prefix);
    if let Some(parent) = prefix.parent() {
        fs::create_dir_all(parent).map_err(|e| format!("create output directory: {e}"))?;
    }
    fs::write(prefix.with_extension("tsv"), tsv).map_err(|e| format!("write TSV: {e}"))?;
    fs::write(prefix.with_extension("json"), format!("{receipt}\n"))
        .map_err(|e| format!("write JSON: {e}"))?;
    println!("{receipt}");
    Ok(())
}

fn main() {
    if let Err(e) = run(&env::args().skip(1).collect::<Vec<_>>()) {
        eprintln!("{e}");
        std::process::exit(2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn eval(poly: &P3, x: [u64; 3], f: &Field) -> u64 {
        let mut out = 0;
        for (monomial, &coefficient) in &poly.0 {
            let mut term = coefficient;
            for j in 0..3 {
                term = f.mul(term, f.pow(x[j], monomial[j] as u64));
            }
            out = f.add(out, term);
        }
        out
    }

    #[test]
    fn symbolic_quartic_matches_direct_formula() {
        let p = 127;
        let target = Point { x: 5, y: 7 };
        let values = [2, 3, 4];
        let symbolic = q_symbolic(p, target.x, target.y, &SymbolStats::default());
        let direct = q_numeric(target, values[0], values[1], values[2], &Field::new(p)).0;
        let f = Field::new(p);
        for j in 0..4 {
            assert_eq!(eval(&symbolic[j], values, &f), direct[j]);
        }
    }

    #[test]
    fn torus_roots_match_exhaustive_small_field() {
        let f = Field::new(127);
        let mut candidates = 0;
        let roots = dickson_roots(4, &f, &mut candidates).unwrap();
        let brute: Vec<_> = (0..127).filter(|&x| dickson(x, 4, &f) == 0).collect();
        assert_eq!(roots, brute);
        assert!(candidates > 0);
    }
}
