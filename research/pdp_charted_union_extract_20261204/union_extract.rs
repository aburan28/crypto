//! PDP-gate 2, phase 2: for one chart system of the one-sided signed pair
//! lift it runs one complete count-bounded `f4_tower` call and records the
//! quotient dimension `D_quot` of the complete basis, alongside the
//! exhaustive rational reference count `N_ref` and control C1; and it prints
//! the exhaustive relation count over a ladder of `t` (no F4) for the growth
//! reading. See PROTOCOL.md (frozen 2026-12-04); the chart systems, reference
//! and C1 are the frozen phase-1 construction
//! (`research/pdp_charted_complete_20261204/native_ladder.rs`), copied here
//! unchanged and extended with the `D_quot` observable and the `grow` mode.
//! Every number is [pcc:unverified].
//!
//! `pdp_union_extract plan <p> <m> <t>` prints the target labels of the cell.
//! `pdp_union_extract case <p> <m> <chart> <t> <label> <out.json>` runs one
//! call (last stdout line `status complete|stopped|error`).
//! `pdp_union_extract grow <p> <m> <tmin> <tmax> <out.json>` writes the
//! exhaustive per-chart relation counts over `t` (no F4).
use crypto_lib::cryptanalysis::{
    challenge_ladder::is_prime_u64,
    f4_fp_tower::{f4_tower, free_of, mask_of, RPoly, SquareRule, TowerF4Options, TowerRing},
    ic_boundary::{CountedGroup, GroupOps, PrimeCurve, PrimePoint},
    ic_framework::prime_tower::primitive_two_power_root,
};
use serde_json::{json, Value};
use std::{collections::HashMap, env, fs, time::Instant};

// Frozen bounds (PROTOCOL.md, "Bounds").
const MAX_DEGREE: u32 = 32;
const MAX_NNZ: u64 = 400_000_000;
const MAX_DENSE: u64 = 800_000_000;
// Quotient-dimension bound: a complete consistent basis whose standard
// monomials exceed this is recorded as `dim_oversize` (PROTOCOL.md,
// "Instruments").
const B_DIM: usize = 1 << 20;

fn peak_rss_kib() -> Option<u64> {
    fs::read_to_string("/proc/self/status")
        .ok()?
        .lines()
        .find_map(|l| {
            l.strip_prefix("VmHWM:")?
                .split_whitespace()
                .next()?
                .parse()
                .ok()
        })
}

// ── Fixture ──────────────────────────────────────────────────────────

struct Fixture {
    curve: PrimeCurve,
    r: u64,
    generator: PrimePoint,
}

fn fixture(p: u64) -> Result<Fixture, String> {
    let (a, b, r) = match p {
        769 => (2, 5, 751),
        12_289 => (2, 28, 12_373),
        _ => return Err("p is outside the frozen panel".into()),
    };
    if !is_prime_u64(p) || !is_prime_u64(r) {
        return Err("fixture primality check failed".into());
    }
    let curve = PrimeCurve { p, a, b };
    let mut order = 1u64;
    for x in 0..p {
        order += match curve.rhs(x) {
            0 => 1,
            rhs if curve.legendre(rhs) == 1 => 2,
            _ => 0,
        };
    }
    if order != r {
        return Err(format!("fixture order {order} != {r}"));
    }
    let (gx, gy) = (0..p)
        .find_map(|x| curve.sqrt(curve.rhs(x)).filter(|&y| y != 0).map(|y| (x, y)))
        .ok_or("fixture has no generator")?;
    let generator = PrimePoint::affine(gx, gy);
    if !curve.mul(&mut GroupOps::default(), generator, r).infinity {
        return Err("generator does not have order r".into());
    }
    Ok(Fixture {
        curve,
        r,
        generator,
    })
}

fn powm(mut b: u64, mut e: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    b %= p;
    while e > 0 {
        if e & 1 == 1 {
            acc = (acc as u128 * b as u128 % p as u128) as u64;
        }
        b = (b as u128 * b as u128 % p as u128) as u64;
        e >>= 1;
    }
    acc
}

fn inv(a: u64, p: u64) -> u64 {
    powm(a, p - 2, p)
}

/// `V = μ_(2^t)` (g = 1), ascending residues.
fn base_set(p: u64, t: u32) -> Result<Vec<u64>, String> {
    let z = primitive_two_power_root(p, t).ok_or("2^t does not divide p - 1")?;
    let mut v: Vec<u64> = (0..(1u64 << t)).map(|k| powm(z, k, p)).collect();
    v.sort_unstable();
    v.dedup();
    if v.len() as u64 != 1u64 << t {
        return Err("base set has repeats".into());
    }
    Ok(v)
}

/// Signed base points: V ascending, the smaller ordinate first, then its
/// negative (a 2-torsion point once).
fn base_points(curve: &PrimeCurve, v: &[u64]) -> Vec<PrimePoint> {
    let p = curve.p;
    let mut out = Vec::new();
    for &x in v {
        if let Some(y) = curve.sqrt(curve.rhs(x)) {
            let y0 = y.min((p - y) % p);
            out.push(PrimePoint::affine(x, y0));
            if y0 != 0 {
                out.push(PrimePoint::affine(x, p - y0));
            }
        }
    }
    out
}

// ── Charts and the exhaustive reference ──────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Chart {
    G,
    C,
    I,
}

impl Chart {
    fn parse(s: &str) -> Result<Self, String> {
        match s {
            "G" => Ok(Chart::G),
            "C" => Ok(Chart::C),
            "I" => Ok(Chart::I),
            _ => Err(format!("unknown chart {s}")),
        }
    }
    fn name(self) -> &'static str {
        match self {
            Chart::G => "G",
            Chart::C => "C",
            Chart::I => "I",
        }
    }
}

/// The chart of a relation `(P1, …, Pm)` by `U = P1 + P2`.
fn chart_of(curve: &PrimeCurve, p1: PrimePoint, u: PrimePoint) -> Chart {
    if u.infinity {
        Chart::I
    } else if u == curve.neg(p1) {
        Chart::C
    } else {
        Chart::G
    }
}

fn add(curve: &PrimeCurve, a: PrimePoint, b: PrimePoint) -> PrimePoint {
    curve.add(&mut GroupOps::default(), a, b)
}

fn sub(curve: &PrimeCurve, a: PrimePoint, b: PrimePoint) -> PrimePoint {
    add(curve, a, curve.neg(b))
}

/// Every ordered tuple of signed base points with sum `q`, by meet in the
/// middle on `P1 + P2` (m = 3, 4) or directly (m = 2).
fn reference(
    curve: &PrimeCurve,
    pts: &[PrimePoint],
    m: usize,
    q: PrimePoint,
) -> Vec<Vec<PrimePoint>> {
    let key = |pt: &PrimePoint| (pt.infinity, pt.x, pt.y);
    let mut out = Vec::new();
    match m {
        2 => {
            let set: HashMap<_, _> = pts.iter().map(|pt| (key(pt), *pt)).collect();
            for &p1 in pts {
                let p2 = sub(curve, q, p1);
                if !p2.infinity && set.contains_key(&key(&p2)) {
                    out.push(vec![p1, p2]);
                }
            }
        }
        3 => {
            let set: HashMap<_, _> = pts.iter().map(|pt| (key(pt), *pt)).collect();
            for &p1 in pts {
                for &p2 in pts {
                    let p3 = sub(curve, q, add(curve, p1, p2));
                    if !p3.infinity && set.contains_key(&key(&p3)) {
                        out.push(vec![p1, p2, p3]);
                    }
                }
            }
        }
        4 => {
            let mut by_sum: HashMap<(bool, u64, u64), Vec<(PrimePoint, PrimePoint)>> =
                HashMap::new();
            for &p3 in pts {
                for &p4 in pts {
                    by_sum
                        .entry(key(&add(curve, p3, p4)))
                        .or_default()
                        .push((p3, p4));
                }
            }
            for &p1 in pts {
                for &p2 in pts {
                    let need = sub(curve, q, add(curve, p1, p2));
                    if let Some(list) = by_sum.get(&key(&need)) {
                        for &(p3, p4) in list {
                            out.push(vec![p1, p2, p3, p4]);
                        }
                    }
                }
            }
        }
        _ => unreachable!(),
    }
    out
}

// ── Polynomials in the ring's variables (layout only) ────────────────

#[derive(Clone, Debug)]
struct Pol {
    n: usize,
    terms: HashMap<Vec<u32>, u64>,
}

impl Pol {
    fn zero(n: usize) -> Self {
        Pol {
            n,
            terms: HashMap::new(),
        }
    }
    fn constant(n: usize, c: u64, p: u64) -> Self {
        let mut f = Pol::zero(n);
        if !c.is_multiple_of(p) {
            f.terms.insert(vec![0; n], c % p);
        }
        f
    }
    fn var(n: usize, i: usize) -> Self {
        let mut e = vec![0; n];
        e[i] = 1;
        let mut f = Pol::zero(n);
        f.terms.insert(e, 1);
        f
    }
    fn add(&self, o: &Pol, p: u64) -> Pol {
        let mut f = self.clone();
        for (e, &c) in &o.terms {
            let s = f.terms.entry(e.clone()).or_insert(0);
            *s = (*s + c) % p;
        }
        f.terms.retain(|_, c| *c != 0);
        f
    }
    fn scale(&self, k: u64, p: u64) -> Pol {
        let mut f = Pol::zero(self.n);
        for (e, &c) in &self.terms {
            let v = (c as u128 * (k % p) as u128 % p as u128) as u64;
            if v != 0 {
                f.terms.insert(e.clone(), v);
            }
        }
        f
    }
    fn sub(&self, o: &Pol, p: u64) -> Pol {
        self.add(&o.scale(p - 1, p), p)
    }
    fn mul(&self, o: &Pol, p: u64) -> Pol {
        let mut f = Pol::zero(self.n);
        for (e1, &c1) in &self.terms {
            for (e2, &c2) in &o.terms {
                let e: Vec<u32> = e1.iter().zip(e2).map(|(a, b)| a + b).collect();
                let s = f.terms.entry(e).or_insert(0);
                *s = ((*s as u128 + c1 as u128 * c2 as u128) % p as u128) as u64;
            }
        }
        f.terms.retain(|_, c| *c != 0);
        f
    }
    fn raw(&self) -> Vec<(Vec<u32>, u64)> {
        let mut v: Vec<_> = self.terms.iter().map(|(e, &c)| (e.clone(), c)).collect();
        v.sort();
        v
    }
}

/// `x³ + ax + b`.
fn f_of(x: &Pol, a: u64, b: u64, p: u64) -> Pol {
    let n = x.n;
    x.mul(x, p)
        .mul(x, p)
        .add(&x.scale(a, p), p)
        .add(&Pol::constant(n, b, p), p)
}

/// `S₃(N₁/D₁, N₂/D₂, N₃/D₃)` with the squared denominators cleared:
/// `(N1D2 − N2D1)² N3² − 2[(N1D2 + N2D1)(N1N2 + aD1D2) + 2b D1²D2²] N3D3
///  + [(N1N2 − aD1D2)² − 4b(N1D2 + N2D1)D1D2] D3²`.
fn s3_frac(x1: (&Pol, &Pol), x2: (&Pol, &Pol), x3: (&Pol, &Pol), a: u64, b: u64, p: u64) -> Pol {
    let (n1, d1) = x1;
    let (n2, d2) = x2;
    let (n3, d3) = x3;
    let dd = n1.mul(d2, p).sub(&n2.mul(d1, p), p);
    let ss = n1.mul(d2, p).add(&n2.mul(d1, p), p);
    let pr = n1.mul(n2, p);
    let dprod = d1.mul(d2, p);
    let al = dd.mul(&dd, p);
    let be = ss
        .mul(&pr.add(&dprod.scale(a, p), p), p)
        .add(&dprod.mul(&dprod, p).scale(2 * b % p, p), p)
        .scale(p - 2, p);
    let q = pr.sub(&dprod.scale(a, p), p);
    let ga = q.mul(&q, p).sub(&ss.mul(&dprod, p).scale(4 * b % p, p), p);
    al.mul(n3, p)
        .mul(n3, p)
        .add(&be.mul(n3, p).mul(d3, p), p)
        .add(&ga.mul(d3, p).mul(d3, p), p)
}

/// `4f(x1)·x2 − (3x1² + a)² + 8x1·f(x1)`: `x2 = x(2P1)`.
fn doubling(x1: &Pol, x2: &Pol, a: u64, b: u64, p: u64) -> Pol {
    let n = x1.n;
    let f1 = f_of(x1, a, b, p);
    let tt = x1.mul(x1, p).scale(3, p).add(&Pol::constant(n, a, p), p);
    f1.mul(x2, p)
        .scale(4, p)
        .sub(&tt.mul(&tt, p), p)
        .add(&x1.mul(&f1, p).scale(8, p), p)
}

struct System {
    ring: TowerRing,
    eqs: Vec<Pol>,
    free_names: Vec<&'static str>,
    selector: bool,
}

/// The chart system of PROTOCOL.md, "Systems". Tower blocks are leaf-major
/// (`Y_(i,j)` at `i·t + j`), the selector follows, then the free variables.
fn build(fx: &Fixture, m: usize, chart: Chart, t: usize, q: PrimePoint) -> Result<System, String> {
    let (p, a, b) = (fx.curve.p, fx.curve.a, fx.curve.b);
    let selector = m == 4 && chart != Chart::I;
    let free_names: Vec<&'static str> = match (m, chart) {
        (2, Chart::G) => vec!["y", "h"],
        (2, Chart::C) => vec![],
        (3, Chart::G) => vec!["u", "v", "y", "h"],
        (3, Chart::C) | (3, Chart::I) => vec![],
        (4, Chart::G) => vec!["u", "v", "y", "h", "w"],
        (4, Chart::C) => vec!["w"],
        (4, Chart::I) => vec![],
        _ => return Err(format!("no chart {} at m = {m}", chart.name())),
    };
    let n_tower = m * t + usize::from(selector);
    let n_free = free_names.len();
    let n = n_tower + n_free;
    let mut rules = Vec::with_capacity(n_tower);
    for i in 0..m {
        for j in 0..t {
            rules.push(if j + 1 == t {
                SquareRule {
                    next: None,
                    a: 0,
                    b: 0,
                    c: 0,
                    d: 1,
                }
            } else {
                SquareRule {
                    next: Some((i * t + j + 1) as u8),
                    a: 0,
                    b: 1,
                    c: 0,
                    d: 0,
                }
            });
        }
    }
    if selector {
        rules.push(SquareRule {
            next: None,
            a: 0,
            b: 0,
            c: 1,
            d: 0,
        });
    }
    let ring = TowerRing::new(p, rules, n_free);
    let x: Vec<Pol> = (0..m).map(|i| Pol::var(n, i * t)).collect();
    let fv = |name: &str| {
        Pol::var(
            n,
            n_tower + free_names.iter().position(|&s| s == name).unwrap(),
        )
    };
    let one = Pol::constant(n, 1, p);
    let c = |v: u64| Pol::constant(n, v, p);
    let (xq, yq) = (c(q.x), c(q.y));
    let mut eqs = Vec::new();
    // The lifted pair (P1, P2) -> U.
    let ux = match chart {
        Chart::G => {
            let y = fv("y");
            let h = fv("h");
            let (u, v) = if m == 2 {
                (xq.clone(), yq.clone())
            } else {
                (fv("u"), fv("v"))
            };
            if m != 2 {
                eqs.push(v.mul(&v, p).sub(&f_of(&u, a, b, p), p));
            }
            eqs.push(y.mul(&y, p).sub(&f_of(&x[0], a, b, p), p));
            let du = u.sub(&x[0], p);
            let rhs = v.add(&y, p);
            eqs.push(
                du.mul(&du, p)
                    .mul(&x[1].add(&u, p).add(&x[0], p), p)
                    .sub(&rhs.mul(&rhs, p), p),
            );
            eqs.push(h.mul(&du, p).sub(&one, p));
            Some(u)
        }
        Chart::C => {
            eqs.push(doubling(&x[0], &x[1], a, b, p));
            if m == 2 {
                eqs.push(x[0].sub(&xq, p));
            }
            Some(x[0].clone())
        }
        Chart::I => {
            eqs.push(x[1].sub(&x[0], p));
            None
        }
    };
    // The rest: m = 3 terminal, m = 4 pair (P3, P4) -> W and terminal.
    match (m, ux) {
        (2, _) => {}
        (3, Some(u)) => eqs.push(s3_frac((&u, &one), (&x[2], &one), (&xq, &one), a, b, p)),
        (3, None) => eqs.push(x[2].sub(&xq, p)),
        (4, Some(u)) => {
            let w = fv("w");
            let z = Pol::var(n, m * t);
            eqs.push(s3_frac((&x[2], &one), (&x[3], &one), (&w, &z), a, b, p));
            eqs.push(s3_frac((&u, &one), (&w, &z), (&xq, &one), a, b, p));
            eqs.push(one.sub(&z, p).mul(&w.sub(&one, p), p));
        }
        (4, None) => eqs.push(s3_frac((&x[2], &one), (&x[3], &one), (&xq, &one), a, b, p)),
        _ => unreachable!(),
    }
    Ok(System {
        ring,
        eqs,
        free_names,
        selector,
    })
}

/// A reference relation as a point of its chart's system (PROTOCOL.md, C1).
fn chart_point(fx: &Fixture, sys: &System, m: usize, t: usize, rel: &[PrimePoint]) -> Vec<u64> {
    let p = fx.curve.p;
    let n_tower = sys.ring.n_tower();
    let mut pt = vec![0u64; sys.ring.n_vars()];
    for i in 0..m {
        let mut y = rel[i].x;
        for j in 0..t {
            pt[i * t + j] = y;
            y = (y as u128 * y as u128 % p as u128) as u64;
        }
    }
    let u = add(&fx.curve, rel[0], rel[1]);
    let wpt = if m == 4 {
        add(&fx.curve, rel[2], rel[3])
    } else {
        PrimePoint::INFINITY
    };
    if sys.selector {
        pt[m * t] = u64::from(!wpt.infinity);
    }
    for (k, name) in sys.free_names.iter().enumerate() {
        pt[n_tower + k] = match *name {
            "u" => u.x,
            "v" => u.y,
            "y" => rel[0].y,
            "h" => inv((u.x + p - rel[0].x) % p, p),
            "w" => {
                if wpt.infinity {
                    1
                } else {
                    wpt.x
                }
            }
            _ => unreachable!(),
        };
    }
    pt
}

/// The rules hold at the point: `Y² = rule(Y)` for every tower variable.
fn rules_hold(ring: &TowerRing, pt: &[u64]) -> bool {
    let p = ring.p;
    let mm = |a: u64, b: u64| (a as u128 * b as u128 % p as u128) as u64;
    ring.rules.iter().enumerate().all(|(j, r)| {
        let yj = pt[j];
        let yn = r.next.map(|k| pt[k as usize]).unwrap_or(0);
        let rhs = (mm(r.a, mm(yj, yn)) + mm(r.b, yn) + mm(r.c, yj) + r.d) % p;
        mm(yj, yj) == rhs
    })
}

// ── Targets ──────────────────────────────────────────────────────────

/// The first m-tuple of signed base points, lexicographic in index, whose
/// relation lies in `want` with a sum other than O (G: distinct points).
fn planted(
    fx: &Fixture,
    pts: &[PrimePoint],
    m: usize,
    want: Chart,
) -> Option<(Vec<PrimePoint>, PrimePoint)> {
    let curve = &fx.curve;
    if want == Chart::C
        && !pts.iter().any(|&p1| {
            let p2 = curve.neg(curve.double(&mut GroupOps::default(), p1));
            pts.contains(&p2)
        })
    {
        return None;
    }
    if want == Chart::I && m == 2 {
        return None;
    }
    let n = pts.len();
    let mut idx = vec![0usize; m];
    if n == 0 {
        return None;
    }
    loop {
        let tup: Vec<PrimePoint> = idx.iter().map(|&i| pts[i]).collect();
        let distinct = (0..m).all(|i| (i + 1..m).all(|j| idx[i] != idx[j]));
        let u = add(curve, tup[0], tup[1]);
        let mut q = u;
        for &pt in &tup[2..] {
            q = add(curve, q, pt);
        }
        if !q.infinity && chart_of(curve, tup[0], u) == want && (want != Chart::G || distinct) {
            return Some((tup, q));
        }
        // next index tuple
        let mut k = m;
        loop {
            if k == 0 {
                return None;
            }
            k -= 1;
            idx[k] += 1;
            if idx[k] < n {
                break;
            }
            idx[k] = 0;
        }
    }
}

fn target(
    fx: &Fixture,
    pts: &[PrimePoint],
    m: usize,
    label: &str,
) -> Result<(PrimePoint, Value), String> {
    if let Some(k) = label.strip_prefix('k') {
        let k: u64 = k.parse().map_err(|_| format!("bad label {label}"))?;
        let q = fx.curve.mul(&mut GroupOps::default(), fx.generator, k);
        return Ok((q, json!({"kind": "scalar", "k": k})));
    }
    let want = match label {
        "plantG" => Chart::G,
        "plantC" => Chart::C,
        "plantI" => Chart::I,
        _ => return Err(format!("bad label {label}")),
    };
    let (tup, q) =
        planted(fx, pts, m, want).ok_or(format!("{label} does not exist in this cell"))?;
    let tv: Vec<Value> = tup.iter().map(|pt| json!([pt.x, pt.y])).collect();
    Ok((
        q,
        json!({"kind": "planted", "chart": want.name(), "tuple": tv}),
    ))
}

fn labels(fx: &Fixture, pts: &[PrimePoint], m: usize) -> Vec<String> {
    let mut out = Vec::new();
    for (lab, ch) in [
        ("plantG", Chart::G),
        ("plantC", Chart::C),
        ("plantI", Chart::I),
    ] {
        if planted(fx, pts, m, ch).is_some() {
            out.push(lab.to_string());
        }
    }
    out.extend((1..=8).map(|k| format!("k{k}")));
    out
}

fn charts(m: usize) -> &'static [Chart] {
    if m == 2 {
        &[Chart::G, Chart::C]
    } else {
        &[Chart::G, Chart::C, Chart::I]
    }
}

// ── Main ─────────────────────────────────────────────────────────────

fn parse<T: std::str::FromStr>(s: &str, what: &str) -> Result<T, String> {
    s.parse().map_err(|_| format!("bad {what}: {s}"))
}

fn run() -> Result<bool, String> {
    let args: Vec<String> = env::args().collect();
    let usage = "pdp_union_extract plan <p> <m> <t> | case <p> <m> <chart> <t> <label> <out.json> | grow <p> <m> <tmin> <tmax> <out.json>";
    match args.get(1).map(String::as_str) {
        Some("plan") if args.len() == 5 => {
            let p: u64 = parse(&args[2], "p")?;
            let m: usize = parse(&args[3], "m")?;
            let t: u32 = parse(&args[4], "t")?;
            let fx = fixture(p)?;
            let v = base_set(p, t)?;
            let pts = base_points(&fx.curve, &v);
            for l in labels(&fx, &pts, m) {
                println!("{l}");
            }
            eprintln!(
                "plan p={p} m={m} t={t}: |V|={} signed base points {} charts {}",
                v.len(),
                pts.len(),
                charts(m).iter().map(|c| c.name()).collect::<String>()
            );
            Ok(true)
        }
        Some("case") if args.len() == 8 => {
            let started = Instant::now();
            let p: u64 = parse(&args[2], "p")?;
            let m: usize = parse(&args[3], "m")?;
            let chart = Chart::parse(&args[4])?;
            let t: usize = parse(&args[5], "t")?;
            let label = &args[6];
            let out = &args[7];
            if !(2..=4).contains(&m) || !charts(m).contains(&chart) {
                return Err(format!(
                    "chart {} at m = {m} is outside the protocol",
                    chart.name()
                ));
            }
            let fx = fixture(p)?;
            let v = base_set(p, t as u32)?;
            let pts = base_points(&fx.curve, &v);
            let (q, tinfo) = target(&fx, &pts, m, label)?;
            if q.infinity {
                return Err("target is O".into());
            }
            // Exhaustive reference (independent of F4).
            let rels = reference(&fx.curve, &pts, m, q);
            let mut per_chart = HashMap::new();
            for r in &rels {
                let u = add(&fx.curve, r[0], r[1]);
                *per_chart
                    .entry(chart_of(&fx.curve, r[0], u).name())
                    .or_insert(0u64) += 1;
            }
            let ref_this = per_chart.get(chart.name()).copied().unwrap_or(0);
            // System and C1.
            let sys = build(&fx, m, chart, t, q)?;
            let input: Vec<RPoly> = sys
                .eqs
                .iter()
                .map(|e| sys.ring.from_raw(&e.raw()))
                .collect();
            let degrees: Vec<u32> = sys
                .eqs
                .iter()
                .map(|e| {
                    e.terms
                        .keys()
                        .map(|k| k.iter().sum::<u32>())
                        .max()
                        .unwrap_or(0)
                })
                .collect();
            let (mut c1_checked, mut c1_fail) = (0u64, 0u64);
            for r in &rels {
                let u = add(&fx.curve, r[0], r[1]);
                if chart_of(&fx.curve, r[0], u) != chart {
                    continue;
                }
                c1_checked += 1;
                let pt = chart_point(&fx, &sys, m, t, r);
                let ok =
                    rules_hold(&sys.ring, &pt) && input.iter().all(|g| sys.ring.eval(g, &pt) == 0);
                if !ok {
                    c1_fail += 1;
                }
            }
            let setup_ms = started.elapsed().as_secs_f64() * 1e3;
            // Complete, count-bounded F4: no deadline.
            let opts = TowerF4Options::new(MAX_DEGREE)
                .with_max_nnz(MAX_NNZ)
                .with_max_dense(MAX_DENSE);
            let f4_started = Instant::now();
            let rep = f4_tower(&input, &sys.ring, &opts);
            let f4_ms = f4_started.elapsed().as_secs_f64() * 1e3;
            let complete = !rep.oversize && !rep.timed_out && rep.pairs_above_bound == 0;
            let status = if complete { "complete" } else { "stopped" };
            // Quotient dimension D_quot of the complete basis (PROTOCOL.md,
            // "Instruments"): read only for a complete, consistent run.
            let (quotient_dimension, quotient_dim_status) = if rep.inconsistent {
                (json!(0), "inconsistent")
            } else if !complete {
                (Value::Null, "not_complete")
            } else {
                match rep.quotient_dimension(&sys.ring, B_DIM) {
                    Some(d) => (json!(d), "read"),
                    None => (Value::Null, "oversize_or_nonzerodim"),
                }
            };
            // P5 (PROTOCOL.md): export the complete basis's leading monomials
            // so the producer-independent checker can recount the standard
            // monomials of R/(leads) from them and compare with the accessor.
            // Only when the dimension was read and the lead set is within the
            // export cap; `null` otherwise (P5 then skips this run).
            const P5_LM_CAP: usize = 8192;
            let staircase_lms: Value = if quotient_dim_status == "read" {
                let leads: Vec<_> = rep.basis.iter().filter_map(|g| g.lm()).collect();
                if leads.len() <= P5_LM_CAP {
                    let nf = sys.ring.n_free;
                    Value::Array(
                        leads
                            .iter()
                            .map(|&mm| {
                                let f = free_of(mm);
                                json!({"mask": mask_of(mm),
                                       "free": (0..nf).map(|i| f[i]).collect::<Vec<u8>>()})
                            })
                            .collect(),
                    )
                } else {
                    Value::Null
                }
            } else {
                Value::Null
            };
            let stop_reason = if complete {
                Value::Null
            } else if rep.oversize {
                json!("oversize")
            } else if rep.pairs_above_bound > 0 {
                json!("degree_cap")
            } else {
                json!("timed_out")
            };
            let system = json!({
                "n_tower": sys.ring.n_tower(), "n_free": sys.ring.n_free,
                "free": sys.free_names, "selector": sys.selector,
                "equations": sys.eqs.len(), "input_degrees": degrees,
                "input_terms": input.iter().map(|g| g.monos.len()).collect::<Vec<_>>(),
            });
            let reference_v = json!({
                "relations_all_charts": rels.len(),
                "relations_G": per_chart.get("G").copied().unwrap_or(0),
                "relations_C": per_chart.get("C").copied().unwrap_or(0),
                "relations_I": per_chart.get("I").copied().unwrap_or(0),
                "relations_this_chart": ref_this,
            });
            let stopped_step = rep.stopped_step.as_ref().map(|s| {
                json!({"degree": s.degree, "nnz": s.nnz, "cols": s.cols,
                       "s_rows": s.s_rows, "reducer_rows": s.reducer_rows})
            });
            let trace: Vec<Value> = rep
                .trace
                .iter()
                .map(|s| {
                    json!({"degree": s.degree, "s_rows": s.s_rows, "reducer_rows": s.reducer_rows,
                           "cols": s.cols, "nnz": s.nnz, "residual_rows": s.residual_rows})
                })
                .collect();
            let mut f4 = serde_json::Map::new();
            for (k, val) in [
                ("status", json!(status)),
                ("stop_reason", stop_reason),
                ("inconsistent", json!(rep.inconsistent)),
                ("complete", json!(complete)),
                ("solving_degree_max", json!(rep.solving_degree_max)),
                ("degree_reached", json!(rep.degree_reached)),
                ("last_productive_degree", json!(rep.last_productive_degree)),
                ("muladds", json!(rep.muladds)),
                ("steps", json!(rep.steps)),
                ("max_rows", json!(rep.max_rows)),
                ("max_cols", json!(rep.max_cols)),
                ("max_nnz", json!(rep.max_nnz)),
                ("max_dense_entries", json!(rep.max_dense_entries)),
                ("pairs_above_bound", json!(rep.pairs_above_bound)),
                ("oversize", json!(rep.oversize)),
                ("timed_out", json!(rep.timed_out)),
                ("basis_len", json!(rep.basis.len())),
                ("quotient_dimension", quotient_dimension),
                ("quotient_dim_status", json!(quotient_dim_status)),
                ("staircase_lms", staircase_lms),
                ("stopped_step", json!(stopped_step)),
                ("trace", json!(trace)),
            ] {
                f4.insert(k.to_string(), val);
            }
            let mut rec = serde_json::Map::new();
            for (k, val) in [
                ("schema", json!("pdp-union-extract/case/v1")),
                ("p", json!(p)),
                ("a", json!(fx.curve.a)),
                ("b", json!(fx.curve.b)),
                ("r", json!(fx.r)),
                ("generator", json!([fx.generator.x, fx.generator.y])),
                ("m", json!(m)),
                ("chart", json!(chart.name())),
                ("t", json!(t)),
                ("label", json!(label)),
                ("target", json!({"x": q.x, "y": q.y, "info": tinfo})),
                ("base", json!({"V": v.len(), "signed_points": pts.len()})),
                ("system", system),
                ("reference", reference_v),
                ("c1", json!({"checked": c1_checked, "failures": c1_fail})),
                (
                    "bounds",
                    json!({"max_degree": MAX_DEGREE, "max_nnz": MAX_NNZ, "max_dense": MAX_DENSE, "deadline": Value::Null}),
                ),
                ("f4", Value::Object(f4)),
                (
                    "diagnostics",
                    json!({"setup_ms": setup_ms, "f4_ms": f4_ms, "peak_rss_kib": peak_rss_kib()}),
                ),
            ] {
                rec.insert(k.to_string(), val);
            }
            let rec = Value::Object(rec);
            fs::write(out, serde_json::to_string_pretty(&rec).unwrap() + "\n")
                .map_err(|e| format!("write {out}: {e}"))?;
            println!(
                "p={p} m={m} chart={} t={t} {label}: ref={ref_this} c1={c1_checked}/{c1_fail} inconsistent={} D={} Dquot={quotient_dim_status} muladds={} {status}",
                chart.name(), rep.inconsistent, rep.solving_degree_max, rep.muladds
            );
            println!("status {status}");
            Ok(true)
        }
        Some("grow") if args.len() == 7 => {
            let p: u64 = parse(&args[2], "p")?;
            let m: usize = parse(&args[3], "m")?;
            let tmin: u32 = parse(&args[4], "tmin")?;
            let tmax: u32 = parse(&args[5], "tmax")?;
            let out = &args[6];
            if !(2..=4).contains(&m) {
                return Err(format!("m = {m} is outside the protocol"));
            }
            let fx = fixture(p)?;
            let mut cells = Vec::new();
            for t in tmin..=tmax {
                let v = base_set(p, t)?;
                let pts = base_points(&fx.curve, &v);
                let mut per_target = Vec::new();
                let (mut sg, mut sc, mut si) = (0u64, 0u64, 0u64);
                for label in labels(&fx, &pts, m) {
                    let (q, _tinfo) = target(&fx, &pts, m, &label)?;
                    if q.infinity {
                        continue;
                    }
                    let rels = reference(&fx.curve, &pts, m, q);
                    let (mut g, mut cc, mut ii) = (0u64, 0u64, 0u64);
                    for r in &rels {
                        let u = add(&fx.curve, r[0], r[1]);
                        match chart_of(&fx.curve, r[0], u) {
                            Chart::G => g += 1,
                            Chart::C => cc += 1,
                            Chart::I => ii += 1,
                        }
                    }
                    sg += g;
                    sc += cc;
                    si += ii;
                    per_target
                        .push(json!({"label": label, "G": g, "C": cc, "I": ii, "all": rels.len()}));
                }
                cells.push(json!({
                    "t": t, "V": v.len(), "signed_points": pts.len(),
                    "per_target": per_target,
                    "sum": {"G": sg, "C": sc, "I": si, "union": sg + sc + si},
                }));
                eprintln!(
                    "grow p={p} m={m} t={t}: |V|={} sumG={sg} sumC={sc} sumI={si}",
                    v.len()
                );
            }
            let doc = json!({
                "schema": "pdp-union-extract/grow/v1",
                "p": p, "a": fx.curve.a, "b": fx.curve.b, "r": fx.r, "m": m,
                "tmin": tmin, "tmax": tmax, "cells": cells,
            });
            fs::write(out, serde_json::to_string_pretty(&doc).unwrap() + "\n")
                .map_err(|e| format!("write {out}: {e}"))?;
            println!("grow p={p} m={m} t={tmin}..{tmax} wrote {out}");
            println!("status complete");
            Ok(true)
        }
        _ => Err(usage.into()),
    }
}

fn main() {
    match run() {
        Ok(_) => {}
        Err(e) => {
            eprintln!("error: {e}");
            println!("status error");
            std::process::exit(2);
        }
    }
}
