//! Prime-field point-decomposition systems as DIMACS CNF, for the solver
//! cross-check `research/prime_field_sat_crosscheck_20261214/`.
//!
//! The repository had no encoder from its prime-field decomposition systems
//! to CNF (its SAT encoders descend binary systems; its prime-field SMT
//! encodings are SMT-LIB `QF_BV`/`QF_FF`).  This is the smallest one the
//! frozen toy systems need:
//!
//! * every field element is `k = bitlength(p)` bits, with the unit clause
//!   `x < p`;
//! * addition and multiplication modulo `p` are bit-level circuits
//!   (ripple-carry add, shift-and-add multiply with one conditional
//!   subtraction per step), every gate output a Tseitin variable, gates
//!   shared by structural hashing;
//! * each polynomial equation of the system is evaluated by that circuit and
//!   its value is asserted zero.
//!
//! No algebra is invented here: the summation polynomials and the membership
//! polynomials come from the library
//! ([`crypto_lib::cryptanalysis::semaev_prime_poly`]) at the parameters the
//! repository already froze.
//!
//! Subcommands (all deterministic; no seed is drawn):
//!
//! * `manifest <out.jsonl>` — the frozen systems with their reference
//!   verdicts (exhaustive enumeration), one JSON line each;
//! * `cnf <system> <out.cnf>` — write one system's DIMACS file;
//! * `engine <system> <budget_s>` — the repository's own engine
//!   ([`crypto_lib::cryptanalysis::f4_fp`]) on one system, as a JSON line;
//! * `verify <system> <model-file>` — check a SAT solver's model against the
//!   original equations, as a JSON line;
//! * `collect <manifest> <runs-dir> <out.tsv>` — one table row per
//!   (system, solver) from the raw solver logs.
//!
//! `cargo test --release --example prime_field_sat_cnf` runs the encoder
//! checks: the circuits against integer arithmetic, the Tseitin clauses
//! against exhaustive assignments, and the systems against the group law and
//! the repository's recorded controls.
#![allow(dead_code)]

use crypto_lib::cryptanalysis::{f4_fp, prime_fast, semaev_prime_poly as spp};
use f4_fp::Ordering;
use rand::{rngs::StdRng, Rng, SeedableRng};
use sha2::{Digest, Sha256};
use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::time::{Duration, Instant};

// ── Circuit ────────────────────────────────────────────────────────────────

/// Literal of DIMACS variable `v` (`v > 0`); `-v` is its negation.  Variable 1
/// is the constant TRUE (one unit clause); its negation is FALSE.
type Lit = i32;
const TRUE: Lit = 1;

#[derive(Default)]
struct Cnf {
    nvars: i32,
    clauses: Vec<Vec<Lit>>,
    ands: HashMap<(Lit, Lit), Lit>,
    xors: HashMap<(Lit, Lit), Lit>,
    modadds: HashMap<(Vec<Lit>, Vec<Lit>), Vec<Lit>>,
    modmuls: HashMap<(Vec<Lit>, Vec<Lit>), Vec<Lit>>,
}

impl Cnf {
    fn new() -> Self {
        let mut c = Cnf::default();
        c.new_var();
        c.clauses.push(vec![TRUE]);
        c
    }
    fn new_var(&mut self) -> Lit {
        self.nvars += 1;
        self.nvars
    }
    fn bit(&self, b: bool) -> Lit {
        if b {
            TRUE
        } else {
            -TRUE
        }
    }
    fn and(&mut self, a: Lit, b: Lit) -> Lit {
        if a == -TRUE || b == -TRUE {
            return -TRUE;
        }
        if a == TRUE {
            return b;
        }
        if b == TRUE || a == b {
            return a;
        }
        if a == -b {
            return -TRUE;
        }
        let key = if a <= b { (a, b) } else { (b, a) };
        if let Some(&o) = self.ands.get(&key) {
            return o;
        }
        let o = self.new_var();
        self.clauses.push(vec![-o, a]);
        self.clauses.push(vec![-o, b]);
        self.clauses.push(vec![o, -a, -b]);
        self.ands.insert(key, o);
        o
    }
    fn or(self: &mut Self, a: Lit, b: Lit) -> Lit {
        -self.and(-a, -b)
    }
    /// `a ⊕ b`.  Commutative, and `¬a ⊕ ¬b = a ⊕ b`.
    fn xor(&mut self, a: Lit, b: Lit) -> Lit {
        if a == TRUE {
            return -b;
        }
        if b == TRUE {
            return -a;
        }
        if a == -TRUE {
            return b;
        }
        if b == -TRUE {
            return a;
        }
        if a == b {
            return -TRUE;
        }
        if a == -b {
            return TRUE;
        }
        let (a, b, flip) = if a < 0 { (-a, -b, -1) } else { (a, b, 1) };
        let key = if a <= b { (a, b) } else { (b, a) };
        if let Some(&o) = self.xors.get(&key) {
            return flip * o;
        }
        let o = self.new_var();
        self.clauses.push(vec![-o, a, b]);
        self.clauses.push(vec![-o, -a, -b]);
        self.clauses.push(vec![o, -a, b]);
        self.clauses.push(vec![o, a, -b]);
        self.xors.insert(key, o);
        flip * o
    }
    fn maj(&mut self, a: Lit, b: Lit, c: Lit) -> Lit {
        let ab = self.xor(a, b);
        let t = self.and(c, ab);
        let u = self.and(a, b);
        self.or(t, u)
    }
    /// `sel ? x : y`
    fn mux(&mut self, sel: Lit, x: Lit, y: Lit) -> Lit {
        if sel == TRUE {
            return x;
        }
        if sel == -TRUE {
            return y;
        }
        if x == y {
            return x;
        }
        let t = self.and(sel, x);
        let u = self.and(-sel, y);
        self.or(t, u)
    }
    fn assert(&mut self, l: Lit) {
        self.clauses.push(vec![l]);
    }
    fn const_bits(&mut self, v: u64, k: usize) -> Vec<Lit> {
        (0..k).map(|i| self.bit((v >> i) & 1 == 1)).collect()
    }
    /// `v − w` bit by bit; returns the `v.len()` difference bits and the
    /// final borrow (`TRUE` iff `v < w`).  `w` is zero-padded to `v.len()`.
    fn sub(&mut self, v: &[Lit], w: &[Lit]) -> (Vec<Lit>, Lit) {
        let mut d = Vec::with_capacity(v.len());
        let mut bo = -TRUE;
        for i in 0..v.len() {
            let wi = w.get(i).copied().unwrap_or(-TRUE);
            d.push(self.xor(self.xor(v[i], wi), bo));
            // borrow_{i+1} = majority(¬v_i, w_i, borrow_i)
            let t = self.and(wi, bo);
            let u = self.and(-v[i], self.xor(wi, bo));
            bo = self.or(t, u);
        }
        (d, bo)
    }
    /// `(a + b) mod p` for `k`-bit `a, b < p` (one conditional subtraction).
    fn modadd(&mut self, a: &[Lit], b: &[Lit], p: u64) -> Vec<Lit> {
        let key = (a.to_vec(), b.to_vec());
        if let Some(v) = self.modadds.get(&key) {
            return v.clone();
        }
        let k = a.len();
        let mut s = Vec::with_capacity(k + 1);
        let mut c = -TRUE;
        for i in 0..k {
            s.push(self.xor(self.xor(a[i], b[i]), c));
            c = self.maj(a[i], b[i], c);
        }
        s.push(c);
        let pb = self.const_bits(p, k);
        let (t, borrow) = self.sub(&s, &pb);
        let out: Vec<Lit> = (0..k).map(|i| self.mux(borrow, s[i], t[i])).collect();
        self.modadds.insert(key, out.clone());
        out
    }
    /// `(a · b) mod p`, shift-and-add over the `k` bits of `b`, least
    /// significant first in memory.
    fn modmul(&mut self, a: &[Lit], b: &[Lit], p: u64) -> Vec<Lit> {
        let key = (a.to_vec(), b.to_vec());
        if let Some(v) = self.modmuls.get(&key) {
            return v.clone();
        }
        let k = a.len();
        let mut z: Vec<Lit> = vec![-TRUE; k];
        for i in (0..k).rev() {
            let part: Vec<Lit> = (0..k).map(|j| self.and(a[j], b[i])).collect();
            z = self.modadd(&z, &part, p);
        }
        self.modmuls.insert(key, z.clone());
        z
    }
    /// Assert `x < p` for the `k`-bit vector `x`.
    fn require_lt(&mut self, x: &[Lit], p: u64) {
        let pb = self.const_bits(p, x.len());
        let (_, borrow) = self.sub(x, &pb);
        self.assert(borrow);
    }
}

// ── Polynomial evaluation over the circuit ─────────────────────────────────

/// A polynomial over `F_p`: monomial (exponent per variable) and coefficient.
type Poly = Vec<(Vec<u32>, u64)>;

struct Encoder<'a> {
    c: &'a mut Cnf,
    p: u64,
    k: usize,
    powers: HashMap<(usize, u32), Vec<Lit>>,
    monos: HashMap<Vec<u32>, Vec<Lit>>,
    consts: HashMap<u64, Vec<Lit>>,
}

impl<'a> Encoder<'a> {
    fn new(c: &'a mut Cnf, p: u64) -> Self {
        Encoder {
            c,
            p,
            k: bitlen(p),
            powers: HashMap::new(),
            monos: HashMap::new(),
            consts: HashMap::new(),
        }
    }
    fn const_bits(&mut self, v: u64) -> Vec<Lit> {
        if let Some(b) = self.consts.get(&v) {
            return b.clone();
        }
        let b = self.c.const_bits(v, self.k);
        self.consts.insert(v, b.clone());
        b
    }
    fn mul(&mut self, a: &[Lit], b: &[Lit]) -> Vec<Lit> {
        self.c.modmul(a, b, self.p)
    }
    /// `x_var^e`, `e ≥ 1`.
    fn power(&mut self, vars: &[Vec<Lit>], var: usize, e: u32) -> Vec<Lit> {
        if let Some(v) = self.powers.get(&(var, e)) {
            return v.clone();
        }
        let out = if e == 1 {
            vars[var].clone()
        } else {
            let base = self.power(vars, var, e - 1);
            self.mul(&base, &vars[var])
        };
        self.powers.insert((var, e), out.clone());
        out
    }
    fn monomial(&mut self, e: &[u32], vars: &[Vec<Lit>]) -> Vec<Lit> {
        if let Some(v) = self.monos.get(e) {
            return v.clone();
        }
        let mut acc: Option<Vec<Lit>> = None;
        for (i, &ei) in e.iter().enumerate() {
            if ei == 0 {
                continue;
            }
            let pw = self.power(vars, i, ei);
            acc = Some(match acc {
                None => pw,
                Some(a) => self.mul(&a, &pw),
            });
        }
        let out = acc.unwrap_or_else(|| self.const_bits(1));
        self.monos.insert(e.to_vec(), out.clone());
        out
    }
    /// Asserts `poly == 0`.
    fn equation(&mut self, poly: &Poly, vars: &[Vec<Lit>]) {
        let mut sum: Option<Vec<Lit>> = None;
        for (e, &coef) in poly {
            if coef == 0 {
                continue;
            }
            let m = self.monomial(e, vars);
            let term = if coef == 1 { m } else { self.mul(&m, &self.const_bits(coef)) };
            sum = Some(match sum {
                None => term,
                Some(s) => self.c.modadd(&s, &term, self.p),
            });
        }
        if let Some(s) = sum {
            for b in &s {
                self.c.assert(-b);
            }
        }
    }
}

fn bitlen(p: u64) -> usize {
    (64 - p.leading_zeros()) as usize
}

/// Encode `nvars` unknowns in `F_p` and the equations; returns the CNF and
/// the bit vectors of the unknowns (least significant bit first).
fn encode(p: u64, nvars: usize, polys: &[Poly]) -> (Cnf, Vec<Vec<Lit>>) {
    let mut c = Cnf::new();
    let mut vars = Vec::with_capacity(nvars);
    for _ in 0..nvars {
        let v: Vec<Lit> = (0..bitlen(p)).map(|_| c.new_var()).collect();
        c.require_lt(&v, p);
        vars.push(v);
    }
    let mut e = Encoder::new(&mut c, p);
    for poly in polys {
        e.equation(poly, &vars);
    }
    (c, vars)
}

/// Dense box coefficients to sparse monomials.  `coeffs[idx]` has exponent
/// `e[d] = (idx / side^d) % side`.
fn box_to_poly(coeffs: &[u64], side: usize, p: u64) -> Poly {
    let mut n = coeffs.len();
    let mut dims = 0;
    while n > 1 {
        n /= side;
        dims += 1;
    }
    if coeffs.len() > 1 {
        dims += 1;
    }
    let mut out = Poly::new();
    for (idx, &c) in coeffs.iter().enumerate() {
        if c == 0 {
            continue;
        }
        let mut e = vec![0u32; dims];
        let mut r = idx;
        for d in e.iter_mut() {
            *d = (r % side) as u32;
            r /= side;
        }
        out.push((e, c % p));
    }
    out
}

/// Dense univariate coefficients (lowest first) as one-variable monomials.
fn univariate_to_poly(c: &[u64]) -> Poly {
    c.iter()
        .enumerate()
        .filter(|(_, &v)| v != 0)
        .map(|(i, &v)| (vec![i as u32], v))
        .collect()
}

fn eval_poly(poly: &Poly, pt: &[u64], p: u64) -> u64 {
    let mut acc = 0u128;
    for (e, &c) in poly {
        let mut m = c as u128;
        for (d, &ed) in e.iter().enumerate() {
            let mut b = pt[d] as u128;
            for _ in 1..ed {
                b = b * pt[d] as u128 % p as u128;
            }
            m = m * b % p as u128;
        }
        acc = (acc + m) % p as u128;
    }
    acc as u64
}

// ── Frozen systems ─────────────────────────────────────────────────────────

#[derive(Clone, Debug)]
struct System {
    name: String,
    family: String,
    p: u64,
    /// `a`, `b` of the short Weierstrass curve.
    a: u64,
    b: u64,
    /// Allowed values of every unknown (the factor base, in order).
    domain: Vec<Vec<u64>>,
    polys: Vec<Poly>,
    /// Parameters a reader needs to rebuild the instance.
    params: Vec<(String, String)>,
    /// What the repository records for this system, if anything.
    recorded: String,
}

fn mul_poly(f: spp::Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] = f.add(out[i + j], f.mul(x, y));
        }
    }
    out
}

/// `∏_{v ∈ V} (X − v)`, dense coefficients lowest first.
fn vanishing(f: spp::Fp, xs: &[u64]) -> Vec<u64> {
    let mut acc = vec![1u64];
    for &x in xs {
        acc = mul_poly(f, &acc, &[f.neg(x), 1]);
    }
    acc
}

/// Every solution of the system by exhaustive enumeration of the domains.
fn enumerate(sys: &System) -> Vec<Vec<u64>> {
    let n = sys.domain.len();
    let mut out = Vec::new();
    let mut pt = vec![0u64; n];
    let total: usize = sys.domain.iter().map(|d| d.len()).product();
    for idx in 0..total {
        let mut r = idx;
        for d in 0..n {
            let len = sys.domain[d].len();
            pt[d] = sys.domain[d][r % len];
            r /= len;
        }
        if sys.polys.iter().all(|q| eval_poly(q, &pt, sys.p) == 0) {
            out.push(pt.clone());
        }
    }
    out
}

fn is_qr(f: spp::Fp, p: u64, v: u64) -> bool {
    v != 0 && f.pow(v, (p - 1) / 2) == 1
}

/// The L2b instance parameters (`research/prime_field_leads_20261031/
/// L2b_dreg_trajectory/gen/src/main.rs`), reproduced seed for seed.
struct L2b {
    a: u64,
    b: u64,
    z: u64,
    vset: Vec<u64>,
    interval_top: u64,
}

fn l2b_instance(p: u64, cs: u64, ts: u64) -> L2b {
    let f = spp::Fp::new(p);
    let n = (p as f64).cbrt().round() as usize;
    let mut rc = StdRng::seed_from_u64(p ^ (cs << 20) ^ 0xC0FFEE);
    let (ca, cb) = loop {
        let ca = rc.gen_range(0..p);
        let cb = rc.gen_range(0..p);
        let disc = f.add(f.mul(4, f.pow(ca, 3)), f.mul(27, f.mul(cb, cb)));
        if disc != 0 {
            break (ca, cb);
        }
    };
    let rhs = |x: u64| f.add(f.add(f.mul(x, f.mul(x, x)), f.mul(ca, x)), cb);
    let mut rt = StdRng::seed_from_u64(p ^ (cs << 20) ^ (ts << 40) ^ 0xBEEF);
    let z = loop {
        let z = rt.gen_range(0..p);
        if is_qr(f, p, rhs(z)) {
            break z;
        }
    };
    let mut vset = Vec::new();
    let mut x = 0u64;
    while vset.len() < n {
        if is_qr(f, p, rhs(x)) {
            vset.push(x);
        }
        x += 1;
    }
    L2b {
        a: ca,
        b: cb,
        z,
        interval_top: x,
        vset,
    }
}

/// `S_{m+1}(x₁..x_m; z)` from the library as sparse monomials over the `m`
/// unknowns.
fn summation_poly(curve: &spp::Curve, m: usize, z: u64) -> Poly {
    let sp = curve.summation_poly(m, z);
    let side = sp.deg + 1;
    box_to_poly(&sp.coeffs, side, curve.f.p)
}

fn systems() -> Vec<System> {
    let mut out = Vec::new();
    // ── Family T: the repository's toy prime-field SAT/UNSAT controls ──
    // (`research/prime_field_smt_20261005/instances/toy_p17_{sat,unsat}.json`).
    for (name, z, bound, recorded) in [
        ("toy_p17_sat", 13u64, 4u64, "planted decomposition (0,6)+(3,1); QF_BV toy control SAT"),
        ("toy_p17_unsat", 3, 1, "complete UNSAT control; factor points (0,6),(0,11)"),
    ] {
        let p = 17u64;
        let curve = spp::Curve::new(p, 2, 2);
        let f = spp::Fp::new(p);
        let dom: Vec<u64> = (0..bound).collect();
        let s3 = summation_poly(&curve, 2, z);
        let van = vanishing(f, &dom);
        let polys = vec![s3, lift(&univariate_to_poly(&van), 2, 0), lift(&univariate_to_poly(&van), 2, 1)];
        out.push(System {
            name: name.into(),
            family: "T".into(),
            p,
            a: 2,
            b: 2,
            domain: vec![dom.clone(), dom],
            polys,
            params: vec![("z".into(), z.to_string()), ("x_bound".into(), bound.to_string())],
            recorded: recorded.into(),
        });
    }
    // ── Family A: `S₃(x_R; X, Y)` with the degree-6 factor base of the
    // a = −3 curves of `examples/semaev_root_vs_groebner_bench.rs` ──
    for bits in [16u32, 20, 24] {
        let Some((curve, g)) = prime_fast::find_a3_curve(bits, 3) else {
            continue;
        };
        let p = curve.f.p;
        let a = curve.f.from_mont(curve.a);
        let b = curve.f.from_mont(curve.b);
        let fb = prime_fast::FastFactorBase::build(&curve, 6);
        if fb.len() < 6 {
            continue;
        }
        let sp_curve = spp::Curve::new(p, a, b);
        let f = spp::Fp::new(p);
        let van = vanishing(f, &fb.xs);
        for k in 1u64..=40 {
            let Some(r) = curve.mul(Some(g), k % curve.n) else {
                continue;
            };
            let xr = curve.canonical(r).0;
            let s3 = summation_poly(&sp_curve, 2, xr);
            out.push(System {
                name: format!("s3_fb6_b{bits}_k{k:02}"),
                family: "A".into(),
                p,
                a,
                b,
                domain: vec![fb.xs.clone(), fb.xs.clone()],
                polys: vec![s3, lift(&univariate_to_poly(&van), 2, 0), lift(&univariate_to_poly(&van), 2, 1)],
                params: vec![("z".into(), xr.to_string()), ("bits".into(), bits.to_string()), ("k".into(), k.to_string())],
                recorded: format!("semaev_root_vs_groebner_bench: per {bits}-bit cell 40 targets, 1 decomposable, 39 refuted by groebner_f4 ({{1}}); groebner_f4 total 1.05/1.15/1.23 s for 16/20/24 bits"),
            });
        }
    }
    // ── Family B: the L2b `S₄` interval-base cells, real arm ──
    for &(p, cs_max) in &[(1021u64, 2u64), (4093, 2), (16381, 1), (65521, 1)] {
        for cs in 1..=cs_max {
            for ts in 1..=4 {
                let inst = l2b_instance(p, cs, ts);
                let curve = spp::Curve::new(p, inst.a, inst.b);
                let s4 = summation_poly(&curve, 3, inst.z);
                let van = vanishing(spp::Fp::new(p), &inst.vset);
                let mut polys = vec![s4];
                for i in 0..3 {
                    polys.push(lift(&univariate_to_poly(&van), 3, i));
                }
                out.push(System {
                    name: format!("s4_interval_p{p}_cs{cs}_ts{ts}"),
                    family: "B".into(),
                    p,
                    a: inst.a,
                    b: inst.b,
                    domain: vec![inst.vset.clone(), inst.vset.clone(), inst.vset.clone()],
                    polys,
                    params: vec![
                        ("z".into(), inst.z.to_string()),
                        ("curve_seed".into(), cs.to_string()),
                        ("target_seed".into(), ts.to_string()),
                        ("N".into(), inst.vset.len().to_string()),
                        ("interval_top".into(), inst.interval_top.to_string()),
                    ],
                    recorded: "msolve 0.6.5 F4 (-g 2 -v 2 -t 1): see research/prime_field_leads_20261031/rerun_20261101/L2b/results/cells.csv".into(),
                });
            }
        }
    }
    out
}

/// Place a `from`-variable polynomial into `n` variables (it uses the leading
/// ones).
fn lift(poly: &Poly, n: usize, at: usize) -> Poly {
    poly.iter()
        .map(|(e, c)| {
            let mut f = vec![0u32; n];
            for (i, &v) in e.iter().enumerate() {
                f[at + i] = v;
            }
            (f, *c)
        })
        .collect()
}

fn find_system(name: &str) -> System {
    systems()
        .into_iter()
        .find(|s| s.name == name)
        .unwrap_or_else(|| panic!("unknown system {name}"))
}

// ── Reference verdicts and the repository's engine ────────────────────────

/// Group-law check on `y² = x³ + ax + b`: does some `±P ± Q` have
/// x-coordinate `z`, for points of abscissa `x1`, `x2`?  Square roots are
/// found by scanning, so this is for tiny `p` only.
fn group_decomposable(p: u64, a: u64, b: u64, z: u64, x1: u64, x2: u64) -> bool {
    let f = spp::Fp::new(p);
    let rhs = |x: u64| f.add(f.add(f.mul(x, f.mul(x, x)), f.mul(a, x)), b);
    let sqrt = |v: u64| (0..p).find(|&y| f.mul(y, y) == v);
    let (Some(y1), Some(y2)) = (sqrt(rhs(x1)), sqrt(rhs(x2))) else {
        return false;
    };
    for s1 in [0u64, 1] {
        for s2 in [0u64, 1] {
            let yy1 = if s1 == 0 { y1 } else { f.neg(y1) };
            let yy2 = if s2 == 0 { y2 } else { f.neg(y2) };
            // x(±P ± Q): λ = (yy2 − yy1)/(x2 − x1), or doubling when equal.
            if x1 != x2 {
                let lam = f.mul(f.sub(yy2, yy1), f.inv(f.sub(x2, x1)));
                let x3 = f.sub(f.sub(f.mul(lam, lam), x1), x2);
                if x3 == z {
                    return true;
                }
            } else if yy1 == yy2 && yy1 != 0 {
                let lam = f.mul(f.add(f.mul(3u64, f.mul(x1, x1)), a), f.inv(f.mul(2, yy1)));
                let x3 = f.sub(f.sub(f.mul(lam, lam), x1), x2);
                if x3 == z {
                    return true;
                }
            }
        }
    }
    false
}

/// Reference verdict of a system, as the repository's own tools give it.
fn reference(sys: &System) -> (String, usize) {
    let sols = enumerate(sys);
    if sys.family == "T" {
        let p = sys.p;
        let z = sys.params.iter().find(|(k, _)| k == "z").unwrap().1.parse().unwrap();
        let g = (0..sys.domain[0].len())
            .flat_map(|i| (0..sys.domain[1].len()).map(move |j| (i, j)))
            .filter(|&(i, j)| group_decomposable(p, sys.a, sys.b, z, i as u64, j as u64))
            .count();
        assert_eq!(g, sols.len(), "S₃ count and group-law count differ on {}", sys.name);
    }
    (if sols.is_empty() { "unsat" } else { "sat" }.to_string(), sols.len())
}

fn dimacs(c: &Cnf) -> Vec<u8> {
    let mut s = String::with_capacity(c.clauses.len() * 24 + 32);
    s.push_str(&format!("p cnf {} {}\n", c.nvars, c.clauses.len()));
    for cl in &c.clauses {
        for l in cl {
            s.push_str(&l.to_string());
            s.push(' ');
        }
        s.push_str("0\n");
    }
    s.into_bytes()
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let usage = "usage: prime_field_sat_cnf manifest <out.jsonl> | cnf <system> <out.cnf> | engine <system> <budget_s> | verify <system> <model> | collect <manifest> <runs-dir> <out.tsv>";
    match args.get(1).map(String::as_str) {
        Some("manifest") => {
            let out = args[2].clone();
            let mut w = BufWriter::new(std::fs::File::create(&out).unwrap());
            for sys in systems() {
                let (status, n) = reference(&sys);
                let (cnf, _) = encode(sys.p, sys.domain.len(), &sys.polys);
                let bytes = dimacs(&cnf);
                let hash = Sha256::digest(&bytes);
                let params: Vec<String> = sys
                    .params
                    .iter()
                    .map(|(k, v)| format!("\"{k}\":\"{}\"", json_escape(v)))
                    .collect();
                writeln!(
                    w,
                    "{{\"name\":\"{}\",\"family\":\"{}\",\"p\":{},\"k\":{},\"a\":{},\"b\":{},\"vars\":{},\"clauses\":{},\"cnf_bytes\":{},\"cnf_sha256\":\"{:064x}\",\"reference\":\"{}\",\"reference_solutions\":{},\"params\":{{{}}},\"recorded\":\"{}\"}}",
                    sys.name, sys.family, sys.p, bitlen(sys.p), sys.a, sys.b, cnf.nvars, cnf.clauses.len(), bytes.len(), hash,
                    status, n, params.join(","), json_escape(&sys.recorded)
                )
                .unwrap();
            }
        }
        Some("cnf") => {
            let sys = find_system(&args[2]);
            let (cnf, _) = encode(sys.p, sys.domain.len(), &sys.polys);
            let bytes = dimacs(&cnf);
            let mut w = BufWriter::new(std::fs::File::create(&args[3]).unwrap());
            w.write_all(&bytes).unwrap();
        }
        Some("engine") => {
            let sys = find_system(&args[2]);
            let budget: u64 = args[3].parse().unwrap();
            let n = sys.domain.len();
            // Degree bound generous against the recorded msolve maximum step
            // degree N + 8 of the interval cells.
            let max_degree = 4 * sys.domain[0].len() as u32 + 8;
            let opts = f4_fp::F4Options::new(Ordering::Grevlex, max_degree)
                .with_budget(Duration::from_secs(budget));
            let t = Instant::now();
            let rep = f4_fp::solve(&sys.polys, n, sys.p, &opts);
            let (verdict, nsol) = match &rep.verdict {
                f4_fp::Verdict::Inconsistent => ("unsat".to_string(), 0),
                f4_fp::Verdict::Solutions(v) => ("sat".to_string(), v.len()),
                f4_fp::Verdict::Undetermined => ("undetermined".to_string(), 0),
            };
            println!(
                "{{\"name\":\"{}\",\"engine\":\"f4_fp::solve\",\"verdict\":\"{}\",\"solutions\":{},\"solving_degree\":{},\"degree_reached\":{},\"max_rows\":{},\"f4_runs\":{},\"field_ops\":{},\"max_degree_bound\":{},\"timed_out\":{},\"wall_s\":{:.3}}}",
                sys.name, verdict, nsol, rep.solving_degree, rep.degree_reached, rep.max_rows, rep.f4_runs, rep.field_ops, max_degree, rep.timed_out, t.elapsed().as_secs_f64()
            );
        }
        Some("verify") => {
            let sys = find_system(&args[2]);
            let text = std::fs::read_to_string(&args[3]).unwrap();
            let mut val: HashMap<i32, bool> = HashMap::new();
            // Model lines: `v 1 -2 0` (CaDiCaL, Kissat, CryptoMiniSat, PicoSAT) or
            // the bare `1 -2 0` MiniSat writes to its output file.  A line is
            // a model line iff every token is an integer.
            for line in text.lines() {
                let toks: Vec<&str> = line.split_whitespace().collect();
                if toks.is_empty() || toks[0] == "v" && toks.len() == 1 {
                    continue;
                }
                let toks: Vec<&str> = if toks[0] == "v" { toks[1..].to_vec() } else { toks };
                if !toks.iter().all(|t| t.parse::<i32>().is_ok()) {
                    continue;
                }
                for tok in toks {
                    if let Ok(v) = tok.parse::<i32>() {
                        if v != 0 {
                            val.insert(v.abs(), v > 0);
                        }
                    }
                }
            }
            let (cnf, vars) = encode(sys.p, sys.domain.len(), &sys.polys);
            let decode = |bits: &[Lit]| -> Option<u64> {
                let mut v = 0u64;
                for (i, &l) in bits.iter().enumerate() {
                    let set = *val.get(&l.abs())?;
                    if set {
                        v |= 1 << i;
                    }
                }
                Some(v)
            };
            let mut pt = Vec::new();
            for v in &vars {
                match decode(v) {
                    Some(x) => pt.push(x),
                    None => {
                        println!("{{\"name\":\"{}\",\"verified\":false,\"reason\":\"model does not assign every unknown bit\"}}", sys.name);
                        return;
                    }
                }
            }
            let in_domain = pt.iter().enumerate().all(|(i, &x)| sys.domain[i].contains(&x));
            let zero = sys.polys.iter().all(|q| eval_poly(q, &pt, sys.p) == 0);
            println!(
                "{{\"name\":\"{}\",\"verified\":{},\"point\":{:?},\"in_domain\":{},\"equations_zero\":{}}}",
                sys.name,
                in_domain && zero,
                pt,
                in_domain,
                zero
            );
        }
        Some("collect") => {
            let manifest = std::fs::read_to_string(&args[2]).unwrap();
            let runs = std::path::Path::new(&args[3]);
            let mut w = BufWriter::new(std::fs::File::create(&args[4]).unwrap());
            writeln!(w, "system\tfamily\tsolver\tstatus\tconflicts\tdecisions\twall_s\tmodel_verified").unwrap();
            for line in manifest.lines() {
                if line.trim().is_empty() {
                    continue;
                }
                let name = json_field(line, "name");
                let family = json_field(line, "family");
                for solver in ["cadical", "kissat", "cryptominisat5", "minisat", "picosat"] {
                    let log = runs.join(format!("{name}.{solver}.log"));
                    let time = runs.join(format!("{name}.{solver}.time"));
                    let ver = runs.join(format!("{name}.{solver}.verified"));
                    let text = std::fs::read_to_string(&log).unwrap_or_default();
                    let wall: String = std::fs::read_to_string(&time)
                        .map(|s| s.trim().to_string())
                        .unwrap_or_else(|_| "NA".into());
                    let verified: String = std::fs::read_to_string(&ver)
                        .map(|s| {
                            let v = json_field(&s, "verified");
                            if v == "true" { "yes".to_string() } else { format!("NO ({})", json_field(&s, "reason")) }
                        })
                        .unwrap_or_else(|_| "n/a".into());
                    let status = if has_verdict(&text, "SATISFIABLE") && !has_verdict(&text, "UNSATISFIABLE") {
                        "SAT"
                    } else if has_verdict(&text, "UNSATISFIABLE") {
                        "UNSAT"
                    } else {
                        "no finish (limit)"
                    };
                    writeln!(
                        w,
                        "{name}\t{family}\t{solver}\t{status}\t{}\t{}\t{wall}\t{verified}",
                        stat(&text, "conflicts"),
                        stat(&text, "decisions")
                    )
                    .unwrap();
                }
            }
        }
        _ => {
            eprintln!("{usage}");
            std::process::exit(2);
        }
    }
}

fn json_field(line: &str, key: &str) -> String {
    let pat = format!("\"{key}\":");
    let Some(i) = line.find(&pat) else {
        return String::new();
    };
    let rest = &line[i + pat.len()..];
    let rest = rest.strip_prefix('"').unwrap_or(rest);
    let end = if line[i + pat.len()..].starts_with('"') {
        rest.find('"').unwrap_or(rest.len())
    } else {
        rest.find(|ch: char| ch == ',' || ch == '}').unwrap_or(rest.len())
    };
    rest[..end].to_string()
}

fn has_verdict(text: &str, word: &str) -> bool {
    text.lines().any(|l| {
        let t = l.trim();
        t == word || t == format!("s {word}") || t == format!("c {word}")
    })
}

/// The count a solver's final statistics give for `key` ("conflicts",
/// "decisions").  Two layouts are read: `c conflicts: 1234 ...` (CaDiCaL,
/// Kissat, CryptoMiniSat, MiniSat: the first integer after the key) and
/// `c 1234 conflicts` (PicoSAT: the integer before the key).  The last line
/// naming the key wins.
fn stat(text: &str, key: &str) -> String {
    let mut found = String::new();
    for l in text.lines() {
        let t = l.trim();
        if !t.starts_with('c') || !t.to_ascii_lowercase().contains(key) {
            continue;
        }
        let toks: Vec<&str> = t.split_whitespace().collect();
        let is_int = |s: &str| s.parse::<u64>().is_ok();
        if let Some(i) = toks.iter().position(|s| s.to_ascii_lowercase().trim_matches(':') == key) {
            let mut j = i + 1;
            while j < toks.len() && toks[j] == ":" {
                j += 1;
            }
            if j < toks.len() && is_int(toks[j]) {
                found = toks[j].to_string();
                continue;
            }
            if i > 0 && is_int(toks[i - 1]) {
                found = toks[i - 1].to_string();
            }
        }
    }
    if found.is_empty() {
        "NA".into()
    } else {
        found
    }
}

// ── Encoder checks ─────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    /// A satisfying Tseitin encoding: with the inputs fixed, every satisfying
    /// assignment of the auxiliary variables agrees with gate semantics, and
    /// the semantic assignment satisfies every clause.
    fn tseitin_is_functional(cnf: &Cnf, nin: usize, input: &[bool]) {
        // Semantic values.
        let mut sem = vec![false; cnf.nvars as usize + 1];
        sem[1] = true;
        for (i, b) in input.iter().enumerate() {
            sem[2 + i] = *b;
        }
        let sat = |v: &Vec<bool>, l: Lit| if l > 0 { v[l as usize] } else { !v[(-l) as usize] };
        // Gates were created in dependency order; a fixed-point pass suffices.
        loop {
            let mut changed = false;
            let step = |map: &HashMap<(Lit, Lit), Lit>, f: &dyn Fn(bool, bool) -> bool, sem: &mut Vec<bool>| {
                for (&(a, b), &o) in map {
                    let nv = f(sat(sem, a), sat(sem, b));
                    if sem[o as usize] != nv {
                        sem[o as usize] = nv;
                        changed = true;
                    }
                }
            };
            step(&cnf.ands, &|a, b| a && b, &mut sem);
            step(&cnf.xors, &|a, b| a != b, &mut sem);
            if !changed {
                break;
            }
        }
        // Semantics satisfy every clause.
        for cl in &cnf.clauses {
            assert!(cl.iter().any(|&l| sat(&sem, l)), "semantic assignment violates a clause {cl:?}");
        }
        // No other satisfying assignment: the inputs fix everything.
        let naux = (cnf.nvars as usize) - 1 - nin;
        assert!(naux <= 16, "test case too large for exhaustive auxiliaries {naux}");
        let mut all = vec![false; cnf.nvars as usize + 1];
        all[1] = true;
        for (i, b) in input.iter().enumerate() {
            all[2 + i] = *b;
        }
        let mut count = 0;
        for mask in 0..(1usize << naux) {
            for j in 0..naux {
                all[2 + nin + j] = (mask >> j) & 1 == 1;
            }
            if cnf.clauses.iter().all(|cl| cl.iter().any(|&l| sat(&all, l))) {
                count += 1;
                assert_eq!(&all[..], &sem[..], "a second satisfying assignment exists");
            }
        }
        assert_eq!(count, 1, "no satisfying assignment for this input");
    }

    #[test]
    fn circuits_match_integer_arithmetic() {
        for p in [13u64, 17, 29] {
            let k = bitlen(p);
            for a in 0..p {
                for b in 0..p {
                    let mut c = Cnf::new();
                    let av: Vec<Lit> = (0..k).map(|i| c.bit((a >> i) & 1 == 1)).collect();
                    let bv: Vec<Lit> = (0..k).map(|i| c.bit((b >> i) & 1 == 1)).collect();
                    let s = c.modadd(&av, &bv, p);
                    let m = c.modmul(&av, &bv, p);
                    // With constant inputs every gate is constant: read the bits.
                    let rd = |v: &[Lit]| -> u64 {
                        v.iter().enumerate().fold(0u64, |acc, (i, &l)| if l == TRUE { acc | (1 << i) } else { acc })
                    };
                    assert_eq!(rd(&s), (a + b) % p, "modadd {a}+{b} mod {p}");
                    assert_eq!(rd(&m), (a * b) % p, "modmul {a}*{b} mod {p}");
                }
            }
        }
    }

    #[test]
    fn tseitin_clauses_are_functional() {
        // modadd on fresh variables for p = 13: 8 input bits, then exhaustive
        // auxiliaries.
        let p = 13u64;
        let k = bitlen(p);
        let mut c = Cnf::new();
        let av: Vec<Lit> = (0..k).map(|_| c.new_var()).collect();
        let bv: Vec<Lit> = (0..k).map(|_| c.new_var()).collect();
        c.modadd(&av, &bv, p);
        let naux = c.nvars as usize - 1 - 2 * k;
        eprintln!("modadd auxiliaries: {naux}");
        for a in 0..p {
            for b in 0..p {
                let mut input = Vec::new();
                for i in 0..k {
                    input.push((a >> i) & 1 == 1);
                }
                for i in 0..k {
                    input.push((b >> i) & 1 == 1);
                }
                tseitin_is_functional(&c, 2 * k, &input);
            }
        }
    }

    #[test]
    fn l2b_instance_matches_the_recorded_fixture() {
        // research/prime_field_leads_20261031/L2b_dreg_trajectory/results/instances.jsonl, first line.
        let inst = l2b_instance(65521, 1, 1);
        assert_eq!((inst.a, inst.b, inst.z), (1902, 27360, 46302));
        assert_eq!(inst.interval_top, 75);
        assert_eq!(inst.vset.len(), 40);
    }

    #[test]
    fn toy_controls_match_the_recorded_verdicts() {
        let sys = systems();
        let sat = sys.iter().find(|s| s.name == "toy_p17_sat").unwrap();
        let uns = sys.iter().find(|s| s.name == "toy_p17_unsat").unwrap();
        let (st, n) = reference(sat);
        assert_eq!((st.as_str(), n), ("sat", 2), "toy_p17_sat");
        let (st, n) = reference(uns);
        assert_eq!((st.as_str(), n), ("unsat", 0), "toy_p17_unsat");
    }

    #[test]
    fn family_a_matches_the_recorded_one_decomposable_per_cell() {
        let all = systems();
        for bits in [16u32, 20, 24] {
            let cell: Vec<&System> = all.iter().filter(|s| s.family == "A" && s.params.iter().any(|(k, v)| k == "bits" && v == &bits.to_string())).collect();
            assert_eq!(cell.len(), 40, "{bits}-bit cell");
            let decomp = cell.iter().filter(|s| reference(s).1 > 0).count();
            assert_eq!(decomp, 1, "{bits}-bit cell: recorded 1 decomposable, 39 refuted");
        }
    }

    #[test]
    fn summation_polynomials_match_the_group_law_on_the_toy_curve() {
        for z in 0..17u64 {
            for x1 in 0..17u64 {
                for x2 in 0..17u64 {
                    let curve = spp::Curve::new(17, 2, 2);
                    let s3 = curve.s3(x1, x2, z);
                    let g = group_decomposable(17, 2, 2, z, x1, x2);
                    if g {
                        assert_eq!(s3, 0, "S₃ nonzero on a group-law decomposition");
                    }
                }
            }
        }
    }

    #[test]
    fn encoded_summation_polynomial_is_the_library_one() {
        // S₄ from the dense box against the library's recursive definition.
        let p = 1021u64;
        for cs in 1..=2u64 {
            for ts in 1..=4u64 {
                let inst = l2b_instance(p, cs, ts);
                let curve = spp::Curve::new(p, inst.a, inst.b);
                let s4 = summation_poly(&curve, 3, inst.z);
                let v = &inst.vset;
                for &x1 in &v[..4] {
                    for &x2 in &v[4..8] {
                        for &x3 in &v[8..12] {
                            assert_eq!(eval_poly(&s4, &[x1, x2, x3], p), curve.summation(&[x1, x2, x3], inst.z));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn dimacs_header_counts_match() {
        let sys = find_system("toy_p17_sat");
        let (c, _) = encode(sys.p, sys.domain.len(), &sys.polys);
        let d = dimacs(&c);
        let text = String::from_utf8(d).unwrap();
        let mut lines = text.lines();
        let hdr = lines.next().unwrap();
        let n: Vec<&str> = hdr.split_whitespace().collect();
        assert_eq!(n[1], "cnf");
        assert_eq!(n[2].parse::<i32>().unwrap(), c.nvars);
        assert_eq!(n[3].parse::<usize>().unwrap(), c.clauses.len());
    }
}
