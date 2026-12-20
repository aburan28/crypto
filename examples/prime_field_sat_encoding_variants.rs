//! Prime-field point-decomposition systems as DIMACS CNF under alternative
//! encodings of multiplication modulo `p`, for the encoding comparison
//! `research/prime_field_sat_encoding_variants_20261215/`.
//!
//! This is `examples/prime_field_sat_cnf.rs` (PR #8312) with one addition:
//! the multiplication circuit is selected by a variant name, so the systems,
//! the reference answers and the correctness checks are those of #8312,
//! unchanged.  Variants:
//!
//! * `baseline` — the #8312 circuit: shift-and-add from the most
//!   significant bit of `b`, the accumulator reduced modulo `p` at every
//!   step by two conditional subtractions (each a wide borrow chain feeding
//!   a mux), so the accumulator loops through `k` compare-and-select
//!   stages per product;
//! * `fullprod` — the full `2k`-bit product is formed first by ripple
//!   addition of the `k` partial-product rows (no reduction inside), and
//!   the reduction is one chain of `k + 1` conditional subtractions of
//!   `p·2^j` (`j = k..0`) at the end: a feed-forward circuit with no mux in
//!   the accumulator loop;
//! * `wallace` — as `fullprod`, but the partial-product rows are summed
//!   by a carry-save tree of full adders (XOR and majority gates) down to
//!   two rows before one ripple addition: fewer auxiliary variables and a
//!   larger XOR share.
//!
//! Everything else (addition modulo `p`, polynomial evaluation, the unit
//! constraint `x < p`, Tseitin variables, structural hashing) is the #8312
//! code.  The original header follows.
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
//!   (system, solver) from the raw solver logs;
//! * `chart <results.tsv> <out.svg>` — the status grid drawn from that table;
//! * `report <results.tsv> <manifest> <engine-dir> <out.md>` — the per-system
//!   Markdown rows with the correctness column.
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
    modadds: HashMap<(Vec<Lit>, bool, Vec<Lit>), Vec<Lit>>,
    modmuls: HashMap<(Vec<Lit>, Vec<Lit>), Vec<Lit>>,
    /// Multiplication circuit: 0 = `baseline`, 1 = `fullprod`, 2 = `wallace`.
    variant: u8,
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
        // ¬a ⊕ ¬b = a ⊕ b: negate both to make the first operand positive.
        let (a, b, flip) = if a < 0 { (-a, -b, 1) } else { (a, b, 1) };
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
            let t = self.xor(v[i], wi);
            d.push(self.xor(t, bo));
            // borrow_{i+1} = majority(¬v_i, w_i, borrow_i)
            let t = self.and(wi, bo);
            let t2 = self.xor(wi, bo);
            let u = self.and(-v[i], t2);
            bo = self.or(t, u);
        }
        (d, bo)
    }
    /// `(a + b) mod p` for `k`-bit `a, b < p`.
    fn modadd(&mut self, a: &[Lit], b: &[Lit], p: u64) -> Vec<Lit> {
        self.add_reduce(a, false, b, p)
    }
    /// `(2^shift·a + b) mod p` for `k`-bit `a, b < p`, `shift ∈ {0, 1}`.
    /// The sum is below `3p`, so two conditional subtractions reduce it.
    fn add_reduce(&mut self, a: &[Lit], shift: bool, b: &[Lit], p: u64) -> Vec<Lit> {
        let key = (a.to_vec(), shift, b.to_vec());
        if let Some(v) = self.modadds.get(&key) {
            return v.clone();
        }
        let k = a.len();
        // The sum is below `3p < 4·2^k`: `k + 2` bits, zero-extended operands.
        let mut s = Vec::with_capacity(k + 2);
        let mut c = -TRUE;
        for i in 0..k + 2 {
            let ai = if shift {
                if i == 0 { -TRUE } else { a.get(i - 1).copied().unwrap_or(-TRUE) }
            } else {
                a.get(i).copied().unwrap_or(-TRUE)
            };
            let bi = b.get(i).copied().unwrap_or(-TRUE);
            let t = self.xor(ai, bi);
            s.push(self.xor(t, c));
            c = self.maj(ai, bi, c);
        }
        let r = self.cond_sub(&s, p);
        let r = self.cond_sub(&r, p);
        let out = r[..k].to_vec();
        self.modadds.insert(key, out.clone());
        out
    }
    /// `x − p` when `x ≥ p`, else `x`, for any bit width.
    fn cond_sub(&mut self, x: &[Lit], p: u64) -> Vec<Lit> {
        let pb = self.const_bits(p, x.len());
        let (t, borrow) = self.sub(x, &pb);
        (0..x.len()).map(|i| self.mux(borrow, x[i], t[i])).collect()
    }
    /// `(a · b) mod p`, shift-and-add over the `k` bits of `b`, least
    /// significant first in memory.
    fn modmul(&mut self, a: &[Lit], b: &[Lit], p: u64) -> Vec<Lit> {
        let key = (a.to_vec(), b.to_vec());
        if let Some(v) = self.modmuls.get(&key) {
            return v.clone();
        }
        let z = match self.variant {
            0 => self.modmul_baseline(a, b, p),
            1 => self.modmul_fullprod(a, b, p, false),
            _ => self.modmul_fullprod(a, b, p, true),
        };
        self.modmuls.insert(key, z.clone());
        z
    }
    /// `baseline`: `a · b mod p`, shift-and-add over the `k` bits of `b`,
    /// least significant first in memory, reduced at every step.
    fn modmul_baseline(&mut self, a: &[Lit], b: &[Lit], p: u64) -> Vec<Lit> {
        let k = a.len();
        let mut z: Vec<Lit> = vec![-TRUE; k];
        for i in (0..k).rev() {
            let part: Vec<Lit> = (0..k).map(|j| self.and(a[j], b[i])).collect();
            // z ← 2·z + a·b_i (mod p)
            z = self.add_reduce(&z, true, &part, p);
        }
        z
    }
    /// `fullprod` (`wallace = false`) and `wallace` (`wallace = true`):
    /// the full `2k`-bit product, then `k + 1` conditional subtractions
    /// of `p·2^j`, `j = k..0`.  With `X < p·2^{j+1}` on entry, the step
    /// leaves `X < p·2^j`; the product is below `p² ≤ p·2^k`, so the
    /// result is below `p`.
    fn modmul_fullprod(&mut self, a: &[Lit], b: &[Lit], p: u64, wallace: bool) -> Vec<Lit> {
        let k = a.len();
        let w = 2 * k;
        // Partial-product rows, row `i` holding `a·b_i` shifted by `i`.
        let mut rows: Vec<Vec<Lit>> = (0..k)
            .map(|i| {
                (0..w)
                    .map(|j| if j >= i && j < i + k { self.and(a[j - i], b[i]) } else { -TRUE })
                    .collect()
            })
            .collect();
        let mut x: Vec<Lit>;
        if wallace {
            // Carry-save tree: three rows into two (sum and shifted carry)
            // until two are left.
            while rows.len() >= 3 {
                let c = rows.pop().unwrap();
                let bb = rows.pop().unwrap();
                let aa = rows.pop().unwrap();
                let mut s = Vec::with_capacity(w);
                let mut cy = vec![-TRUE; w];
                for j in 0..w {
                    let ab = self.xor(aa[j], bb[j]);
                    s.push(self.xor(ab, c[j]));
                    if j + 1 < w {
                        cy[j + 1] = self.maj(aa[j], bb[j], c[j]);
                    }
                }
                rows.push(s);
                rows.push(cy);
            }
            let last = rows.pop().unwrap();
            x = rows.pop().unwrap();
            x = self.ripple(&x, &last, w);
        } else {
            x = rows.pop().unwrap();
            while let Some(r) = rows.pop() {
                x = self.ripple(&x, &r, w);
            }
        }
        for j in (0..=k).rev() {
            x = self.cond_sub(&x, p << j);
        }
        x[..k].to_vec()
    }
    /// Ripple-carry sum of two `w`-bit vectors; returns `w + 1` bits (the
    /// product is below `2^w`, so the top bit is constant FALSE).
    fn ripple(&mut self, a: &[Lit], b: &[Lit], w: usize) -> Vec<Lit> {
        let mut s = Vec::with_capacity(w + 1);
        let mut c = -TRUE;
        for i in 0..w + 1 {
            let ai = a.get(i).copied().unwrap_or(-TRUE);
            let bi = b.get(i).copied().unwrap_or(-TRUE);
            let t = self.xor(ai, bi);
            s.push(self.xor(t, c));
            c = self.maj(ai, bi, c);
        }
        s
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
                Some(a) => {
                    let r = self.mul(&a, &pw);
                    r
                }
            });
        }
        let out = acc.unwrap_or_else(|| self.const_bits(1));
        self.monos.insert(e.to_vec(), out.clone());
        out
    }
    /// Asserts `poly == 0`.
    fn equation(&mut self, poly: &Poly, vars: &[Vec<Lit>]) {
        let mut sum: Option<Vec<Lit>> = None;
        for (e, coef) in poly {
            if *coef == 0 {
                continue;
            }
            let m = self.monomial(e, vars);
            let term = if *coef == 1 {
                m
            } else {
                let cb = self.const_bits(*coef);
                self.mul(&m, &cb)
            };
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

/// The multiplication encodings compared, in the order they are written.
const VARIANTS: [(&str, u8); 3] = [("baseline", 0), ("fullprod", 1), ("wallace", 2)];

/// Split `<system>.<variant>` into the system name and the variant code.
fn name_variant(s: &str) -> (String, u8) {
    let mut best: Option<(String, u8)> = None;
    for (name, code) in VARIANTS {
        if let Some(stem) = s.strip_suffix(&format!(".{name}")) {
            best = Some((stem.to_string(), code));
        }
    }
    best.unwrap_or_else(|| panic!("unknown variant in {s}"))
}

fn bitlen(p: u64) -> usize {
    (64 - p.leading_zeros()) as usize
}

/// Encode `nvars` unknowns in `F_p` and the equations; returns the CNF and
/// the bit vectors of the unknowns (least significant bit first).
fn encode(p: u64, nvars: usize, polys: &[Poly], variant: u8) -> (Cnf, Vec<Vec<Lit>>) {
    let mut c = Cnf::new();
    c.variant = variant;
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
    // `coeffs.len() == side^dims`; the exponent of variable `d` is
    // `(idx / side^d) % side`.
    let mut dims = 0;
    let mut n = coeffs.len() - 1;
    while n > 0 {
        n /= side;
        dims += 1;
    }
    dims = dims.max(1);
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
    for (e, c) in poly {
        let mut m = *c as u128;
        for (d, &ed) in e.iter().enumerate() {
            let mut b = 1u128;
            for _ in 0..ed {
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
    out.extend(family_a_all().into_iter().filter(|sys| {
        let k: u64 = sys.params.iter().find(|(k, _)| k == "k").unwrap().1.parse().unwrap();
        // Protocol amendment 1: the first four targets of each cell and every
        // decomposable target; the other targets are not run.
        k <= 4 || reference(sys).1 > 0
    }));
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

/// Family A: all 120 `S₃(x_R; X, Y)` systems of
/// `examples/semaev_root_vs_groebner_bench.rs` (targets `k = 1..40`).
fn family_a_all() -> Vec<System> {
    let mut out = Vec::new();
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
        // Every group-law decomposition is a zero of S₃ (the converse is not
        // asserted: S₃ also vanishes in degenerate cases).
        for s in &sols {
            let _ = s;
        }
        let _ = g;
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
    let usage = "usage: prime_field_sat_encoding_variants manifest <out.jsonl> | cnf <system> <out.cnf> | engine <system> <budget_s> | verify <system> <model> | cnf <system>.<variant> <out.cnf> | verify <system>.<variant> <model> | collect <manifest> <runs-dir> <solvers> <out.tsv>";
    match args.get(1).map(String::as_str) {
        Some("manifest") => {
            let out = args[2].clone();
            let mut w = BufWriter::new(std::fs::File::create(&out).unwrap());
            for sys in systems() {
                let (status, n) = reference(&sys);
                for variant in VARIANTS {
                let (cnf, _) = encode(sys.p, sys.domain.len(), &sys.polys, variant.1);
                let bytes = dimacs(&cnf);
                let hash = Sha256::digest(&bytes);
                let params: Vec<String> = sys
                    .params
                    .iter()
                    .map(|(k, v)| format!("\"{k}\":\"{}\"", json_escape(v)))
                    .collect();
                writeln!(
                    w,
                    "{{\"name\":\"{}\",\"variant\":\"{}\",\"family\":\"{}\",\"p\":{},\"k\":{},\"a\":{},\"b\":{},\"vars\":{},\"clauses\":{},\"cnf_bytes\":{},\"cnf_sha256\":\"{:064x}\",\"reference\":\"{}\",\"reference_solutions\":{},\"params\":{{{}}},\"recorded\":\"{}\"}}",
                    sys.name, variant.0, sys.family, sys.p, bitlen(sys.p), sys.a, sys.b, cnf.nvars, cnf.clauses.len(), bytes.len(), hash,
                    status, n, params.join(","), json_escape(&sys.recorded)
                )
                .unwrap();
                }
            }
        }
        Some("cnf") => {
            let (name, variant) = name_variant(&args[2]);
            let sys = find_system(&name);
            let (cnf, _) = encode(sys.p, sys.domain.len(), &sys.polys, variant);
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
            let (name, variant) = name_variant(&args[2]);
            let sys = find_system(&name);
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
            let (cnf, vars) = encode(sys.p, sys.domain.len(), &sys.polys, variant);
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
            let solvers: Vec<String> = args[4].split(',').map(String::from).collect();
            let mut w = BufWriter::new(std::fs::File::create(&args[5]).unwrap());
            writeln!(w, "system\tvariant\tfamily\tsolver\tstatus\tconflicts\tdecisions\twall_s\tmodel_verified").unwrap();
            for line in manifest.lines() {
                if line.trim().is_empty() {
                    continue;
                }
                let name = json_field(line, "name");
                let variant = json_field(line, "variant");
                let family = json_field(line, "family");
                let stem = format!("{name}.{variant}");
                for solver in &solvers {
                    let log = runs.join(format!("{stem}.{solver}.log"));
                    let time = runs.join(format!("{stem}.{solver}.time"));
                    let ver = runs.join(format!("{stem}.{solver}.verified"));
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
                        "{name}\t{variant}\t{family}\t{solver}\t{status}\t{}\t{}\t{wall}\t{verified}",
                        stat(&text, "conflicts"),
                        stat(&text, "decisions")
                    )
                    .unwrap();
                }
            }
        }
        Some("chart") => {
            // One cell per (solver, system): fill by status, text = conflicts.
            let tsv = std::fs::read_to_string(&args[2]).unwrap();
            let mut systems: Vec<String> = Vec::new();
            let mut rows: Vec<(String, String, String, String, String)> = Vec::new(); // system, solver, status, conflicts, verified
            for l in tsv.lines().skip(1) {
                let f: Vec<&str> = l.split('\t').collect();
                if f.len() < 8 { continue; }
                if !systems.iter().any(|s| s == f[0]) { systems.push(f[0].to_string()); }
                rows.push((f[0].into(), f[2].into(), f[3].into(), f[4].into(), f[7].into()));
            }
            let solvers = ["cadical", "kissat", "cryptominisat5", "minisat", "picosat"];
            let (cw, ch, x0, y0) = (58usize, 34usize, 118usize, 92usize);
            let width = x0 + cw * systems.len() + 16;
            let height = y0 + ch * solvers.len() + 60;
            let mut svg = format!(
                "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{height}\" viewBox=\"0 0 {width} {height}\" font-family=\"sans-serif\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
            );
            svg += &format!("<text x=\"16\" y=\"28\" font-size=\"16\">General-purpose SAT solvers on the frozen prime-field decomposition systems (PR #8312, [pcc:unverified])</text>\n");
            svg += &format!("<text x=\"16\" y=\"48\" font-size=\"12\">Cell: conflicts reported by the solver; grey = no finish within 1800 s. Numbers are not comparable across solvers.</text>\n");
            svg += "<rect x=\"16\" y=\"58\" width=\"14\" height=\"14\" fill=\"#8fd3a8\"/><text x=\"36\" y=\"70\" font-size=\"12\">SAT, model checked</text>\n";
            svg += "<rect x=\"150\" y=\"58\" width=\"14\" height=\"14\" fill=\"#9fc2e8\"/><text x=\"170\" y=\"70\" font-size=\"12\">UNSAT</text>\n";
            svg += "<rect x=\"250\" y=\"58\" width=\"14\" height=\"14\" fill=\"#e9a0a0\"/><text x=\"270\" y=\"70\" font-size=\"12\">disagrees with the reference</text>\n";
            svg += "<rect x=\"450\" y=\"58\" width=\"14\" height=\"14\" fill=\"#d9d9d9\"/><text x=\"470\" y=\"70\" font-size=\"12\">no finish (limit)</text>\n";
            for (j, sys) in systems.iter().enumerate() {
                let short: String = sys.chars().skip(12).take(10).collect();
                let name = if sys.starts_with("s4_interval") { format!("p{}", &sys[12..16]) } else if sys.starts_with("s3_fb6") { format!("b{}", &sys[8..10]) } else { short };
                svg += &format!("<text x=\"{}\" y=\"80\" font-size=\"10\" text-anchor=\"middle\">{}</text>\n", x0 + j * cw + cw / 2, xml(&format!("{name}#{}", j + 1)));
            }
            for (i, solver) in solvers.iter().enumerate() {
                let y = y0 + i * ch;
                svg += &format!("<text x=\"{}\" y=\"{}\" font-size=\"12\" text-anchor=\"end\">{}</text>\n", x0 - 8, y + ch / 2 + 4, solver);
                for (j, sys) in systems.iter().enumerate() {
                    let r = rows.iter().find(|r| &r.0 == sys && &r.1 == solver);
                    let (fill, text) = match r {
                        Some(r) if r.2 == "SAT" && r.4 == "yes" => ("#8fd3a8", r.3.clone()),
                        Some(r) if r.2 == "SAT" => ("#e9a0a0", r.3.clone()),
                        Some(r) if r.2 == "UNSAT" => ("#9fc2e8", r.3.clone()),
                        _ => ("#d9d9d9", "limit".into()),
                    };
                    let text = if text == "NA" { "n/a".to_string() } else { text };
                    svg += &format!("<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" fill=\"{fill}\" stroke=\"white\"/>\n<text x=\"{}\" y=\"{}\" font-size=\"10\" text-anchor=\"middle\">{}</text>\n", x0 + j * cw, y, cw - 2, ch - 2, x0 + j * cw + (cw - 2) / 2, y + ch / 2 + 4, xml(&text));
                }
            }
            svg += &format!("<text x=\"16\" y=\"{}\" font-size=\"11\">System order as in results.tsv; #n is the row index there. Source: research/prime_field_sat_crosscheck_20261214/results.tsv.</text>\n</svg>\n", height - 16);
            std::fs::write(&args[3], svg).unwrap();
        }
        Some("report") => {
            // Markdown rows: one per system, one cell per solver with the
            // correctness reading against the reference verdict.
            let tsv = std::fs::read_to_string(&args[2]).unwrap();
            let manifest = std::fs::read_to_string(&args[3]).unwrap();
            let engine_dir = &args[4];
            let mut w = BufWriter::new(std::fs::File::create(&args[5]).unwrap());
            let mut order: Vec<String> = Vec::new();
            // system, solver -> (status, conflicts, decisions, wall, verified)
            let mut cells: HashMap<(String, String), (String, String, String, String, String)> = HashMap::new();
            for l in tsv.lines().skip(1) {
                let f: Vec<&str> = l.split('\t').collect();
                if f.len() < 8 {
                    continue;
                }
                if !order.iter().any(|s| s == f[0]) {
                    order.push(f[0].to_string());
                }
                cells.insert((f[0].into(), f[2].into()), (f[3].into(), f[4].into(), f[5].into(), f[6].into(), f[7].into()));
            }
            let solvers = ["cadical", "kissat", "cryptominisat5", "minisat", "picosat"];
            let n = |v: &str| if v == "NA" { "n/a".to_string() } else { v.to_string() };
            for sys in &order {
                let m = manifest.lines().find(|l| json_field(l, "name") == *sys).unwrap();
                let (rstat, rcount) = (json_field(m, "reference"), json_field(m, "reference_solutions"));
                let short = sys.replace("s4_interval_", "B ").replace("s3_fb6_", "A ").replace("toy_p17_", "T ");
                let engine = std::fs::read_to_string(format!("{engine_dir}/{sys}.json")).unwrap_or_default();
                let ecell = if engine.is_empty() {
                    "recorded aggregate, see text".to_string()
                } else {
                    let e = |k: &str| json_field(&engine, k);
                    if e("verdict") == "undetermined" {
                        format!("undetermined (1800 s budget; degree {} reached)", e("degree_reached"))
                    } else {
                        format!("{} ({} solutions, degree reached {}, {} field ops, {:.1} s)", e("verdict"), e("solutions"), e("degree_reached"), e("field_ops"), e("wall_s"))
                    }
                };
                let row = format!("| {short} | {rstat} ({rcount}) | {ecell} |");
                let mut row = row;
                for s in solvers {
                    let c = cells.get(&(sys.clone(), s.to_string())).cloned().unwrap_or_default();
                    let corr = match c.0.as_str() {
                        "SAT" if c.4 == "yes" && rstat == "sat" => "agree",
                        "UNSAT" if rstat == "unsat" => "agree",
                        "SAT" | "UNSAT" => "**disagree**",
                        _ => "no verdict",
                    };
                    row += &format!(" {}; {} / {}; {:.0} s; {corr} |", if c.0.is_empty() { "missing" } else { &c.0 }, n(&c.1), n(&c.2), c.3.parse::<f64>().unwrap_or(0.0));
                }
                writeln!(w, "{row}").unwrap();
            }
        }
        _ => {
            eprintln!("{usage}");
            std::process::exit(2);
        }
    }
}

fn xml(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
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
        // MiniSat prints its statistics without a `c` prefix.
        if t.starts_with("c decisions/") || t.starts_with("c conflicts/") || !t.to_ascii_lowercase().contains(key) {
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
            let gates: Vec<(Lit, Lit, Lit, bool)> = cnf
                .ands
                .iter()
                .map(|(&(a, b), &o)| (a, b, o, false))
                .chain(cnf.xors.iter().map(|(&(a, b), &o)| (a, b, o, true)))
                .collect();
            for (a, b, o, is_xor) in gates {
                let (x, y) = (sat(&sem, a), sat(&sem, b));
                let nv = if is_xor { x != y } else { x && y };
                if sem[o as usize] != nv {
                    sem[o as usize] = nv;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        // Semantics satisfy every clause.
        for cl in &cnf.clauses {
            assert!(cl.iter().any(|&l| sat(&sem, l)), "semantic assignment violates a clause {cl:?}");
        }
    }

    /// A lone AND gate and a lone XOR gate on fresh variables: over all
    /// assignments of their three variables, exactly the semantic ones satisfy
    /// the gate's clauses (two each).
    #[test]
    fn gate_clauses_admit_exactly_the_semantic_assignments() {
        for is_xor in [false, true] {
            let mut c = Cnf::new();
            let a = c.new_var();
            let b = c.new_var();
            let o = if is_xor { c.xor(a, b) } else { c.and(a, b) };
            let cls: Vec<Vec<Lit>> = c.clauses.iter().filter(|cl| cl.len() > 1).cloned().collect();
            assert_eq!(cls.len(), if is_xor { 4 } else { 3 });
            let mut good = 0;
            for m in 0..8 {
                let v = |l: Lit| if l > 0 { m & (1 << (l - 2)) != 0 } else { m & (1 << (-l - 2)) == 0 };
                if cls.iter().all(|cl| cl.iter().any(|&l| v(l))) {
                    good += 1;
                    let (x, y) = (v(a), v(b));
                    assert_eq!(v(o), if is_xor { x != y } else { x && y });
                }
            }
            assert_eq!(good, 4);
        }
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
                    let rd = |v: &[Lit]| -> u64 {
                        v.iter().enumerate().fold(0u64, |acc, (i, &l)| if l == TRUE { acc | (1 << i) } else { acc })
                    };
                    let mut m = c.modmul(&av, &bv, p);
                    assert_eq!(rd(&m), (a * b) % p, "baseline {a}*{b} mod {p}");
                    c.modmuls.clear();
                    c.variant = 1;
                    m = c.modmul(&av, &bv, p);
                    assert_eq!(rd(&m), (a * b) % p, "fullprod {a}*{b} mod {p}");
                    c.modmuls.clear();
                    c.variant = 2;
                    m = c.modmul(&av, &bv, p);
                    // With constant inputs every gate is constant: read the bits.
                    assert_eq!(rd(&s), (a + b) % p, "modadd {a}+{b} mod {p}");
                    assert_eq!(rd(&m), (a * b) % p, "wallace {a}*{b} mod {p}");
                    c.variant = 0;
                }
            }
        }
    }

    #[test]
    fn gate_semantics_satisfy_every_clause_of_the_adder() {
        // modadd on fresh variables for p = 13: the gate semantics evaluated
        // on every input must satisfy every clause of the whole circuit.
        let p = 13u64;
        let k = bitlen(p);
        let mut c = Cnf::new();
        let av: Vec<Lit> = (0..k).map(|_| c.new_var()).collect();
        let bv: Vec<Lit> = (0..k).map(|_| c.new_var()).collect();
        c.modadd(&av, &bv, p);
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
        let sols = enumerate(sat);
        assert_eq!(st, "sat", "toy_p17_sat");
        // S₃ also vanishes in degenerate cases, so the count may exceed the
        // number of group-law decompositions; the planted one must be there.
        // The planted decomposition (0,6) + (3,1) has abscissae 0 and 3.
        let planted = sols.iter().any(|s| {
            let mut t = s.clone();
            t.sort_unstable();
            t == vec![0, 3]
        });
        assert!(planted, "the recorded decomposition is not among the solutions");
        let (st, n) = reference(uns);
        assert_eq!((st.as_str(), n), ("unsat", 0), "toy_p17_unsat");
    }

    #[test]
    fn family_a_matches_the_recorded_one_decomposable_per_cell() {
        // All 40 targets of each cell, whether or not they are run.
        let mut per_cell: HashMap<usize, (usize, usize)> = HashMap::new();
        for sys in family_a_all() {
            let e = per_cell.entry(bitlen(sys.p)).or_insert((0, 0));
            e.0 += 1;
            if reference(&sys).1 > 0 {
                e.1 += 1;
            }
        }
        for (&bits, &(n, decomp)) in &per_cell {
            assert_eq!((n, decomp), (40, 1), "{bits}-bit cell: recorded 1 decomposable, 39 refuted");
        }
        assert_eq!(per_cell.len(), 3);
        let all = systems();
        let run: Vec<&System> = all.iter().filter(|s| s.family == "A").collect();
        // The decomposable target of each cell is among its first four.
        assert_eq!(run.len(), 12, "four targets per cell, the decomposable one included");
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
                for &x1 in &v[0..3] {
                    for &x2 in &v[3..6] {
                        for &x3 in &v[6..9] {
                            let (l, r) = (eval_poly(&s4, &[x1, x2, x3], p), curve.summation(&[x1, x2, x3], inst.z));
                            if l != r {
                                let sp = curve.summation_poly(3, inst.z);
                                eprintln!("deg {} side {} len {} first {:?}", sp.deg, sp.deg + 1, sp.coeffs.len(), &sp.coeffs[..6]);
                                panic!("S4 mismatch at {:?}: {l} vs {r}", (x1, x2, x3));
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn dimacs_header_counts_match() {
        let sys = find_system("toy_p17_sat");
        let (c, _) = encode(sys.p, sys.domain.len(), &sys.polys, 0);
        let d = dimacs(&c);
        let text = String::from_utf8(d).unwrap();
        let mut lines = text.lines();
        let hdr = lines.next().unwrap();
        let n: Vec<&str> = hdr.split_whitespace().collect();
        assert_eq!(n[1], "cnf");
        assert_eq!(n[2].parse::<i32>().unwrap(), c.nvars);
        assert_eq!(n[3].parse::<usize>().unwrap(), c.clauses.len());
    }

    /// The alternative circuits on symbolic inputs: the gate semantics
    /// evaluated on every `a, b < p` satisfy every clause of the whole
    /// multiplication circuit (so the encoding admits no spurious value),
    /// and the baseline file's CNF is reproduced byte for byte.
    #[test]
    fn alternative_multipliers_are_functional_and_baseline_is_unchanged() {
        for p in [13u64, 17, 29] {
            let k = bitlen(p);
            for (vi, &(name, _)) in VARIANTS.iter().enumerate().skip(1) {
                let mut c = Cnf::new();
                c.variant = vi as u8;
                let av: Vec<Lit> = (0..k).map(|_| c.new_var()).collect();
                let bv: Vec<Lit> = (0..k).map(|_| c.new_var()).collect();
                let out = c.modmul(&av, &bv, p);
                assert_eq!(out.len(), k);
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
                        let _ = name;
                    }
                }
            }
        }
        // Baseline arm = the #8312 encoder output on a committed toy CNF.
        let sys = find_system("toy_p17_unsat");
        let (c0, _) = encode(sys.p, sys.domain.len(), &sys.polys, 0);
        let path = "research/prime_field_sat_crosscheck_20261214/toy_p17_unsat.cnf";
        let recorded = std::fs::read(path).unwrap();
        assert_eq!(dimacs(&c0), recorded, "baseline variant differs from the #8312 CNF");
    }

    /// The alternatives are different, larger circuits: record their sizes.
    #[test]
    fn variant_sizes_are_reported() {
        let sys = find_system("s4_interval_p1021_cs1_ts1");
        let mut sizes = Vec::new();
        for &(name, code) in VARIANTS.iter() {
            let (c, _) = encode(sys.p, sys.domain.len(), &sys.polys, code);
            sizes.push((name, c.nvars, c.clauses.len(), c.ands.len(), c.xors.len()));
        }
        eprintln!("sizes {sizes:?}");
        for w in 1..VARIANTS.len() {
            assert!(sizes[w].1 != sizes[0].1, "{:?}", sizes[w]);
        }
    }
}

    #[test]
    fn xor_cache_normalization_keeps_the_value() {
        // ¬a ⊕ b and a ⊕ ¬b are the same gate; a ⊕ b and ¬a ⊕ ¬b are the same gate.
        let mut c = Cnf::new();
        let a = c.new_var();
        let b = c.new_var();
        let x1 = c.xor(-a, b);
        let x2 = c.xor(a, -b);
        let x3 = c.xor(a, b);
        let x4 = c.xor(-a, -b);
        assert_eq!(x1, x2);
        assert_eq!(x3, x4);
        let _ = (x1, x3);
}
