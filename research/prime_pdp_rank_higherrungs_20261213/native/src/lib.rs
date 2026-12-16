//! Algebraic counting oracles for the prime-field cube-root ECDLP lane.
//!
//! The mirror's counting oracle (`research/kaarelson_mirror_20261210/
//! engine_count.rs`) uses a DP over partial-sum points, with state space
//! `|G| ~ p`. This crate implements a different mechanism: expand the Semaev
//! `S3` equation as a quadratic in the next abscissa and solve it, chaining
//! through intermediate sums. For `m = 2` this is `O(B)` quadratic solves;
//! for `m = 3`, `O(B^2)`; no `p`-sized DP state is allocated.
//!
//! Everything is exact `u64`/`u128` arithmetic on toy prime fields. The DP and
//! brute-force references are included for cross-checks. The lexLeast walk and
//! an end-to-end prime-order toy recovery are included to exercise the oracle
//! in the actual engine structure.
//!
//! Toy tier only; no attack, speed, or asymptotic claim.

use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap};

pub type U = u64;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub struct Pt {
    pub x: U,
    pub y: U,
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: U,
    pub a: U,
    pub b: U,
}

pub fn m_add(a: U, b: U, p: U) -> U {
    ((a as u128 + b as u128) % p as u128) as U
}
fn m_sub(a: U, b: U, p: U) -> U {
    ((a as i128 - b as i128).rem_euclid(p as i128)) as U
}
pub fn m_mul(a: U, b: U, p: U) -> U {
    ((a as u128 * b as u128) % p as u128) as U
}
fn m_neg(a: U, p: U) -> U {
    m_sub(0, a, p)
}

pub fn powmod(base: U, exp: U, p: U) -> U {
    let mut r = 1u64 % p;
    let mut b = base % p;
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 {
            r = m_mul(r, b, p);
        }
        b = m_mul(b, b, p);
        e >>= 1;
    }
    r
}

pub fn modinv(a: U, p: U) -> Option<U> {
    if a % p == 0 {
        return None;
    }
    let (mut old_r, mut r) = (a as i128, p as i128);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        let t = old_r - q * r;
        old_r = r;
        r = t;
        let t2 = old_s - q * s;
        old_s = s;
        s = t2;
    }
    if old_r != 1 {
        return None;
    }
    Some(old_s.rem_euclid(p as i128) as U)
}

pub fn legendre(a: U, p: U) -> i64 {
    if a % p == 0 {
        return 0;
    }
    if powmod(a, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli–Shanks square roots, sorted ascending. Empty if non-residue.
pub fn sqrt_mod(r: U, p: U) -> Vec<U> {
    if p == 2 {
        return vec![r % 2];
    }
    let r = r % p;
    if r == 0 {
        return vec![0];
    }
    if legendre(r, p) != 1 {
        return vec![];
    }
    if p % 4 == 3 {
        let x = powmod(r, (p + 1) / 4, p);
        return if x == 0 {
            vec![0]
        } else {
            vec![x.min(p - x), x.max(p - x)]
        };
    }
    // Factor p - 1 = q * 2^s, q odd.
    let mut q = p - 1;
    let mut s = 0u32;
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    // Find a non-residue z.
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut c = powmod(z, q, p);
    let mut x = powmod(r, (q + 1) / 2, p);
    let mut t = powmod(r, q, p);
    let mut m = s;
    while t != 1 {
        // Find least i with t^(2^i) = 1.
        let mut i = 0u32;
        let mut tt = t;
        while tt != 1 {
            tt = m_mul(tt, tt, p);
            i += 1;
            if i >= m {
                return vec![]; // should not happen for a residue
            }
        }
        let b = powmod(c, 1u64 << (m - i - 1), p);
        x = m_mul(x, b, p);
        t = m_mul(t, m_mul(b, b, p), p);
        c = m_mul(b, b, p);
        m = i;
    }
    vec![x.min(p - x), x.max(p - x)]
}

impl Curve {
    pub fn new(p: U, a: i64, b: i64) -> Self {
        Self {
            p,
            a: ((a % p as i64) + p as i64) as U % p,
            b: ((b % p as i64) + p as i64) as U % p,
        }
    }
    pub fn on_curve(&self, pt: Pt) -> bool {
        let lhs = m_mul(pt.y, pt.y, self.p);
        let rhs = m_add(
            m_add(
                m_mul(m_mul(pt.x, pt.x, self.p), pt.x, self.p),
                m_mul(self.a, pt.x, self.p),
                self.p,
            ),
            self.b,
            self.p,
        );
        lhs == rhs
    }
    pub fn add(&self, p1: Option<Pt>, p2: Option<Pt>) -> Option<Pt> {
        match (p1, p2) {
            (None, q) | (q, None) => q,
            (Some(u), Some(v)) => {
                if u.x == v.x {
                    if m_add(u.y, v.y, self.p) == 0 {
                        return None;
                    }
                    if u.y == 0 {
                        return None;
                    }
                    let num = m_add(m_mul(3, m_mul(u.x, u.x, self.p), self.p), self.a, self.p);
                    let den = m_mul(2, u.y, self.p);
                    let lam = m_mul(num, modinv(den, self.p)?, self.p);
                    let x3 = m_sub(m_mul(lam, lam, self.p), m_add(u.x, v.x, self.p), self.p);
                    let y3 = m_sub(m_mul(lam, m_sub(u.x, x3, self.p), self.p), u.y, self.p);
                    Some(Pt { x: x3, y: y3 })
                } else {
                    let lam = m_mul(
                        m_sub(v.y, u.y, self.p),
                        modinv(m_sub(v.x, u.x, self.p), self.p)?,
                        self.p,
                    );
                    let x3 = m_sub(m_mul(lam, lam, self.p), m_add(u.x, v.x, self.p), self.p);
                    let y3 = m_sub(m_mul(lam, m_sub(u.x, x3, self.p), self.p), u.y, self.p);
                    Some(Pt { x: x3, y: y3 })
                }
            }
        }
    }
    pub fn mul(&self, mut k: U, pt: Option<Pt>) -> Option<Pt> {
        let mut res = None;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        res
    }
    pub fn neg(&self, pt: Option<Pt>) -> Option<Pt> {
        pt.map(|p| Pt {
            x: p.x,
            y: m_neg(p.y, self.p),
        })
    }
    pub fn points_with_x(&self, x: U) -> Vec<Pt> {
        let rhs = m_add(
            m_add(
                m_mul(m_mul(x, x, self.p), x, self.p),
                m_mul(self.a, x, self.p),
                self.p,
            ),
            self.b,
            self.p,
        );
        sqrt_mod(rhs, self.p)
            .into_iter()
            .map(|y| Pt { x, y })
            .collect()
    }
    pub fn order_by_enumeration(&self) -> U {
        let mut n = 1u64; // infinity
        for x in 0..self.p {
            n += self.points_with_x(x).len() as u64;
        }
        n
    }
}

/// Factor base: all affine points with `x < B`, where `B` is least with
/// `B^m >= p`. Both ordinate signs are retained.
pub fn factor_base(curve: &Curve, m: usize) -> (U, Vec<Pt>) {
    let mut b = 1u64;
    loop {
        let mut pw = 1u128;
        for _ in 0..m {
            pw = pw.saturating_mul(b as u128);
        }
        if pw >= curve.p as u128 {
            break;
        }
        b += 1;
    }
    let mut f = Vec::new();
    for x in 0..b {
        f.extend(curve.points_with_x(x));
    }
    (b, f)
}

pub fn sign_bit(p: U, y: U) -> bool {
    (p - 1) / 2 < y
}

/// Per-level box under a prefix of the tuple encoding. The encoding of one
/// point is `ell` big-endian x bits followed by the sign bit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BoxSpec {
    pub lo: U,
    pub hi: U, // exclusive
    pub sign: Option<bool>,
}

pub fn boxes_for_prefix(m: usize, ell: usize, b: U, prefix: &[bool]) -> Vec<BoxSpec> {
    let mut out = Vec::with_capacity(m);
    for i in 0..m {
        let start = i * (ell + 1);
        let mut value = 0u64;
        let mut fixed = 0usize;
        for j in 0..ell {
            if start + j < prefix.len() {
                value = (value << 1) | (prefix[start + j] as u64);
                fixed += 1;
            } else {
                break;
            }
        }
        let rem = ell - fixed;
        let lo = value << rem;
        let hi = ((value + 1) << rem).min(b);
        let sign = if start + ell < prefix.len() {
            Some(prefix[start + ell])
        } else {
            None
        };
        out.push(BoxSpec { lo, hi, sign });
    }
    out
}

#[derive(Default, Clone, Debug, PartialEq, Eq)]
pub struct Stats {
    pub quadratic_solves: u64,
    pub roots_seen: u64,
    pub group_adds: u64,
    pub dp_transitions: u64,
    pub tuples_enumerated: u64,
    pub oracle_calls: u64,
    pub cache_hits: u64,
    pub table_lookups: u64,
}

impl Stats {
    pub fn add(&mut self, o: &Stats) {
        self.quadratic_solves += o.quadratic_solves;
        self.roots_seen += o.roots_seen;
        self.group_adds += o.group_adds;
        self.dp_transitions += o.dp_transitions;
        self.tuples_enumerated += o.tuples_enumerated;
        self.oracle_calls += o.oracle_calls;
        self.cache_hits += o.cache_hits;
        self.table_lookups += o.table_lookups;
    }
}

/// The Semaev S3 equation for `y^2 = x^3 + a x + b`, viewed as a quadratic in
/// the free abscissa `z`:
///
/// `S3(x, z, t) = (x z + x t + z t - a)^2 - 4 (x z t + b)(x + z + t)`.
///
/// With `s = x + t`, `c = x t`, `a0 = c - a`, the coefficients of
/// `A z^2 + B z + C` are
/// `A = s^2 - 4c`, `B = 2 s a0 - 4(c s + b)`, `C = a0^2 - 4 b s`.
pub fn s3_quadratic(curve: &Curve, x: U, t: U) -> (U, U, U) {
    let p = curve.p;
    let s = m_add(x, t, p);
    let c = m_mul(x, t, p);
    let a0 = m_sub(c, curve.a, p);
    let aa = m_sub(m_mul(s, s, p), m_mul(4, c, p), p);
    let bb = m_sub(
        m_mul(2, m_mul(s, a0, p), p),
        m_mul(4, m_add(m_mul(c, s, p), curve.b, p), p),
        p,
    );
    let cc = m_sub(m_mul(a0, a0, p), m_mul(4, m_mul(curve.b, s, p), p), p);
    (aa, bb, cc)
}

pub fn s3_value(curve: &Curve, x: U, z: U, t: U) -> U {
    let p = curve.p;
    let e = m_add(m_add(m_mul(x, z, p), m_mul(x, t, p), p), m_mul(z, t, p), p);
    let e = m_sub(e, curve.a, p);
    let lhs = m_mul(e, e, p);
    let rhs = m_mul(
        4,
        m_mul(
            m_add(m_mul(m_mul(x, z, p), t, p), curve.b, p),
            m_add(m_add(x, z, p), t, p),
            p,
        ),
        p,
    );
    m_sub(lhs, rhs, p)
}

/// Solve `A z^2 + B z + C = 0` over F_p, returning distinct roots.
pub fn solve_quadratic(curve: &Curve, a: U, b: U, c: U) -> Vec<U> {
    let p = curve.p;
    if a == 0 {
        if b == 0 {
            if c == 0 {
                // The identically-zero degenerate quadratic: every field
                // element is a root. Toy fields only; callers still apply
                // their box and exact group-law filters.
                return (0..p).collect();
            }
            return vec![];
        }
        return vec![m_mul(m_neg(c, p), modinv(b, p).unwrap(), p)];
    }
    let disc = m_sub(m_mul(b, b, p), m_mul(4, m_mul(a, c, p), p), p);
    let roots = sqrt_mod(disc, p);
    let inv2a = modinv(m_mul(2, a, p), p).unwrap();
    let mut out = Vec::new();
    for r in roots {
        out.push(m_mul(m_add(m_neg(b, p), r, p), inv2a, p));
        if r != 0 {
            out.push(m_mul(m_sub(m_neg(b, p), r, p), inv2a, p));
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Engine context: curve, factor-base bound, and points grouped by abscissa.
pub struct Engine {
    pub curve: Curve,
    pub b: U,
    pub ell: usize,
    pub by_x: Vec<Vec<Pt>>,
    root_cache: RefCell<HashMap<(U, U), Vec<U>>>,
}

impl Engine {
    pub fn new(curve: Curve, m: usize) -> Self {
        let (b, _) = factor_base(&curve, m);
        Self::with_b(curve, b)
    }

    /// Engine with an explicitly enlarged factor-base bound (used by the
    /// end-to-end fixture when the minimal-coverage box is too small).
    pub fn with_b(curve: Curve, b: U) -> Self {
        let b = b.min(curve.p); // canonical field representatives only
        let ell = std::cmp::max(1, 64 - b.leading_zeros() as usize); // mirror Nat.size B
        let mut by_x = vec![Vec::new(); b as usize];
        for x in 0..b {
            by_x[x as usize] = curve.points_with_x(x);
        }
        Self {
            curve,
            b,
            ell,
            by_x,
            root_cache: RefCell::new(HashMap::new()),
        }
    }

    fn points_in(&self, spec: &BoxSpec) -> Vec<Pt> {
        let mut out = Vec::new();
        for x in spec.lo..spec.hi.min(self.b) {
            for &pt in &self.by_x[x as usize] {
                if spec
                    .sign
                    .map_or(true, |s| sign_bit(self.curve.p, pt.y) == s)
                {
                    out.push(pt);
                }
            }
        }
        out
    }

    /// Content-addressed quadratic roots. Cache hits are counted separately
    /// from fresh solves; the returned roots are identical either way.
    fn solve_cached(&self, x: U, t: U, st: &mut Stats) -> Vec<U> {
        let key = (x, t);
        if let Some(v) = self.root_cache.borrow().get(&key) {
            st.cache_hits += 1;
            st.roots_seen += v.len() as u64;
            return v.clone();
        }
        let (a, b, c) = s3_quadratic(&self.curve, x, t);
        let roots = solve_quadratic(&self.curve, a, b, c);
        st.quadratic_solves += 1;
        st.roots_seen += roots.len() as u64;
        self.root_cache.borrow_mut().insert(key, roots.clone());
        roots
    }

    /// Algebraic m=2 count: one quadratic per admissible x1, then exact group
    /// verification of every sign pair.
    pub fn count_m2_semaev(&self, r: Pt, prefix: &[bool]) -> (u64, Stats) {
        let mut st = Stats {
            oracle_calls: 1,
            ..Default::default()
        };
        let boxes = boxes_for_prefix(2, self.ell, self.b, prefix);
        let mut count = 0u64;
        for x1 in boxes[0].lo..boxes[0].hi.min(self.b) {
            let roots = self.solve_cached(x1, r.x, &mut st);
            for x2 in roots {
                if x2 == x1 || x2 < boxes[1].lo || x2 >= boxes[1].hi.min(self.b) {
                    continue;
                }
                for &p1 in &self.by_x[x1 as usize] {
                    if boxes[0]
                        .sign
                        .map_or(false, |s| sign_bit(self.curve.p, p1.y) != s)
                    {
                        continue;
                    }
                    for &p2 in &self.by_x[x2 as usize] {
                        if boxes[1]
                            .sign
                            .map_or(false, |s| sign_bit(self.curve.p, p2.y) != s)
                        {
                            continue;
                        }
                        st.group_adds += 1;
                        if self.curve.add(Some(p1), Some(p2)) == Some(r) {
                            count += 1;
                        }
                    }
                }
            }
        }
        (count, st)
    }

    /// Algebraic m=3 count: chain S3(x1,x2,xS) and S3(xS,x3,xR), with exact
    /// group verification. The intermediate xS is not box-constrained.
    pub fn count_m3_semaev(&self, r: Pt, prefix: &[bool]) -> (u64, Stats) {
        let mut st = Stats {
            oracle_calls: 1,
            ..Default::default()
        };
        let boxes = boxes_for_prefix(3, self.ell, self.b, prefix);
        let mut count = 0u64;
        for x1 in boxes[0].lo..boxes[0].hi.min(self.b) {
            for x2 in boxes[1].lo..boxes[1].hi.min(self.b) {
                if x1 == x2 {
                    continue; // first partial addition would be non-generic
                }
                let roots_s = self.solve_cached(x1, x2, &mut st);
                // Cache the second quadratic's roots per intermediate xS.
                let mut second: HashMap<U, Vec<U>> = HashMap::new();
                for &xs in &roots_s {
                    let roots3 = self.solve_cached(xs, r.x, &mut st);
                    second.insert(xs, roots3);
                }
                for &p1 in &self.by_x[x1 as usize] {
                    if boxes[0]
                        .sign
                        .map_or(false, |s| sign_bit(self.curve.p, p1.y) != s)
                    {
                        continue;
                    }
                    for &p2 in &self.by_x[x2 as usize] {
                        if boxes[1]
                            .sign
                            .map_or(false, |s| sign_bit(self.curve.p, p2.y) != s)
                        {
                            continue;
                        }
                        st.group_adds += 1;
                        let Some(s) = self.curve.add(Some(p1), Some(p2)) else {
                            continue;
                        };
                        if !second.contains_key(&s.x) {
                            continue;
                        }
                        for &x3 in &second[&s.x] {
                            if x3 < boxes[2].lo || x3 >= boxes[2].hi.min(self.b) || x3 == s.x {
                                continue;
                            }
                            for &p3 in &self.by_x[x3 as usize] {
                                if boxes[2]
                                    .sign
                                    .map_or(false, |sg| sign_bit(self.curve.p, p3.y) != sg)
                                {
                                    continue;
                                }
                                st.group_adds += 1;
                                if self.curve.add(Some(s), Some(p3)) == Some(r) {
                                    count += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        (count, st)
    }

    /// General-m algebraic chain count. Enumerate the first m−1 abscissae;
    /// each intermediate sum abscissa is obtained by an S3 quadratic, and the
    /// final point is obtained by the S3 quadratic against the target. Exact
    /// signed group verification enforces genericity and removes extraneous
    /// S3 roots. This is `O(B^(m−1))` candidate chains with branching, not a
    /// subexponential engine.
    pub fn count_general_semaev(&self, r: Pt, m: usize, prefix: &[bool]) -> (u64, Stats) {
        let boxes = boxes_for_prefix(m, self.ell, self.b, prefix);
        self.count_general_boxes(r, m, &boxes)
    }

    /// The same algebraic chain with arbitrary per-level abscissa intervals
    /// (used for shifted factor-base boxes).
    pub fn count_general_boxes(&self, r: Pt, m: usize, boxes: &[BoxSpec]) -> (u64, Stats) {
        assert!(m >= 2, "m must be at least 2");
        let mut st = Stats {
            oracle_calls: 1,
            ..Default::default()
        };
        let mut count = 0u64;
        let mut chosen = Vec::with_capacity(m);
        let mut intermediates = Vec::with_capacity(m.saturating_sub(2));
        for x1 in boxes[0].lo..boxes[0].hi.min(self.b) {
            chosen.push(x1);
            self.chain_rec(
                r,
                m,
                boxes,
                1,
                x1,
                &mut chosen,
                &mut intermediates,
                &mut st,
                &mut count,
            );
            chosen.pop();
        }
        (count, st)
    }

    fn chain_rec(
        &self,
        r: Pt,
        m: usize,
        boxes: &[BoxSpec],
        level: usize,
        x_prev: U,
        chosen: &mut Vec<U>,
        intermediates: &mut Vec<U>,
        st: &mut Stats,
        count: &mut u64,
    ) {
        if level == m - 1 {
            // Final S3(x_partial, x_last, xR): solve for x_last.
            let roots = self.solve_cached(x_prev, r.x, st);
            for x in roots {
                if x < boxes[level].lo || x >= boxes[level].hi.min(self.b) {
                    continue;
                }
                chosen.push(x);
                self.verify_chain_tuple(r, chosen, intermediates, boxes, st, count);
                chosen.pop();
            }
            return;
        }
        // Intermediate S3(x_partial, x_level, x_new_partial).
        for x in boxes[level].lo..boxes[level].hi.min(self.b) {
            let roots = self.solve_cached(x_prev, x, st);
            for x_new in roots {
                chosen.push(x);
                intermediates.push(x_new);
                self.chain_rec(
                    r,
                    m,
                    boxes,
                    level + 1,
                    x_new,
                    chosen,
                    intermediates,
                    st,
                    count,
                );
                intermediates.pop();
                chosen.pop();
            }
        }
    }

    fn verify_chain_tuple(
        &self,
        r: Pt,
        xs: &[U],
        intermediates: &[U],
        boxes: &[BoxSpec],
        st: &mut Stats,
        count: &mut u64,
    ) {
        let mut variants: Vec<Vec<Pt>> = Vec::with_capacity(xs.len());
        for (i, &x) in xs.iter().enumerate() {
            let mut v = Vec::new();
            for &p in &self.by_x[x as usize] {
                if boxes[i]
                    .sign
                    .map_or(true, |s| sign_bit(self.curve.p, p.y) == s)
                {
                    v.push(p);
                }
            }
            if v.is_empty() {
                return;
            }
            variants.push(v);
        }
        let mut indices = vec![0usize; xs.len()];
        loop {
            st.tuples_enumerated += 1;
            let mut sum: Option<Pt> = None;
            let mut ok = true;
            for (i, v) in variants.iter().enumerate() {
                let p = v[indices[i]];
                if i > 0 {
                    let Some(s) = sum else {
                        ok = false;
                        break;
                    };
                    if s.x == p.x {
                        ok = false;
                        break;
                    }
                }
                st.group_adds += 1;
                sum = self.curve.add(sum, Some(p));
                if sum.is_none() && i + 1 < xs.len() {
                    ok = false;
                    break;
                }
                // The branch's intermediate root must be the actual signed
                // partial sum's abscissa; otherwise this tuple is counted
                // again under another branch.
                if i >= 1 && i + 1 < xs.len() {
                    if let Some(s) = sum {
                        if s.x != intermediates[i - 1] {
                            ok = false;
                            break;
                        }
                    }
                }
            }
            if ok && sum == Some(r) {
                *count += 1;
            }
            // odometer over the sign variants
            let mut pos = xs.len();
            loop {
                if pos == 0 {
                    return;
                }
                pos -= 1;
                indices[pos] += 1;
                if indices[pos] < variants[pos].len() {
                    break;
                }
                indices[pos] = 0;
            }
        }
    }

    /// First-hit relation finding with the algebraic chain. Stops at the
    /// first exactly verified generic tuple instead of enumerating all
    /// relations. This is the operation counted in the matched PDP panels.
    pub fn find_first_general(&self, r: Pt, m: usize, prefix: &[bool]) -> (Option<Vec<Pt>>, Stats) {
        let boxes = boxes_for_prefix(m, self.ell, self.b, prefix);
        self.find_first_boxes(r, m, &boxes)
    }

    /// First-hit search with arbitrary per-level intervals, including the
    /// non-wrapping pieces of a shifted box.
    pub fn find_first_boxes(&self, r: Pt, m: usize, boxes: &[BoxSpec]) -> (Option<Vec<Pt>>, Stats) {
        assert!(m >= 2);
        let mut st = Stats {
            oracle_calls: 1,
            ..Default::default()
        };
        let mut chosen = Vec::with_capacity(m);
        let mut intermediates = Vec::with_capacity(m.saturating_sub(2));
        let mut found = None;
        for x1 in boxes[0].lo..boxes[0].hi.min(self.b) {
            chosen.push(x1);
            if self.chain_rec_first(
                r,
                m,
                &boxes,
                1,
                x1,
                &mut chosen,
                &mut intermediates,
                &mut st,
                &mut found,
            ) {
                chosen.pop();
                break;
            }
            chosen.pop();
        }
        (found, st)
    }

    fn chain_rec_first(
        &self,
        r: Pt,
        m: usize,
        boxes: &[BoxSpec],
        level: usize,
        x_prev: U,
        chosen: &mut Vec<U>,
        intermediates: &mut Vec<U>,
        st: &mut Stats,
        found: &mut Option<Vec<Pt>>,
    ) -> bool {
        if found.is_some() {
            return true;
        }
        if level == m - 1 {
            let roots = self.solve_cached(x_prev, r.x, st);
            for x in roots {
                if x < boxes[level].lo || x >= boxes[level].hi.min(self.b) {
                    continue;
                }
                chosen.push(x);
                if let Some(pts) = self.verify_chain_first(r, chosen, intermediates, boxes, st) {
                    *found = Some(pts);
                    return true;
                }
                chosen.pop();
            }
            return false;
        }
        for x in boxes[level].lo..boxes[level].hi.min(self.b) {
            let roots = self.solve_cached(x_prev, x, st);
            for x_new in roots {
                chosen.push(x);
                intermediates.push(x_new);
                if self.chain_rec_first(
                    r,
                    m,
                    boxes,
                    level + 1,
                    x_new,
                    chosen,
                    intermediates,
                    st,
                    found,
                ) {
                    return true;
                }
                intermediates.pop();
                chosen.pop();
            }
        }
        false
    }

    fn verify_chain_first(
        &self,
        r: Pt,
        xs: &[U],
        intermediates: &[U],
        boxes: &[BoxSpec],
        st: &mut Stats,
    ) -> Option<Vec<Pt>> {
        let mut variants: Vec<Vec<Pt>> = Vec::with_capacity(xs.len());
        for (i, &x) in xs.iter().enumerate() {
            let mut v = Vec::new();
            for &p in &self.by_x[x as usize] {
                if boxes[i]
                    .sign
                    .map_or(true, |s| sign_bit(self.curve.p, p.y) == s)
                {
                    v.push(p);
                }
            }
            if v.is_empty() {
                return None;
            }
            variants.push(v);
        }
        let mut indices = vec![0usize; xs.len()];
        loop {
            st.tuples_enumerated += 1;
            let mut sum: Option<Pt> = None;
            let mut ok = true;
            for (i, v) in variants.iter().enumerate() {
                let p = v[indices[i]];
                if i > 0 {
                    let Some(s) = sum else {
                        ok = false;
                        break;
                    };
                    if s.x == p.x {
                        ok = false;
                        break;
                    }
                }
                st.group_adds += 1;
                sum = self.curve.add(sum, Some(p));
                if sum.is_none() && i + 1 < xs.len() {
                    ok = false;
                    break;
                }
                if i >= 1 && i + 1 < xs.len() {
                    if let Some(s) = sum {
                        if s.x != intermediates[i - 1] {
                            ok = false;
                            break;
                        }
                    }
                }
            }
            if ok && sum == Some(r) {
                return Some(
                    variants
                        .iter()
                        .enumerate()
                        .map(|(i, v)| v[indices[i]])
                        .collect(),
                );
            }
            let mut pos = xs.len();
            loop {
                if pos == 0 {
                    return None;
                }
                pos -= 1;
                indices[pos] += 1;
                if indices[pos] < variants[pos].len() {
                    break;
                }
                indices[pos] = 0;
            }
        }
    }

    /// First-hit search over per-level **unions** of intervals. Every
    /// assignment of an interval to each coordinate is searched, so mixed
    /// wrapped-box decompositions are included.
    pub fn find_first_union(
        &self,
        r: Pt,
        m: usize,
        intervals: &[Vec<BoxSpec>],
    ) -> (Option<Vec<Pt>>, Stats) {
        assert_eq!(intervals.len(), m);
        let mut total = Stats::default();
        let mut assignment = vec![0usize; m];
        loop {
            let boxes: Vec<BoxSpec> = (0..m).map(|i| intervals[i][assignment[i]]).collect();
            let (ans, st) = self.find_first_boxes(r, m, &boxes);
            total.add(&st);
            if ans.is_some() {
                return (ans, total);
            }
            let mut pos = m;
            loop {
                if pos == 0 {
                    return (None, total);
                }
                pos -= 1;
                assignment[pos] += 1;
                if assignment[pos] < intervals[pos].len() {
                    break;
                }
                assignment[pos] = 0;
            }
        }
    }

    /// Reference DP over partial sums (the mirror's engine_count mechanism).
    pub fn count_dp(&self, r: Pt, m: usize, prefix: &[bool]) -> (u64, Stats) {
        let mut st = Stats {
            oracle_calls: 1,
            ..Default::default()
        };
        let boxes = boxes_for_prefix(m, self.ell, self.b, prefix);
        let levels: Vec<Vec<Pt>> = boxes.iter().map(|b| self.points_in(b)).collect();
        if levels.iter().any(|v| v.is_empty()) {
            return (0, st);
        }
        let mut states: HashMap<Pt, u64> = HashMap::new();
        for &p in &levels[0] {
            *states.entry(p).or_insert(0) += 1;
        }
        for level in 1..m {
            if level == m - 1 {
                let mut count = 0u64;
                for (s, &mult) in &states {
                    for &p in &levels[level] {
                        st.dp_transitions += 1;
                        if s.x == p.x {
                            continue;
                        }
                        st.group_adds += 1;
                        if self.curve.add(Some(*s), Some(p)) == Some(r) {
                            count += mult;
                        }
                    }
                }
                return (count, st);
            }
            let mut next: HashMap<Pt, u64> = HashMap::new();
            for (s, &mult) in &states {
                for &p in &levels[level] {
                    st.dp_transitions += 1;
                    if s.x == p.x {
                        continue;
                    }
                    st.group_adds += 1;
                    if let Some(t) = self.curve.add(Some(*s), Some(p)) {
                        *next.entry(t).or_insert(0) += mult;
                    }
                }
            }
            states = next;
        }
        (0, st)
    }

    /// Independent brute-force reference over the constrained boxes.
    pub fn count_brute(&self, r: Pt, m: usize, prefix: &[bool]) -> (u64, Stats) {
        let mut st = Stats {
            oracle_calls: 1,
            ..Default::default()
        };
        let boxes = boxes_for_prefix(m, self.ell, self.b, prefix);
        let levels: Vec<Vec<Pt>> = boxes.iter().map(|b| self.points_in(b)).collect();
        let mut count = 0u64;
        let mut current = Vec::with_capacity(m);
        fn rec(
            engine: &Engine,
            levels: &[Vec<Pt>],
            r: Pt,
            level: usize,
            sum: Option<Pt>,
            current: &mut Vec<Pt>,
            count: &mut u64,
            st: &mut Stats,
        ) {
            if level == levels.len() {
                st.tuples_enumerated += 1;
                if sum == Some(r) {
                    *count += 1;
                }
                return;
            }
            for &p in &levels[level] {
                if level > 0 {
                    let Some(s) = sum else { continue };
                    if s.x == p.x {
                        continue;
                    }
                }
                let next = if level == 0 {
                    Some(p)
                } else {
                    engine.curve.add(sum, Some(p))
                };
                current.push(p);
                rec(engine, levels, r, level + 1, next, current, count, st);
                current.pop();
            }
        }
        rec(self, &levels, r, 0, None, &mut current, &mut count, &mut st);
        (count, st)
    }

    /// The reference tuple encoding: `ell` big-endian x bits, then the sign
    /// bit, for each point in order.
    pub fn encode_tuple(&self, pts: &[Pt]) -> String {
        let mut out = String::new();
        for p in pts {
            for j in (0..self.ell).rev() {
                out.push(if (p.x >> j) & 1 == 1 { '1' } else { '0' });
            }
            out.push(if sign_bit(self.curve.p, p.y) {
                '1'
            } else {
                '0'
            });
        }
        out
    }

    /// Count-guided greedy walk for **any** decomposition (not lexLeast).
    /// Both extensions are queried; the one with more completions is chosen.
    /// This changes search order only; the decoded tuple is still verified.
    pub fn find_any_greedy(&self, r: Pt, m: usize) -> (Option<(String, Vec<Pt>)>, Stats) {
        let mut total = Stats::default();
        let mut prefix = Vec::new();
        let n = m * (self.ell + 1);
        for _ in 0..n {
            let mut counts = [0u64; 2];
            for (i, bit) in [false, true].into_iter().enumerate() {
                prefix.push(bit);
                let (count, st) = self.count_general_semaev(r, m, &prefix);
                total.add(&st);
                counts[i] = count;
                prefix.pop();
            }
            let choice = match (counts[0], counts[1]) {
                (0, 0) => return (None, total),
                (a, b) if b > a => true,
                _ => false,
            };
            prefix.push(choice);
        }
        let s: String = prefix.iter().map(|&b| if b { '1' } else { '0' }).collect();
        let pts = self.decode_complete(r, m, &prefix);
        (pts.map(|p| (s, p)), total)
    }

    /// Decode a complete prefix into a point tuple and verify genericity and
    /// the target sum.
    pub fn decode_complete(&self, r: Pt, m: usize, prefix: &[bool]) -> Option<Vec<Pt>> {
        if prefix.len() != m * (self.ell + 1) {
            return None;
        }
        let boxes = boxes_for_prefix(m, self.ell, self.b, prefix);
        let mut pts = Vec::with_capacity(m);
        for b in boxes {
            let v = self.points_in(&b);
            if v.len() != 1 {
                return None;
            }
            pts.push(v[0]);
        }
        let mut sum: Option<Pt> = None;
        for (i, &p) in pts.iter().enumerate() {
            if i > 0 {
                let s = sum?;
                if s.x == p.x {
                    return None;
                }
            }
            sum = self.curve.add(sum, Some(p));
        }
        if sum == Some(r) {
            Some(pts)
        } else {
            None
        }
    }

    /// The lexLeast walk. `oracle` is `semaev` (m=2/3), `dp`, or `brute`.
    pub fn lexleast(&self, r: Pt, m: usize, oracle: &str) -> (Option<(String, Vec<Pt>)>, Stats) {
        let mut total = Stats::default();
        let mut prefix = Vec::new();
        let n = m * (self.ell + 1);
        for _ in 0..n {
            let mut chosen = None;
            for bit in [false, true] {
                prefix.push(bit);
                let (count, st) = match oracle {
                    "semaev" if m >= 2 => self.count_general_semaev(r, m, &prefix),
                    "dp" => self.count_dp(r, m, &prefix),
                    "brute" => self.count_brute(r, m, &prefix),
                    _ => panic!("unsupported oracle selection: {}", oracle),
                };
                total.add(&st);
                if count > 0 {
                    chosen = Some(bit);
                    break;
                }
                prefix.pop();
            }
            match chosen {
                Some(_bit) => {} // the successful extension is already in prefix
                None => return (None, total),
            }
        }
        let s: String = prefix.iter().map(|&b| if b { '1' } else { '0' }).collect();
        let pts = self.decode_complete(r, m, &prefix);
        (pts.map(|p| (s, p)), total)
    }
}

/// Deterministic splitmix64 stream for fixtures.
pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// Direct table discrete log in the cyclic group generated by `g` of order `n`.
/// This is an independent control, not the recovery path.
pub fn dlog_direct_table(curve: &Curve, g: Pt, q: Pt, n: U) -> Option<U> {
    let mut table = HashMap::new();
    let mut cur = None;
    for j in 0..n {
        table.insert(cur, j);
        cur = curve.add(cur, Some(g));
    }
    // For toy groups a direct table is clearer and still exact.
    table.get(&Some(q)).copied()
}

/// Solve a linear system over F_n by Gaussian elimination, returning the
/// echelon rows and rank. Each row has `cols + 1` entries (rhs appended).
pub fn echelon(rows: &mut Vec<Vec<U>>, cols: usize, n: U) -> usize {
    let mut rank = 0;
    for col in 0..cols {
        let mut pivot = None;
        for i in rank..rows.len() {
            if rows[i][col] % n != 0 {
                pivot = Some(i);
                break;
            }
        }
        let Some(pi) = pivot else { continue };
        rows.swap(rank, pi);
        let inv = modinv(rows[rank][col], n).unwrap();
        for j in col..=cols {
            rows[rank][j] = m_mul(rows[rank][j], inv, n);
        }
        for i in 0..rows.len() {
            if i == rank {
                continue;
            }
            let factor = rows[i][col];
            if factor == 0 {
                continue;
            }
            for j in col..=cols {
                rows[i][j] = m_sub(rows[i][j], m_mul(factor, rows[rank][j], n), n);
            }
        }
        rank += 1;
    }
    rank
}

/// Find a prime-order curve over F_p by scanning small coefficients. Returns
/// (curve, order, generator). Toy helper for the end-to-end fixture.
pub fn prime_order_curve(p: U) -> Option<(Curve, U, Pt)> {
    for a in 0..12i64 {
        for b in 1..12i64 {
            let c = Curve::new(p, a, b);
            if (4 * a * a * a + 27 * b * b) % p as i64 == 0 {
                continue;
            }
            let n = c.order_by_enumeration();
            // Anomalous curves (n = p) are a separately weak class and are
            // excluded from this general-prime-order fixture.
            if n == p || n < 3 || !is_prime(n) {
                continue;
            }
            for x in 0..p {
                if let Some(g) = c.points_with_x(x).into_iter().next() {
                    return Some((c, n, g));
                }
            }
        }
    }
    None
}

/// Largest prime-order subgroup and a generator, by exact toy enumeration.
/// This lets the rank control use the same curves as the batch panel.
pub fn prime_subgroup(curve: &Curve) -> Option<(U, Pt)> {
    let n_all = curve.order_by_enumeration();
    let mut rest = n_all;
    let mut best = 1u64;
    let mut d = 2u64;
    while d * d <= rest {
        while rest % d == 0 {
            best = d;
            rest /= d;
        }
        d += 1;
    }
    if rest > 1 {
        best = rest;
    }
    if best < 2 || !is_prime(best) {
        return None;
    }
    for x in 0..curve.p {
        for p in curve.points_with_x(x) {
            let g = curve.mul(n_all / best, Some(p));
            if g.is_some() && curve.mul(best, g).is_none() {
                return Some((best, g.unwrap()));
            }
        }
    }
    None
}

pub fn is_prime(n: U) -> bool {
    if n < 2 {
        return false;
    }
    if n % 2 == 0 {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}

/// End-to-end toy recovery using the lexLeast engine for anchors and target.
/// Factor-base logarithms are recovered from the full-rank relation system;
/// a direct table is computed only as an independent control and is never used
/// for the recovery. The target is accepted by its coordinates inside the
/// recovery path; the known scalar is used only for the final fixture check.
pub fn solve_toy(curve: &Curve, g: Pt, n: U, m: usize, seed: u64) -> (bool, String) {
    let reference = Engine::new(*curve, m);
    // The minimal-coverage box can be too small to produce a full-rank anchor
    // system on tiny curves; the fixture uses a doubled box for m=2/3 and a
    // six-times box for m>=6, recorded explicitly.
    let multiplier = if m >= 6 { 6 } else { 2 };
    let engine = Engine::with_b(*curve, multiplier * reference.b);
    let mut f = Vec::new();
    for x in 0..engine.b {
        f.extend(engine.by_x[x as usize].clone());
    }
    if f.is_empty() {
        return (false, "empty factor base".into());
    }
    // Independent control only: these values are compared with the recovered
    // relation-system logarithms, never consumed by the target calculation.
    let mut control_logs = Vec::new();
    for &p in &f {
        match dlog_direct_table(curve, g, p, n) {
            Some(v) => control_logs.push(v),
            None => return (false, "factor-base point outside <g>".into()),
        }
    }
    let mut rng = Rng(seed);
    let mut rows: Vec<Vec<U>> = Vec::new();
    let mut rank = 0;
    let cols = f.len();
    let cap = 8 * (cols + 2);
    let mut attempts = 0;
    let mut anchor_stats = Stats::default();
    while rank < cols && attempts < cap {
        attempts += 1;
        let t = rng.below(n);
        let Some(r) = curve.mul(t, Some(g)) else {
            continue;
        };
        let (ans, st) = engine.lexleast(r, m, "semaev");
        anchor_stats.add(&st);
        let Some((_s, pts)) = ans else { continue };
        let mut row = vec![0u64; cols + 1];
        for p in pts {
            let idx = f.iter().position(|&q| q == p).unwrap();
            row[idx] = m_add(row[idx], 1, n);
        }
        row[cols] = t;
        rows.push(row);
        rank = echelon(&mut rows, cols, n);
    }
    if rank < cols {
        return (
            false,
            format!("rank {}/{} after {} attempts", rank, cols, attempts),
        );
    }
    // Full RREF at full column rank: each row supplies one pivot logarithm.
    let mut logs = vec![0u64; cols];
    for row in rows.iter().take(cols) {
        let Some(j) = (0..cols).find(|&j| row[j] != 0) else {
            return (false, "empty pivot row".into());
        };
        logs[j] = row[cols];
    }
    let control_ok = logs == control_logs;
    // Known-answer fixture construction; the recovery below sees only q.
    let k = rng.below(n);
    let Some(q) = curve.mul(k, Some(g)) else {
        return (false, "Q = O".into());
    };
    let mut recovered = None;
    let mut target_stats = Stats::default();
    for _ in 0..cap {
        let s = rng.below(n);
        let Some(r) = curve.add(Some(q), curve.mul(s, Some(g))) else {
            continue;
        };
        let (ans, st) = engine.lexleast(r, m, "semaev");
        target_stats.add(&st);
        let Some((_s, pts)) = ans else { continue };
        let mut sum = 0u64;
        for p in pts {
            let idx = f.iter().position(|&q| q == p).unwrap();
            sum = m_add(sum, logs[idx], n);
        }
        recovered = Some(m_sub(sum, s, n));
        break;
    }
    let Some(kr) = recovered else {
        return (false, "target not decomposed".into());
    };
    let ok = curve.mul(kr, Some(g)) == Some(q) && kr == k && control_ok;
    (
        ok,
        format!(
            "rank {}/{}, attempts {}, relation-logs==control {}, anchor calls/adds {}/{}, target calls/adds {}/{}, recovered {}",
            rank,
            cols,
            attempts,
            control_ok,
            anchor_stats.oracle_calls,
            anchor_stats.group_adds,
            target_stats.oracle_calls,
            target_stats.group_adds,
            ok
        ),
    )
}

/// A precomputed canonical decomposition for every reachable affine point.
/// This is a batch relation-collection structure: setup enumerates the generic
/// tuples once; each later target is a hash lookup plus exact verification.
pub struct DecompositionTable {
    pub map: BTreeMap<Pt, Vec<Pt>>,
    pub stats: Stats,
}

pub fn build_decomposition_table(engine: &Engine, m: usize) -> DecompositionTable {
    let mut stats = Stats::default();
    let mut map: BTreeMap<Pt, Vec<Pt>> = BTreeMap::new();
    let all: Vec<Pt> = (0..engine.b)
        .flat_map(|x| engine.by_x[x as usize].clone())
        .collect();
    let levels = vec![all; m];
    let mut current = Vec::with_capacity(m);
    fn rec(
        engine: &Engine,
        levels: &[Vec<Pt>],
        level: usize,
        sum: Option<Pt>,
        current: &mut Vec<Pt>,
        map: &mut BTreeMap<Pt, Vec<Pt>>,
        stats: &mut Stats,
    ) {
        if level == levels.len() {
            stats.tuples_enumerated += 1;
            if let Some(r) = sum {
                map.entry(r).or_insert_with(|| current.clone());
            }
            return;
        }
        for &p in &levels[level] {
            if level > 0 {
                let Some(s) = sum else { continue };
                if s.x == p.x {
                    continue;
                }
            }
            stats.group_adds += 1;
            let next = if level == 0 {
                Some(p)
            } else {
                engine.curve.add(sum, Some(p))
            };
            if next.is_none() && level + 1 < levels.len() {
                continue;
            }
            current.push(p);
            rec(engine, levels, level + 1, next, current, map, stats);
            current.pop();
        }
    }
    rec(engine, &levels, 0, None, &mut current, &mut map, &mut stats);
    DecompositionTable { map, stats }
}

/// Standard short-Weierstrass dilation/isomorphism:
/// `E_u: y² = x³ + a u⁴ x + b u⁶`, with `(x,y) ↦ (u²x, u³y)`.
pub fn dilated_curve(curve: &Curve, u: U) -> Curve {
    let p = curve.p;
    let u2 = m_mul(u, u, p);
    let u4 = m_mul(u2, u2, p);
    let u3 = m_mul(u2, u, p);
    let u6 = m_mul(u3, u3, p);
    Curve::new(
        p,
        m_mul(curve.a, u4, p) as i64,
        m_mul(curve.b, u6, p) as i64,
    )
}

pub fn dilate_point(curve: &Curve, u: U, pt: Pt) -> Pt {
    let p = curve.p;
    let u2 = m_mul(u, u, p);
    let u3 = m_mul(u2, u, p);
    Pt {
        x: m_mul(u2, pt.x, p),
        y: m_mul(u3, pt.y, p),
    }
}

/// State-based table construction with witness recovery. Instead of
/// enumerating every tuple, keep one witness per reachable partial sum and
/// extend it; the final map is the same reachable-point set with one canonical
/// decomposition per point. This is the DP construction, not a tuple census.
pub fn build_decomposition_table_dp(engine: &Engine, m: usize) -> DecompositionTable {
    let mut stats = Stats::default();
    let all: Vec<Pt> = (0..engine.b)
        .flat_map(|x| engine.by_x[x as usize].clone())
        .collect();
    let mut states: BTreeMap<Pt, Vec<Pt>> = BTreeMap::new();
    for &p in &all {
        states.entry(p).or_insert_with(|| vec![p]);
    }
    for _level in 1..m {
        let mut next: BTreeMap<Pt, Vec<Pt>> = BTreeMap::new();
        for (s, wit) in &states {
            for &p in &all {
                stats.dp_transitions += 1;
                if s.x == p.x {
                    continue;
                }
                stats.group_adds += 1;
                if let Some(t) = engine.curve.add(Some(*s), Some(p)) {
                    next.entry(t).or_insert_with(|| {
                        let mut w = wit.clone();
                        w.push(p);
                        w
                    });
                }
            }
        }
        states = next;
    }
    DecompositionTable { map: states, stats }
}

/// Split-state batch table: the m-coordinate decomposition problem is cut into
/// two half-depth DP state tables with exact witnesses. The left table holds
/// every sum of `k = m / 2` box points reachable under the DP's per-step rule,
/// with one canonical witness each; the right table holds every sum of the
/// remaining `m - k` coordinates. A query enumerates the right table in
/// deterministic order, subtracts each state from the target, looks up the
/// complement in the left table, and re-checks the full DP prefix-sum rule
/// chain on the concatenated witness before returning it. Every returned
/// decomposition is re-verified by exact group law.
pub struct SplitTable {
    pub curve: Curve,
    pub left: BTreeMap<Pt, Vec<Pt>>,
    pub right: BTreeMap<Pt, Vec<Pt>>,
    pub stats: Stats,
}

impl SplitTable {
    pub fn left_states(&self) -> usize {
        self.left.len()
    }

    pub fn right_states(&self) -> usize {
        self.right.len()
    }

    /// First-hit query in deterministic right-table order. Returns the
    /// concatenated witness of the first right state whose complement lies in
    /// the left table and passes the full prefix-sum rule chain, or `None`.
    /// All arithmetic is exact group-law arithmetic on the curve.
    pub fn query(&self, r: Pt) -> (Option<Vec<Pt>>, Stats) {
        let mut st = Stats::default();
        for (rs, rw) in &self.right {
            // comp = r - rs, one group addition per scanned state.
            let Some(neg) = self.curve.neg(Some(*rs)) else {
                continue;
            };
            let Some(comp) = self.curve.add(Some(r), Some(neg)) else {
                continue;
            };
            st.group_adds += 1;
            let Some(lw) = self.left.get(&comp) else {
                st.table_lookups += 1;
                continue;
            };
            st.table_lookups += 1;
            let wit: Vec<Pt> = lw.iter().chain(rw.iter()).copied().collect();
            // Full DP prefix-sum rule chain: for every prefix sum s_j,
            // s_j.x must differ from the next box point's x. Then exact
            // verification that the concatenated witness sums to r.
            let mut s = wit[0];
            let mut ok = true;
            for j in 1..wit.len() - 1 {
                if s.x == wit[j].x {
                    ok = false;
                    break;
                }
                match self.curve.add(Some(s), Some(wit[j])) {
                    Some(t) => s = t,
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                let last = wit[wit.len() - 1];
                if s.x == last.x {
                    ok = false;
                } else {
                    st.group_adds += 1;
                    if self.curve.add(Some(s), Some(last)) != Some(r) {
                        ok = false;
                    }
                }
            }
            if ok {
                return (Some(wit), st);
            }
        }
        (None, st)
    }
}

/// DP state table over `levels` box coordinates: one canonical witness per
/// reachable partial sum, with the DP builder's per-step same-x skip.
fn build_dp_levels(all: &[Pt], curve: &Curve, levels: usize) -> (BTreeMap<Pt, Vec<Pt>>, Stats) {
    let mut stats = Stats::default();
    let mut states: BTreeMap<Pt, Vec<Pt>> = BTreeMap::new();
    for &p in all {
        states.entry(p).or_insert_with(|| vec![p]);
    }
    for _level in 1..levels {
        let mut next: BTreeMap<Pt, Vec<Pt>> = BTreeMap::new();
        for (s, wit) in &states {
            for &p in all {
                stats.dp_transitions += 1;
                if s.x == p.x {
                    continue;
                }
                stats.group_adds += 1;
                if let Some(t) = curve.add(Some(*s), Some(p)) {
                    next.entry(t).or_insert_with(|| {
                        let mut w = wit.clone();
                        w.push(p);
                        w
                    });
                }
            }
        }
        states = next;
    }
    (states, stats)
}

/// Split-state construction: two half-depth DP tables over the same box.
/// Returns both tables and the combined construction statistics.
pub fn build_split_table(engine: &Engine, m: usize) -> SplitTable {
    assert!(m >= 2);
    let k = m / 2;
    let all: Vec<Pt> = (0..engine.b)
        .flat_map(|x| engine.by_x[x as usize].clone())
        .collect();
    let (left, mut stats) = build_dp_levels(&all, &engine.curve, k);
    let (right, rst) = build_dp_levels(&all, &engine.curve, m - k);
    stats.add(&rst);
    SplitTable {
        curve: engine.curve,
        left,
        right,
        stats,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reference_curves() -> Vec<(u64, i64, i64)> {
        vec![(37, 2, 5), (101, 3, 7), (251, 1, 9), (1019, 5, 11)]
    }

    #[test]
    fn sqrt_and_group_law() {
        for (p, a, b) in reference_curves() {
            let c = Curve::new(p, a, b);
            for x in 0..p {
                let rhs = m_add(
                    m_add(m_mul(m_mul(x, x, p), x, p), m_mul(a as u64, x, p), p),
                    b as u64,
                    p,
                );
                for y in sqrt_mod(rhs, p) {
                    assert_eq!(m_mul(y, y, p), rhs);
                }
            }
            let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
            for &p1 in pts.iter().take(20) {
                for &p2 in pts.iter().take(20) {
                    let s = c.add(Some(p1), Some(p2));
                    if let Some(s) = s {
                        assert!(c.on_curve(s));
                        assert_eq!(c.add(Some(s), c.neg(Some(p2))), Some(p1));
                    }
                }
            }
        }
    }

    #[test]
    fn s3_quadratic_matches_direct() {
        for (p, a, b) in reference_curves() {
            let c = Curve::new(p, a, b);
            for x in 0..p.min(20) {
                for t in 0..p.min(20) {
                    let (aa, bb, cc) = s3_quadratic(&c, x, t);
                    for z in 0..p.min(20) {
                        let direct = s3_value(&c, x, z, t);
                        let quad = m_add(
                            m_add(m_mul(aa, m_mul(z, z, p), p), m_mul(bb, z, p), p),
                            cc,
                            p,
                        );
                        assert_eq!(direct, quad, "p={} x={} z={} t={}", p, x, z, t);
                    }
                }
            }
        }
    }

    #[test]
    fn semaev_m2_matches_dp_and_brute() {
        for (p, a, b) in reference_curves() {
            let c = Curve::new(p, a, b);
            let e = Engine::new(c, 2);
            let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
            for &r in pts.iter().take(12) {
                for prefix in [vec![], vec![false], vec![true], vec![false, true, false]] {
                    let (s, _) = e.count_m2_semaev(r, &prefix);
                    let (d, _) = e.count_dp(r, 2, &prefix);
                    let (br, _) = e.count_brute(r, 2, &prefix);
                    assert_eq!(s, d, "Semaev != DP p={} R={:?} prefix={:?}", p, r, prefix);
                    assert_eq!(
                        s, br,
                        "Semaev != brute p={} R={:?} prefix={:?}",
                        p, r, prefix
                    );
                }
            }
        }
    }

    #[test]
    fn semaev_m3_matches_dp_and_brute() {
        for (p, a, b) in [(37, 2, 5), (101, 3, 7), (251, 1, 9)] {
            let c = Curve::new(p, a, b);
            let e = Engine::new(c, 3);
            let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
            for &r in pts.iter().take(8) {
                for prefix in [vec![], vec![false], vec![true, false]] {
                    let (s, _) = e.count_m3_semaev(r, &prefix);
                    let (d, _) = e.count_dp(r, 3, &prefix);
                    let (br, _) = e.count_brute(r, 3, &prefix);
                    assert_eq!(s, d, "Semaev3 != DP p={} R={:?} prefix={:?}", p, r, prefix);
                    assert_eq!(
                        s, br,
                        "Semaev3 != brute p={} R={:?} prefix={:?}",
                        p, r, prefix
                    );
                }
            }
        }
    }

    #[test]
    fn lexleast_matches_brute_minimum() {
        for (p, a, b) in [(37, 2, 5), (101, 3, 7)] {
            let c = Curve::new(p, a, b);
            let e = Engine::new(c, 2);
            let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
            for &r in pts.iter().take(10) {
                let (ans, _) = e.lexleast(r, 2, "semaev");
                let (br_ans, _) = e.lexleast(r, 2, "brute");
                assert_eq!(ans, br_ans, "lexLeast mismatch p={} R={:?}", p, r);
                if let Some((s, pts)) = ans {
                    assert_eq!(s.len(), 2 * (e.ell + 1));
                    assert_eq!(
                        e.decode_complete(r, 2, &s.chars().map(|c| c == '1').collect::<Vec<_>>()),
                        Some(pts)
                    );
                }
            }
        }
    }

    #[test]
    fn general_chain_matches_specialized_and_references() {
        for (p, a, b) in [(37, 2, 5), (101, 3, 7), (251, 1, 9)] {
            let c = Curve::new(p, a, b);
            for m in [2usize, 3, 4] {
                let e = Engine::new(c, m);
                let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
                for &r in pts.iter().take(6) {
                    for prefix in [vec![], vec![false], vec![true, false]] {
                        let (g, _) = e.count_general_semaev(r, m, &prefix);
                        let (d, _) = e.count_dp(r, m, &prefix);
                        let (br, _) = e.count_brute(r, m, &prefix);
                        assert_eq!(g, d, "general != DP p={} m={} R={:?}", p, m, r);
                        assert_eq!(g, br, "general != brute p={} m={} R={:?}", p, m, r);
                        if m == 2 {
                            assert_eq!(g, e.count_m2_semaev(r, &prefix).0);
                        }
                        if m == 3 {
                            assert_eq!(g, e.count_m3_semaev(r, &prefix).0);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn quadratic_cache_preserves_counts() {
        let c = Curve::new(101, 3, 7);
        let e = Engine::new(c, 2);
        let r = (0..c.p)
            .find_map(|x| c.points_with_x(x).into_iter().next())
            .unwrap();
        let (a, sa) = e.count_m2_semaev(r, &[]);
        let (b, sb) = e.count_m2_semaev(r, &[]);
        assert_eq!(a, b);
        assert!(sb.cache_hits > 0, "second call must hit the cache");
        assert!(sa.quadratic_solves > 0);
        assert_eq!(sb.quadratic_solves, 0); // no fresh solves on hit
    }

    /// External mirror vectors, produced by compiling the committed
    /// `research/kaarelson_mirror_20261210/engine_lexleast.rs` and running it
    /// on the same inputs. These pin the mirror encoding (Nat.size B bits of
    /// x plus the sign bit), including B = 16 (a power of two).
    #[test]
    fn mirror_encoding_vectors() {
        let cases = [
            (37, 2, 5, 2, 4, 15, Some("01111001")),
            (101, 3, 7, 2, 2, 18, None),
            (101, 3, 7, 2, 3, 12, Some("0111110010")),
            (251, 1, 9, 2, 0, 3, Some("000001001111")),
            (251, 1, 9, 2, 3, 87, None),
            (37, 2, 5, 3, 4, 15, None),
            (101, 3, 7, 3, 2, 18, Some("010001100111")),
            (251, 1, 9, 3, 0, 3, Some("000001100111")),
        ];
        for (p, a, b, m, rx, ry, want) in cases {
            let c = Curve::new(p, a, b);
            let e = Engine::new(c, m);
            let (ans, _) = e.lexleast(Pt { x: rx, y: ry }, m, "semaev");
            let got = ans.map(|(s, _)| s);
            assert_eq!(
                got.as_deref(),
                want,
                "mirror vector p={} m={} R=({},{})",
                p,
                m,
                rx,
                ry
            );
        }
    }

    #[test]
    fn greedy_walk_finds_valid_decomposition_when_one_exists() {
        for (p, a, b) in [(37, 2, 5), (101, 3, 7), (251, 1, 9)] {
            let c = Curve::new(p, a, b);
            for m in [2usize, 3, 4] {
                let e = Engine::new(c, m);
                let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
                for &r in pts.iter().take(8) {
                    let (canonical, _) = e.lexleast(r, m, "semaev");
                    let (greedy, _) = e.find_any_greedy(r, m);
                    assert_eq!(
                        canonical.is_some(),
                        greedy.is_some(),
                        "p={} m={} R={:?}",
                        p,
                        m,
                        r
                    );
                    if let Some((_, pts)) = greedy {
                        assert!(e
                            .decode_complete(
                                r,
                                m,
                                &e.encode_tuple(&pts)
                                    .chars()
                                    .map(|ch| ch == '1')
                                    .collect::<Vec<_>>()
                            )
                            .is_some());
                    }
                }
            }
        }
    }

    /// Wrapped-union regression: every mixed assignment of the two canonical
    /// intervals must be searched. Compared against an independent brute-force
    /// reference over the union for every target on the curve.
    #[test]
    fn wrapped_union_includes_mixed_assignments() {
        let c = Curve::new(251, 1, 9);
        let e = Engine::with_b(c, 251);
        let intervals = vec![
            vec![
                BoxSpec {
                    lo: 243,
                    hi: 251,
                    sign: None
                },
                BoxSpec {
                    lo: 0,
                    hi: 8,
                    sign: None
                },
            ];
            2
        ];
        let union_pts: Vec<Pt> = (0..251)
            .filter(|&x| x >= 243 || x < 8)
            .flat_map(|x| c.points_with_x(x))
            .collect();
        let mut mixed_exists = false;
        for r_x in 0..251 {
            for r in c.points_with_x(r_x) {
                let (ans, _) = e.find_first_union(r, 2, &intervals);
                let mut brute = false;
                for &p1 in &union_pts {
                    for &p2 in &union_pts {
                        if p1.x != p2.x && c.add(Some(p1), Some(p2)) == Some(r) {
                            brute = true;
                            if (p1.x >= 243) != (p2.x >= 243) {
                                mixed_exists = true;
                            }
                        }
                    }
                }
                assert_eq!(ans.is_some(), brute, "wrapped union mismatch at R={:?}", r);
            }
        }
        assert!(
            mixed_exists,
            "fixture must contain a mixed-interval decomposition"
        );
    }

    #[test]
    fn end_to_end_recovers_scalar() {
        for p in [37u64, 101, 251] {
            let Some((c, n, g)) = prime_order_curve(p) else {
                continue;
            };
            for m in [2usize, 3] {
                let (ok, msg) = solve_toy(&c, g, n, m, 20261211 + m as u64);
                assert!(ok, "p={} n={} m={} msg={}", p, n, m, msg);
            }
            // The general-m algebraic chain at the cube-root arity, on the
            // smallest non-anomalous fixture only (larger m=6 panels are a
            // cost study, not a correctness requirement).
            if p == 37 {
                let (ok, msg) = solve_toy(&c, g, n, 6, 20261217);
                assert!(ok, "p={} n={} m=6 msg={}", p, n, msg);
            }
        }
    }
}

#[cfg(test)]
mod split_tests {
    use super::*;

    fn group_points(c: &Curve) -> Vec<Pt> {
        let mut pts = Vec::new();
        for x in 0..c.p {
            pts.extend(c.points_with_x(x));
        }
        pts
    }

    /// Every witness the split table returns must sum exactly to the target,
    /// and every found point must also be found by the DP table (the split
    /// found set is a subset of the DP found set by construction).
    #[test]
    fn split_witnesses_verify_and_dp_subset() {
        let c = Curve::new(1019, 5, 11);
        let e = Engine::with_b(c, 20);
        let m = 4;
        let split = build_split_table(&e, m);
        let dp = build_decomposition_table_dp(&e, m);
        let pts = group_points(&c);
        let mut found = 0usize;
        for &r in &pts {
            let (ans, _) = split.query(r);
            if let Some(wit) = ans {
                found += 1;
                // exact group-law verification
                let mut tot: Option<Pt> = None;
                for &p in &wit {
                    tot = match tot {
                        None => Some(p),
                        Some(acc) => c.add(Some(acc), Some(p)),
                    };
                    assert!(tot.is_some(), "witness hit infinity");
                }
                assert_eq!(tot, Some(r), "witness does not sum to target");
                assert!(
                    dp.map.contains_key(&r),
                    "split found point missing from DP table"
                );
                assert_eq!(wit.len(), m);
            }
        }
        assert!(found > 0, "fixture must produce decompositions");
    }

    /// On a fixture with b^2 < |G|, the split halves hold fewer states than
    /// the DP table's saturated final map, and the split construction uses
    /// fewer group additions than the DP construction.
    #[test]
    fn split_construction_below_dp_when_half_sums_do_not_saturate() {
        let c = Curve::new(1019, 5, 11);
        let e = Engine::with_b(c, 20);
        let m = 4;
        let n_all = c.order_by_enumeration();
        assert!(20 * 20 < n_all, "fixture must have b^2 < |G|");
        let split = build_split_table(&e, m);
        let dp = build_decomposition_table_dp(&e, m);
        assert!(
            split.left_states() + split.right_states() < dp.map.len(),
            "split states {}+{} not below DP {} states",
            split.left_states(),
            split.right_states(),
            dp.map.len()
        );
        assert!(
            split.stats.group_adds < dp.stats.group_adds,
            "split construction adds {} not below DP {}",
            split.stats.group_adds,
            dp.stats.group_adds
        );
    }

    /// Query is deterministic: the same target yields the same witness.
    #[test]
    fn split_query_deterministic() {
        let c = Curve::new(101, 3, 7);
        let e = Engine::with_b(c, 11);
        let split = build_split_table(&e, 4);
        let pts = group_points(&c);
        for &r in pts.iter().take(40) {
            let (a, _) = split.query(r);
            let (b, _) = split.query(r);
            assert_eq!(a, b);
        }
    }
}

#[cfg(test)]
mod rank_tests {
    use super::*;

    /// Subgroup-targeted relation generation: every witness sums exactly to
    /// its [k]g target, and rows are well-formed over the factor-base columns.
    #[test]
    fn subgroup_relation_rows_verify() {
        let c = Curve::new(1019, 5, 11);
        let (n, g) = prime_subgroup(&c).expect("subgroup");
        let e = Engine::with_b(c, 20);
        let split = build_split_table(&e, 4);
        let mut found = 0usize;
        let mut cur: Option<Pt> = None;
        for k in 1..n {
            cur = c.add(cur, Some(g));
            let Some(r) = cur else { break };
            let (ans, _) = split.query(r);
            if let Some(wit) = ans {
                found += 1;
                let mut tot: Option<Pt> = None;
                for &q in &wit {
                    tot = match tot {
                        None => Some(q),
                        Some(acc) => c.add(Some(acc), Some(q)),
                    };
                }
                assert_eq!(tot, Some(r), "witness does not sum to [k]g");
                assert_eq!(wit.len(), 4);
            }
        }
        assert!(found > 0, "fixture must decompose some subgroup targets");
    }
}

/// Unique-solution solver for a full-rank linear system over F_n.
/// Rows carry `cols + 1` entries with the right-hand side last. Returns the
/// solution vector when the elimination reaches rank `cols`, else None.
/// Gauss-Jordan: each pivot row is scaled to 1 and used to eliminate the
/// column in every other row, so the final pivot rows read off the solution.
pub fn solve_unique(rows: &mut Vec<Vec<U>>, cols: usize, n: U) -> Option<Vec<U>> {
    let mut pivots: Vec<usize> = Vec::new();
    let mut r = 0usize;
    for col in 0..cols {
        let mut pivot = None;
        for i in r..rows.len() {
            if rows[i][col] % n != 0 {
                pivot = Some(i);
                break;
            }
        }
        let Some(pi) = pivot else { continue };
        rows.swap(r, pi);
        let inv = modinv(rows[r][col], n)?;
        for j in col..=cols {
            rows[r][j] = m_mul(rows[r][j], inv, n);
        }
        for i in 0..rows.len() {
            if i == r {
                continue;
            }
            let factor = rows[i][col];
            if factor == 0 {
                continue;
            }
            for j in col..=cols {
                rows[i][j] = m_sub(rows[i][j], m_mul(factor, rows[r][j], n), n);
            }
        }
        pivots.push(r);
        r += 1;
        if r == cols {
            break;
        }
    }
    if r < cols {
        return None;
    }
    let mut x = vec![0u64; cols];
    for k in 0..cols {
        x[k] = rows[pivots[k]][cols];
    }
    Some(x)
}

/// Pollard rho discrete log of `target` base `g` in a prime-order subgroup,
/// exact and deterministic. The walk uses the x-coordinate residue mod 3 as
/// the partition function:
///   x % 3 == 0: X <- X + g,   a <- a + 1
///   x % 3 == 1: X <- X + T,   b <- b + 1
///   x % 3 == 2: X <- [2]X,    a <- 2a, b <- 2b
/// with X = [a]g + [b]T tracked mod n. A repeated X yields
/// t = (a2 - a1) * (b1 - b2)^{-1} mod n. Returns (t, stats); the caller
/// must verify [t]g == target.
pub fn rho_dlog(curve: &Curve, g: Pt, target: Pt, n: U) -> (Option<U>, Stats) {
    rho_dlog_from(curve, g, target, n, Some(g), 1, 0)
}

/// Rho from an explicit start point with its initial representation
/// X0 = [a0]g + [b0]T. A degenerate collision with b1 - b2 == 0 mod n, or a
/// walk that reaches the identity, gives no scalar; the caller retries from a
/// new start.
pub fn rho_dlog_from(
    curve: &Curve,
    g: Pt,
    target: Pt,
    n: U,
    x0: Option<Pt>,
    a0: U,
    b0: U,
) -> (Option<U>, Stats) {
    let mut st = Stats::default();
    let mut seen: HashMap<Option<Pt>, (U, U)> = HashMap::new();
    let mut x: Option<Pt> = x0;
    let (mut a, mut b) = (a0 % n, b0 % n);
    loop {
        let px = match x {
            Some(p) => p,
            // The walk reached the identity: O = [a]g + [b]T, so if b is
            // invertible mod n the scalar follows directly: t = -a * b^{-1}.
            None => {
                if b % n != 0 {
                    if let Some(inv) = modinv(b, n) {
                        let t = m_sub(0, m_mul(a, inv, n), n);
                        return (Some(t), st);
                    }
                }
                return (None, st);
            }
        };
        if let Some(&(a1, b1)) = seen.get(&x) {
            // px = [a1]g + [b1]T = [a]g + [b]T
            // (a - a1) g = (b1 - b) T
            let da = m_sub(a, a1, n);
            let db = m_sub(b1, b, n);
            let t = modinv(db, n).map(|inv| m_mul(da, inv, n));
            return (t, st);
        }
        seen.insert(x, (a, b));
        let cls = px.x % 3;
        let next = if cls == 0 {
            st.group_adds += 1;
            a = m_add(a, 1, n);
            curve.add(x, Some(g))
        } else if cls == 1 {
            st.group_adds += 1;
            b = m_add(b, 1, n);
            curve.add(x, Some(target))
        } else {
            st.group_adds += 1;
            a = m_add(a, a, n);
            b = m_add(b, b, n);
            curve.add(x, x)
        };
        x = next;
    }
}

#[cfg(test)]
mod e2e_tests {
    use super::*;

    /// The unique-solution solver must invert a planted system exactly.
    #[test]
    fn solve_unique_inverts_planted_system() {
        let n = 1009u64; // prime
        let cols = 5;
        let x: Vec<U> = vec![7, 123, 456, 789, 999];
        let mut rows = Vec::new();
        // guaranteed full rank: unit rows first, then random consistent rows
        for i in 0..cols {
            let mut row = vec![0u64; cols + 1];
            row[i] = 1;
            row[cols] = x[i];
            rows.push(row);
        }
        let mut seed = 12345u64;
        for _ in 0..12 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let mut row = vec![0u64; cols + 1];
            let mut lhs = 0u64;
            for (i, e) in row.iter_mut().enumerate().take(cols) {
                *e = seed % 7;
                lhs = m_add(lhs, m_mul(*e, x[i], n), n);
            }
            row[cols] = lhs;
            rows.push(row);
        }
        let sol = solve_unique(&mut rows, cols, n).expect("full rank system");
        assert_eq!(sol, x);
    }

    /// Rho must recover the planted scalar and the check must pass.
    #[test]
    fn rho_recovers_planted_scalar() {
        let c = Curve::new(1019, 5, 11);
        let (n, g) = prime_subgroup(&c).expect("subgroup");
        let k = 17u64;
        let t = c.mul(k, Some(g)).expect("point");
        let (opt, _) = rho_dlog(&c, g, t, n);
        let tl = opt.expect("rho must solve");
        assert_eq!(tl % n, k % n);
        assert_eq!(c.mul(tl, Some(g)), Some(t));
    }
}

/// Left half-depth DP table only (k = m/2 coordinates), same construction
/// rule as the split builder.
pub fn build_left_half(engine: &Engine, m: usize) -> (BTreeMap<Pt, Vec<Pt>>, Stats) {
    let k = m / 2;
    let all: Vec<Pt> = (0..engine.b)
        .flat_map(|x| engine.by_x[x as usize].clone())
        .collect();
    build_dp_levels(&all, &engine.curve, k)
}

/// Lazy right-half search: the left table is precomputed; right-half
/// (m-k)-sums are generated on demand in deterministic index order, each
/// subtracted from the target and looked up in the left table. The full DP
/// prefix-sum rule chain is re-checked on the concatenated witness before
/// returning, exactly as in the split query. Returns (witness, stats).
pub fn lazy_right_query(
    left: &BTreeMap<Pt, Vec<Pt>>,
    curve: &Curve,
    box_points: &[Pt],
    m: usize,
    r: Pt,
) -> (Option<Vec<Pt>>, Stats) {
    let mut st = Stats::default();
    let k = m - m / 2; // right half depth
    let n = box_points.len();
    // enumerate right-half index tuples in lexicographic order
    let mut idx = vec![0usize; k];
    loop {
        let sum = match gen_right_sum(curve, box_points, &idx, &mut st) {
            Some(t) => t,
            None => {
                if !next_idx(&mut idx, n) {
                    return (None, st);
                }
                continue;
            }
        };
        let neg = curve.neg(Some(sum));
        let comp = match neg {
            Some(nn) => curve.add(Some(r), Some(nn)),
            None => None,
        };
        st.group_adds += 1;
        let Some(lw) = comp.and_then(|c| left.get(&c)) else {
            if !next_idx(&mut idx, n) {
                return (None, st);
            }
            continue;
        };
        let wit: Vec<Pt> = lw
            .iter()
            .chain(idx.iter().map(|&i| &box_points[i]))
            .copied()
            .collect();
        if rule_chain_ok(curve, &wit, r, &mut st) {
            return (Some(wit), st);
        }
        if !next_idx(&mut idx, n) {
            return (None, st);
        }
    }
}

fn gen_right_sum(curve: &Curve, box_points: &[Pt], idx: &[usize], st: &mut Stats) -> Option<Pt> {
    let mut s: Option<Pt> = None;
    for &i in idx {
        let p = box_points[i];
        s = match s {
            None => Some(p),
            Some(acc) => {
                if acc.x == p.x {
                    return None;
                }
                st.group_adds += 1;
                curve.add(Some(acc), Some(p))
            }
        };
    }
    s
}

fn next_idx(idx: &mut Vec<usize>, n: usize) -> bool {
    let mut pos = idx.len();
    loop {
        if pos == 0 {
            return false;
        }
        pos -= 1;
        idx[pos] += 1;
        if idx[pos] < n {
            return true;
        }
        idx[pos] = 0;
    }
}

fn rule_chain_ok(curve: &Curve, wit: &[Pt], r: Pt, st: &mut Stats) -> bool {
    let mut s = wit[0];
    for j in 1..wit.len() - 1 {
        if s.x == wit[j].x {
            return false;
        }
        match curve.add(Some(s), Some(wit[j])) {
            Some(t) => s = t,
            None => return false,
        }
    }
    let last = wit[wit.len() - 1];
    if s.x == last.x {
        return false;
    }
    st.group_adds += 1;
    curve.add(Some(s), Some(last)) == Some(r)
}

/// Direct first-hit k-SUM baseline: enumerate m-combinations with repetition
/// of the box in lexicographic index order, checking each sum against the
/// target by exact group law. No table, no rule chain; the first tuple that
/// sums to the target is returned.
pub fn direct_ksum_first_hit(
    curve: &Curve,
    box_points: &[Pt],
    m: usize,
    r: Pt,
) -> (Option<Vec<Pt>>, Stats) {
    let mut st = Stats::default();
    let n = box_points.len();
    let mut idx = vec![0usize; m];
    loop {
        let mut s: Option<Pt> = None;
        for &i in &idx {
            let p = box_points[i];
            s = match s {
                None => Some(p),
                Some(acc) => {
                    st.group_adds += 1;
                    curve.add(Some(acc), Some(p))
                }
            };
        }
        if s == Some(r) {
            let wit: Vec<Pt> = idx.iter().map(|&i| box_points[i]).collect();
            return (Some(wit), st);
        }
        if !next_idx(&mut idx, n) {
            return (None, st);
        }
    }
}

#[cfg(test)]
mod cold_tests {
    use super::*;

    /// Lazy right search must agree with the split query on the found rate
    /// and every witness must sum exactly to the target.
    #[test]
    fn lazy_right_matches_split_found_rate() {
        let c = Curve::new(1019, 5, 11);
        let e = Engine::with_b(c, 20);
        let m = 4;
        let split = build_split_table(&e, m);
        let (left, _) = build_left_half(&e, m);
        let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
        let mut pts = Vec::new();
        for x in 0..c.p {
            pts.extend(c.points_with_x(x));
        }
        let mut split_found = 0usize;
        let mut lazy_found = 0usize;
        for &r in &pts {
            let (a, _) = split.query(r);
            let (b, st) = lazy_right_query(&left, &c, &box_points, m, r);
            if a.is_some() {
                split_found += 1;
            }
            if let Some(wit) = b {
                lazy_found += 1;
                let mut tot: Option<Pt> = None;
                for &q in &wit {
                    tot = match tot {
                        None => Some(q),
                        Some(acc) => c.add(Some(acc), Some(q)),
                    };
                }
                assert_eq!(tot, Some(r), "lazy witness does not sum to target");
                assert_eq!(wit.len(), m);
                let _ = st;
            }
        }
        assert_eq!(split_found, lazy_found, "found rates must agree");
        assert!(split_found > 0);
    }

    /// Direct k-SUM must find a target whenever one exists (verified sum).
    #[test]
    fn direct_ksum_finds_decomposable_target() {
        let c = Curve::new(101, 3, 7);
        let e = Engine::with_b(c, 11);
        let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
        let split = build_split_table(&e, 4);
        let mut pts = Vec::new();
        for x in 0..c.p {
            pts.extend(c.points_with_x(x));
        }
        let mut tested = 0usize;
        for &r in &pts {
            if split.query(r).0.is_some() {
                tested += 1;
                let (ans, _) = direct_ksum_first_hit(&c, &box_points, 4, r);
                let wit = ans.expect("direct k-SUM must find a decomposable target");
                let mut tot: Option<Pt> = None;
                for &q in &wit {
                    tot = match tot {
                        None => Some(q),
                        Some(acc) => c.add(Some(acc), Some(q)),
                    };
                }
                assert_eq!(tot, Some(r));
                if tested >= 5 {
                    break;
                }
            }
        }
        assert!(tested > 0);
    }
}

/// On-demand 2+1+1 decomposition for m=4: right 2-sums generated in index
/// order; for each right sum, the complement is tested against the box by
/// subtracting every box point and checking membership (no left table).
/// The full DP rule chain is re-checked before returning.
pub fn ondemand_211_query(
    curve: &Curve,
    box_points: &[Pt],
    in_box: &std::collections::HashSet<Pt>,
    r: Pt,
) -> (Option<Vec<Pt>>, Stats) {
    assert!(box_points.len() >= 2);
    let mut st = Stats::default();
    let n = box_points.len();
    // right pairs (i3, i4), i3 <= i4, lexicographic index order
    let mut i3 = 0usize;
    let mut i4 = 0usize;
    loop {
        let a = box_points[i3];
        let b = box_points[i4];
        let mut ok = true;
        let mut s: Option<Pt> = None;
        if a.x != b.x {
            st.group_adds += 1;
            s = curve.add(Some(a), Some(b));
        } else {
            ok = false;
        }
        if ok {
            if let Some(sum) = s {
                let neg = curve.neg(Some(sum));
                let c = match neg {
                    Some(nn) => curve.add(Some(r), Some(nn)),
                    None => None,
                };
                st.group_adds += 1;
                if let Some(c) = c {
                    for &p1 in box_points {
                        st.group_adds += 1;
                        let d = match curve.neg(Some(p1)) {
                            Some(nn) => curve.add(Some(c), Some(nn)),
                            None => continue,
                        };
                        if let Some(d) = d {
                            if in_box.contains(&d) {
                                let wit = vec![p1, d, a, b];
                                if rule_chain_ok(curve, &wit, r, &mut st) {
                                    return (Some(wit), st);
                                }
                            }
                        }
                    }
                }
            }
        }
        // next right pair
        i4 += 1;
        if i4 >= n {
            i4 = 0;
            i3 += 1;
            if i3 >= n {
                return (None, st);
            }
        }
    }
}

/// Both-lazy bounded: interleave right-pair scanning with left-state
/// generation; each newly generated left state is complemented and looked up
/// in the scanned-right set. When the left generation is exhausted, fall
/// back to the standard right-table scan (regenerating right sums on the
/// fly). Every witness passes the full rule chain and exact verification.
pub fn lazy_both_query(
    curve: &Curve,
    box_points: &[Pt],
    m: usize,
    r: Pt,
    phase1_budget: u64,
    phase2_max_states: usize,
) -> (Option<Vec<Pt>>, Stats) {
    let k = m / 2;
    let mut st = Stats::default();
    let n = box_points.len();
    // Lean scanned-right history: one HashMap<Pt, u64> with the right-chain
    // indices packed into the value (right depth 2 for m = 4). ~48B/entry
    // instead of ~136B for the witness Vec plus a separate index map -- at
    // the 200M-step budget that keeps the phase-1 history near ~10GB instead
    // of ~30GB, which is what the shared-machine ceiling demanded at 2^52.
    // Semantics unchanged: same history, same complement check, same adds.
    // Pre-reserve the history: without it, the growth rehash at ~250M
    // entries briefly holds two tables (~29GB peak) and the shared machine's
    // OOM killer takes the process; with the capacity reserved up front the
    // peak stays near one table (~15GB at the 500M budget).
    let r_seen_cap = (phase1_budget as usize)
        .min(600_000_000)
        .min(n.saturating_mul(n).saturating_div(2).saturating_add(1));
    let mut r_seen: HashMap<Pt, u64> = HashMap::with_capacity(r_seen_cap);
    let mut r_idx = vec![0usize; m - k];
    let mut l_idx = vec![0usize; k];

    // phase 1: interleave. `phase1_budget` caps the interleaved steps; on
    // exhaustion the complete phase 2 runs, so correctness is unchanged and
    // only the cost profile is bounded (the uncapped worst case exceeded the
    // run budget at 2^40: one target at 5213s).
    let mut p1_steps: u64 = 0;
    loop {
        p1_steps += 1;
        if p1_steps > phase1_budget {
            break;
        }
        // scan one right pair (or advance past same-x pairs)
        let mut r_sum: Option<(Pt, Vec<usize>)> = None;
        loop {
            let mut s: Option<Pt> = None;
            let mut ok = true;
            for &i in &r_idx {
                let p = box_points[i];
                s = match s {
                    None => Some(p),
                    Some(acc) => {
                        if acc.x == p.x {
                            ok = false;
                            break;
                        }
                        st.group_adds += 1;
                        curve.add(Some(acc), Some(p))
                    }
                };
            }
            if ok {
                r_sum = s.map(|v| (v, r_idx.clone()));
            }
            if !next_idx(&mut r_idx, n) {
                break;
            }
            if r_sum.is_some() {
                break;
            }
        }
        let Some((rs, r_wit_idx)) = r_sum else { break };
        debug_assert_eq!(r_wit_idx.len(), 2, "lean history assumes right depth 2");
        r_seen.insert(rs, ((r_wit_idx[0] as u64) << 32) | (r_wit_idx[1] as u64));
        // check r - rs against previously seen left states? none yet in
        // phase 1 ordering; the left complement check happens below on the
        // left-generation side.
        // generate one left state
        let mut ls: Option<Pt> = None;
        let mut l_wit: Vec<Pt> = Vec::new();
        let mut ok = true;
        for &i in &l_idx {
            let p = box_points[i];
            l_wit.push(p);
            ls = match ls {
                None => Some(p),
                Some(acc) => {
                    if acc.x == p.x {
                        ok = false;
                        break;
                    }
                    st.group_adds += 1;
                    curve.add(Some(acc), Some(p))
                }
            };
        }
        if !ok {
            if !next_idx(&mut l_idx, n) {
                // left exhausted: fall through to phase 2
                break;
            }
            continue;
        }
        let Some(ls) = ls else { continue };
        // complement lookup: r - ls against scanned right sums
        let neg = curve.neg(Some(ls));
        let comp = match neg {
            Some(nn) => curve.add(Some(r), Some(nn)),
            None => None,
        };
        st.group_adds += 1;
        if let Some(comp) = comp {
            if let Some(&packed) = r_seen.get(&comp) {
                let i1 = (packed >> 32) as usize;
                let i2 = (packed & 0xffff_ffff) as usize;
                let rw: Vec<Pt> = vec![box_points[i1], box_points[i2]];
                let mut wit: Vec<Pt> = l_wit.clone();
                wit.extend(rw);
                if rule_chain_ok(curve, &wit, r, &mut st) {
                    return (Some(wit), st);
                }
            }
        }
        if !next_idx(&mut l_idx, n) {
            break;
        }
    }

    // phase 2: left table conceptually complete; regenerate right sums and
    // check each complement against the left states generated in phase 1.
    // Rebuild the left set (deterministic regeneration) and scan. When the
    // estimated left space exceeds `phase2_max_states`, phase 2 is skipped
    // and the target is reported as not found by this arm (the caller
    // records the skip); this bounds the peak memory at large box sizes.
    let est_left = (n * n).saturating_mul(44) / 100;
    if est_left > phase2_max_states {
        return (None, st);
    }
    // Lean phase 2: store index tuples instead of witness Vecs -- roughly
    // half the footprint per entry and no per-state heap allocation during
    // the rebuild. This study's m = 4 gives k = 2.
    assert_eq!(k, 2, "lean phase 2 assumes m = 4");
    let mut l_set: BTreeMap<Pt, (usize, usize)> = BTreeMap::new();
    let mut l_idx2 = vec![0usize; k];
    loop {
        let mut s: Option<Pt> = None;
        let mut ok = true;
        for &i in &l_idx2 {
            let p = box_points[i];
            s = match s {
                None => Some(p),
                Some(acc) => {
                    if acc.x == p.x {
                        ok = false;
                        break;
                    }
                    st.group_adds += 1;
                    curve.add(Some(acc), Some(p))
                }
            };
        }
        if ok {
            if let Some(v) = s {
                l_set.entry(v).or_insert((l_idx2[0], l_idx2[1]));
            }
        }
        if !next_idx(&mut l_idx2, n) {
            break;
        }
    }
    let mut r_idx2 = vec![0usize; m - k];
    loop {
        let mut s: Option<Pt> = None;
        let mut ok = true;
        for &i in &r_idx2 {
            let p = box_points[i];
            s = match s {
                None => Some(p),
                Some(acc) => {
                    if acc.x == p.x {
                        ok = false;
                        break;
                    }
                    st.group_adds += 1;
                    curve.add(Some(acc), Some(p))
                }
            };
        }
        if ok {
            if let Some(sum) = s {
                let neg = curve.neg(Some(sum));
                let comp = match neg {
                    Some(nn) => curve.add(Some(r), Some(nn)),
                    None => None,
                };
                st.group_adds += 1;
                if let Some(comp) = comp {
                    if let Some(&(li1, li2)) = l_set.get(&comp) {
                        let rw: Vec<Pt> = r_idx2.iter().map(|&i| box_points[i]).collect();
                        let mut wit: Vec<Pt> = vec![box_points[li1], box_points[li2]];
                        wit.extend(rw);
                        if rule_chain_ok(curve, &wit, r, &mut st) {
                            return (Some(wit), st);
                        }
                    }
                }
            }
        }
        if !next_idx(&mut r_idx2, n) {
            return (None, st);
        }
    }
}

#[cfg(test)]
mod cold_tests2 {
    use super::*;
    use std::collections::HashSet;

    /// On-demand 2+1+1 and both-lazy must agree with the split query on the
    /// found rate, and every witness must sum exactly to the target.
    #[test]
    fn new_cold_mechanisms_match_split_found_rate() {
        let c = Curve::new(1019, 5, 11);
        let e = Engine::with_b(c, 20);
        let m = 4;
        let split = build_split_table(&e, m);
        let (left, _) = build_left_half(&e, m);
        let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
        let in_box: HashSet<Pt> = box_points.iter().copied().collect();
        let mut pts = Vec::new();
        for x in 0..c.p {
            pts.extend(c.points_with_x(x));
        }
        let mut s_found = 0usize;
        let mut o_found = 0usize;
        let mut b_found = 0usize;
        for &r in &pts {
            if split.query(r).0.is_some() {
                s_found += 1;
            }
            let (o, _) = ondemand_211_query(&c, &box_points, &in_box, r);
            if let Some(wit) = o {
                o_found += 1;
                let mut tot: Option<Pt> = None;
                for &q in &wit {
                    tot = match tot {
                        None => Some(q),
                        Some(acc) => c.add(Some(acc), Some(q)),
                    };
                }
                assert_eq!(tot, Some(r), "ondemand witness does not sum to target");
                assert_eq!(wit.len(), m);
            }
            let (bq, _) = lazy_both_query(&c, &box_points, m, r, u64::MAX, usize::MAX);
            if let Some(wit) = bq {
                b_found += 1;
                let mut tot: Option<Pt> = None;
                for &q in &wit {
                    tot = match tot {
                        None => Some(q),
                        Some(acc) => c.add(Some(acc), Some(q)),
                    };
                }
                assert_eq!(tot, Some(r), "both-lazy witness does not sum to target");
                assert_eq!(wit.len(), m);
            }
            let _ = left;
        }
        assert_eq!(s_found, o_found, "ondemand found rate must agree");
        assert_eq!(s_found, b_found, "both-lazy found rate must agree");
        assert!(s_found > 0);
    }
}

/// Order of the point `g` by baby-step giant-step, in O(sqrt(n_upper))
/// group additions with a sqrt(n_upper)-entry table. `n_upper` is the Hasse
/// upper bound p + 1 + 2*sqrt(p) on the group order.
///
/// Correctness notes (the two edges that break a naive version):
/// - If ord(g) < m (m = ceil(sqrt(n_upper))), the baby steps reach the
///   identity at j = ord(g) and return it directly.
/// - The identity (None) is recorded in the baby table as j = 0, which is
///   what makes a giant step landing on the identity yield k = i*m = ord
///   when m | ord (the r = 0 case); without it, a multiple of ord larger
///   than ord itself is returned.
/// - With m >= sqrt(n_upper), the first giant-step hit (smallest i) gives the
///   smallest k: an earlier hit i' would give 0 < i'*m - j' < ord, a smaller
///   positive multiple of ord, contradicting ord being the smallest.
pub fn bsgs_order(curve: &Curve, g: Pt, n_upper: u64) -> Option<u64> {
    let m = ((n_upper as f64).sqrt().ceil()) as u64;
    if m == 0 {
        return None;
    }
    let mut baby: HashMap<Option<Pt>, u64> = HashMap::new();
    // [0]g = identity; recorded as j = 0 (the r = 0 fix).
    baby.entry(None).or_insert(0);
    let mut x: Option<Pt> = None; // [0]g
    for j in 0..m {
        // x == [j]g at this point
        if j > 0 && x.is_none() {
            return Some(j);
        }
        baby.entry(x).or_insert(j);
        x = match x {
            None => Some(g),
            Some(acc) => curve.add(Some(acc), Some(g)),
        };
    }
    // x == [m]g; walk giant steps [i*m]g.
    let gm = x;
    let mut cur = gm;
    let imax = n_upper / m + 2;
    for i in 1..=imax {
        if let Some(&j) = baby.get(&cur) {
            let k = i as u64 * m - j;
            if k >= 1 {
                return Some(k);
            }
        }
        cur = match cur {
            None => None,
            Some(acc) => curve.add(Some(acc), gm),
        };
    }
    None
}

/// Prime-order curve search with BSGS order-finding instead of exact
/// enumeration. For each (a, b): compute ord(g) for the first point g; if
/// ord(g) >= the Hasse lower bound p + 1 - 2*sqrt(p), then ord(g) = N (a
/// divisor of N at least the Hasse lower bound is N, since
/// (p+1+2s)/(p+1-2s) < 2 for p >= ~40); accept if ord(g) is prime.
pub fn prime_order_curve_bsgs(p: u64) -> Option<(Curve, u64, Pt)> {
    assert!(is_prime(p), "p must be prime");
    let hasse_lo = p + 1 - 2 * ((p as f64).sqrt() as u64) - 1;
    let n_upper = p + 1 + 2 * ((p as f64).sqrt() as u64) + 1;
    for a in 0..12i64 {
        for b in 1..12i64 {
            let c = Curve::new(p, a, b);
            if (4 * a * a * a + 27 * b * b) % p as i64 == 0 {
                continue;
            }
            // first point on the curve
            let mut g = None;
            for x in 0..p {
                let pts = c.points_with_x(x);
                if let Some(pt) = pts.into_iter().next() {
                    g = Some(pt);
                    break;
                }
            }
            let Some(g) = g else { continue };
            // ord(g) by BSGS
            let Some(ord) = bsgs_order(&c, g, n_upper) else {
                continue;
            };
            // verify [ord]g = O
            if c.mul(ord, Some(g)).is_some() {
                continue;
            }
            // Hasse: ord >= lower bound => ord = N
            if ord < hasse_lo {
                continue;
            }
            if is_prime(ord) {
                return Some((c, ord, g));
            }
        }
    }
    None
}

#[cfg(test)]
mod bsgs_tests {
    use super::*;

    /// BSGS order must equal exact enumeration on small curves.
    #[test]
    fn bsgs_order_matches_enumeration() {
        for &p in &[101u64, 251, 1019, 4093] {
            let c = Curve::new(p, 3, 7);
            let n_enum = c.order_by_enumeration();
            let n_upper = p + 1 + 2 * ((p as f64).sqrt() as u64) + 1;
            for x in 0..p {
                for g in c.points_with_x(x) {
                    let ord = bsgs_order(&c, g, n_upper);
                    // ord(g) divides n_enum; for these curves check the BSGS
                    // value divides the enumerated order and [ord]g = O.
                    if let Some(o) = ord {
                        assert_eq!(n_enum % o, 0, "bsgs order does not divide N");
                        assert!(c.mul(o, Some(g)).is_none(), "[ord]g != O");
                    }
                }
            }
        }
    }

    /// On a prime-order curve, a generator's BSGS order equals N exactly.
    #[test]
    fn bsgs_order_on_prime_order_curve() {
        let (c, n, g) = prime_order_curve_bsgs(1019).expect("prime-order curve");
        assert_eq!(c.order_by_enumeration(), n, "bsgs N != enumerated N");
        let ord = bsgs_order(&c, g, n + 2 * ((n as f64).sqrt() as u64) + 2);
        assert_eq!(ord, Some(n), "generator order != N");
    }
}

/// Sparse Gauss-Jordan elimination over F_n. Rows are sorted lists of
/// (column, value) nonzero pairs; the augmented right-hand side lives in
/// column `cols`. Returns (rank, Option<solution>, max_row_width).
///
/// The relation matrix of a PDP decomposition system has m nonzeros per row
/// (the m box points of each relation) plus the rhs, so dense elimination
/// wastes a factor of ~cols on zeros. Sparse elimination works only on the
/// nonzeros; `max_row_width` reports the fill-in so a blowup is visible
/// rather than silent. The solution is read off the rhs of each pivot row
/// when the rank is full (Gauss-Jordan reaches reduced row echelon form).
pub fn sparse_gauss_jordan(
    rows: &mut Vec<Vec<(usize, u64)>>,
    cols: usize,
    n: u64,
) -> (usize, Option<Vec<U>>, usize) {
    let mut pivot_row = 0usize;
    let mut pivot_of_col = vec![usize::MAX; cols];
    let mut max_width = 0usize;
    for col in 0..cols {
        // find a row >= pivot_row with a nonzero in this column
        let mut pi = None;
        for i in pivot_row..rows.len() {
            if row_val(&rows[i], col).is_some() {
                pi = Some(i);
                break;
            }
        }
        let Some(pi) = pi else { continue };
        rows.swap(pivot_row, pi);
        // normalize the pivot row
        let pv = row_val(&rows[pivot_row], col).unwrap();
        if let Some(inv) = modinv(pv, n) {
            for entry in rows[pivot_row].iter_mut() {
                entry.1 = m_mul(entry.1, inv, n);
            }
        }
        pivot_of_col[col] = pivot_row;
        // eliminate this column from every other row that has it. The pivot
        // row is cloned once per pivot column so the mutable borrow of each
        // target row does not conflict.
        let pivot_clone = rows[pivot_row].clone();
        for j in 0..rows.len() {
            if j == pivot_row {
                continue;
            }
            let Some(factor) = row_val(&rows[j], col) else {
                continue;
            };
            if factor == 0 {
                continue;
            }
            merge_row(&mut rows[j], &pivot_clone, factor, n);
            max_width = max_width.max(rows[j].len());
        }
        pivot_row += 1;
        if pivot_row == cols {
            break;
        }
    }
    let rank = pivot_row;
    let solution = if rank == cols {
        let mut x = vec![0u64; cols];
        for col in 0..cols {
            let pr = pivot_of_col[col];
            x[col] = row_val(&rows[pr], cols).unwrap_or(0);
        }
        Some(x)
    } else {
        None
    };
    (rank, solution, max_width)
}

/// Value of column `c` in a sparse row (None if absent). Sparse rows never
/// store zeros, so no filtering is needed.
fn row_val(row: &[(usize, u64)], c: usize) -> Option<u64> {
    row.binary_search_by(|&(cc, _)| cc.cmp(&c))
        .ok()
        .map(|i| row[i].1)
}

/// target -= factor * pivot (both sorted sparse lists), keeping sorted and
/// dropping zeros. `pivot` already has its pivot column normalized to 1.
fn merge_row(target: &mut Vec<(usize, u64)>, pivot: &[(usize, u64)], factor: u64, n: u64) {
    // Build a merged map: for each column, target[c] - factor*pivot[c].
    let mut result: Vec<(usize, u64)> = Vec::with_capacity(target.len() + pivot.len());
    let (mut i, mut j) = (0, 0);
    while i < target.len() || j < pivot.len() {
        let c = if i < target.len() && (j >= pivot.len() || target[i].0 <= pivot[j].0) {
            let c = target[i].0;
            let tv = target[i].1;
            let pv = if j < pivot.len() && pivot[j].0 == c {
                pivot[j].1
            } else {
                0
            };
            let v = m_sub(tv, m_mul(factor, pv, n), n);
            if v % n != 0 {
                result.push((c, v));
            }
            i += 1;
            if j < pivot.len() && pivot[j].0 == c {
                j += 1;
            }
            c
        } else {
            let c = pivot[j].0;
            let v = m_sub(0, m_mul(factor, pivot[j].1, n), n);
            if v % n != 0 {
                result.push((c, v));
            }
            j += 1;
            c
        };
        let _ = c;
    }
    *target = result;
}

#[cfg(test)]
mod sparse_tests {
    use super::*;

    /// Sparse Gauss-Jordan rank must agree with the dense echelon on random
    /// matrices, and recover the planted solution on a full-rank system.
    #[test]
    fn sparse_rank_matches_dense_and_solves() {
        let n = 1009u64;
        let mut seed = 987654321u64;
        let mut rng = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            seed >> 11
        };
        for trial in 0..30 {
            let cols = 4 + (rng() % 8) as usize;
            let rows = cols + (rng() % 10) as usize;
            // dense rows for the echelon, sparse rows for the sparse version
            let mut dense: Vec<Vec<U>> = Vec::new();
            let mut sparse: Vec<Vec<(usize, u64)>> = Vec::new();
            for _ in 0..rows {
                let mut dr = vec![0u64; cols + 1];
                let mut sr: Vec<(usize, u64)> = Vec::new();
                let nnz = 1 + (rng() % (cols as u64 + 1));
                let mut placed = 0;
                for _ in 0..nnz {
                    let c = (rng() % cols as u64) as usize;
                    if !sr.iter().any(|&(cc, _)| cc == c) {
                        let v = 1 + rng() % (n - 1);
                        dr[c] = v;
                        sr.push((c, v));
                        placed += 1;
                    }
                }
                let _ = placed;
                // rhs
                let rhs = rng() % n;
                dr[cols] = rhs;
                // sparse rows must be sorted by column for row_val/merge_row
                sr.sort_by_key(|&(c, _)| c);
                dense.push(dr);
                sparse.push(sr);
            }
            let mut dwork = dense.clone();
            let drank = echelon(&mut dwork, cols, n);
            let (srank, _sol, _width) = sparse_gauss_jordan(&mut sparse, cols, n);
            assert_eq!(drank, srank, "trial {}: sparse rank != dense rank", trial);
        }
    }

    /// A planted full-rank system: sparse solve must recover the plant.
    #[test]
    fn sparse_solves_planted_system() {
        let n = 1009u64;
        let cols = 6;
        let x: Vec<U> = vec![7, 123, 456, 789, 999, 42];
        let mut sparse: Vec<Vec<(usize, u64)>> = Vec::new();
        // unit rows first (guarantee full rank), then random consistent rows
        for i in 0..cols {
            let mut r = vec![(i, 1u64)];
            r.push((cols, x[i]));
            sparse.push(r);
        }
        let mut seed = 13579u64;
        for _ in 0..8 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let mut r: Vec<(usize, u64)> = Vec::new();
            let mut lhs = 0u64;
            for c in 0..cols {
                let v = 1 + (seed >> 11) % (n - 1);
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                if (seed >> 11) % 3 != 0 {
                    r.push((c, v));
                    lhs = m_add(lhs, m_mul(v, x[c], n), n);
                }
            }
            r.push((cols, lhs));
            sparse.push(r);
        }
        let (rank, sol, _width) = sparse_gauss_jordan(&mut sparse, cols, n);
        assert_eq!(rank, cols, "planted system must be full rank");
        let sol = sol.expect("full rank must solve");
        assert_eq!(sol, x, "sparse solution != planted");
    }
}
