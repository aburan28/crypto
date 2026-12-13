//! Thomae fourth roots in `F_{p^4}` of a Rosenhain model of
//! Cosset–Robert Example 4.4. `[pcc:unverified]`.
//! Formulae: eprint 2011/143 §5.1–5.2; PR #7669 `n_need_fp4=128`.

use hecdlp_bad_isogeny_class_20261209::{nonsquare, squares_table};
use hecdlp_cosset_33_20261210::{ISO_TARGETS, SYM_CONTROLS};
use hecdlp_cosset_33_exec_20261210::{
    example44_mumford_order3, ker_f_tuples, lab_affine_double, lambda_times_swapped_double, proj_eq,
    EX44_DOUBLE_P, EX44_IMAGE_NULL, EX44_NULL, EX44_PT_P, EX44_PT_PQ, EX44_PT_Q, Th,
};
use hecdlp_cosset_fp6_20261210::ModelCossetFp6;
use hecdlp_cosset_level4_20261210::{even_proj, riemann4_n4_double, Th16, EVEN, ODD};
use hecdlp_fp2_2torsion_20261209::{roots_fp2, Fp2, E};
use std::sync::OnceLock;

pub use hecdlp_cosset_33_exec_20261210::{sample_monomial_paper, EX44_P as EX44_PRIME};

pub const STUDY: &str = "hecdlp_cosset_fp4_20261210";
pub const MASTER_SEED_HEX: &str =
    "2b3220faacc1806558828568d8755381a8a263276026912c7897ec78fb3cf29b";
pub const ARM_A_U64: u64 = 2_027_678_825_298_179_098;
pub const ARM_B_U64: u64 = 6_885_489_090_116_424_082;
pub const HOLDOUT_U64: u64 = 17_881_436_529_552_311_084;

/// `a0 + a1 z` with `z² = δ`, `δ` nonsquare in `F_{p²}`.
pub type F4 = (E, E);

#[derive(Clone, Copy, Debug)]
pub struct Fp4 {
    pub f: Fp2,
    pub delta: E,
    ns: F4,
}

impl Fp4 {
    pub fn new(f: Fp2) -> Self {
        let mut delta = f.one();
        let mut found = false;
        for x in 0..f.p {
            for y in 0..f.p {
                let cand = (x, y);
                if f.is_zero(cand) {
                    continue;
                }
                if f.sqrt(cand).is_none() {
                    delta = cand;
                    found = true;
                    break;
                }
            }
            if found {
                break;
            }
        }
        assert!(found, "no nonsquare in F_p2");
        let mut k = Fp4 {
            f,
            delta,
            ns: (f.zero(), f.one()),
        };
        k.ns = k.find_nonsquare();
        k
    }
    pub fn zero(self) -> F4 {
        (self.f.zero(), self.f.zero())
    }
    pub fn one(self) -> F4 {
        (self.f.one(), self.f.zero())
    }
    pub fn embed2(self, a: E) -> F4 {
        (a, self.f.zero())
    }
    pub fn embed(self, n: u64) -> F4 {
        self.embed2(self.f.embed(n))
    }
    pub fn is_zero(self, a: F4) -> bool {
        self.f.is_zero(a.0) && self.f.is_zero(a.1)
    }
    pub fn in_fp2(self, a: F4) -> bool {
        self.f.is_zero(a.1)
    }
    pub fn in_fp(self, a: F4) -> bool {
        self.in_fp2(a) && a.0 .1 == 0
    }
    pub fn add(self, a: F4, b: F4) -> F4 {
        (self.f.add(a.0, b.0), self.f.add(a.1, b.1))
    }
    pub fn sub(self, a: F4, b: F4) -> F4 {
        (self.f.sub(a.0, b.0), self.f.sub(a.1, b.1))
    }
    pub fn neg(self, a: F4) -> F4 {
        (self.f.neg(a.0), self.f.neg(a.1))
    }
    pub fn mul(self, a: F4, b: F4) -> F4 {
        let ac = self.f.mul(a.0, b.0);
        let bd = self.f.mul(a.1, b.1);
        let c0 = self.f.add(ac, self.f.mul(bd, self.delta));
        let c1 = self.f.add(self.f.mul(a.0, b.1), self.f.mul(a.1, b.0));
        (c0, c1)
    }
    pub fn sq(self, a: F4) -> F4 {
        self.mul(a, a)
    }
    pub fn pow(self, mut b: F4, mut e: u128) -> F4 {
        let mut r = self.one();
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, b);
            }
            b = self.sq(b);
            e >>= 1;
        }
        r
    }
    pub fn inv(self, a: F4) -> F4 {
        let q = (self.f.p as u128).pow(4);
        self.pow(a, q - 2)
    }
    pub fn div(self, a: F4, b: F4) -> F4 {
        self.mul(a, self.inv(b))
    }
    fn q(self) -> u128 {
        (self.f.p as u128).pow(4)
    }
    pub fn is_qr(self, a: F4) -> bool {
        if self.is_zero(a) {
            return true;
        }
        self.pow(a, (self.q() - 1) / 2) == self.one()
    }
    fn find_nonsquare(self) -> F4 {
        let f = self.f;
        let z = (f.zero(), f.one());
        if !self.is_qr(z) {
            return z;
        }
        for i in 0..f.p {
            for j in 0..f.p {
                let cand = (f.embed(i), (j, 0));
                if self.is_zero(cand) {
                    continue;
                }
                if !self.is_qr(cand) {
                    return cand;
                }
            }
        }
        for i in 0..f.p {
            let cand = (f.embed(i), f.one());
            if !self.is_qr(cand) {
                return cand;
            }
        }
        panic!("no nonsquare in F_p4");
    }
    /// Tonelli–Shanks in `F_{p^4}`.
    pub fn sqrt(self, a: F4) -> Option<F4> {
        if self.is_zero(a) {
            return Some(a);
        }
        if !self.is_qr(a) {
            return None;
        }
        let q = self.q();
        let mut qm1 = q - 1;
        let mut s = 0u32;
        while qm1 % 2 == 0 {
            qm1 /= 2;
            s += 1;
        }
        let m = qm1;
        let z = self.ns;
        let mut c = self.pow(z, m);
        let mut t = self.pow(a, m);
        let mut r = self.pow(a, (m + 1) / 2);
        let mut guard = 0u32;
        while t != self.one() {
            guard += 1;
            if guard > s + 2 {
                return None;
            }
            let mut i = 1u32;
            let mut t2i = self.sq(t);
            while t2i != self.one() {
                t2i = self.sq(t2i);
                i += 1;
                if i == s {
                    return None;
                }
            }
            let b = self.pow(c, 1u128 << (s - i - 1));
            r = self.mul(r, b);
            c = self.sq(b);
            t = self.mul(t, c);
            s = i;
        }
        Some(r)
    }
    pub fn fourth_roots(self, a: F4) -> Vec<F4> {
        let Some(s) = self.sqrt(a) else {
            return Vec::new();
        };
        let mut out = Vec::new();
        for t in [s, self.neg(s)] {
            if let Some(r) = self.sqrt(t) {
                out.push(r);
                let n = self.neg(r);
                if n != r {
                    out.push(n);
                }
            }
        }
        out.sort_by_key(|e| (e.0 .0, e.0 .1, e.1 .0, e.1 .1));
        out.dedup();
        out
    }
}

const EX44_POLY: [u64; 6] = [0, 16, 95, 24, 82, 1];
const EX44_U: [u64; 3] = [28, 53, 1];
const EX44_V: [u64; 2] = [0, 29];
const U_MASK: u8 = 0b10101;
const FULL_MASK: u8 = 0b11111;
const ETA: [(u8, u8, u8, u8); 6] = [
    (0, 0, 0, 0),
    (1, 0, 0, 0),
    (1, 0, 1, 0),
    (0, 1, 1, 0),
    (0, 1, 1, 1),
    (0, 0, 1, 1),
];
const VARIANTS: [u8; 3] = [0, 1, 2];

fn mul_p(p: u64, a: u64, b: u64) -> u64 {
    (a * b) % p
}
fn add_p(p: u64, a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}
fn sub_p(p: u64, a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

fn eval_poly(f: Fp2, poly: &[u64], x: E) -> E {
    let mut acc = f.zero();
    let mut xp = f.one();
    for &c in poly {
        acc = f.add(acc, f.mul(f.embed(c), xp));
        xp = f.mul(xp, x);
    }
    acc
}

fn char_of(mask: u8) -> (u8, u8, u8, u8) {
    let mut a1 = 0u8;
    let mut a2 = 0u8;
    let mut b1 = 0u8;
    let mut b2 = 0u8;
    for (bit, e) in ETA.iter().enumerate().skip(1) {
        if mask & (1 << (bit - 1)) != 0 {
            a1 ^= e.0;
            a2 ^= e.1;
            b1 ^= e.2;
            b2 ^= e.3;
        }
    }
    (a1, a2, b1, b2)
}

pub fn dupont_of_mask(mask: u8) -> usize {
    let (a1, a2, b1, b2) = char_of(mask ^ U_MASK);
    (8 * a2 + 4 * a1 + 2 * b2 + b1) as usize
}

fn mumford_points(f: Fp2) -> Option<((E, E), (E, E))> {
    let ur: Vec<E> = roots_fp2(
        f,
        &[f.embed(EX44_U[0]), f.embed(EX44_U[1]), f.embed(EX44_U[2])],
    );
    if ur.len() != 2 {
        return None;
    }
    let y = |x: E| eval_poly(f, &EX44_V, x);
    let p1 = (ur[0], y(ur[0]));
    let p2 = (ur[1], y(ur[1]));
    let fx1 = eval_poly(f, &EX44_POLY, p1.0);
    let fx2 = eval_poly(f, &EX44_POLY, p2.0);
    if f.sq(p1.1) != fx1 || f.sq(p2.1) != fx2 {
        return None;
    }
    Some((p1, p2))
}

pub fn fundamental_squares(p: u64, n: Th) -> Th16 {
    let mut out = [0u64; 16];
    for a in 0..4usize {
        for b in 0..4usize {
            let (a1, a2, b1, b2) = (a & 1, a >> 1, b & 1, b >> 1);
            let mut s = 0u64;
            for c1 in 0..2usize {
                for c2 in 0..2usize {
                    let ci = 2 * c1 + c2;
                    let cai = 2 * (c1 ^ a1) + (c2 ^ a2);
                    let t = mul_p(p, n[ci], n[cai]);
                    s = if (b1 * c1 + b2 * c2) % 2 == 1 {
                        sub_p(p, s, t)
                    } else {
                        add_p(p, s, t)
                    };
                }
            }
            out[b1 + 2 * b2 + 4 * a1 + 8 * a2] = s;
        }
    }
    out
}

fn r4(f: Fp2, lam: E, mu: E, nu: E) -> Option<E> {
    let den = f.mul(lam, nu);
    if f.is_zero(den) {
        return None;
    }
    Some(f.div(mu, den))
}

fn r1(f: Fp2, lam: E, mu: E, nu: E) -> Option<E> {
    let num = f.mul(mu, f.mul(f.sub(nu, f.one()), f.sub(lam, f.one())));
    let den = f.mul(f.mul(lam, nu), f.sub(mu, f.one()));
    if f.is_zero(den) {
        return None;
    }
    Some(f.div(num, den))
}

fn r2(f: Fp2, lam: E, mu: E, nu: E) -> Option<E> {
    let num = f.mul(mu, f.mul(f.sub(lam, f.one()), f.sub(nu, mu)));
    let den = f.mul(lam, f.mul(f.sub(mu, f.one()), f.sub(nu, lam)));
    if f.is_zero(den) {
        return None;
    }
    Some(f.div(num, den))
}

fn r8(f: Fp2, lam: E, mu: E, nu: E, var: u8) -> Option<E> {
    let nbase = f.mul(mu, f.mul(f.sub(nu, f.one()), f.sub(lam, mu)));
    let den_lv = f.mul(
        f.mul(lam, nu),
        f.mul(f.sub(mu, f.one()), f.sub(lam, nu)),
    );
    let den_v = f.mul(nu, f.mul(f.sub(mu, f.one()), f.sub(lam, nu)));
    match var {
        0 => {
            if f.is_zero(den_lv) {
                None
            } else {
                Some(f.div(nbase, den_lv))
            }
        }
        1 => {
            if f.is_zero(den_v) {
                None
            } else {
                Some(f.div(nbase, den_v))
            }
        }
        2 => {
            if f.is_zero(den_v) {
                None
            } else {
                Some(f.div(f.mul(mu, nbase), den_v))
            }
        }
        _ => None,
    }
}

fn reconstruct_squares(k: Fp4, th: [F4; 16], lam: E, mu: E, nu: E) -> Option<[F4; 16]> {
    let f = k.f;
    if k.is_zero(th[0]) || k.is_zero(th[1]) || f.is_zero(lam) || f.is_zero(nu) {
        return None;
    }
    let mut sq = [k.zero(); 16];
    for i in EVEN {
        sq[i] = k.sq(th[i]);
    }
    if k.is_zero(sq[4]) {
        return None;
    }
    let nu4 = k.embed2(nu);
    let lam4 = k.embed2(lam);
    sq[6] = k.div(k.mul(sq[0], sq[2]), k.mul(nu4, sq[4]));
    sq[12] = k.div(k.mul(sq[0], sq[8]), k.mul(lam4, sq[4]));
    if k.is_zero(sq[1]) {
        return None;
    }
    sq[3] = k.div(
        k.mul(k.embed2(f.sub(nu, f.one())), k.mul(sq[4], sq[6])),
        sq[1],
    );
    sq[9] = k.div(
        k.mul(k.embed2(f.sub(lam, f.one())), k.mul(sq[4], sq[12])),
        sq[1],
    );
    if k.is_zero(sq[12]) {
        return None;
    }
    let num15 = k.sub(k.mul(sq[0], sq[3]), k.mul(sq[1], sq[2]));
    sq[15] = k.div(num15, sq[12]);
    let _ = mu;
    Some(sq)
}

fn inverse_rosenhain(k: Fp4, sq: &[F4; 16]) -> Option<(F4, F4, F4)> {
    let den_l = k.mul(sq[4], sq[12]);
    let den_m = k.mul(sq[12], sq[6]);
    let den_n = k.mul(sq[6], sq[4]);
    if k.is_zero(den_l) || k.is_zero(den_m) || k.is_zero(den_n) {
        return None;
    }
    let lam = k.div(k.mul(sq[0], sq[8]), den_l);
    let mu = k.div(k.mul(sq[8], sq[2]), den_m);
    let nu = k.div(k.mul(sq[2], sq[0]), den_n);
    Some((lam, mu, nu))
}

fn squares_proj_eq(k: Fp4, a: &[F4; 16], b: &[u64; 16]) -> bool {
    let mut ratio: Option<F4> = None;
    for &i in &EVEN {
        let ai = a[i];
        let bi = k.embed(b[i]);
        if k.is_zero(ai) {
            if !k.is_zero(bi) {
                return false;
            }
            continue;
        }
        if k.is_zero(bi) {
            return false;
        }
        let r = k.div(ai, bi);
        match ratio {
            None => ratio = Some(r),
            Some(old) if old != r => return false,
            _ => {}
        }
    }
    for &i in &ODD {
        if !k.is_zero(a[i]) || b[i] != 0 {
            return false;
        }
    }
    ratio.is_some()
}

fn fp2_fourth_roots(f: Fp2, a: E) -> Vec<E> {
    let Some(s) = f.sqrt(a) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for t in [s, f.neg(s)] {
        if let Some(r) = f.sqrt(t) {
            out.push(r);
            let n = f.neg(r);
            if n != r {
                out.push(n);
            }
        }
    }
    out.sort_by_key(|e| (e.0, e.1));
    out.dedup();
    out
}

fn f_odd(k: Fp4, null: [F4; 16], i: usize, sqrt_a21: F4) -> Option<F4> {
    if k.is_zero(sqrt_a21) {
        return None;
    }
    let invs = k.inv(sqrt_a21);
    let th = |j: usize| null[j];
    let val = match i {
        1 => {
            let num = k.mul(k.mul(th(0), th(4)), k.mul(th(6), th(12)));
            let den = k.mul(k.mul(th(1), th(3)), k.mul(th(9), th(15)));
            if k.is_zero(den) {
                return None;
            }
            k.mul(k.neg(invs), k.div(num, den))
        }
        2 => {
            let num = k.mul(k.mul(th(4), th(6)), th(12));
            let den = k.mul(k.mul(th(2), th(8)), th(15));
            if k.is_zero(den) {
                return None;
            }
            k.mul(k.neg(invs), k.div(num, den))
        }
        3 => {
            let num = k.mul(th(0), th(6));
            let den = k.mul(th(2), th(3));
            if k.is_zero(den) {
                return None;
            }
            k.mul(k.neg(invs), k.div(num, den))
        }
        4 => {
            if k.is_zero(th(1)) {
                return None;
            }
            k.mul(invs, k.div(th(4), th(1)))
        }
        5 => {
            let num = k.mul(th(0), th(12));
            let den = k.mul(th(8), th(9));
            if k.is_zero(den) {
                return None;
            }
            k.mul(k.neg(invs), k.div(num, den))
        }
        _ => return None,
    };
    Some(val)
}

fn f_empty(k: Fp4, null: [F4; 16], sqrt_a21: F4) -> Option<F4> {
    if k.is_zero(sqrt_a21) {
        return None;
    }
    let invs3 = k.inv(k.mul(sqrt_a21, k.sq(sqrt_a21)));
    let th = |i: usize| null[i];
    let num = k.mul(k.sq(th(4)), k.mul(k.sq(th(6)), k.sq(th(12))));
    let den = k.mul(
        k.mul(k.mul(th(1), th(2)), k.mul(th(3), th(8))),
        k.mul(th(9), th(15)),
    );
    if k.is_zero(den) {
        return None;
    }
    Some(k.mul(k.neg(invs3), k.div(num, den)))
}

fn even_mask(bits: u8) -> bool {
    bits.count_ones() == 3
}

#[allow(clippy::too_many_arguments)]
fn fill_point(
    k: Fp4,
    roots: &[E; 5],
    p1: (E, E),
    p2: (E, E),
    null: [F4; 16],
    tsign: u8,
    c12: F4,
    sqrt_a21: F4,
    u_poly: &[E; 3],
) -> Option<[F4; 16]> {
    let f = k.f;
    let mut tk = [k.zero(); 6];
    for i in 1..=5 {
        let uak = f.add(
            u_poly[0],
            f.add(
                f.mul(u_poly[1], roots[i - 1]),
                f.mul(u_poly[2], f.sq(roots[i - 1])),
            ),
        );
        let s = k.sqrt(k.embed2(uak))?;
        tk[i] = if (tsign >> (i - 1)) & 1 == 1 {
            k.neg(s)
        } else {
            s
        };
    }
    let fe = f_empty(k, null, sqrt_a21)?;
    if k.is_zero(fe) {
        return None;
    }
    let mut th = [k.zero(); 16];
    th[dupont_of_mask(FULL_MASK)] = k.div(k.one(), fe);
    for (i, tk_i) in tk.iter().enumerate().skip(1) {
        let fk = f_odd(k, null, i, sqrt_a21)?;
        if k.is_zero(fk) {
            return None;
        }
        let mask = 1u8 << (i - 1);
        th[dupont_of_mask(mask)] = k.div(*tk_i, fk);
    }
    for bits in 0u8..=FULL_MASK {
        if !even_mask(bits) {
            continue;
        }
        let idx = dupont_of_mask(bits);
        let th_idx = null[idx];
        if k.is_zero(th_idx) {
            return None;
        }
        let fa = k.div(null[0], th_idx);
        if k.is_zero(fa) {
            return None;
        }
        let comp = FULL_MASK ^ bits;
        let mut pair = Vec::new();
        for j in 0..5 {
            if comp & (1 << j) != 0 {
                pair.push(j);
            }
        }
        if pair.len() != 2 {
            return None;
        }
        let al = roots[pair[0]];
        let am = roots[pair[1]];
        let y = hecdlp_cosset_a4_20261210::y_lm(f, p1, p2, al, am)?;
        let tl = tk[pair[0] + 1];
        let tm = tk[pair[1] + 1];
        if k.is_zero(tl) || k.is_zero(tm) || k.is_zero(c12) {
            return None;
        }
        let tlm = k.div(k.embed2(y), k.mul(c12, k.mul(tl, tm)));
        th[idx] = k.div(tlm, fa);
    }
    Some(th)
}

fn hits_p(p: u64, e: Th) -> bool {
    proj_eq(p, e, EX44_PT_P)
        || proj_eq(p, e, [EX44_PT_P[0], EX44_PT_P[2], EX44_PT_P[1], EX44_PT_P[3]])
}

fn hits_double(p: u64, e: Th) -> bool {
    proj_eq(p, e, EX44_DOUBLE_P)
        || proj_eq(
            p,
            e,
            [EX44_DOUBLE_P[0], EX44_DOUBLE_P[2], EX44_DOUBLE_P[1], EX44_DOUBLE_P[3]],
        )
        || proj_eq(p, e, EX44_PT_P)
}

fn th16_to_fp(k: Fp4, x: [F4; 16]) -> Option<Th16> {
    let mut o = [0u64; 16];
    for i in 0..16 {
        if !k.in_fp(x[i]) {
            return None;
        }
        o[i] = x[i].0 .0;
    }
    Some(o)
}

fn affine_phi(f: Fp2, x: E, a0: E, alpha: E) -> E {
    f.mul(alpha, f.sub(x, a0))
}

fn map_point_affine(f: Fp2, pt: (E, E), a0: E, alpha: E) -> (E, E) {
    (affine_phi(f, pt.0, a0, alpha), pt.1)
}

fn rosenhain_poly(f: Fp2, lam: E, mu: E, nu: E) -> [E; 6] {
    let roots = [f.zero(), f.one(), lam, mu, nu];
    let mut acc = vec![f.one()];
    for r in roots {
        let mut nxt = vec![f.zero(); acc.len() + 1];
        for (i, &c) in acc.iter().enumerate() {
            nxt[i] = f.add(nxt[i], f.neg(f.mul(c, r)));
            nxt[i + 1] = f.add(nxt[i + 1], c);
        }
        acc = nxt;
    }
    let mut poly = [f.zero(); 6];
    for (i, &c) in acc.iter().enumerate() {
        if i < 6 {
            poly[i] = c;
        }
    }
    poly
}

fn twist_k(f: Fp2, p1: (E, E), p2: (E, E), poly: &[E; 6]) -> Option<E> {
    let fx1 = eval_poly_e(f, poly, p1.0);
    let fx2 = eval_poly_e(f, poly, p2.0);
    if f.is_zero(fx1) || f.is_zero(fx2) {
        return None;
    }
    let k1 = f.div(f.sq(p1.1), fx1);
    let k2 = f.div(f.sq(p2.1), fx2);
    if k1 != k2 {
        return None;
    }
    Some(k1)
}

fn eval_poly_e(f: Fp2, poly: &[E], x: E) -> E {
    let mut acc = f.zero();
    let mut xp = f.one();
    for &c in poly {
        acc = f.add(acc, f.mul(c, xp));
        xp = f.mul(xp, x);
    }
    acc
}

fn both_sqrts(k: Fp4, a: F4) -> Vec<F4> {
    match k.sqrt(a) {
        None => Vec::new(),
        Some(s) if k.is_zero(s) => vec![s],
        Some(s) => {
            let n = k.neg(s);
            vec![s, n]
        }
    }
}

fn apply_remaining_signs(k: Fp4, mut th: [F4; 16], sq: &[F4; 16], signs: u8) -> Option<[F4; 16]> {
    const REST: [usize; 5] = [3, 6, 9, 12, 15];
    for (i, &idx) in REST.iter().enumerate() {
        let roots = both_sqrts(k, sq[idx]);
        if roots.is_empty() {
            return None;
        }
        let j = if (signs >> i) & 1 == 1 && roots.len() > 1 {
            1
        } else {
            0
        };
        th[idx] = roots[j];
    }
    Some(th)
}

#[derive(Clone, Debug, Default)]
pub struct Fp4Ctrl {
    pub n_roots_fp2: usize,
    pub n_roots_fp: usize,
    pub points_ok: bool,
    pub ylm_ok: bool,
    pub n_models: usize,
    pub n_numberings: usize,
    pub n_twist_fail: usize,
    pub n_qr: usize,
    pub n_fp4: usize,
    pub n_need_fp8: usize,
    pub n_rosenhain: usize,
    pub n_null_hits: usize,
    pub n_p_hits: usize,
    pub n_double_hits: usize,
    pub variant_hit: Option<u8>,
    pub p_hit: Option<String>,
    pub double_hit: Option<String>,
    pub missing: &'static str,
}

pub fn thomae_example44() -> Fp4Ctrl {
    let p = EX44_PRIME;
    let is_sq = squares_table(p);
    let nr = nonsquare(p, &is_sq);
    let f = Fp2::new(p, nr);
    let k = Fp4::new(f);
    let mut ctrl = Fp4Ctrl {
        n_models: 120,
        missing: "uninitialized",
        ..Fp4Ctrl::default()
    };
    let curve_e: Vec<E> = EX44_POLY.iter().map(|&c| f.embed(c)).collect();
    let base = roots_fp2(f, &curve_e);
    ctrl.n_roots_fp2 = base.len();
    ctrl.n_roots_fp = base.iter().filter(|x| x.1 == 0).count();
    ctrl.ylm_ok = hecdlp_cosset_a4_20261210::h_ylm();
    let Some((pt1, pt2)) = mumford_points(f) else {
        ctrl.missing = "Example 4.4 Mumford P does not give two affine points";
        return ctrl;
    };
    ctrl.points_ok = true;
    if base.len() != 5 {
        ctrl.missing = "Example 4.4 quintic does not split over F_p2";
        return ctrl;
    }
    let mut n_distinct = 0usize;
    for i in 0..5 {
        if (0..i).all(|j| base[j] != base[i]) {
            n_distinct += 1;
        }
    }
    if n_distinct != 5 {
        ctrl.missing = "Example 4.4 quintic roots are not five distinct F_p2 elements";
        return ctrl;
    }
    let target_sq = fundamental_squares(p, EX44_NULL);
    let idx = [0usize, 1, 2, 3, 4];
    'models: for &i0 in &idx {
        for &i1 in &idx {
            if i1 == i0 {
                continue;
            }
            {
                let mut rest = Vec::new();
                for &j in &idx {
                    if j != i0 && j != i1 {
                        rest.push(j);
                    }
                }
                if rest.len() != 3 {
                    continue;
                }
                let a0 = base[i0];
                let a1 = base[i1];
                let den_a = f.sub(a1, a0);
                if f.is_zero(den_a) {
                    continue;
                }
                let alpha = f.inv(den_a);
                if f.is_zero(alpha) {
                    continue;
                }
                let q1 = map_point_affine(f, pt1, a0, alpha);
                let q2 = map_point_affine(f, pt2, a0, alpha);
                let mut perm = [0usize, 1, 2];
                loop {
                    let lam = affine_phi(f, base[rest[perm[0]]], a0, alpha);
                    let mu = affine_phi(f, base[rest[perm[1]]], a0, alpha);
                    let nu = affine_phi(f, base[rest[perm[2]]], a0, alpha);
                    if f.is_zero(lam)
                        || f.is_zero(mu)
                        || f.is_zero(nu)
                        || lam == mu
                        || lam == nu
                        || mu == nu
                        || lam == f.one()
                        || mu == f.one()
                        || nu == f.one()
                    {
                        if !next_perm3(&mut perm) {
                            break;
                        }
                        continue;
                    }
                    ctrl.n_numberings += 1;
                    let mut ros1 = None;
                    let mut ros2 = None;
                    let mut u_poly = [f.zero(); 3];
                    let rpoly = rosenhain_poly(f, lam, mu, nu);
                    if let Some(tw) = twist_k(f, q1, q2, &rpoly) {
                        if let Some(sk) = f.sqrt(tw) {
                            let r1p = (q1.0, f.div(q1.1, sk));
                            let r2p = (q2.0, f.div(q2.1, sk));
                            u_poly = [
                                f.mul(r1p.0, r2p.0),
                                f.neg(f.add(r1p.0, r2p.0)),
                                f.one(),
                            ];
                            ros1 = Some(r1p);
                            ros2 = Some(r2p);
                        } else {
                            ctrl.n_twist_fail += 1;
                        }
                    } else {
                        ctrl.n_twist_fail += 1;
                    }
                    let roots = [f.zero(), f.one(), lam, mu, nu];
                    for var in VARIANTS {
                        let Some(p4) = r4(f, lam, mu, nu) else {
                            continue;
                        };
                        let Some(p1v) = r1(f, lam, mu, nu) else {
                            continue;
                        };
                        let Some(p2v) = r2(f, lam, mu, nu) else {
                            continue;
                        };
                        let Some(p8) = r8(f, lam, mu, nu, var) else {
                            continue;
                        };
                        let r4_2 = fp2_fourth_roots(f, p4);
                        let r1_2 = fp2_fourth_roots(f, p1v);
                        let r2_2 = fp2_fourth_roots(f, p2v);
                        let r8_2 = fp2_fourth_roots(f, p8);
                        let fp2_ok = !r4_2.is_empty()
                            && !r1_2.is_empty()
                            && !r2_2.is_empty()
                            && !r8_2.is_empty();
                        let fr4 = if r4_2.is_empty() {
                            k.fourth_roots(k.embed2(p4))
                        } else {
                            r4_2.iter().map(|&x| k.embed2(x)).collect()
                        };
                        let fr1 = if r1_2.is_empty() {
                            k.fourth_roots(k.embed2(p1v))
                        } else {
                            r1_2.iter().map(|&x| k.embed2(x)).collect()
                        };
                        let fr2 = if r2_2.is_empty() {
                            k.fourth_roots(k.embed2(p2v))
                        } else {
                            r2_2.iter().map(|&x| k.embed2(x)).collect()
                        };
                        let fr8 = if r8_2.is_empty() {
                            k.fourth_roots(k.embed2(p8))
                        } else {
                            r8_2.iter().map(|&x| k.embed2(x)).collect()
                        };
                        if fr4.is_empty() || fr1.is_empty() || fr2.is_empty() || fr8.is_empty() {
                            ctrl.n_need_fp8 += 1;
                            continue;
                        }
                        if fp2_ok {
                            ctrl.n_qr += 1;
                        } else {
                            ctrl.n_fp4 += 1;
                        }
                        for &t4 in &fr4 {
                            for &t1 in &fr1 {
                                for &t2 in &fr2 {
                                    for &t8 in &fr8 {
                                        let mut th = [k.zero(); 16];
                                        th[0] = k.one();
                                        th[1] = t1;
                                        th[2] = t2;
                                        th[4] = t4;
                                        th[8] = t8;
                                        let Some(sq) = reconstruct_squares(k, th, lam, mu, nu)
                                        else {
                                            continue;
                                        };
                                        let Some((il, im, inn)) = inverse_rosenhain(k, &sq) else {
                                            continue;
                                        };
                                        if il != k.embed2(lam)
                                            || im != k.embed2(mu)
                                            || inn != k.embed2(nu)
                                        {
                                            continue;
                                        }
                                        ctrl.n_rosenhain += 1;
                                        if squares_proj_eq(k, &sq, &target_sq) {
                                            ctrl.n_null_hits += 1;
                                            if ctrl.variant_hit.is_none() {
                                                ctrl.variant_hit = Some(var);
                                            }
                                            if ctrl.n_null_hits > 32 || ctrl.n_double_hits > 0 {
                                                continue;
                                            }
                                            let (Some(r1p), Some(r2p)) = (ros1, ros2) else {
                                                continue;
                                            };
                                            for signs in 0..32u8 {
                                                let Some(null) =
                                                    apply_remaining_signs(k, th, &sq, signs)
                                                else {
                                                    continue;
                                                };
                                                for tsign in 0..32u8 {
                                                    for csign in [k.one(), k.neg(k.one())] {
                                                        let Some(pt) = fill_point(
                                                            k, &roots, r1p, r2p, null, tsign,
                                                            csign, k.one(), &u_poly,
                                                        ) else {
                                                            continue;
                                                        };
                                                        let Some(pt_fp) = th16_to_fp(k, pt) else {
                                                            continue;
                                                        };
                                                        let ep = even_proj(pt_fp);
                                                        if hits_p(p, ep) {
                                                            ctrl.n_p_hits += 1;
                                                            if ctrl.p_hit.is_none() {
                                                                ctrl.p_hit = Some(format!(
                                                                    "var{var}-s{signs}-t{tsign}-P:{ep:?}"
                                                                ));
                                                            }
                                                            if ctrl.n_p_hits <= 32 {
                                                                if let Some(nl) = th16_to_fp(k, null)
                                                                {
                                                                    if let Some(dbl) =
                                                                        riemann4_n4_double(p, nl, pt_fp)
                                                                    {
                                                                        let de = even_proj(dbl);
                                                                        if hits_double(p, de) {
                                                                            ctrl.n_double_hits += 1;
                                                                            ctrl.double_hit = Some(format!(
                                                                                "var{var}-s{signs}-t{tsign}-2P:{de:?}"
                                                                            ));
                                                                            break 'models;
                                                                        }
                                                                    }
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if !next_perm3(&mut perm) {
                        break;
                    }
                }
            }
        }
    }
    if ctrl.n_double_hits > 0 {
        ctrl.missing = "Thomae A.4 recovered 2.zP; kernel 9-tuple DiffAdd of Q, P+Q still missing";
    } else if ctrl.n_p_hits > 0 {
        ctrl.missing = "Thomae A.4 16-tuple even-projects to published P; Riemann (4) double misses 2.zP";
    } else if ctrl.n_null_hits > 0 {
        ctrl.missing = "Thomae F_p4 null matches fundamental_squares; A.4 from that null misses published P";
    } else if ctrl.n_rosenhain > 0 {
        ctrl.missing = "Thomae F_p4 Rosenhain inverse holds; no 16-tuple squares match fundamental_squares of published null";
    } else if ctrl.n_fp4 > 0 {
        ctrl.missing = "Thomae fourth-roots exist in F_p4; inverse Rosenhain never recovered (lambda, mu, nu)";
    } else if ctrl.n_need_fp8 > 0 {
        ctrl.missing = "Thomae fourth-powers of Example 4.4 Rosenhain models are not QR in F_p4 (need F_p8)";
    } else if ctrl.n_numberings > 0 {
        ctrl.missing = "Rosenhain numberings exist but Thomae fourth-powers were never QR in F_p4";
    } else {
        ctrl.missing = "no Rosenhain numbering of Example 4.4 roots with distinct (0,1,lambda,mu,nu)";
    }
    ctrl
}

fn next_perm3(a: &mut [usize; 3]) -> bool {
    let mut i = 2usize;
    while i > 0 && a[i - 1] >= a[i] {
        i -= 1;
    }
    if i == 0 {
        return false;
    }
    let mut j = 2;
    while a[j] <= a[i - 1] {
        j -= 1;
    }
    a.swap(i - 1, j);
    a[i..].reverse();
    true
}

pub fn thomae_cached() -> &'static Fp4Ctrl {
    static C: OnceLock<Fp4Ctrl> = OnceLock::new();
    C.get_or_init(thomae_example44)
}

pub fn h_ylm() -> bool {
    thomae_cached().ylm_ok || hecdlp_cosset_a4_20261210::h_ylm()
}

pub fn h_thomae() -> bool {
    thomae_cached().n_null_hits > 0
}

pub fn h_fp4() -> bool {
    thomae_cached().n_fp4 > 0
}

pub fn h_rosenhain() -> bool {
    thomae_cached().n_rosenhain > 0
}

pub fn h_ctrl_double() -> bool {
    thomae_cached().n_double_hits > 0
}

pub fn h_magma() -> bool {
    std::process::Command::new("magma")
        .arg("-h")
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()
        .map(|s| s.success())
        .unwrap_or(false)
}

pub fn h_ctrl() -> bool {
    h_ctrl_double()
        && example44_alg43_image().is_some_and(|img| proj_eq(EX44_PRIME, img, EX44_IMAGE_NULL))
}

pub fn h_ctrl_identities() -> bool {
    sample_monomial_paper(EX44_PRIME) == 73
        && proj_eq(EX44_PRIME, lambda_times_swapped_double(), EX44_PT_P)
        && example44_mumford_order3()
        && ker_f_tuples()
            .iter()
            .any(|t| *t == [(0u8, 1u8), (1, 1), (1, 2), (1, 0)])
}

pub fn lab_double_matches_paper() -> bool {
    let d = lab_affine_double(EX44_PRIME, EX44_NULL, EX44_PT_P);
    proj_eq(EX44_PRIME, d, EX44_DOUBLE_P) || proj_eq(EX44_PRIME, d, EX44_PT_P)
}

pub fn example44_alg43_image() -> Option<Th> {
    let _ = (EX44_PT_Q, EX44_PT_PQ, EX44_IMAGE_NULL, EVEN, ODD);
    None
}

pub fn missing_step() -> &'static str {
    thomae_cached().missing
}

#[derive(Clone, Debug)]
pub struct ModelFp4 {
    pub p: u64,
    pub key: (i64, i64),
    pub role: &'static str,
    pub weil_jac: u64,
    pub jac_enum: u64,
    pub jac3: u64,
    pub rank3: u32,
    pub isotropic: bool,
    pub theta2: bool,
    pub n_split: usize,
    pub img_attempted: bool,
    pub img_product: bool,
    pub img_descended: bool,
    pub a4_attempted: bool,
    pub a4_ok: bool,
    pub ylm_ok: bool,
    pub missing: &'static str,
}

impl From<&ModelCossetFp6> for ModelFp4 {
    fn from(g: &ModelCossetFp6) -> Self {
        ModelFp4 {
            p: g.p,
            key: g.key,
            role: g.role,
            weil_jac: g.weil_jac,
            jac_enum: g.jac_enum,
            jac3: g.jac3,
            rank3: g.rank3,
            isotropic: g.isotropic,
            theta2: g.theta2,
            n_split: g.n_split,
            img_attempted: false,
            img_product: false,
            img_descended: false,
            a4_attempted: false,
            a4_ok: false,
            ylm_ok: false,
            missing: "",
        }
    }
}

fn attempt_img(g: &ModelCossetFp6, ctrl: &Fp4Ctrl) -> ModelFp4 {
    let mut m = ModelFp4::from(g);
    m.img_attempted = true;
    m.ylm_ok = ctrl.ylm_ok;
    if !g.kernel_ok() || !g.theta2 {
        m.missing = "not-a-kernel-or-theta2-closed";
        return m;
    }
    if ctrl.n_double_hits > 0 {
        m.a4_attempted = true;
        m.a4_ok = false;
        m.missing = "Mumford-to-level-4 theta (A.4) over F_p6 after Example 4.4 double hit";
    } else {
        m.missing = ctrl.missing;
    }
    m
}

pub fn panel_len() -> usize {
    ISO_TARGETS.len() + SYM_CONTROLS.len()
}

pub fn scan_all() -> (Vec<ModelFp4>, Vec<ModelFp4>) {
    assert_eq!(ISO_TARGETS.len(), 3);
    assert_eq!(SYM_CONTROLS.len(), 2);
    let ctrl = thomae_cached();
    let (t, c) = hecdlp_cosset_fp6_20261210::scan_all();
    let targets: Vec<_> = t.iter().map(|g| attempt_img(g, ctrl)).collect();
    let controls: Vec<_> = c
        .iter()
        .map(|g| {
            let mut m = ModelFp4::from(g);
            m.img_attempted = false;
            m.ylm_ok = ctrl.ylm_ok;
            m.missing = "symplectic-control";
            m
        })
        .collect();
    (targets, controls)
}

pub fn h_enum(rows: &[ModelFp4]) -> bool {
    rows.iter().all(|g| g.jac_enum == g.weil_jac)
}
pub fn h_pos(targets: &[ModelFp4]) -> bool {
    targets
        .iter()
        .all(|g| g.rank3 == 2 && g.isotropic && g.jac3 == 9)
}
pub fn h_neg(controls: &[ModelFp4]) -> bool {
    controls
        .iter()
        .all(|g| g.rank3 == 2 && !g.isotropic && g.role.contains("symplectic"))
}
pub fn h_theta2(targets: &[ModelFp4]) -> bool {
    targets.iter().all(|g| g.theta2 && g.n_split == 15)
}
pub fn h_a4(targets: &[ModelFp4]) -> bool {
    let att: Vec<_> = targets.iter().filter(|g| g.a4_attempted).collect();
    !att.is_empty() && att.iter().all(|g| g.a4_ok)
}
pub fn h_img(targets: &[ModelFp4]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_product)
}
pub fn h_desc(targets: &[ModelFp4]) -> bool {
    let attempted: Vec<_> = targets.iter().filter(|g| g.img_attempted).collect();
    !attempted.is_empty() && attempted.iter().all(|g| g.img_descended)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 2_027_678_825_298_179_098);
        assert_eq!(ISO_TARGETS[1], (11, 3, 4));
        assert_eq!(SYM_CONTROLS[1], (13, 5, 26));
        assert_eq!(panel_len(), 5);
        assert_eq!(EX44_PRIME, 109);
        assert_eq!(dupont_of_mask(FULL_MASK), 14);
    }

    #[test]
    fn example44_identities() {
        assert!(h_ctrl_identities());
        assert!(!lab_double_matches_paper());
        assert!(!h_magma());
    }

    #[test]
    fn fp4_adjoins_nonsquare() {
        let p = EX44_PRIME;
        let is_sq = squares_table(p);
        let nr = nonsquare(p, &is_sq);
        let f = Fp2::new(p, nr);
        let k = Fp4::new(f);
        assert!(f.sqrt(k.delta).is_none());
        let z = (f.zero(), f.one());
        assert_eq!(k.sq(z), k.embed2(k.delta));
        assert!(k.is_qr(k.embed2(k.delta)));
        let r = k.sqrt(k.embed2(k.delta)).expect("delta is a square in F_p4");
        assert_eq!(k.sq(r), k.embed2(k.delta));
    }

    #[test]
    fn thomae_or_named_stop() {
        let c = thomae_cached();
        assert!(c.n_roots_fp2 == 5 || c.missing.contains("does not split"));
        assert!(c.points_ok || c.missing.contains("Mumford"));
    }
}
