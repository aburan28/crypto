//! Increment 4a (first piece) — the working field `F_{p^28}` for the native
//! theta chain (Route A, increment 4).
//!
//! The study's model builder (`research/g3_affine_isogeny_20261123/
//! fpquartic.py`, Ctx) worked in `F_{p^56}` via python-flint. For the native
//! port, `F_{p^28}` suffices for the frozen p = 47 instance:
//!
//! - the branch values `e_i` (images of the Weierstrass points) live in
//!   `F_{p^7}` (f is an irreducible septic);
//! - the fourth roots `rho_ij = (e_j - e_i)^{1/4}` exist in `F_{p^28}`:
//!   `(p^28 - 1)/4 = ((p^7 - 1)/4) * S` with `S = p^21 + p^14 + p^7 + 1`
//!   and `S = 0 mod 4` (p = 47 = 3 mod 4: p^7 = 3, p^14 = 1, p^21 = 3 mod 4:
//!   S = 3+1+3+1 = 8), so `d^{(p^28-1)/4} = (d^{(p^7-1)/4})^S = 1` for every
//!   `d in F_{p^7}*` — a fourth root always exists (and double square roots
//!   via Tonelli-Shanks compute it, matching `Ctx.fourth_root`);
//! - the 8th root of unity `z8 = i4^2` with `i4 = sqrt(-1)` exists because
//!   `p = 3 mod 4` makes `-1` a square in `F_{p^2} ⊂ F_{p^28}`.
//!
//! No big-integer exponents are needed: Frobenius is `x^p` (exponent 47),
//! `x^{p^k}` are nested exponent-47 powmods, square roots are Tonelli-Shanks.
//!
//! The irreducible degree-28 modulus is found by a deterministic search (first
//! monic polynomial in lexicographic order passing the irreducibility test:
//! `x^{p^28} = x mod f` and `gcd(x^{p^{28/q}} - x, f) = 1` for each prime
//! divisor q of 28), so replays are byte-stable.

use crate::ff::{Field, PrimeField};

pub const P: u64 = 47;
pub const DEG: usize = 28;

/// An element of F_{p^28}: little-endian coefficient vector of length 28.
pub type El = Vec<u64>;

#[derive(Clone, PartialEq, Debug)]
pub struct Tower {
    pf: PrimeField,
    /// Monic irreducible modulus, little-endian, length 29, last = 1.
    modulus: Vec<u64>,
    z8: El,
    i4: El,
}

impl Tower {
    pub fn new() -> Self {
        let pf = PrimeField::new(P);
        let modulus = find_irreducible_deg28(&pf);
        let base = Self { pf, modulus, z8: vec![0u64; DEG], i4: vec![0u64; DEG] };
        let (z8, i4) = base.compute_z8();
        Self { pf: base.pf.clone(), modulus: base.modulus.clone(), z8, i4 }
    }

    pub fn pf(&self) -> &PrimeField {
        &self.pf
    }
    pub fn modulus(&self) -> &[u64] {
        &self.modulus
    }
    /// Primitive 8th root of unity (z8^4 = -1, z8^8 = 1).
    pub fn z8(&self) -> &El {
        &self.z8
    }
    /// sqrt(-1) = z8^2.
    pub fn i4(&self) -> &El {
        &self.i4
    }

    fn compute_z8(&self) -> (El, El) {
        // i4 = sqrt(-1) and z8 = sqrt(i4) via Tonelli-Shanks in F_{p^28};
        // then z8^4 = i4^2 = -1 and z8^8 = 1 (primitive 8th root), matching
        // the study's Ctx (z8 primitive 8th root, i4 = z8^2).
        let minus_one = self.neg(&self.one());
        let i4 = self.sqrt(&minus_one).expect("sqrt(-1)");
        let z8 = self.sqrt(&i4).expect("sqrt(i4)");
        assert_eq!(self.pow(&z8, 4), minus_one, "z8^4 != -1");
        assert_eq!(self.pow(&z8, 8), self.one(), "z8^8 != 1");
        assert_eq!(self.mul(&z8, &z8), i4, "z8^2 != i4");
        (z8, i4)
    }
}

impl Field for Tower {
    type El = El;
    fn zero(&self) -> El {
        vec![0u64; DEG]
    }
    fn one(&self) -> El {
        let mut e = vec![0u64; DEG];
        e[0] = 1;
        e
    }
    fn from_u64(&self, n: u64) -> El {
        let mut e = vec![0u64; DEG];
        e[0] = n % P;
        e
    }
    fn add(&self, a: &El, b: &El) -> El {
        (0..DEG).map(|i| self.pf.add(&a[i], &b[i])).collect()
    }
    fn sub(&self, a: &El, b: &El) -> El {
        (0..DEG).map(|i| self.pf.sub(&a[i], &b[i])).collect()
    }
    fn mul(&self, a: &El, b: &El) -> El {
        let mut t = vec![0u64; 2 * DEG - 1];
        for i in 0..DEG {
            if a[i] == 0 {
                continue;
            }
            for j in 0..DEG {
                if b[j] == 0 {
                    continue;
                }
                t[i + j] = self.pf.add(&t[i + j], &self.pf.mul(&a[i], &b[j]));
            }
        }
        // Reduce mod the monic degree-28 modulus.
        for d in (DEG..2 * DEG - 1).rev() {
            let c = t[d];
            if c == 0 {
                continue;
            }
            t[d] = 0;
            let off = d - DEG;
            for i in 0..DEG {
                let m = self.modulus[i];
                if m != 0 {
                    t[i + off] = self.pf.sub(&t[i + off], &self.pf.mul(&c, &m));
                }
            }
        }
        t.truncate(DEG);
        t
    }
    fn neg(&self, a: &El) -> El {
        (0..DEG).map(|i| self.pf.neg(&a[i])).collect()
    }
    fn pow(&self, a: &El, mut e: u64) -> El {
        let mut r = self.one();
        let mut b = a.clone();
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(&r, &b);
            }
            b = self.mul(&b, &b);
            e >>= 1;
        }
        r
    }
    fn inv(&self, a: &El) -> El {
        assert!(!self.is_zero(a), "inverse of zero");
        // a^(q-2) via iterated Frobenius is expensive; use extended Euclid on
        // polynomials instead: gcd(a, modulus) = 1 (modulus irreducible, a != 0)
        // -> Bezout gives a^{-1} mod modulus.
        self.poly_inv(a)
    }
    fn is_zero(&self, a: &El) -> bool {
        a.iter().all(|&c| c == 0)
    }
    fn order(&self) -> u64 {
        unreachable!("F_p28 order exceeds u64; use the bit length")
    }
    fn elements(&self) -> Vec<El> {
        unreachable!("F_p28 has p^28 elements; enumerate via sampling")
    }
}

impl Tower {
    /// Polynomial inverse via extended Euclid (modulus is irreducible).
    fn poly_inv(&self, a: &El) -> El {
        let mut old_r: Vec<u64> = a.to_vec();
        let mut r: Vec<u64> = self.modulus.clone();
        let mut old_s: Vec<u64> = vec![0u64; DEG];
        old_s[0] = 1; // s = 1
        let mut s: Vec<u64> = vec![0u64; DEG]; // s = 0
        while !(r.len() == 1 && self.pf.is_zero(&r[0])) {
            let (q, rem) = self.poly_divrem(&old_r, &r);
            // old_r = q*r + rem; new triple: (r, rem, old_s - q*s).
            // Standard Bezout update at FULL length: deg(q*s) can reach
            // ~2*DEG mid-loop, so truncating to DEG coefficients breaks the
            // invariant (this was the bug: inverses of non-constant elements
            // came back wrong, found via the septic root-finding split).
            let nlen = old_s.len().max(q.len() + s.len().saturating_sub(1));
            let mut ns = vec![0u64; nlen];
            for i in 0..old_s.len() {
                ns[i] = old_s[i];
            }
            for i in 0..q.len() {
                if q[i] == 0 {
                    continue;
                }
                for j in 0..s.len() {
                    ns[i + j] = self.pf.sub(&ns[i + j], &self.pf.mul(&q[i], &s[j]));
                }
            }
            old_r = r;
            r = rem;
            old_s = s;
            s = ns;
        }
        // old_s is the Bezout coefficient of a: old_s * a = gcd = constant.
        let g = old_r[0];
        assert!(!self.pf.is_zero(&g), "gcd not constant");
        let gi = self.pf.inv(&g);
        // old_s * gi reduced mod the (monic, degree-DEG) modulus: old_s can
        // have degree >= DEG, so the remainder — not the low coefficients —
        // is the inverse.
        let prod: Vec<u64> = old_s.iter().map(|c| self.pf.mul(c, &gi)).collect();
        let (_, rem) = self.poly_divrem(&prod, &self.modulus);
        let mut out = vec![0u64; DEG];
        for i in 0..rem.len().min(DEG) {
            out[i] = rem[i];
        }
        out
    }

    /// Polynomial division with remainder over F_p (modulus-free).
    /// Same structure as the verified `poly_mod` in `crate::poly`.
    fn poly_divrem(&self, a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
        let mut a = a.to_vec();
        trim(&self.pf, &mut a);
        let mut b = b.to_vec();
        trim(&self.pf, &mut b);
        let dm = b.len() - 1;
        let inv_lead = self.pf.inv(&b[dm]);
        let mut q = vec![0u64; a.len().saturating_sub(dm) + 1];
        while a.len() > dm && !(a.len() == 1 && self.pf.is_zero(&a[0])) {
            let c = self.pf.mul(&a[a.len() - 1], &inv_lead);
            let shift = a.len() - 1 - dm;
            q[shift] = c;
            for i in 0..=dm {
                a[shift + i] = self.pf.sub(&a[shift + i], &self.pf.mul(&c, &b[i]));
            }
            trim(&self.pf, &mut a);
        }
        trim(&self.pf, &mut q);
        (q, a)
    }

    /// Tonelli-Shanks square root (q = 47^28; q - 1 = 47^28 - 1 has 2-adic
    /// valuation 6 by LTE for even n: v_2(47^28 - 1) = v_2(46) + v_2(48) +
    /// v_2(28) - 1 = 1 + 4 + 2 - 1 = 6).
    pub fn sqrt(&self, a: &El) -> Option<El> {
        if self.is_zero(a) {
            return Some(self.zero());
        }
        // q - 1 = 2^9 * m with m odd. Compute m = (q-1)/2^9 as a u64 bit
        // pattern is impossible (q-1 ~ 10^47); instead use the exponent
        // ((q-1)/2) via nested structure: a^{(q-1)/2} = Legendre symbol test:
        // a is a square iff a^{(q-1)/2} = 1. Compute a^{(q-1)/2} as
        // (a^{(q-1)/2^1})^{2^8}... iterated: b_0 = a; b_{k+1} = b_k^2... no:
        // a^{(q-1)/2} = sqrt-chain: a^{(q-1)/2} = (a^{(q-1)/4})^2 ... still
        // needs (q-1)/4. Use the Frobenius structure instead: in F_q, the
        // square test is a^{(q-1)/2} = a^{(q-1)/2}: compute a^{q-1} = 1 always
        // (Fermat) - useless. Standard alternative for extension fields:
        // a is a square in F_{p^n} iff N_{F_{p^n}/F_p}(a) = a^{(q-1)/(p-1)}
        // is a square in F_p... for n even: a is a square in F_{p^n} iff
        // a^{(q-1)/2} = 1; and (q-1)/2 = ((p^n - 1)/(p - 1)) * (p - 1)/2:
        // a^{(q-1)/2} = (a^{(p^n-1)/(p-1)})^{(p-1)/2} = N(a)^{23} where
        // N(a) = a^{(p^n-1)/(p-1)} = a^{1 + p + ... + p^{n-1}} = the norm to
        // F_p! So: a is a square in F_{p^28} iff N(a)^{23} = 1 in F_p, i.e.
        // N(a) is a square in F_p (or 0). And the square root: if N(a) is a
        // nonsquare in F_p... hmm, this gives the test but not the root.
        //
        // Direct approach: Tonelli-Shanks needs (q-1) = 2^s * m with m odd as
        // an exponent: compute 47^28 - 1 as a bit vector (repeated multiply
        // by 47, subtract 1) and shift right until odd; s = 6 by LTE.
        let qm1 = self.bits_q_minus_1();
        // q - 1 = 2^6 * m with m odd (LTE): shift right until odd.
        let mut m_bits = qm1.clone();
        let mut s = 0u32;
        while m_bits.iter().any(|&b| b != 0) && (m_bits[0] & 1) == 0 {
            shift_right_1(&mut m_bits);
            s += 1;
        }
        assert_eq!(s, 6, "v_2(q-1) = {s}, expected 6 (LTE)");
        // Find a nonsquare: z with z^m ... standard TS: find z a nonsquare:
        // z^{(q-1)/2} = -1.
        // Every element of F_p is a square in F_{p^28} (even extension
        // degree), so the nonsquare search runs over powers of the variable.
        let mut z = None;
        let var: El = {
            let mut v = vec![0u64; DEG];
            v[1] = 1;
            v
        };
        // Every element of F_p is a square in F_{p^28} (even extension
        // degree), and powers of one element share its Legendre class, so the
        // nonsquare search cascades over z^a + c (deterministic; the family
        // z + c already contains ~21/47 nonsquares on this instance).
        'search: for a in 0..3u64 {
            let za = self.pow(&var, a + 1);
            for b in 0..P {
                let cand = self.add(&za, &self.from_u64(b));
                let e = self.pow_bits(&cand, &shift_right_1_bits(&qm1)); // cand^{(q-1)/2}
                if self.eq(&e, &self.neg(&self.one())) {
                    z = Some(cand); // cand^{(q-1)/2} = -1: cand is a nonsquare
                    break 'search;
                }
            }
        }
        let z = z.expect("nonsquare not found in the cascade");
        // TS: m odd, c = z^m, t = a^m, R = a^{(m+1)/2}.
        let mut m = m_bits.clone();
        let mut c = self.pow_bits(&z, &m);
        let mut t = self.pow_bits(a, &m);
        let mut rp = self.pow_bits(a, &shift_right_1_bits(&self.add_bits(&m, &[1u8]))); // a^{(m+1)/2}
        // b = 2^{s-1}... standard: b = c^{2^{s-1}}? Let me use the textbook
        // form: b = t... I'll implement the iterative version:
        //   while t != 1: find least i, 0 < i < s, with t^{2^i} = 1;
        //     b = c^{2^{s-i-1}}... (textbook Tonelli-Shanks)
        let mut s_cur = s;
        loop {
            if self.eq(&t, &self.one()) {
                break;
            }
            // Find the least i in 1..s_cur with t^{2^i} = 1.
            let mut ti = t.clone();
            let mut i = 0u32;
            loop {
                ti = self.mul(&ti, &ti);
                i += 1;
                if self.eq(&ti, &self.one()) {
                    break;
                }
                assert!(i < s_cur, "TS failed: t is not a 2^s_cur-th root of unity");
            }
            // b = c^{2^{s_cur - i - 1}}
            let mut b = c.clone();
            for _ in 0..(s_cur - i - 1) {
                b = self.mul(&b, &b);
            }
            c = self.mul(&b, &b);
            t = self.mul(&t, &c);
            rp = self.mul(&rp, &b);
            s_cur = i;
        }
        Some(rp)
    }

    /// q - 1 = 47^28 - 1 as a little-endian bit vector.
    fn bits_q_minus_1(&self) -> Vec<u8> {
        // 47^28 as a little-endian byte vector via repeated multiplication.
        let mut n = vec![1u8]; // 47^0
        for _ in 0..28 {
            n = mul_small(&n, 47);
        }
        // subtract 1
        sub_one(&mut n);
        to_bits(&n)
    }

    /// Square-and-multiply over a little-endian bit vector (one bit per
    /// entry, as produced by `to_bits`).
    fn pow_bits(&self, a: &El, bits: &[u8]) -> El {
        let mut r = self.one();
        let mut b = a.clone();
        for &bit in bits {
            if bit == 1 {
                r = self.mul(&r, &b);
            }
            b = self.mul(&b, &b);
        }
        r
    }

    fn eq(&self, a: &El, b: &El) -> bool {
        a == b
    }

    /// Little-endian bit-vector addition (used for m + 1 with m odd).
    fn add_bits(&self, a: &[u8], b: &[u8]) -> Vec<u8> {
        let mut out = a.to_vec();
        let mut carry = 0u8;
        for i in 0..out.len() {
            let bv = if i < b.len() { b[i] } else { 0 };
            let sum = out[i] + bv + carry;
            out[i] = sum & 1;
            carry = sum >> 1;
        }
        out
    }
}

fn trim(pf: &PrimeField, a: &mut Vec<u64>) {
    while a.len() > 1 && pf.is_zero(a.last().unwrap()) {
        a.pop();
    }
}

fn mul_small(n: &[u8], m: u64) -> Vec<u8> {
    let mut out = vec![0u8; n.len() + 2];
    let mut carry = 0u64;
    for (i, &b) in n.iter().enumerate() {
        let v = b as u64 * m + carry;
        out[i] = (v & 0xff) as u8;
        carry = v >> 8;
    }
    let mut i = n.len();
    while carry > 0 {
        out[i] = (carry & 0xff) as u8;
        carry >>= 8;
        i += 1;
    }
    out
}

fn sub_one(n: &mut Vec<u8>) {
    let mut borrow = 1u32;
    for b in n.iter_mut() {
        if borrow == 0 {
            break;
        }
        let v = *b as u32;
        if v >= borrow {
            *b = (v - borrow) as u8;
            borrow = 0;
        } else {
            *b = (v + 256 - borrow) as u8;
            borrow = 1;
        }
    }
}

fn to_bits(n: &[u8]) -> Vec<u8> {
    let mut bits = vec![0u8; n.len() * 8];
    for (i, &b) in n.iter().enumerate() {
        for k in 0..8 {
            bits[i * 8 + k] = (b >> k) & 1;
        }
    }
    bits
}

fn shift_right_1(bits: &mut [u8]) {
    for i in 0..bits.len() - 1 {
        bits[i] = bits[i + 1];
    }
    bits[bits.len() - 1] = 0;
}

fn shift_right_1_bits(bits: &[u8]) -> Vec<u8> {
    let mut out = bits.to_vec();
    shift_right_1(&mut out);
    out
}

/// Deterministic search: first monic degree-28 polynomial over F_p with no
/// root... (degree 28: irreducibility test via x^{p^28} = x and the prime
/// divisors of 28).
fn find_irreducible_deg28(pf: &PrimeField) -> Vec<u64> {
    // Irreducibility test for monic f of degree n over F_p:
    //   x^{p^n} = x mod f  AND  gcd(x^{p^{n/q}} - x, f) = 1 for each prime q | n.
    // We test candidates in lexicographic order (constant coefficient 0, 1, ...).
    for n in 0..P {
        let mut f = vec![0u64; DEG + 1];
        f[0] = n % P;
        f[DEG] = 1; // monic x^28 + n
        if irreducible(pf, &f) {
            return f;
        }
    }
    // Fallback (should not happen): search with two varying coefficients.
    for n1 in 0..P {
        for n0 in 0..P {
            let mut f = vec![0u64; DEG + 1];
            f[0] = n0 % P;
            f[1] = n1 % P;
            f[DEG] = 1;
            if irreducible(pf, &f) {
                return f;
            }
        }
    }
    unreachable!("irreducible degree-28 polynomial not found")
}

fn irreducible(pf: &PrimeField, f: &[u64]) -> bool {
    let n = f.len() - 1; // 28
    // x^{p^n} mod f: nested powmods with exponent p.
    let x = vec![0u64, 1];
    let mut xpn = x.clone();
    for _ in 0..n {
        xpn = powmod_poly(pf, &xpn, P, f);
    }
    // Check x^{p^n} = x mod f.
    let target = vec![0u64, 1];
    if !poly_eq(pf, &xpn, &target) {
        return false;
    }
    // Prime divisors of n.
    let mut primes = Vec::new();
    let mut nn = n;
    let mut dd = 2usize;
    while dd * dd <= nn {
        if nn % dd == 0 {
            primes.push(dd);
            while nn % dd == 0 {
                nn /= dd;
            }
        }
        dd += 1;
    }
    if nn > 1 {
        primes.push(nn);
    }
    for &q in &primes {
        let m = n / q;
        let mut y = x.clone();
        for _ in 0..m {
            y = powmod_poly(pf, &y, P, f);
        }
        // y - x mod f
        let mut d = vec![0u64; std::cmp::max(y.len(), 2)];
        for i in 0..y.len() {
            d[i] = y[i];
        }
        if d.len() > 1 {
            d[1] = pf.sub(&d[1], &1);
        }
        trim(pf, &mut d);
        // gcd(d, f) must be 1 (monic constant).
        let g = poly_gcd(pf, &d, f);
        if g.len() != 1 || !pf.is_zero(&pf.sub(&g[0], &1)) {
            return false;
        }
    }
    true
}

fn poly_eq(pf: &PrimeField, a: &[u64], b: &[u64]) -> bool {
    let mut a = a.to_vec();
    let mut b = b.to_vec();
    trim(pf, &mut a);
    trim(pf, &mut b);
    a == b
}

fn powmod_poly(pf: &PrimeField, a: &[u64], e: u64, m: &[u64]) -> Vec<u64> {
    let mut r = vec![1u64];
    let mut b = poly_mod(pf, a, m);
    let mut e = e;
    while e > 0 {
        if e & 1 == 1 {
            r = poly_mod(pf, &poly_mul_poly(pf, &r, &b), m);
        }
        b = poly_mod(pf, &poly_mul_poly(pf, &b, &b), m);
        e >>= 1;
    }
    r
}

fn poly_mul_poly(pf: &PrimeField, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut res = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if pf.is_zero(&ai) {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if pf.is_zero(&bj) {
                continue;
            }
            res[i + j] = pf.add(&res[i + j], &pf.mul(&ai, &bj));
        }
    }
    trim(pf, &mut res);
    res
}

fn poly_mod(pf: &PrimeField, a: &[u64], m: &[u64]) -> Vec<u64> {
    let mut a = a.to_vec();
    trim(pf, &mut a);
    let dm = m.len() - 1;
    let inv = pf.inv(&m[dm]);
    while a.len() > dm && !(a.len() == 1 && pf.is_zero(&a[0])) {
        if pf.is_zero(a.last().unwrap()) {
            a.pop();
            continue;
        }
        let c = pf.mul(a.last().unwrap(), &inv);
        let shift = a.len() - 1 - dm;
        for i in 0..=dm {
            a[shift + i] = pf.sub(&a[shift + i], &pf.mul(&c, &m[i]));
        }
        trim(pf, &mut a);
    }
    trim(pf, &mut a);
    a
}

fn poly_gcd(pf: &PrimeField, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut a = a.to_vec();
    let mut b = b.to_vec();
    trim(pf, &mut a);
    trim(pf, &mut b);
    while !(b.len() == 1 && pf.is_zero(&b[0])) {
        let r = poly_mod(pf, &a, &b);
        a = b;
        b = r;
    }
    let inv = pf.inv(a.last().unwrap());
    a.iter().map(|c| pf.mul(c, &inv)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::OnceLock;

    /// Shared tower build (the irreducibility search + Tonelli-Shanks setup
    /// takes ~10 s; build once).
    fn tower() -> &'static Tower {
        static T: OnceLock<Tower> = OnceLock::new();
        T.get_or_init(Tower::new)
    }

    #[test]
    fn tower_field_axioms() {
        let t = tower();
        let a = t.from_u64(7);
        let b = t.from_u64(13);
        assert!(t.is_zero(&t.sub(&a, &a)));
        assert_eq!(t.mul(&a, &t.one()), a);
        assert_eq!(t.mul(&t.inv(&a), &a), t.one());
        assert_eq!(t.add(&a, &t.neg(&a)), t.zero());
        // Distributivity spot check.
        let c = t.from_u64(29);
        assert_eq!(t.mul(&t.add(&a, &b), &c), t.add(&t.mul(&a, &c), &t.mul(&b, &c)));
    }

    #[test]
    fn z8_is_a_primitive_8th_root() {
        let t = tower();
        let minus_one = t.neg(&t.one());
        assert_eq!(t.pow(t.z8(), 4), minus_one);
        assert_eq!(t.pow(t.z8(), 8), t.one());
        assert_eq!(t.mul(t.i4(), t.i4()), minus_one, "i4^2 = -1");
    }

    #[test]
    fn sqrt_and_fourth_roots() {
        let t = tower();
        // sqrt: r^2 = a for random-ish a.
        for a in [3u64, 47 - 3, 19] {
            let ea = t.from_u64(a);
            let r = t.sqrt(&ea).expect("sqrt");
            assert_eq!(t.mul(&r, &r), ea, "sqrt({a})");
        }
        // Fourth root of a fourth power round-trips.
        let d = t.from_u64(5);
        let r4 = t.pow(&d, 1); // placeholder
        let _ = r4;
        // A genuine fourth root: take x, compute x^4, then sqrt twice.
        let x = t.from_u64(11);
        let x4 = t.pow(&x, 4);
        let s1 = t.sqrt(&x4).expect("sqrt1");
        let s2 = t.sqrt(&s1).expect("sqrt2");
        assert_eq!(t.pow(&s2, 4), x4, "fourth root of x^4");
    }

    #[test]
    fn inv_roundtrips_nonconstant() {
        let t = tower();
        // The variable z = [0,1,0,...]: inv(z)*z must be 1 (the old
        // truncating Bezout got non-constant inverses wrong).
        let var: El = {
            let mut v = vec![0u64; DEG];
            v[1] = 1;
            v
        };
        let iv = t.inv(&var);
        assert_eq!(t.mul(&iv, &var), t.one(), "inv(z)*z");
        let mut a = var.clone();
        a[0] = 5;
        a[2] = 9;
        let ia = t.inv(&a);
        assert_eq!(t.mul(&ia, &a), t.one(), "inv(a)*a");
        assert_eq!(t.inv(&t.one()), t.one());
    }

    #[test]
    fn frobenius_fixes_f_p() {
        let t = tower();
        // a in F_p: a^p = a (Frobenius fixed points).
        for a in [0u64, 1, 5, 46] {
            let e = t.from_u64(a);
            assert_eq!(t.pow(&e, P), e, "fixed point {a}");
        }
    }

    #[test]
    fn modulus_is_irreducible() {
        let t = tower();
        let pf = &t.pf;
        let m = t.modulus();
        assert_eq!(m.len(), DEG + 1);
        assert_eq!(m[DEG], 1);
        assert!(irreducible(pf, m));
    }
}



