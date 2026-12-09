//! Point counts of a plane quartic over F_p, F_{p^2}, F_{p^3}; the hyperelliptic curve y^2 = f(x);
//! Frobenius characteristic polynomial from N1, N2, N3; Weil-bound check.

use crate::field::{Ctx, El};
use crate::polyk;
use crate::util::Rng;

/// Quartic coefficients indexed as in `theta::Monos` (degree 4, ascending lexicographic exponents).
pub fn mono4() -> Vec<[usize; 3]> {
    let mut l = vec![];
    for a in 0..=4usize {
        for b in 0..=(4 - a) {
            l.push([a, b, 4 - a - b]);
        }
    }
    l
}
pub fn idx4(e: [usize; 3]) -> usize {
    mono4().iter().position(|x| *x == e).unwrap()
}

pub fn eval_quartic_fp(g: &[u64; 15], p: u64, x: u64, y: u64, z: u64) -> u64 {
    let ms = mono4();
    let mut acc = 0u64;
    for (i, e) in ms.iter().enumerate() {
        if g[i] == 0 {
            continue;
        }
        let t = g[i] * crate::field::fp_pow(x, e[0] as u64, p) % p * crate::field::fp_pow(y, e[1] as u64, p) % p * crate::field::fp_pow(z, e[2] as u64, p) % p;
        acc = (acc + t) % p;
    }
    acc
}

/// Number of distinct roots in F_q of sum coef[j] y^j (not the zero polynomial), degree <= 4.
pub fn count_roots<const N: usize>(c: &Ctx<N>, coef: &[El<N>; 5]) -> u64 {
    let mut d = 4usize;
    while d > 0 && c.is_zero(&coef[d]) {
        d -= 1;
    }
    if c.is_zero(&coef[d]) {
        panic!("count_roots: zero polynomial");
    }
    if d == 0 {
        return 0;
    }
    if d == 1 {
        return 1;
    }
    // monic f, then y^q mod f
    let li = c.inv(&coef[d]);
    let mut f: Vec<El<N>> = (0..=d).map(|i| c.mul(&coef[i], &li)).collect();
    f[d] = c.one();
    let q: u64 = c.p.pow(N as u32);
    let mut r: Vec<El<N>> = vec![c.zero(); d];
    // r = y
    r[1] = c.one();
    let nbits = 64 - q.leading_zeros() as usize;
    for bi in (0..nbits - 1).rev() {
        r = sqr_mod(c, &r, &f, d);
        if (q >> bi) & 1 == 1 {
            r = mul_y_mod(c, &r, &f, d);
        }
    }
    // h = y^q - y mod f
    let mut h = r.clone();
    h[1] = c.sub(&h[1], &c.one());
    let mut hv: Vec<El<N>> = h;
    polyk::trim(c, &mut hv);
    if hv.is_empty() {
        return d as u64;
    }
    let g = polyk::gcd(c, &f, &hv);
    (g.len() - 1) as u64
}

fn sqr_mod<const N: usize>(c: &Ctx<N>, a: &[El<N>], f: &[El<N>], d: usize) -> Vec<El<N>> {
    let mut t = vec![c.zero(); 2 * d - 1];
    for i in 0..d {
        if c.is_zero(&a[i]) {
            continue;
        }
        for j in 0..d {
            let m = c.mul(&a[i], &a[j]);
            t[i + j] = c.add(&t[i + j], &m);
        }
    }
    for i in (d..(2 * d - 1)).rev() {
        let co = t[i];
        if c.is_zero(&co) {
            continue;
        }
        for j in 0..d {
            let m = c.mul(&co, &f[j]);
            t[i - d + j] = c.sub(&t[i - d + j], &m);
        }
        t[i] = c.zero();
    }
    t.truncate(d);
    t
}
fn mul_y_mod<const N: usize>(c: &Ctx<N>, a: &[El<N>], f: &[El<N>], d: usize) -> Vec<El<N>> {
    let top = a[d - 1];
    let mut r = vec![c.zero(); d];
    for i in 1..d {
        r[i] = a[i - 1];
    }
    if !c.is_zero(&top) {
        for j in 0..d {
            let m = c.mul(&top, &f[j]);
            r[j] = c.sub(&r[j], &m);
        }
    }
    r
}

/// Enumerate F_q = F_{p^N} as base-p counters.
fn next_el<const N: usize>(p: u64, a: &mut El<N>) -> bool {
    for i in 0..N {
        a[i] += 1;
        if a[i] < p {
            return true;
        }
        a[i] = 0;
    }
    false
}

/// Number of F_{p^N}-rational points of the projective quartic G=0 (G has F_p coefficients).
/// `orbits`: evaluate x only on Frobenius-orbit representatives (valid since G is defined over F_p).
pub fn count_quartic<const N: usize>(c: &Ctx<N>, g: &[u64; 15], orbits: bool) -> u64 {
    let p = c.p;
    let q: u64 = p.pow(N as u32);
    let ms = mono4();
    // cy[j][i] = coefficient of x^i y^j z^(4-i-j)
    let mut cy = [[0u64; 5]; 5];
    for (ix, e) in ms.iter().enumerate() {
        cy[e[1]][e[0]] = g[ix];
    }
    let mut total = 0u64;
    let mut x = c.zero();
    loop {
        let mut weight = 1u64;
        let mut process = true;
        if orbits && N > 1 {
            let mut cur = c.frob(&x);
            let mut size = 1u64;
            while cur != x {
                if cur < x {
                    process = false;
                    break;
                }
                size += 1;
                cur = c.frob(&cur);
            }
            weight = size;
        }
        if process {
            let mut xp = [c.one(); 5];
            for i in 1..5 {
                xp[i] = c.mul(&xp[i - 1], &x);
            }
            let mut coef = [c.zero(); 5];
            let mut allzero = true;
            for j in 0..5 {
                let mut acc = c.zero();
                for i in 0..=(4 - j) {
                    if cy[j][i] != 0 {
                        acc = c.add(&acc, &c.scale(&xp[i], cy[j][i]));
                    }
                }
                coef[j] = acc;
                if !c.is_zero(&acc) {
                    allzero = false;
                }
            }
            let n = if allzero { q } else { count_roots(c, &coef) };
            total += weight * n;
        }
        if !next_el::<N>(p, &mut x) {
            break;
        }
    }
    // line at infinity z = 0: G(x, 1, 0) = sum_e0 G(e0, 4-e0, 0) x^e0, plus the point [1:0:0]
    let mut c0 = [c.zero(); 5];
    let mut all0 = true;
    for e0 in 0..=4usize {
        let v = g[idx4([e0, 4 - e0, 0])];
        c0[e0] = c.c(v as i64);
        if v % p != 0 {
            all0 = false;
        }
    }
    total += if all0 { q } else { count_roots(c, &c0) };
    if g[idx4([4, 0, 0])] % p == 0 {
        total += 1;
    }
    total
}

/// Reference counter (no gcd, no orbit trick): direct enumeration of (x, y) in F_q^2. Small q only.
pub fn count_quartic_bruteforce<const N: usize>(c: &Ctx<N>, g: &[u64; 15]) -> u64 {
    let p = c.p;
    let ms = mono4();
    let eval = |x: &El<N>, y: &El<N>, z: &El<N>| -> bool {
        let mut acc = c.zero();
        for (i, e) in ms.iter().enumerate() {
            if g[i] == 0 {
                continue;
            }
            let mut t = c.c(g[i] as i64);
            for _ in 0..e[0] {
                t = c.mul(&t, x);
            }
            for _ in 0..e[1] {
                t = c.mul(&t, y);
            }
            for _ in 0..e[2] {
                t = c.mul(&t, z);
            }
            acc = c.add(&acc, &t);
        }
        c.is_zero(&acc)
    };
    let one = c.one();
    let zero = c.zero();
    let mut n = 0u64;
    let mut x = c.zero();
    loop {
        let mut y = c.zero();
        loop {
            if eval(&x, &y, &one) {
                n += 1;
            }
            if !next_el::<N>(p, &mut y) {
                break;
            }
        }
        // points [x:1:0]
        if eval(&x, &one, &zero) {
            n += 1;
        }
        if !next_el::<N>(p, &mut x) {
            break;
        }
    }
    if eval(&one, &zero, &zero) {
        n += 1;
    }
    n
}

/// #C(F_{p^N}) for y^2 = f(x), f of odd degree 7 (one point at infinity).
pub fn count_hyper<const N: usize>(c: &Ctx<N>, f: &[u64]) -> u64 {
    let p = c.p;
    let q: u64 = p.pow(N as u32);
    let half = (q - 1) / 2;
    let one = c.one();
    let mut n = 1u64;
    let mut x = c.zero();
    loop {
        let v = crate::polyk::eval_fp_poly(c, f, &x);
        if c.is_zero(&v) {
            n += 1;
        } else if c.pow_u64(&v, half) == one {
            n += 2;
        }
        if !next_el::<N>(p, &mut x) {
            break;
        }
    }
    n
}

/// (P, integral): P = [p^3, -p^2 e1, p e2, -e3, e2, -e1, 1] (low to high) from N1, N2, N3.
pub fn charpoly_from_counts(p: i128, n: [i128; 3]) -> ([i128; 7], bool) {
    let s1 = p + 1 - n[0];
    let s2 = p * p + 1 - n[1];
    let s3 = p * p * p + 1 - n[2];
    let e1 = s1;
    let e2n = s1 * s1 - s2;
    let e3n = s1 * s1 * s1 - 3 * s1 * s2 + 2 * s3;
    let integral = e2n % 2 == 0 && e3n % 6 == 0;
    let e2 = e2n.div_euclid(2);
    let e3 = e3n.div_euclid(6);
    ([p * p * p, -p * p * e1, p * e2, -e3, e2, -e1, 1], integral)
}

pub fn twist_poly(pp: &[i128; 7]) -> [i128; 7] {
    let mut t = *pp;
    for i in 0..7 {
        if i % 2 == 1 {
            t[i] = -t[i];
        }
    }
    t
}
pub fn order_of(pp: &[i128; 7]) -> i128 {
    pp.iter().sum()
}

/// Weil-bound sanity: x_i = alpha_i + conj(alpha_i) are the roots of x^3 - e1 x^2 + (e2-3p) x - (e3 - 2 p e1)
/// and must be real with |x_i| <= 2 sqrt(p).
pub fn weil_ok(p: i128, pp: &[i128; 7]) -> bool {
    let e1 = -pp[5];
    let e2 = pp[4];
    let e3 = -pp[3];
    let a = -(e1 as f64);
    let b = (e2 - 3 * p) as f64;
    let cc = -((e3 - 2 * p * e1) as f64);
    // x^3 + a x^2 + b x + cc, shift x = y - a/3
    let q1 = b - a * a / 3.0;
    let r1 = cc - a * b / 3.0 + 2.0 * a * a * a / 27.0;
    let disc = -(4.0 * q1 * q1 * q1 + 27.0 * r1 * r1);
    let bound = 2.0 * (p as f64).sqrt() + 1e-7;
    if disc < -1e-6 {
        return false;
    }
    if q1 >= 0.0 {
        // a triple root at most (disc >= 0 forces q1 <= 0 up to rounding)
        let y = -a / 3.0;
        return y.abs() <= bound && q1.abs() < 1e-6;
    }
    let m = 2.0 * (-q1 / 3.0).sqrt();
    let arg = (3.0 * r1 / (q1 * m)).clamp(-1.0, 1.0);
    let th = arg.acos() / 3.0;
    for k in 0..3 {
        let y = m * (th - 2.0 * std::f64::consts::PI * (k as f64) / 3.0).cos();
        let x = y - a / 3.0;
        if x.abs() > bound {
            return false;
        }
    }
    true
}

pub fn deterministic_field<const N: usize>(p: u64, seed: u64) -> Ctx<N> {
    let mut r = Rng(seed ^ (p.wrapping_mul(0x9E37) << 8) ^ N as u64);
    Ctx::<N>::random_irreducible(p, &mut r)
}
