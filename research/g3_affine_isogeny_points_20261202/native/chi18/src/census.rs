//! Native curve generation and point counting for y^2 = f(x), f monic irreducible septic over F_p
//! (odd model, one point at infinity), and the charpoly gates of the earlier census
//! (research/g3_transfer_gates_20261120/census.py).

use crate::field::*;

pub fn polmod_trim(a: &mut Vec<u64>) {
    while a.len() > 1 && *a.last().unwrap() == 0 {
        a.pop();
    }
}

fn inv_mod(a: u64, p: u64) -> u64 {
    pow_mod(a, p - 2, p)
}

/// Remainder of a by b over F_p (b nonzero).
fn pol_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    polmod_trim(&mut r);
    let mut bb = b.to_vec();
    polmod_trim(&mut bb);
    let lead_inv = inv_mod(*bb.last().unwrap(), p);
    while r.len() >= bb.len() && !(r.len() == 1 && r[0] == 0) {
        let c = (*r.last().unwrap() as u128 * lead_inv as u128 % p as u128) as u64;
        let shift = r.len() - bb.len();
        for i in 0..bb.len() {
            let sub = (bb[i] as u128 * c as u128 % p as u128) as u64;
            r[shift + i] = (r[shift + i] + p - sub) % p;
        }
        polmod_trim(&mut r);
        if r.len() < bb.len() {
            break;
        }
    }
    r
}

fn pol_gcd_degree(a: &[u64], b: &[u64], p: u64) -> usize {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    polmod_trim(&mut x);
    polmod_trim(&mut y);
    while !(y.len() == 1 && y[0] == 0) {
        let r = pol_rem(&x, &y, p);
        x = y;
        y = r;
        polmod_trim(&mut y);
    }
    x.len() - 1
}

/// Rabin test for a monic septic: f irreducible iff z^(p^7) = z mod f and gcd(z^p - z, f) = 1
/// (the degree 7 is prime, so these two conditions suffice).
pub fn is_irreducible_septic(f8: &[i64], p: u64) -> bool {
    let kb = Kb::new(p, f8);
    let mut z = kb.zero();
    z[1] = 1;
    if kb.pow(&z, kb.q) != z {
        return false;
    }
    let zp = kb.pow(&z, p as u128);
    let d = kb.sub(&zp, &z);
    let mut g: Vec<u64> = d.to_vec();
    polmod_trim(&mut g);
    if g.len() == 1 && g[0] == 0 {
        return false;
    }
    let fv: Vec<u64> = f8.iter().map(|x| x.rem_euclid(p as i64) as u64).collect();
    pol_gcd_degree(&fv, &g, p) == 0
}

pub fn random_irreducible_septic(rng: &mut Rng, p: u64) -> Vec<i64> {
    loop {
        let mut f: Vec<i64> = (0..7).map(|_| rng.below(p) as i64).collect();
        f.push(1);
        if f[0] != 0 && is_irreducible_septic(&f, p) {
            return f;
        }
    }
}

// ---------------------------------------------------------------- counting

fn horner_p(f: &[i64], x: u64, p: u64) -> u64 {
    let mut v = 0u128;
    for c in f.iter().rev() {
        v = (v * x as u128 + c.rem_euclid(p as i64) as u128) % p as u128;
    }
    v as u64
}

/// N_1 = number of projective points of y^2 = f(x) over F_p (with the point at infinity).
pub fn count_k1(f: &[i64], p: u64) -> i64 {
    let mut s = 1i64;
    for x in 0..p {
        s += 1 + legendre(horner_p(f, x, p) as i64, p) as i64;
    }
    s
}

/// F_{p^2} = F_p[i]/(i^2 - n), n a non-square: x = (a, b).
pub fn count_k2(f: &[i64], p: u64) -> i64 {
    let mut n = 2u64;
    while pow_mod(n, (p - 1) / 2, p) == 1 {
        n += 1;
    }
    let mul = |x: (u64, u64), y: (u64, u64)| -> (u64, u64) {
        let pp = p as u128;
        let a = (x.0 as u128 * y.0 as u128 + n as u128 * (x.1 as u128 * y.1 as u128 % pp)) % pp;
        let b = (x.0 as u128 * y.1 as u128 + x.1 as u128 * y.0 as u128) % pp;
        (a as u64, b as u64)
    };
    let mut s = 1i64;
    for a in 0..p {
        for b in 0..p {
            let mut v = (0u64, 0u64);
            for c in f.iter().rev() {
                v = mul(v, (a, b));
                v.0 = (v.0 + c.rem_euclid(p as i64) as u64) % p;
            }
            // chi_{p^2}(v) = chi_p(norm v), norm = v0^2 - n v1^2
            let nm = ((v.0 as u128 * v.0 as u128 + (p as u128 - n as u128) * (v.1 as u128 * v.1 as u128 % p as u128)) % p as u128) as i64;
            s += 1 + legendre(nm, p) as i64;
        }
    }
    s
}

/// F_{p^3} = F_p[w]/(w^3 - c0 - c1 w - c2 w^2), cubic without roots.
fn find_cubic(p: u64) -> [u64; 3] {
    for c0 in 1..p {
        for c1 in 0..p {
            for c2 in 0..p {
                let mut root = false;
                for x in 0..p {
                    let xx = x as u128;
                    let v = (xx * xx % p as u128 * xx + (p as u128 - c2 as u128) * (xx * xx % p as u128) + (p as u128 - c1 as u128) * xx + (p as u128 - c0 as u128)) % p as u128;
                    if v == 0 {
                        root = true;
                        break;
                    }
                }
                if !root {
                    return [c0, c1, c2];
                }
            }
        }
    }
    panic!("no irreducible cubic");
}

pub fn count_k3(f: &[i64], p: u64) -> i64 {
    let cub = find_cubic(p);
    let pp = p as u128;
    let mul = |x: [u64; 3], y: [u64; 3]| -> [u64; 3] {
        let mut c = [0u128; 5];
        for i in 0..3 {
            for j in 0..3 {
                c[i + j] += x[i] as u128 * y[j] as u128;
            }
        }
        for k in 0..5 {
            c[k] %= pp;
        }
        // w^3 = c0 + c1 w + c2 w^2 ; w^4 = c0 w + c1 w^2 + c2 w^3
        for deg in (3..5).rev() {
            let t = c[deg];
            c[deg] = 0;
            for i in 0..3 {
                c[deg - 3 + i] = (c[deg - 3 + i] + t * cub[i] as u128) % pp;
            }
        }
        [c[0] as u64, c[1] as u64, c[2] as u64]
    };
    let one = [1u64, 0, 0];
    let e = (pp * pp * pp - 1) / 2;
    let mut s = 1i64;
    for a in 0..p {
        for b in 0..p {
            for c in 0..p {
                let x = [a, b, c];
                let mut v = [0u64; 3];
                for co in f.iter().rev() {
                    v = mul(v, x);
                    v[0] = (v[0] + co.rem_euclid(p as i64) as u64) % p;
                }
                if v == [0, 0, 0] {
                    s += 1;
                    continue;
                }
                // Euler criterion: v^((p^3-1)/2)
                let mut r = one;
                let mut bse = v;
                let mut ee = e;
                while ee > 0 {
                    if ee & 1 == 1 {
                        r = mul(r, bse);
                    }
                    bse = mul(bse, bse);
                    ee >>= 1;
                }
                s += if r == one { 2 } else { 0 };
            }
        }
    }
    s
}

pub struct CharPoly {
    pub e1: i128,
    pub e2: i128,
    pub e3: i128,
    pub order: i128,
    pub integral: bool,
    pub weil_ok: bool,
}

pub fn charpoly(p: i128, n: [i128; 3]) -> CharPoly {
    let s1 = p + 1 - n[0];
    let s2 = p * p + 1 - n[1];
    let s3 = p * p * p + 1 - n[2];
    let e2n = s1 * s1 - s2;
    let e3n = s1 * s1 * s1 - 3 * s1 * s2 + 2 * s3;
    let integral = e2n % 2 == 0 && e3n % 6 == 0;
    let (e1, e2, e3) = (s1, e2n / 2, e3n / 6);
    let order = 1 - e1 + e2 - e3 + p * e2 - p * p * e1 + p * p * p;
    let sp = (p as f64).sqrt();
    let weil_ok = (e1 as f64).abs() <= 6.0 * sp + 1e-9
        && (e2 as f64).abs() <= 15.0 * p as f64 + 1e-9
        && (e3 as f64).abs() <= 20.0 * p as f64 * sp + 1e-9;
    CharPoly { e1, e2, e3, order, integral, weil_ok }
}

pub fn is_prime(n: i128) -> bool {
    if n < 2 {
        return false;
    }
    let n = n as u128;
    for q in [2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n % q == 0 {
            return n == q;
        }
    }
    let (mut d, mut s) = (n - 1, 0);
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    let mulm = |a: u128, b: u128| a * b % n; // n < 2^63 here
    'outer: for a in [2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = 1u128;
        let mut bse = a % n;
        let mut e = d;
        while e > 0 {
            if e & 1 == 1 {
                x = mulm(x, bse);
            }
            bse = mulm(bse, bse);
            e >>= 1;
        }
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 0..s - 1 {
            x = mulm(x, x);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}
