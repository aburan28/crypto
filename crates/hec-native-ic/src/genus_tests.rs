//! Tests for hyperelliptic curves of genus 5 through 11.
//!
//! The `Curve` type computes `g` from the degree of `f`, so the arithmetic
//! is generic; these tests exercise it at higher genus to confirm the
//! Cantor composition and reduction remain correct beyond the genus 2-4
//! range the crate description names.

use crate::fp::Fp;
use crate::jac::{Curve, Div};
use crate::poly::Poly;
use crate::rng::Rng;

/// Build a squarefree `f` of degree `2g+1` by multiplying `(x - r_i)` for
/// distinct `r_i` and scaling monic. Returns `None` on collision.
fn squarefree_odd(p: u64, g: usize) -> Option<Poly> {
    if p < 11 {
        return None;
    }
    let deg = 2 * g + 1;
    if deg as u64 >= p {
        return None;
    }
    let mut roots: Vec<u64> = Vec::with_capacity(deg);
    for r in 2..p {
        if !roots.contains(&r) {
            roots.push(r);
        }
        if roots.len() == deg {
            break;
        }
    }
    if roots.len() < deg {
        return None;
    }
    let mut f = Poly::one();
    for &r in &roots {
        f = f.mul(&Poly::x_minus(r, &Fp::new(p)), &Fp::new(p));
    }
    Some(f)
}

/// Pick a random point on the curve.
fn random_place(c: &Curve, rng: &mut Rng) -> (u64, u64) {
    loop {
        let x = rng.below(c.fp.p);
        if let Some(y) = c.fp.sqrt(c.f.eval(x, &c.fp)) {
            return (x, y);
        }
    }
}

/// Pick a random reduced divisor of degree `g`.
fn random_div(c: &Curve, rng: &mut Rng) -> Div {
    let mut d = c.zero();
    for _ in 0 ..= c.g {
        let (x, y) = random_place(c, rng);
        d = c.add(&d, &c.place(x, y));
    }
    d
}

#[test]
fn genus_5_cantor_roundtrip() {
    let p = 101;
    let g = 5;
    let f = squarefree_odd(p, g).expect("genus 5 curve over F_101");
    let c = Curve::new(Fp::new(p), f);
    assert_eq!(c.g, g);

    let mut rng = Rng::new(p * 31 + g as u64);
    for _ in 0 ..= 20 {
        let a = random_div(&c, &mut rng);
        let b = random_div(&c, &mut rng);
        let sum = c.add(&a, &b);
        assert!(c.is_valid(&sum), "sum not reduced at genus {g}");
        // a + b == b + a
        let sum2 = c.add(&b, &a);
        assert_eq!(sum, sum2, "commutativity failed at genus {g}");
        // (a + b) + (-b) == a
        let neg_b = c.neg(&b);
        let back = c.add(&sum, &neg_b);
        assert_eq!(back, a, "inverse failed at genus {g}");
    }
}

#[test]
fn genus_7_scalar_mult_identity() {
    let p = 257;
    let g = 7;
    let f = squarefree_odd(p, g).expect("genus 7 curve over F_257");
    let c = Curve::new(Fp::new(p), f);
    assert_eq!(c.g, g);

    let mut rng = Rng::new(p * 31 + g as u64);
    let d = random_div(&c, &mut rng);
    // [0]D = 0
    let zero = c.zero();
    assert!(c.is_zero(&zero));
    // [1]D = D
    let one = c.add(&zero, &d);
    assert_eq!(one, d);
    // [2]D = D + D
    let two = c.add(&d, &d);
    assert!(c.is_valid(&two));
    // [3]D = [2]D + D
    let three = c.add(&two, &d);
    assert!(c.is_valid(&three));
    // [n]D computed by repeated addition is associative
    let four = c.add(&three, &d);
    let four_alt = c.add(&two, &two);
    assert_eq!(four, four_alt, "associativity failed at genus {g}");
}

#[test]
fn genus_11_reduce_terminates() {
    // Larger genus, smaller field: stress the reduction loop.
    let p = 1009;
    let g = 11;
    let f = squarefree_odd(p, g).expect("genus 11 curve over F_1009");
    let c = Curve::new(Fp::new(p), f);
    assert_eq!(c.g, g);

    let mut rng = Rng::new(p * 31 + g as u64);
    for _ in 0 ..= 10 {
        let d = random_div(&c, &mut rng);
        assert!(c.is_valid(&d), "random divisor not valid at genus {g}");
        let e = random_div(&c, &mut rng);
        let sum = c.add(&d, &e);
        assert!(c.is_valid(&sum), "sum not reduced at genus {g}");
    }
}

#[test]
fn genus_ladder_all_valid() {
    // Exercise every genus 2..=11 at a common prime.
    let p = 10007u64;
    for g in 2 ..= 11 {
        let Some(f) = squarefree_odd(p, g) else {
            continue; // field too small for this genus
        };
        let c = Curve::new(Fp::new(p), f);
        assert_eq!(c.g, g, "genus {g} not derived from degree");
        let mut rng = Rng::new(p * 31 + g as u64);
        let d = random_div(&c, &mut rng);
        assert!(c.is_valid(&d), "random divisor invalid at genus {g}");
        let sum = c.add(&d, &d);
        assert!(c.is_valid(&sum), "doubling invalid at genus {g}");
    }
}
