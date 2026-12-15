//! Count the complete projective quartic, independently of Smith's construction.
use crate::{canonical::powers, field::*};

// Count distinct roots via gcd(T^q - T, F). The input is monic of degree four.
fn roots(c: [K; 4], q: i64) -> i64 {
    let product = |x: [K; 4], y: [K; 4]| {
        let mut z = [Z; 7];
        for i in 0..4 {
            for j in 0..4 {
                z[i + j] = z[i + j] + x[i] * y[j]
            }
        }
        for j in (4..7).rev() {
            for i in 0..4 {
                z[j - 4 + i] = z[j - 4 + i] - z[j] * c[i]
            }
        }
        [z[0], z[1], z[2], z[3]]
    };
    let mut a = [O, Z, Z, Z];
    let mut t = [Z, O, Z, Z];
    let mut n = q;
    while n > 0 {
        if n % 2 == 1 {
            a = product(a, t)
        }
        t = product(t, t);
        n /= 2
    }
    a[1] = a[1] - O;
    let mut u = [c[0], c[1], c[2], c[3], O];
    let mut v = [a[0], a[1], a[2], a[3], Z];
    loop {
        let m = u.iter().rposition(|&x| x != Z).unwrap();
        let Some(d) = v.iter().rposition(|&x| x != Z) else {
            return m as i64;
        };
        if d == 0 {
            return 0;
        }
        for j in (d..=m).rev() {
            let h = u[j] * v[d].inv();
            for i in 0..=d {
                u[j - d + i] = u[j - d + i] - h * v[i]
            }
        }
        std::mem::swap(&mut u, &mut v);
    }
}

// Lines (1:y:T) and (0:1:T) partition the complement of (0:0:1).
pub fn counts(c: &[K]) -> [i64; 3] {
    assert_eq!(c.len(), 15);
    assert_eq!(c[14], O);
    let exps = powers(4);
    let line = |x: K, y: K| {
        let mut a = [Z; 4];
        for (&v, &[i, j, k]) in c.iter().zip(&exps).take(14) {
            a[k] = a[k] + v * x.pow(i as i64) * y.pow(j as i64)
        }
        a
    };
    let cubic = K::all().map(|y| roots(line(O, y), Q)).sum::<i64>() + roots(line(Z, O), Q);
    // Count over the quadratic field separately by exhaustive substitution.
    // Represent a+ib by a+bu as storage only and supply i^2 = -1 here.
    let mul = |K([x, y, _]): K, K([v, w, _]): K| {
        K([(x * v - y * w).rem_euclid(P), (x * w + y * v) % P, 0])
    };
    let mut small = [0, 0, cubic];
    let elements: Vec<_> = (0..P * P).map(|i| K([i % P, i / P, 0])).collect();
    for &y in &elements {
        for x in if y == O { &[O, Z][..] } else { &[O][..] } {
            let mut a = [Z; 4];
            for (&v, &[i, j, k]) in c.iter().zip(&exps).take(14) {
                let coeff = if i > 0 && *x == Z { Z } else { v };
                let w = (0..j).fold(coeff, |w, _| mul(w, y));
                a[k] = a[k] + w;
            }
            for &z in &elements {
                if a.iter().rev().fold(O, |w, &v| mul(w, z) + v) == Z {
                    small[1] += 1;
                    if y.0[1] == 0 && z.0[1] == 0 {
                        small[0] += 1
                    }
                }
            }
        }
    }
    small
}
