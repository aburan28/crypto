//! A check independent of both interpolation algorithms. If the leading
//! monomials leave exactly N standard monomials and the polynomials vanish
//! on N distinct points, dimension forces equality of the two ideals.
use super::{Point, Poly};
use std::collections::BTreeSet;

fn divides(a: &[u32], b: &[u32]) -> bool {
    a.iter().zip(b).all(|(i, j)| i <= j)
}
pub fn check(points: &[Point], basis: &[Poly], p: u64) -> bool {
    if points.is_empty() {
        return basis == [vec![(vec![0; 3], 1)]];
    }
    if points.iter().collect::<BTreeSet<_>>().len() != points.len()
        || basis.iter().any(|g| g.is_empty())
    {
        return false;
    }
    let mut degree = [0usize; 3];
    let mut pure = [0; 3];
    for (i, g) in basis.iter().enumerate() {
        if g[0].1 != 1 || !g.windows(2).all(|w| w[0].0 > w[1].0) {
            return false;
        }
        for (j, (e, c)) in g.iter().enumerate() {
            if e.len() != 3
                || *c == 0
                || *c >= p
                || basis
                    .iter()
                    .enumerate()
                    .any(|(k, h)| (j > 0 || i != k) && divides(&h[0].0, e))
            {
                return false;
            }
            for axis in 0..3 {
                degree[axis] = degree[axis].max(e[axis] as usize);
                if j == 0 && (0..3).all(|a| a == axis || e[a] == 0) {
                    pure[axis] = e[axis];
                }
            }
        }
    }
    if pure.contains(&0) || degree.iter().any(|&d| d > points.len()) {
        return false;
    }
    let mut count = 0;
    for i in 0..pure[0] {
        for j in 0..pure[1] {
            for k in 0..pure[2] {
                if !basis.iter().any(|g| divides(&g[0].0, &[i, j, k])) {
                    count += 1;
                }
            }
        }
    }
    if count != points.len() {
        return false;
    }
    let modulus = u128::from(p);
    for pt in points {
        let powers: [Vec<u128>; 3] = std::array::from_fn(|a| {
            let mut t = vec![1];
            for i in 0..degree[a] {
                t.push(t[i] * u128::from(pt[a]) % modulus);
            }
            t
        });
        for g in basis {
            let mut sum = 0;
            for (e, c) in g {
                let mut t = u128::from(*c);
                for i in 0..3 {
                    t = t * powers[i][e[i] as usize] % modulus;
                }
                sum = (sum + t) % modulus;
            }
            if sum != 0 {
                return false;
            }
        }
    }
    true
}
