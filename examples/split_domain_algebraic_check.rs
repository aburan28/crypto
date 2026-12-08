//! Producer-written algebraic checks of the production split-domain result.
//!
//! Usage: `split_domain_algebraic_check FIXTURES VERIFIED_DIGESTS`. Inputs are
//! the 20-row confirmation TSV and its saved `verify.csv`. This implements its
//! own polynomial arithmetic and lexicographic reduction; the production
//! solver is used only to obtain the bases to check. Set
//! `SUMMATION_CHECK_MUTATE=1` for the negative control.
use crypto_lib::cryptanalysis::f4_fp::{split_domain, Poly};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
type P = BTreeMap<Vec<u32>, u64>;
fn plus(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}
fn neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}
fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn put(poly: &mut P, e: Vec<u32>, c: u64, p: u64) {
    let v = plus(*poly.get(&e).unwrap_or(&0), c, p);
    if v == 0 {
        poly.remove(&e);
    } else {
        poly.insert(e, v);
    }
}
fn convert(poly: &Poly, p: u64) -> P {
    let mut out = P::new();
    for (e, c) in poly {
        put(&mut out, e.clone(), *c, p);
    }
    out
}
fn div(a: &[u32], b: &[u32]) -> bool {
    a.iter().zip(b).all(|(x, y)| x >= y)
}
fn shifted_into(out: &mut P, poly: &P, delta: &[u32], c: u64, p: u64) {
    for (e, v) in poly {
        let ex = e
            .iter()
            .zip(delta)
            .map(|(x, y)| x.checked_add(*y).unwrap())
            .collect();
        put(out, ex, mul(*v, c, p), p);
    }
}
fn normal_form(mut f: P, basis: &[P], p: u64) -> P {
    let mut out = P::new();
    let mut steps = 0;
    while let Some((ex, &c)) = f.last_key_value() {
        steps += 1;
        assert!(steps < 2_000_000, "reduction did not terminate");
        let ex = ex.clone();
        if let Some(g) = basis
            .iter()
            .find(|g| div(&ex, g.last_key_value().unwrap().0))
        {
            let lead = g.last_key_value().unwrap().0;
            let delta: Vec<_> = ex.iter().zip(lead).map(|(x, y)| x - y).collect();
            shifted_into(&mut f, g, &delta, neg(c, p), p);
        } else {
            f.remove(&ex);
            put(&mut out, ex, c, p);
        }
    }
    out
}
fn evaluate(poly: &P, x: &[u64], p: u64) -> u64 {
    let mut sum = 0;
    for (e, &c) in poly {
        let mut t = c;
        for (&x, &n) in x.iter().zip(e) {
            for _ in 0..n {
                t = mul(t, x, p);
            }
        }
        sum = plus(sum, t, p);
    }
    sum
}
fn membership(axis: usize, roots: &[u64], n: usize, p: u64) -> P {
    let mut co = vec![1];
    for &r in roots {
        let mut next = vec![0; co.len() + 1];
        for (i, &v) in co.iter().enumerate() {
            next[i] = plus(next[i], neg(mul(v, r, p), p), p);
            next[i + 1] = plus(next[i + 1], v, p);
        }
        co = next;
    }
    let mut out = P::new();
    for (i, &c) in co.iter().enumerate() {
        let mut e = vec![0; n];
        e[axis] = i as u32;
        put(&mut out, e, c, p);
    }
    out
}
fn nums<T: std::str::FromStr>(s: &str, sep: char) -> Vec<T>
where
    T::Err: std::fmt::Debug,
{
    s.split(sep).map(|x| x.parse().unwrap()).collect()
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 3);
    let reference = std::fs::read_to_string(&args[2]).unwrap();
    let expected: BTreeMap<String, String> = reference
        .lines()
        .skip(1)
        .map(|line| {
            let f: Vec<_> = line.split(',').collect();
            assert_eq!(f.len(), 7);
            assert_eq!(f[0], "verified");
            (f[1].into(), f[6].into())
        })
        .collect();
    assert_eq!(expected.len(), 20);
    let input = std::fs::read_to_string(&args[1]).unwrap();
    println!("seed,prime,widths,points,basis_polynomials,s_pairs,grid_evaluations");
    let mut count = 0;
    let mut seen = BTreeSet::new();
    for line in input.lines() {
        let f: Vec<_> = line.split('\t').collect();
        assert_eq!(f.len(), 5);
        assert!(seen.insert(f[0].to_owned()), "duplicate seed");
        let p: u64 = f[2].parse().unwrap();
        let domains: Vec<Vec<u64>> = f[3].split(';').map(|d| nums(d, ',')).collect();
        let n = domains.len();
        let input_poly: Poly = f[4]
            .split(';')
            .map(|term| {
                let (e, c) = term.split_once(':').unwrap();
                (nums(e, ','), c.parse().unwrap())
            })
            .collect();
        let source = convert(&input_poly, p);
        let (mut actual, reported) =
            split_domain::basis(&input_poly, &domains, p).expect("production basis");
        let mut hash = Sha256::new();
        hash.update((reported as u64).to_le_bytes());
        hash.update((actual.len() as u64).to_le_bytes());
        for g in &actual {
            hash.update((g.len() as u64).to_le_bytes());
            for (e, c) in g {
                hash.update((e.len() as u64).to_le_bytes());
                for d in e {
                    hash.update(d.to_le_bytes());
                }
                hash.update(c.to_le_bytes());
            }
        }
        assert_eq!(
            format!("{:x}", hash.finalize()),
            *expected.get(f[0]).expect("unknown seed"),
            "digest differs from registered run"
        );
        if count == 0 && std::env::var_os("SUMMATION_CHECK_MUTATE").is_some() {
            let g = actual
                .iter_mut()
                .find(|g| g.len() > 1)
                .expect("mutation requires non-leading term");
            let term = g.last_mut().unwrap();
            term.1 = plus(term.1, 1, p);
        }
        let basis: Vec<P> = actual.iter().map(|f| convert(f, p)).collect();
        assert!(!basis.is_empty());
        for g in &basis {
            assert!(!g.is_empty());
            assert_eq!(*g.last_key_value().unwrap().1, 1);
        }
        for (i, g) in basis.iter().enumerate() {
            let lead = g.last_key_value().unwrap().0;
            for (j, h) in basis.iter().enumerate() {
                if i != j {
                    assert!(
                        !div(lead, h.last_key_value().unwrap().0),
                        "nonminimal leading term"
                    );
                }
            }
            for term in g.keys().filter(|e| *e != lead) {
                for h in &basis {
                    assert!(!div(term, h.last_key_value().unwrap().0), "nonreduced term");
                }
            }
        }
        let mut pairs = 0;
        for i in 0..basis.len() {
            for j in i + 1..basis.len() {
                let a = basis[i].last_key_value().unwrap().0;
                let b = basis[j].last_key_value().unwrap().0;
                let lcm: Vec<u32> = a.iter().zip(b).map(|(&x, &y)| x.max(y)).collect();
                let da: Vec<_> = lcm.iter().zip(a).map(|(x, y)| x - y).collect();
                let db: Vec<_> = lcm.iter().zip(b).map(|(x, y)| x - y).collect();
                let mut s = P::new();
                shifted_into(&mut s, &basis[i], &da, 1, p);
                shifted_into(&mut s, &basis[j], &db, p - 1, p);
                assert!(normal_form(s, &basis, p).is_empty(), "Buchberger criterion");
                pairs += 1;
            }
        }
        assert!(
            normal_form(source.clone(), &basis, p).is_empty(),
            "input not in returned ideal"
        );
        for (axis, roots) in domains.iter().enumerate() {
            assert!(
                normal_form(membership(axis, roots, n, p), &basis, p).is_empty(),
                "membership not in returned ideal"
            );
        }
        // Each domain polynomial splits into distinct factors, so the input
        // ideal is radical. Evaluating on all common zeros checks that the
        // returned polynomials lie in it; reduction of the inputs above
        // checks the opposite ideal inclusion.
        let grid: usize = domains.iter().map(|d| d.len()).product();
        let mut zeros = 0;
        for mut k in 0..grid {
            let mut point = vec![0; n];
            for i in (0..n).rev() {
                point[i] = domains[i][k % domains[i].len()];
                k /= domains[i].len();
            }
            if evaluate(&source, &point, p) == 0 {
                zeros += 1;
                assert!(
                    basis.iter().all(|g| evaluate(g, &point, p) == 0),
                    "basis excludes a solution"
                );
            }
        }
        assert_eq!(zeros, reported);
        println!(
            "{},{},{},{},{},{},{}",
            f[0],
            p,
            domains
                .iter()
                .map(|d| d.len().to_string())
                .collect::<Vec<_>>()
                .join("x"),
            zeros,
            basis.len(),
            pairs,
            grid
        );
        count += 1;
    }
    assert_eq!(count, 20);
    assert_eq!(seen, expected.keys().cloned().collect());
}

#[cfg(test)]
mod tests {
    use super::*;

    fn poly(terms: &[(u32, u32, u64)]) -> P {
        let mut out = P::new();
        for &(x, y, c) in terms {
            put(&mut out, vec![x, y], c, 5);
        }
        out
    }

    #[test]
    fn reduction_handles_divisible_and_irreducible_terms() {
        // x^2 - y over F_5: x^2*y - y^2 is divisible; x^2*y + 1
        // leaves y^2 + 1.
        let basis = vec![poly(&[(2, 0, 1), (0, 1, 4)])];
        assert!(normal_form(poly(&[(2, 1, 1), (0, 2, 4)]), &basis, 5).is_empty());
        assert_eq!(
            normal_form(poly(&[(2, 1, 1), (0, 0, 1)]), &basis, 5),
            poly(&[(0, 2, 1), (0, 0, 1)])
        );
    }

    #[test]
    fn reduction_detects_a_missing_spair_generator() {
        // S(x^2-y, xy-1) = x-y^2; this pair is not a Gröbner basis.
        let first = poly(&[(2, 0, 1), (0, 1, 4)]);
        let second = poly(&[(1, 1, 1), (0, 0, 4)]);
        let spair = poly(&[(1, 0, 1), (0, 2, 4)]);
        assert_eq!(
            normal_form(spair.clone(), &[first.clone(), second.clone()], 5),
            spair
        );
        assert!(normal_form(spair.clone(), &[first, second, spair], 5).is_empty());
    }

    #[test]
    fn membership_polynomial_has_exact_roots() {
        let membership = membership(0, &[0, 1, 3], 2, 5);
        for x in 0..5 {
            assert_eq!(
                evaluate(&membership, &[x, 2], 5) == 0,
                [0, 1, 3].contains(&x)
            );
        }
    }
}
