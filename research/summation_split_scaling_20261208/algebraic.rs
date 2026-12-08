//! Independent polynomial reduction and grid checks for scaled S4 bases.
//! Polynomial helpers are adapted from examples/split_domain_algebraic_check.rs.
use crypto_lib::cryptanalysis::f4_fp::{normalise, Ordering, Poly};
use std::collections::BTreeMap;
mod gcd {
    pub use crypto_lib::gcd::int;
}
mod cryptanalysis {
    pub mod challenge_ladder {
        pub use crypto_lib::cryptanalysis::challenge_ladder::is_prime_u64;
    }
    #[cfg(test)]
    pub mod f4_fp {
        pub use crypto_lib::cryptanalysis::f4_fp::{f4, reduce, F4Options};
    }
}
#[path = "../../src/cryptanalysis/f4_fp/split_domain_scaled/mod.rs"]
mod candidate;
#[allow(dead_code)]
#[path = "generator.rs"]
mod generator;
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
fn main() {
    println!("prime,width,points,basis_polynomials,s_pairs,grid_evaluations");
    for p in [65_519u64, 4_294_967_291] {
        let width = 160usize;
        let (_, domain, poly) = generator::fixture(p, width);
        let input: Poly = poly.iter().map(|(e, c)| (e.to_vec(), *c)).collect();
        let source = convert(&input, p);
        let domains = vec![domain.clone(); 3];
        let (mut result, reported) =
            candidate::basis_with_limits(&input, &domains, p, candidate::Limits::scaled()).unwrap();
        if std::env::var_os("SUMMATION_SCALE_MUTATE").is_some() {
            let term = result
                .iter_mut()
                .find(|g| g.len() > 1)
                .expect("nonconstant basis")
                .last_mut()
                .unwrap();
            term.1 = plus(term.1, 1, p);
        }
        let basis: Vec<P> = result.iter().map(|g| convert(g, p)).collect();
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
            for e in g.keys().filter(|e| *e != lead) {
                for h in &basis {
                    assert!(!div(e, h.last_key_value().unwrap().0), "nonreduced term");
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
        for axis in 0..3 {
            assert!(
                normal_form(membership(axis, &domain, 3, p), &basis, p).is_empty(),
                "membership not in returned ideal"
            );
        }
        // Split squarefree domains make the input ideal radical. Evaluate all
        // its zeros to verify the reverse containment of ideals. This checker
        // contracts x and y separately using u128 operations, then evaluates
        // every z independently, without using the symmetry optimization.
        let mut powers = vec![[1u64; 5]; width];
        for (i, row) in powers.iter_mut().enumerate() {
            for e in 1..5 {
                row[e] = mul(row[e - 1], domain[i], p);
            }
        }
        let mut zeros = 0;
        for x in 0..width {
            for y in 0..width {
                let mut coefficient = [0u64; 5];
                for (e, &c) in &poly {
                    assert!(e.iter().all(|&a| a < 5));
                    let xy = mul(powers[x][e[0] as usize], powers[y][e[1] as usize], p);
                    let k = e[2] as usize;
                    coefficient[k] = plus(coefficient[k], mul(c, xy, p), p);
                }
                for &z in &domain {
                    let mut v = coefficient[4];
                    for e in (0..4).rev() {
                        v = plus(mul(v, z, p), coefficient[e], p);
                    }
                    if v == 0 {
                        let point = [domain[x], domain[y], z];
                        assert_eq!(evaluate(&source, &point, p), 0);
                        assert!(
                            basis.iter().all(|g| evaluate(g, &point, p) == 0),
                            "basis excludes a solution"
                        );
                        zeros += 1;
                    }
                }
            }
        }
        assert_eq!(zeros, reported);
        println!(
            "{p},{width},{zeros},{},{pairs},{}",
            basis.len(),
            width.pow(3)
        );
    }
}
