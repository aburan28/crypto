//! A conservative zero test that needs no compatible choices of radicals.
//! Reject if *any* choices of roots could produce a zero.
use crate::{carrier::*, field::*};

fn thomae(h: Source, k: usize) -> [K; 8] {
    let mut w = [h.c; 7];
    for (i, a) in roots().into_iter().enumerate() {
        w[2 * i] = a;
        w[2 * i + 1] = h.beta[(i + k) % 3]
    }
    std::array::from_fn(|mask| {
        // Exchange members of each indicated pair in {0,2,4,6}.
        let side = |i: usize| i == 6 || ((mask >> (i / 2)) & 1) == i % 2;
        let mut v = O;
        for j in 0..7 {
            for i in 0..j {
                if side(i) == side(j) {
                    v = v * (w[i] - w[j])
                }
            }
        }
        assert_ne!(v, Z);
        v
    })
}

// K[i], i^2 = -1. Every member of K has a square root in K[i].
fn sqrt(x: K) -> (K, K) {
    if let Some(y) = x.sqrt() {
        (y, Z)
    } else {
        (Z, (-x).sqrt().unwrap())
    }
}
fn zero(terms: &[(K, K)], order: usize, (a, b): (K, K)) -> bool {
    let Some((&(mut x, mut y), rest)) = terms.split_first() else {
        return (a, b) == (Z, Z);
    };
    for _ in 0..order {
        if zero(rest, order, (a + x, b + y)) {
            return true;
        }
        (x, y) = if order == 2 { (-x, -y) } else { (-y, x) };
    }
    false
}
pub fn fourth_root(x: K) -> (K, K) {
    if let Some(y) = x.sqrt() {
        return sqrt(y);
    }
    let (a, b) = sqrt((-x).sqrt().unwrap());
    let d = f(2).sqrt().unwrap().inv();
    ((a - b) * d, (a + b) * d)
}
fn possible(terms: &[(K, K)], order: usize) -> bool {
    terms.is_empty() || zero(&terms[1..], order, terms[0])
}

// For shift 0 we need eight square roots. For a nonzero shift there
// are four fourth roots after combining equal terms of even parity.
// Since Q = 7 mod 8, sqrt(2) lies in K and (1+i)/sqrt(2)
// is a fourth root of -1. This gives every needed radical in K[i].
pub fn passes(h: Source, k: usize) -> bool {
    let r = thomae(h, k);
    // Cover both the unsigned products and the analytic Thomae sign.
    // For shift != 0 the latter contributes one common factor.
    let signed: [K; 8] =
        std::array::from_fn(|i| if i.count_ones() % 2 == 0 { r[i] } else { -r[i] });
    if possible(&r.map(sqrt), 2) || possible(&signed.map(sqrt), 2) {
        return false;
    }
    for shift in 1..8 {
        let mut products = vec![];
        for i in 0..8 {
            if i < (i ^ shift) {
                products.push(r[i] * r[i ^ shift])
            }
        }
        let terms: Vec<_> = products.into_iter().map(fourth_root).collect();
        if possible(&terms, 4) {
            return false;
        }
    }
    true
}
