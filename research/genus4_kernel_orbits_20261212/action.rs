//! Compact coordinates on ker T and characters on ker U. Digits are
//! a,b,c mod 4 followed by d,e mod 2. No basis lookup from a group oracle.
use crate::{scan::*, torsion::*};
use std::collections::BTreeMap;
pub const G: [u16; 5] = [0x1157, 0x0426, 0x4e4e, 0x020a, 0xaaaa];
pub fn unpack(x: u8) -> [u8; 5] {
    [x & 3, (x >> 2) & 3, (x >> 4) & 3, (x >> 6) & 1, x >> 7]
}
pub fn pack([a, b, c, d, e]: [u8; 5]) -> u8 {
    (a % 4) + 4 * (b % 4) + 16 * (c % 4) + 64 * (d % 2) + 128 * (e % 2)
}
pub fn expand(x: u8) -> u16 {
    let mut v = 0;
    for (n, g) in unpack(x).into_iter().zip(G) {
        for _ in 0..n {
            v = plus(v, g)
        }
    }
    v
}
pub fn forward(x: u8) -> u8 {
    let [a, b, c, d, e] = unpack(x);
    pack([a + 2 * d, b + a, c + b, d, e + c])
}
// F multiplies pairing exponents by 11 = -1 mod 4. Solve
// <F x, h'> = -<x,h> for h' in the mixed moduli.
pub fn dual(x: u8) -> u8 {
    let [a, b, c, d, e] = unpack(x);
    let z = (8 - c - 2 * e) % 4;
    let y = (8 - b - z) % 4;
    let t = (8 - a - y) % 4;
    pack([t, y, z, d + t, e])
}
pub fn character(y: u16) -> u8 {
    let mut values = G.map(|v| exponent(v, y));
    for n in &mut values[3..] {
        assert_eq!(*n % 2, 0);
        *n /= 2;
    }
    pack(values)
}
pub fn value(x: u8, y: u8) -> u8 {
    let [a, b, c, d, e] = unpack(x);
    let [p, q, r, s, t] = unpack(y);
    (a * p + b * q + c * r + 2 * (d * s + e * t)) % 4
}
pub struct Codes {
    pub t: BTreeMap<u16, u8>,
    pub u: Vec<u8>,
}
impl Codes {
    pub fn check(a: &Product, s: &Scan) -> Self {
        for (g, n) in G.into_iter().zip([G[1], G[2], G[4], twice(G[0]), 0]) {
            assert_eq!(a.frob(g), plus(g, n))
        }
        let mut t = BTreeMap::new();
        let mut u = vec![0; 256];
        for x in 0..=255 {
            let v = expand(x);
            assert_eq!(s.id(v), 0);
            assert_eq!(a.frob(v), expand(forward(x)));
            assert!(t.insert(v, x).is_none());
            let i = x as usize;
            let h = character(s.reps[i]);
            assert_eq!(dual(h), character(s.reps[s.f[i]]));
            u[i] = h;
        }
        assert!(t.keys().copied().eq(s.kernel.iter().copied()));
        let mut sorted = u.clone();
        sorted.sort();
        assert!(sorted.into_iter().eq(0..=255));
        for v in 0..=u16::MAX {
            assert_eq!(u[s.id(v)], character(v));
        }
        for (&v, &x) in &t {
            for (i, &y) in u.iter().enumerate() {
                assert_eq!(value(x, y), exponent(v, s.reps[i]));
                assert_eq!(value(forward(x), dual(y)), (3 * value(x, y)) % 4);
            }
        }
        println!("compact actions=512 character lifts=65536 generators={G:04x?}");
        Self { t, u }
    }
}
