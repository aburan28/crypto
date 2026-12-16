//! A shear adds a map h: Q -> L. Via C, this is an arbitrary
//! bilinear K on Q. Its action is translation by K + K^t.
use crate::{ambient, cross, points::*};
use std::collections::BTreeMap;

fn transpose(k: u32, n: usize) -> u32 {
    let mut m = 0;
    for i in 0..n {
        for j in 0..n {
            m |= u32::from(cross::entry(k, n, j, i)) << (2 * (n * i + j));
        }
    }
    m
}
pub fn sym(k: u32, n: usize) -> u32 {
    ambient::plus(k, transpose(k, n))
}

// A word on Q x Q has two bits per entry in row order. For a
// symmetric difference the long diagonal contributes its low bit.
// A short diagonal is even and contributes its high bit.
pub fn label(a: u32, n: usize) -> usize {
    let mut bits = 0;
    for i in 0..n {
        let x = cross::entry(a, n, i, i);
        let b = if n == 3 && i == 0 {
            x & 1
        } else {
            assert_eq!(x & 1, 0);
            x >> 1
        };
        bits |= usize::from(b) << i;
    }
    bits
}
pub fn difference(x: u32, y: u32) -> u32 {
    // In a two-bit lane, adding the value twice gives its high-bit correction.
    ambient::plus(x, ambient::plus(y, ambient::plus(y, y)))
}
pub fn on_section(code: u32, c: &Chart) -> u32 {
    let b = ambient::decode(code);
    let n = c.q.len();
    let mut a = 0;
    for (i, &x) in c.q.iter().enumerate() {
        for (j, &y) in c.q.iter().enumerate().skip(i) {
            let t = u32::from(ambient::value(&b, x, y));
            a |= (t << (2 * (n * i + j))) | (t << (2 * (n * j + i)));
        }
    }
    a
}
pub struct Shears {
    pub n: usize,
    pub shifts: BTreeMap<u32, u32>, // one K per shift
    pub stabilizer: usize,
}
impl Shears {
    pub fn new(n: usize) -> Self {
        let mut shifts = BTreeMap::new();
        let mut freq = BTreeMap::new();
        let mut symmetric = Vec::new();
        for code in 0..1 << cross::width(n) {
            let k = cross::decode(n, code);
            let t = sym(k, n);
            shifts.entry(t).or_insert(k);
            *freq.entry(t).or_insert(0usize) += 1;
            if k == transpose(k, n) {
                symmetric.push(k);
            }
        }
        let stabilizer = freq[&0];
        assert!(freq.values().all(|&a| a == stabilizer));
        assert_eq!(shifts.len() * stabilizer, 1 << cross::width(n));
        let mut sizes = vec![0; 1 << n];
        for a in symmetric {
            let t = label(a, n);
            sizes[t] += 1;
            assert_eq!(t == 0, shifts.contains_key(&a));
        }
        assert!(sizes.iter().all(|&s| s == shifts.len()));
        Self {
            n,
            shifts,
            stabilizer,
        }
    }
    pub fn orbit(&self) -> usize {
        self.shifts.len()
    }

    // Given two equivalent ambient forms, solve C(h(q_i),q_j)=K_ij,
    // then check the resulting shear on every point and generator.
    pub fn witness(&self, c: &Chart, m: u32, from: u32, to: u32) -> Vec<u8> {
        let n = self.n;
        let delta = difference(on_section(to, c), on_section(from, c));
        let k = self.shifts[&delta];
        let mut h = Vec::new();
        for i in 0..n {
            let matches: Vec<_> = (0..16u8)
                .filter(|&l| {
                    axes(n)
                        .iter()
                        .enumerate()
                        .all(|(j, &y)| cross::value(m, n, l, y) == cross::entry(k, n, i, j))
                })
                .collect();
            assert_eq!(matches.len(), 1);
            let p = c.members[matches[0] as usize];
            if n == 4 || i > 0 {
                assert_eq!(twice(p), 0);
            }
            h.push(p);
        }
        let t = |x: u8| add(x, combine(&h, c.qi[x as usize]));
        let a = ambient::decode(from);
        let b = ambient::decode(to);
        let mut image = [false; 256];
        for x in 0..=255u8 {
            assert_eq!(c.qi[x as usize], c.qi[t(x) as usize]);
            if c.li[x as usize] != 255 {
                assert_eq!(x, t(x));
            }
            assert!(!image[t(x) as usize]);
            image[t(x) as usize] = true;
            for y in BASIS {
                assert_eq!(t(add(x, y)), add(t(x), t(y)));
                assert_eq!(ambient::value(&a, t(x), t(y)), ambient::value(&b, x, y));
            }
        }
        h
    }
}
