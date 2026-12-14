//! Independent exhaustive restriction of ambient matrices. This module
//! does not use the doubling criterion or the quartic row criterion.
use crate::points::*;
use std::collections::BTreeMap;

pub type Matrix = [[u8; 5]; 5];
// Same 21-bit order as #7960 and #7974.
pub fn decode(mut code: u32) -> Matrix {
    let mut m = [[0; 5]; 5];
    for i in 0..5 {
        for j in i..5 {
            let bits = if j < 3 { 2 } else { 1 };
            let a = ((code & ((1 << bits) - 1)) << (2 - bits)) as u8;
            m[i][j] = a;
            m[j][i] = a;
            code >>= bits;
        }
    }
    assert_eq!(code, 0);
    m
}
pub fn value(m: &Matrix, x: u8, y: u8) -> u8 {
    let v = unpack(y);
    let mut t = 0u16;
    for (a, row) in unpack(x).into_iter().zip(m) {
        for (&b, c) in row.iter().zip(v) {
            t += u16::from(a * b * c);
        }
    }
    (t % 4) as u8
}
// Injectivity on M[2] suffices. Test the five binary row vectors
// B(2X,-)/2, B(2Y,-)/2, B(2Z,-)/2, B(R,-)/2 and B(S,-)/2.
pub fn perfect(m: &Matrix) -> bool {
    let mut pivots = [0u8; 5];
    for (i, row) in m.iter().enumerate() {
        let mut v = 0;
        for (j, &b) in row.iter().enumerate() {
            v |= ((b >> usize::from(i >= 3)) & 1) << j;
        }
        while v != 0 {
            let k = v.trailing_zeros() as usize;
            if pivots[k] == 0 {
                pivots[k] = v;
                break;
            }
            v ^= pivots[k];
        }
        if v == 0 {
            return false;
        }
    }
    true
}
pub fn preserves(m: &Matrix, images: &[u8; 5], twist: u8) -> bool {
    for (i, &x) in images.iter().enumerate() {
        for (j, &y) in images.iter().enumerate().skip(i) {
            if value(m, x, y) != twist * m[i][j] % 4 {
                return false;
            }
        }
    }
    true
}
pub struct Forms {
    pub list: Vec<(u32, bool)>,
}
impl Forms {
    pub fn new(data: &Data) -> Self {
        let f = [1, 2, 4].map(|d| BASIS.map(|x| power(&data.tr.f, x, d)));
        let mut list = Vec::new();
        for code in 0..1 << 21 {
            let m = decode(code);
            if !perfect(&m) {
                continue;
            }
            assert!(!preserves(&m, &f[0], 3));
            assert!(!preserves(&m, &f[1], 1));
            list.push((code, preserves(&m, &f[2], 1)));
        }
        assert_eq!(list.len(), 458752);
        assert_eq!(list.iter().filter(|x| x.1).count(), 65536);
        Self { list }
    }
}
#[derive(Default, Debug)]
pub struct Fiber {
    pub codes: Vec<u32>,
    pub counts: [u32; 2],
    pub first: [Option<u32>; 2],
}
impl Fiber {
    fn push(&mut self, code: u32, q: bool) {
        self.codes.push(code);
        if q {
            self.counts[0] += 1;
            self.first[0].get_or_insert(code);
        }
        self.counts[1] += 1;
        self.first[1].get_or_insert(code);
    }
}
pub fn restriction(m: &Matrix, c: &Chart) -> (u32, u32) {
    let mut l = 0;
    let mut r = 0;
    let n = c.l.len();
    for (i, &x) in c.l.iter().enumerate() {
        for &y in &c.l[i..] {
            l = (l << 2) | u32::from(value(m, x, y));
        }
        for (j, &y) in c.q.iter().enumerate() {
            r |= u32::from(value(m, x, y)) << (2 * (n * i + j));
        }
    }
    (l, r)
}
// Lane-wise addition modulo four, with one carry in each lane.
pub fn plus(x: u32, y: u32) -> u32 {
    x ^ y ^ ((x & y & 0x55555555) << 1)
}
pub fn restrict_all(forms: &Forms, c: &Chart) -> BTreeMap<u32, Fiber> {
    let lo: Vec<_> = (0..1024).map(|x| restriction(&decode(x), c)).collect();
    let hi: Vec<_> = (0..2048)
        .map(|y| restriction(&decode(y << 10), c))
        .collect();
    let mut out = BTreeMap::<u32, Fiber>::new();
    for &(code, q) in &forms.list {
        let (a, b) = lo[(code & 1023) as usize];
        let (u, v) = hi[(code >> 10) as usize];
        if plus(a, u) == 0 {
            out.entry(plus(b, v)).or_default().push(code, q);
        }
    }
    out
}
