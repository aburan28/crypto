//! Independent check by choosing all images of the quotient generators
//! in L. Evaluate actual maps on M instead of using the matrix norm.
use crate::{ambient, cross, obstruction::System, points::*};
use std::collections::BTreeSet;

pub fn encode(c: &Chart, m: u32, h: &[u8]) -> u32 {
    let n = c.q.len();
    let mut k = 0;
    for (i, &p) in h.iter().enumerate() {
        let u = c.li[p as usize];
        assert_ne!(u, 255);
        for (j, &q) in axes(n).iter().enumerate() {
            k |= u32::from(cross::value(m, n, u, q)) << (2 * (n * i + j));
        }
    }
    k
}
pub fn check(sys: &System, c: &Chart, tab: &Table, m: u32, b: u32, delta: u32) {
    let n = c.q.len();
    let d = sys.key.d;
    let f = |x| power(&tab.f, x, d);
    let inv = |x| power(&tab.f, x, 8 - d);
    let form = ambient::decode(b);
    let mu = (11u32.pow(d as u32) % 4) as u8;
    let mut valid = BTreeSet::new();
    let mut all = BTreeSet::new();
    let mut stab = BTreeSet::new();
    let mut bh = BTreeSet::new();
    let mut bs = BTreeSet::new();
    let mut power_count = 0;
    for code in 0..1usize << (4 * n) {
        let h: Vec<_> = (0..n).map(|i| c.members[(code >> (4 * i)) & 15]).collect();
        if h.iter()
            .enumerate()
            .any(|(i, &x)| (n == 4 || i > 0) && twice(x) != 0)
        {
            continue;
        }
        let k = encode(c, m, &h);
        assert!(all.insert(k));
        let t = |x: u8| add(x, combine(&h, c.qi[x as usize]));
        let op = |x| t(f(x));
        let preserves = ambient::preserves(&form, &BASIS.map(op), mu);
        let finite = BASIS.iter().all(|&x| (0..8 / d).fold(x, |p, _| op(p)) == x);
        power_count += usize::from(finite);
        if finite && preserves {
            valid.insert(k);
        }
        // Apply T_h F^d T_h^-1 F^-d to each quotient representative.
        let neg = |x| add(twice(x), x);
        let mut boundary = Vec::with_capacity(n);
        for &x in &c.q {
            let y = inv(x);
            let pre = add(y, neg(combine(&h, c.qi[y as usize])));
            boundary.push(add(t(f(pre)), neg(x)));
        }
        let z = encode(c, m, &boundary);
        bh.insert(z);
        if ambient::preserves(&form, &BASIS.map(t), 1) {
            stab.insert(k);
            bs.insert(z);
        }
    }
    assert_eq!(all.len(), sys.s * sys.by_defect.len());
    assert_eq!(power_count, sys.norm_kernel);
    assert_eq!(stab.len(), sys.s);
    assert_eq!(bh, sys.bh);
    assert_eq!(bs, sys.bs);
    assert_eq!(valid, sys.by_defect[&delta].valid.iter().copied().collect());
}
