//! Exact trace on the 4^8 tuples, using a small Cayley table of
//! reduced classes. No precomputed image size is used for termination.
use crate::{jacobian::*, model::*, torsion::*};
use std::collections::{BTreeMap, BTreeSet};
pub struct Scan {
    pub classes: Vec<Class>,
    pub reps: Vec<u16>,
    pub kernel: Vec<u16>,
    pub ids: Vec<usize>,
    pub f: Vec<usize>,
}
impl Scan {
    pub fn new(m: &Model, a: &Product) -> Self {
        let mut classes = vec![Class::zero()];
        let mut reps = vec![0u16];
        let mut index = BTreeMap::from([(Class::zero(), 0usize)]);
        let mut step = Vec::<[usize; 8]>::new();
        let mut i = 0;
        while i < classes.len() {
            let d = classes[i].clone();
            step.push(std::array::from_fn(|j| {
                let v = 1 << (2 * j);
                let next = d.add(&a.images[j / 2][1 << (2 * (j % 2))], &m.h);
                *index.entry(next.clone()).or_insert_with(|| {
                    reps.push(plus(reps[i], v));
                    classes.push(next);
                    classes.len() - 1
                })
            }));
            i += 1;
            assert!(classes.len() <= 65536);
        }
        assert_eq!(classes.len(), 256);
        let mut ids = vec![0usize; 65536];
        let mut histogram = vec![0; classes.len()];
        histogram[0] = 1;
        for x in 1..=u16::MAX {
            let j = x.trailing_zeros() as usize / 2;
            let prior = x - (1 << (2 * j));
            let id = step[ids[prior as usize]][j];
            ids[x as usize] = id;
            histogram[id] += 1;
        }
        assert!(histogram.iter().all(|&n| n == 256));
        let f = classes
            .iter()
            .map(|d| index[&d.sigma()])
            .collect::<Vec<_>>();
        for x in 0..=u16::MAX {
            let i = ids[x as usize];
            a.check_tuple(x);
            assert_eq!(f[i], ids[a.frob(x) as usize]);
            for j in 0..8 {
                assert_eq!(ids[plus(x, 1 << (2 * j)) as usize], step[i][j]);
            }
        }
        for (i, &x) in reps.iter().enumerate() {
            assert_eq!(ids[x as usize], i);
            assert_eq!(a.trace(m, x), classes[i]);
            assert_eq!(classes[i].times(4, &m.h), Class::zero());
            assert_eq!(classes[i].times(2, &m.h), classes[ids[twice(x) as usize]]);
        }
        let kernel = (0..=u16::MAX)
            .filter(|&x| ids[x as usize] == 0)
            .collect::<Vec<_>>();
        assert_eq!(kernel.len(), 256);
        // A separate zero test uses all 256 × 256 comparisons of
        // the sum for factors 0,1 with the inverse sum for factors 2,3.
        let low = (0..256).map(|x| a.trace(m, x)).collect::<Vec<_>>();
        let high = (0..256)
            .map(|x| a.trace(m, x << 8).negative())
            .collect::<Vec<_>>();
        for x in 0..=u16::MAX {
            assert_eq!(
                ids[x as usize] == 0,
                low[(x & 255) as usize] == high[(x >> 8) as usize]
            );
        }
        Self {
            classes,
            reps,
            kernel,
            ids,
            f,
        }
    }
    pub fn id(&self, x: u16) -> usize {
        self.ids[x as usize]
    }
    pub fn dual_order(&self, i: usize) -> usize {
        if i == 0 {
            1
        } else if self.id(twice(self.reps[i])) == 0 {
            2
        } else {
            4
        }
    }
}

// Exponent of the product 4-Weil pairing in the primitive root
// e4(P0,Q0). Conjugating the chosen basis raises it to 11^i.
pub fn exponent(x: u16, y: u16) -> u8 {
    let mut acc = 0i32;
    for i in 0..4 {
        let (u, v) = (digit(x, i) as i32, digit(y, i) as i32);
        let det = (u % 4) * (v / 4) - (v % 4) * (u / 4);
        acc += if i % 2 == 0 { det } else { -det }
    }
    acc.rem_euclid(4) as u8
}

pub fn pairing(a: &Product, s: &Scan) {
    let mut rows = BTreeSet::new();
    let mut columns = BTreeSet::new();
    let mut untwisted = 0;
    for (j, &x) in s.kernel.iter().enumerate() {
        let mut row = vec![];
        let mut column = vec![];
        for (i, &y) in s.reps.iter().enumerate() {
            // Isotropy makes the value independent of the chosen lift.
            let k = s.kernel[i];
            assert_eq!(exponent(x, k), 0);
            let value = exponent(x, y);
            let fvalue = exponent(a.frob(x), s.reps[s.f[i]]);
            assert_eq!(fvalue, (3 * value) % 4);
            untwisted += usize::from(value != fvalue);
            row.push(value);
            column.push(exponent(k, s.reps[j]));
        }
        assert!(rows.insert(row));
        assert!(columns.insert(column));
    }
    assert!(untwisted > 0);
    println!(
        "pairing rows={} columns={} isotropic=65536 twisted=65536 untwisted mismatches={}",
        rows.len(),
        columns.len(),
        untwisted
    );
}
