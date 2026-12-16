//! K(u,v)=C(h(u),v) identifies shears with all bilinear matrices.
//! Use two bits per entry in row order, beginning at the low end.
use crate::{
    ambient::plus,
    cross,
    points::*,
    shear::{difference, sym},
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Key {
    pub d: usize,
    pub n: usize,
    pub q: [u8; 16],
    pub twist: u8,
}
impl Key {
    pub fn new(n: usize, d: usize, f: &Action) -> Self {
        assert!(matches!(d, 2 | 4));
        assert_eq!(f.twist, (11u32.pow(d as u32) % 4) as u8);
        for i in 0..16 {
            assert_eq!(f.q[f.q[i] as usize], i as u8);
            assert_eq!(f.l[f.l[i] as usize], i as u8);
            if d == 4 {
                assert_eq!(f.q[i], i as u8);
                assert_eq!(f.l[i], i as u8);
            }
        }
        Self {
            d,
            n,
            q: f.q,
            twist: f.twist,
        }
    }
    pub fn name(self) -> String {
        let q = axes(self.n)
            .iter()
            .map(|&x| format!("{:x}", self.q[x as usize]))
            .collect::<String>();
        format!("{}{}-{q}", if self.n == 3 { "M" } else { "E" }, self.d)
    }
    // The preceding test gives P^-1=P for these quotient actions.
    pub fn alpha(self, k: u32) -> u32 {
        let mut a = 0;
        for (i, &x) in axes(self.n).iter().enumerate() {
            for (j, &y) in axes(self.n).iter().enumerate() {
                let v = self.twist
                    * cross::value(k, self.n, self.q[x as usize], self.q[y as usize])
                    % 4;
                a |= u32::from(v) << (2 * (self.n * i + j));
            }
        }
        a
    }
    pub fn norm(self, k: u32) -> u32 {
        if self.d == 4 {
            plus(k, k)
        } else {
            let pair = plus(k, self.alpha(k));
            plus(pair, pair)
        }
    }
}
#[derive(Default)]
pub struct Solutions {
    pub obstruction: u32,
    pub before: usize,
    pub valid: Vec<u32>,
    pub reps: Vec<u32>,
    pub conjugate: usize,
    pub conjugate_orbits: usize,
}
pub struct System {
    pub key: Key,
    pub s: usize,
    pub norm_kernel: usize,
    pub bh: BTreeSet<u32>,
    pub bs: BTreeSet<u32>,
    pub br: BTreeSet<u32>,
    pub by_defect: BTreeMap<u32, Solutions>,
}
fn canonical(x: u32, b: &BTreeSet<u32>) -> u32 {
    b.iter().map(|&t| plus(x, t)).min().unwrap()
}
impl System {
    pub fn new(key: Key) -> Self {
        let n = key.n;
        let mut bh = BTreeSet::new();
        let mut bs = BTreeSet::new();
        let mut br = BTreeSet::new();
        let mut by_defect = BTreeMap::<u32, Solutions>::new();
        let mut norm_kernel = 0;
        let mut fixed_s = 0;
        for a in 0..1 << cross::width(n) {
            let k = cross::decode(n, a);
            let shift = sym(k, n);
            let alpha = key.alpha(k);
            assert_eq!(key.alpha(alpha), k);
            let boundary = difference(k, alpha);
            bh.insert(boundary);
            if shift == 0 {
                bs.insert(boundary);
                fixed_s += usize::from(alpha == k);
            }
            let row = by_defect.entry(shift).or_default();
            row.before += 1;
            if key.norm(k) == 0 {
                row.valid.push(k);
                norm_kernel += 1;
            }
        }
        for &b in &bh {
            assert_eq!(key.norm(b), 0);
            br.insert(sym(b, n));
        }
        assert!(bs.is_subset(&bh));
        assert!(bs.iter().all(|&x| sym(x, n) == 0));
        let s = by_defect[&0].before;
        assert_eq!(s, bs.len() * fixed_s);
        let mut direct = BTreeSet::new();
        for (&r, row) in &mut by_defect {
            assert_eq!(row.before, s);
            assert_eq!(key.norm(r), 0);
            direct.insert(difference(r, key.alpha(r)));
            row.obstruction = canonical(r, &br);
            let mut reps = BTreeSet::new();
            for &k in &row.valid {
                let rep = canonical(k, &bs);
                assert_eq!(sym(rep, n), r);
                assert_eq!(bh.contains(&rep), bh.contains(&k));
                row.conjugate += usize::from(bh.contains(&k));
                reps.insert(rep);
            }
            row.conjugate_orbits = reps.intersection(&bh).count();
            row.reps = reps.into_iter().collect();
            assert_eq!(row.reps.len() * bs.len(), row.valid.len());
            assert_eq!(row.conjugate_orbits * bs.len(), row.conjugate);
            assert_eq!(row.conjugate > 0, row.obstruction == 0);
        }
        assert_eq!(direct, br);
        // All representatives have the same obstruction, and the
        // correction sets correspond by conjugation by a shear.
        for (&r, v) in &by_defect {
            for &b in &br {
                let u = &by_defect[&plus(r, b)];
                assert_eq!(v.obstruction, u.obstruction);
                assert_eq!(
                    (v.valid.len(), v.reps.len(), v.conjugate),
                    (u.valid.len(), u.reps.len(), u.conjugate)
                );
            }
        }
        Self {
            key,
            s,
            norm_kernel,
            bh,
            bs,
            br,
            by_defect,
        }
    }
}
