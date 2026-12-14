//! Isometries stabilizing L. Compare the binary criterion with a direct
//! extension test for every automorphism of Q, before deduplicating on V.
use crate::{
    ambient,
    binary::{lift, reduce},
    conjugacy::neg,
    cross,
    points::*,
    Case,
};
use std::collections::{BTreeMap, BTreeSet};

pub type Map = [u8; 16];
pub type Perm = [u8; 256];
pub fn identity() -> Perm {
    std::array::from_fn(|i| i as u8)
}
pub fn inverse(g: &Perm) -> Perm {
    let mut back = [0; 256];
    for (x, &y) in g.iter().enumerate() {
        back[y as usize] = x as u8;
    }
    assert_eq!(g.map(|x| back[x as usize]), identity());
    back
}
pub fn commutes(a: &Map, p: &[u8]) -> bool {
    p.iter()
        .enumerate()
        .all(|(i, &y)| a[y as usize] == p[a[i] as usize])
}
pub struct Auto {
    pub q: Map,
    pub v: Map,
}
pub fn short(n: usize, i: usize) -> bool {
    n == 4 || i != 0
}
pub fn automorphisms(n: usize) -> Vec<Auto> {
    let mut out = Vec::new();
    let mut freq = BTreeMap::new();
    for word in 0..1u32 << (4 * n) {
        let cols: Vec<_> = (0..n).map(|i| ((word >> (4 * i)) & 15) as u8).collect();
        if n == 3 && (cols[0] & 1 == 0 || cols[1] & 1 != 0 || cols[2] & 1 != 0) {
            continue;
        }
        let mut q = [0; 16];
        let mut seen = 0u16;
        for (x, y) in q.iter_mut().enumerate() {
            for (i, &col) in cols.iter().enumerate() {
                for _ in 0..coeff(x as u8, n, i) {
                    let carry = if n == 3 { (*y & col & 1) << 1 } else { 0 };
                    *y ^= col ^ carry;
                }
            }
            if seen >> *y & 1 != 0 {
                break;
            }
            seen |= 1 << *y;
        }
        if seen != u16::MAX {
            continue;
        }
        let mut v = [0; 16];
        for x in 0..1 << n {
            v[x as usize] = reduce(n, q[lift(n, x) as usize]);
        }
        for x in 0..16 {
            assert_eq!(reduce(n, q[x as usize]), v[reduce(n, x) as usize]);
        }
        *freq.entry(v).or_insert(0) += 1;
        out.push(Auto { q, v });
    }
    assert_eq!(out.len(), if n == 3 { 192 } else { 20160 });
    assert!(freq.values().all(|&m| m == if n == 3 { 8 } else { 1 }));
    out
}
// Store the norm modulo four on W, and only its parity elsewhere.
// The high bit marks vectors outside W.
pub fn norms(c: &Case) -> Map {
    let mut f = [255; 16];
    let n = c.space.n;
    for x in 0..=255u8 {
        let v = reduce(n, c.row.chart.qi[x as usize]);
        let norm = ambient::value(&c.form, x, x);
        let a = if n == 3 && v & 1 != 0 {
            4 + (norm & 1)
        } else {
            norm
        };
        let old = std::mem::replace(&mut f[v as usize], a);
        assert!(old == 255 || old == a);
    }
    f
}
pub fn allowed(f: &Map, v: &Map, n: usize) -> bool {
    (0..1 << n).all(|x| f[x] == f[v[x] as usize])
}

struct Extension<'a> {
    c: &'a Chart,
    b: &'a ambient::Matrix,
    n: usize,
    pairing: [[u8; 16]; 16],
}
impl<'a> Extension<'a> {
    fn new(c: &'a Case) -> Self {
        let chart = &c.row.chart;
        let b = &c.form;
        let pairing = chart
            .members
            .map(|l| chart.reps.map(|q| ambient::value(b, l, q)));
        Self {
            c: chart,
            b,
            n: c.space.n,
            pairing,
        }
    }
    // Solve for the images of the L generators by the cross pairing.
    // Work on representatives of Q. No binary invariant is used.
    fn solve(&self, u: &Map) -> Option<Perm> {
        let c = self.c;
        let n = self.n;
        let ax = axes(n);
        let mut a = Vec::new();
        for &i in ax {
            let j = (0..16)
                .find(|&j| {
                    ax.iter().all(|&k| {
                        self.pairing[j][u[k as usize] as usize]
                            == self.pairing[i as usize][k as usize]
                    })
                })
                .unwrap();
            a.push(c.members[j]);
        }
        let mut z = Vec::new();
        for (i, &x) in c.q.iter().enumerate() {
            let y = c.reps[u[ax[i] as usize] as usize];
            if short(n, i) {
                let required = combine(&a, c.li[twice(x) as usize]);
                let w = c
                    .members
                    .iter()
                    .map(|&l| add(y, l))
                    .find(|&w| twice(w) == required)?;
                z.push(w);
            } else {
                z.push(y)
            }
        }
        // Repair the Gram matrix by adding elements of L to z_i.
        // For H_ij=B(h_i,z_j), require H+H^t = B(q,q)-B(z,z).
        let mut repaired = Vec::new();
        for (i, &zi) in z.iter().enumerate() {
            let mut row = [0; 4];
            for j in i..n {
                let d = (4 + ambient::value(self.b, c.q[i], c.q[j])
                    - ambient::value(self.b, zi, z[j]))
                    % 4;
                if i == j {
                    if !d.is_multiple_of(2) || (short(n, i) && d != 0) {
                        return None;
                    }
                    row[j] = d / 2;
                } else {
                    assert_eq!(d % 2, 0);
                    row[j] = d;
                }
            }
            let j = (0..16)
                .find(|&j| {
                    ax.iter()
                        .enumerate()
                        .all(|(k, &x)| self.pairing[j][u[x as usize] as usize] == row[k])
                })
                .unwrap();
            let h = c.members[j];
            assert!(!short(n, i) || twice(h) == 0);
            repaired.push(add(zi, h));
        }
        let la: Map = std::array::from_fn(|i| combine(&a, i as u8));
        let qa: Map = std::array::from_fn(|i| combine(&repaired, i as u8));
        let g = identity().map(|x| {
            let q = c.qi[x as usize] as usize;
            let l = c.li[add(x, neg(c.reps[q])) as usize] as usize;
            add(la[l], qa[q])
        });
        validate(c, self.b, &g, u);
        Some(g)
    }
}
pub fn validate(c: &Chart, b: &ambient::Matrix, g: &Perm, q: &Map) {
    assert!(ambient::preserves(b, &BASIS.map(|x| g[x as usize]), 1));
    inverse(g);
    for x in 0..=255u8 {
        let y = g[x as usize];
        assert_eq!(c.qi[y as usize], q[c.qi[x as usize] as usize]);
        for e in BASIS {
            assert_eq!(g[add(x, e) as usize], add(y, g[e as usize]));
        }
    }
}
pub struct Change {
    pub v: Map,
    pub q: Map,
    pub g: Perm,
    pub central: bool,
}
pub struct Group {
    pub maps: Vec<Change>,
    pub norms: Map,
    pub order_q: usize,
    pub central: usize,
}
impl Group {
    pub fn new(c: &Case, autos: &[Auto]) -> Self {
        let f = norms(c);
        let ext = Extension::new(c);
        let n = c.space.n;
        let mut order_q = 0;
        let mut maps = Vec::new();
        let mut seen = BTreeSet::new();
        for a in autos {
            let g = ext.solve(&a.q);
            assert_eq!(g.is_some(), allowed(&f, &a.v, n));
            if let Some(g) = g {
                order_q += 1;
                if seen.insert(a.v) {
                    let central = commutes(&a.v, &c.space.p);
                    maps.push(Change {
                        v: a.v,
                        q: a.q,
                        g,
                        central,
                    });
                }
            }
        }
        assert_eq!(order_q, maps.len() * if n == 3 { 8 } else { 1 });
        let central = maps.iter().filter(|a| a.central).count();
        assert!(central > 0 && maps.len() % central == 0);
        for a in &maps {
            for b in &maps {
                assert!(seen.contains(&a.v.map(|i| b.v[i as usize])));
            }
        }
        Self {
            maps,
            norms: f,
            order_q,
            central,
        }
    }
}
// Pullback by v corresponds to g^{-1} A g. Translate between the
// target word and 2d before and after applying congruence.
pub fn pull(t: u32, v: &Map, n: usize) -> u32 {
    let d = t ^ 2;
    let mut y = 0;
    for i in 0..n {
        for j in i..n {
            let x = lift(n, v[1 << i]);
            let z = lift(n, v[1 << j]);
            if cross::value(d, n, x, z) == 2 {
                y |= crate::binary::entry(n, i, j);
            }
        }
    }
    y ^ 2
}
