//! Left Galois action: sigma B(x,y) = 11 B(F^-1 x,F^-1 y).
//! All point images are looked up by #7952 Frobenius successors.
use crate::{
    ambient::{self, Forms},
    cross,
    points::*,
    shear::*,
};

pub fn transform(code: u32, images: &[u8; 5], twist: u8) -> u32 {
    let b = ambient::decode(code);
    let mut out = 0;
    let mut pos = 0;
    for (i, &x) in images.iter().enumerate() {
        for (j, &y) in images.iter().enumerate().skip(i) {
            let a = twist * ambient::value(&b, x, y) % 4;
            let shift = usize::from(j >= 3);
            if shift != 0 {
                assert_eq!(a & 1, 0);
            }
            out |= u32::from(a >> shift) << pos;
            pos += 2 - shift;
        }
    }
    out
}
pub struct Galois {
    next: Vec<u32>,
}
impl Galois {
    pub fn new(data: &Data, forms: &Forms) -> Self {
        let inv = BASIS.map(|x| power(&data.tr.f, x, 7));
        let mut next = vec![u32::MAX; 1 << 21];
        for &(code, _) in &forms.list {
            next[code as usize] = transform(code, &inv, 3);
        }
        let g = Self { next };
        for &(code, four) in &forms.list {
            assert_ne!(g.apply(code, 2), code);
            assert_eq!(g.apply(code, 4) == code, four);
            assert_eq!(g.apply(code, 8), code);
        }
        g
    }
    pub fn apply(&self, mut k: u32, d: usize) -> u32 {
        for _ in 0..d {
            k = self.next[k as usize];
        }
        k
    }
}
pub fn actions(r: &Row, data: &Data) -> [Option<Action>; 4] {
    [1, 2, 4, 8].map(|d| {
        let a = r.chart.action(&data.tr, d);
        let b = r.dual.action(&data.du, d);
        assert_eq!(a.is_some(), d % r.set == 0);
        assert_eq!(a.is_some(), b.is_some());
        if let (Some(t), Some(u)) = (&a, &b) {
            assert_eq!(t.l, u.l);
            assert_eq!(t.q, u.q);
            assert_eq!((0..16u8).all(|x| t.l[x as usize] == x), d % r.split == 0);
        }
        a
    })
}
pub fn base(n: usize, m: u32, actions: &[Option<Action>; 4]) -> usize {
    let mut least = 0;
    for (i, a) in actions.iter().enumerate() {
        let d = 1 << i;
        let defined = a.as_ref().is_some_and(|f| cross::equivariant(m, n, f));
        if defined && least == 0 {
            least = d;
        }
        assert_eq!(defined, least != 0 && d % least == 0);
    }
    assert_ne!(least, 0);
    least
}

// Predict the affine action from an anchor and the inverse quotient
// matrix. A short generator cannot acquire an odd long coordinate.
// Twice a long generator contributes zero to a difference of norms.
fn linear(n: usize, t: usize, action: &Action) -> usize {
    let mut out = 0;
    let start = usize::from(n == 3);
    if start == 1 {
        out = t & 1;
    }
    for i in start..n {
        let x = action.q.iter().position(|&x| x == axes(n)[i]).unwrap() as u8;
        if n == 3 {
            assert_eq!(x & 1, 0);
        }
        for j in start..n {
            out ^= ((t >> j) & 1 & usize::from(coeff(x, n, j))) << i;
        }
    }
    out
}
fn shift(c: &Chart, anchor: u32, table: &Table, d: usize) -> usize {
    let b = ambient::decode(anchor);
    let n = c.l.len();
    let mut t = 0;
    for (i, &x) in c.q.iter().enumerate() {
        let y = power(&table.f, x, 8 - d);
        let old = ambient::value(&b, x, x);
        let new = ambient::value(&b, y, y) * (if d == 1 { 3 } else { 1 });
        let delta = (new + 4 - old) % 4;
        let bit = if n == 3 && i == 0 {
            delta & 1
        } else {
            assert_eq!(delta & 1, 0);
            delta / 2
        };
        t |= usize::from(bit) << i;
    }
    t
}
pub struct Classes {
    pub first: Vec<u32>,
    pub perm: Vec<usize>,
    pub least: Vec<usize>,
    pub lift: usize,
}
impl Classes {
    pub fn fixed(&self, d: usize) -> usize {
        self.least.iter().filter(|&&k| d.is_multiple_of(k)).count()
    }
    pub fn classify(
        r: &Row,
        s: &Shears,
        fiber: &ambient::Fiber,
        g: &Galois,
        d: usize,
        act: &Action,
        tab: &Table,
    ) -> Self {
        let c = &r.chart;
        let n = s.n;
        let v = &fiber.codes;
        let a = v[0];
        assert!(v.windows(2).all(|p| p[0] < p[1]));
        assert_eq!(v.len(), s.orbit() << n);
        let origin = on_section(a, c);
        let mut first = vec![u32::MAX; 1 << n];
        let mut diffs = vec![0; 1 << n];
        let mut counts = vec![0; 1 << n];
        let mut labels = Vec::with_capacity(v.len());
        let mut all = Vec::with_capacity(v.len());
        for &code in v {
            let delta = difference(on_section(code, c), origin);
            let t = label(delta, n);
            if counts[t] == 0 {
                first[t] = code;
                diffs[t] = delta;
            }
            let step = difference(delta, diffs[t]);
            assert!(s.shifts.contains_key(&step));
            counts[t] += 1;
            all.push((t, step));
            labels.push(t);
        }
        assert!(counts.iter().all(|&k| k == s.orbit()));
        all.sort_unstable();
        assert!(all.windows(2).all(|p| p[0] != p[1]));
        let affine = shift(c, a, tab, d);
        let perm: Vec<_> = (0..1 << n).map(|t| affine ^ linear(n, t, act)).collect();
        // Check on every lift, also testing that the ambient code stays
        // in this exact fiber. Every higher action is a power of this one.
        let mut cycle = Vec::with_capacity(v.len());
        for (i, &code) in v.iter().enumerate() {
            let j = v.binary_search(&g.apply(code, d)).unwrap();
            assert_eq!(labels[j], perm[labels[i]]);
            cycle.push(j);
        }
        let least: Vec<_> = (0..1 << n)
            .map(|t| {
                let mut y = t;
                let k = (1..=8 / d)
                    .find(|_| {
                        y = perm[y];
                        y == t
                    })
                    .unwrap();
                d * k
            })
            .collect();
        let lift = if d <= 4 && fiber.counts[0] > 0 { 4 } else { 8 };
        for (i, &t) in labels.iter().enumerate() {
            let mut j = i;
            let e = (1..=8 / d)
                .find(|_| {
                    j = cycle[j];
                    j == i
                })
                .unwrap()
                * d;
            assert_eq!(e, lift);
            assert_eq!(lift % least[t], 0);
        }
        Self {
            first,
            perm,
            least,
            lift,
        }
    }
}
pub fn digits(v: &[usize]) -> String {
    v.iter()
        .map(|&i| char::from_digit(i as u32, 16).unwrap())
        .collect()
}
