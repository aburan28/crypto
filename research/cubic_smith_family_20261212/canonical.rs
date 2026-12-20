//! Trace the three holomorphic differentials and interpolate on entire fibres.
use crate::{carrier::*, field::*, smith::Map};

pub fn powers(d: usize) -> Vec<[usize; 3]> {
    (0..=d)
        .rev()
        .flat_map(|i| (0..=d - i).rev().map(move |j| [i, j, d - i - j]))
        .collect()
}

// Each sign variable z_i has square w_i. Work in the 8-dimensional
// algebra over K, so a single computation covers every choice of lifts.
fn monomial(e: [usize; 3], s: [K; 3], w: [K; 3]) -> [K; 8] {
    let mut v = [Z; 8];
    v[0] = O;
    for (j, n) in e.into_iter().enumerate() {
        for _ in 0..n {
            let mut next = [Z; 8];
            for (mask, c) in v.into_iter().enumerate() {
                for i in 0..3 {
                    let bit = 1 << i;
                    let factor = if mask & bit == 0 { O } else { w[i] };
                    next[mask ^ bit] = next[mask ^ bit] + c * s[i].pow(j as i64) * factor;
                }
            }
            v = next;
        }
    }
    v
}

fn reduce(a: &mut [Vec<K>], cols: usize) -> Vec<usize> {
    let mut pivots = vec![];
    for j in 0..cols {
        let i = pivots.len();
        let Some(k) = (i..a.len()).find(|&k| a[k][j] != Z) else {
            continue;
        };
        a.swap(i, k);
        let inv = a[i][j].inv();
        for c in &mut a[i][j..] {
            *c = *c * inv
        }
        for k in 0..a.len() {
            let r = a[k][j];
            if i == k || r == Z {
                continue;
            }
            for l in j..cols {
                a[k][l] = a[k][l] - r * a[i][l]
            }
        }
        pivots.push(j);
    }
    pivots
}

// If the homogeneous gradient has a common geometric zero, degree-seven
// multiples cannot span every septimic. Full rank certifies smoothness.
pub fn smooth(coeff: &[K]) -> bool {
    let cols = powers(7);
    let mut rows = vec![];
    for j in 0..3 {
        for m in powers(4) {
            let mut row = vec![Z; cols.len()];
            for (&c, e) in coeff.iter().zip(powers(4)) {
                if e[j] == 0 {
                    continue;
                }
                let mut t: [usize; 3] = std::array::from_fn(|i| m[i] + e[i]);
                t[j] -= 1;
                let k = cols.iter().position(|&p| p == t).unwrap();
                row[k] = row[k] + c * f(e[j] as i64)
            }
            rows.push(row);
        }
    }
    reduce(&mut rows, cols.len()).len() == cols.len()
}

fn fibres(g: Map, h: Source, k: usize) -> Vec<(K, [K; 3], [K; 3])> {
    let mut buckets = vec![vec![]; P as usize];
    for x in K::all() {
        if g.den(x) == Z {
            continue;
        }
        let t = g.value(x);
        if t == f(t.0[0]) {
            buckets[t.base() as usize].push(x)
        }
    }
    let mut good = vec![];
    for (i, v) in buckets.into_iter().enumerate() {
        if v.len() != 3 {
            continue;
        }
        let t = f(i as i64);
        let s: [K; 3] = v.try_into().unwrap();
        let values = s.map(|x| carrier(x, h.b));
        let norm = values[0] * values[1] * values[2];
        // Independently evaluate the resultant and its square root in F_p.
        let mut root = g.alpha(h, k).sqrt().unwrap();
        for a in roots() {
            root = root * (t - g.value(a))
        }
        root.base();
        assert_eq!(norm, root.sq());
        assert_eq!((f(3).cube() * norm).sqrt(), None);
        let weights = s.map(|x| (g.den(x) * g.derivative(x, t).inv()).sq() * carrier(x, h.b).inv());
        good.push((t, s, weights));
    }
    assert!(good.len() >= 5);
    good
}

fn equations(d: usize, fibres: &[(K, [K; 3], [K; 3])]) -> Vec<Vec<K>> {
    let mut rows = vec![];
    for &(_, s, w) in fibres {
        let cols: Vec<_> = powers(d).into_iter().map(|e| monomial(e, s, w)).collect();
        for mask in [0, 3, 5, 6] {
            for i in 0..3 {
                rows.push(cols.iter().map(|v| f(v[mask].0[i])).collect());
            }
        }
    }
    rows
}

#[derive(Debug)]
pub struct Model {
    pub fibres: Vec<i64>,
    pub quartic: Vec<K>,
}
pub fn derive(g: Map, h: Source, k: usize) -> Option<Model> {
    let good = fibres(g, h, k);
    let mut conics = equations(2, &good);
    if reduce(&mut conics, 6).len() < 6 {
        return None;
    }
    let rows = equations(4, &good);
    let mut a = rows.clone();
    let pivots = reduce(&mut a, 15);
    assert_eq!(pivots.len(), 14);
    let j = (0..15).find(|i| !pivots.contains(i)).unwrap();
    let mut c = vec![Z; 15];
    c[j] = O;
    for (i, &col) in pivots.iter().enumerate() {
        c[col] = -a[i][j]
    }
    let check = |c: &[K]| {
        rows.iter()
            .all(|row| row.iter().zip(c).fold(Z, |v, (&x, &y)| v + x * y) == Z)
    };
    assert!(check(&c) && smooth(&c));
    let mut bad = c.clone();
    bad[0] = bad[0] + O;
    assert!(!check(&bad));
    Some(Model {
        fibres: good.iter().map(|v| v.0.base()).collect(),
        quartic: c,
    })
}
