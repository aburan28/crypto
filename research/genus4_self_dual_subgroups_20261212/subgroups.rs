//! Every isotropic subgroup of order 16 by index-two extensions.
use crate::module::*;
use std::collections::{BTreeMap, BTreeSet};

pub type Sub = [u8; 16];
pub fn span(gens: &[u8]) -> Vec<u8> {
    let mut out = BTreeSet::from([0]);
    for &x in gens {
        let mut v = 0;
        let current = out.clone();
        for _ in 1..order(x) {
            v = add(v, x);
            out.extend(current.iter().map(|&y| add(y, v)));
        }
    }
    out.into_iter().collect()
}
pub fn generators(g: &Sub) -> Vec<u8> {
    let mut gens = Vec::new();
    for &x in g
        .iter()
        .filter(|&&x| order(x) == 4)
        .take(1)
        .chain(g.iter().filter(|&&x| order(x) == 2))
    {
        if !span(&gens).contains(&x) {
            gens.push(x);
        }
    }
    assert_eq!(span(&gens), *g);
    assert_eq!(gens.iter().map(|&x| order(x)).product::<u8>(), 16);
    gens
}
pub fn moved(g: &Sub, t: Map) -> Sub {
    let mut h = g.map(|x| apply(t, x));
    h.sort_unstable();
    h
}
pub fn stable(g: &Sub) -> bool {
    g.iter().all(|&x| g.contains(&f4(x)))
}
pub fn kind(g: &Sub) -> usize {
    match g.iter().filter(|&&x| double(x) == 0).count() {
        16 => 0,
        8 => 1,
        _ => panic!("unexpected order-two rank"),
    }
}
pub const TYPES: [&str; 2] = ["C2^4", "C4+C2^2"];

pub struct Census {
    pub all: BTreeSet<Sub>,
    pub stable: [Vec<Sub>; 2],
    pub layers: [usize; 4],
}
fn isotropic_layers(f: &Form) -> (BTreeSet<Sub>, [usize; 4]) {
    let mut sets = BTreeSet::from([vec![0]]);
    let mut sizes = [0; 4];
    for n in &mut sizes {
        let mut next = BTreeSet::new();
        for h in sets {
            for x in 1..=255u8 {
                if h.contains(&x) || !h.contains(&double(x)) || f.value(x, x) != 0 {
                    continue;
                }
                if !h.iter().all(|&y| f.value(x, y) == 0) {
                    continue;
                }
                let mut k = h.clone();
                k.extend(h.iter().map(|&y| add(x, y)));
                k.sort_unstable();
                next.insert(k);
            }
        }
        *n = next.len();
        sets = next;
    }
    (
        sets.into_iter().map(|v| v.try_into().unwrap()).collect(),
        sizes,
    )
}

// Independent count via the two binary spaces. Nonzero projection v
// gives a plane in 2M and an isotropic line in the small binary block.
fn predicted(f: &Form, quartic: bool) -> [usize; 2] {
    let lines = (1..4).filter(|j| f.value(j * 64, j * 64) == 0).count();
    let mut lifts = 0;
    for v in [1, 4, 5, 16, 17, 20, 21] {
        if quartic && v != 16 {
            continue;
        }
        let choices = (0..4)
            .filter(|&j| f.value(v + j * 64, v + j * 64) == 0)
            .count();
        // For each small-block component there are 8 high-bit lifts.
        // Divide by 8 order-four elements per subgroup.
        lifts += lines * choices;
    }
    [lines, lifts]
}
pub fn census(f: &Form) -> Census {
    let (all, layers) = isotropic_layers(f);
    let mut keep: [Vec<Sub>; 2] = Default::default();
    let mut geom = [0; 2];
    for g in &all {
        assert!(f.isotropic(g));
        assert_eq!(f.complement(g), *g);
        let t = kind(g);
        geom[t] += 1;
        let fixed = stable(g);
        // This equivalence uses B(X,Z)=1 and B(Y,Z)=B(Z,Z)=0 modulo two.
        if f.degree == 4 {
            assert_eq!(fixed, g.iter().all(|&x| x & 1 == 0));
        }
        if f.degree == 8 || fixed {
            keep[t].push(*g);
        }
    }
    assert_eq!(geom, predicted(f, false));
    assert_eq!(keep.each_ref().map(Vec::len), predicted(f, f.degree == 4));
    Census {
        all,
        stable: keep,
        layers,
    }
}

// Enumerate ordered image tuples with the correct column orders and
// Gram matrix. Perfection forces each completed homomorphism to be
// injective. No expected order is used to truncate the search.
pub fn self_isometries(f: &Form, mut visit: impl FnMut(Map)) -> usize {
    fn extend(
        f: &Form,
        choices: &[Vec<u8>; 5],
        t: &mut Map,
        j: usize,
        visit: &mut impl FnMut(Map),
    ) -> usize {
        if j == 5 {
            if !f.stable(*t) {
                return 0;
            }
            assert_eq!(f.pull(*t), f.p);
            visit(*t);
            return 1;
        }
        let mut total = 0;
        for &x in &choices[j] {
            if (0..j).all(|i| f.value(t[i], x) == f.p[i][j]) {
                t[j] = x;
                total += extend(f, choices, t, j + 1, visit);
            }
        }
        total
    }
    let choices = std::array::from_fn(|j| {
        (1..=255u8)
            .filter(|&x| order(x) == order(BASIS[j]) && f.value(x, x) == f.p[j][j])
            .collect()
    });
    extend(f, &choices, &mut [0; 5], 0, &mut visit)
}

#[derive(Clone, Copy)]
pub struct Hit {
    pub count: usize,
    pub witness: Map,
}
pub type Action = [BTreeMap<Sub, Hit>; 2];
pub fn orbits(f: &Form, c: &Census) -> Action {
    let mut hits: Action = Default::default();
    let n = self_isometries(f, |t| {
        for (i, h) in hits.iter_mut().enumerate() {
            if let Some(g) = c.stable[i].first() {
                let y = moved(g, t);
                h.entry(y)
                    .or_insert(Hit {
                        count: 0,
                        witness: t,
                    })
                    .count += 1;
            }
        }
    });
    assert_eq!(n, f.size);
    for (i, h) in hits.iter().enumerate() {
        assert!(h.keys().copied().eq(c.stable[i].iter().copied()));
        for (g, entry) in h {
            assert_eq!(entry.count * h.len(), n);
            assert_eq!(moved(&c.stable[i][0], entry.witness), *g);
        }
    }
    hits
}
