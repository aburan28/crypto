//! Intrinsic tests for this family of quartic isometries.
//! A direction v of order two defines x -> x + (B(v,x)/2) v.
use crate::{
    ambient::{value, Matrix},
    points::*,
};
use std::collections::BTreeMap;

pub const V0: u8 = 32; // 2Z in trace coordinates
pub type Basis = [u8; 5];
pub fn neg(x: u8) -> u8 {
    add(x, twice(x))
}
pub fn direction(b: &Matrix, v: u8, x: u8) -> u8 {
    assert_eq!(twice(v), 0);
    match value(b, v, x) {
        0 => 0,
        2 => v,
        _ => unreachable!(),
    }
}
pub fn halves(b: &Matrix, v: u8) -> u8 {
    let mut mask = 0u8;
    for x in 0..=255u8 {
        if twice(x) == v {
            mask |= 1 << value(b, x, x);
        }
    }
    mask
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Identity,
    Higher,
    Outside,
    Odd,
    AutOnly,
    Isometric,
}
impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Self::Identity => "identity",
            Self::Higher => "larger_image",
            Self::Outside => "outside_2M",
            Self::Odd => "odd_half",
            Self::AutOnly => "aut_only",
            Self::Isometric => "isometric",
        }
    }
    pub fn aut(self) -> bool {
        matches!(self, Self::AutOnly | Self::Isometric)
    }
    pub fn iso(self) -> bool {
        self == Self::Isometric
    }
}
pub fn classify(size: usize, mask: u8, reference: u8) -> Kind {
    if size == 1 {
        return Kind::Identity;
    }
    if size > 2 {
        return Kind::Higher;
    }
    if mask == 0 {
        return Kind::Outside;
    }
    if mask & 0b1010 != 0 {
        return Kind::Odd;
    }
    if mask & reference == 0 {
        return Kind::AutOnly;
    }
    Kind::Isometric
}

pub fn apply(g: Basis, x: u8) -> u8 {
    let mut y = 0;
    for (p, k) in g.into_iter().zip(unpack(x)) {
        for _ in 0..k {
            y = add(y, p);
        }
    }
    y
}

// Independent automorphism check. Lift all GL(3,2) bases with short
// generators unchanged. Test the conjugation equation on generators.
pub fn linear_changes() -> Vec<Basis> {
    let short = [64, 128];
    let mut v = Vec::new();
    for i in 1..=21u8 {
        if i & !0x15 == 0 {
            v.push(i);
        }
    }
    let mut out = Vec::new();
    for &x in &v {
        for &y in &v {
            for &z in &v {
                if x != y && x != z && y != z && x ^ y != z {
                    out.push([x, y, z, short[0], short[1]]);
                }
            }
        }
    }
    assert_eq!(out.len(), 168);
    out
}
pub fn linear_witness(all: &[Basis], b: &Matrix, v: u8) -> Option<Basis> {
    all.iter().copied().find(|g| {
        twice(g[2]) == v
            && g.iter()
                .enumerate()
                .all(|(i, &p)| direction(b, v, p) == if i == 0 { v } else { 0 })
    })
}

// Search actual reflections, also checking L setwise. Include the
// identity separately. All positive decisions have explicit witnesses.
pub fn reflections(b: &Matrix, c: &Chart) -> BTreeMap<u8, Basis> {
    let mut out = BTreeMap::from([(V0, BASIS)]);
    for z in 0..=255u8 {
        if value(b, z, z) != 2 {
            continue;
        }
        let g = BASIS.map(|x| (0..value(b, x, z)).fold(x, |y, _| add(y, z)));
        if c.l.iter().all(|&l| c.li[apply(g, l) as usize] != 255) {
            out.entry(twice(g[2])).or_insert(g);
        }
    }
    out
}

pub fn verify(
    data: &Data,
    r: &Row,
    b: &Matrix,
    g: Basis,
    tr: &[u8; 256],
    du: &[u8; 256],
    isometry: bool,
) {
    let mut seen = [false; 256];
    let mut change = [0; 256];
    let mut dual = [0; 256];
    for x in 0..=255u8 {
        let i = x as usize;
        let y = apply(g, x);
        assert!(!seen[y as usize]);
        seen[y as usize] = true;
        change[i] = y;
        dual[data.phi[i] as usize] = data.phi[y as usize];
        if isometry {
            assert_eq!(r.chart.li[i] == 255, r.chart.li[y as usize] == 255);
        }
    }
    if isometry {
        assert!(crate::ambient::preserves(b, &g, 1));
    }
    for (a, h, f) in [(tr, &change, &data.tr.f), (du, &dual, &data.du.f)] {
        for x in 0..=255u8 {
            let y = h[x as usize];
            assert_eq!(a[y as usize], h[power(f, x, 4) as usize]);
            for p in BASIS {
                assert_eq!(h[add(x, p) as usize], add(y, h[p as usize]));
            }
        }
    }
}
