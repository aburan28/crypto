//! Subsets are canonical sorted arrays of packed #7952 trace words.
use std::collections::BTreeSet;
pub type Sub = [u8; 16];
pub const BASIS: [u8; 5] = [1, 4, 16, 64, 128];
pub fn unpack(x: u8) -> [u8; 5] {
    [x & 3, x >> 2 & 3, x >> 4 & 3, x >> 6 & 1, x >> 7]
}
pub fn pack([a, b, c, d, e]: [u8; 5]) -> u8 {
    (a % 4) + 4 * (b % 4) + 16 * (c % 4) + 64 * (d % 2) + 128 * (e % 2)
}
pub fn add(x: u8, y: u8) -> u8 {
    x ^ y ^ ((x & y & 0x15) << 1)
}
pub fn double(x: u8) -> u8 {
    add(x, x)
}
pub fn words(g: &[u8]) -> String {
    g.iter()
        .map(|x| format!("{x:02x}"))
        .collect::<Vec<_>>()
        .join(" ")
}
pub fn span(g: &[u8]) -> Vec<u8> {
    let mut s = BTreeSet::from([0]);
    for &x in g {
        let prev = s.clone();
        for a in [x, double(x), add(x, double(x))] {
            s.extend(prev.iter().map(|&y| add(y, a)));
        }
    }
    s.into_iter().collect()
}
pub fn generators(l: &Sub) -> Vec<u8> {
    let (mut gens, mut doubled) = (Vec::new(), Vec::new());
    for &x in l {
        if !span(&doubled).contains(&double(x)) {
            gens.push(x);
            doubled.push(double(x));
        }
    }
    for &x in l {
        if double(x) == 0 && !span(&gens).contains(&x) {
            gens.push(x);
        }
    }
    assert_eq!(span(&gens), *l);
    assert_eq!(gens.len() + doubled.len(), 4);
    gens
}
pub fn all_subgroups() -> BTreeSet<Sub> {
    let mut sets = BTreeSet::from([vec![0u8]]);
    let mut layers = Vec::new();
    for _ in 0..4 {
        let mut next = BTreeSet::new();
        for h in sets {
            for x in 1..=255u8 {
                if h.contains(&x) || !h.contains(&double(x)) {
                    continue;
                }
                let mut g = h.clone();
                g.extend(h.iter().map(|&y| add(x, y)));
                g.sort_unstable();
                next.insert(g);
            }
        }
        layers.push(next.len());
        sets = next;
    }
    println!("subgroup counts for orders 2,4,8,16: {layers:?}");
    sets.into_iter().map(|v| v.try_into().unwrap()).collect()
}

pub fn rank(l: &Sub) -> usize {
    match l.iter().filter(|&&x| double(x) == 0).count() {
        16 => 0,
        8 => 1,
        4 => 2,
        _ => unreachable!(),
    }
}
// Binary coordinates of the reduction M -> M/M[2].
fn low(x: u8) -> u8 {
    (x & 1) | ((x >> 1) & 2) | ((x >> 2) & 4)
}
fn orth(x: u8, y: u8) -> bool {
    (x & y).count_ones().is_multiple_of(2)
}

// Independent closed counts. v generates the low image and w annihilates
// the plane of doubles inside a mixed subgroup. Both use binary XYZ order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Prediction {
    pub v: u8,
    pub w: u8,
    pub quartic: u32,
    pub split: u32,
}
pub fn prediction(l: &Sub) -> Option<Prediction> {
    let plane: Vec<_> = l
        .iter()
        .copied()
        .filter(|&x| x & 0xd5 == 0)
        .map(|x| low(x >> 1))
        .collect();
    match (rank(l), plane.len()) {
        (0, 8) => Some(Prediction {
            v: 0,
            w: 0,
            quartic: 32768,
            split: 229376,
        }),
        (1, 4) => {
            let v = l.iter().map(|&x| low(x)).max().unwrap();
            let normals: Vec<u8> = (1..8)
                .filter(|&w| plane.iter().all(|&x| orth(x, w)))
                .collect();
            assert_eq!(normals.len(), 1);
            let w = normals[0];
            assert!(orth(v, w));
            let quartic = if v == 4 && w == 1 {
                8192
            } else if v & 1 != 0 && w & 4 != 0 {
                2048
            } else {
                0
            };
            Some(Prediction {
                v,
                w,
                quartic,
                split: 8192,
            })
        }
        _ => None,
    }
}
