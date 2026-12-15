//! Point-level check in both kernels. Identify squares by the images
//! of the five original generators, then compare on every point.
use crate::{ambient, points::*, witness, Case};
use std::collections::BTreeMap;

type Op = [u8; 256];
pub struct Pair {
    tr: Op,
    du: Op,
}

fn build(t: &Table, c: &Chart, h: &[u8], d: usize) -> Op {
    let offsets: [_; 16] = std::array::from_fn(|q| combine(h, q as u8));
    std::array::from_fn(|x| {
        let y = power(&t.f, x as u8, d);
        add(y, offsets[c.qi[y as usize] as usize])
    })
}
fn images(op: &Op) -> [u8; 5] {
    BASIS.map(|x| op[x as usize])
}
fn order(op: &Op) -> usize {
    [1, 2, 4]
        .into_iter()
        .find(|&d| BASIS.iter().all(|&x| power(op, x, d) == x))
        .unwrap()
}
impl Pair {
    fn new(c: &Case, k: u32, d: usize) -> Self {
        let data = c.data;
        let r = c.row;
        let h = witness::hom(&r.chart, c.m, k);
        let tr = build(&data.tr, &r.chart, &h, d);
        let du = build(&data.du, &r.dual, &data.mapped(&h), d);
        assert!(ambient::preserves(
            &ambient::decode(c.b),
            &images(&tr),
            (11u32.pow(d as u32) % 4) as u8
        ));
        for (x, &y) in tr.iter().enumerate() {
            assert_eq!(du[data.phi[x] as usize], data.phi[y as usize]);
        }
        Self { tr, du }
    }
    fn is_square_of(&self, other: &Self) -> bool {
        [(&self.tr, &other.tr), (&self.du, &other.du)]
            .into_iter()
            .all(|(target, root)| {
                target
                    .iter()
                    .enumerate()
                    .all(|(x, &y)| root[root[x] as usize] == y)
            })
    }
}

pub struct Targets {
    table: BTreeMap<[u8; 5], (u32, Pair)>,
    pub identity: u32,
}
impl Targets {
    pub fn new(c: &Case) -> Self {
        let mut table = BTreeMap::new();
        for &t in &c.quartic.by_defect[&0].valid {
            let op = Pair::new(c, t, 4);
            let image = images(&op.tr);
            assert_eq!(order(&op.tr), if image == BASIS { 1 } else { 2 });
            assert_eq!(order(&op.tr), order(&op.du));
            assert!(table.insert(image, (t, op)).is_none());
        }
        let identity = table[&BASIS].0;
        assert_ne!(identity, 0);
        assert_eq!(table[&BASIS.map(|x| power(&c.data.tr.f, x, 4))].0, 0);
        Self { table, identity }
    }
    pub fn check(&self, c: &Case, k: u32) -> (u32, usize) {
        let op = Pair::new(c, k, 2);
        let image = BASIS.map(|x| power(&op.tr, x, 2));
        let (target, pair) = &self.table[&image];
        assert!(pair.is_square_of(&op));
        let exact = order(&op.tr);
        assert_eq!(exact <= 2, *target == self.identity);
        assert_eq!(order(&op.tr), order(&op.du));
        (*target, exact)
    }
}
