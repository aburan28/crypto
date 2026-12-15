//! A subgroup of the quartic swap form in both tables of #7952.
use crate::{module::*, subgroups::*};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;
fn hex(x: &str) -> u16 {
    u16::from_str_radix(x, 16).unwrap()
}

struct Table {
    rows: BTreeMap<u8, Vec<&'static str>>,
    ids: BTreeMap<u16, u8>,
}
impl Table {
    fn read(text: &'static str) -> Self {
        let mut rows = BTreeMap::new();
        let mut ids = BTreeMap::new();
        for line in text.lines().skip(1) {
            let f: Vec<_> = line.split('\t').collect();
            let x = u8::try_from(hex(f[6])).unwrap();
            assert!(ids.insert(hex(f[0]), x).is_none());
            assert!(rows.insert(x, f).is_none());
        }
        assert_eq!(rows.len(), 256);
        Self { rows, ids }
    }
    fn fourth(&self, mut x: u8) -> u8 {
        for _ in 0..4 {
            x = self.ids[&hex(self.rows[&x][2])];
        }
        x
    }
}

// The signs alternate with the four conjugate elliptic factors.
pub fn lift_pair(x: u16, y: u16) -> u8 {
    let mut sum = 0i32;
    for i in 0..4 {
        let digit = |z: u16| i32::from((z >> (4 * i)) & 15);
        let (a, b) = (digit(x), digit(y));
        let det = a % 4 * (b / 4) - a / 4 * (b % 4);
        sum += if i % 2 == 0 { det } else { -det };
    }
    sum.rem_euclid(4) as u8
}
pub fn coordinates(f: &Form, c: &Census) -> String {
    let g = Table::read(include_str!("fixtures/trace.tsv"));
    let h = Table::read(include_str!("fixtures/dual.tsv"));
    let sub: Sub = span(&[16, 8, 192]).try_into().unwrap();
    assert!(c.stable[1].contains(&sub));
    let target = moved(&sub, SWAP);
    let mut rows = String::from("trace_code\ttrace_id\tE0\tE1\tE2\tE3\tdual_code\tdual_id\tu\tv\n");
    let mut perp = BTreeSet::new();
    let mut dual_perp = BTreeSet::new();
    for x in 0..=255u8 {
        let y = apply(SWAP, x);
        assert_eq!(g.fourth(x), f4(x));
        assert_eq!(h.fourth(y), apply(SWAP, f4(x)));
        let mut zero = [true; 2];
        for &a in &sub {
            let b = apply(SWAP, a);
            let l = lift_pair(hex(g.rows[&x][0]), hex(h.rows[&b][7]));
            let r = lift_pair(hex(g.rows[&a][0]), hex(h.rows[&y][7]));
            assert_eq!(l, f.value(x, a));
            assert_eq!(r, f.value(a, x));
            zero[0] &= l == 0;
            zero[1] &= r == 0;
        }
        if zero[0] {
            perp.insert(x);
        }
        if zero[1] {
            dual_perp.insert(y);
        }
        if sub.contains(&x) {
            let (e, d) = (&g.rows[&x], &h.rows[&y]);
            assert_eq!((g.fourth(x), h.fourth(y)), (x, y));
            writeln!(
                rows,
                "{x:02x}\t{}\t{}\t{y:02x}\t{}\t{}\t{}",
                e[0],
                e[7..11].join("\t"),
                d[0],
                d[8],
                d[9]
            )
            .unwrap();
        }
    }
    assert!(perp.into_iter().eq(sub));
    assert!(dual_perp.into_iter().eq(target));
    println!("swap example: 16 rows, 4096+4096 lift values, both annihilators exact");
    rows
}
