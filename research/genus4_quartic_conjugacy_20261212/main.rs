//! Quartic conjugacy in the fixed F11 modules of #7996.
#[path = "baseline/source/prior/ambient.rs"]
pub mod ambient;
mod conjugacy;
#[cfg(test)]
mod controls;
#[path = "baseline/source/prior/cross.rs"]
pub mod cross;
mod operator;
mod output;
#[path = "baseline/source/prior/points.rs"]
pub mod points;
#[path = "baseline/source/witness.rs"]
pub mod witness;

use conjugacy::*;
use operator::*;
use output::*;
use points::*;
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

fn number(s: &str) -> usize {
    s.parse().unwrap()
}
fn code(s: &str) -> u32 {
    u32::from_str_radix(s, 16).unwrap()
}
fn read(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(format!("{name}.tsv"))).unwrap()
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let src = Path::new(&args[1]);
    let dst = Path::new(&args[2]);
    let data = Data::load();
    let groups: BTreeMap<_, _> = rows(&data).map(|r| (r.name, r)).collect();
    let changes = linear_changes();
    let labels = read(src, "labels");
    let records = read(src, "targets");
    let roots = read(src, "roots");
    let mut targets = records.lines().skip(1);
    let mut root_rows = roots.lines().skip(1);
    let mut book = Book::new();
    for line in labels.lines().skip(1) {
        let a: Vec<_> = line.split('\t').collect();
        let r = &groups[a[0]];
        let id = a[..3].join("\t");
        let c = &r.chart;
        let n = c.q.len();
        let p = c.action(&data.tr, 2).unwrap();
        let form = ambient::decode(code(a[3]));
        let m = cross::decode(n, code(a[1]));
        assert_eq!(ambient::restriction(&form, c), (0, m));
        assert!(ambient::perfect(&form));
        assert_eq!(code(a[6]), 2);
        let reference = halves(&form, V0);
        let refl = reflections(&form, c);
        let mut directions = BTreeSet::new();
        let mut stats = Stats::default();
        let mut hit = 0;
        let num = number(a[11]) + number(a[12]);
        assert_eq!(num, 1 << (n * (n + 1) / 2));
        for _ in 0..num {
            let fields: Vec<_> = targets.next().unwrap().split('\t').collect();
            assert_eq!(fields[..3], a[..3]);
            let t = code(fields[3]);
            let target = Target::new(&data, r, &form, m, t);
            let Target { size, v, k, .. } = target;
            if t == 0 {
                assert_eq!(v, V0);
                for x in 0..=255u8 {
                    assert_eq!(target.tr[x as usize], power(&data.tr.f, x, 4));
                }
            }
            let raw = number(fields[7]);
            let orbits = number(fields[8]);
            let mut counted = 0;
            for i in 0..orbits {
                let row: Vec<_> = root_rows.next().unwrap().split('\t').collect();
                assert_eq!(row[..3], a[..3]);
                assert_eq!(row[6], fields[3]);
                if i == 0 {
                    assert_eq!(row[3], fields[9]);
                }
                counted += number(row[4]);
            }
            assert_eq!(raw, counted);
            if orbits > 0 {
                hit += 1;
                assert!(vanishes(k, n, &p));
                for &x in axes(n) {
                    for &y in axes(n) {
                        assert_eq!(
                            cross::value(k, n, x, y),
                            cross::value(k, n, p.q[x as usize], p.q[y as usize])
                        );
                    }
                }
                assert_ne!(size, 2);
            }
            let mask = if size == 2 { halves(&form, v) } else { 0 };
            let kind = classify(size, mask, reference);
            let mut witness = None;
            if size == 2 {
                assert!(directions.insert(v));
                assert!(!vanishes(k, n, &p));
                let linear = linear_witness(&changes, &form, v);
                let iso = refl.get(&v).copied();
                assert_eq!(kind.aut(), linear.is_some());
                assert_eq!(kind.iso(), iso.is_some());
                for (g, q) in [(linear, false), (iso, true)] {
                    if let Some(g) = g {
                        verify(&data, r, &form, g, &target.tr, &target.du, q);
                    }
                }
                witness = iso.or(linear);
            }
            let record = Record {
                id: &id,
                form: a[3],
                action: a[4],
                target: &target,
                t,
                mask,
                reference,
                kind,
                raw,
                orbits,
                witness,
            };
            stats.add(&record);
            book.push(&record, &data);
        }
        let expected: BTreeSet<_> = c
            .members
            .iter()
            .copied()
            .filter(|&x| x != 0 && twice(x) == 0)
            .collect();
        assert_eq!(directions, expected);
        assert_eq!(hit, number(a[11]));
        assert_eq!(stats.aut, if n == 4 { 3 } else { 1 });
        assert_eq!(stats.iso, refl.len());
        book.end_class(&id, a[3], a[4], &stats);
    }
    assert_eq!(targets.next(), None);
    assert_eq!(root_rows.next(), None);
    book.finish(dst);
}
