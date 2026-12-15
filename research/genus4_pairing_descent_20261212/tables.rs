//! Reconcile the two actual point tables with all powered actions.
//! Coordinates and lifts are frozen by fixtures.sha256. Point arithmetic
//! was checked in #7956. Here we work with the recorded permutations.
use crate::forms::*;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

fn hex(x: &str) -> u16 {
    u16::from_str_radix(x, 16).unwrap()
}
fn code(x: &str) -> u8 {
    u8::try_from(hex(x)).unwrap()
}

#[derive(Clone, Copy, Default)]
struct Row {
    id: u16,
    next: u8,
    lift: u16,
    order: u8,
    degree: u8,
}

fn read(text: &str, trace_side: bool) -> [Row; 256] {
    let mut rows = BTreeMap::new();
    let mut ids = BTreeMap::new();
    let mut coords = BTreeSet::new();
    for line in text.lines().skip(1) {
        let f: Vec<_> = line.split('\t').collect();
        assert_eq!(f.len(), if trace_side { 11 } else { 10 });
        let c = code(f[6]);
        assert!(ids.insert(hex(f[0]), c).is_none());
        assert!(coords.insert(f[if trace_side { 7 } else { 8 }..].to_vec()));
        assert!(rows.insert(c, f).is_none());
    }
    assert_eq!(rows.len(), 256);
    let data: [Row; 256] = std::array::from_fn(|i| {
        let f = &rows[&(i as u8)];
        Row {
            id: hex(f[0]),
            next: ids[&hex(f[2])],
            lift: hex(f[if trace_side { 0 } else { 7 }]),
            order: f[1].parse().unwrap(),
            degree: f[5].parse().unwrap(),
        }
    });
    let action = if trace_side { trace } else { dual };
    for x in 0..=255u8 {
        assert!([1, 2, 4, 8].contains(&data[x as usize].degree));
        let mut z = x;
        for d in 1..=8 {
            z = data[z as usize].next;
            assert_eq!(z, power(x, action, d));
            if d < usize::from(data[x as usize].degree) {
                assert_ne!(z, x);
            }
            if d == usize::from(data[x as usize].degree) {
                assert_eq!(z, x);
            }
        }
        assert_eq!(z, x);
    }
    data
}

fn check_matching(g: &[Row; 256], h: &[Row; 256]) {
    let mut seen = BTreeSet::new();
    for line in include_str!("fixtures/matching.tsv").lines().skip(1) {
        let f: Vec<_> = line.split('\t').collect();
        let (x, y) = (code(f[2]), code(f[3]));
        assert!(seen.insert(x));
        assert_eq!(phi(x), y);
        let (a, b) = (g[x as usize], h[y as usize]);
        assert_eq!((a.id, b.id), (hex(f[0]), hex(f[1])));
        assert_eq!(
            (g[a.next as usize].id, h[b.next as usize].id),
            (hex(f[6]), hex(f[7]))
        );
        assert_eq!(phi(a.next), b.next);
        assert_eq!((a.order, a.degree), (b.order, b.degree));
        assert_eq!(
            (a.order, a.degree),
            (f[4].parse().unwrap(), f[5].parse().unwrap())
        );
    }
    assert_eq!(seen.len(), 256);
}

pub fn exponent(x: u16, y: u16) -> u8 {
    // Signed determinants in the four conjugate elliptic factors of #7952.
    let mut out = 0i32;
    for i in 0..4 {
        let digit = |a: u16| i32::from(a >> (4 * i) & 15);
        let (u, v) = (digit(x), digit(y));
        let det = (u % 4) * (v / 4) - (u / 4) * (v % 4);
        out += if i % 2 == 0 { det } else { -det };
    }
    out.rem_euclid(4) as u8
}
fn next(mut x: u8, tab: &[Row; 256], d: usize) -> u8 {
    for _ in 0..d {
        x = tab[x as usize].next;
    }
    x
}

pub fn check() -> String {
    let g = read(include_str!("fixtures/trace.tsv"), true);
    let h = read(include_str!("fixtures/dual.tsv"), false);
    check_matching(&g, &h);
    let mut rows =
        String::from("trace_id\tdual_id\ttrace_code\tdual_code\torder\tF4_trace\tF4_dual\n");
    let mut failures = [0usize; 4];
    let mut changed = [[0usize; 4]; 2];
    let lift = |x: u8, y: u8| exponent(g[x as usize].id, h[y as usize].lift);
    let eval = |side: usize, x: u8, y: u8| {
        if side == 0 {
            lift(x, identify(y))
        } else {
            lift(identify(x), y)
        }
    };
    for x in 0..=255u8 {
        let a = g[x as usize];
        let y = identify(x);
        let b = h[y as usize];
        assert_eq!(identify(y), x);
        assert_eq!(a.order, b.order);
        let u = next(x, &g, 4);
        let v = next(y, &h, 4);
        assert_eq!(identify(u), v);
        assert_eq!(identify(v), u);
        writeln!(
            rows,
            "{:04x}\t{:04x}\t{x:02x}\t{y:02x}\t{}\t{:04x}\t{:04x}",
            a.id, b.id, a.order, g[u as usize].id, h[v as usize].id
        )
        .unwrap();
        for (i, d) in DEGREES.into_iter().enumerate() {
            failures[i] += usize::from(identify(next(x, &g, d)) != next(y, &h, d));
        }
        for z in 0..=255u8 {
            let expected = value(&WITNESS, x, z);
            for (side, tab) in [&g, &h].into_iter().enumerate() {
                assert_eq!(eval(side, x, z), expected);
                for (i, d) in DEGREES.into_iter().enumerate() {
                    let actual = eval(side, next(x, tab, d), next(z, tab, d));
                    changed[side][i] += usize::from(actual != twist(d) * expected % 4);
                }
            }
        }
    }
    assert!(failures[0] > 0 && failures[1] > 0 && failures[2..] == [0, 0]);
    for row in changed {
        assert!(row[0] > 0 && row[1] > 0 && row[2..] == [0, 0]);
    }
    println!("tables=256+256 old_matches=256 signed_lift_checks=65536+65536");
    println!("witness failures for degrees [1, 2, 4, 8]");
    println!("map /256 {failures:?}");
    println!("trace form /65536 {:?}", changed[0]);
    println!("dual form /65536 {:?}", changed[1]);
    rows
}
