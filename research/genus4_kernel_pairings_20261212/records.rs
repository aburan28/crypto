//! Replay against the 512 coordinate rows, indexed by their mixed codes.
//! Verify point addition, coefficient Frobenius and actual lift pairings.
use crate::{elliptic, field::*, jacobian::*, module::*, poly::*};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

type Tuple = [elliptic::Point; 4];
struct Entry<T> {
    id: u16,
    frob: u16,
    double: u16,
    degree: u8,
    orbit: u16,
    lift: u16,
    point: T,
}
fn hex(s: &str) -> u16 {
    u16::from_str_radix(s, 16).unwrap()
}
fn elem(s: &str) -> L {
    let a = s.trim().parse().unwrap();
    assert!(a < SIZE * SIZE);
    L(a)
}
fn point(s: &str) -> elliptic::Point {
    if s == "O" {
        return None;
    }
    let (x, y) = s.split_once(',').unwrap();
    Some((elem(x), elem(y)))
}
fn poly_list(s: &str) -> Poly {
    let l = s.strip_prefix('[').unwrap().strip_suffix(']').unwrap();
    if l.is_empty() {
        return Poly::zero();
    }
    let x = Poly(l.split(',').map(elem).collect());
    assert_ne!(x.lead(), Z);
    x
}

fn table<T: Ord>(
    text: &str,
    decode: impl Fn(&[&str]) -> (u16, T),
    frobenius: fn(u8) -> u8,
) -> Vec<Entry<T>> {
    let mut rows = BTreeMap::new();
    for line in text.lines().skip(1) {
        let fields = line.split('\t').collect::<Vec<_>>();
        let (lift, point) = decode(&fields);
        let code = u8::try_from(hex(fields[6])).unwrap();
        assert_eq!(fields[1].parse::<u8>().unwrap(), order(code));
        let row = Entry {
            id: hex(fields[0]),
            frob: hex(fields[2]),
            double: hex(fields[3]),
            orbit: hex(fields[4]),
            degree: fields[5].parse().unwrap(),
            lift,
            point,
        };
        assert!(rows.insert(code, row).is_none());
    }
    assert_eq!(rows.len(), 256);
    assert_eq!(
        rows.values().map(|r| r.id).collect::<BTreeSet<_>>().len(),
        256
    );
    assert_eq!(
        rows.values()
            .map(|r| &r.point)
            .collect::<BTreeSet<_>>()
            .len(),
        256
    );
    for (&code, r) in &rows {
        assert_eq!(r.frob, rows[&frobenius(code)].id);
        assert_eq!(r.double, rows[&add(code, code)].id);
        let mut x = code;
        let mut min = r.id;
        for i in 1..=8 {
            x = frobenius(x);
            min = min.min(rows[&x].id);
            if x == code {
                assert_eq!((r.degree, r.orbit), (i, min));
                break;
            }
        }
        assert_eq!(x, code);
    }
    rows.into_values().collect()
}

fn shift(mut p: Tuple) -> Tuple {
    p.rotate_right(1);
    p.map(|q| q.map(|(x, y)| (x.sigma(), y.sigma())))
}
fn apply_point(e: &[Poly; 4], x: Tuple, y: Tuple) -> Tuple {
    std::array::from_fn(|i| elliptic::add(&e[i], x[i], y[i]))
}

// The two product words are from the original tuple id and the
// recorded lift of the dual point. Adjacent conjugate factors have
// opposite pairing exponents in the same primitive fourth root.
pub fn from_lift(x: u16, y: u16) -> u8 {
    let mut exponent = 0i32;
    for i in 0..4 {
        let digit = |z: u16| i32::from((z >> (4 * i)) & 15u16);
        let (a, b) = (digit(x), digit(y));
        let term = (a % 4) * (b / 4) - (a / 4) * (b % 4);
        exponent += if i % 2 == 0 { term } else { -term };
    }
    exponent.rem_euclid(4) as u8
}

pub fn check() -> String {
    tower();
    let e: [Poly; 4] = std::array::from_fn(|i| {
        (0..i).fold(poly(&[L(4394), L(5976), L(11894), O]), |p, _| p.sigma())
    });
    let h = change_chart(&poly(&[5, 4, 0, 1, 10, 10, 3, 9, 0, 5, 6].map(L)), L(2));
    let t = table(
        include_str!("fixtures/trace.tsv"),
        |w| {
            assert_eq!(w.len(), 11);
            (hex(w[0]), std::array::from_fn(|i| point(w[7 + i])))
        },
        source,
    );
    let u = table(
        include_str!("fixtures/dual.tsv"),
        |w| {
            assert_eq!(w.len(), 10);
            (
                hex(w[7]),
                Class {
                    u: poly_list(w[8]),
                    v: poly_list(w[9]),
                },
            )
        },
        target,
    );

    assert_eq!(t[0].point, [None; 4]);
    assert_eq!(u[0].point, Class::zero());
    let mut output =
        String::from("trace_id\tdual_id\ttrace_code\tdual_code\torder\tdegree\tF_trace\tF_dual\n");
    for x in 0..=255u8 {
        let v = &t[x as usize];
        let y = phi(x);
        let w = &u[y as usize];
        assert_eq!(inverse(y), x);
        assert_eq!(order(x), order(y));
        assert_eq!(v.degree, w.degree);
        for (p, cubic) in v.point.iter().zip(&e) {
            if let Some((a, b)) = p {
                assert_eq!(b.sq(), cubic.eval(*a))
            }
        }
        assert!(w.point.valid(&h));
        let fx = source(x);
        let fy = target(y);
        assert_eq!(shift(v.point), t[fx as usize].point);
        assert_eq!(w.point.sigma(), u[fy as usize].point);
        assert_eq!(phi(fx), fy);
        assert_eq!(inverse(fy), fx);
        // Verify edges in the two tables in their own bases, and
        // in the transported basis of the dual, by divisor addition.
        for g in BASIS {
            let z = add(x, g);
            assert_eq!(
                apply_point(&e, v.point, t[g as usize].point),
                t[z as usize].point
            );
            assert_eq!(
                w.point.add(&u[g as usize].point, &h),
                u[add(y, g) as usize].point
            );
            assert_eq!(
                w.point.add(&u[phi(g) as usize].point, &h),
                u[phi(z) as usize].point
            );
        }
        for z in 0..=255u8 {
            assert_eq!(from_lift(v.id, u[z as usize].lift), pairing(x, z));
        }
        writeln!(
            &mut output,
            "{:04x}\t{:04x}\t{x:02x}\t{y:02x}\t{}\t{}\t{:04x}\t{:04x}",
            v.id,
            w.id,
            order(x),
            v.degree,
            v.frob,
            w.frob
        )
        .unwrap();
        if x == fx {
            println!("fixed {:04x} -> {:04x} code {x:02x} -> {y:02x}", v.id, w.id);
        }
    }
    println!(
        "coordinate records=512 edges=1280+1280+1280 lift pairings=65536 transported rows=256"
    );
    output
}
