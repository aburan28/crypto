//! Exact finite orbits. Store a change of basis for every visited form.
mod classes;
#[cfg(test)]
mod controls;
mod group;
mod matrix;

use crate::classes::*;
use crate::group::*;
use crate::matrix::*;
use std::collections::VecDeque;
use std::fmt::Write;

#[derive(Clone, Copy)]
struct Record {
    class: Class,
    change: Mat,
}
struct Orbits {
    records: Vec<Option<Record>>,
    order: u64,
}

fn partition(quartic: bool, rows: &mut String) -> Orbits {
    let steps = generators(quartic);
    let degree = if quartic { 4 } else { 8 };
    let order = audit(&steps, quartic);
    let mut records = vec![None; SPACE];
    let mut count = 0;
    for class in labels(quartic) {
        let root = representative(class, quartic);
        let start = encode(&root);
        assert!(records[start]
            .replace(Record { class, change: ID })
            .is_none());
        let mut todo = VecDeque::from([start]);
        let mut size = 0;
        while let Some(code) = todo.pop_front() {
            let p = decode(code);
            let change = records[code].unwrap().change;
            assert!(automorphism(&change));
            assert!(!quartic || commutes(&change));
            assert_eq!(pull(&root, &change), p);
            assert_eq!(classify(&p, quartic), class);
            size += 1;
            for &step in &steps {
                let q = step.congruence(&p);
                let next = encode(&q);
                match records[next] {
                    Some(entry) => assert_eq!(entry.class, class),
                    None => {
                        records[next] = Some(Record {
                            class,
                            change: step.apply(&change),
                        });
                        todo.push_back(next);
                    }
                }
            }
        }
        assert_eq!(size, expected_size(class, quartic));
        assert_eq!(order % size as u64, 0);
        count += size;
        writeln!(
            rows,
            "{degree}\t{class}\t{start:06x}\t{}\t{size}\t{}\t{}",
            format_matrix(&root),
            order / size as u64,
            extend(class)
        )
        .unwrap();
    }
    println!(
        "degree {degree} generators={} order={order} classes={} size={count}",
        steps.len(),
        labels(quartic).len()
    );
    Orbits { records, order }
}
fn check_inputs(q: &Orbits, h: &Orbits) {
    let mut totals = [0usize; 4];
    for code in 0..SPACE {
        let p = decode(code);
        assert!(symmetric(&p));
        assert_eq!(encode(&p), code);
        let fixed = pull(&p, &F4) == p;
        assert_eq!(
            fixed,
            p[1][2].is_multiple_of(2) && p[2][2].is_multiple_of(2)
        );
        let good = perfect(&p);
        assert_eq!(q.records[code].is_some(), good && fixed);
        assert_eq!(h.records[code].is_some(), good);
        if let Some(entry) = q.records[code] {
            assert_eq!(extend(entry.class), h.records[code].unwrap().class);
        }
        totals[0] += usize::from(fixed);
        totals[1] += usize::from(fixed && good);
        totals[2] += 1;
        totals[3] += usize::from(good);
    }
    assert_eq!(totals, [524288, 65536, 2097152, 458752]);
    for (i, degree) in [4, 8].into_iter().enumerate() {
        let target = format!(
            "symmetric {degree} {} {} ",
            totals[2 * i],
            totals[2 * i + 1]
        );
        assert!(include_str!("fixtures/degree-counts.txt")
            .lines()
            .any(|l| l.starts_with(&target)));
    }
    assert_eq!(h.order, 21 * q.order);
    println!("full input audit {totals:?} matches #7960");
}

// For each quartic representative Q give T with Q = T^t H T for its
// degree-eight representative H, and both maps for every merging pair.
fn certificates(q: &Orbits, h: &Orbits) -> String {
    let mut out = String::from("from\tto\tT\tinverse\tcommutes_F4\n");
    let mut write = |a: Class, b: Class, b_quartic: bool, t: Mat| {
        let p = representative(a, true);
        let r = representative(b, b_quartic);
        let inv = inverse(&t);
        assert_eq!(pull(&r, &t), p);
        assert_eq!(pull(&p, &inv), r);
        if b_quartic {
            assert!(!commutes(&t));
        }
        let d = if b_quartic { 4 } else { 8 };
        writeln!(
            out,
            "4-{a}\t{d}-{b}\t{}\t{}\t{}",
            format_matrix(&t),
            format_matrix(&inv),
            commutes(&t)
        )
        .unwrap();
    };
    for a in labels(true) {
        let src = encode(&representative(a, true));
        assert_eq!(q.records[src].unwrap().class, a);
        let t = h.records[src].unwrap().change;
        write(a, extend(a), false, t);
        for b in labels(true) {
            if a < b && extend(a) == extend(b) {
                let dst = encode(&representative(b, true));
                let u = h.records[dst].unwrap().change;
                write(a, b, true, compose(&inverse(&u), &t));
            }
        }
    }
    assert_eq!(out.lines().count(), 10);
    out
}

fn main() {
    let mut rows = String::from("degree\tclass\tcode\trows\tsize\tstabilizer\tover_degree_8\n");
    let q = partition(true, &mut rows);
    let h = partition(false, &mut rows);
    check_inputs(&q, &h);
    let cert = certificates(&q, &h);
    assert!(q.records[encode(&DIAG)].is_none());
    for (name, p) in [("swap", SWAP), ("diagonal", DIAG)] {
        let code = encode(&p);
        let c = h.records[code].unwrap().class;
        assert_eq!(c, Class::Nonalternating);
        println!("{name}={code:06x} degree 8 class={c}");
    }
    let args: Vec<_> = std::env::args().skip(1).collect();
    assert!(
        args.len() == 1 || args.len() == 3,
        "supply an output directory and optionally DEGREE CODE"
    );
    let dir = std::path::Path::new(&args[0]);
    std::fs::write(dir.join("orbits.tsv"), rows).unwrap();
    std::fs::write(dir.join("extension.tsv"), cert).unwrap();
    if let [_, degree, word] = args.as_slice() {
        let records = match degree.as_str() {
            "4" => &q.records,
            "8" => &h.records,
            _ => {
                eprintln!("Degree must be 4 or 8.");
                std::process::exit(2)
            }
        };
        let Ok(code) = usize::from_str_radix(word, 16) else {
            eprintln!("Expected a hexadecimal code.");
            std::process::exit(2)
        };
        let Some(Some(record)) = records.get(code) else {
            eprintln!("Code is outside the perfect symmetric forms for this field.");
            std::process::exit(2)
        };
        eprintln!(
            "degree {degree} code={code:06x} class={} T={} inverse={}",
            record.class,
            format_matrix(&record.change),
            format_matrix(&inverse(&record.change))
        );
    }
}
