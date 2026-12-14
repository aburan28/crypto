//! Squaring on quadratic corrections of the fixed F11 modules of #7992.
#[path = "source/prior/action.rs"]
pub mod action;
#[path = "source/prior/ambient.rs"]
pub mod ambient;
#[cfg(test)]
mod controls;
#[path = "source/prior/cross.rs"]
pub mod cross;
#[path = "source/obstruction.rs"]
pub mod obstruction;
mod output;
#[path = "source/prior/points.rs"]
pub mod points;
mod points_check;
mod restriction;
#[path = "source/prior/shear.rs"]
pub mod shear;
#[path = "source/witness.rs"]
pub mod witness;

use action::*;
use obstruction::*;
use points::*;
use shear::*;
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    path::Path,
};

struct Case<'a> {
    row: &'a Row,
    data: &'a Data,
    code: u32,
    m: u32,
    label: usize,
    b: u32,
    defect: u32,
    quadratic: &'a System,
    quartic: &'a System,
}

// Rebuild both detailed tables that were committed by digest in #7992.
// Join the two degrees on the identical least representative, including
// labels already defined over a smaller extension.
fn run(out: &Path) {
    let data = Data::load();
    let forms = ambient::Forms::new(&data);
    let g = Galois::new(&data, &forms);
    let choices = [cross::candidates(3), cross::candidates(4)];
    let shears = [Shears::new(3), Shears::new(4)];
    let mut systems = BTreeMap::new();
    let mut used = BTreeSet::new();
    let mut classes=String::from("id\tC\tclass\td\tB\taction\tdefect\tobstruction\tcorrections\torbits\toriginal\toriginal_orbits\n");
    let mut totals = [[0usize; 7]; 2];
    let mut book = output::Book::new();
    for row in rows(&data) {
        let c = &row.chart;
        let n = c.q.len();
        let acts = actions(&row, &data);
        if row.set > 4 {
            continue;
        }
        let mut actual = ambient::restrict_all(&forms, c);
        for &(code, m) in &choices[n - 3] {
            let Some(fiber) = actual.remove(&m) else {
                continue;
            };
            let base = base(n, m, &acts);
            if base > 4 {
                continue;
            }
            let cl = Classes::classify(
                &row,
                &shears[n - 3],
                &fiber,
                &g,
                base,
                acts[base.ilog2() as usize].as_ref().unwrap(),
                &data.tr,
            );
            let mut source = None;
            for (i, d) in [2, 4].into_iter().enumerate() {
                if d < base {
                    continue;
                }
                let key = Key::new(n, d, acts[i + 1].as_ref().unwrap());
                systems.entry(key).or_insert_with(|| System::new(key));
                if d == 2 {
                    source = Some(key);
                }
                let sys = &systems[&key];
                for (label, &b) in cl.first.iter().enumerate() {
                    let delta = difference(on_section(g.apply(b, d), c), on_section(b, c));
                    let fixed = d % cl.least[label] == 0;
                    assert_eq!(fixed, sys.by_defect.contains_key(&delta));
                    if !fixed {
                        continue;
                    }
                    used.insert((key, delta));
                    let a = &sys.by_defect[&delta];
                    let obs = a.obstruction;
                    let tally = [
                        1,
                        usize::from(obs == 0),
                        usize::from(obs != 0),
                        a.valid.len(),
                        a.reps.len(),
                        a.conjugate,
                        a.conjugate_orbits,
                    ];
                    for (x, t) in totals[i].iter_mut().zip(tally) {
                        *x += t;
                    }
                    writeln!(
                        classes,
                        "{}\t{code:04x}\t{label:x}\t{d}\t{b:06x}\t{}\t{delta:08x}\t{obs:08x}\t{}",
                        row.name,
                        key.name(),
                        numbers(&tally[3..])
                    )
                    .unwrap();
                    if d == 4 && 2 % cl.least[label] == 0 {
                        assert_eq!(delta, 0);
                        assert_eq!(g.apply(b, 4), b);
                        let defect = difference(on_section(g.apply(b, 2), c), on_section(b, c));
                        let quadratic = &systems[&source.unwrap()];
                        assert!(used.contains(&(quadratic.key, defect)));
                        book.add(&Case {
                            row: &row,
                            data: &data,
                            code,
                            m,
                            label,
                            b,
                            defect,
                            quadratic,
                            quartic: sys,
                        });
                    }
                }
            }
        }
        assert!(actual.is_empty());
    }
    let mut corr = String::from("action\tdefect\tK\toriginal\torbit_size\n");
    for (key, d) in used {
        let sys = &systems[&key];
        for &k in &sys.by_defect[&d].reps {
            writeln!(
                corr,
                "{}\t{d:08x}\t{k:08x}\t{}\t{}",
                key.name(),
                u8::from(sys.bh.contains(&k)),
                sys.bs.len()
            )
            .unwrap();
        }
    }
    let old = include_str!("source/counts.tsv");
    for (i, t) in totals.iter().enumerate() {
        assert_eq!(
            old.lines().nth(i + 1).unwrap(),
            format!("{}\t{}", 2 + 2 * i, numbers(t))
        );
    }
    std::fs::write(out.join("classes.tsv"), classes).unwrap();
    std::fs::write(out.join("corrections.tsv"), corr).unwrap();
    book.finish(out, totals[0]);
}
fn numbers(x: &[usize]) -> String {
    x.iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join("\t")
}
fn main() {
    run(Path::new(
        &std::env::args().nth(1).expect("output directory"),
    ));
}
