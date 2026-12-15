//! Isometry orbits extending #8004. Old digests are used only
//! after this executable has written every answer.
#[path = "base/prior/baseline/source/prior/action.rs"]
pub mod action;
#[path = "base/prior/baseline/source/prior/ambient.rs"]
pub mod ambient;
#[path = "base/binary.rs"]
mod binary;
#[path = "base/prior/conjugacy.rs"]
pub mod conjugacy;
#[path = "base/construct.rs"]
mod construct;
#[cfg(test)]
mod controls;
#[path = "base/prior/baseline/source/prior/cross.rs"]
pub mod cross;
mod group;
#[path = "base/prior/operator.rs"]
pub mod operator;
mod orbits;
#[path = "base/prior/baseline/source/prior/points.rs"]
pub mod points;
#[path = "base/prior/baseline/source/prior/shear.rs"]
pub mod shear;
#[path = "base/tables.rs"]
mod tables;
#[path = "base/prior/baseline/source/witness.rs"]
pub mod witness;

use binary::*;
use points::*;
use shear::{difference, label, on_section};
use std::path::Path;

struct Case<'a> {
    row: &'a Row,
    data: &'a Data,
    matrix: u32,
    id: String,
    b: u32,
    form: ambient::Matrix,
    p: &'a Action,
    space: &'a Space,
    basis: &'a Basis,
    defect: u32,
}
fn main() {
    let dir = std::env::args().nth(1).expect("output directory");
    let data = Data::load();
    let forms = ambient::Forms::new(&data);
    let candidates = [cross::candidates(3), cross::candidates(4)];
    let targets = [all_forms(3), all_forms(4)];
    let inv = BASIS.map(|x| power(&data.tr.f, x, 6));
    let mut book = tables::Book::new();
    let changes = [group::automorphisms(3), group::automorphisms(4)];
    let mut study = orbits::Census::default();
    for row in rows(&data) {
        let c = &row.chart;
        let n = c.q.len();
        let Some(p) = c.action(&data.tr, 2) else {
            continue;
        };
        assert_eq!(p.q, row.dual.action(&data.du, 2).unwrap().q);
        let space = Space::new(n, &p);
        let basis = Basis::new(&space);
        let mut all = ambient::restrict_all(&forms, c);
        for &(code, matrix) in &candidates[n - 3] {
            if !cross::equivariant(matrix, n, &p) {
                continue;
            }
            let Some(fiber) = all.remove(&matrix) else {
                continue;
            };
            // Same diagonal labels as #7988, directly from ambient forms.
            let origin = on_section(fiber.codes[0], c);
            let mut first = vec![u32::MAX; 1 << n];
            for b in fiber.codes {
                let l = label(difference(on_section(b, c), origin), n);
                first[l] = first[l].min(b);
            }
            for (l, b) in first.into_iter().enumerate() {
                assert_ne!(b, u32::MAX);
                let f = action::transform(b, &inv, p.twist);
                let defect = difference(on_section(f, c), on_section(b, c));
                if label(defect, n) != 0 {
                    continue;
                }
                assert_eq!(action::transform(f, &inv, p.twist), b);
                let id = format!("{}\t{code:04x}\t{l:x}", row.name);
                let form = ambient::decode(b);
                let case = Case {
                    row: &row,
                    data: &data,
                    matrix,
                    id,
                    b,
                    form,
                    p: &p,
                    space: &space,
                    basis: &basis,
                    defect,
                };
                book.add(&case, &targets[n - 3]);
                study.add(&case, &targets[n - 3], &changes[n - 3]);
            }
        }
    }
    book.write(Path::new(&dir));
    study.write(Path::new(&dir));
}
