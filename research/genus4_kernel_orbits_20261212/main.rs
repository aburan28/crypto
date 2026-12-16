mod action;
mod binary;
#[cfg(test)]
mod controls;
mod elliptic;
mod field;
mod jacobian;
mod model;
mod orbits;
mod poly;
mod scan;
mod torsion;
use model::*;
use torsion::*;
fn main() {
    field::tower();
    let m = Model::new();
    m.cover_check();
    let a = Product::new(&m);
    let s = scan::Scan::new(&m, &a);
    scan::pairing(&a, &s);
    binary::compare(&m, &a, &s);
    let codes = action::Codes::check(&a, &s);
    let reports = orbits::report(&a, &s, &codes);
    if let Some(out) = std::env::args_os().nth(1) {
        use std::io::Write;
        for (name, data) in ["trace.tsv", "dual.tsv"].into_iter().zip(reports) {
            let path = std::path::Path::new(&out).join(name);
            std::fs::File::create_new(path)
                .unwrap()
                .write_all(data.as_bytes())
                .unwrap();
        }
    }
    println!(
        "P={} Q={} wrap={:x?}",
        elliptic::packed(a.coordinates[0][1]),
        elliptic::packed(a.coordinates[0][4]),
        a.wrap
    );
}
