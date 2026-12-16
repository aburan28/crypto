//! Self-dual subgroups on the fixed finite kernel. No external crates.
#[cfg(test)]
mod controls;
mod examples;
mod module;
mod subgroups;
use module::*;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;
use std::path::Path;
use subgroups::*;

struct Study {
    f: Form,
    c: Census,
}
fn report(f: &Form, c: &Census, actions: &Action, orbits: &mut String, subsets: &mut String) {
    let n = c.stable.each_ref().map(Vec::len);
    println!(
        "{} layers={:?} fixed={n:?} isometries={}",
        f.name, c.layers, f.size
    );
    for (i, h) in actions.iter().enumerate() {
        if let Some(g) = c.stable[i].first() {
            writeln!(
                orbits,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                f.name,
                TYPES[i],
                words(&generators(g)),
                words(g),
                h.len(),
                h[g].count,
                f.size,
                f.target
            )
            .unwrap();
        }
    }
    for g in &c.all {
        let i = kind(g);
        let witness = actions[i]
            .get(g)
            .map_or_else(|| "-".to_owned(), |hit| words(&hit.witness));
        writeln!(
            subsets,
            "{}\t{}\t{}\t{}\t{}",
            f.name,
            TYPES[i],
            f.degree == 8 || stable(g),
            words(g),
            witness
        )
        .unwrap();
    }
}
fn transfers(studies: &BTreeMap<String, Study>) -> String {
    let mut rows =
        String::from("from\tto\ttype\tgeometric\tsource_stable\tboth_stable\timage_of_first\n");
    let mut covered = BTreeSet::new();
    let mut maps = 0;
    for line in include_str!("fixtures/extension.tsv").lines().skip(1) {
        let fields: Vec<_> = line.split('\t').collect();
        let (a, b) = (&studies[fields[0]], &studies[fields[1]]);
        let t = parse_map(fields[2]);
        let u = parse_map(fields[3]);
        assert_eq!(compose(t, u), BASIS);
        assert_eq!(compose(u, t), BASIS);
        assert_eq!(b.f.pull(t), a.f.p);
        assert_eq!(a.f.pull(u), b.f.p);
        assert_eq!(commutes(t), fields[4].parse::<bool>().unwrap());
        if b.f.degree == 8 {
            assert_eq!(a.f.target, b.f.name);
            assert!(covered.insert(&a.f.name));
        }
        let mut image = BTreeSet::new();
        let mut geom = [0; 2];
        let mut both = [0; 2];
        for g in &a.c.all {
            let i = kind(g);
            geom[i] += 1;
            let y = moved(g, t);
            assert_eq!(kind(&y), i);
            assert_eq!(moved(&y, u), *g);
            assert!(image.insert(y));
            if a.c.stable[i].contains(g) && b.c.stable[i].contains(&y) {
                both[i] += 1;
            }
        }
        assert_eq!(image, b.c.all);
        for i in 0..2 {
            if geom[i] == 0 {
                continue;
            }
            let n = a.c.stable[i].len();
            if b.f.degree == 8 {
                assert_eq!(both[i], n);
            }
            let sample = a.c.stable[i]
                .first()
                .map_or_else(|| "-".to_owned(), |g| words(&moved(g, t)));
            writeln!(
                rows,
                "{}\t{}\t{}\t{}\t{n}\t{}\t{sample}",
                a.f.name, b.f.name, TYPES[i], geom[i], both[i]
            )
            .unwrap();
        }
        maps += 1;
    }
    assert_eq!((maps, covered.len()), (9, 7));
    rows
}
fn main() {
    let dir = std::env::args_os().nth(1).expect("output directory");
    let dir = Path::new(&dir);
    let mut studies = BTreeMap::new();
    let mut rows = String::from(
        "form\ttype\tgenerators\trepresentative\torbit\tstabilizer\tisometries\tdegree_8_form\n",
    );
    let mut subsets =
        String::from("form\ttype\tstable\tmembers\tmap_columns_from_representative\n");
    for f in forms() {
        let c = census(&f);
        let actions = orbits(&f, &c);
        report(&f, &c, &actions, &mut rows, &mut subsets);
        assert!(studies.insert(f.name.clone(), Study { f, c }).is_none());
    }
    let transfers = transfers(&studies);
    let swap = &studies["4-N"];
    let example = examples::coordinates(&swap.f, &swap.c);
    for d in [4, 8] {
        let mut counts = [0; 2];
        let (mut forms, mut pairs, mut by_stabilizer) = (0, 0, 0);
        let order = if d == 4 {
            100_663_296usize
        } else {
            2_113_929_216
        };
        for s in studies.values().filter(|s| s.f.degree == d) {
            assert_eq!(s.f.orbit * s.f.size, order);
            forms += s.f.orbit;
            for t in &s.c.stable {
                counts[0] += t.len();
                counts[1] += usize::from(!t.is_empty());
                pairs += s.f.orbit * t.len();
                if !t.is_empty() {
                    let stabilizer = s.f.size / t.len();
                    assert_eq!(order % stabilizer, 0);
                    by_stabilizer += order / stabilizer;
                }
            }
        }
        assert_eq!(pairs, by_stabilizer);
        assert_eq!(
            (forms, pairs),
            if d == 4 {
                (65536, 294912)
            } else {
                (458752, 4816896)
            }
        );
        println!("degree {d}: {forms} forms and {pairs} (form, subgroup) pairs");
        println!(
            "degree {d}: {} stable subgroups, {} orbits across representatives",
            counts[0], counts[1]
        );
    }
    for (name, data) in [
        ("classes.tsv", rows),
        ("subgroups.tsv", subsets),
        ("transfers.tsv", transfers),
        ("example.tsv", example),
    ] {
        std::fs::write(dir.join(name), data).unwrap();
    }
}
