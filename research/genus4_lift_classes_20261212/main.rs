//! Offline lift orbits for the fixed #7980 cross pairings.
mod action;
mod ambient;
#[cfg(test)]
mod controls;
mod cross;
mod fixed;
mod points;
mod shear;
use action::*;
use points::*;
use shear::*;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

const D: [usize; 4] = [1, 2, 4, 8];

fn main() {
    let mut args = std::env::args().skip(1);
    let output = args.next().expect("output directory");
    let dir = std::path::Path::new(&output);
    let request = args.next();
    assert!(args.next().is_none());
    let data = Data::load();
    let forms = ambient::Forms::new(&data);
    let g = Galois::new(&data, &forms);
    let candidates = [cross::candidates(3), cross::candidates(4)];
    let shears = [Shears::new(3), Shears::new(4)];
    let mut sizes = String::from("type\tautomorphisms\tstabilizer\torbit\tclasses\tlifts_per_C\n");
    for s in &shears {
        let n = s.n;
        let typ = if n == 3 { "M" } else { "E" };
        writeln!(
            sizes,
            "{typ}\t{}\t{}\t{}\t{}\t{}",
            1 << cross::width(n),
            s.stabilizer,
            s.orbit(),
            1 << n,
            s.orbit() << n
        )
        .unwrap();
    }
    let mut examples = String::from(
        "id\tC\tbase\tclass\tleast_class\tleast_lift\tB\tconjugate\th_trace\th_dual\tperm\n",
    );
    let mut census = String::from("id\tdegree\tC\tclasses\tfixed\twith_lift\tlifts\n");
    let mut seen = BTreeSet::new();
    let mut profile = BTreeMap::new();
    let mut periods = BTreeMap::new();
    let mut lookup = BTreeMap::new();
    let mut totals = [[0usize; 5]; 4];
    let mut expected = include_str!("groups.tsv").lines().skip(1);
    let mut bases = include_str!("bases.tsv").lines().skip(1);
    let mut found = false;
    if request.is_some() {
        println!("id\tC\tmatrix\tbase\tperm\tclass_degrees\tlift_degree\trepresentatives");
    }
    for row in rows(&data) {
        let id = row.name;
        let c = &row.chart;
        let n = c.l.len();
        let s = &shears[n - 3];
        let typ = if n == 3 { "M" } else { "E" };
        assert_eq!(
            bases.next().unwrap(),
            format!(
                "{id}\t{}\t{}\t{}\t{}",
                bytes(&c.q),
                data.tr.names(&c.q),
                bytes(&row.dual.q),
                data.du.names(&row.dual.q)
            )
        );
        let verbose = request.as_deref().is_some_and(|x| x == "all" || x == id);
        found |= verbose;
        let acts = actions(&row, &data);
        let mut fibers = ambient::restrict_all(&forms, c);
        let mut counts = [[0usize; 5]; 4];
        for &(code, m) in &candidates[n - 3] {
            let Some(fiber) = fibers.remove(&m) else {
                assert!(cross::obstruction(m, c).is_some());
                continue;
            };
            assert!(cross::obstruction(m, c).is_none());
            let d = base(n, m, &acts);
            let cl = Classes::classify(
                &row,
                s,
                &fiber,
                &g,
                d,
                acts[d.ilog2() as usize].as_ref().unwrap(),
                &data.tr,
            );
            assert_eq!(cl.lift == 4, d <= 4 && cross::quartic(m, c));
            let perm = digits(&cl.perm);
            let (p, fields) = lookup
                .entry((id, d))
                .or_insert_with(|| (perm.clone(), [0usize; 2]));
            assert_eq!(*p, perm, "{id} {code:04x}");
            fields[usize::from(cl.lift == 8)] += 1;
            let shape = D.map(|k| cl.least.iter().filter(|&&x| x == k).count());
            *profile.entry((typ, d, cl.lift, shape)).or_insert(0usize) += 1;
            if verbose {
                let reps = cl
                    .first
                    .iter()
                    .map(|b| format!("{b:06x}"))
                    .collect::<Vec<_>>()
                    .join(" ");
                println!(
                    "{id}\t{code:04x}\t{}\t{d}\t{perm}\t{}\t{}\t{reps}",
                    cross::matrix(m, n),
                    digits(&cl.least),
                    cl.lift
                );
            }
            for (t, &k) in cl.least.iter().enumerate() {
                let key = (typ, d, k, cl.lift);
                *periods.entry(key).or_insert(0usize) += 1;
                let selected = matches!(
                    (id, code),
                    ("M267", 0x0225) | ("E001", 0x8241) | ("E001", 0x8124)
                );
                if seen.insert(key) || selected {
                    let b = cl.first[t];
                    let target = g.apply(b, k);
                    let h = s.witness(c, m, b, target);
                    writeln!(examples,"{id}\t{code:04x}\t{d}\t{t:x}\t{k}\t{}\t{b:06x}\t{target:06x}\t{}\t{}\t{perm}",cl.lift,data.tr.names(&h),data.du.names(&data.mapped(&h))).unwrap();
                }
            }
            for (i, &degree) in D.iter().enumerate() {
                if degree < d {
                    continue;
                }
                let fixed = cl.fixed(degree);
                assert_eq!(
                    fixed,
                    fixed::count(c, &data.tr, degree, cl.first[0]),
                    "{id} {code:04x} d={degree}"
                );
                let with_lift = if degree >= cl.lift { cl.perm.len() } else { 0 };
                assert!(fixed >= with_lift);
                for (x, y) in counts[i].iter_mut().zip([
                    1,
                    cl.perm.len(),
                    fixed,
                    with_lift,
                    with_lift * s.orbit(),
                ]) {
                    *x += y;
                }
            }
        }
        assert!(fibers.is_empty());
        assert_eq!([counts[2][4] as u32, counts[3][4] as u32], row.expected);
        for (i, &d) in D.iter().enumerate() {
            if d < row.set {
                continue;
            }
            let [a, b, h, j, l] = counts[i];
            let fields: Vec<_> = expected.next().unwrap().split('\t').collect();
            let number = |i: usize| fields[i].parse::<usize>().unwrap();
            assert_eq!(id, fields[0]);
            assert_eq!(
                [d, a, j, l],
                [number(1), number(2) - number(3), number(6) << n, number(8)]
            );
            writeln!(census, "{id}\t{d}\t{a}\t{b}\t{h}\t{j}\t{l}").unwrap();
            for (x, y) in totals[i].iter_mut().zip(counts[i]) {
                *x += y;
            }
        }
    }
    assert!(request.is_none() || found, "unknown group");
    assert!(expected.next().is_none() && bases.next().is_none());
    let mut summary =
        String::from("degree\tC\tclasses\tfixed\twith_lift\tfixed_without_lift\tlifts\n");
    let mut table = String::from("id\tbase\tperm\tlift4\tlift8\n");
    assert_eq!(lookup.len(), 532);
    for ((id, d), (p, [a, b])) in lookup {
        writeln!(table, "{id}\t{d}\t{p}\t{a}\t{b}").unwrap();
    }
    assert_eq!(totals.map(|a| a[2]), [0, 2816, 72192, 268800]);
    assert_eq!(totals.map(|a| a[3]), [0, 0, 13824, 268800]);
    let prior = include_str!("totals.tsv").lines().skip(1);
    for ((d, [a, b, h, j, l]), row) in D.into_iter().zip(totals).zip(prior) {
        let old: Vec<usize> = row.split('\t').map(|x| x.parse().unwrap()).collect();
        assert_eq!([d, a, l], [old[0], old[2] - old[3], old[7]]);
        writeln!(summary, "{d}\t{a}\t{b}\t{h}\t{j}\t{}\t{l}", h - j).unwrap();
    }
    let mut fields = String::from("type\tbase\tclass_degree\tlift_degree\tclasses\n");
    for ((typ, d, t, e), count) in periods {
        writeln!(fields, "{typ}\t{d}\t{t}\t{e}\t{count}").unwrap();
    }
    let mut cycles =
        String::from("type\tbase\tlift_degree\tleast1\tleast2\tleast4\tleast8\tpairings\n");
    for ((typ, d, e, [a, b, c, f]), count) in profile {
        writeln!(cycles, "{typ}\t{d}\t{e}\t{a}\t{b}\t{c}\t{f}\t{count}").unwrap();
    }
    if request.is_none() {
        print!("{sizes}{summary}");
    }
    for (file, body) in [
        ("orbits.tsv", sizes),
        ("counts.tsv", summary),
        ("fields.tsv", fields),
        ("profiles.tsv", cycles),
        ("examples.tsv", examples),
        ("subgroups.tsv", census),
        ("actions.tsv", table),
    ] {
        std::fs::write(dir.join(file), body).unwrap();
    }
}
