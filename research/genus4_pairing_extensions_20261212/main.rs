//! Offline replay. Optional second argument prints one detailed TSV
//! row per equivariant cross pairing for that subgroup (or "all").
mod ambient;
#[cfg(test)]
mod controls;
mod cross;
mod points;
mod rank;
use points::*;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

const DEGREES: [usize; 4] = [1, 2, 4, 8];
fn actions(r: &Row, data: &Data) -> [Option<Action>; 4] {
    DEGREES.map(|d| {
        let a = r.chart.action(&data.tr, d);
        let b = r.dual.action(&data.du, d);
        assert_eq!(a.is_some(), d % r.set == 0);
        assert_eq!(a.is_some(), b.is_some());
        if let (Some(t), Some(u)) = (&a, &b) {
            assert_eq!(t.l, u.l);
            assert_eq!(t.q, u.q);
            assert_eq!((0..16u8).all(|x| t.l[x as usize] == x), d % r.split == 0);
        }
        a
    })
}
fn opt(x: Option<u32>) -> String {
    x.map_or("-".into(), |n| format!("{n:06x}"))
}

fn main() {
    let mut args = std::env::args().skip(1);
    let output = args.next().expect("output directory");
    let dir = std::path::Path::new(&output);
    let requested = args.next();
    assert!(args.next().is_none());
    let data = Data::load();
    let forms = ambient::Forms::new(&data);
    let candidates = [cross::candidates(3), cross::candidates(4)];
    let spaces = [rank::Lattice::new(3), rank::Lattice::new(4)];
    let mut groups = String::from(
        "id\tdegree\tall\tno_geometric_lift\tlater4\tlater8\textend_here\tlifts_each\tlifts\n",
    );
    let mut bases = String::from("id\tQ_reps\ttrace_ids\tdual_reps\tdual_ids\n");
    let header =
        "id\tdegree\tcode\tC\tdouble_failure\tfirst_lift_degree\tlifts_here\twitness4\twitness8";
    let mut samples = format!("{header}\n");
    if requested.is_some() {
        println!("{header}");
    }
    let mut found = false;
    let mut seen = BTreeSet::new();
    let mut names = BTreeSet::new();
    let mut subgroups = BTreeSet::new();
    let mut totals = [[0u64; 7]; 4];
    let mut profiles = BTreeMap::new();
    for row in rows(&data) {
        let id = row.name;
        let c = &row.chart;
        let verbose = requested.as_deref().is_some_and(|x| x == "all" || x == id);
        found |= verbose;
        let mut sorted = c.members;
        sorted.sort_unstable();
        assert!(subgroups.insert(sorted));
        assert!(names.insert(id));
        let n = c.l.len();
        let kind = if n == 3 { "M" } else { "E" };
        assert!(id.starts_with(kind));
        let multiplier = if n == 3 { 128 } else { 1024 };
        writeln!(
            bases,
            "{id}\t{}\t{}\t{}\t{}",
            bytes(&c.q),
            data.tr.names(&c.q),
            bytes(&row.dual.q),
            data.du.names(&row.dual.q)
        )
        .unwrap();
        let acts = actions(&row, &data);
        let mut actual = ambient::restrict_all(&forms, c);
        let mut bins = [[0u32; 5]; 4];
        for &(code, m) in &candidates[n - 3] {
            let failure = cross::obstruction(m, c);
            let fiber = actual.remove(&m).unwrap_or_default();
            let ok = failure.is_none();
            let q = ok && cross::quartic(m, c);
            assert_eq!(
                fiber.counts[1],
                if ok { multiplier } else { 0 },
                "{id} {code:x}"
            );
            if row.set <= 4 {
                assert_eq!(
                    fiber.counts[0],
                    if q { multiplier } else { 0 },
                    "{id} {code:x}"
                );
            }
            let first = if !ok {
                0
            } else if row.set <= 4 && q {
                4
            } else {
                8
            };
            for (i, &d) in DEGREES.iter().enumerate() {
                let Some(f) = &acts[i] else {
                    continue;
                };
                let equiv = cross::equivariant(m, n, f);
                let lifts = match d {
                    4 => fiber.counts[0],
                    8 => fiber.counts[1],
                    _ => 0,
                };
                if lifts > 0 {
                    assert!(equiv);
                }
                if !equiv {
                    continue;
                }
                let slot = match first {
                    0 => 0,
                    4 if d < 4 => 1,
                    8 if d < 8 => 2,
                    _ => 3,
                };
                assert_eq!(lifts, if slot == 3 { multiplier } else { 0 });
                bins[i][slot] += 1;
                bins[i][4] += lifts;
                let sample = seen.insert((kind, d, first));
                if sample || verbose {
                    let fail = failure.map_or("-".into(), |(x, y)| format!("{x:x},{y:x}"));
                    let line = format!(
                        "{id}\t{d}\t{code:04x}\t{}\t{fail}\t{first}\t{lifts}\t{}\t{}",
                        cross::matrix(m, n),
                        opt(fiber.first[0]),
                        opt(fiber.first[1])
                    );
                    if sample {
                        writeln!(samples, "{line}").unwrap();
                    }
                    if verbose {
                        println!("{line}");
                    }
                }
            }
        }
        assert!(actual.is_empty());
        assert_eq!([bins[2][4], bins[3][4]], row.expected);
        for (i, d) in DEGREES.into_iter().enumerate() {
            if acts[i].is_none() {
                continue;
            }
            let [no, next4, next8, here, lifts] = bins[i];
            let all = no + next4 + next8 + here;
            let [size, geo, quartic] = spaces[n - 3].counts(c, acts[i].as_ref().unwrap());
            assert_eq!([size, geo], [all, all - no], "{id} {d}");
            if d <= 4 {
                assert_eq!(quartic, next4 + here, "{id} {d}");
            }
            let per = if here > 0 { multiplier } else { 0 };
            assert_eq!(here * per, lifts);
            writeln!(
                groups,
                "{id}\t{d}\t{all}\t{no}\t{next4}\t{next8}\t{here}\t{per}\t{lifts}"
            )
            .unwrap();
            *profiles
                .entry((d, kind, all, no, next4, next8, here, per))
                .or_insert(0u32) += 1;
            for (x, y) in totals[i]
                .iter_mut()
                .zip([1, all, no, next4, next8, here, lifts])
            {
                *x += u64::from(y);
            }
        }
    }
    assert!(requested.is_none() || found, "unknown subgroup");
    assert_eq!(names.len(), 507);
    assert_eq!(totals.map(|a| a[0]), [7, 43, 315, 507]);
    assert_eq!(totals.map(|a| a[1]), [96, 1088, 83520, 157248]);
    assert_eq!(totals.map(|a| a[5]), [0, 0, 1632, 32928]);
    assert_eq!(totals.map(|a| a[6]), [0, 0, 294912, 4816896]);
    let mut types=String::from("degree\ttype\tall\tno_geometric_lift\tlater4\tlater8\textend_here\tlifts_each\tsubgroups\n");
    for ((d, k, a, b, h, j, e, p), count) in profiles {
        writeln!(types, "{d}\t{k}\t{a}\t{b}\t{h}\t{j}\t{e}\t{p}\t{count}").unwrap();
    }
    let mut summary = String::from(
        "degree\tstable\tall\tno_geometric_lift\tlater4\tlater8\textend_here\tlifts\n",
    );
    for (d, [s, a, b, h, j, e, l]) in DEGREES.into_iter().zip(totals) {
        writeln!(summary, "{d}\t{s}\t{a}\t{b}\t{h}\t{j}\t{e}\t{l}").unwrap();
    }
    if requested.is_none() {
        print!("{summary}");
    }
    for (file, body) in [
        ("groups.tsv", groups),
        ("bases.tsv", bases),
        ("examples.tsv", samples),
        ("profiles.tsv", types),
        ("totals.tsv", summary),
    ] {
        std::fs::write(dir.join(file), body).unwrap();
    }
}
