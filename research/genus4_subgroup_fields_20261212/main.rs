//! Fixed finite incidence calculation for #7952 and #7969.
#[cfg(test)]
mod controls;
mod descent;
mod fields;
mod forms;
mod groups;
use fields::*;
use forms::*;
use groups::*;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

fn main() {
    let dir = std::env::args_os().nth(1).expect("output directory");
    let dir = std::path::Path::new(&dir);
    let subgroups = all_subgroups();
    let forms = valid();
    let (trace_tab, dual_tab) = tables();
    let mut kinds = [0; 3];
    let mut eligible = [0; 3];
    let mut histogram = BTreeMap::new();
    let mut dual_sets = BTreeSet::new();
    let mut totals = [0u64; 4];
    let mut rows=String::from("id\ttype\ttrace_gens\ttrace_ids\tdual_gens\tdual_ids\tv\tw\tset\tsplit\tforms4\tforms8\tnew8\tpairs4\tpairs8_only\tfirst_pair\tcode4\tcode8_only\n");
    let mut examples =
        String::from("id\ttrace_code\ttrace_id\tF_trace_id\tdual_code\tdual_id\tF_dual_id\n");
    let mut sampled = BTreeSet::new();
    for l in &subgroups {
        let r = rank(l);
        kinds[r] += 1;
        let gens = generators(l);
        let (set, split) = trace_tab.periods(l);
        let dl = l.map(phi);
        assert_eq!(dual_tab.periods(&dl), (set, split));
        let mut sorted = dl;
        sorted.sort_unstable();
        assert!(dual_sets.insert(sorted));
        let counts = count(&forms, &gens);
        let Some(pred) = prediction(l) else {
            assert_eq!((counts.n4, counts.n8), (0, 0));
            continue;
        };
        assert_eq!((counts.n4, counts.n8), (pred.quartic, pred.split));
        assert_eq!(descent::predicted(l, pred), (set, split));
        assert_eq!(counts.first4.is_some(), counts.n4 > 0);
        assert_eq!(counts.first8.is_some(), counts.n8 > counts.n4);
        let [q, e] = counts.simultaneous(set);
        if let Some(c) = counts.first4 {
            check_witness(l, c, true);
        }
        if let Some(c) = counts.first8 {
            check_witness(l, c, false);
        }
        eligible[r] += 1;
        let tag = if r == 0 { "E" } else { "M" };
        let id = format!("{}{:03}", tag, eligible[r]);
        let dual_gens: Vec<_> = gens.iter().copied().map(phi).collect();
        assert_eq!(span(&dual_gens), sorted);
        let min = if q > 0 { 4 } else { 8 };
        let n4 = counts.n4;
        let n8 = counts.n8;
        let new8 = n8 - n4;
        writeln!(rows,"{id}\t{tag}\t{}\t{}\t{}\t{}\t{}\t{}\t{set}\t{split}\t{n4}\t{n8}\t{new8}\t{q}\t{e}\t{min}\t{}\t{}",
            words(&gens),trace_tab.names(&gens),words(&dual_gens),dual_tab.names(&dual_gens),pred.v,pred.w,code_string(counts.first4),code_string(counts.first8)).unwrap();
        *histogram
            .entry((tag, set, split, n4, n8, q, e, min))
            .or_insert(0usize) += 1;
        for (sum, x) in totals.iter_mut().zip([n4, n8, q, e]) {
            *sum += u64::from(x);
        }
        if sampled.insert((tag, set, split, n4)) {
            for (&x, &y) in l.iter().zip(&dl) {
                let (i, j) = (x as usize, y as usize);
                writeln!(
                    examples,
                    "{id}\t{x:02x}\t{:04x}\t{:04x}\t{y:02x}\t{:04x}\t{:04x}",
                    trace_tab.ids[i],
                    trace_tab.ids[trace_tab.step[i] as usize],
                    dual_tab.ids[j],
                    dual_tab.ids[dual_tab.step[j] as usize]
                )
                .unwrap();
            }
        }
    }
    assert_eq!(&dual_sets, &subgroups);
    assert_eq!(kinds, [31, 980, 448]);
    assert_eq!(eligible, [3, 504, 0]);
    let mut summary = String::from(
        "type\tset\tsplit\tforms4\tforms8\tpairs4\tpairs8_only\tfirst_pair\tsubgroups\n",
    );
    for ((tag, d, s, a, b, c, e, m), n) in histogram {
        writeln!(summary, "{tag}\t{d}\t{s}\t{a}\t{b}\t{c}\t{e}\t{m}\t{n}").unwrap();
    }
    println!(
        "all by rank={kinds:?}, eligible={eligible:?}, dual matches={}",
        dual_sets.len()
    );
    println!("incidences [forms4, forms8, pairs4, pairs8_only]={totals:?}");
    assert_eq!(totals, [688128, 4816896, 294912, 4521984]);
    let prior = include_str!("fixtures/previous.txt");
    for (d, forms, pairs) in [(4, 65536, totals[2]), (8, 458752, totals[2] + totals[3])] {
        let expected = format!("degree {d}: {forms} forms and {pairs} (form, subgroup) pairs");
        assert!(prior.lines().any(|line| line == expected));
        println!("degree {d} simultaneous {pairs} matches #7969");
    }
    for (name, data) in [
        ("subgroups.tsv", rows),
        ("fields.tsv", summary),
        ("examples.tsv", examples),
    ] {
        std::fs::write(dir.join(name), data).unwrap();
    }
}
