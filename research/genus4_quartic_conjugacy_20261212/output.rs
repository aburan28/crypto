use crate::{conjugacy::*, operator::Target, points::*};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    path::Path,
};
pub struct Record<'a> {
    pub id: &'a str,
    pub form: &'a str,
    pub action: &'a str,
    pub target: &'a Target,
    pub t: u32,
    pub mask: u8,
    pub reference: u8,
    pub kind: Kind,
    pub raw: usize,
    pub orbits: usize,
    pub witness: Option<Basis>,
}
#[derive(Default)]
pub struct Stats {
    pub aut: usize,
    pub iso: usize,
    pub rank_one: usize,
}
impl Stats {
    pub fn add(&mut self, r: &Record) {
        self.aut += usize::from(r.kind.aut());
        self.iso += usize::from(r.kind.iso());
        self.rank_one += usize::from(r.target.size == 2);
    }
}
type Tally = [usize; 10];
pub struct Book {
    rows: String,
    classes: String,
    examples: String,
    witnesses: String,
    seen: BTreeSet<String>,
    profiles: BTreeMap<String, usize>,
    groups: BTreeMap<String, Tally>,
    totals: Tally,
    n: usize,
}
const HEAD: &str =
    "targets\thits\troots\torbits\taut\taut_hits\taut_orbits\tisometric\tiso_hits\tiso_orbits";
fn numbers(row: Tally) -> String {
    row.map(|x| x.to_string()).join("\t")
}
impl Book {
    pub fn new() -> Self {
        Self{rows:"id\tC\tclass\ttarget\tB\tsize\tkind\tv_trace\tv_dual\thalf_values\tref_values\taut\tisometric\troots\torbits\n".into(),
        classes:"id\tC\tclass\tB\taction\tsize_two\taut\tisometric\n".into(),
        examples:"id\tC\tclass\ttarget\tB\taction\tsize\tkind\tv_trace\tv_dual\thalf_values\tref_values\troots\torbits\timages_trace\timages_dual\tchange_trace\tchange_dual\n".into(),
        witnesses:"id\tC\tclass\ttarget\tkind\tchange_trace\tchange_dual\n".into(),
        seen:BTreeSet::new(),profiles:BTreeMap::new(),groups:BTreeMap::new(),totals:[0;10],n:0}
    }
    pub fn push(&mut self, r: &Record, data: &Data) {
        let a = usize::from(r.kind.aut());
        let i = usize::from(r.kind.iso());
        let h = usize::from(r.orbits != 0);
        let count = [
            1,
            h,
            r.raw,
            r.orbits,
            a,
            a * h,
            a * r.orbits,
            i,
            i * h,
            i * r.orbits,
        ];
        let Target { v, size, .. } = *r.target;
        let name = r.kind.name();
        let group = format!("{}\t{size}\t{name}", &r.id[..1]);
        let bin = self.groups.entry(group).or_default();
        for (j, x) in count.into_iter().enumerate() {
            bin[j] += x;
            self.totals[j] += x;
        }
        let start = format!("{}\t{:08x}", r.id, r.t);
        let ids = |g: &[u8]| format!("{}\t{}", data.tr.names(g), data.du.names(&data.mapped(g)));
        let values = |mask: u8| {
            let s: String = (0u8..4)
                .filter(|&v| mask & (1 << v) != 0)
                .map(|v| char::from(b'0' + v))
                .collect();
            if s.is_empty() {
                "-".to_string()
            } else {
                s
            }
        };
        let vinfo = if size == 2 {
            format!("{}\t{}\t{}", ids(&[v]), values(r.mask), values(r.reference))
        } else {
            "-\t-\t-\t-".into()
        };
        let details = format!("{size}\t{name}\t{vinfo}");
        writeln!(
            self.rows,
            "{start}\t{}\t{details}\t{a}\t{i}\t{}\t{}",
            r.form, r.raw, r.orbits
        )
        .unwrap();
        let change = if let Some(g) = r.witness {
            let s = ids(&g);
            writeln!(self.witnesses, "{start}\t{name}\t{s}").unwrap();
            s
        } else {
            "-\t-".into()
        };
        let sample = format!(
            "{}\t{name}\t{size}\t{h}\t{}\t{}\t{}",
            &r.id[..1],
            r.mask,
            r.reference,
            r.t == 0
        );
        if self.seen.insert(sample) {
            let images = ids(&BASIS.map(|x| r.target.tr[x as usize]));
            writeln!(
                self.examples,
                "{start}\t{}\t{}\t{details}\t{}\t{}\t{images}\t{change}",
                r.form, r.action, r.raw, r.orbits
            )
            .unwrap();
        }
    }
    pub fn end_class(&mut self, id: &str, b: &str, action: &str, s: &Stats) {
        let label = format!("{action}\t{}\t{}\t{}", s.rank_one, s.aut, s.iso);
        writeln!(self.classes, "{id}\t{b}\t{label}").unwrap();
        *self.profiles.entry(label).or_default() += 1;
        self.n += 1;
    }
    pub fn finish(self, out: &Path) {
        let previous: Vec<usize> = include_str!("baseline/counts.tsv")
            .lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .map(crate::number)
            .collect();
        assert_eq!(self.n, previous[0]);
        assert_eq!(
            self.totals[..4],
            [previous[3], previous[4], previous[1], previous[2]]
        );
        assert_eq!(self.totals[5..7], [0, 0]);
        assert_eq!(self.totals[8..], [0, 0]);
        let mut groups = format!("type\tsize\tkind\t{HEAD}\n");
        for (label, t) in self.groups {
            writeln!(groups, "{label}\t{}", numbers(t)).unwrap();
        }
        let mut profiles = String::from("action\tsize_two\taut\tisometric\tclasses\n");
        for (label, k) in self.profiles {
            writeln!(profiles, "{label}\t{k}").unwrap();
        }
        let counts = format!("classes\t{HEAD}\n{}\t{}\n", self.n, numbers(self.totals));
        for (name, table) in [
            ("counts", counts),
            ("by_image", groups),
            ("by_action", profiles),
            ("examples", self.examples),
            ("records", self.rows),
            ("summary", self.classes),
            ("changes", self.witnesses),
        ] {
            std::fs::write(out.join(format!("{name}.tsv")), table).unwrap();
        }
    }
}
