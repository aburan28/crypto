//! Finite descent obstruction and corrected actions, degrees two and four.
#[path = "prior/action.rs"]
pub mod action;
#[path = "prior/ambient.rs"]
pub mod ambient;
#[cfg(test)]
mod controls;
#[path = "prior/cross.rs"]
pub mod cross;
mod direct;
mod obstruction;
#[path = "prior/points.rs"]
pub mod points;
#[path = "prior/shear.rs"]
pub mod shear;
mod witness;
use action::*;
use ambient::Forms;
use obstruction::*;
use points::*;
use shear::*;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;
use std::path::Path;

fn word(x: u32) -> String {
    format!("{x:08x}")
}
fn numbers(v: &[usize]) -> String {
    v.iter()
        .map(|n| n.to_string())
        .collect::<Vec<_>>()
        .join("\t")
}

struct Audit {
    systems: BTreeMap<Key, System>,
    detail: String,
    checks: String,
    moves: String,
    moved: BTreeSet<Key>,
    examples: String,
    sampled: BTreeSet<(Key, bool, bool)>,
    defects: BTreeMap<(Key, u32), usize>,
    totals: [[usize; 7]; 2],
}
impl Audit {
    fn new() -> Self {
        Self{
            moved:BTreeSet::new(),moves:String::from("action\tid\tC\tclass\tB\tother_B\tdefect\tother_defect\tobstruction\th_trace\th_dual\n"),
            systems:BTreeMap::new(),sampled:BTreeSet::new(),defects:BTreeMap::new(),
            checks:String::from("action\tdefect\tid\tC\tclass\td\tB\tmaps_tested\n"),
            detail:String::from("id\tC\tclass\td\tB\taction\tdefect\tobstruction\tcorrections\torbits\toriginal\toriginal_orbits\n"),
            examples:String::from("id\tC\tclass\td\tB\taction\tdefect\tobstruction\tK\toriginal\th_trace\th_dual\timages_trace\timages_dual\n"),
            totals:[[0;7];2]
        }
    }
    fn add(&mut self, case: &Case, counts: &mut [usize; 3]) {
        let Case {
            row: r,
            data,
            g,
            cl,
            code,
            m,
            key,
            all,
        } = *case;
        let id = r.name;
        let c = &r.chart;
        let d = key.d;
        let sys = self.systems.entry(key).or_insert_with(|| System::new(key));
        let mut cosets = vec![None; cl.first.len()];
        let mut population = vec![BTreeMap::new(); cl.first.len()];
        let origin = on_section(cl.first[0], c);
        // Check the defect for every lift, including every alternate
        // representative. Non-fixed classes have defects outside R.
        for &b in all {
            let form = on_section(b, c);
            let t = label(difference(form, origin), key.n);
            let conjugate = g.apply(b, d);
            let defect = difference(on_section(conjugate, c), form);
            let bucket = sys.by_defect.get(&defect);
            assert_eq!(bucket.is_some(), d.is_multiple_of(cl.least[t]));
            assert_eq!(conjugate == b, defect == 0);
            if let Some(w) = bucket {
                assert_eq!(*cosets[t].get_or_insert(w.obstruction), w.obstruction);
                let (number, _) = population[t].entry(defect).or_insert((0usize, b));
                *number += 1;
                assert_eq!(w.obstruction == 0, cl.lift <= d);
            }
        }
        for (t, &b) in cl.first.iter().enumerate() {
            let Some(obs) = cosets[t] else {
                continue;
            };
            let row = &population[t];
            assert_eq!(row.len(), sys.br.len());
            for &(num, _) in row.values() {
                assert_eq!(num * sys.br.len(), sys.by_defect.len());
            }
            assert_eq!(row.contains_key(&0), obs == 0);
            let defect = difference(on_section(g.apply(b, d), c), on_section(b, c));
            let a = &sys.by_defect[&defect];
            if row.len() > 1 && self.moved.insert(key) {
                let (&alt, &(_, other)) = row.iter().find(|(v, _)| **v != defect).unwrap();
                let h = Shears::new(key.n).witness(c, m, b, other);
                let delta = sym(direct::encode(c, m, &h), key.n);
                assert_eq!(difference(alt, defect), difference(key.alpha(delta), delta));
                writeln!(self.moves,"{}\t{id}\t{code:04x}\t{t:x}\t{b:06x}\t{other:06x}\t{defect:08x}\t{alt:08x}\t{obs:08x}\t{}\t{}",key.name(),data.tr.names(&h),data.du.names(&data.mapped(&h))).unwrap();
            }
            if !self.defects.contains_key(&(key, defect)) {
                direct::check(sys, c, &data.tr, m, b, defect);
                writeln!(
                    self.checks,
                    "{}\t{defect:08x}\t{id}\t{code:04x}\t{t:x}\t{d}\t{b:06x}\t{}",
                    key.name(),
                    sys.s * sys.by_defect.len()
                )
                .unwrap();
            }
            assert_eq!(a.obstruction, obs);
            assert_eq!(a.before, a.valid.len());
            assert_eq!(a.valid.len(), sys.s);
            assert_eq!(a.conjugate, usize::from(obs == 0));
            let ok = usize::from(obs == 0);
            let tally = [
                1,
                ok,
                1 - ok,
                a.valid.len(),
                a.reps.len(),
                a.conjugate,
                a.conjugate_orbits,
            ];
            counts[0] += 1;
            counts[1] += ok;
            counts[2] += ok * sys.by_defect.len();
            for (x, y) in self.totals[usize::from(d == 4)].iter_mut().zip(tally) {
                *x += y;
            }
            *self.defects.entry((key, defect)).or_default() += 1;
            let name = key.name();
            writeln!(
                self.detail,
                "{id}\t{code:04x}\t{t:x}\t{d}\t{b:06x}\t{name}\t{defect:08x}\t{obs:08x}\t{}",
                numbers(&tally[3..])
            )
            .unwrap();
            let select = matches!(
                (id, code, t, d),
                ("E001", 0x8124, 4, 2)
                    | ("M267", 0x225, 0, 2)
                    | ("E001", 0x8241, 0, 4)
                    | ("E001", 0x8124, 0, 4)
            );
            for original in [true, false] {
                let Some(&k) = a.reps.iter().find(|k| sys.bh.contains(k) == original) else {
                    continue;
                };
                if self.sampled.insert((key, obs == 0, original)) || select {
                    let ids = witness::check(data, r, m, b, k, d);
                    writeln!(self.examples,"{id}\t{code:04x}\t{t:x}\t{d}\t{b:06x}\t{name}\t{defect:08x}\t{obs:08x}\t{k:08x}\t{}\t{ids}",u8::from(original)).unwrap();
                }
            }
        }
    }

    fn finish(&self, dir: &Path) {
        let mut systems=String::from("action\td\tn\tH\tS\tR\tnorm_kernel\tboundary_H\tboundary_S\tboundary_R\tobstruction_group\n");
        let mut cases=String::from("action\tdefect\tobstruction\tclasses\tcorrections\torbits\toriginal\toriginal_orbits\n");
        let mut reps = String::from("action\tdefect\tK\toriginal\torbit_size\n");
        let mut histogram = BTreeMap::new();
        let mut names = BTreeSet::new();
        for (&key, sys) in &self.systems {
            let name = key.name();
            assert!(names.insert(name.clone()));
            let r = sys.by_defect.len();
            writeln!(
                systems,
                "{name}\t{}",
                numbers(&[
                    sys.key.d,
                    key.n,
                    r * sys.s,
                    sys.s,
                    r,
                    sys.norm_kernel,
                    sys.bh.len(),
                    sys.bs.len(),
                    sys.br.len(),
                    r / sys.br.len()
                ])
            )
            .unwrap();
            for (&delta, a) in &sys.by_defect {
                let Some(&num) = self.defects.get(&(key, delta)) else {
                    continue;
                };
                let obs = a.obstruction;
                *histogram.entry((name.clone(), obs)).or_insert(0usize) += num;
                writeln!(
                    cases,
                    "{name}\t{delta:08x}\t{obs:08x}\t{}",
                    numbers(&[
                        num,
                        a.valid.len(),
                        a.reps.len(),
                        a.conjugate,
                        a.conjugate_orbits
                    ])
                )
                .unwrap();
                for &k in &a.reps {
                    writeln!(
                        reps,
                        "{name}\t{delta:08x}\t{k:08x}\t{}\t{}",
                        u8::from(sys.bh.contains(&k)),
                        sys.bs.len()
                    )
                    .unwrap();
                }
            }
        }
        let mut hist = String::from("action\tobstruction\tclasses\n");
        for ((name, obs), num) in histogram {
            writeln!(hist, "{name}\t{}\t{num}", word(obs)).unwrap();
        }
        let mut summary = String::from(
            "d\tfixed\twith_lift\twithout_lift\tcorrections\torbits\toriginal\toriginal_orbits\n",
        );
        for (&d, v) in [2, 4].iter().zip(&self.totals) {
            writeln!(summary, "{d}\t{}", numbers(v)).unwrap();
            let earlier: Vec<usize> = include_str!("prior/counts.tsv")
                .lines()
                .nth(d / 2 + 1)
                .unwrap()
                .split('\t')
                .map(|x| x.parse().unwrap())
                .collect();
            assert_eq!(d, earlier[0]);
            assert_eq!(v[..3], earlier[3..6]);
        }
        print!("{summary}");
        for (name, content) in [
            ("systems.tsv", &systems),
            ("direct.tsv", &self.checks),
            ("moves.tsv", &self.moves),
            ("defects.tsv", &cases),
            ("obstructions.tsv", &hist),
            ("examples.tsv", &self.examples),
            ("counts.tsv", &summary),
            ("classes.tsv", &self.detail),
            ("corrections.tsv", &reps),
        ] {
            std::fs::write(dir.join(name), content).unwrap();
        }
    }
}
#[derive(Clone, Copy)]
struct Case<'a> {
    row: &'a Row,
    data: &'a Data,
    g: &'a Galois,
    cl: &'a Classes,
    code: u32,
    m: u32,
    key: Key,
    all: &'a [u32],
}
fn main() {
    let output = std::env::args().nth(1).expect("output directory");
    let dir = Path::new(&output);
    let data = Data::load();
    let forms = Forms::new(&data);
    let g = Galois::new(&data, &forms);
    let candidates = [cross::candidates(3), cross::candidates(4)];
    let shears = [Shears::new(3), Shears::new(4)];
    let mut expected = include_str!("prior/subgroups.tsv").lines().skip(1);
    let mut bases = include_str!("prior/bases.tsv").lines().skip(1);
    let mut old =
        String::from("id\tC\tmatrix\tbase\tperm\tclass_degrees\tlift_degree\trepresentatives\n");
    let mut audit = Audit::new();
    for row in rows(&data) {
        let id = row.name;
        let c = &row.chart;
        let n = c.l.len();
        let acts = actions(&row, &data);
        let mut actual = ambient::restrict_all(&forms, c);
        let mut counts = [[0usize; 3]; 2];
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
        for &(code, m) in &candidates[n - 3] {
            let Some(fiber) = actual.remove(&m) else {
                continue;
            };
            let b = base(n, m, &acts);
            let cl = Classes::classify(
                &row,
                &shears[n - 3],
                &fiber,
                &g,
                b,
                acts[b.ilog2() as usize].as_ref().unwrap(),
                &data.tr,
            );
            let reps = cl
                .first
                .iter()
                .map(|z| format!("{z:06x}"))
                .collect::<Vec<_>>()
                .join(" ");
            writeln!(
                old,
                "{id}\t{code:04x}\t{}\t{b}\t{}\t{}\t{}\t{reps}",
                cross::matrix(m, n),
                digits(&cl.perm),
                digits(&cl.least),
                cl.lift
            )
            .unwrap();
            for (idx, d) in [2usize, 4].into_iter().enumerate() {
                if d < b {
                    continue;
                }
                let key = Key::new(n, d, acts[idx + 1].as_ref().unwrap());
                audit.add(
                    &Case {
                        row: &row,
                        data: &data,
                        g: &g,
                        cl: &cl,
                        code,
                        m,
                        key,
                        all: &fiber.codes,
                    },
                    &mut counts[idx],
                );
            }
        }
        assert!(actual.is_empty());
        for d in [1, 2, 4, 8] {
            if d < row.set {
                continue;
            }
            let fields: Vec<_> = expected.next().unwrap().split('\t').collect();
            assert_eq!(fields[0], id);
            assert_eq!(fields[1].parse::<usize>().unwrap(), d);
            if d == 2 || d == 4 {
                let prior: Vec<usize> = fields[4..].iter().map(|x| x.parse().unwrap()).collect();
                assert_eq!(counts[usize::from(d == 4)].as_slice(), prior);
            }
        }
    }
    assert!(expected.next().is_none() && bases.next().is_none());
    std::fs::write(dir.join("detail.tsv"), old).unwrap();
    audit.finish(dir);
}
