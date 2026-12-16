use crate::{ambient::plus, numbers, points_check::Targets, restriction::Map, witness, Case};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    path::Path,
};

const TOTALS:&str="classes\tquadratic\torbits\tquartic\timage\tmissed\tfixed_missed\tF4_targets\tF4_roots\tF4_orbits\tidentity_targets\tidentity_roots\tidentity_orbits\tother_roots\tother_orbits\torder_one";
type Tally = [usize; 16];

pub struct Book {
    profiles: BTreeMap<String, Tally>,
    groups: BTreeMap<String, usize>,
    seen: BTreeSet<String>,
    detail: String,
    targets: String,
    roots: String,
    examples: String,
}
impl Book {
    pub fn new() -> Self {
        Self{profiles:BTreeMap::new(),groups:BTreeMap::new(),seen:BTreeSet::new(),
        detail:"id\tC\tclass\tB\taction\tdefect\tidentity\toffset\torbit_size\troots_per_hit\torbits_per_hit\timage\tmissed\tF4_orbits\tidentity_orbits\tidentity_root\tboundary_basis\n".into(),
        targets:"id\tC\tclass\ttarget\tkind\torder\talpha_fixed\troots\torbits\tfirst_root\n".into(),
        roots:"id\tC\tclass\troot\torbit_size\torder\ttarget\tkind\n".into(),
        examples:"id\tC\tclass\tB\taction\tkind\toutcome\ttarget\troot\torbits\tt_trace\tt_dual\ttarget_trace\ttarget_dual\th_trace\th_dual\troot_trace\troot_dual\n".into()}
    }
    pub fn add(&mut self, c: &Case) {
        let src = c.quadratic;
        let key = src.key;
        let name = key.name();
        let delta = c.defect;
        let map = Map::new(src, c.quartic, delta);
        let points = Targets::new(c);
        let identity = points.identity;
        assert_eq!(identity, 2);
        let offset = map.offset;
        let lhs = &src.by_defect[&delta];
        let rhs = &c.quartic.by_defect[&0];
        let w = map.boundary.len();
        let count = map.per_target;
        let id = format!("{}\t{:04x}\t{:x}", c.row.name, c.code, c.label);
        let orig = map.roots(0).len();
        let unit = map.roots(identity).len();
        let first_identity = map.roots(identity)[0];
        let basis = map.basis();
        let prefix=format!("{name}\t{delta:08x}\t{identity:08x}\t{offset:08x}\t{w}\t{}\t{count}\t{w}\t{}\t{orig}\t{unit}\t{first_identity:08x}\t{basis}",w*count,src.s-w);
        *self.groups.entry(prefix.clone()).or_default() += 1;
        writeln!(self.detail, "{id}\t{:06x}\t{prefix}", c.b).unwrap();
        let mut trivial = None;
        let mut raw = BTreeMap::<u32, usize>::new();
        for &k in &lhs.valid {
            let (t, exact) = points.check(c, k);
            if exact == 1 {
                assert_eq!(w, 1);
                assert!(trivial.replace(k).is_none());
            }
            assert_eq!(t, plus(k, key.alpha(k)));
            *raw.entry(t).or_default() += 1;
        }
        let f = c.row.chart.action(&c.data.tr, 2).unwrap();
        let on_factors = (0..16).all(|i| f.l[i] == i as u8 && f.q[i] == i as u8);
        assert_eq!(trivial.is_some(), on_factors);
        let mut fixed_missed = 0;
        let mut roots = 0;
        let mut orbits = 0;
        for &t in &rhs.reps {
            let v = map.roots(t);
            let r = v.len() * w;
            assert_eq!(r, raw.get(&t).copied().unwrap_or(0));
            roots += r;
            orbits += v.len();
            let fixed = key.alpha(t) == t;
            fixed_missed += usize::from(fixed && r == 0);
            let kind = if t == 0 {
                "F4"
            } else if t == identity {
                "identity"
            } else {
                "other"
            };
            let order = if t == identity { 1 } else { 2 };
            let first = v
                .first()
                .map_or_else(|| "-".to_string(), |k| format!("{k:08x}"));
            writeln!(
                self.targets,
                "{id}\t{t:08x}\t{kind}\t{order}\t{}\t{r}\t{}\t{first}",
                u8::from(fixed),
                v.len()
            )
            .unwrap();
            for &k in v {
                writeln!(
                    self.roots,
                    "{id}\t{k:08x}\t{w}\t{}\t{t:08x}\t{kind}",
                    if Some(k) == trivial { 1 } else { 2 * order }
                )
                .unwrap();
            }
            let hit = if r != 0 {
                "hit"
            } else if fixed {
                "fixed_miss"
            } else {
                "moving_miss"
            };
            if let Some(k) =
                trivial.filter(|_| t == identity && self.seen.insert("order_one".into()))
            {
                let target = witness::check(c.data, c.row, c.m, c.b, t, 4);
                let root = witness::check(c.data, c.row, c.m, c.b, k, 2);
                writeln!(self.examples,"{id}\t{:06x}\t{name}\t{kind}\torder_one\t{t:08x}\t{k:08x}\t{}\t{target}\t{root}",c.b,v.len()).unwrap();
            }
            let sample = if name == "E2-5a48" && t == 0x802 {
                "passes_row_but_missed".into()
            } else {
                format!("{name}\t{kind}\t{hit}")
            };
            if self.seen.insert(sample) {
                let inspect = |k, d| witness::check(c.data, c.row, c.m, c.b, k, d);
                let target = inspect(t, 4);
                let root = v
                    .first()
                    .map_or_else(|| "-\t-\t-\t-".to_string(), |&k| inspect(k, 2));
                writeln!(
                    self.examples,
                    "{id}\t{:06x}\t{name}\t{kind}\t{hit}\t{t:08x}\t{first}\t{}\t{target}\t{root}",
                    c.b,
                    v.len()
                )
                .unwrap();
            }
        }
        assert_eq!((roots, orbits), (lhs.valid.len(), lhs.reps.len()));
        assert_eq!(raw.len(), w);
        assert_eq!(fixed_missed, src.s / w - w);
        let profile = format!("{}\t{w}\t{count}\t{orig}\t{unit}", &name[..1]);
        let row = self.profiles.entry(profile).or_default();
        let counts = [
            1,
            roots,
            orbits,
            rhs.reps.len(),
            w,
            rhs.reps.len() - w,
            fixed_missed,
            usize::from(orig != 0),
            orig * w,
            orig,
            usize::from(unit != 0),
            unit * w,
            unit,
            roots - (orig + unit) * w,
            orbits - orig - unit,
            usize::from(trivial.is_some()),
        ];
        for (x, y) in row.iter_mut().zip(counts) {
            *x += y;
        }
    }
    pub fn finish(self, out: &Path, old: [usize; 7]) {
        let mut profiles =
            format!("type\torbit_size\torbits_per_hit\tF4_each\tidentity_each\t{TOTALS}\n");
        let mut total = [0; 16];
        for (label, row) in self.profiles {
            writeln!(profiles, "{label}\t{}", numbers(&row)).unwrap();
            for (x, y) in total.iter_mut().zip(row) {
                *x += y;
            }
        }
        assert_eq!(total[..3], [old[0], old[3], old[4]]);
        assert_eq!(total[1], total[3]);
        assert_eq!(total[3], total[4] + total[5]);
        assert_eq!(total[1], total[8] + total[11] + total[13]);
        assert_eq!(total[2], total[9] + total[12] + total[14]);
        let mut actions = format!(
            "{}\tclasses\n",
            self.detail
                .lines()
                .next()
                .unwrap()
                .splitn(5, '\t')
                .nth(4)
                .unwrap()
        );
        for (key, n) in self.groups {
            writeln!(actions, "{key}\t{n}").unwrap();
        }
        let mut orders = String::from("degree\torder\toperators\torbits\n");
        for (d, e, n, r) in [
            (2, 1, total[15], total[15]),
            (2, 2, total[11] - total[15], total[12] - total[15]),
            (2, 4, total[1] - total[11], total[2] - total[12]),
            (4, 1, total[0], total[0]),
            (4, 2, total[3] - total[0], total[3] - total[0]),
        ] {
            writeln!(orders, "{d}\t{e}\t{n}\t{r}").unwrap();
        }
        let counts = format!("{TOTALS}\n{}\n", numbers(&total));
        for (name, table) in [
            ("profiles", profiles),
            ("actions", actions),
            ("counts", counts),
            ("orders", orders),
            ("examples", self.examples),
            ("labels", self.detail),
            ("targets", self.targets),
            ("roots", self.roots),
        ] {
            std::fs::write(out.join(format!("{name}.tsv")), table).unwrap();
        }
    }
}
