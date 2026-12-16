use crate::{
    ambient::plus,
    binary::*,
    conjugacy::{classify, halves, V0},
    construct::*,
    operator::{rank, Target},
    points::*,
    witness, Case,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    path::Path,
};

type Totals = [usize; 12];
const HEADER:&str="classes\ttargets\tinvariant\ttwisted_pass\tfixed_pass\thits\trank_0\trank_2\trank_4\troots\torbits\tinvariant_fixed_pass";
pub struct Book {
    groups: BTreeMap<String, Totals>,
    seen: BTreeSet<String>,
    decisions: String,
    examples: String,
    anchors: String,
    targets: String,
    records: String,
    roots: String,
}
fn numbers(v: Totals) -> String {
    v.map(|x| x.to_string()).join("\t")
}
fn mask(m: u8) -> String {
    if m == 0 {
        "-".into()
    } else {
        (0..4)
            .filter(|i| m & (1 << i) != 0)
            .map(|i| char::from(b'0' + i))
            .collect()
    }
}
fn expected(n: usize, r: usize) -> [usize; 3] {
    match r {
        0 => [1, 0, 0],
        1 => [1, (1 << (n - 1)) - 1, 0],
        2 if n == 4 => [1, 7, 8],
        _ => unreachable!(),
    }
}
impl Book {
    pub fn new() -> Self {
        Self{groups:BTreeMap::new(),seen:BTreeSet::new(),
        decisions:"id\tC\tclass\ttarget\tB\tn\tswaps\td_twice\trank\tinvariant\tbad_x\tbad_fixed_pair\thit\tpreimage_twice\troot\troots\torbits\n".into(),
        examples:"id\tC\tclass\ttarget\tB\tn\tswaps\tcase\td_twice\trank\tinvariant\tbad_x\tbad_fixed_pair\troot\timages_trace\timages_dual\troot_trace\troot_dual\n".into(),
        anchors:"id\tC\tclass\tB\tdefect\tbasis\tidentity_root\thits\torbits_per_hit\n".into(),
        targets:"id\tC\tclass\ttarget\tkind\torder\talpha_fixed\troots\torbits\tfirst_root\n".into(),
        records:"id\tC\tclass\ttarget\tB\tsize\tkind\tv_trace\tv_dual\thalf_values\tref_values\taut\tisometric\troots\torbits\n".into(),
        roots:"id\tC\tclass\troot\torbit_size\torder\ttarget\tkind\n".into()}
    }
    pub fn add(&mut self, c: &Case, targets: &[u32]) {
        let n = c.space.n;
        let r = c.basis.swaps;
        let w = c.basis.hits();
        let mult = c.basis.multiplicity();
        let u = fourth(&c.row.chart, &c.form, &c.data.tr);
        let base = anchor(c.defect, u, c.space, c.basis, c.p);
        let id = &c.id;
        let b = c.b;
        let mut stats = [0; 12];
        stats[0] = 1;
        let reference = halves(&c.form, V0);
        writeln!(
            self.anchors,
            "{id}\t{b:06x}\t{:08x}\t{}\t{base:08x}\t{w}\t{mult}",
            c.defect,
            bytes(&c.basis.vectors)
        )
        .unwrap();
        for &t in targets {
            let op = Target::new(c.data, c.row, &c.form, c.matrix, t);
            let d = plus(t, u);
            assert_eq!(op.k, d);
            let checks = c.space.test(d);
            let hit = checks.hit();
            let invariant = alpha(d, n, c.p) == d;
            assert_eq!(invariant, alpha(t, n, c.p) == t);
            let twisted = checks.twisted.is_none();
            let fixed = checks.pair.is_none();
            assert!(!twisted || invariant);
            let pre = c.basis.preimage(d);
            assert_eq!(hit, pre.is_some());
            let rk = rank(d, n);
            let bad = checks
                .twisted
                .map_or_else(|| "-".into(), |x| format!("{x:x}"));
            let pair = checks
                .pair
                .map_or_else(|| "-".into(), |(x, y)| format!("{x:x},{y:x}"));
            let kind = if t == 0 {
                "F4"
            } else if t == u {
                "identity"
            } else {
                "other"
            };
            let mut root = "-".to_string();
            let mut first = root.clone();
            let mut twice_pre = root.clone();
            let mut orbits = 0;
            if let Some(s) = pre {
                assert_eq!(rk % 2, 0);
                stats[6 + rk / 2] += 1;
                let k = plus(base, s);
                verify(c, k, t, &op);
                root = format!("{k:08x}");
                twice_pre = format!("{s:08x}");
                // Construction and direct point verification are complete.
                // Only now emit all orbits for the old digest.
                let reps = c.basis.representatives(k);
                orbits = reps.len();
                assert_eq!(orbits, mult);
                first = format!("{:08x}", reps[0]);
                for x in reps {
                    let order = verify(c, x, t, &op);
                    writeln!(self.roots, "{id}\t{x:08x}\t{w}\t{order}\t{t:08x}\t{kind}").unwrap();
                }
            }
            let count = w * orbits;
            for (i, x) in [true, invariant, twisted, fixed, hit]
                .into_iter()
                .enumerate()
            {
                stats[i + 1] += usize::from(x);
            }
            stats[9] += count;
            stats[10] += orbits;
            stats[11] += usize::from(invariant && fixed);
            let inv = u8::from(invariant);
            let yes = u8::from(hit);
            let key = format!("{id}\t{t:08x}");
            writeln!(self.decisions,"{key}\t{b:06x}\t{n}\t{r}\t{d:08x}\t{rk}\t{inv}\t{bad}\t{pair}\t{yes}\t{twice_pre}\t{root}\t{count}\t{orbits}").unwrap();
            self.examples_for(
                c,
                &op,
                pre.map(|s| plus(base, s)),
                format!("{d:08x}\t{rk}\t{inv}\t{bad}\t{pair}\t{root}"),
                (twisted, fixed, invariant, rk),
                t,
            );
            // Independently regenerate the comparison columns of both PRs.
            let order = if t == u { 1 } else { 2 };
            writeln!(
                self.targets,
                "{key}\t{kind}\t{order}\t{inv}\t{count}\t{orbits}\t{first}"
            )
            .unwrap();
            let v = op.v;
            let hv = if op.size == 2 { halves(&c.form, v) } else { 0 };
            let group = classify(op.size, hv, reference);
            let meta = if op.size == 2 {
                format!(
                    "{}\t{}\t{}\t{}",
                    c.data.tr.names(&[v]),
                    c.data.du.names(&c.data.mapped(&[v])),
                    mask(hv),
                    mask(reference)
                )
            } else {
                "-\t-\t-\t-".into()
            };
            writeln!(
                self.records,
                "{key}\t{b:06x}\t{}\t{}\t{meta}\t{}\t{}\t{count}\t{orbits}",
                op.size,
                group.name(),
                u8::from(group.aut()),
                u8::from(group.iso())
            )
            .unwrap();
        }
        assert_eq!(stats[6..9], expected(n, r));
        assert_eq!(stats[5], w);
        assert_eq!(stats[9], targets.len());
        assert_eq!(stats[10], mult * w);
        let f = n - 2 * r;
        assert_eq!(stats[3], w << (f * f.saturating_sub(1) / 2));
        let v = self
            .groups
            .entry(format!("{n}\t{r}\t{f}\t{w}\t{mult}"))
            .or_default();
        for (i, x) in stats.into_iter().enumerate() {
            v[i] += x;
        }
    }
    fn examples_for(
        &mut self,
        c: &Case,
        op: &Target,
        k: Option<u32>,
        fields: String,
        flags: (bool, bool, bool, usize),
        t: u32,
    ) {
        let n = c.space.n;
        let r = c.basis.swaps;
        let (twisted, fixed, invariant, rk) = flags;
        let name = match (twisted, fixed, invariant) {
            (true, true, _) => "hit",
            (true, false, _) => "twisted_only",
            (false, true, true) => "invariant_fixed_only",
            (false, true, false) => "fixed_only",
            _ => "neither",
        };
        let tag = format!("{n} {r} {name} {rk}");
        let extra = c.id == "E001\t8124\t4" && matches!(t, 0x20a | 0x802 | 0);
        if self.seen.insert(tag) || extra {
            let key = format!("{}\t{t:08x}", c.id);
            let ids = |a: &[u8; 256]| {
                let g = BASIS.map(|x| a[x as usize]);
                format!(
                    "{}\t{}",
                    c.data.tr.names(&g),
                    c.data.du.names(&c.data.mapped(&g))
                )
            };
            let target = ids(&op.tr);
            let root = if let Some(x) = k {
                let h = witness::hom(&c.row.chart, c.matrix, x);
                ids(&witness::operator(&c.row.chart, &c.data.tr, 2, &h))
            } else {
                "-\t-".into()
            };
            writeln!(
                self.examples,
                "{key}\t{:06x}\t{n}\t{r}\t{name}\t{fields}\t{target}\t{root}",
                c.b
            )
            .unwrap();
        }
    }
    pub fn write(self, out: &Path) {
        let mut types = format!("n\tswaps\tsingles\thits_each\torbits_per_hit\t{HEADER}\n");
        let mut sum = [0; 12];
        for (key, v) in self.groups {
            writeln!(types, "{key}\t{}", numbers(v)).unwrap();
            for (i, x) in v.into_iter().enumerate() {
                sum[i] += x;
            }
        }
        let counts = format!("{HEADER}\n{}\n", numbers(sum));
        for (key, table) in [
            ("counts", counts),
            ("types", types),
            ("examples", self.examples),
            ("anchors", self.anchors),
            ("decisions", self.decisions),
            ("targets", self.targets),
            ("records", self.records),
            ("roots", self.roots),
        ] {
            std::fs::write(out.join(format!("{key}.tsv")), table).unwrap();
        }
    }
}
