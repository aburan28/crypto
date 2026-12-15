//! Partition a class, retaining multiplicities of the original hits.
//! Recheck the conjugacies point by point in both coordinate systems.
use crate::{
    binary::reduce,
    conjugacy::{classify, halves, V0},
    construct,
    group::*,
    operator::{rank, Target},
    points::*,
    Case,
};
use std::{collections::BTreeMap, fmt::Write, path::Path};

#[derive(Default)]
pub struct Census {
    actions: String,
    orbits: String,
    moves: String,
    examples: String,
    ranks: BTreeMap<(usize, usize, usize), [usize; 9]>,
    shapes: BTreeMap<(usize, usize, usize, usize, usize), usize>,
    orders: BTreeMap<[usize; 7], usize>,
}
fn line(a: &[usize]) -> String {
    a.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join("\t")
}
fn ids(data: &Data, g: &Perm) -> String {
    let v = BASIS.map(|x| g[x as usize]);
    format!("{}\t{}", data.tr.names(&v), data.du.names(&data.mapped(&v)))
}
pub fn conjugates(g: &Perm, x: &Perm, y: &Perm) -> bool {
    (0..256).all(|i| g[x[i] as usize] == y[g[i] as usize])
}
fn check(data: &Data, g: &Perm, a: &Target, b: &Target) {
    assert!(conjugates(g, &a.tr, &b.tr));
    let mut dual = [0; 256];
    for x in 0..256 {
        dual[data.phi[x] as usize] = data.phi[g[x] as usize];
    }
    assert!(conjugates(&dual, &a.du, &b.du));
}
fn axis_bytes(n: usize, m: &Map) -> String {
    bytes(&(0..n).map(|i| m[1 << i]).collect::<Vec<_>>())
}
fn point_action(c: &Case, g: &Perm) -> Map {
    let chart = &c.row.chart;
    let n = c.space.n;
    let mut m = [0; 16];
    for x in 0..=255u8 {
        let i = reduce(n, chart.qi[x as usize]) as usize;
        let j = reduce(n, chart.qi[g[x as usize] as usize]);
        if m[i] != 0 {
            assert_eq!(m[i], j);
        }
        m[i] = j;
    }
    m
}
// A second count. Pull back the tests instead of the target.
// R P R^{-1} has an explicit table on V, even in mixed type.
fn transported(c: &Case, h: &Group) -> Vec<crate::binary::Space> {
    let n = c.space.n;
    let mut actions = BTreeMap::new();
    for a in &h.maps {
        let mut p = vec![0; 1 << n];
        for (x, &px) in c.space.p.iter().enumerate() {
            p[a.v[x] as usize] = a.v[px as usize];
        }
        *actions.entry(p).or_insert(0) += 1;
    }
    assert_eq!(actions.len() * h.central, h.maps.len());
    assert!(h.maps.iter().any(|a| a.v[..1 << n] == c.space.p));
    actions
        .into_iter()
        .map(|(p, k)| {
            assert_eq!(k, h.central);
            let fixed = (0..1 << n).filter(|&x| p[x as usize] == x).collect();
            crate::binary::Space { n, p, fixed }
        })
        .collect()
}
impl Census {
    pub fn add(&mut self, c: &Case, targets: &[u32], autos: &[Auto]) {
        let n = c.space.n;
        let r = c.basis.swaps;
        let id = &c.id;
        let b = c.b;
        let h = Group::new(c, autos);
        let order = h.maps.len();
        let cent = h.central;
        let checks = transported(c, &h);
        let mut profile = [n, r, order, cent, 0, 0, 0];
        let norms = bytes(&h.norms[..1 << n]);
        let p = bytes(&(0..n).map(|i| c.space.p[1 << i]).collect::<Vec<_>>());
        for a in &h.maps {
            let cols = axis_bytes(n, &a.v);
            let q = bytes(&axes(n).iter().map(|&i| a.q[i as usize]).collect::<Vec<_>>());
            let k = u8::from(a.central);
            let lift = ids(c.data, &a.g);
            assert_eq!(a.v, point_action(c, &a.g));
            writeln!(self.actions,"{id}\t{b:06x}\t{n}\t{r}\t{norms}\t{p}\t{}\t{order}\t{cent}\t{cols}\t{k}\t{q}\t{lift}",h.order_q).unwrap();
        }
        let hit = |t| c.space.test(t ^ 2).hit();
        let op = |t| Target::new(c.data, c.row, &c.form, c.matrix, t);
        let anchor = construct::anchor(c.defect, 2, c.space, c.basis, c.p);
        // Each orbit is visited once, at its least target word.
        let mut full = BTreeMap::new();
        let mut small = BTreeMap::new();
        let reference = halves(&c.form, V0);
        for &t in targets {
            if full.contains_key(&t) {
                continue;
            }
            let rk = rank(t ^ 2, n);
            let rep = op(t);
            let mut members = BTreeMap::new();
            for (i, a) in h.maps.iter().enumerate() {
                let x = pull(t, &a.v, n);
                assert!(x >= t && targets.binary_search(&x).is_ok());
                members.entry(x).or_insert(i);
            }
            let size = members.len();
            assert!(order.is_multiple_of(size));
            let hits: Vec<_> = members.keys().copied().filter(|&x| hit(x)).collect();
            let count = hits.len();
            let kind = match count {
                0 => "none",
                k if k == size => "all",
                _ => "some",
            };
            let first = hits.first().map_or("-".to_string(), |x| format!("{x:08x}"));
            let example = hits.first().map(|&x| {
                let dest = op(x);
                let k = anchor ^ c.basis.preimage(x ^ 2).unwrap();
                construct::verify(c, k, x, &dest);
                let g = inverse(&h.maps[members[&x]].g);
                (x, dest, k, g)
            });
            // Compute the centralizer orbits independently, also on misses.
            let mut sub = 0;
            let mut good_sub = 0;
            for &x in members.keys() {
                assert!(full.insert(x, t).is_none());
                if small.contains_key(&x) {
                    continue;
                }
                let mut block = std::collections::BTreeSet::new();
                for a in h.maps.iter().filter(|a| a.central) {
                    let y = pull(x, &a.v, n);
                    assert!(members.contains_key(&y) && y >= x);
                    block.insert(y);
                }
                assert!(cent.is_multiple_of(block.len()));
                sub += 1;
                good_sub += usize::from(hit(x));
                for &y in &block {
                    assert_eq!(hit(y), hit(x));
                    assert!(small.insert(y, (x, block.len())).is_none());
                }
            }
            assert_eq!(good_sub, usize::from(count != 0));
            let roots = count * c.basis.multiplicity();
            writeln!(self.orbits,"{id}\t{t:08x}\t{b:06x}\t{n}\t{r}\t{rk}\t{order}\t{cent}\t{size}\t{count}\t{kind}\t{first}\t{sub}\t{good_sub}\t{roots}").unwrap();
            *self.shapes.entry((n, r, rk, size, count)).or_default() += 1;
            let row = self.ranks.entry((n, r, rk)).or_default();
            let (new, miss) = if count == 0 {
                (0, size)
            } else {
                (size - count, 0)
            };
            profile[4] += count;
            if new > 0 {
                assert!(matches!(rk, 2 | 4));
                profile[4 + rk / 2] += new;
            }
            for (a, k) in row.iter_mut().zip([
                size,
                1,
                sub,
                good_sub,
                count,
                new,
                miss,
                roots,
                if t == 0 { size } else { 0 },
            ]) {
                *a += k;
            }
            // For each member x, g_x A_x = A_t g_x. For a hit y in
            // the same orbit, g_y^{-1} g_x sends x to y.
            for (&x, &i) in &members {
                let src = op(x);
                let gx = &h.maps[i].g;
                check(c.data, gx, &src, &rep);
                assert_eq!(rank(x ^ 2, n), rk);
                let hv = if src.size == 2 {
                    halves(&c.form, src.v)
                } else {
                    0
                };
                assert_eq!(classify(src.size, hv, reference).iso(), t == 0);
                let (s, ss) = small[&x];
                let status = if hit(x) {
                    "direct"
                } else if count > 0 {
                    "new"
                } else {
                    "miss"
                };
                let passing = checks.iter().filter(|p| p.test(x ^ 2).hit()).count();
                assert_eq!(passing * size, checks.len() * count);
                let prefix=format!("{id}\t{x:08x}\t{b:06x}\t{n}\t{r}\t{rk}\t{t:08x}\t{size}\t{count}\t{s:08x}\t{ss}\t{status}\t{passing}");
                let mut witness = "-\t-\t-\t-\t-".to_string();
                if let Some((y, dest, k, back)) = &example {
                    let move_to_hit = gx.map(|z| back[z as usize]);
                    check(c.data, &move_to_hit, &src, dest);
                    let m = point_action(c, &move_to_hit);
                    assert!(h.maps.iter().any(|a| a.v == m));
                    assert_eq!(pull(*y, &m, n), x);
                    assert!(status != "new" || !commutes(&m, &c.space.p));
                    witness = format!(
                        "{y:08x}\t{k:08x}\t{}\t{}",
                        axis_bytes(n, &m),
                        ids(c.data, &move_to_hit)
                    );
                }
                writeln!(self.moves, "{prefix}\t{witness}").unwrap();
                if (id == "E001\t8124\t4"
                    && matches!(t, 0x08008802 | 0x02082080 | 0x208 | 0x20a | 0x82002 | 0))
                    || (id == "E002\t8124\t4" && matches!(x, 0x08008002 | 0x02000080))
                    || (id == "M265\t0221\t0" && matches!(x, 0x8a | 0x88))
                {
                    let dest = example
                        .as_ref()
                        .map_or("-\t-".to_string(), |(_, a, _, _)| ids(c.data, &a.tr));
                    writeln!(
                        self.examples,
                        "{prefix}\t{witness}\t{}\t{dest}",
                        ids(c.data, &src.tr)
                    )
                    .unwrap();
                }
            }
        }
        assert_eq!(profile[4], c.basis.hits());
        *self.orders.entry(profile).or_default() += 1;
        assert_eq!(small.len(), targets.len());
        assert_eq!(full.len(), targets.len());
    }
    pub fn write(self, dir: &Path) {
        let mut ranks=String::from("n\tswaps\trank\ttargets\torbits\tcentral_orbits\tcentral_hit_orbits\tdirect\tnew\tmiss\troot_orbits\tF4_conjugates\n");
        let mut total = [0; 9];
        for ((n, r, rk), v) in self.ranks {
            writeln!(ranks, "{n}\t{r}\t{rk}\t{}", line(&v)).unwrap();
            for (x, y) in total.iter_mut().zip(v) {
                *x += y;
            }
        }
        assert_eq!(
            (total[0], total[4], total[7], total[8]),
            (425984, 10240, 114688, 3136)
        );
        assert_eq!(total[0], total[4] + total[5] + total[6]);
        writeln!(ranks, "all\t-\t-\t{}", line(&total)).unwrap();
        let mut shapes = String::from("n\tswaps\trank\tsize\thits\torbits\n");
        for ((n, r, rk, size, count), v) in self.shapes {
            writeln!(shapes, "{n}\t{r}\t{rk}\t{size}\t{count}\t{v}").unwrap();
        }
        let mut orders = String::from(
            "n\tswaps\timage\tcentralizer\tdirect_each\tnew_rank2_each\tnew_rank4_each\tclasses\n",
        );
        for (key, v) in self.orders {
            writeln!(orders, "{}\t{v}", line(&key)).unwrap();
        }
        let header="id\tC\tclass\ttarget\tB\tn\tswaps\trank\trep\tsize\thits\tcentral_rep\tcentral_size\tstatus\tpassing_involutions\tsquare\troot\tchange\tg_trace\tg_dual";
        for (name,table) in [
            ("ranks",ranks),("shapes",shapes),("orders",orders),
            ("moves",format!("{header}\n{}",self.moves)),
            ("sample",format!("{header}\tsource_trace\tsource_dual\tsquare_trace\tsquare_dual\n{}",self.examples)),
            ("actions",format!("id\tC\tclass\tB\tn\tswaps\tnorms\tP\timage_Q\timage\tcentralizer\tcolumns\tcommutes\tQ_columns\tg_trace\tg_dual\n{}",self.actions)),
            ("orbits",format!("id\tC\tclass\trep\tB\tn\tswaps\trank\timage\tcentralizer\tsize\thits\tkind\tfirst\tcentral_orbits\tcentral_hit_orbits\troot_orbits\n{}",self.orbits))
        ]{std::fs::write(dir.join(format!("{name}.tsv")),table).unwrap();}
    }
}
