//! Exact low-height labels, pointwise audit and operation counts.
pub(super) mod cover;
use super::*;
use std::collections::HashSet;

type Label = [i32; 10];
type Answers = HashMap<Pt, (i32, Label)>;
fn plus(v: &Label, w: &Label) -> Label {
    std::array::from_fn(|i| v[i] + w[i])
}
fn squarefree(d: i128) -> bool {
    (2..=d.isqrt()).all(|i| d % (i * i) != 0)
}

struct Lattice {
    outside: Option<(i128, i128)>,
    norm: i32,
    cross: i32,
    g: [i32; 8],
    h: i32,
}
impl Lattice {
    fn certify(rank: usize, product: i128, extra: Option<&Extra>) -> Self {
        let k = rank - 8;
        let d = product * (1 << k) / 256;
        assert_eq!(256 * d, product * (1 << k));
        let mut lat = Self {
            outside: None,
            norm: 0,
            cross: 0,
            g: [0; 8],
            h: 0,
        };
        if let Some(e) = extra {
            lat = Self {
                outside: None,
                norm: e.norm,
                cross: e.cross,
                g: e.g,
                h: e.p[0].len() as i32 - 1,
            };
            let det = (4 * e.norm - e.cross * e.cross) as i128;
            match k {
                2 => {
                    assert_eq!(d, det * 4);
                    assert_eq!(det, 52);
                    assert_eq!(det / 4 % 4, 1);
                }
                3 => {
                    assert!(squarefree(det));
                    for m in 1..=d.isqrt() {
                        if d % (m * m) != 0 {
                            continue;
                        }
                        let possible = d / (m * m);
                        if m > 1 {
                            assert_eq!((det, e.norm, e.cross), (15, 4, -1));
                            for x in 0i128..3 {
                                for y in 0..3 {
                                    assert_ne!(
                                        possible % 3,
                                        (-4 * x * x - 2 * x * y - 4 * y * y).rem_euclid(3)
                                    );
                                }
                            }
                        }
                    }
                    lat.outside = Some((d, 2 * det));
                    println!("residual bound {d}/{}", 2 * det);
                }
                _ => panic!("unsupported rank"),
            }
            assert!(det >= 15 && e.cross.abs() <= 2);
        } else {
            match k {
                1 => assert_eq!(d, 4 * (d / 4).isqrt().pow(2)),
                2 => {
                    assert!(squarefree(d) && d > 64);
                    lat.outside = Some((d, 8));
                    println!("residual bound {d}/8");
                }
                _ => panic!("unsupported rank"),
            }
        }
        lat
    }
    fn height(&self, v: &Label) -> i32 {
        let (r, s) = (v[8], v[9]);
        let norm = v[..8].iter().map(|x| x * x).sum::<i32>() + v[..8].iter().sum::<i32>().pow(2);
        let mixed = (0..8)
            .map(|i| v[i] * (AN[i] * r + self.g[i] * s))
            .sum::<i32>();
        let value = 2 * norm + 6 * mixed;
        assert_eq!(value % 9, 0);
        let ns = (self.cross + AN.iter().zip(self.g).map(|(x, y)| x * y).sum::<i32>()
            - 5 * self.g.iter().sum::<i32>() / 3)
            * r
            * s;
        value / 9 + 4 * r * r + self.h * s * s + ns
    }
    fn ball(&self) -> Vec<Label> {
        self.through(8)
    }
    fn through(&self, cap: i32) -> Vec<Label> {
        if let Some((n, d)) = self.outside {
            assert!(
                n > d * i128::from(cap),
                "unresolved complement at height {cap}"
            );
        }
        let (nr, ns) = if self.norm == 0 {
            ((cap / 2).isqrt(), 0)
        } else {
            let det = 4 * self.norm - self.cross * self.cross;
            ((2 * self.norm * cap / det).isqrt(), (8 * cap / det).isqrt())
        };
        let mut out = vec![];
        for r in -nr..=nr {
            for s in -ns..=ns {
                let floor = 2 * r * r + self.cross * r * s + self.norm / 2 * s * s;
                if floor > cap {
                    continue;
                }
                let g: [i32; 8] = std::array::from_fn(|i| r * AN[i] + s * self.g[i]);
                let sum = g.iter().sum::<i32>();
                let shift = g.map(|v| 3 * v - sum / 3);
                let mut v = [0; 10];
                v[8] = r;
                v[9] = s;
                for residue in 0..3 {
                    extend(&mut v, &shift, residue, 0, 18 * (cap - floor), 0, &mut out);
                }
            }
        }
        for v in &out {
            let h = self.height(v);
            assert!(h <= cap && h % 2 == 0 && (h >= 4 || *v == [0; 10]));
        }
        assert_eq!(out.iter().collect::<HashSet<_>>().len(), out.len());
        out
    }
}
fn extend(
    v: &mut Label,
    shift: &[i32; 8],
    residue: i32,
    i: usize,
    left: i32,
    total: i32,
    out: &mut Vec<Label>,
) {
    if i == 8 {
        if total * total <= left {
            out.push(*v)
        }
        return;
    }
    let b = left.isqrt();
    let start = (2 * residue + shift[i] + b).rem_euclid(6) - b;
    for w in (start..=b).step_by(6) {
        v[i] = (w - shift[i]) / 2;
        extend(v, shift, residue, i + 1, left - w * w, total + w, out);
    }
}

struct Fibre {
    curve: Curve,
    points: [Pt; 10],
    third: i64,
}
impl Fibre {
    fn new(g: &Geometry, extra: Option<&Extra>, order: u64) -> Self {
        let f = g.short.f;
        assert!(is_prime(order) && order > 3);
        let third = (1..3).map(|k| order * k + 1).find(|n| n % 3 == 0).unwrap() / 3;
        Self {
            curve: g.short.fibre(0),
            points: std::array::from_fn(|j| match j {
                8 => value(f, &g.line, 0),
                9 => extra.map_or(INF, |e| affine(f, &e.p, 0)),
                _ => value(f, &g.roots[j], 0),
            }),
            third: third as i64,
        }
    }
    fn eval(&self, v: &Label, ops: &mut usize) -> Pt {
        let mut mul = |k: i64, q| {
            let n = k.unsigned_abs();
            *ops += (n.count_ones() + 64 - n.leading_zeros()) as usize;
            self.curve.mul(k, q)
        };
        let mut q = INF;
        for (i, &k) in v.iter().enumerate() {
            if i == 8 {
                q = mul(self.third, q);
            }
            q = self.curve.add(q, mul(k as i64, self.points[i]));
        }
        *ops += 10;
        q
    }
    fn targets(&self) -> Vec<Pt> {
        let c = self.curve;
        let mut v = vec![INF];
        for x in 0..c.f.p {
            if let Some(y) = c.f.sqrt(c.rhs(x)) {
                assert_ne!(y, 0);
                for y in [y.min(c.f.neg(y)), y.max(c.f.neg(y))] {
                    v.push(Pt { x, y, inf: false });
                }
            }
        }
        v
    }
}
fn label_at(g: &Geometry, extra: Option<&Extra>, v: &Label, s: u64) -> Pt {
    let f = g.short.f;
    let c = g.short.fibre(s);
    let base = hunt::inherited(g, v[..8].try_into().unwrap(), s);
    let q = c.add(base, c.mul(v[8] as i64, value(f, &g.line, s)));
    if v[9] == 0 {
        q
    } else {
        c.add(q, c.mul(v[9] as i64, affine(f, &extra.unwrap().p, s)))
    }
}
fn put(map: &mut Answers, q: Pt, h: i32, v: &Label) {
    let slot = map.entry(q).or_insert((h, *v));
    *slot = (*slot).min((h, *v));
}
fn minimum(map: &Answers, q: Pt) -> i32 {
    map.get(&q).map_or(9, |x| x.0)
}
fn coords(q: Pt) -> String {
    if q.inf {
        "O\tO".into()
    } else {
        format!("{}\t{}", q.x, q.y)
    }
}
fn list<T: ToString>(v: &[T]) -> String {
    v.iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

pub(super) fn record(i: usize, m: &Model, rank: usize, d: i128, folder: &str) {
    let g = Geometry::new(m);
    let f = g.short.f;
    let extra = Extra::new(m, &g, i);
    let lat = Lattice::certify(rank, d, extra.as_ref());
    let order = m.fixture.order;
    let fibre = Fibre::new(&g, extra.as_ref(), order);
    let targets = fibre.targets();
    assert_eq!(targets.len(), order as usize);
    let labels = lat.ball();
    let (mut full, mut baseline) = (Answers::new(), Answers::new());
    let mut setup = 0;
    for v in &labels {
        let q = fibre.eval(v, &mut setup);
        assert_eq!(q, label_at(&g, extra.as_ref(), v, 0));
        let h = lat.height(v);
        put(&mut full, q, h, v);
        if v[9] == 0 {
            put(&mut baseline, q, h, v);
        }
    }
    let counts = [4, 6, 8].map(|h| labels.iter().filter(|v| lat.height(v) <= h).count());
    let coverage = |a: &Answers| [4, 6, 8].map(|h| a.values().filter(|v| v.0 <= h).count());
    println!("panel {i} classes={counts:?} planted={:?} full={:?} lookup_add={setup} lookup_keys={} lookups={order}",coverage(&baseline),coverage(&full),full.len());
    let mut minima = String::from("x\ty\tplanted\tminimum\n");
    let mut points = String::from("x\ty\tplanted\tminimum\tlabel\n");
    let mut gains = String::from("x\ty\theight\tlabel\tX\tY\tZ\n");
    let mut improved = 0;
    for &q in &targets {
        let base = minimum(&baseline, q);
        let h = minimum(&full, q);
        // Heights are invariant under negation, so store just one ordinate.
        if q.inf || q.y <= f.p / 2 {
            assert_eq!(minimum(&baseline, fibre.curve.neg(q)), base);
            assert_eq!(minimum(&full, fibre.curve.neg(q)), h);
            writeln!(minima, "{}\t{base}\t{h}", coords(q)).unwrap();
        }
        let label = full.get(&q).map_or_else(|| "-".into(), |v| list(&v.1));
        writeln!(points, "{}\t{base}\t{h}\t{label}", coords(q)).unwrap();
        if h < base {
            let v = &full[&q].1;
            let samples = (0..f.p)
                .filter(|&s| !g.short.fibre(s).is_singular())
                .filter_map(|s| {
                    let p = label_at(&g, extra.as_ref(), v, s);
                    (!p.inf).then_some((s, p))
                })
                .take(25)
                .collect::<Vec<_>>();
            assert_eq!(samples[0], (0, q));
            let p = certificate(&g.short, h as usize, &samples);
            assert_eq!(affine(f, &p, 0), q);
            writeln!(
                gains,
                "{}\t{h}\t{label}\t{}\t{}\t{}",
                coords(q),
                list(&p[0]),
                list(&p[1]),
                list(&p[2])
            )
            .unwrap();
            improved += 1;
        }
    }
    println!("gains={improved}");
    std::fs::write(format!("{folder}/minima-{i}.tsv"), minima).unwrap();
    std::fs::write(format!("{folder}/points-{i}.tsv"), points).unwrap();
    std::fs::write(format!("{folder}/gains-{i}.tsv"), gains).unwrap();
    recognize(&lat, &fibre, &labels, &targets, &baseline, &full);
}

fn recognize(
    lat: &Lattice,
    fibre: &Fibre,
    labels: &[Label],
    targets: &[Pt],
    base: &Answers,
    full: &Answers,
) {
    for expanded in [false, true] {
        let atoms: Vec<_> = labels
            .iter()
            .filter(|v| lat.height(v) == 4 && (expanded || v[9] == 0))
            .collect();
        let mut sums = HashSet::new();
        for (j, v) in atoms.iter().enumerate() {
            for w in &atoms[..=j] {
                let u = plus(v, w);
                if lat.height(&u) <= 8 {
                    sums.insert(u);
                }
            }
        }
        let mut buckets: HashMap<Pt, Vec<&Label>> = HashMap::new();
        let mut shifts = vec![];
        let mut setup = 0;
        for &v in &atoms {
            let q = fibre.eval(v, &mut setup);
            shifts.push((v, fibre.curve.neg(q)));
            buckets.entry(q).or_default().push(v);
        }
        let mut extra = Answers::new();
        let mut residual = 0;
        let mut extra_ops = 0;
        for v in labels {
            if !expanded && v[9] != 0 {
                continue;
            }
            let missing = !sums.contains(v);
            assert_eq!(missing, v[9] != 0 && lat.norm > 4);
            if missing {
                residual += 1;
                let q = fibre.eval(v, &mut extra_ops);
                put(&mut extra, q, lat.height(v), v);
            }
        }
        let (mut probes, mut pairs, mut direct, mut misses) = (0, 0, 0, 0);
        let mut first = None;
        let mut query = |q: Pt| {
            if q.inf {
                return 0;
            }
            direct += 1;
            if buckets.contains_key(&q) {
                return 4;
            }
            let mut best = 9;
            for &(v, neg) in &shifts {
                probes += 1;
                if let Some(items) = buckets.get(&fibre.curve.add(q, neg)) {
                    for w in items {
                        pairs += 1;
                        match lat.height(&plus(v, w)) {
                            6 => return 6,
                            8 => best = 8,
                            _ => {}
                        }
                    }
                }
            }
            best
        };
        for &q in targets {
            let raw = query(q);
            let actual = minimum(full, q);
            if raw != actual {
                misses += 1;
                first.get_or_insert((q, raw, actual));
            }
            assert_eq!(
                raw.min(minimum(&extra, q)),
                if expanded { actual } else { minimum(base, q) }
            );
        }
        println!("expanded={expanded} atoms={} keys={} setup={setup} direct={direct} probes={probes} pairs={pairs} verify={} omitted={residual} residual_add={extra_ops} residual_keys={} wrong_min={misses} first={first:?}",atoms.len(),buckets.len(),atoms.len()*(atoms.len()+1)/2,extra.len());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const DIR: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../smoothness_k3_panel_20261211"
    );

    // The original plane calculation uses five branches and integral divisor
    // classes. It never uses a third of a point or the shifted-coordinate ball.
    fn plane(m: &Model, classes: &[Class]) -> HashMap<Pt, i32> {
        let c = m.fixture.curve;
        let trace = trace_class();
        let mut map = HashMap::new();
        let [n, r] = m.cover.residual;
        let diff = c.add(n, c.neg(r));
        for class in classes {
            let q = inherited_point(&m.fixture, class);
            let even = 2 * class.height as i32;
            let odd = even + 4 + 2 * crate::height_pairing(class, &trace) as i32;
            for (extra, h) in [
                (INF, even),
                (diff, even + 8),
                (c.neg(diff), even + 8),
                (n, odd),
                (r, odd),
            ] {
                if h <= 8 {
                    let entry = map.entry(c.add(q, extra)).or_insert(h);
                    *entry = h.min(*entry);
                }
            }
        }
        map
    }
    fn point(row: &[&str]) -> Pt {
        if row[0] == "O" {
            return INF;
        }
        Pt {
            inf: false,
            x: row[0].parse().unwrap(),
            y: row[1].parse().unwrap(),
        }
    }

    #[test]
    fn read_back_panel() {
        let classes = enumerate_classes(20, 6);
        assert_eq!(classes.len(), 9121);
        for (idx, line) in FIXTURES.lines().enumerate() {
            let i = idx + 1;
            let m = Model::new(line);
            let g = Geometry::new(&m);
            let f = g.short.f;
            let (rank, d) = m.rank(&rows(&format!("{DIR}/traces"), i));
            assert_eq!(rank, [11, 11, 10, 9, 9, 10, 10, 9][idx]);
            let extra = Extra::new(&m, &g, i);
            let lat = Lattice::certify(rank, d, extra.as_ref());
            let mut answers = Answers::new();
            for v in lat.ball() {
                put(
                    &mut answers,
                    label_at(&g, extra.as_ref(), &v, 0),
                    lat.height(&v),
                    &v,
                );
            }
            let plane = plane(&m, &classes);
            let mut gains = HashMap::new();
            let data = std::fs::read_to_string(format!("{DIR}/records/minima-{i}.tsv")).unwrap();
            let scale = f.mul(2, g.alpha[0]);
            let mut seen = HashSet::new();
            for line in data.lines().skip(1) {
                let row = line.split('\t').collect::<Vec<_>>();
                let low = point(&row);
                assert!(low.inf || low.y <= f.p / 2);
                for q in [low, g.short.fibre(0).neg(low)]
                    .into_iter()
                    .take(if low.inf { 1 } else { 2 })
                {
                    assert!(seen.insert(q));
                    if !q.inf {
                        assert_eq!(g.short.fibre(0).rhs(q.x), f.pow(q.y, 2));
                    }
                    let orig = if q.inf {
                        q
                    } else {
                        Pt {
                            inf: false,
                            x: f.mul(q.x, f.inv(f.pow(scale, 2))),
                            y: f.mul(q.y, f.inv(f.pow(scale, 3))),
                        }
                    };
                    let b = *plane.get(&orig).unwrap_or(&9);
                    let h = minimum(&answers, q);
                    assert_eq!(row[2], b.to_string());
                    assert_eq!(row[3], h.to_string());
                    if h < b {
                        gains.insert(q, h);
                    }
                }
            }
            assert_eq!(seen.len(), m.fixture.order as usize);
            assert_eq!(gains.len(), [264, 50, 0, 0, 0, 0, 2, 0][idx]);
            let data = std::fs::read_to_string(format!("{DIR}/records/gains-{i}.tsv")).unwrap();
            for line in data.lines().skip(1) {
                let row = line.split('\t').collect::<Vec<_>>();
                let q = point(&row);
                let h = gains.remove(&q).unwrap() as usize;
                assert_eq!(row[2], h.to_string());
                assert_eq!(row[3], list(&answers[&q].1));
                let [x, y, z]: Triple = std::array::from_fn(|j| {
                    row[4 + j].split(',').map(|v| v.parse().unwrap()).collect()
                });
                assert_eq!(
                    (x.len(), y.len(), z.len()),
                    (1 + h, 1 + 3 * h / 2, h / 2 - 1)
                );
                assert_eq!((x[0], y[0], z[0]), (q.x, q.y, 1));
                assert_eq!(gcd_degree(f, x.clone(), z.clone()), 0);
                assert_ne!((x[h], z[h / 2 - 2]), (0, 0));
                for s in 0..=3 * h as u64 {
                    let c = g.short.fibre(s);
                    let (a, b, w) = (eval(f, &x, s), eval(f, &y, s), eval(f, &z, s));
                    let rhs = f.add(
                        f.pow(a, 3),
                        f.add(f.mul(c.a, f.mul(a, f.pow(w, 4))), f.mul(c.b, f.pow(w, 6))),
                    );
                    assert_eq!(f.pow(b, 2), rhs);
                }
            }
            assert!(gains.is_empty());
        }
    }
}
