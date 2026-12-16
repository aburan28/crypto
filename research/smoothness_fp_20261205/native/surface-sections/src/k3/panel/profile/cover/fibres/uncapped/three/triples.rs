//! Keep the old pair IDs. New slots start at 10000, in (height,label) order.
use super::*;
mod inputs;
pub(in crate::k3::panel) mod top;
mod replay;
const FIRST: i32 = 10000;
use split::pack;
type Cert = [i32; 4]; // required pair cap, triple cap, two signed slot IDs
fn opposite(j: i32) -> i32 {
    if (1..=272).contains(&j) {
        273 - j
    } else {
        -j
    }
}
pub(super) fn pool(lat: &Lattice, id: usize) -> Vec<Letter> {
    let mut a = alphabet(lat, id);
    assert!(a.iter().all(|x| x.id.abs() < FIRST));
    let seen = a.iter().map(|x| x.v).collect::<HashSet<_>>();
    let mut triples = HashMap::new();
    // Every genuine triple splits as an old atom and a genuine pair.
    for x in a.iter().filter(|x| x.cap == 0 && x.id != 0) {
        for y in a.iter().filter(|y| y.cap > 0) {
            let z = plus(&x.v, &y.v);
            if z > [0; 10] && !seen.contains(&z) {
                triples.entry(z).or_insert([x.id, y.id]);
            }
        }
    }
    let mut rows = triples
        .into_iter()
        .map(|(v, w)| (lat.height(&v), v, w))
        .collect::<Vec<_>>();
    rows.sort_unstable();
    for (i, (cap, v, w)) in rows.into_iter().enumerate() {
        assert!(cap > 4);
        for s in [1, -1] {
            a.push(Letter {
                id: s * (FIRST + i as i32),
                cap,
                v: v.map(|x| x * s),
                pair: if s == 1 { w } else { w.map(opposite) },
            })
        }
    }
    a
}
#[derive(Default)]
struct Answer {
    mixed: Vec<Cert>,
    double: Option<Cert>,
    trial: Option<Cert>,
}
fn frontier(mut rows: Vec<Cert>) -> Vec<Cert> {
    rows.sort_unstable();
    let mut best = i32::MAX;
    rows.retain(|w| {
        if w[1] < best {
            best = w[1];
            true
        } else {
            false
        }
    });
    rows
}
fn encode(rows: &[Cert]) -> String {
    if rows.is_empty() {
        return "-".into();
    }
    rows.iter().map(|r| list(r)).collect::<Vec<_>>().join(";")
}
struct Point {
    s: u64,
    q: Pt,
    h: i32,
    len: u8,
    prior: u8,
    ties: Vec<Label>,
}
struct Search<'a> {
    short: Vec<(i64, &'a Letter)>,
    long: Vec<(i64, &'a Letter)>,
    by_key: HashMap<i64, &'a Letter>,
    probes: [usize; 3],
}
impl<'a> Search<'a> {
    fn new(a: &'a [Letter]) -> Self {
        let n = a.partition_point(|x| x.id.abs() < FIRST);
        let keys = a.iter().map(|x| (pack(&x.v), x)).collect::<Vec<_>>();
        let by_key = keys[n..].iter().copied().collect::<HashMap<_, _>>();
        assert_eq!(by_key.len(), a.len() - n);
        Self {
            short: keys[..n].to_vec(),
            long: keys[n..].to_vec(),
            by_key,
            probes: [0; 3],
        }
    }
    fn solve(&mut self, t: &Point, b: i32) -> Answer {
        let mut result = Answer::default();
        let five = t.len == 5;
        for v in &t.ties {
            let target = pack(v);
            for &(k, x) in &self.short {
                if five && x.cap == 0 {
                    continue;
                }
                if !five && x.cap > b {
                    break;
                }
                self.probes[if five { 0 } else { 2 }] += 1;
                if let Some(y) = self.by_key.get(&(target - k)) {
                    let r = [x.cap, y.cap, x.id, y.id];
                    if five {
                        result.mixed.push(r)
                    } else if y.cap <= b {
                        result.trial = Some(r);
                        return result;
                    }
                }
            }
            for &(k, x) in &self.long {
                if !five && x.cap > b {
                    break;
                }
                if result.double.is_some_and(|r| x.cap >= r[1]) {
                    break;
                }
                self.probes[if five { 1 } else { 2 }] += 1;
                if let Some(y) = self.by_key.get(&(target - k)) {
                    let r = [0, x.cap.max(y.cap), x.id, y.id];
                    if five {
                        if result.double.is_none_or(|z| r[1] < z[1]) {
                            result.double = Some(r)
                        }
                    } else if y.cap <= b {
                        result.trial = Some(r);
                        return result;
                    }
                }
            }
        }
        result.mixed = frontier(result.mixed);
        assert_eq!(five, !result.mixed.is_empty());
        result
    }
}
pub(in crate::k3::panel) fn run(id: usize, m: &Model, rank: usize, d: i128, old: &str, out: &str) {
    let g = Geometry::new(m);
    let extra = Extra::new(m, &g, id);
    let e = extra.as_ref();
    let lat = Lattice::certify(rank, d, e);
    assert!(lat.outside.is_none());
    let a = pool(&lat, id);
    let mut sizes = BTreeMap::new();
    for x in a.iter().filter(|x| x.v > [0; 10] && x.cap > 0) {
        *sizes
            .entry((if x.id.abs() >= FIRST { 3 } else { 2 }, x.cap))
            .or_insert(0usize) += 1;
    }
    let mut hist = String::from("length\theight\tclasses\n");
    for ((l, h), n) in sizes {
        writeln!(hist, "{l}\t{h}\t{n}").unwrap()
    }
    std::fs::write(format!("{out}/sizes-{id}.tsv"), hist).unwrap();
    let b = match id {
        4 | 8 => 10,
        5 => 6,
        7 => 8,
        _ => unreachable!(),
    };
    let points = inputs::load(id, &g, e, &lat, rank, old, |r| r[8] > b);
    let mut search = Search::new(&a);
    let mut data = String::from("s\tx\ty\theight\told\tprior\tmixed\tdouble\tpareto\ttrial\n");
    let mut ties = String::from("s\tx\ty\tlabels\n");
    let mut jobs = vec![];
    let mut diag = 0;
    let mut missed = [0; 2];
    let mut total = [0; 3];
    let mut count = 0;
    for t in &points {
        let r = search.solve(t, b as i32);
        let pareto = frontier(r.mixed.iter().chain(&r.double).copied().collect());
        total[usize::from(t.len) - 3] += weight(t.q);
        if t.len == 5 {
            diag = diag.max(pareto.iter().map(|x| x[0].max(x[1])).min().unwrap());
            count += t.ties.len();
        } else if r.trial.is_none() {
            missed[usize::from(t.len) - 3] += weight(t.q)
        }
        let key = format!("{}\t{}", t.s, coords(t.q));
        writeln!(
            data,
            "{key}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            t.h,
            t.len,
            t.prior,
            encode(&r.mixed),
            encode(r.double.as_slice()),
            encode(&pareto),
            encode(r.trial.as_slice())
        )
        .unwrap();
        writeln!(
            ties,
            "{key}\t{}",
            t.ties.iter().map(|v| list(v)).collect::<Vec<_>>().join(";")
        )
        .unwrap();
        for w in r.mixed.into_iter().chain(r.double).chain(r.trial) {
            jobs.push((t, w))
        }
    }
    println!("TRIPLES id={id} padded={} signed_triples={} orbits={} signed={total:?} five_ties={count} five_diagonal={diag} trial={b} trial_miss={missed:?} probes={:?}",a.len(),search.long.len(),points.len(),search.probes);
    for (name, v) in [("answers", data), ("ties", ties)] {
        std::fs::write(format!("{out}/{name}-{id}.tsv"), v).unwrap()
    }
    replay::check(id, &g, e, &lat, &a, &jobs, out);
}
