//! Fixed extensions of the signed dictionary. Incidence is in the lattice.
use super::*;
mod cover;
mod emit;

struct Target {
    s: u64,
    q: Pt,
    h: i32,
    ties: Vec<Label>,
    old: [i32; 5],
}
fn recover(
    id: usize,
    g: &Geometry,
    e: Option<&Extra>,
    lat: &Lattice,
    rank: usize,
    old: &str,
) -> Vec<Target> {
    let gram = gram(lat, rank);
    let plan = evaluate::Plan::new(g, e, &[], &[]);
    let mut targets = vec![];
    let points = std::fs::read_to_string(format!("{old}/new-{id}.tsv")).unwrap();
    let mut rows = BTreeMap::new();
    for line in points.lines().skip(1) {
        let row = line.split('\t').collect::<Vec<_>>();
        if row[5] == "5" {
            rows.entry(row[0].parse::<u64>().unwrap())
                .or_insert_with(Vec::new)
                .push(row)
        }
    }
    for (s, lines) in rows {
        let c = evaluate::curve(g, s);
        let (pts, _) = evaluate::basis(g, e, c, s);
        let k = kernel::build(rank, pts, &plan, c, &gram);
        let form = coset::Form::new(&k.basis, rank, &gram, k.size);
        for row in lines {
            let q = Pt {
                x: row[1].parse().unwrap(),
                y: row[2].parse().unwrap(),
                inf: false,
            };
            assert!(q.y <= c.f.p / 2);
            let a = coset::solve(&form, &k.basis, &k.lifts[index(q, c.f.p)], &gram);
            assert_eq!(a.h.to_string(), row[3]);
            assert_eq!(a.labels.len().to_string(), row[4]);
            assert!(a.labels.iter().any(|v| list(v) == row[6]));
            for v in &a.labels {
                assert_eq!(lat.height(v) as i64, a.h);
                assert_eq!(evaluate_label(c, pts, v), q);
            }
            let old = row[7]
                .split(',')
                .map(|v| v.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            targets.push(Target {
                s,
                q,
                h: a.h as i32,
                ties: a.labels,
                old,
            });
        }
    }
    targets
}

struct Candidate {
    v: Label,
    h: i32,
    pair: [i32; 2],
    hits: Vec<usize>,
}
struct Pool {
    atoms: Vec<(i32, Label)>,
    triples: HashMap<Label, [i32; 3]>,
    cols: Vec<Candidate>,
}
fn minus(a: &Label, b: &Label) -> Label {
    std::array::from_fn(|i| a[i] - b[i])
}
fn canonical(v: Label) -> Label {
    v.max(v.map(|x| -x))
}
impl Pool {
    fn new(id: usize, lat: &Lattice, targets: &[Target]) -> Self {
        let mut ball = lat.through(4);
        ball.sort_unstable();
        ball.retain(|v| *v != [0; 10]);
        let mut atoms = ball
            .into_iter()
            .enumerate()
            .map(|(i, v)| (i as i32 + 1, v))
            .collect::<Vec<_>>();
        if id == 7 {
            for sign in [-1, 1] {
                let mut v = [0; 10];
                v[9] = sign;
                atoms.push((1000 * sign, v))
            }
        }
        let mut pairs = BTreeMap::new();
        let mut triples = HashMap::new();
        for (i, &(a, x)) in atoms.iter().enumerate() {
            for (j, &(b, y)) in atoms[..=i].iter().enumerate() {
                let v = plus(&x, &y);
                if v > [0; 10] {
                    pairs.entry(v).or_insert([a, b]);
                }
                for &(c, z) in &atoms[..=j] {
                    triples.entry(plus(&v, &z)).or_insert([a, b, c]);
                }
            }
        }
        let mut cols = vec![];
        let mut hist = BTreeMap::new();
        let mut probes = 0usize;
        for (v, pair) in pairs {
            let h = lat.height(&v);
            let mut hits = vec![];
            for (i, t) in targets.iter().enumerate() {
                if t.ties.iter().any(|w| {
                    probes += 1;
                    triples.contains_key(&minus(w, &v)) || {
                        probes += 1;
                        triples.contains_key(&plus(w, &v))
                    }
                }) {
                    hits.push(i)
                }
            }
            let slot = hist.entry(h).or_insert((0, 0, 0));
            slot.0 += 1;
            if !hits.is_empty() {
                slot.1 += 1;
                slot.2 += hits.len();
                cols.push(Candidate { v, h, pair, hits })
            }
        }
        println!(
            "POOL {id} probes={probes} atoms={} triples={} targets={} ties={} by_height={hist:?}",
            atoms.len(),
            triples.len(),
            targets.len(),
            targets.iter().map(|t| t.ties.len()).sum::<usize>()
        );
        cols.sort_by_key(|c| (c.h, c.v));
        Self {
            atoms,
            triples,
            cols,
        }
    }
}
pub(in crate::k3::panel) fn run(
    id: usize,
    m: &Model,
    rank: usize,
    d: i128,
    old: &str,
    folder: &str,
) {
    let g = Geometry::new(m);
    let e = Extra::new(m, &g, id);
    let lat = Lattice::certify(rank, d, e.as_ref());
    assert!(lat.outside.is_none());
    let targets = recover(id, &g, e.as_ref(), &lat, rank, old);
    let pool = Pool::new(id, &lat, &targets);
    let (best, used) = cover::analyze(&pool, targets.len(), id, folder);
    emit::write(
        &g,
        e.as_ref(),
        &lat,
        id,
        folder,
        &pool,
        &targets,
        (&best, &used),
    );
    let mut out = String::new();
    for (i, c) in pool.cols.iter().enumerate() {
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}",
            i + 1,
            c.h,
            list(&c.v),
            list(&c.pair),
            list(&c.hits)
        )
        .unwrap();
    }
    std::fs::write(format!("{folder}/pool-{id}.tsv"), out).unwrap();
}
