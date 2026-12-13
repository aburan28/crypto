//! All two-letter words on the residual orbits, before taking minimal supports.
use super::*;
use std::collections::BTreeSet;
pub(in crate::k3::panel) fn run(id: usize, m: &Model, rank: usize, d: i128, old: &str, out: &str) {
    let g = Geometry::new(m);
    let extra = Extra::new(m, &g, id);
    let e = extra.as_ref();
    let lat = Lattice::certify(rank, d, e);
    assert!(lat.outside.is_none());
    let a = pool(&lat, id);
    let front = std::fs::read(format!("{old}/front-{id}.bin")).unwrap();
    let mut data = front.as_slice();
    let points = inputs::load(id, &g, e, &lat, rank, &format!("{old}/triples/two"), |_| {
        assert!(data[1] >= 1 && data[2] == 0 && data[3] <= 16);
        let take = data[3] > 14;
        data = &data[2 + 10 * usize::from(data[1])..];
        take
    });
    assert!(data.is_empty());
    let mut pool = String::from("slot\tlabel\n");
    let mut top = vec![];
    let mut index = HashMap::new();
    for x in &a {
        if x.cap != 0 && (x.id.abs() < FIRST || x.cap > 16) {
            continue;
        }
        let key = pack(&x.v);
        assert!(index.insert(key, x).is_none());
        if x.cap == 16 {
            top.push((key, x.id));
            if x.id > 0 {
                writeln!(pool, "{}\t{}", x.id, list(&x.v)).unwrap();
            }
        }
    }
    std::fs::write(format!("{out}/pool-{id}.tsv"), pool).unwrap();
    let mut cases = String::from("s\tx\ty\th\told\tlabels\twords\n");
    let mut jobs = vec![];
    let mut signed = 0;
    let mut ties = 0;
    for t in &points {
        signed += weight(t.q);
        ties += t.ties.len();
        let mut words = BTreeSet::new();
        for v in &t.ties {
            let k = pack(v);
            for &(q, i) in &top {
                if let Some(y) = index.get(&(k - q)) {
                    words.insert([i.min(y.id), i.max(y.id)]);
                }
            }
        }
        assert!(!words.is_empty());
        let labels = t.ties.iter().map(|v| list(v)).collect::<Vec<_>>().join(";");
        let w = words.iter().map(|v| list(v)).collect::<Vec<_>>().join(";");
        writeln!(
            cases,
            "{}\t{}\t{}\t{}\t{}\t{labels}\t{w}",
            t.s, t.q.x, t.q.y, t.h, t.len
        )
        .unwrap();
        jobs.extend(words.into_iter().map(|[x, y]| (t, [0, 16, x, y])));
    }
    std::fs::write(format!("{out}/cases-{id}.tsv"), cases).unwrap();
    println!(
        "TOP id={id} signed={signed} orbits={} ties={ties} pool={} probes={} words={}",
        points.len(),
        top.len() / 2,
        ties * top.len(),
        jobs.len()
    );
    replay::check(id, &g, e, &lat, &a, &jobs, out);
}
