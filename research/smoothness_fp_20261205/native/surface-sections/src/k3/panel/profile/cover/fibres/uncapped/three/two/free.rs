//! Two-letter frontiers from the complete pair-only census.
use super::*;
mod price;
mod witness;
const P: [u8; 8] = [0, 6, 8, 10, 12, 14, 16, 32];
type Row = [u8; 16];
fn u(r: &Row, i: usize) -> u64 {
    u16::from_le_bytes([r[i], r[i + 1]]) as u64
}
fn point(r: &Row) -> Pt {
    Pt {
        x: u(r, 2),
        y: u(r, 4),
        inf: false,
    }
}
fn frontier(mut r: price::Rates, b: &Row) -> Vec<(u8, Pair)> {
    if b[8] != NEVER {
        r.ways[P.binary_search(&b[8]).unwrap()] = Pair {
            cap: 0,
            word: [12, 14].map(|j| u(b, j) as i16 as i32),
        };
    }
    let mut best = NEVER;
    let mut out = Vec::with_capacity(3);
    for (p, w) in P.into_iter().zip(r.ways) {
        if w.cap < best {
            out.push((p, w));
            best = w.cap;
        }
    }
    assert!(!out.is_empty());
    out
}
pub(in crate::k3::panel) fn run(id: usize, m: &Model, rank: usize, d: i128, old: &str, out: &str) {
    let g = Geometry::new(m);
    let extra = Extra::new(m, &g, id);
    let e = extra.as_ref();
    let lat = Lattice::certify(rank, d, e);
    assert!(lat.outside.is_none());
    let letters = triples::pool(&lat, id);
    let mut index = price::Index::new(&letters);
    let mut entries = lat
        .through(18)
        .into_iter()
        .filter(|v| *v > [0; 10])
        .map(|v| Entry {
            h: lat.height(&v) as u8,
            v,
            extra: 0,
            word: vec![],
        })
        .collect::<Vec<_>>();
    entries.sort_unstable_by_key(|e| (e.h, e.v));
    let sweep = Sweep {
        entries: &entries,
        plan: evaluate::Plan::new(&g, e, &[], &entries),
        prices: vec![],
    };
    let raw = |name: &str| std::fs::read(format!("{old}/{name}-{id}.bin")).unwrap();
    let bin = raw("lookup");
    let hi = raw("upper");
    assert_eq!(hi.len() % 10 + bin.len() % 16, 0);
    let mut high = hi.as_chunks::<10>().0.iter();
    let rows = bin.as_chunks::<16>().0;
    let mut used = HashSet::new();
    let mut export = Vec::new();
    let mut examples = BTreeMap::new();
    let mut joint = BTreeMap::new();
    let mut count = 0;
    let mut adds = 0;
    for group in rows.chunk_by(|a, b| u(a, 0) == u(b, 0)) {
        let s = u(&group[0], 0);
        let c = evaluate::curve(&g, s);
        assert!(!c.is_singular());
        let (pts, _) = evaluate::basis(&g, e, c, s);
        let targets = group
            .iter()
            .filter(|b| b[6] <= 18)
            .map(|b| Target {
                q: point(b),
                h: b[6],
                len: b[7],
                v: [0; 10],
                n: None,
            })
            .collect::<Vec<_>>();
        let (hits, n) = sweep.fibre(c, pts, &targets);
        adds += n;
        let mut low = hits.iter();
        let mut labels = vec![];
        for b in group {
            let q = point(b);
            labels.clear();
            if b[6] <= 18 {
                for &i in low.next().unwrap() {
                    labels.push(orient(entries[position(i)].v, i));
                }
            } else {
                for _ in 0..u(b, 10) {
                    let v = high.next().unwrap().map(|x| i32::from(x as i8));
                    assert_eq!(lat.height(&v), i32::from(b[6]));
                    assert_eq!(label_at(&g, e, &v, s), q);
                    assert!(!labels.contains(&v));
                    labels.push(v);
                }
            }
            assert!(!labels.is_empty());
            assert_eq!(labels.len(), u(b, 10) as usize);
            count += labels.len();
            let mut r = price::Rates::new();
            for v in &labels {
                index.add(v, &mut r);
            }
            let f = frontier(r, b);
            export.extend([r.one, f.len() as u8]);
            for (p, w) in &f {
                export.extend([*p, w.cap]);
                for j in w.word {
                    if j != 0 {
                        used.insert(j.abs());
                    }
                    export.extend(j.to_le_bytes());
                }
            }
            let mut t = NEVER;
            let mut steps = f.iter().peekable();
            let rates = P.map(|p| {
                if steps.peek().is_some_and(|(k, _)| *k == p) {
                    t = steps.next().unwrap().1.cap;
                }
                t
            });
            *joint.entry((b[7], r.one, rates)).or_insert(0usize) += weight(q);
            let key = (
                b[7],
                rates[0],
                if q.y == 0 {
                    "fixed"
                } else if s == c.f.p {
                    "infinity"
                } else {
                    "ordinary"
                },
            );
            examples.entry(key).or_insert_with(|| {
                let ties = labels.iter().map(|v| list(v)).collect::<Vec<_>>().join(";");
                let words = f
                    .iter()
                    .map(|(p, w)| format!("{p},{},{}", w.cap, list(&w.word)))
                    .collect::<Vec<_>>()
                    .join(";");
                format!(
                    "{s}\t{}\t{}\t{}\t{}\t{}\t{}\t{words}\t{ties}",
                    q.x, q.y, b[6], b[7], b[8], r.one
                )
            });
        }
        assert!(low.next().is_none());
    }
    assert!(high.next().is_none());
    let mut text = String::from("old\tone\tT0\tT6\tT8\tT10\tT12\tT14\tT16\tT32\tpoints\n");
    for ((l, a, r), n) in joint {
        writeln!(
            text,
            "{l}\t{a}\t{}\t{n}",
            r.map(|v| v.to_string()).join("\t")
        )
        .unwrap();
    }
    std::fs::write(format!("{out}/joint-{id}.tsv"), text).unwrap();
    let mut text = String::from("kind\ts\tx\ty\theight\told\tpair\tone\tfrontier\tlabels\n");
    for ((_, _, k), line) in examples {
        writeln!(text, "{k}\t{line}").unwrap();
    }
    std::fs::write(format!("{out}/examples-{id}.tsv"), text).unwrap();
    std::fs::write(format!("{out}/front-{id}.bin"), &export).unwrap();
    println!(
        "FREE id={id} orbits={} ties={count} distinct={} adds={adds} probes={:?} bytes={}",
        rows.len(),
        index.count(),
        index.probes,
        export.len()
    );
    let selected = letters
        .into_iter()
        .filter(|x| used.contains(&x.id))
        .collect::<Vec<_>>();
    let (samples, parts) = emit::catalog(id, &g, e, &lat, &selected, out);
    let (checks, evals) = witness::check(&g, rows, &export, &parts);
    println!(
        "REPLAY id={id} slots={} samples={samples} checks={checks} evals={evals}",
        parts.len()
    );
}
