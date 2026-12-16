use super::*;
#[allow(clippy::too_many_arguments)]
pub(super) fn write(
    id: usize,
    g: &Geometry,
    e: Option<&Extra>,
    lat: &Lattice,
    letters: &[Letter],
    groups: &[(u64, Vec<Item>)],
    solutions: &[split::Solution],
    out: &str,
) {
    let (samples, data) = catalog(id, g, e, lat, letters, out);
    let mut ties = String::from("s\tx\ty\theight\told\tlabels\n");
    let mut lookup = String::from("s\tx\ty\theight\told\tcap\ttie\tword\n");
    let mut it = solutions.iter();
    let mut points = 0;
    let mut adds = 0;
    let mut used = HashSet::new();
    for (s, items) in groups {
        let c = evaluate::curve(g, *s);
        for item in items {
            let q = item.q;
            let prefix = format!("{s}\t{}\t{}\t{}", coords(q), item.h, item.best.word.len());
            let labels = item
                .ties
                .iter()
                .map(|v| list(v))
                .collect::<Vec<_>>()
                .join(";");
            writeln!(ties, "{prefix}\t{labels}").unwrap();
            let sol = it.next().unwrap();
            let word = sol.word.into_iter().filter(|&j| j != 0).collect::<Vec<_>>();
            writeln!(
                lookup,
                "{prefix}\t{}\t{}\t{}",
                sol.cap,
                sol.tie,
                list(&word)
            )
            .unwrap();
            let mut combined = [0; 10];
            let mut terms = vec![];
            for &j in &word {
                let (v, p) = &data[&j.abs()];
                used.insert(j.abs());
                let x = v.map(|a| a * j.signum());
                combined = plus(&combined, &x);
                let a = evaluate::point(c.f, p, *s);
                let value = if j < 0 { c.neg(a) } else { a };
                assert_eq!(value, label_at(g, e, &x, *s));
                terms.push(value);
            }
            assert_eq!(combined, item.ties[sol.tie]);
            assert_eq!(lat.height(&combined), item.h);
            for sign in 0..weight(q) {
                let signed = |u| if sign == 0 { u } else { c.neg(u) };
                let v = if sign == 0 {
                    combined
                } else {
                    combined.map(|x| -x)
                };
                let actual = terms
                    .iter()
                    .copied()
                    .map(signed)
                    .reduce(|x, y| c.add(x, y))
                    .unwrap();
                assert_eq!(actual, signed(q));
                assert_eq!(actual, label_at(g, e, &v, *s));
                points += 1;
                adds += terms.len() - 1;
            }
        }
    }
    assert!(it.next().is_none());
    for (name, text) in [("ties", ties), ("lookup", lookup)] {
        std::fs::write(format!("{out}/{name}-{id}.tsv"), text).unwrap()
    }
    println!(
        "REPLAY id={id} sections={} used={} samples={samples} points={points} adds={adds}",
        data.len(),
        used.len()
    );
}
type Catalog = BTreeMap<i32, (Label, Triple)>;
pub(super) fn catalog(
    id: usize,
    g: &Geometry,
    e: Option<&Extra>,
    lat: &Lattice,
    letters: &[Letter],
    out: &str,
) -> (i32, Catalog) {
    let mut catalog = String::from("id\tcap\theight\tpair\tlabel\tX\tY\tZ\n");
    let mut samples = 0;
    let mut data = BTreeMap::new();
    for a in letters.iter().filter(|a| a.id > 0) {
        let v = a.v;
        let h = lat.height(&v);
        let req = sections::Request {
            s: 0,
            q: label_at(g, e, &v, 0),
            v,
            h,
            length: if a.cap == 0 { 1 } else if a.id >= 10000 { 3 } else { 2 },
            extremal: false,
        };
        let p = sections::polynomial(g, e, &req);
        samples += 2 * h + 3;
        writeln!(
            catalog,
            "{}\t{}\t{h}\t{}\t{}\t{}\t{}\t{}",
            a.id,
            a.cap,
            list(&a.pair),
            list(&v),
            list(&p[0]),
            list(&p[1]),
            list(&p[2])
        )
        .unwrap();
        assert!(data.insert(a.id, (v, p)).is_none())
    }
    std::fs::write(format!("{out}/catalog-{id}.tsv"), catalog).unwrap();
    (samples, data)
}
