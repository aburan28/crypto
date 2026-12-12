use super::*;
pub(super) fn check(
    id: usize,
    g: &Geometry,
    e: Option<&Extra>,
    lat: &Lattice,
    a: &[Letter],
    jobs: &[(&Point, Cert)],
    out: &str,
) {
    let by_id = a.iter().map(|x| (x.id, x)).collect::<BTreeMap<_, _>>();
    let mut used = std::collections::BTreeSet::new();
    for (t, w) in jobs {
        let x = by_id[&w[2]];
        let y = by_id[&w[3]];
        assert!(t.ties.contains(&plus(&x.v, &y.v)));
        for &j in &w[2..] {
            if j != 0 {
                used.insert(j.abs());
            }
        }
    }
    let mut catalog = String::from("id\tcap\theight\tparts\tlabel\tX\tY\tZ\n");
    let mut data = BTreeMap::new();
    let mut samples = 0;
    for j in used {
        let x = by_id[&j];
        let v = x.v;
        let h = lat.height(&v);
        let length = if j >= FIRST {
            3
        } else if x.cap > 0 {
            2
        } else {
            1
        };
        if length > 1 {
            assert_eq!(plus(&by_id[&x.pair[0]].v, &by_id[&x.pair[1]].v), v)
        }
        let r = sections::Request {
            s: 0,
            q: label_at(g, e, &v, 0),
            h,
            length,
            v,
            extremal: false,
        };
        let p = sections::polynomial(g, e, &r);
        samples += 2 * h + 3;
        writeln!(
            catalog,
            "{j}\t{}\t{h}\t{}\t{}\t{}\t{}\t{}",
            x.cap,
            list(&x.pair),
            list(&v),
            list(&p[0]),
            list(&p[1]),
            list(&p[2])
        )
        .unwrap();
        data.insert(j, p);
    }
    let mut checks = 0;
    for (t, w) in jobs {
        let c = evaluate::curve(g, t.s);
        let [u, v] = [w[2], w[3]].map(|j| {
            if j == 0 {
                return INF;
            }
            let q = evaluate::point(c.f, &data[&j.abs()], t.s);
            let r = if j < 0 { c.neg(q) } else { q };
            assert_eq!(label_at(g, e, &by_id[&j].v, t.s), r);
            r
        });
        assert_eq!(c.add(u, v), t.q);
        if weight(t.q) == 2 {
            assert_eq!(c.add(c.neg(u), c.neg(v)), c.neg(t.q))
        }
        checks += weight(t.q);
    }
    std::fs::write(format!("{out}/catalog-{id}.tsv"), catalog).unwrap();
    println!(
        "WITNESS id={id} slots={} samples={samples} jobs={} signed_checks={checks}",
        data.len(),
        jobs.len()
    );
}
