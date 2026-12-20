//! Rational base census. Label costs are computed before specialization.
use super::*;
mod evaluate;
mod report;
mod scan;
mod verify;
pub(in crate::k3::panel) mod uncapped;

const CAP: i32 = 18;
struct Entry {
    v: Label,
    h: u8,
    extra: u8,
    word: Vec<i32>,
}

fn integral(v: &Label) -> Label {
    let mut a = *v;
    for i in 0..7 {
        let k = v[i] - if i == 0 { -2 * v[7] } else { v[7] };
        assert_eq!(k % 3, 0);
        a[i] = k / 3;
    }
    a
}

fn classify(id: usize, lat: &Lattice, folder: &str) -> (Vec<Label>, Vec<Entry>) {
    let mut ball = lat.through(CAP);
    ball.sort_unstable_by_key(|v| (lat.height(v), *v));
    let atoms: Vec<_> = ball
        .iter()
        .copied()
        .filter(|v| lat.height(v) == 4)
        .collect();
    let mut words = words::Words::new(lat, &atoms);
    let mut hist = BTreeMap::new();
    let mut entries = vec![];
    let mut output = String::from("id\theight\tlabel\tbasis\textra\tword\n");
    for v in ball.iter().copied().filter(|v| *v >= [0; 10]) {
        let h = lat.height(&v) as u8;
        let (extra, word) = words.shortest(v);
        *hist.entry((h, extra, word.len())).or_insert(0) += if h == 0 { 1 } else { 2 };
        writeln!(
            output,
            "{}\t{h}\t{}\t{}\t{extra}\t{}",
            entries.len() + 1,
            list(&v),
            list(&integral(&v)),
            list(&word)
        )
        .unwrap();
        entries.push(Entry {
            v,
            h,
            extra: extra as u8,
            word,
        });
    }
    assert_eq!(2 * entries.len() - 1, ball.len());
    for ((h, j, l), n) in hist {
        println!("LABEL {id} height={h} signed_extra_count={j} length={l} labels={n}");
    }
    std::fs::write(format!("{folder}/labels-{id}.tsv"), output).unwrap();
    std::fs::write(
        format!("{folder}/atoms-{id}.tsv"),
        atoms.iter().map(|v| list(v) + "\n").collect::<String>(),
    )
    .unwrap();
    verify::lengths(id, &atoms, &entries);
    (atoms, entries)
}

pub(in crate::k3::panel) fn run(
    id: usize,
    m: &Model,
    rank: usize,
    d: i128,
    folder: &str,
    labels_only: bool,
) {
    let g = Geometry::new(m);
    let e = Extra::new(m, &g, id);
    let lat = Lattice::certify(rank, d, e.as_ref());
    let (atoms, entries) = classify(id, &lat, folder);
    if !labels_only {
        report::census(id, &g, e.as_ref(), &atoms, &entries, folder);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_four_factor_minimum() {
        let m = Model::new(FIXTURES.lines().nth(1).unwrap());
        let g = Geometry::new(&m);
        let e = Extra::new(&m, &g, 2);
        let lat = Lattice::certify(11, 74176, e.as_ref());
        let labels = lat.through(12);
        let atoms = labels
            .iter()
            .copied()
            .filter(|v| lat.height(v) == 4)
            .collect::<Vec<_>>();
        let q = Pt {
            x: 124,
            y: 988,
            inf: false,
        };
        let mut words = words::Words::new(&lat, &atoms);
        let costs = labels
            .iter()
            .filter(|v| label_at(&g, e.as_ref(), v, 1) == q)
            .map(|v| (lat.height(v), words.shortest(*v).1.len()))
            .collect::<Vec<_>>();
        assert_eq!(costs.iter().min(), Some(&(12, 4)));
        assert_eq!(g.short.fibre(1).count_points(), 2128);
    }

    #[test]
    fn addition_and_singletons() {
        let m = Model::new(FIXTURES.lines().next().unwrap());
        let g = Geometry::new(&m);
        let plan = evaluate::Plan::new(&g, None, &[], &[]);
        let (mut torsion, mut triples) = (0, 0);
        for s in [0, 181, 788, 1021] {
            let c = evaluate::curve(&g, s);
            let (b, branch) = evaluate::basis(&g, None, c, s);
            assert_eq!(branch, matches!(s, 181 | 788));
            let mut order = 1;
            for x in 0..c.f.p {
                if let Some(y) = plan.roots[c.rhs(x) as usize] {
                    let q = Pt { x, y, inf: false };
                    order += if y == 0 {
                        torsion += 1;
                        1
                    } else {
                        2
                    };
                    for v in [q, c.neg(q), INF, b[0], b[8]] {
                        assert_eq!(plan.add(c, q, v), c.add(q, v));
                    }
                }
            }
            assert_eq!(order, c.count_points());
            triples += usize::from(order % 3 == 0);
        }
        assert!(torsion > 0 && triples > 0);
    }
}
