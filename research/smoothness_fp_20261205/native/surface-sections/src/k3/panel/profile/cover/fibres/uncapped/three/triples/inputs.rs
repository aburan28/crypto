use super::*;
pub(super) fn load(
    id: usize,
    g: &Geometry,
    e: Option<&Extra>,
    lat: &Lattice,
    rank: usize,
    old: &str,
    mut take: impl FnMut(&[u8; 16]) -> bool,
) -> Vec<Point> {
    let gram = gram(lat, rank);
    let plan = evaluate::Plan::new(g, e, &[], &[]);
    let upper = std::fs::read(format!("{old}/upper-{id}.bin")).unwrap();
    assert_eq!(upper.len() % 10, 0);
    let mut high = upper.as_chunks::<10>().0.iter();
    let data = std::fs::read(format!("{old}/lookup-{id}.bin")).unwrap();
    assert_eq!(data.len() % 16, 0);
    let mut low = BTreeMap::new();
    let mut points = vec![];
    for row in data.as_chunks::<16>().0 {
        let u = |i| u64::from(u16::from_le_bytes([row[i], row[i + 1]]));
        let n = u(10) as usize;
        let h = i32::from(row[6]);
        let mut ties = vec![];
        let selected = take(row);
        if h > 18 {
            for _ in 0..n {
                let v = high.next().unwrap();
                if selected {
                    ties.push(v.map(|x| i32::from(x as i8)))
                }
            }
        }
        if !selected {
            continue;
        }
        let s = u(0);
        let q = Pt {
            x: u(2),
            y: u(4),
            inf: false,
        };
        if h <= 18 {
            low.entry(s)
                .or_insert_with(Vec::new)
                .push((points.len(), n))
        }
        points.push(Point {
            s,
            q,
            h,
            len: row[7],
            prior: row[8],
            ties,
        });
    }
    assert!(high.next().is_none());
    for (s, rows) in low {
        let c = evaluate::curve(g, s);
        let (basis, _) = evaluate::basis(g, e, c, s);
        let k = kernel::build(rank, basis, &plan, c, &gram);
        let form = coset::Form::new(&k.basis, rank, &gram, k.size);
        for (i, n) in rows {
            let t = &mut points[i];
            let a = coset::solve(&form, &k.basis, &k.lifts[index(t.q, c.f.p)], &gram);
            assert_eq!(a.h, i64::from(t.h));
            assert_eq!(a.labels.len(), n);
            t.ties = a.labels;
        }
    }
    for t in &mut points {
        assert!(!t.ties.is_empty());
        t.ties.sort_unstable();
        assert!(t.ties.windows(2).all(|w| w[0] < w[1]));
        assert_eq!(t.len == 5, t.prior == 255);
        for v in &t.ties {
            assert_eq!(lat.height(v), t.h);
            assert_eq!(label_at(g, e, v, t.s), t.q);
        }
    }
    points
}
