//! Merge the <=18 shell records with the uncapped residuals, per fibre.
use super::*;
use std::io::{Seek, SeekFrom};
struct Need {
    q: Pt,
    h: i32,
    len: usize,
    n: Option<usize>,
    v: Label,
}
pub(super) fn label(s: &str) -> Label {
    s.split(',')
        .map(|x| x.parse().unwrap())
        .collect::<Vec<i32>>()
        .try_into()
        .unwrap()
}
fn patches(id: usize, old: &str) -> BTreeMap<u64, Vec<Need>> {
    let mut map = BTreeMap::<u64, Vec<Need>>::new();
    let data = std::fs::read_to_string(format!("{old}/new-{id}.tsv")).unwrap();
    for line in data.lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        let len = r[5].parse().unwrap();
        if len <= 3 {
            continue;
        }
        let q = Pt {
            x: r[1].parse().unwrap(),
            y: r[2].parse().unwrap(),
            inf: false,
        };
        map.entry(r[0].parse().unwrap()).or_default().push(Need {
            q,
            h: r[3].parse().unwrap(),
            n: Some(r[4].parse().unwrap()),
            len,
            v: label(r[6]),
        });
    }
    map
}
pub(super) fn recover(
    id: usize,
    g: &Geometry,
    e: Option<&Extra>,
    lat: &Lattice,
    rank: usize,
    old: &str,
) -> Vec<(u64, Vec<Item>)> {
    let base = format!("{old}/base");
    let rows = std::fs::read_to_string(format!("{old}/fibres-{id}.tsv")).unwrap();
    let names = std::fs::read_to_string(format!("{base}/labels-{id}.tsv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|s| label(s.split('\t').nth(2).unwrap()))
        .collect::<Vec<_>>();
    let mut file = std::fs::File::open(format!("{base}/points-{id}.bin")).unwrap();
    let mut patches = patches(id, old);
    let gram = gram(lat, rank);
    let plan = evaluate::Plan::new(g, e, &[], &[]);
    let mut table = length::Table::new(lat, id, &base);
    let mut audit = check::Pairs::new(lat);
    let mut groups = vec![];
    let (mut lower, mut singles, mut infinity, mut ties, mut nodes, mut adds) = (0, 0, 0, 0, 0, 0);
    let mut all = [0usize; 6];
    let mut offset = 0;
    for (s, line) in rows.lines().skip(1).enumerate() {
        let s = s as u64;
        let r = line.split('\t').collect::<Vec<_>>();
        assert_eq!(s.to_string(), r[0]);
        if r[1] == "singular" {
            continue;
        }
        let bytes = 16 * r[2].parse::<usize>().unwrap();
        let start = offset;
        offset += bytes as u64;
        let hist = parse_list(r[7]);
        assert!(hist.len() <= 6);
        for (i, n) in hist.iter().enumerate() {
            all[i] += n
        }
        let count = |i| hist.get(i).copied().unwrap_or(0usize);
        let mut needs = patches.remove(&s).unwrap_or_default();
        let c = evaluate::curve(g, s);
        let weight = |q: Pt| if q.y == 0 { 1usize } else { 2 };
        let upper = needs.iter().map(|n| weight(n.q)).sum::<usize>();
        if count(4) + count(5) > upper {
            file.seek(SeekFrom::Start(start)).unwrap();
            let mut data = vec![0; bytes];
            file.read_exact(&mut data).unwrap();
            for row in data.as_chunks::<16>().0 {
                if row[6] > 18 || row[7] <= 3 {
                    continue;
                }
                let q = parse(row);
                assert!(!q.inf);
                if q.y > c.f.p / 2 {
                    continue;
                }
                assert_eq!(u16::from_le_bytes([row[0], row[1]]) as u64, s);
                let j = i32::from_le_bytes(row[8..12].try_into().unwrap());
                let v = names[j.unsigned_abs() as usize - 1].map(|x| x * j.signum());
                lower += weight(q);
                needs.push(Need {
                    q,
                    h: row[6] as i32,
                    len: row[7] as usize,
                    n: None,
                    v,
                });
            }
        }
        for i in [4, 5] {
            assert_eq!(
                needs
                    .iter()
                    .filter(|n| n.len == i)
                    .map(|n| weight(n.q))
                    .sum::<usize>(),
                count(i)
            )
        }
        if needs.is_empty() {
            continue;
        }
        needs.sort_by_key(|n| n.q.x);
        assert!(needs.windows(2).all(|w| w[0].q.x < w[1].q.x));
        let (pts, _) = evaluate::basis(g, e, c, s);
        let k = kernel::build(rank, pts, &plan, c, &gram);
        adds += k.ops;
        assert_eq!(k.size.to_string(), r[3]);
        let form = coset::Form::new(&k.basis, rank, &gram, k.size);
        let mut items = vec![];
        for n in needs {
            let q = n.q;
            assert!(q.y <= c.f.p / 2);
            singles += usize::from(q.y == 0);
            if s == c.f.p {
                infinity += weight(q)
            }
            let ans = coset::solve(&form, &k.basis, &k.lifts[index(q, c.f.p)], &gram);
            assert_eq!(ans.h, n.h as i64);
            assert!(ans.labels.contains(&n.v));
            if let Some(t) = n.n {
                assert_eq!(ans.labels.len(), t)
            }
            ties += ans.labels.len();
            nodes += ans.nodes;
            for v in &ans.labels {
                assert_eq!(lat.height(v), n.h);
                assert_eq!(evaluate_label(c, pts, v), q)
            }
            let item = Item::choose(q, ans, &mut table, &mut audit);
            assert_eq!(item.best.word.len(), n.len);
            items.push(item)
        }
        groups.push((s, items));
    }
    assert_eq!(offset, file.metadata().unwrap().len());
    assert!(patches.is_empty());
    println!("RECOVER id={id} lengths={all:?} fibres={} lower={lower} singletons={singles} infinity={infinity} ties={ties} nodes={nodes} setup={adds}",groups.len());
    // Every retained fibre gets an independent sweep from height zero.
    check::ambient(id, g, e, lat, &groups, 0);
    groups
}
