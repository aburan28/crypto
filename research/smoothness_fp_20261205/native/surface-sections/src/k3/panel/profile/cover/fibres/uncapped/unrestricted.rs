//! Evaluate unrestricted lookup words and reconstruct every added section.
use super::*;
fn ints(s: &str) -> Vec<i32> {
    s.split(',').map(|i| i.parse().unwrap()).collect()
}

pub(in crate::k3::panel) fn run(
    id: usize,
    m: &Model,
    rank: usize,
    d: i128,
    records: &str,
    output: &str,
) {
    let g = Geometry::new(m);
    let extra = Extra::new(m, &g, id);
    let e = extra.as_ref();
    let lat = Lattice::certify(rank, d, e);
    assert!(lat.outside.is_none());
    let mut atoms = lat.through(4);
    atoms.sort_unstable();
    atoms.retain(|x| *x != [0; 10]);
    assert_eq!(atoms.len(), 272);
    let mut letters = atoms
        .into_iter()
        .enumerate()
        .map(|(i, x)| (i as i32 + 1, x))
        .collect::<BTreeMap<_, _>>();
    if id == 7 {
        for j in [-1, 1] {
            let mut s = [0; 10];
            s[9] = j;
            letters.insert(1000 * j, s);
        }
    }
    let mut polys = BTreeMap::new();
    let mut data = String::from("slot\tX\tY\tZ\n");
    let mut samples = 0;
    let gens = std::fs::read_to_string(format!("{records}/gens-{id}.tsv")).unwrap();
    for line in gens.lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        let slot = r[0].parse::<i32>().unwrap();
        let h = r[1].parse().unwrap();
        let pair = ints(r[2]);
        assert_eq!(pair.len(), 2);
        assert!(pair.iter().all(|x| x.abs() <= 1000));
        let v = plus(&letters[&pair[0]], &letters[&pair[1]]);
        assert_eq!(list(&v), r[3]);
        assert_eq!(lat.height(&v), h);
        let req = sections::Request {
            s: 0,
            q: label_at(&g, e, &v, 0),
            v,
            h,
            length: 2,
            extremal: false,
        };
        let p = sections::polynomial(&g, e, &req);
        samples += 2 * h + 3;
        writeln!(
            data,
            "{slot}\t{}\t{}\t{}",
            list(&p[0]),
            list(&p[1]),
            list(&p[2])
        )
        .unwrap();
        assert!(polys.insert(slot, p).is_none());
        letters.insert(slot, v);
        letters.insert(-slot, v.map(|x| -x));
    }
    std::fs::write(format!("{output}/sections-{id}.tsv"), data).unwrap();
    let mut total = 0;
    let mut adds = 0;
    let lookup = std::fs::read_to_string(format!("{records}/lookup-{id}.tsv")).unwrap();
    for line in lookup.lines().skip(1) {
        let row = line.split('\t').collect::<Vec<_>>();
        let s = row[0].parse().unwrap();
        let q = Pt {
            x: row[1].parse().unwrap(),
            y: row[2].parse().unwrap(),
            inf: false,
        };
        let c = evaluate::curve(&g, s);
        let word = ints(row[5]);
        assert!((1..=4).contains(&word.len()));
        let mut v = [0; 10];
        let mut values = vec![];
        for j in word {
            let x = letters[&j];
            v = plus(&v, &x);
            let mut a = label_at(&g, e, &x, s);
            if j.abs() > 1000 {
                let mut b = evaluate::point(c.f, &polys[&j.abs()], s);
                if j < 0 {
                    b = c.neg(b)
                }
                assert_eq!(a, b);
                a = b;
            }
            values.push(a);
        }
        assert_eq!(lat.height(&v).to_string(), row[3]);
        for inverse in [false, true] {
            if inverse && q.y == 0 {
                assert_eq!(q, c.neg(q));
                continue;
            }
            let target = if inverse { c.neg(q) } else { q };
            let signed = if inverse { v.map(|x| -x) } else { v };
            let actual = values
                .iter()
                .map(|&x| if inverse { c.neg(x) } else { x })
                .reduce(|x, y| c.add(x, y))
                .unwrap();
            assert_eq!(actual, target);
            assert_eq!(label_at(&g, e, &signed, s), target);
            adds += values.len() - 1;
            total += 1;
        }
    }
    assert_eq!(
        total,
        match id {
            4 => 1614,
            5 => 0,
            7 => 2,
            8 => 116,
            _ => unreachable!(),
        }
    );
    println!(
        "UNRESTRICTED id={id} generators={} samples={samples} points={total} adds={adds}",
        polys.len()
    );
}
