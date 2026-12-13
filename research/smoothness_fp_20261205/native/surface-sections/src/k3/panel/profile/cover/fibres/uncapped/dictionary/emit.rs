//! Compact all-tie input, signed lookup records and primitive generators.
use super::*;

fn encode(v: &Label) -> String {
    v.iter()
        .map(|x| char::from_digit(u32::try_from(*x + 18).unwrap(), 36).unwrap())
        .collect()
}

fn find(pool: &Pool, t: &Target, i: usize) -> Option<(i32, [i32; 3], usize)> {
    let c = &pool.cols[i];
    for (k, v) in t.ties.iter().enumerate() {
        for sign in [1, -1] {
            let d = c.v.map(|x| x * sign);
            if let Some(&triple) = pool.triples.get(&minus(v, &d)) {
                return Some((sign * (i + 1) as i32, triple, k));
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
pub(super) fn write(
    g: &Geometry,
    e: Option<&Extra>,
    lat: &Lattice,
    id: usize,
    folder: &str,
    pool: &Pool,
    targets: &[Target],
    choices: (&[usize], &[usize]),
) {
    let (best, used) = choices;
    let mut data = String::from("id\tmain\theight\tpair\tlabel\tX\tY\tZ\n");
    let mut polys = BTreeMap::new();
    let factors: HashMap<_, _> = pool.atoms.iter().copied().collect();
    let mut samples = 0;
    let mut atoms = String::new();
    for &(j, v) in &pool.atoms {
        if j.abs() != 1000 {
            writeln!(atoms, "{}", list(&v)).unwrap()
        }
    }
    let path = format!("{folder}/atoms.tsv");
    if id == 4 {
        std::fs::write(&path, &atoms).unwrap()
    }
    assert_eq!(std::fs::read_to_string(path).unwrap(), atoms);
    for &i in used {
        let c = &pool.cols[i];
        assert_eq!(c.v, plus(&factors[&c.pair[0]], &factors[&c.pair[1]]));
        let r = sections::Request {
            s: 0,
            q: label_at(g, e, &c.v, 0),
            h: c.h,
            v: c.v,
            length: 2,
            extremal: false,
        };
        let p = sections::polynomial(g, e, &r);
        samples += 2 * c.h + 3;
        writeln!(
            data,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            i + 1,
            u8::from(best.contains(&i)),
            c.h,
            list(&c.pair),
            list(&c.v),
            list(&p[0]),
            list(&p[1]),
            list(&p[2])
        )
        .unwrap();
        polys.insert(i, p);
    }
    let mut ties = String::from("s\tx\ty\theight\tlabels\n");
    let mut lookup = String::from("s\tx\ty\tnew\ttriple\ttie\n");
    let (mut baseline, mut same, mut count, mut trials) = (0, 0, 0, 0);
    let mut loads = BTreeMap::new();
    for t in targets {
        let c = evaluate::curve(g, t.s);
        let mult = if t.q.y == 0 { 1 } else { 2 };
        count += mult;
        let displayed = t.old.iter().fold([0; 10], |v, i| plus(&v, &factors[i]));
        assert!(t.ties.contains(&displayed));
        let mut old_pairs = HashSet::new();
        for (i, a) in t.old.iter().enumerate() {
            for b in &t.old[..i] {
                old_pairs.insert(canonical(plus(&factors[a], &factors[b])));
            }
        }
        if best.iter().any(|&i| old_pairs.contains(&pool.cols[i].v)) {
            baseline += mult
        }
        if best.iter().any(|&i| {
            let v = pool.cols[i].v;
            pool.triples.contains_key(&minus(&displayed, &v))
                || pool.triples.contains_key(&plus(&displayed, &v))
        }) {
            same += mult
        }
        let (j, triple, k) = best
            .iter()
            .find_map(|&i| {
                trials += 1;
                find(pool, t, i)
            })
            .unwrap();
        let i = j.unsigned_abs() as usize - 1;
        *loads.entry(i + 1).or_insert(0) += mult;
        let mut v = pool.cols[i].v.map(|x| x * j.signum());
        let mut q = evaluate::point(c.f, &polys[&i], t.s);
        if j < 0 {
            q = c.neg(q)
        }
        for atom in triple {
            v = plus(&v, &factors[&atom]);
            q = c.add(q, label_at(g, e, &factors[&atom], t.s));
        }
        assert_eq!(v, t.ties[k]);
        assert_eq!(lat.height(&v), t.h);
        assert_eq!(q, t.q);
        assert_eq!(label_at(g, e, &v, t.s), q);
        if mult == 2 {
            assert_eq!(label_at(g, e, &v.map(|x| -x), t.s), c.neg(q));
            assert_ne!(q, c.neg(q));
        } else {
            assert_eq!(q, c.neg(q))
        }
        let encoded = t.ties.iter().map(encode).collect::<String>();
        writeln!(ties, "{}\t{}\t{}\t{encoded}", t.s, coords(t.q), t.h).unwrap();
        writeln!(
            lookup,
            "{}\t{}\t{j}\t{}\t{k}",
            t.s,
            coords(t.q),
            list(&triple)
        )
        .unwrap();
    }
    assert_eq!(
        count,
        match id {
            4 => 1614,
            5 => 0,
            7 => 2,
            8 => 116,
            _ => unreachable!(),
        }
    );
    println!("REPLAY {id} points={count} displayed_pair={baseline} displayed_label={same} selected={loads:?} trials={trials} generator_bytes={} lookup_bytes={} samples={samples} replay_add={}",data.len(),lookup.len(),3*targets.len());
    for (name, text) in [("generators", data), ("ties", ties), ("lookup", lookup)] {
        std::fs::write(format!("{folder}/{name}-{id}.tsv"), text).unwrap()
    }
}
