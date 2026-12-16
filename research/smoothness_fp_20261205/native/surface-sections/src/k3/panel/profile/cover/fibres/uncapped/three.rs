//! Three letters in the full capped pair alphabet.
use super::*;
mod emit;
mod recover;
mod split;
pub(in crate::k3::panel) mod two;
pub(in crate::k3::panel) mod triples;

fn weight(q: Pt) -> usize {
    if q.y == 0 {
        1
    } else {
        2
    }
}
struct Letter {
    id: i32,
    v: Label,
    cap: i32,
    pair: [i32; 2],
}
fn alphabet(lat: &Lattice, id: usize) -> Vec<Letter> {
    let mut atoms = lat.through(4);
    atoms.retain(|v| *v != [0; 10]);
    atoms.sort_unstable();
    let mut a = atoms
        .into_iter()
        .enumerate()
        .map(|(i, v)| (i as i32 + 1, v))
        .collect::<Vec<_>>();
    if id == 7 {
        for s in [1, -1] {
            let mut v = [0; 10];
            v[9] = s;
            a.push((1000 * s, v))
        }
    }
    let mut letters = vec![Letter {
        id: 0,
        v: [0; 10],
        cap: 0,
        pair: [0; 2],
    }];
    let mut seen = HashSet::from([[0; 10]]);
    for &(j, v) in &a {
        assert!(seen.insert(v));
        letters.push(Letter {
            id: j,
            v,
            cap: 0,
            pair: [0; 2],
        })
    }
    let mut p = BTreeMap::new();
    for (i, &(j, x)) in a.iter().enumerate() {
        for &(k, y) in &a[..=i] {
            let z = plus(&x, &y);
            if z > [0; 10] && !seen.contains(&z) {
                p.entry((lat.height(&z), z)).or_insert([j, k]);
            }
        }
    }
    for (i, ((cap, v), pair)) in p.into_iter().enumerate() {
        assert!(cap > 4);
        for s in [1, -1] {
            letters.push(Letter {
                id: s * (1001 + i as i32),
                v: v.map(|x| s * x),
                cap,
                pair,
            })
        }
    }
    letters
}
pub(in crate::k3::panel) fn run(id: usize, m: &Model, rank: usize, d: i128, old: &str, out: &str) {
    let g = Geometry::new(m);
    let extra = Extra::new(m, &g, id);
    let e = extra.as_ref();
    let lat = Lattice::certify(rank, d, e);
    assert!(lat.outside.is_none());
    let groups = recover::recover(id, &g, e, &lat, rank, old);
    let letters = alphabet(&lat, id);
    let (solutions, cap) = split::solve(id, &letters, &groups, out);
    emit::write(
        id,
        &g,
        e,
        &lat,
        &letters[..letters.partition_point(|x| x.cap <= cap)],
        &groups,
        &solutions,
        out,
    );
}
