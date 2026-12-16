//! Adaptive certificates for specialization minima and covering heights.
use super::*;
mod audit;
pub(in crate::k3::panel) mod fibres;
mod join;
mod witness;
mod words;
type Minima = HashMap<Pt, (i32, Vec<Label>)>;
use std::collections::BTreeMap;

pub(in crate::k3::panel) fn run(id: usize, m: &Model, rank: usize, product: i128, folder: &str) {
    let g = Geometry::new(m);
    let extra = Extra::new(m, &g, id);
    let lat = Lattice::certify(rank, product, extra.as_ref());
    let order = m.fixture.order;
    let fibre = Fibre::new(&g, extra.as_ref(), order);
    let mut cap = 0;
    let mut answers = HashMap::<Pt, (i32, Vec<Label>)>::new();
    let mut ops = 0;
    let mut layers = BTreeMap::new();
    let mut atoms = vec![];
    let mut counted = 0;
    loop {
        let mut shell = 0;
        let before = answers.len();
        let ball = lat.through(cap);
        let all = ball.len();
        for v in ball {
            counted += 1;
            if lat.height(&v) != cap {
                continue;
            }
            shell += 1;
            if cap == 4 {
                atoms.push(v);
            }
            let q = fibre.eval(&v, &mut ops);
            let best = answers.entry(q).or_insert((cap, vec![]));
            if best.0 == cap {
                best.1.push(v);
            }
        }
        layers.insert(cap, (shell, answers.len() - before));
        if answers.len() == order as usize {
            audit::check(&g, extra.as_ref(), cap, &mut answers, all);
            println!("COVER {id} cap={cap} all={all} labels_visited={counted} setup={ops} layers={layers:?}");
            break;
        }
        cap = if cap == 0 { 4 } else { cap + 2 };
    }
    let targets = fibre.targets();
    assert_eq!(targets.len(), order as usize);
    let mut words = words::Words::new(&lat, &atoms);
    let selected = words.analyze(id, folder, &fibre, &targets, cap, &answers);
    witness::write(
        id,
        folder,
        &g,
        extra.as_ref(),
        &targets,
        &answers,
        &selected,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projected_ball_includes_boundary() {
        let lat = Lattice::certify(9, 2048, None);
        let mut v = [0; 10];
        v[8] = 3;
        v[0] = 3;
        let h = lat.height(&v);
        assert_eq!(h, 4 + 9 * 4 + 2 * 3);
        // The norm-eight anti-invariant sections enter exactly at eight.
        let a = [2, -1, -1, -1, -1, -1, -1, -1, 2, 0];
        assert_eq!(lat.height(&a), 8);
        assert!(!lat.through(6).contains(&a));
        assert!(lat.through(8).contains(&a));
        assert!(!lat.through(18).iter().any(|v| v[8].abs() == 3));
        assert!(lat.through(20).iter().any(|v| v[8].abs() == 3));
    }
    #[test]
    #[should_panic(expected = "unresolved complement")]
    fn refuses_an_unbounded_shell() {
        let lat = Lattice::certify(10, 10688, None);
        lat.through(22);
    }
    #[test]
    fn signed_extra_encoding() {
        assert_eq!(join::code(&[]), "-");
        assert_eq!(join::code(&[1, 36, 1000, -1000]), "0110rsrt");
    }
}
