//! Reconstruct both binary maps of #7945, independently of orbit counts.
use crate::{field::*, jacobian::*, model::*, scan::*, torsion::*};
use std::collections::{BTreeMap, BTreeSet};
const T: [u8; 8] = [0x79, 1, 0xca, 1, 0x78, 1, 0xcb, 1];
const U: [u8; 8] = [0, 0x5f, 0xd7, 0x7d, 0xf5, 0xf5, 0x7d, 0x5f];
const FB: [u8; 8] = [1, 64, 2, 32, 4, 255, 16, 8];
fn apply(m: [u8; 8], x: u8) -> u8 {
    (0..8)
        .filter(|&i| x & (1 << i) != 0)
        .fold(0, |s, i| s ^ m[i])
}
pub fn embed(x: u8) -> u16 {
    (0..8).fold(0, |a, i| a | (((u16::from(x) >> i) & 1) << (2 * i + 1)))
}
fn classes(m: &Model) -> Vec<Class> {
    let w = (0..SIZE)
        .map(L)
        .filter(|&v| m.r.eval(v) == Z)
        .collect::<Vec<_>>();
    assert_eq!(w.len(), 10);
    assert_eq!(w[0], W);
    // Project each W_i-W directly. W goes to the origin.
    let mut branch = [0u8; 10];
    let mut n = m.n.clone();
    let mut j = m.j.clone();
    let mut roots = R;
    for i in 0..4 {
        for (k, &v) in w.iter().enumerate() {
            if j.eval(v) == Z {
                assert_ne!(n.eval(v), Z);
                continue;
            }
            let x = n.eval(v) * j.eval(v).inv();
            let t = 1 + roots.iter().position(|&r| x == r).unwrap() as u8;
            branch[k] |= t << (2 * i);
        }
        n = n.sigma();
        j = j.sigma();
        roots = roots.map(L::sigma)
    }
    assert_eq!(branch[0], 0);
    assert_eq!(&branch[1..9], &U);
    assert_eq!(branch.iter().fold(0, |x, y| x ^ y), 0);
    let mut points = vec![Class::zero()];
    for &v in &w[1..9] {
        let p = move_point((v, Z), W, &m.h);
        for i in 0..points.len() {
            points.push(points[i].add(&p, &m.h));
        }
    }
    assert_eq!(points.iter().collect::<BTreeSet<_>>().len(), 256);
    points
}

pub fn compare(m: &Model, a: &Product, s: &Scan) {
    let b = classes(m);
    let mut doubles_t = BTreeSet::new();
    let mut doubles_u = BTreeSet::new();
    let mut torsion_u = BTreeSet::new();
    let mut fixed = [vec![], vec![]];
    let mut words = BTreeMap::new();
    for x in 0..=255u8 {
        let p = embed(x);
        let d = &b[x as usize];
        let ti = s.id(p);
        let u = apply(U, x);
        assert_eq!(s.classes[ti], b[apply(T, x) as usize]);
        assert_eq!(d.sigma(), b[apply(FB, x) as usize]);
        assert_eq!(a.frob(p), embed(x.rotate_left(2)));
        doubles_t.insert(usize::from(embed(u)));
        doubles_u.insert(ti);
        if u == 0 {
            torsion_u.insert(d);
        }
        if x.rotate_left(2) == x {
            assert_eq!(ti, 0);
            fixed[0].push(x);
        }
        if d.sigma() == *d {
            assert_eq!(u, 0);
            fixed[1].push(x);
        }
        words.insert(d, x);
    }
    assert_eq!(fixed, [vec![0, 0x55, 0xaa, 0xff], vec![0, 1, 0x56, 0x57]]);
    for (&x, point) in fixed[0].iter().zip([
        None,
        Some((L(2990), Z)),
        Some((L(5394), Z)),
        Some((L(11930), Z)),
    ]) {
        assert_eq!(a.tuple(embed(x))[0], point);
    }
    assert_eq!(
        s.kernel
            .iter()
            .map(|&x| twice(x) as usize)
            .collect::<BTreeSet<_>>(),
        doubles_t
    );
    assert_eq!(
        s.reps
            .iter()
            .map(|&x| s.id(twice(x)))
            .collect::<BTreeSet<_>>(),
        doubles_u
    );
    assert_eq!(
        s.classes
            .iter()
            .filter(|c| c.v.0.is_empty())
            .collect::<BTreeSet<_>>(),
        torsion_u
    );
    for (x, pair) in [
        (0, "[1]/[]"),
        (1, "[3, 1]/[]"),
        (0x56, "[2, 9, 10, 2, 1]/[]"),
        (0x57, "[6, 8, 7, 9, 1]/[]"),
    ] {
        assert_eq!(b[x].word(), pair)
    }
    // Direct lookup of the fourth-power deviation on both kernels.
    let mut deviations = [BTreeMap::new(), BTreeMap::new()];
    for &x in &s.kernel {
        let y = (0..4).fold(x, |p, _| a.frob(p));
        let dx = plus(y, plus(x, twice(x)));
        *deviations[0].entry(dx).or_insert(0usize) += 1;
    }
    for d in &s.classes {
        let diff = d.sigma().sigma().sigma().sigma().add(&d.negative(), &m.h);
        *deviations[1]
            .entry(u16::from(words[&diff]))
            .or_insert(0usize) += 1;
    }
    assert_eq!(
        deviations[0],
        BTreeMap::from([(0, 128), (embed(0xaa), 128)])
    );
    assert_eq!(deviations[1], BTreeMap::from([(0, 128), (1, 128)]));
    println!("binary T and U match #7945 fixed={fixed:02x?} double sets=8,8");
    println!("F^4 - 1 on T: 128 zero, 128 word 8888 (binary aa)");
    println!("F^4 - 1 on U: 128 zero, 128 [3, 1]/[] (binary 01)");
}
