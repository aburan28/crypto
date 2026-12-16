//! Genus four, q=11. No dependencies beyond stable Rust.
mod branch;
#[cfg(test)]
mod controls;
mod elliptic;
mod field;
mod jacobian;
mod model;
mod poly;
use crate::{branch::*, elliptic::*, field::*, jacobian::*, model::*};
use std::collections::BTreeSet;

fn display(z: &[u8]) -> String {
    z.iter()
        .map(|x| format!("{x:02x}"))
        .collect::<Vec<_>>()
        .join(" ")
}
fn enumeration(name: &str, map: &Matrix, reverse: &Matrix, frob: &Matrix) -> Vec<u8> {
    let all = 0..=255u8;
    let image = all.clone().map(|x| apply(map, x)).collect::<BTreeSet<_>>();
    let kernel = all
        .clone()
        .filter(|&x| apply(map, x) == 0)
        .collect::<Vec<_>>();
    let fixed = all
        .clone()
        .filter(|&x| apply(frob, x) == x)
        .collect::<Vec<_>>();
    let inside = kernel
        .iter()
        .copied()
        .filter(|&x| apply(frob, x) == x)
        .collect::<Vec<_>>();
    assert_eq!(image.len() * kernel.len(), 256);
    assert_eq!(fixed, inside);
    let rank = image.len().ilog2();
    assert!(rank <= 4 && image.len() == 1 << rank);
    let (a, b) = (rank, 8 - 2 * rank);
    assert_eq!(4usize.pow(a) * 2usize.pow(b), 256);
    assert_eq!(2usize.pow(a + b), kernel.len());
    println!(
        "{name} rank={rank} image={} kernel[2]={} factors Z/4={a} Z/2={b}",
        image.len(),
        kernel.len()
    );
    println!("{name} fixed={} ({})", inside.len(), display(&inside));
    // [2] ker(map) = reverse(other[2]) over the algebraic closure.
    let doubles = all
        .clone()
        .map(|x| apply(reverse, x))
        .collect::<BTreeSet<_>>();
    assert!(doubles.iter().all(|x| kernel.contains(x)));
    let fixed_doubles = doubles
        .iter()
        .filter(|x| inside.contains(x))
        .copied()
        .collect::<Vec<_>>();
    println!("{name} fixed geometric doubles={}", display(&fixed_doubles));
    for d in [1, 2, 4] {
        let fix = |&&x: &&u8| (0..d).fold(x, |v, _| apply(frob, v)) == x;
        let j = kernel.iter().filter(fix).count();
        let n = all.clone().collect::<Vec<_>>().iter().filter(fix).count();
        let h = doubles.iter().filter(fix).count();
        println!("{name} F^{d} fixed in domain[2]={n} kernel[2]={j} geometric doubles={h}");
        if d == 4 {
            assert_eq!((n, j), (256, kernel.len()))
        }
    }
    inside
}

fn audit(g: &Geometry) -> (Vec<u8>, Vec<u8>) {
    println!("W={:?}", g.roots.map(|r| r.0));
    println!("permutation={:?}", g.perm);
    for (i, masks) in g.fibres.iter().enumerate() {
        println!("f{i} branch masks O,P,Q,P+Q={masks:03x?}");
    }
    println!("branch images={}", display(&g.values));
    println!("T columns={}", display(&g.pull));
    println!("U columns={}", display(&g.push));
    println!("F_A columns={}", display(&columns(sigma_a)));
    println!("F_B columns={}", display(&g.sigma));
    for x in 0..=255 {
        let tx = apply(&g.pull, x);
        let ux = apply(&g.push, x);
        assert_eq!(apply(&g.sigma, tx), apply(&g.pull, sigma_a(x)));
        assert_eq!(sigma_a(ux), apply(&g.push, apply(&g.sigma, x)));
        assert_eq!(apply(&g.push, tx), 0);
        assert_eq!(apply(&g.pull, ux), 0);
        let mut nondegenerate = [false; 2];
        for y in 0..=255 {
            let (a, b) = (pairing_a(x, y), pairing_b(x, y));
            assert_eq!(pairing_a(sigma_a(x), sigma_a(y)), a);
            assert_eq!(pairing_b(apply(&g.sigma, x), apply(&g.sigma, y)), b);
            assert_eq!(pairing_b(tx, y), pairing_a(x, apply(&g.push, y)));
            nondegenerate[0] |= a != 0;
            nondegenerate[1] |= b != 0;
        }
        assert_eq!(nondegenerate, [x != 0; 2]);
    }
    println!("adjunction and isometries=65536/65536 equivariance and composites=256/256 each");
    (
        enumeration("T", &g.pull, &g.push, &columns(sigma_a)),
        enumeration("U", &g.push, &g.pull, &g.sigma),
    )
}

fn as_divisor(m: &Model, g: &Geometry, s: u16) -> Class {
    let mut d = Class::zero();
    for (i, &v) in g.roots.iter().enumerate().skip(1) {
        if s & (1 << i) != 0 {
            d = d.add(&move_point((v, Z), W, &m.h), &m.h)
        }
    }
    d
}

fn rational(m: &Model, g: &Geometry, a: &[u8], b: &[u8]) {
    let mut source = vec![];
    for &x in a {
        let p = match x {
            0 => None,
            0x55 => Some((Field(2990), Z)),
            0xaa => Some((Field(5394), Z)),
            0xff => Some((Field(11930), Z)),
            _ => panic!("unexpected fixed point"),
        };
        assert_eq!(add(&m.e, p, p), None);
        source.push(packed(p));
    }
    assert_eq!(source, ["O", "2990,0", "5394,0", "11930,0"]);
    println!("fixed T {source:?}");
    let mut target = vec![];
    for &x in b {
        let d = as_divisor(m, g, lift(x));
        assert_eq!(d, as_divisor(m, g, lift(x) ^ ALL));
        assert_eq!(d.sigma(), d);
        assert_eq!(d.add(&d, &m.h), Class::zero());
        println!("fixed U {x:02x} mask={:03x} {}", lift(x), d.word());
        target.push(d.word());
    }
    target.sort();
    assert_eq!(
        target,
        [
            "[1]/[]",
            "[2, 9, 10, 2, 1]/[]",
            "[3, 1]/[]",
            "[6, 8, 7, 9, 1]/[]"
        ]
    );
}
fn witnesses(m: &Model) {
    m.count_check();
    assert_eq!(points(&m.e, &roots()).len(), 16 * 923);
    let p = times(&m.e, (Field(11), Field(5850)), 923).unwrap();
    assert_eq!(times(&m.e, p, 4), Some((Field(5394), Z)));
    assert_eq!(times(&m.e, p, 8), None);
    println!(
        "A seed=11,5850 P={} 4P={} 8P=O",
        packed(Some(p)),
        packed(times(&m.e, p, 4))
    );
    let d = move_point((Field(3), O), W, &m.h).times(923, &m.h);
    assert_eq!(d.sigma(), d);
    assert_eq!(d.times(4, &m.h), m.correction);
    assert_ne!(m.correction, Class::zero());
    assert_eq!(d.times(8, &m.h), Class::zero());
    println!(
        "B seed=3,1 D={} 4D={} 8D=0",
        d.word(),
        d.times(4, &m.h).word()
    );
}
fn main() {
    let m = Model::new();
    m.cover_check();
    let g = Geometry::new(&m);
    let (a, b) = audit(&g);
    rational(&m, &g, &a, &b);
    witnesses(&m);
}
