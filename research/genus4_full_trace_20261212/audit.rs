//! Exhaustive checks of the two maps as labelled graphs of abelian groups.
use crate::{dual::*, elliptic::*, field::*, jacobian::*, model::*, pullback::*};
use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufWriter, Write};

fn source_edges(m: &Model, t: &Forward) {
    let mut span = BTreeMap::from([(None, ())]);
    let mut gens = vec![];
    for &p in t.keys() {
        if span.contains_key(&p) {
            continue;
        }
        extend(&mut span, |x, _| (add(&m.e, *x, p), ()));
        println!(
            "source seed={} span={} image={}",
            packed(p),
            span.len(),
            t[&p].image().word()
        );
        gens.push(p);
        if span.len() == ORDER {
            break;
        }
    }
    assert!(t.keys().eq(span.keys()));
    for (&p, r) in t {
        for &g in &gens {
            let y = add(&m.e, p, g);
            assert_eq!(*t[&y].image(), r.image().add(t[&g].image(), &m.h))
        }
    }
    println!(
        "source generators={} checked edges={}",
        gens.len(),
        gens.len() * ORDER
    )
}
fn counts<T: Ord>(values: impl Iterator<Item = T>) -> BTreeMap<T, usize> {
    let mut map = BTreeMap::new();
    for x in values {
        *map.entry(x).or_default() += 1
    }
    map
}
pub fn check(m: &Model, t: &Forward, b: &Reverse) {
    source_edges(m, t);
    assert_eq!(t.len(), ORDER);
    assert_eq!(b.len(), ORDER);
    let mut two_e = BTreeSet::new();
    let mut two_j = BTreeSet::new();
    let mut e4 = 0;
    let mut j4 = 0;
    for (&p, r) in t {
        let twice = add(&m.e, p, p);
        let four = add(&m.e, twice, twice);
        assert_eq!(b[r.image()], four);
        two_e.insert(twice);
        assert_eq!(*r.image() == Class::zero(), twice.is_none());
        if twice.is_none() {
            println!("kernel T {}", packed(p))
        }
        if four.is_none() {
            e4 += 1
        }
        if !matches!(r.route, Route::Direct { .. }) {
            println!(
                "special {} {:?} moves={:?} image={}",
                packed(p),
                r.route,
                r.shifts
                    .iter()
                    .map(|&q| packed(Some(q)))
                    .collect::<Vec<_>>(),
                r.image().word()
            );
        }
    }
    for (j, p) in b {
        let twice = j.add(j, &m.h);
        let four = twice.add(&twice, &m.h);
        assert_eq!(*t[p].image(), four);
        assert_eq!(p.is_none(), twice == Class::zero());
        if p.is_none() {
            println!("kernel dual {}", j.word())
        }
        if four == Class::zero() {
            j4 += 1
        }
        two_j.insert(twice);
    }
    let image = counts(t.values().map(|r| r.image().clone()));
    let reverse = counts(b.values().copied());
    assert!(image.keys().eq(two_j.iter()));
    assert!(reverse.keys().eq(two_e.iter()));
    assert_eq!((e4, j4), (8, 8));
    println!("E[4]={e4} J[4]={j4} T(E)=2J dual(J)=2E");
    assert_eq!((image.len(), reverse.len()), (ORDER / 4, ORDER / 4));
    assert!(image.values().chain(reverse.values()).all(|&n| n == 4));
    println!(
        "T image={} dual image={} all multiplicities=4 both composites=[4]",
        image.len(),
        reverse.len()
    );
    println!("routes={:?}", counts(t.values().map(|r| r.route.label())));
    println!(
        "direct by route and split={:?}",
        counts(t.values().filter_map(|r| match r.route {
            Route::Direct { split, .. } => Some((r.route.label(), split)),
            _ => None,
        }))
    );
    println!(
        "overlap by (same,opposite)={:?}",
        counts(t.values().filter_map(|r| match r.route {
            Route::Direct {
                overlap: true,
                same,
                opposite,
                ..
            } => Some((same, opposite)),
            _ => None,
        }))
    );
    println!(
        "cross poles={}",
        t.values()
            .filter(|r| matches!(
                r.route,
                Route::Direct {
                    cross_pole: true,
                    ..
                }
            ))
            .count()
    );
    for nonsplit_only in [false, true] {
        let domain = t.values().filter(|r| {
            r.route.ordinary()
                && (!nonsplit_only || matches!(r.route, Route::Direct { split: false, .. }))
        });
        println!(
            "prior compact chart, nonsplit filter={nonsplit_only} {:?}",
            counts(domain.map(|r| compact_check(m, r.image())))
        )
    }
    println!(
        "translated={}",
        t.values().filter(|r| r.shifts.len() == 2).count()
    );
    println!(
        "distinct image degrees={:?}",
        counts(image.keys().map(|j| j.u.degree()))
    );
    println!(
        "all target degrees={:?}",
        counts(b.keys().map(|j| j.u.degree()))
    );
    println!(
        "prior P={} T={} dual(T)={}",
        packed(Some(PRIOR)),
        t[&Some(PRIOR)].image().word(),
        packed(b[t[&Some(PRIOR)].image()])
    );
}

// Reproduce the finite compact chart of #7936 when applicable. Branch
// and repeated points reduced in the rational W chart need no such filter.
fn compact_check(m: &Model, j: &Class) -> &'static str {
    use crate::poly::*;
    if j.u.degree() != 4 {
        return "lower degree";
    }
    if j.u.coeff(0) == Z {
        return "infinity";
    }
    let den = poly(&[-W, O]);
    let a = j.u.homogeneous(&Poly::one(), &den).monic();
    if !a.squarefree() {
        return "repeated";
    }
    if !a.coprime(&m.j) || !a.coprime(&m.l) {
        return "pole";
    }
    // a is over F11 so testing one projection also tests its conjugates.
    let b = if j.v == Poly::zero() {
        Poly::zero()
    } else {
        j.v.homogeneous(&Poly::one(), &den)
            .mul(&den.pow(5 - j.v.degree()))
            .rem(&a)
    };
    assert_eq!(m.r.sub(&b.pow(2)).rem(&a), Poly::zero());
    assert_eq!(*j, from_residue(&a, &b, W, &m.h));
    "accepted"
}

// Deterministic serialization in packed lexicographic order. Include the
// opposite composite on every row and the two shifts when applicable.
pub fn tables(t: &Forward, b: &Reverse, writer: impl Write) -> std::io::Result<()> {
    let mut w = BufWriter::new(writer);
    writeln!(w, "map\tinput\toutput\tcomposite\troute\tshifts")?;
    for (&p, r) in t {
        let shifts = r
            .shifts
            .iter()
            .map(|&q| packed(Some(q)))
            .collect::<Vec<_>>()
            .join(";");
        writeln!(
            w,
            "T\t{}\t{}\t{}\t{:?}\t{}",
            packed(p),
            r.image().word(),
            packed(b[r.image()]),
            r.route,
            shifts
        )?;
    }
    for (j, &p) in b {
        writeln!(
            w,
            "dual\t{}\t{}\t{}\t-\t-",
            j.word(),
            packed(p),
            t[&p].image().word()
        )?;
    }
    w.flush()
}
