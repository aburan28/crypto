use crate::{carrier::*, elliptic::*, field::*, jacobian::*, poly::*, push::*, residue::*};

pub struct Example {
    pub point: Pair,
    pub pull: Vec<Divisor>,
    pub joined: Divisor,
    pub small: Divisor,
}

pub fn origins(w: &Witness) -> [K; 2] {
    let roots: Vec<_> = K::all().filter(|&x| w.d.eval(x) == Z).collect();
    let pair: [K; 2] = roots.try_into().unwrap();
    assert_eq!(pair[0].sigma(), if BRANCH == 4 { pair[0] } else { pair[1] });
    w.rhs.exact(&w.d);
    for m in &w.maps {
        let other = m.den.exact(&w.d).monic();
        assert_eq!(other.degree(), 2);
        assert!(other.coprime(&w.rhs));
        let linear = poly(&[other.coeff(1) * f(2).inv(), O]);
        assert_eq!(other, linear.pow(2));
    }
    pair
}

// Translate the four finite reduced points back from x = 1/(v-w).
fn compact(c: &Class, w: K) -> Option<Divisor> {
    if c.u.degree() != 4 || c.u.coeff(0) == Z {
        return None;
    }
    let den = poly(&[-w, O]);
    let a = c.u.homogeneous(&Poly::one(), &den).monic();
    if !a.squarefree() {
        return None;
    }
    let b = if c.v == Poly::zero() {
        Poly::zero()
    } else {
        c.v.homogeneous(&Poly::one(), &den)
            .mul(&den.pow(5 - c.v.degree()))
            .rem(&a)
    };
    Some(Divisor { a, b })
}
fn regular_example(w: &Witness, p: Pair, base: K) -> Result<Example, &'static str> {
    let mut pull: Vec<Divisor> = vec![];
    let mut q = p;
    for (i, m) in w.maps.iter().enumerate() {
        let d = pullback(m, q, &w.rhs).ok_or("exceptional fibre")?;
        if i == 0 && d.rational_count() == 4 {
            return Err("split");
        }
        if !w.maps.iter().all(|m| d.regular(m)) {
            return Err("pole in cross projection");
        }
        if i != 0 {
            assert_eq!(d, pull[i - 1].sigma())
        }
        pull.push(d);
        q = conjugate(q);
    }
    assert_eq!(pull[3].sigma(), pull[0]);
    let joined = pull[1..]
        .iter()
        .try_fold(pull[0].clone(), |d, u| d.join(u))
        .ok_or("overlap")?;
    assert!(joined.valid(&w.rhs));
    assert_eq!(joined.sigma(), joined);
    let h = change_chart(&w.rhs, base);
    let c = from_residue(&joined.a, &joined.b, base, &h);
    let small = compact(&c, base).ok_or("outside compact chart")?;
    if !w.maps.iter().all(|m| small.regular(m)) {
        return Err("pole in compact projection");
    }
    assert!(small.valid(&w.rhs));
    assert_eq!(small.sigma(), small);
    Ok(Example {
        point: p,
        pull,
        joined,
        small,
    })
}
pub fn select(w: &Witness, base: K) -> Example {
    let e = &w.maps[0].e;
    // Least packed square root for each recorded abscissa.
    let mut roots = vec![None; SIZE as usize];
    for y in K::all() {
        roots[y.sq().0 as usize].get_or_insert(y);
    }
    for x in K::all().take(256) {
        let Some(y) = roots[e.eval(x).0 as usize] else {
            println!("x={} no ordinate", x.0);
            continue;
        };
        let Some(p) = times(e, (x, y), ORDER / ELL) else {
            println!("x={} cofactor zero", x.0);
            continue;
        };
        assert_eq!(times(e, p, ELL), None);
        match regular_example(w, p, base) {
            Ok(v) => {
                println!("seed=({}, {}) P=({}, {})", x.0, y.0, p.0 .0, p.1 .0);
                return v;
            }
            Err(reason) => println!("x={} {reason}", x.0),
        }
    }
    panic!("no eligible non-split example among the prescribed seeds")
}

pub fn check_classes(w: &Witness, ex: &Example, origins: [K; 2]) {
    for i in 0..2 {
        let base = origins[i];
        let h = change_chart(&w.rhs, base);
        let err = move_point((origins[1 - i], Z), base, &h);
        let zero = Class::zero();
        assert_ne!(err, zero);
        assert_eq!(err.add(&err, &h), zero);
        let mut sum = zero.clone();
        for d in &ex.pull {
            let pos = from_residue(&d.a, &d.b, base, &h);
            assert_eq!(pos.times(ELL, &h), err);
            let corrected = pos.add(&err, &h);
            assert_ne!(corrected, zero);
            assert_eq!(corrected.times(ELL, &h), zero);
            sum = sum.add(&corrected, &h)
        }
        assert_ne!(sum, zero);
        assert_eq!(sum.times(ELL, &h), zero);
        let as_class = |d: &Divisor| from_residue(&d.a, &d.b, base, &h);
        assert_eq!(sum, as_class(&ex.joined));
        assert_eq!(sum, as_class(&ex.small));
        assert_eq!(compact(&sum, base).as_ref(), Some(&ex.small));
        println!(
            "W={} u={:?} v={:?} order={ELL}",
            base.0,
            sum.u.packed(),
            sum.v.packed()
        );
    }
}

fn packed(p: Point) -> Option<(u32, u32)> {
    p.map(|(x, y)| (x.0, y.0))
}
pub fn check_projection(w: &Witness, ex: &Example) {
    let mut p = ex.point;
    let pieces = factors(&ex.small.a);
    println!(
        "compact K-degrees={:?}",
        pieces.iter().map(Poly::degree).collect::<Vec<_>>()
    );
    for (i, d) in ex.pull.iter().enumerate() {
        let parts = factors(&d.a);
        assert!(parts.iter().any(|g| g.degree() > 1));
        let row: Vec<_> = w
            .maps
            .iter()
            .enumerate()
            .map(|(j, m)| {
                let val = project(m, d, &parts);
                let expected = if i == j { times(&m.e, p, 4) } else { None };
                assert_eq!(val, expected);
                packed(val)
            })
            .collect();
        println!(
            "i={i} K-degrees={:?} projections={row:?}",
            parts.iter().map(Poly::degree).collect::<Vec<_>>()
        );
        let m = &w.maps[i];
        let q = project(m, &ex.small, &pieces).unwrap();
        assert_eq!(Some(q), times(&m.e, p, 4));
        assert_eq!(times(&m.e, q, inv4()), Some(p));
        p = conjugate(p)
    }
}
pub fn inv4() -> u32 {
    (1..4).map(|k| k * ELL + 1).find(|n| n % 4 == 0).unwrap() / 4
}
