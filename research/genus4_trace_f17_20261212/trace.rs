use crate::{carrier::*, elliptic::*, field::*, jacobian::*, poly::*};
pub const ELL: u32 = 20897;
pub const SOURCE: Pair = (Field(82412), Field(10457));
const RECORDED: [(u32, u32); 4] = [(11412, 67543), (2398, 25932), (50724, 7044), (64862, 50465)];

fn packed((x, y): Pair) -> (u32, u32) {
    (x.0, y.0)
}
fn pullback(m: &Map, p: Pair, rhs: &Poly) -> Vec<Pair> {
    let equation = m.x.sub(&m.den.scale(p.0));
    assert_eq!(equation.degree(), 4);
    let fibre: Vec<_> = K::all()
        .filter(|&v| equation.eval(v) == Z)
        .map(|v| {
            let y = p.1 * m.div.eval(v) * m.m.eval(v).inv();
            assert_eq!(rhs.eval(v), y.sq());
            assert_eq!(m.project((v, y)), p);
            (v, y)
        })
        .collect();
    assert_eq!(fibre.len(), 4);
    fibre
}

// The two simple zeros of d are branch points. Each remaining pole
// lies over a double zero of the denominator away from the branch locus.
pub fn origins(w: &Witness) -> [K; 2] {
    let roots: Vec<_> = K::all().filter(|&x| w.d.eval(x) == Z).collect();
    let pair: [K; 2] = roots.try_into().unwrap();
    assert_eq!(pair[0].sigma(), pair[1]);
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

pub fn trace(w: &Witness) -> Vec<Pair> {
    let mut all = vec![];
    let mut target = SOURCE;
    for (i, m) in w.maps.iter().enumerate() {
        let fibre = pullback(m, target, &w.rhs);
        if i == 0 {
            for (x, y) in RECORDED {
                assert!(fibre.contains(&(Field(x), Field(y))))
            }
        } else {
            for &p in &all[all.len() - 4..] {
                assert!(fibre.contains(&conjugate(p)))
            }
        }
        // Origin terms contribute zero to every projection. The common
        // branch points map to infinity, the other pair cancels.
        let row: Vec<_> = w
            .maps
            .iter()
            .enumerate()
            .map(|(j, map)| {
                let s = fibre
                    .iter()
                    .fold(None, |acc, &p| add(&map.e, acc, Some(map.project(p))));
                let expected = if i == j {
                    times(&map.e, target, 4)
                } else {
                    None
                };
                assert_eq!(s, expected);
                s.map(packed)
            })
            .collect();
        println!(
            "i={i} P_i={:?} pullback={:?} push={row:?}",
            packed(target),
            fibre.iter().copied().map(packed).collect::<Vec<_>>()
        );
        all.extend(fibre);
        target = conjugate(target)
    }
    assert_eq!(target, SOURCE);
    assert!(all.iter().all(|&p| all.contains(&conjugate(p))));
    all
}

pub fn verify_class(w: &Witness, points: &[Pair]) {
    assert_eq!(points.len(), 16);
    let (a, b) = interpolate(points, &w.rhs);
    assert_eq!(a.sigma(), a);
    assert_eq!(b.sigma(), b);
    println!("A={:?}\nB={:?}", a.base(), b.base());
    let branches = origins(w);
    let mut compact = None;
    for i in 0..2 {
        let base = branches[i];
        let h = change_chart(&w.rhs, base);
        let torsion = move_point((branches[1 - i], Z), base, &h);
        let zero = Class::zero();
        assert_ne!(torsion, zero);
        assert_eq!(torsion.add(&torsion, &h), zero);
        let mut sum = zero.clone();
        for group in points.as_chunks::<4>().0 {
            let positive = group
                .iter()
                .fold(Class::zero(), |s, &p| s.add(&move_point(p, base, &h), &h));
            // The origin fibre relative to 4W is the other branch minus W.
            assert_eq!(positive.times(ELL, &h), torsion);
            let class = positive.add(&torsion, &h);
            assert_ne!(class, zero);
            assert_eq!(class.times(ELL, &h), zero);
            sum = sum.add(&class, &h);
        }
        assert_eq!(sum, from_interpolation(&a, &b, base, &h));
        assert_ne!(sum, zero);
        assert_eq!(sum.times(ELL, &h), zero);
        // This class contains x=0,y=1 in both odd charts, i.e. infinity+
        // on the original model. Translate the remaining three points back.
        assert_eq!((sum.u.degree(), sum.u.coeff(0), sum.v.coeff(0)), (4, Z, O));
        let den = poly(&[-base, O]);
        let num = Poly::one();
        let a3 = sum.u.homogeneous(&num, &den).monic();
        let b3 = sum
            .v
            .homogeneous(&num, &den)
            .mul(&den.pow(5 - sum.v.degree()))
            .rem(&a3);
        assert_eq!(a3.degree(), 3);
        assert!(a3.squarefree() && a3.coprime(&w.rhs));
        assert_eq!(w.rhs.sub(&b3.pow(2)).rem(&a3), Poly::zero());
        let finite = from_interpolation(&a3, &b3, base, &h);
        let rep = (a3, b3);
        assert_eq!(finite.add(&Class::point(Z, O), &h), sum);
        if let Some(prev) = &compact {
            assert_eq!(&rep, prev)
        }
        compact = Some(rep);
        println!(
            "W={} reduced u={:?} v={:?} order={ELL}",
            base.0,
            sum.u.0.iter().map(|t| t.0).collect::<Vec<_>>(),
            sum.v.0.iter().map(|t| t.0).collect::<Vec<_>>()
        );
    }
    let (a3, b3) = compact.unwrap();
    let mut p = SOURCE;
    for m in &w.maps {
        let result = crate::compact::project(m, &a3, &b3);
        assert_eq!(result, times(&m.e, p, 4));
        p = conjugate(p);
    }
    println!(
        "base representative finite A3={:?} B3={:?} plus infinity+ minus 2H",
        a3.base(),
        b3.base()
    );
}
