//! Deterministic finite family. See README.md for conventions and scope.
mod canonical;
mod carrier;
mod counts;
mod field;
mod smith;
mod theta;
mod transport;
use canonical::Model;
use carrier::*;
use field::*;
use smith::Map;

fn witness(h: Source, k: usize, g: Map, m: Model) -> String {
    use std::fmt::Write;
    let mut out = String::new();
    let ell = largest_prime(h.order);
    let ns = counts::counts(&m.quartic);
    let trace = Q + 1 - h.order;
    assert_eq!(ns, [P + 1, P * P + 1, Q + 1 - 3 * trace]);
    assert_eq!(Q + 1 - (Q + 1 - ns[2]) / 3, h.order);
    let ((x, y), image) = transport::transport(g, h, k, &m.quartic);
    writeln!(
        out,
        "b={} c={} k={} pole={} j={:?} beta={:?}",
        h.b.base(),
        h.c.base(),
        k,
        g.pole,
        h.j.0,
        h.beta.map(|x| x.0)
    )
    .unwrap();
    writeln!(
        out,
        "N lower={:?} D={:?} alpha={} fibres={:?}",
        g.n.map(K::base),
        g.d.map(K::base),
        g.alpha(h, k).base(),
        m.fibres
    )
    .unwrap();
    writeln!(
        out,
        "quartic={:?}",
        m.quartic.iter().copied().map(K::base).collect::<Vec<_>>()
    )
    .unwrap();
    writeln!(
        out,
        "counts={ns:?} trace={trace} order={}={}*{ell}",
        h.order,
        h.order / ell
    )
    .unwrap();
    writeln!(out, "R=({:?},{:?})", x.0, y.0).unwrap();
    for (sign, points) in ["+", "-"].iter().zip(image) {
        assert_eq!(points.len(), 24);
        writeln!(
            out,
            "{sign} eight points and their two Frobenius conjugates each"
        )
        .unwrap();
        for p in &points[..8] {
            writeln!(out, "{:?}", p.map(|z| z.0)).unwrap()
        }
    }
    out
}

fn main() {
    check_duplication();
    assert_eq!(f(3).pow(10), f(25));
    assert_eq!(f(3).chi(), -1);
    let mut result = None;
    let mut totals = [0; 8];
    let mut eligible = [0; 8];
    let mut parameters = [0; 8];
    let mut map_counts = [0; 4];
    println!("b\tc\torder\tlargest\tk\tpoles:alpha:regular\tcubic\teligible\tmaps\tsquare\tregular_square\tquartic\ttheta\tboth\tmodels");
    for b in (0..P).map(f) {
        let h = Source::new(b);
        let mut any = [false; 8];
        for k in 0..3 {
            let maps = smith::maps(h, k);
            let mut data = vec![];
            let mut models = vec![];
            let (mut square, mut regular, mut quartic, mut robust) = (false, false, false, false);
            let mut shape = None;
            for &g in &maps {
                let a = g.alpha(h, k);
                let simple = g.regular(h);
                let pass = a.sqrt().is_some();
                assert_ne!(pass, (f(3).cube() * a).sqrt().is_some());
                data.push(format!("{}:{}:{}", g.pole, a.base(), simple as u8));
                for (i, flag) in [true, pass, simple, simple && pass].into_iter().enumerate() {
                    map_counts[i] += flag as usize
                }
                square |= pass;
                if !simple || !pass {
                    continue;
                }
                regular = true;
                let model = canonical::derive(g, h, k);
                if let Some(v) = shape {
                    assert_eq!(model.is_some(), v)
                }
                shape = Some(model.is_some());
                robust = theta::passes(h, k);
                if let Some(m) = model {
                    quartic = true;
                    let coefficients = m
                        .quartic
                        .iter()
                        .map(|x| x.base().to_string())
                        .collect::<Vec<_>>()
                        .join(",");
                    models.push(format!("{}={coefficients}", g.pole));
                    if h.eligible() && result.is_none() {
                        assert!(robust);
                        result = Some(witness(h, k, g, m));
                    }
                } else {
                    assert!(!robust)
                }
            }
            let flags = [
                h.j.pow(P) != h.j,
                h.eligible(),
                !maps.is_empty(),
                square,
                regular,
                quartic,
                robust,
                quartic && robust,
            ];
            print!(
                "{}\t{}\t{}\t{}\t{}\t{}",
                b.base(),
                h.c.base(),
                h.order,
                largest_prime(h.order),
                k,
                data.join(",")
            );
            for (i, flag) in flags.into_iter().enumerate() {
                print!("\t{}", flag as u8);
                totals[i] += flag as usize;
                eligible[i] += (flag && h.eligible()) as usize;
                any[i] |= flag;
            }
            println!(
                "\t{}",
                if models.is_empty() {
                    "-".to_string()
                } else {
                    models.join("|")
                }
            );
        }
        for i in 0..8 {
            parameters[i] += any[i] as usize
        }
    }
    eprintln!("maps [total, square, regular, both] {map_counts:?}");
    eprintln!("pairs {totals:?}\neligible pairs {eligible:?}\nparameters {parameters:?}");
    eprint!("{}", result.expect("missing eligible witness"));
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn field_and_radicals() {
        for x in K::all() {
            if x != Z {
                assert_eq!(x * x.inv(), O)
            }
            let (r, s) = theta::fourth_root(x);
            let (a, b) = (r.sq() - s.sq(), f(2) * r * s);
            assert_eq!((a.sq() - b.sq(), f(2) * a * b), (x, Z));
        }
    }
    #[test]
    fn singular_quartic() {
        let mut c = [Z; 15];
        c[0] = O;
        assert!(!canonical::smooth(&c));
        c[10] = O;
        c[14] = O;
        assert!(canonical::smooth(&c))
    }
    #[test]
    fn witness_and_controls() {
        let h = Source::new(O);
        assert!(smith::maps(h, 0).is_empty());
        let negative = smith::maps(h, 1);
        assert_eq!(negative.len(), 2);
        assert!(negative.iter().all(|g| g.alpha(h, 1).chi() == -1));
        assert!(smith::maps(Source::new(Z), 0)
            .iter()
            .all(|g| !g.regular(Source::new(Z))));
        let g = smith::maps(h, 2)[0];
        assert_eq!((h.order, g.pole, g.alpha(h, 2)), (29496, 6, f(19)));
        assert!(theta::passes(h, 2));
        assert!(!theta::passes(Source::new(f(8)), 2));
        let m = canonical::derive(g, h, 2).unwrap();
        assert_eq!(
            m.quartic,
            [4, 2, 12, 22, 5, 26, 4, 11, 29, 29, 6, 10, 15, 21, 1].map(f)
        );
        assert_eq!(counts::counts(&m.quartic), [32, 962, 28904]);
    }
}
