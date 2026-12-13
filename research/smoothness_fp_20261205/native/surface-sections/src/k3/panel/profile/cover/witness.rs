//! Rational reconstruction with degree set by the certified minimum.
use super::*;
use crate::{intrinsic::product, nullspace};

pub(super) fn reconstruct(f: Fp, h: usize, samples: &[(u64, Pt)]) -> Triple {
    let e = (h - 4) / 2;
    let rows = samples
        .iter()
        .map(|&(t, q)| {
            let mut row = vec![1];
            for j in 1..=h {
                row.push(f.mul(row[j - 1], t));
            }
            for j in 0..=2 * e {
                row.push(f.neg(f.mul(row[j], q.x)));
            }
            row
        })
        .collect::<Vec<_>>();
    let (kernel, _) = nullspace(&f, &rows, h + 2 * e + 2);
    assert_eq!(kernel.len(), 1);
    // The section can have a pole at zero on another fibre's certificate.
    let first = kernel[0][h + 1..].iter().position(|&a| a != 0).unwrap();
    assert!(first.is_multiple_of(2));
    let scale = f.inv(kernel[0][h + 1 + first]);
    let mut x = kernel[0]
        .iter()
        .map(|&a| f.mul(scale, a))
        .collect::<Vec<_>>();
    let den = x.split_off(h + 1);
    let mut z = vec![1];
    let half = f.inv(2);
    for (i, &c) in den[first..]
        .iter()
        .enumerate()
        .take(e + 1 - first / 2)
        .skip(1)
    {
        let known = (1..i).fold(0, |a, j| f.add(a, f.mul(z[j], z[i - j])));
        z.push(f.mul(half, f.sub(c, known)));
    }
    z.splice(..0, std::iter::repeat_n(0, first / 2));
    assert_eq!(product(f, &z, &z), den);
    let values = samples
        .iter()
        .take(3 * h / 2 + 1)
        .map(|&(t, q)| (t, f.mul(q.y, f.pow(eval(f, &z, t), 3))))
        .collect::<Vec<_>>();
    let y = interpolate(f, &values);
    [x, y, z]
}
pub(super) fn verify(g: &Geometry, h: usize, q: Pt, p: &Triple) {
    let f = g.short.f;
    let [x, y, z] = p;
    assert!(h >= 4 && h.is_multiple_of(2));
    assert_eq!(
        (x.len(), y.len(), z.len()),
        (h + 1, 3 * h / 2 + 1, h / 2 - 1)
    );
    assert!(p.iter().flatten().all(|&a| a < f.p));
    assert_eq!(z.iter().find(|&&a| a != 0), Some(&1));
    assert_eq!(affine(f, p, 0), q);
    assert_eq!(gcd_degree(f, x.clone(), z.clone()), 0);
    assert_ne!((x[h], z[h / 2 - 2]), (0, 0));
    let z2 = product(f, z, z);
    let z4 = product(f, &z2, &z2);
    let mut rhs = product(f, x, &product(f, x, x));
    for term in [
        product(f, &g.short.a, &product(f, x, &z4)),
        product(f, &g.short.b, &product(f, &z4, &z2)),
    ] {
        assert_eq!(rhs.len(), term.len());
        for (r, c) in rhs.iter_mut().zip(term) {
            *r = f.add(*r, c);
        }
    }
    assert_eq!(product(f, y, y), rhs);
}

pub(super) fn write(
    id: usize,
    folder: &str,
    g: &Geometry,
    extra: Option<&Extra>,
    targets: &[Pt],
    min: &Minima,
    labels: &HashMap<Pt, Label>,
) {
    let f = g.short.f;
    let mut data = String::from("x\ty\theight\tlabel\tX\tY\tZ\n");
    let mut count = 0;
    let mut evals = 0;
    let mut coeffs = 0;
    for &q in targets {
        let h = min[&q].0 as usize;
        if h <= 8 {
            continue;
        }
        let v = &labels[&q];
        let need = 2 * h + 3;
        let samples = (0..f.p)
            .filter(|&s| !g.short.fibre(s).is_singular())
            .filter_map(|s| {
                evals += 1;
                let pt = label_at(g, extra, v, s);
                (!pt.inf).then_some((s, pt))
            })
            .take(need)
            .collect::<Vec<_>>();
        assert_eq!(samples.len(), need);
        let p = reconstruct(f, h, &samples);
        for (s, t) in samples {
            assert_eq!(affine(f, &p, s), t);
        }
        verify(g, h, q, &p);
        count += 1;
        coeffs += 3 * h + 1;
        writeln!(
            data,
            "{}\t{h}\t{}\t{}\t{}\t{}",
            coords(q),
            list(v),
            list(&p[0]),
            list(&p[1]),
            list(&p[2])
        )
        .unwrap();
    }
    let path = format!("{folder}/sections-{id}.tsv");
    std::fs::write(&path, data).unwrap();
    // Reparse the actual export. At 3h+1 evaluation points the equality
    // of the two sides implies polynomial equality independently.
    let mut seen = HashSet::new();
    for line in std::fs::read_to_string(path).unwrap().lines().skip(1) {
        let row = line.split('\t').collect::<Vec<_>>();
        let q = Pt {
            x: row[0].parse().unwrap(),
            y: row[1].parse().unwrap(),
            inf: false,
        };
        let h = row[2].parse::<usize>().unwrap();
        assert!(h > 8 && h == min[&q].0 as usize && seen.insert(q));
        assert_eq!(row[3], list(&labels[&q]));
        let p: Triple =
            std::array::from_fn(|i| row[4 + i].split(',').map(|v| v.parse().unwrap()).collect());
        verify(g, h, q, &p);
        for t in 0..=3 * h as u64 {
            let [x, y, z] = p.each_ref().map(|a| eval(f, a, t));
            let c = g.short.fibre(t);
            let ax = f.mul(c.a, f.mul(x, f.pow(z, 4)));
            assert_eq!(
                f.pow(y, 2),
                f.add(f.pow(x, 3), f.add(ax, f.mul(c.b, f.pow(z, 6))))
            );
        }
    }
    assert_eq!(seen.len(), count);
    println!("WITNESSES {id} count={count} samples={evals} coefficient_checks={coeffs} readback_evaluations={coeffs}");
}
