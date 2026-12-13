//! Conversion and independent witness reconstruction for the frozen #7004 pencil.

use super::{eval, scaled, section_json, Counts, Height, Search, Section, Short};
use crate::intrinsic::product;
use crate::k3::{inherited_point, plant, trace_class, Cover, Fixture};
use crate::{
    enumerate_classes, height_pairing, monomials, nullspace, pt_to_proj, specialize, Class,
    CubicGroup, Fp, PlaneCurve, Proj, Pt,
};
use std::fmt::Write;

type Poly = Vec<u64>;

fn add_terms(f: Fp, terms: &[(i64, Poly)]) -> Poly {
    let len = terms.iter().map(|(_, term)| term.len()).max().unwrap();
    let mut out = vec![0; len];
    for (weight, term) in terms {
        let weight = weight.rem_euclid(f.p as i64) as u64;
        for (slot, &c) in out.iter_mut().zip(term) {
            *slot = f.add(*slot, f.mul(weight, c));
        }
    }
    out
}

fn triple(f: Fp, a: &[u64], b: &[u64], c: &[u64]) -> Poly {
    product(f, &product(f, a, b), c)
}

pub(crate) struct Pencil {
    f: Fp,
    origin: Proj,
    mons: Vec<(usize, usize, usize)>,
    coefficients: Vec<Poly>,
    l: [Poly; 2],
    q: [Poly; 3],
    quartic: [Poly; 5],
    r0: u64,
}

impl Pencil {
    pub(crate) fn new(fixture: &Fixture, cover: &Cover) -> Self {
        let f = fixture.curve.f;
        let origin = pt_to_proj(fixture.base[8]);
        let p1 = pt_to_proj(fixture.base[0]);
        let direction = Proj {
            x: 1,
            y: cover.slope,
            z: 0,
        };
        let first = fixture.weierstrass();
        let r0 = f.sub(cover.residual[0].x, p1.x);
        let shift = |cubic| {
            let group = CubicGroup::new(f, cubic, origin);
            let [zero, a, b, c] = group.binary_cubic_coeffs(p1, direction);
            assert_eq!(zero, 0);
            vec![eval(f, &[a, b, c], r0), f.add(b, f.mul(2, f.mul(c, r0))), c]
        };
        let beta = shift(&first);
        let alpha = shift(&fixture.second);
        assert_eq!(beta[0], 0);
        assert_ne!(alpha[0], 0);
        let coefficients: Vec<_> = first
            .coef
            .iter()
            .zip(&fixture.second.coef)
            .map(|(&a, &b)| add_terms(f, &[(a as i64, alpha.clone()), (-(b as i64), beta.clone())]))
            .collect();
        let mons = monomials(3);
        let binary_coefficients = |x, y, z| {
            let i = mons.iter().position(|&mon| mon == (x, y, z)).unwrap();
            coefficients[i].clone()
        };
        let l = std::array::from_fn(|i| binary_coefficients(i, 2, 1 - i));
        let q = std::array::from_fn(|i| binary_coefficients(i, 1, 2 - i));
        let c: [Poly; 4] = std::array::from_fn(|i| binary_coefficients(i, 0, 3 - i));
        let quartic = std::array::from_fn(|i| {
            let mut terms = Vec::new();
            for (j, item) in q.iter().enumerate() {
                if let Some(right) = i.checked_sub(j).and_then(|k| q.get(k)) {
                    terms.push((1, product(f, item, right)));
                }
            }
            for (j, item) in l.iter().enumerate() {
                if let Some(right) = i.checked_sub(j).and_then(|k| c.get(k)) {
                    terms.push((-4, product(f, item, right)));
                }
            }
            add_terms(f, &terms)
        });
        Self {
            f,
            origin,
            mons,
            coefficients,
            l,
            q,
            quartic,
            r0,
        }
    }

    pub(crate) fn short(&self) -> Short {
        let f = self.f;
        let [e, d, c, b, a] = &self.quartic;
        let i = add_terms(
            f,
            &[
                (12, product(f, a, e)),
                (-3, product(f, b, d)),
                (1, product(f, c, c)),
            ],
        );
        let j = add_terms(
            f,
            &[
                (72, triple(f, a, c, e)),
                (9, triple(f, b, c, d)),
                (-27, triple(f, a, d, d)),
                (-27, triple(f, b, b, e)),
                (-2, triple(f, c, c, c)),
            ],
        );
        let scale = |form: Poly, denominator| {
            let factor = f.neg(f.inv(denominator));
            form.into_iter().map(|x| f.mul(x, factor)).collect()
        };
        Short {
            f,
            a: scale(i, 3),
            b: scale(j, 27),
        }
    }

    fn cubic(&self, s: u64) -> PlaneCurve {
        let coef = self
            .coefficients
            .iter()
            .map(|c| eval(self.f, c, s))
            .collect();
        PlaneCurve {
            d: 3,
            mons: self.mons.clone(),
            coef,
        }
    }

    pub(crate) fn map(&self, s: u64, pt: Proj) -> Option<Pt> {
        let f = self.f;
        let [ell_z, ell_x] = self.l.each_ref().map(|c| eval(f, c, s));
        let ell = f.add(f.mul(ell_x, pt.x), f.mul(ell_z, pt.z));
        if ell_z == 0 || ell == 0 {
            return None;
        }
        let quad = self.q.each_ref().map(|c| eval(f, c, s));
        let discr = self.quartic.each_ref().map(|c| eval(f, c, s));
        // X_old = ell_z X', Z_old = Z' - ell_x X'. The tangent has Z'=0.
        let new_quartic = transform_quartic(f, discr, ell_z, ell_x);
        let tangent_ordinate = f.neg(homogeneous(f, &quad, ell_z, f.neg(ell_x)));
        let [_, d, c, b, a] = new_quartic;
        assert_eq!(f.mul(tangent_ordinate, tangent_ordinate), a);
        let inverse = f.inv(ell);
        let r = f.mul(pt.x, inverse);
        let scale = f.mul(ell_z, inverse);
        let v = f.mul(
            f.mul(scale, scale),
            f.add(
                f.mul(2, f.mul(ell, pt.y)),
                homogeneous(f, &quad, pt.x, pt.z),
            ),
        );
        assert_eq!(f.mul(v, v), eval(f, &new_quartic, r));
        let q = tangent_ordinate;
        let q2 = f.mul(q, q);
        let q3 = f.mul(q, q2);
        let x = f.add(f.mul(f.inv(3), c), f.mul(b, r));
        let x = f.add(x, f.mul(f.mul(2, q), f.add(v, f.mul(q, f.mul(r, r)))));
        let y_v = f.mul(f.add(b, f.mul(4, f.mul(q2, r))), v);
        let y_rest = eval(
            f,
            &[
                f.mul(q, d),
                f.mul(2, f.mul(q, c)),
                f.mul(3, f.mul(q, b)),
                f.mul(4, q3),
            ],
            r,
        );
        let inv_scale = f.inv(ell_z);
        Some(Pt {
            inf: false,
            x: f.mul(x, f.pow(inv_scale, 2)),
            y: f.mul(f.add(y_v, y_rest), f.pow(inv_scale, 3)),
        })
    }
}

fn homogeneous(f: Fp, values: &[u64], x: u64, z: u64) -> u64 {
    values.iter().enumerate().fold(0, |res, (i, &v)| {
        f.add(
            res,
            f.mul(
                v,
                f.mul(f.pow(x, i as u64), f.pow(z, (values.len() - 1 - i) as u64)),
            ),
        )
    })
}

fn transform_quartic(f: Fp, coefficients: [u64; 5], ell_z: u64, ell_x: u64) -> [u64; 5] {
    let mut out = [0; 5];
    let substitution = [1, f.neg(ell_x)];
    let mut power = vec![1];
    for (i, &value) in coefficients.iter().enumerate().rev() {
        let scale = f.mul(value, f.pow(ell_z, i as u64));
        for (j, &v) in power.iter().enumerate() {
            out[i + j] = f.add(out[i + j], f.mul(scale, v));
        }
        if i != 0 {
            power = product(f, &power, &substitution);
        }
    }
    out
}

enum Witness<'a> {
    Odd(&'a Class),
    Difference,
}

fn short_samples(
    fixture: &Fixture,
    cover: &Cover,
    pencil: &Pencil,
    short: &Short,
    witness: Witness<'_>,
) -> Vec<(u64, Pt)> {
    let f = fixture.curve.f;
    let points: Vec<_> = fixture.base.iter().copied().map(pt_to_proj).collect();
    let p1 = points[0];
    let mut samples = Vec::new();
    for s in 0..f.p {
        let r = f.add(pencil.r0, s);
        let short_fibre = short.fibre(s);
        if r == 0 || short_fibre.is_singular() {
            continue;
        }
        let cubic = pencil.cubic(s);
        let group = CubicGroup::new(f, &cubic, pencil.origin);
        let n = Proj {
            x: f.add(p1.x, r),
            y: f.add(p1.y, f.mul(cover.slope, r)),
            z: 1,
        };
        assert_eq!(cubic.eval(&f, n), 0);
        let conjugate = group.third(p1, n);
        let point = match witness {
            Witness::Odd(class) => group.add(specialize(&group, group.oo, class, &points), n),
            Witness::Difference => group.add(n, group.neg(conjugate)),
        };
        if let Some(pt) = pencil.map(s, point) {
            assert_eq!(short_fibre.rhs(pt.x), f.mul(pt.y, pt.y));
            if let [Some(a), Some(b), Some(sum)] = [
                pencil.map(s, p1),
                pencil.map(s, n),
                pencil.map(s, group.add(p1, n)),
            ] {
                assert_eq!(
                    short_fibre.add(a, b),
                    sum,
                    "conversion must preserve O and addition"
                );
            }
            samples.push((s, pt));
        }
        if samples.len() == 24 {
            break;
        }
    }
    assert_eq!(samples.len(), 24);
    assert_eq!(samples[0].0, 0);
    samples
}

fn powers(f: Fp, s: u64, cap: usize) -> Vec<u64> {
    (0..=cap)
        .scan(1, |power, _| {
            let v = *power;
            *power = f.mul(v, s);
            Some(v)
        })
        .collect()
}

fn reconstruct(f: Fp, h: Height, samples: &[(u64, Pt)]) -> Section {
    const TRAIN: usize = 16;
    let width = h.x() + 1 + 2 * h.0 + 1;
    let rows: Vec<_> = samples[..TRAIN]
        .iter()
        .map(|&(s, pt)| {
            let mut row = powers(f, s, h.x());
            row.extend(powers(f, s, 2 * h.0).iter().map(|&v| f.neg(f.mul(pt.x, v))));
            row
        })
        .collect();
    let (basis, _) = nullspace(&f, &rows, width);
    assert_eq!(
        basis.len(),
        1,
        "rational numerator/denominator interpolation is ambiguous"
    );
    let vector = &basis[0];
    let inv = f.inv(vector[h.x() + 1]);
    let x = scaled(f, &vector[..=h.x()], inv);
    let denominator: Vec<_> = vector[h.x() + 1..].iter().map(|&v| f.mul(v, inv)).collect();
    let mut z = [1, 0, 0];
    let half = f.inv(2);
    for i in 1..=h.0 {
        let known = if i == 2 { f.mul(z[1], z[1]) } else { 0 };
        z[i] = f.mul(f.sub(denominator[i], known), half);
    }
    assert_eq!(product(f, &z[..=h.0], &z[..=h.0]), denominator);
    let rows: Vec<_> = samples[..TRAIN]
        .iter()
        .map(|&(s, pt)| {
            let mut row = powers(f, s, h.y());
            let z = eval(f, &z, s);
            row.push(f.neg(f.mul(pt.y, f.pow(z, 3))));
            row
        })
        .collect();
    let (basis, _) = nullspace(&f, &rows, h.y() + 2);
    assert_eq!(basis.len(), 1, "ordinate interpolation is ambiguous");
    let vector = &basis[0];
    let y = scaled(f, &vector[..=h.y()], f.inv(vector[h.y() + 1]));
    for &(s, pt) in samples {
        let z = eval(f, &z, s);
        assert_ne!(z, 0);
        assert_eq!(eval(f, &x, s), f.mul(pt.x, f.pow(z, 2)));
        assert_eq!(eval(f, &y, s), f.mul(pt.y, f.pow(z, 3)));
    }
    Section { x, y, z }
}

fn compare(short: &Short, h: Height, samples: &[(u64, Pt)], expected: Section, out: &mut String) {
    let f = short.f;
    let target = samples[0].1;
    let search = Search::new(short, h, target);
    assert!(search.replay(&expected));
    let mut x = expected.x;
    x[h.x()] = 0; // Hide the leading numerator coefficient from completion.
    let fixed = search.fixed(expected.z);
    let mut stats = Counts::default();
    let found = fixed.complete(x, &mut stats);
    let reference: Vec<_> = (0..f.p)
        .filter_map(|value| {
            x[h.x()] = value;
            fixed.recover(x)
        })
        .collect();
    assert_eq!(found, reference);
    assert!(found.contains(&expected));
    let mut extra = Counts::default();
    let mut denominator_witnesses = Vec::new();
    for value in 0..f.p {
        let mut z = expected.z;
        z[h.0] = value;
        denominator_witnesses.extend(search.fixed(z).complete(x, &mut extra));
    }
    assert!(denominator_witnesses.contains(&expected));
    assert!(denominator_witnesses.iter().all(|s| search.replay(s)));
    write!(out,r#"{{"height":{},"target":[{},{}],"samples":{},"reference_tuples":{},"fixed_denominator_hits":{},"searched_denominators":{},"denominator_hits":{},"reconstructed":{}}}"#,
        h.value(),target.x,target.y,samples.len(),f.p,found.len(),extra.prefixes,denominator_witnesses.len(),section_json(&expected)).unwrap();
}

pub(super) fn check_fixture(line: &str, out: &mut String) {
    let fixture = Fixture::parse(line);
    let cover = plant(&fixture);
    let pencil = Pencil::new(&fixture, &cover);
    let short = pencil.short();
    short.check_geometry();
    let f = short.f;
    let scale = f.mul(2, eval(f, &pencil.l[0], 0));
    let short_target = short.fibre(0);
    assert_eq!(short_target.a, f.mul(f.pow(scale, 4), fixture.curve.a));
    assert_eq!(short_target.b, f.mul(f.pow(scale, 6), fixture.curve.b));
    assert_eq!(short_target.count_points(), fixture.order);
    let trace = trace_class();
    let classes = enumerate_classes(20, 6);
    let class = classes
        .iter()
        .find(|v| {
            2 * v.height as i64 + 2 * height_pairing(v, &trace) + 4 == 6
                && !fixture
                    .curve
                    .add(inherited_point(&fixture, v), cover.residual[0])
                    .inf
        })
        .expect("a finite height-six odd section");
    write!(
        out,
        r#"{{"seed":{},"p":{},"order":{},"slope":{},"short_a":{:?},"short_b":{:?},"rows":["#,
        fixture.seed, f.p, fixture.order, cover.slope, short.a, short.b
    )
    .unwrap();
    for (i, (h, witness)) in [
        (Height(1), Witness::Odd(class)),
        (Height(2), Witness::Difference),
    ]
    .into_iter()
    .enumerate()
    {
        if i != 0 {
            out.push(',');
        }
        let samples = short_samples(&fixture, &cover, &pencil, &short, witness);
        let group_target = if h.0 == 1 {
            fixture
                .curve
                .add(inherited_point(&fixture, class), cover.residual[0])
        } else {
            fixture
                .curve
                .add(cover.residual[0], fixture.curve.neg(cover.residual[1]))
        };
        assert_eq!(
            (samples[0].1.x, samples[0].1.y),
            (
                f.mul(f.pow(scale, 2), group_target.x),
                f.mul(f.pow(scale, 3), group_target.y)
            )
        );
        let expected = reconstruct(f, h, &samples);
        compare(&short, h, &samples, expected, out);
    }
    out.push_str("]}");
}

#[cfg(test)]
mod full;

/// Reconstruct from smooth affine samples, then verify the homogeneous identity.
pub(crate) fn certificate(short: &Short, height: usize, samples: &[(u64, Pt)]) -> [Poly; 3] {
    assert!(matches!(height, 4 | 6 | 8));
    assert_eq!(samples[0].0, 0);
    let h = Height((height - 4) / 2);
    let result = reconstruct(short.f, h, samples);
    assert!(Search::new(short, h, samples[0].1).replay(&result));
    [
        result.x[..=h.x()].to_vec(),
        result.y[..=h.y()].to_vec(),
        result.z[..=h.0].to_vec(),
    ]
}
