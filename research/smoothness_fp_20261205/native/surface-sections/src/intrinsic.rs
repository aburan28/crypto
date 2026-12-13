//! Recover affine sections disjoint from O using the local square root at a target.

use super::{is_prime, Curve, Fp, Pt};
use std::fmt::Write;

pub(crate) mod higher;

pub(super) use higher::run_higher;

const PRIMES: [u64; 2] = [13, 29];
const RHS_LEN: usize = 13;
type X = [u64; 5];
type Y = [u64; 7];

#[derive(Clone, Debug, PartialEq, Eq)]
struct Section(X, Y);

struct Model {
    f: Fp,
    a: Vec<u64>,
    b: Vec<u64>,
    planted: [Section; 2],
}

pub(crate) fn product(f: Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut result = vec![0; a.len() + b.len() - 1];
    for (i, &a_i) in a.iter().enumerate() {
        for (j, &b_j) in b.iter().enumerate() {
            result[i + j] = f.add(result[i + j], f.mul(a_i, b_j));
        }
    }
    result
}

fn trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

pub(crate) fn gcd_degree(f: Fp, mut a: Vec<u64>, mut b: Vec<u64>) -> usize {
    trim(&mut a);
    trim(&mut b);
    while let Some(&lead) = b.last() {
        let inv = f.inv(lead);
        while a.len() >= b.len() {
            let shift = a.len() - b.len();
            let factor = f.mul(*a.last().unwrap(), inv);
            for (j, &coeff) in b.iter().enumerate() {
                a[j + shift] = f.sub(a[j + shift], f.mul(factor, coeff));
            }
            trim(&mut a);
        }
        std::mem::swap(&mut a, &mut b);
    }
    a.len() - 1
}

impl Model {
    fn new(p: u64) -> Self {
        let f = Fp { p };
        // All coefficients are in s = w - 1.
        let u = [2, 2];
        let t = [0, 2, 1];
        let w_squared_plus_one = [2, 2, 1];
        let u_squared = product(f, &u, &u);
        let t_squared = product(f, &t, &t);
        let tu = product(f, &t, &u);
        let mut form = t_squared.clone();
        for (i, &coeff) in tu.iter().enumerate() {
            form[i] = f.add(form[i], coeff);
        }
        for (i, &coeff) in u_squared.iter().enumerate() {
            form[i] = f.add(form[i], coeff);
        }
        let form_squared = product(f, &form, &form);
        let a = form_squared
            .iter()
            .enumerate()
            .map(|(i, &coeff)| f.sub(product_coeff(f, &t_squared, &u_squared, i), coeff))
            .collect();
        let b = product(f, &u_squared, &form_squared);
        let planted = [
            Section([0; 5], padded(&product(f, &u, &form))),
            Section(
                padded(&u_squared),
                padded(&product(f, &u_squared, &w_squared_plus_one)),
            ),
        ];
        Self { f, a, b, planted }
    }

    fn targets(&self) -> (u64, Vec<Pt>) {
        let curve = Curve {
            f: self.f,
            a: self.a[0],
            b: self.b[0],
        };
        assert!(!curve.is_singular());
        let n = curve.count_points();
        assert!(n > 3 && is_prime(n));
        let mut targets = Vec::new();
        for x in 0..self.f.p {
            for y in 1..self.f.p {
                if self.f.mul(y, y) == curve.rhs(x) {
                    targets.push(Pt { inf: false, x, y });
                }
            }
        }
        assert_eq!(targets.len() as u64 + 1, n);
        (n, targets)
    }

    fn require_squarefree_discriminant(&self) {
        let f = self.f;
        let a2 = product(f, &self.a, &self.a);
        let a3 = product(f, &a2, &self.a);
        let b2 = product(f, &self.b, &self.b);
        let discriminant: Vec<_> = a3
            .iter()
            .enumerate()
            .map(|(i, &a)| f.add(f.mul(4, a), f.mul(27, b2.get(i).copied().unwrap_or(0))))
            .collect();
        assert_eq!(discriminant.len(), 25);
        assert_ne!(discriminant[24], 0);
        let derivative = discriminant
            .iter()
            .enumerate()
            .skip(1)
            .map(|(i, &c)| f.mul(i as u64 % f.p, c))
            .collect();
        assert_eq!(gcd_degree(f, discriminant, derivative), 0);
    }

    fn rhs(&self, x: &X, limit: usize) -> [u64; RHS_LEN] {
        let f = self.f;
        let mut square = [0; 9];
        for (i, v) in square.iter_mut().take(limit + 1).enumerate() {
            *v = product_coeff(f, x, x, i);
        }
        let mut rhs = [0; RHS_LEN];
        for (i, v) in rhs.iter_mut().take(limit + 1).enumerate() {
            let b = self.b.get(i).copied().unwrap_or(0);
            let a_x = product_coeff(f, &self.a, x, i);
            *v = f.add(f.add(product_coeff(f, &square, x, i), a_x), b);
        }
        rhs
    }

    fn replay(&self, section: &Section) -> bool {
        // Multiply the complete polynomials, independently of the lifting recurrence.
        let Section(x, y) = section;
        let f = self.f;
        let square = product(f, x, x);
        let cube = product(f, &square, x);
        let ax = product(f, &self.a, x);
        let yy = product(f, y, y);
        let b: [u64; RHS_LEN] = padded(&self.b);
        (0..RHS_LEN).all(|i| yy[i] == f.add(f.add(cube[i], ax[i]), b[i]))
    }
}

fn padded<const N: usize>(a: &[u64]) -> [u64; N] {
    let mut out = [0; N];
    out[..a.len()].copy_from_slice(a);
    out
}

fn product_coeff(f: Fp, a: &[u64], b: &[u64], degree: usize) -> u64 {
    let low = degree.saturating_sub(b.len() - 1);
    let high = degree.min(a.len() - 1);
    let mut result = 0;
    for i in low..=high {
        result = f.add(result, f.mul(a[i], b[degree - i]));
    }
    result
}

struct Lift<'a> {
    model: &'a Model,
    target: Pt,
    inv: u64,
}

impl<'a> Lift<'a> {
    fn new(model: &'a Model, target: Pt) -> Self {
        assert!(!target.inf && target.y != 0);
        let f = model.f;
        Self {
            model,
            target,
            inv: f.inv(f.mul(2, target.y)),
        }
    }

    fn prefix<const N: usize>(&self, x: &X) -> [u64; N] {
        let f = self.model.f;
        let rhs = self.model.rhs(x, N - 1);
        let mut y = [0; N];
        y[0] = self.target.y;
        for k in 1..N {
            let known = if k == 1 {
                0
            } else {
                product_coeff(f, &y[1..k], &y[1..k], k - 2)
            };
            y[k] = f.mul(f.sub(rhs[k], known), self.inv);
        }
        y
    }

    fn recover(&self, x: X) -> Option<Section> {
        let y = self.prefix::<7>(&x);
        let rhs = self.model.rhs(&x, RHS_LEN - 1);
        if (7..RHS_LEN).all(|k| product_coeff(self.model.f, &y, &y, k) == rhs[k]) {
            return Some(Section(x, y));
        }
        None
    }

    fn quadratic_leading(&self) -> u64 {
        let f = self.model.f;
        let x = self.target.x;
        let tangent = f.mul(f.add(f.mul(3, f.mul(x, x)), self.model.a[0]), self.inv);
        // At y != 0 this can vanish only for a flex, equivalently [3]P = O.
        let lead = f.mul(f.sub(f.mul(3, x), f.mul(tangent, tangent)), self.inv);
        assert_ne!(lead, 0, "the target fibre has a rational flex away from O");
        lead
    }

    fn exhaustive(&self) -> Vec<Section> {
        let mut result = Vec::new();
        let p = self.model.f.p;
        for x1 in 0..p {
            for x2 in 0..p {
                for x3 in 0..p {
                    for x4 in 0..p {
                        if let Some(section) = self.recover([self.target.x, x1, x2, x3, x4]) {
                            result.push(section);
                        }
                    }
                }
            }
        }
        result
    }

    fn solve(&self, stats: &mut Stats) -> Vec<Section> {
        let f = self.model.f;
        let p = f.p;
        let quadratic = self.quadratic_leading();
        let quadratic_inv = f.inv(f.mul(2, quadratic));
        let mut result = Vec::new();
        for x1 in 0..p {
            for x2 in 0..p {
                for x3 in 0..p {
                    let mut x = [self.target.x, x1, x2, x3, 0];
                    let zero = self.prefix::<9>(&x);
                    x[4] = 1;
                    let one = self.prefix::<9>(&x);
                    let linear = f.sub(one[7], zero[7]);
                    let candidates = if linear != 0 {
                        stats.linear += 1;
                        [Some(f.neg(f.mul(zero[7], f.inv(linear)))), None]
                    } else if zero[7] != 0 {
                        stats.inconsistent += 1;
                        [None, None]
                    } else {
                        stats.quadratic += 1;
                        let b = f.sub(f.sub(one[8], zero[8]), quadratic);
                        quadratic_roots(f, quadratic, quadratic_inv, b, zero[8])
                    };
                    for root in candidates.into_iter().flatten() {
                        stats.replayed += 1;
                        x[4] = root;
                        if let Some(section) = self.recover(x) {
                            result.push(section);
                        }
                    }
                }
            }
        }
        result
    }
}

fn quadratic_roots(f: Fp, a: u64, inv_two_a: u64, b: u64, c: u64) -> [Option<u64>; 2] {
    let disc = f.sub(f.mul(b, b), f.mul(4, f.mul(a, c)));
    let Some(root) = f.sqrt(disc) else {
        return [None, None];
    };
    let plus = f.mul(f.sub(root, b), inv_two_a);
    if root == 0 {
        return [Some(plus), None];
    }
    let minus = f.neg(f.mul(f.add(root, b), inv_two_a));
    [Some(plus.min(minus)), Some(plus.max(minus))]
}

#[derive(Default)]
struct Stats {
    linear: u64,
    inconsistent: u64,
    quadratic: u64,
    replayed: u64,
}

pub(super) fn run() {
    let mut out = String::from(r#"{"schema":"smoothness-fp.k3-intrinsic-height4/v1","fields":["#);
    for (i, p) in PRIMES.into_iter().enumerate() {
        if i != 0 {
            out.push(',');
        }
        let model = Model::new(p);
        let f = model.f;
        model.require_squarefree_discriminant();
        let (order, targets) = model.targets();
        let mut rows = Vec::new();
        let mut stats = Stats::default();
        let mut hits = 0;
        let mut witnesses = 0;
        let mut planted_found = 0;
        for &target in &targets {
            let lift = Lift::new(&model, target);
            let found = lift.solve(&mut stats);
            let reference = lift.exhaustive();
            assert_eq!(found, reference, "field {p}, target {target:?}");
            for section in &found {
                assert!(model.replay(section));
                assert_eq!((section.0[0], section.1[0]), (target.x, target.y));
            }
            for Section(x, y) in &model.planted {
                for signs in [*y, y.map(|v| f.neg(v))] {
                    if (x[0], signs[0]) == (target.x, target.y) {
                        assert!(found.contains(&Section(*x, signs)));
                        planted_found += 1;
                    }
                }
            }
            hits += usize::from(!found.is_empty());
            witnesses += found.len();
            let sections = found
                .iter()
                .map(|Section(x, y)| format!(r#"{{"x":{x:?},"y":{y:?}}}"#))
                .collect::<Vec<_>>()
                .join(",");
            rows.push(format!(
                r#"{{"target":[{},{}],"sections":[{sections}]}}"#,
                target.x, target.y
            ));
        }
        assert_eq!(planted_found, 4);
        let n = targets.len() as u64;
        assert_eq!(
            stats.linear + stats.inconsistent + stats.quadratic,
            n * p.pow(3)
        );
        write!(out, concat!(
            r#"{{"prime":{p},"order":{order},"targets":{n},"hits":{hits},"witnesses":{witnesses},"planted_found":{planted_found},""#,
            r#"linear_triples":{},"inconsistent_triples":{},"quadratic_triples":{},"prefix_evaluations":{},"survivors_replayed":{},"reference_tuples":{},"rows":[{}]}}"#),
            stats.linear, stats.inconsistent, stats.quadratic, 2 * n * p.pow(3), stats.replayed, n * p.pow(4), rows.join(","),
            p=p, order=order, n=n, hits=hits, witnesses=witnesses, planted_found=planted_found).unwrap();
    }
    println!("{out}]}}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn admissibility_and_planted_sections() {
        for p in PRIMES {
            let model = Model::new(p);
            model.require_squarefree_discriminant();
            assert_eq!(model.targets().0, if p == 13 { 19 } else { 37 });
            assert!(model.planted.iter().all(|section| model.replay(section)));
        }
    }

    #[test]
    fn seventh_and_eighth_coefficients_interpolate() {
        let model = Model::new(13);
        let f = model.f;
        for target in model.targets().1 {
            let lift = Lift::new(&model, target);
            let quadratic = lift.quadratic_leading();
            for prefix in [[0, 0, 0], [1, 2, 3], [4, 0, 7]] {
                let mut x = [target.x, prefix[0], prefix[1], prefix[2], 0];
                let zero = lift.prefix::<9>(&x);
                x[4] = 1;
                let one = lift.prefix::<9>(&x);
                for v in 0..f.p {
                    x[4] = v;
                    let actual = lift.prefix::<9>(&x);
                    let y7 = f.add(zero[7], f.mul(v, f.sub(one[7], zero[7])));
                    let y8 = f.add(
                        zero[8],
                        f.mul(
                            v,
                            f.add(f.sub(one[8], zero[8]), f.mul(quadratic, f.sub(v, 1))),
                        ),
                    );
                    assert_eq!([actual[7], actual[8]], [y7, y8]);
                }
            }
        }
    }
}
