//! Exact coefficient search for sections meeting O once or twice.

use super::{gcd_degree, product, quadratic_roots, Model};
use crate::{Curve, Fp, Pt};
use std::fmt::Write;

pub(crate) mod original;

const X_LEN: usize = 9;
const Y_LEN: usize = 13;
const Z_LEN: usize = 3;
const RHS_LEN: usize = 25;

type X = [u64; X_LEN];
type Y = [u64; Y_LEN];
type Z = [u64; Z_LEN];

#[derive(Clone, Debug, PartialEq, Eq)]
struct Section {
    x: X,
    y: Y,
    z: Z,
}

#[derive(Clone, Copy)]
struct Height(usize);

impl Height {
    fn x(self) -> usize {
        4 + 2 * self.0
    }
    fn y(self) -> usize {
        6 + 3 * self.0
    }
    fn value(self) -> usize {
        4 + 2 * self.0
    }
}

pub(crate) struct Short {
    pub(crate) f: Fp,
    pub(crate) a: Vec<u64>,
    pub(crate) b: Vec<u64>,
}

impl Short {
    fn discriminant(&self) -> Vec<u64> {
        let f = self.f;
        let a3 = product(f, &product(f, &self.a, &self.a), &self.a);
        let b2 = product(f, &self.b, &self.b);
        (0..RHS_LEN)
            .map(|i| f.add(f.mul(4, at(&a3, i)), f.mul(27, at(&b2, i))))
            .collect()
    }

    pub(crate) fn check_geometry(&self) {
        let d = self.discriminant();
        assert_ne!(d[24], 0, "the chosen infinity is a singular fibre");
        let derivative = d
            .iter()
            .enumerate()
            .skip(1)
            .map(|(i, &c)| self.f.mul(i as u64 % self.f.p, c))
            .collect();
        assert_eq!(
            gcd_degree(self.f, d, derivative),
            0,
            "nonsquarefree discriminant"
        );
    }

    pub(crate) fn fibre(&self, s: u64) -> Curve {
        Curve {
            f: self.f,
            a: eval(self.f, &self.a, s),
            b: eval(self.f, &self.b, s),
        }
    }
}

fn at(a: &[u64], i: usize) -> u64 {
    a.get(i).copied().unwrap_or(0)
}

fn eval(f: Fp, a: &[u64], s: u64) -> u64 {
    a.iter().rev().fold(0, |acc, &c| f.add(f.mul(acc, s), c))
}

fn scaled<const N: usize>(f: Fp, a: &[u64], scale: u64) -> [u64; N] {
    assert!(a.len() <= N);
    let mut out = [0; N];
    for (slot, &value) in out.iter_mut().zip(a) {
        *slot = f.mul(scale, value);
    }
    out
}

fn primitive(f: Fp, h: Height, x: &X, z: &Z) -> bool {
    // At a zero of Z the equation forces Y²=X³. Checking X and Z is enough.
    (z[h.0] != 0 || x[h.x()] != 0) && gcd_degree(f, x[..=h.x()].to_vec(), z[..=h.0].to_vec()) == 0
}

struct Search<'a> {
    model: &'a Short,
    h: Height,
    target: Pt,
    inv_two_y: u64,
    quadratic: u64,
}

impl<'a> Search<'a> {
    fn new(model: &'a Short, h: Height, target: Pt) -> Self {
        let f = model.f;
        let fibre = model.fibre(0);
        assert!(f.p <= 8191 && !target.inf && target.y != 0);
        assert_eq!(f.mul(target.y, target.y), fibre.rhs(target.x));
        let inv_two_y = f.inv(f.mul(2, target.y));
        let tangent = f.mul(
            inv_two_y,
            f.add(f.mul(3, f.mul(target.x, target.x)), fibre.a),
        );
        let quadratic = f.mul(
            inv_two_y,
            f.sub(f.mul(3, target.x), f.mul(tangent, tangent)),
        );
        assert_ne!(quadratic, 0, "the target is a flex");
        Self {
            model,
            h,
            target,
            inv_two_y,
            quadratic,
        }
    }

    fn fixed(&self, z: Z) -> Fixed<'_> {
        let f = self.model.f;
        assert_eq!(z[0], 1);
        let z2 = product(f, &z[..=self.h.0], &z[..=self.h.0]);
        let z4 = product(f, &z2, &z2);
        let z6 = product(f, &z2, &z4);
        Fixed {
            search: self,
            z,
            az4: product(f, &self.model.a, &z4),
            bz6: product(f, &self.model.b, &z6),
        }
    }

    fn cold(&self, reference: bool) -> (Vec<Section>, Counts) {
        let mut stats = Counts::default();
        let mut result = Vec::new();
        let p = self.model.f.p;
        let dx = self.h.x();
        let m = self.h.0;
        let mut z = [1, 0, 0];
        loop {
            let fixed = self.fixed(z);
            let mut x = [0; X_LEN];
            x[0] = self.target.x;
            loop {
                if reference {
                    stats.verified += 1;
                    if let Some(witness) = fixed.recover(x) {
                        result.push(witness);
                    }
                    if !increment(&mut x[1..=dx], p) {
                        break;
                    }
                } else {
                    result.extend(fixed.complete(x, &mut stats));
                    if !increment(&mut x[1..dx], p) {
                        break;
                    }
                }
            }
            if !increment(&mut z[1..=m], p) {
                break;
            }
        }
        (result, stats)
    }

    fn replay(&self, section: &Section) -> bool {
        let f = self.model.f;
        let h = self.h;
        let Section { x, y, z } = section;
        if x[0] != self.target.x
            || y[0] != self.target.y
            || z[0] != 1
            || x[h.x() + 1..]
                .iter()
                .chain(&y[h.y() + 1..])
                .chain(&z[h.0 + 1..])
                .any(|&v| v != 0)
            || !primitive(f, h, x, z)
        {
            return false;
        }
        let fixed = self.fixed(*z);
        let x = &x[..=h.x()];
        let cube = product(f, &product(f, x, x), x);
        let ax = product(f, &fixed.az4, x);
        let yy = product(f, &y[..=h.y()], &y[..=h.y()]);
        (0..=2 * h.y()).all(|i| yy[i] == f.add(f.add(cube[i], at(&ax, i)), at(&fixed.bz6, i)))
    }
}

fn increment(digits: &mut [u64], p: u64) -> bool {
    for digit in digits.iter_mut().rev() {
        *digit += 1;
        if *digit != p {
            return true;
        }
        *digit = 0;
    }
    false
}

struct Fixed<'a> {
    search: &'a Search<'a>,
    z: Z,
    az4: Vec<u64>,
    bz6: Vec<u64>,
}

// At the frozen toy primes at most 25 products fit easily in u64.
fn coeff(p: u64, a: &[u64], b: &[u64], i: usize) -> u64 {
    let lo = i.saturating_sub(b.len() - 1);
    let hi = i.min(a.len() - 1);
    (lo..=hi).map(|j| a[j] * b[i - j]).sum::<u64>() % p
}

impl Fixed<'_> {
    fn rhs(&self, x: &X, limit: usize) -> [u64; RHS_LEN] {
        let p = self.search.model.f.p;
        let x = &x[..=self.search.h.x()];
        let mut x2 = [0; 2 * X_LEN - 1];
        for (i, slot) in x2.iter_mut().take(limit + 1).enumerate() {
            *slot = coeff(p, x, x, i);
        }
        let mut rhs = [0; RHS_LEN];
        for (i, slot) in rhs.iter_mut().take(limit + 1).enumerate() {
            *slot = (coeff(p, &x2, x, i) + coeff(p, &self.az4, x, i) + at(&self.bz6, i)) % p;
        }
        rhs
    }

    fn series(&self, x: &X, limit: usize) -> [u64; 2 * X_LEN - 1] {
        let p = self.search.model.f.p;
        let rhs = self.rhs(x, limit);
        let mut y = [0; 2 * X_LEN - 1];
        y[0] = self.search.target.y;
        for k in 1..=limit {
            let known = if k == 1 {
                0
            } else {
                coeff(p, &y[1..k], &y[1..k], k - 2)
            };
            y[k] = (p + rhs[k] - known) * self.search.inv_two_y % p;
        }
        y
    }

    fn recover(&self, x: X) -> Option<Section> {
        let h = self.search.h;
        let f = self.search.model.f;
        let y = self.series(&x, h.y() + 1);
        if y[h.y() + 1] != 0 || !primitive(f, h, &x, &self.z) {
            return None;
        }
        let y = scaled(f, &y[..=h.y()], 1);
        let rhs = self.rhs(&x, 2 * h.y());
        (h.y() + 2..=2 * h.y())
            .all(|k| coeff(f.p, &y[..=h.y()], &y[..=h.y()], k) == rhs[k])
            .then_some(Section { x, y, z: self.z })
    }

    fn complete(&self, mut x: X, stats: &mut Counts) -> Vec<Section> {
        let search = self.search;
        let d = search.h.x();
        let f = search.model.f;
        stats.prefixes += 1;
        x[d] = 0;
        let zero = self.series(&x, 2 * d);
        x[d] = 1;
        let one = self.series(&x, 2 * d);
        let mut linear_root = None;
        for i in search.h.y() + 1..2 * d {
            let slope = f.sub(one[i], zero[i]);
            if slope == 0 {
                if zero[i] != 0 {
                    return vec![];
                }
            } else {
                let root = f.neg(f.mul(f.inv(slope), zero[i]));
                if linear_root.is_some_and(|prev| prev != root) {
                    return vec![];
                }
                linear_root = Some(root);
            }
        }
        let roots = if let Some(root) = linear_root {
            [Some(root), None]
        } else {
            stats.quadratic += 1;
            let a = search.quadratic;
            let b = f.sub(f.sub(one[2 * d], zero[2 * d]), a);
            quadratic_roots(f, a, f.inv(f.mul(2, a)), b, zero[2 * d])
        };
        roots
            .into_iter()
            .flatten()
            .filter_map(|root| {
                stats.verified += 1;
                x[d] = root;
                self.recover(x)
            })
            .collect()
    }
}

#[derive(Default)]
struct Counts {
    prefixes: u64,
    quadratic: u64,
    verified: u64,
}

fn toy() -> String {
    let start = Model::new(5);
    let f = start.f;
    let model = Short {
        f,
        a: start.a,
        b: start.b,
    };
    model.check_geometry();
    let fibre = model.fibre(0);
    let [p, n] = start.planted.map(|super::Section(x, y)| Pt {
        inf: false,
        x: x[0],
        y: y[0],
    });
    let sum = fibre.add(p, n);
    assert!(!sum.inf && sum.y != 0);
    let mut rows = Vec::new();
    for h in [Height(1), Height(2)] {
        let targets = if h.0 == 1 {
            (0..f.p)
                .flat_map(|x| (1..f.p).map(move |y| Pt { inf: false, x, y }))
                .filter(|&q| f.mul(q.y, q.y) == fibre.rhs(q.x) && !fibre.mul(3, q).inf)
                .collect()
        } else {
            vec![p, sum]
        };
        assert!(!targets.is_empty());
        for target in targets {
            let search = Search::new(&model, h, target);
            let (sections, counts) = search.cold(false);
            let (reference, baseline) = search.cold(true);
            assert_eq!(
                sections,
                reference,
                "height {} and target {target:?}",
                h.value()
            );
            assert_eq!(counts.prefixes, f.p.pow((h.x() - 1 + h.0) as u32));
            assert_eq!(baseline.verified, f.p.pow((h.x() + h.0) as u32));
            assert!(sections.iter().all(|section| search.replay(section)));
            if h.0 == 2 && target == sum {
                assert!(sections.contains(&toy_sum(f)), "missing P+N");
            }
            let witnesses = sections
                .iter()
                .map(section_json)
                .collect::<Vec<_>>()
                .join(",");
            rows.push(format!(r#"{{"height":{},"target":[{},{}],"prefixes":{},"quadratic":{},"candidates_checked":{},"reference_tuples":{},"witnesses":[{}]}}"#,
                h.value(), target.x,target.y,counts.prefixes,counts.quadratic,counts.verified,baseline.verified,witnesses));
        }
    }
    format!(
        r#"{{"p":{},"order":{},"rows":[{}]}}"#,
        f.p,
        fibre.count_points(),
        rows.join(",")
    )
}

fn toy_sum(f: Fp) -> Section {
    // U=2w, F=(w²-1)²+(w²-1)U+U², W=w²+1.  Slope(P,N)=(UW-F)/U.
    let [u, t, w] = [vec![2, 2], vec![0, 2, 1], vec![2, 2, 1]];
    let u2 = product(f, &u, &u);
    let t2 = product(f, &t, &t);
    let ut = product(f, &u, &t);
    let form: Vec<_> = (0..5)
        .map(|i| (at(&t2, i) + at(&ut, i) + at(&u2, i)) % f.p)
        .collect();
    let uw = product(f, &u, &w);
    let slope: Vec<_> = (0..5).map(|i| f.sub(at(&uw, i), form[i])).collect();
    let sq = product(f, &slope, &slope);
    let u4 = product(f, &u2, &u2);
    let x: Vec<_> = (0..X_LEN).map(|i| f.sub(sq[i], at(&u4, i))).collect();
    let mx = product(f, &slope, &x);
    let u4f = product(f, &u4, &form);
    let y: Vec<_> = (0..Y_LEN)
        .map(|i| f.neg(f.add(mx[i], at(&u4f, i))))
        .collect();
    let inv = f.inv(2);
    Section {
        x: scaled(f, &x, f.pow(inv, 2)),
        y: scaled(f, &y, f.pow(inv, 3)),
        z: scaled(f, &u, inv),
    }
}

fn section_json(section: &Section) -> String {
    format!(
        r#"{{"x":{:?},"y":{:?},"z":{:?}}}"#,
        section.x, section.y, section.z
    )
}

pub(crate) fn run_higher(path: &str) {
    let toy = toy();
    let fixtures = std::fs::read_to_string(path).expect("read frozen #7004 fixtures");
    let mut output = format!(r#"{{"schema":"smoothness-fp.k3-higher/v1","toy":{toy},"original":["#);
    for (i, line) in fixtures.lines().enumerate() {
        if i != 0 {
            output.push(',');
        }
        original::check_fixture(line, &mut output);
    }
    writeln!(output, "]}}").unwrap();
    print!("{output}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn denominator_at_infinity_and_finite_common_factor() {
        let f = Fp { p: 5 };
        let sum = toy_sum(f);
        assert!(primitive(f, Height(2), &sum.x, &sum.z));
        // The same section pair cannot be padded to a cap with a common zero at infinity.
        let mut truncated = sum.x;
        truncated[8] = 0;
        assert!(!primitive(f, Height(2), &truncated, &sum.z));
        // X(s)=(1+s) and Z(s)=(1+s) have a finite common factor.
        let common_x = scaled(f, &[1, 1], 1);
        assert!(!primitive(f, Height(1), &common_x, &[1, 1, 0]));
    }

    #[test]
    fn original_rank_nine_controls() {
        let rows = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../smoothness_k3_20261206/fixtures.tsv"
        ));
        let mut output = String::new();
        for row in rows.lines() {
            original::check_fixture(row, &mut output);
        }
    }
}
