//! Exact controls on a rank-nine subgroup of a quadratic base change.

use super::{
    div_axpy, div_dot, enumerate_classes, is_prime, linear_system, monomials, normalize,
    pencil_member, pt_to_proj, section_from_phi, Class, CubicGroup, Curve, Fp, PlaneCurve, Proj,
    Pt, DIV_F, DIV_O, INF,
};
use std::collections::HashMap;
use std::fmt::Write;

pub(crate) mod panel;

const CAPS: [i64; 3] = [4, 6, 8];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Direction(u64, u64);

type Quadratic = [u64; 3];

fn discriminant(f: Fp, [a, b, c]: Quadratic) -> u64 {
    f.sub(f.mul(b, b), f.mul(4, f.mul(a, c)))
}

fn quadratic_roots(f: Fp, [a, b, c]: Quadratic) -> Vec<Direction> {
    assert!([a, b, c] != [0, 0, 0]);
    if a == 0 {
        let mut roots = vec![Direction(1, 0)];
        if b != 0 {
            roots.push(Direction(f.mul(f.neg(c), f.inv(b)), 1));
        }
        return roots;
    }
    let Some(root) = f.sqrt(discriminant(f, [a, b, c])) else {
        return vec![];
    };
    let inv = f.inv(f.mul(2, a));
    let x = f.mul(f.sub(root, b), inv);
    if root == 0 {
        return vec![Direction(x, 1)];
    }
    let y = f.mul(f.neg(f.add(root, b)), inv);
    vec![Direction(x.min(y), 1), Direction(x.max(y), 1)]
}

fn resultant(f: Fp, [a, b, c]: Quadratic, [d, e, g]: Quadratic) -> u64 {
    let cross = f.sub(f.mul(a, g), f.mul(c, d));
    f.sub(
        f.mul(cross, cross),
        f.mul(
            f.sub(f.mul(a, e), f.mul(b, d)),
            f.sub(f.mul(b, g), f.mul(c, e)),
        ),
    )
}

fn branch_form(f: Fp, q: Quadratic, r: Quadratic) -> Quadratic {
    let [a, b, c] = q;
    let [d, e, g] = r;
    [
        discriminant(f, q),
        f.sub(
            f.mul(2, f.mul(b, e)),
            f.mul(4, f.add(f.mul(a, g), f.mul(c, d))),
        ),
        discriminant(f, r),
    ]
}

fn smooth(f: Fp, cubic: &PlaneCurve) -> bool {
    // Each fibre is geometrically irreducible. A singular irreducible cubic
    // has just one geometric singular point, so that point would be rational.
    let singular = |q| cubic.grad(&f, q) == (0, 0, 0);
    for x in 0..f.p {
        let [_, c1, c2, c3] = cubic.cubic_in_y(&f, x);
        let fy = [f.mul(3, c3), f.mul(2, c2), c1];
        if fy == [0, 0, 0] {
            if (0..f.p).any(|y| singular(Proj { x, y, z: 1 })) {
                return false;
            }
        } else if quadratic_roots(f, fy)
            .into_iter()
            .any(|Direction(y, v)| v == 1 && singular(Proj { x, y, z: 1 }))
        {
            return false;
        }
        if singular(Proj { x, y: 1, z: 0 }) {
            return false;
        }
    }
    !singular(Proj { x: 1, y: 0, z: 0 })
}

pub(super) struct Fixture {
    pub(super) seed: u64,
    pub(super) curve: Curve,
    pub(super) order: u64,
    pub(super) base: Vec<Pt>,
    pub(super) second: PlaneCurve,
}

impl Fixture {
    pub(super) fn parse(line: &str) -> Self {
        let fields: Vec<u64> = line.split('\t').map(|item| item.parse().unwrap()).collect();
        assert_eq!(fields.len(), 31);
        let [seed, p, a, b, order] = fields[..5].try_into().unwrap();
        assert!(p > 3 && is_prime(p));
        assert!(a < p && b < p && fields[5..].iter().all(|&v| v < p));
        let f = Fp { p };
        let base = fields[5..21]
            .chunks_exact(2)
            .map(|pair| Pt {
                inf: false,
                x: pair[0],
                y: pair[1],
            })
            .chain([INF])
            .collect();
        let second = PlaneCurve {
            d: 3,
            mons: monomials(3),
            coef: fields[21..].to_vec(),
        };
        Self {
            seed,
            curve: Curve { f, a, b },
            order,
            base,
            second,
        }
    }

    pub(super) fn weierstrass(&self) -> PlaneCurve {
        let Curve { f, a, b } = self.curve;
        let mons = monomials(3);
        let coef = mons
            .iter()
            .map(|m| match m {
                (0, 2, 1) => 1,
                (3, 0, 0) => f.neg(1),
                (1, 0, 2) => f.neg(a),
                (0, 0, 3) => f.neg(b),
                _ => 0,
            })
            .collect();
        PlaneCurve { d: 3, mons, coef }
    }
}

pub(super) struct Cover {
    pub(super) slope: u64,
    pub(super) residual: [Pt; 2],
    branch: [Option<u64>; 2],
}

pub(super) fn plant(fixture: &Fixture) -> Cover {
    let f = fixture.curve.f;
    let weierstrass = fixture.weierstrass();
    let points: Vec<_> = fixture.base.iter().copied().map(pt_to_proj).collect();
    let (p, o) = (points[0], points[8]);
    assert!(!fixture.curve.is_singular());
    for (i, &x) in points.iter().enumerate() {
        assert_eq!(weierstrass.eval(&f, x), 0);
        assert_eq!(fixture.second.eval(&f, x), 0);
        assert!(!points[..i].contains(&x));
        for j in 0..i {
            for k in 0..j {
                let (kernel, _, _) = linear_system(&f, 1, &[x, points[j], points[k]], &[1; 3]);
                assert!(kernel.is_empty(), "collinear base triple");
            }
        }
    }
    // A second cubic independent of the smooth member gives nine simple base
    // points, by Bezout. Any reducible pencil member would have a line through
    // three of these points, even over the algebraic closure.
    let pivot = weierstrass.coef.iter().position(|&v| v != 0).unwrap();
    let lead = fixture.second.coef[pivot];
    assert!(weierstrass
        .coef
        .iter()
        .zip(&fixture.second.coef)
        .any(|(&a, &b)| { f.mul(a, lead) != f.mul(b, weierstrass.coef[pivot]) }));
    let first_group = CubicGroup::new(f, &weierstrass, o);
    let second_group = CubicGroup::new(f, &fixture.second, o);
    for slope in 0..f.p {
        if fixture.base[1..8]
            .iter()
            .any(|q| f.sub(q.y, p.y) == f.mul(slope, f.sub(q.x, p.x)))
        {
            continue;
        }
        let direction = Proj {
            x: 1,
            y: slope,
            z: 0,
        };
        let [_, a, b, c] = first_group.binary_cubic_coeffs(p, direction);
        if a == 0 {
            continue;
        }
        let q = [a, b, c];
        let [_, d, e, g] = second_group.binary_cubic_coeffs(p, direction);
        let r = [d, e, g];
        assert_ne!(
            resultant(f, q, r),
            0,
            "line restriction has a common residual root"
        );
        let roots = quadratic_roots(f, q);
        let [x, y] = roots[..] else { continue };
        let branches = quadratic_roots(f, branch_form(f, q, r));
        let [u, v] = branches[..] else { continue };
        let branch = [u, v].map(|Direction(s, t)| (s != 0).then(|| f.mul(t, f.inv(s))));
        if branch
            .iter()
            .any(|&t| !smooth(f, &pencil_member(&f, &weierstrass, &fixture.second, t)))
        {
            continue;
        }
        let residual = [x, y].map(|Direction(s, t)| {
            let point = normalize(&f, first_group.lin(s, p, t, direction));
            assert_eq!(
                point.z, 1,
                "fibre zero meets a nonvertical line only in affine points"
            );
            assert!(!points.contains(&point));
            assert_eq!(f.mul(point.y, point.y), fixture.curve.rhs(point.x));
            Pt {
                inf: false,
                x: point.x,
                y: point.y,
            }
        });
        assert_eq!(
            fixture.curve.add(residual[0], residual[1]),
            fixture.curve.neg(fixture.base[0])
        );
        return Cover {
            slope,
            residual,
            branch,
        };
    }
    panic!(
        "no smooth split cover in fixture {} / {}",
        fixture.seed, f.p
    );
}

pub(super) fn trace_class() -> Class {
    let mut trace: super::Div = [0; 10];
    trace[0] = 1; // H
    trace[1] = -1; // minus E_1
    let trace = div_axpy(&div_axpy(&trace, -2, &DIV_O), -2, &DIV_F);
    assert_eq!(div_dot(&trace, &DIV_O), 0);
    assert_eq!(div_dot(&trace, &DIV_F), 0);
    assert_eq!(div_dot(&trace, &trace), -4);
    section_from_phi(&trace)
}

pub(super) fn inherited_point(fixture: &Fixture, class: &Class) -> Pt {
    // O is a flex on the original target fibre, so the hyperplane class is 3O.
    class.m[..8]
        .iter()
        .zip(&fixture.base)
        .filter(|(m, _)| **m != 0)
        .fold(INF, |sum, (&m, &p)| {
            fixture.curve.add(sum, fixture.curve.mul(-m, p))
        })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Witness {
    branch: usize,
    inherited: usize,
}

#[derive(Clone, Copy)]
struct Branch {
    odd: bool,
    extra_height: i64,
    shift: Pt,
}

impl Branch {
    fn key(self) -> (bool, i64) {
        (self.odd, self.extra_height)
    }
}

struct Inherited {
    point: Pt,
    height: i64,
    odd_height: i64,
}

impl Inherited {
    fn height(&self, branch: Branch) -> i64 {
        (if branch.odd {
            self.odd_height
        } else {
            self.height
        }) + branch.extra_height
    }
}

#[derive(Default)]
struct Image {
    classes: usize,
    covered: usize,
    pairs: u64,
}

impl Image {
    fn observe(&mut self, multiplicity: usize) {
        self.classes += multiplicity;
        self.covered += usize::from(multiplicity != 0);
        let n = multiplicity as u64;
        self.pairs += n * n.saturating_sub(1) / 2;
    }

    fn json(&self) -> String {
        format!(
            r#"{{"classes":{},"covered":{},"colliding_pairs":{}}}"#,
            self.classes, self.covered, self.pairs
        )
    }
}

fn targets(curve: Curve) -> Vec<Pt> {
    let mut targets = vec![INF];
    for x in 0..curve.f.p {
        if let Some(y) = curve.f.sqrt(curve.rhs(x)) {
            targets.push(Pt { inf: false, x, y });
            if y != 0 {
                targets.push(Pt {
                    inf: false,
                    x,
                    y: curve.f.neg(y),
                });
            }
        }
    }
    targets
}

fn run_fixture(out: &mut String, fixture: &Fixture, classes: &[Class], trace: &Class) {
    let cover = plant(fixture);
    let curve = fixture.curve;
    let trace_point = inherited_point(fixture, trace);
    let [r, conjugate] = cover.residual;
    assert_eq!(curve.add(r, conjugate), trace_point);
    let difference = curve.add(r, curve.neg(conjugate));
    assert_ne!(difference, INF);
    let branches = [
        Branch {
            odd: false,
            extra_height: 0,
            shift: INF,
        },
        Branch {
            odd: false,
            extra_height: 8,
            shift: difference,
        },
        Branch {
            odd: false,
            extra_height: 8,
            shift: curve.neg(difference),
        },
        Branch {
            odd: true,
            extra_height: 0,
            shift: r,
        },
        Branch {
            odd: true,
            extra_height: 0,
            shift: conjugate,
        },
    ];
    let inherited: Vec<_> = classes
        .iter()
        .map(|class| {
            let pair = super::height_pairing(class, trace);
            let height = 2 * class.height as i64;
            Inherited {
                point: inherited_point(fixture, class),
                height,
                odd_height: height + 2 * pair + 4,
            }
        })
        .collect();
    let all_targets = targets(curve);
    assert!(is_prime(fixture.order));
    assert_eq!(all_targets.len() as u64, fixture.order);
    write!(out, r#"{{"seed":{},"p":{},"order":{},"slope":{},"earlier_slopes_rejected":{},"branch_fibres":[{},{}],"residual":[[{},{}],[{},{}]],"caps":["#,
        fixture.seed, curve.f.p, fixture.order, cover.slope, cover.slope,
        super::fmt_t(cover.branch[0]), super::fmt_t(cover.branch[1]), r.x, r.y, conjugate.x, conjugate.y).unwrap();
    for (cap_id, cap) in CAPS.into_iter().enumerate() {
        if cap_id != 0 {
            out.push(',');
        }
        let stats = compare(curve, &all_targets, &inherited, &branches, cap);
        assert_eq!(stats.inherited.classes, [241, 241, 2401][cap_id]);
        assert_eq!(stats.orthogonal.classes, [241, 241, 2403][cap_id]);
        assert_eq!(stats.planted.classes, [273, 529, 3587][cap_id]);
        stats.write_json(out, cap);
    }
    out.push_str("]}");
}

#[derive(Default)]
struct Comparison {
    inherited: Image,
    orthogonal: Image,
    planted: Image,
    bucket_entries: usize,
    bucket_group_adds: usize,
    forward_setup_group_adds: usize,
    target_count: usize,
    translated_lookups: usize,
}

impl Comparison {
    fn write_json(&self, out: &mut String, cap: i64) {
        write!(out, concat!(
            r#"{{"cap":{},"inherited":{},"orthogonal":{},"planted":{},"targets_checked":{},""#,
            r#"forward_setup_shift_adds":{},"forward_query_lookups":{},"bucket_setup_witness_entries":{},""#,
            r#"bucket_query_shift_adds":{},"bucket_query_lookups":{}}}"#),
            cap, self.inherited.json(), self.orthogonal.json(), self.planted.json(), self.target_count,
            self.forward_setup_group_adds, self.target_count, self.bucket_entries,
            self.bucket_group_adds, self.translated_lookups).unwrap();
    }
}

fn compare(
    curve: Curve,
    targets: &[Pt],
    inherited: &[Inherited],
    branches: &[Branch],
    cap: i64,
) -> Comparison {
    type Bucket = HashMap<Pt, Vec<usize>>;
    let mut result = Comparison {
        target_count: targets.len(),
        ..Comparison::default()
    };
    let mut forward: HashMap<Pt, Vec<Witness>> = HashMap::new();
    for (index, &branch) in branches.iter().enumerate() {
        for (id, item) in inherited.iter().enumerate() {
            if item.height(branch) <= cap {
                let point = if branch.shift == INF {
                    item.point
                } else {
                    result.forward_setup_group_adds += 1;
                    curve.add(item.point, branch.shift)
                };
                forward.entry(point).or_default().push(Witness {
                    branch: index,
                    inherited: id,
                });
            }
        }
    }
    let mut buckets: HashMap<(bool, i64), Bucket> = HashMap::new();
    for &branch in branches {
        buckets.entry(branch.key()).or_insert_with(|| {
            let mut bucket = Bucket::new();
            for (id, item) in inherited.iter().enumerate() {
                if item.height(branch) <= cap {
                    bucket.entry(item.point).or_default().push(id);
                    result.bucket_entries += 1;
                }
            }
            bucket
        });
    }
    let inverted: Vec<_> = branches
        .iter()
        .map(|branch| curve.neg(branch.shift))
        .collect();
    for &target in targets {
        let mut recovered = Vec::new();
        for (index, &branch) in branches.iter().enumerate() {
            let bucket = &buckets[&branch.key()];
            if bucket.is_empty() {
                continue;
            }
            let translated = if branch.shift == INF {
                target
            } else {
                result.bucket_group_adds += 1;
                curve.add(target, inverted[index])
            };
            result.translated_lookups += 1;
            if let Some(ids) = bucket.get(&translated) {
                for &id in ids {
                    let item = &inherited[id];
                    assert!(item.height(branch) <= cap);
                    assert_eq!(curve.add(item.point, branch.shift), target);
                    recovered.push(Witness {
                        branch: index,
                        inherited: id,
                    });
                }
            }
        }
        let expected = forward.get(&target).map_or(&[][..], Vec::as_slice);
        assert_eq!(recovered, expected, "witness sets disagree for {target:?}");
        result
            .inherited
            .observe(recovered.iter().filter(|w| w.branch == 0).count());
        result
            .orthogonal
            .observe(recovered.iter().filter(|w| !branches[w.branch].odd).count());
        result.planted.observe(recovered.len());
    }
    assert_eq!(forward.len(), result.planted.covered);
    result
}

pub(super) fn run(path: &str) {
    let fixtures = std::fs::read_to_string(path).expect("read frozen K3 fixtures");
    let classes = enumerate_classes(20, 6);
    assert_eq!(classes.len(), 9121);
    let trace = trace_class();
    let mut out = String::from("{\"schema\":\"smoothness-fp.k3-preimage/v1\",\"instances\":[\n");
    for (index, line) in fixtures.lines().enumerate() {
        if index != 0 {
            out.push_str(",\n");
        }
        run_fixture(&mut out, &Fixture::parse(line), &classes, &trace);
    }
    println!("{out}\n]}}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projective_branches_and_shared_roots() {
        let f = Fp { p: 11 };
        let q = [1, 0, 1];
        let r = [0, 1, 0];
        assert_eq!(quadratic_roots(f, q), []);
        assert_eq!(quadratic_roots(f, r), [Direction(1, 0), Direction(0, 1)]);
        assert_eq!(quadratic_roots(f, [1, 2, 1]), [Direction(10, 1)]);
        assert_ne!(resultant(f, q, r), 0);
        assert_eq!(resultant(f, [1, 0, 0], r), 0);
        let branches = quadratic_roots(f, branch_form(f, q, r));
        assert_eq!(branches, [Direction(5, 1), Direction(6, 1)]);
    }
}
