//! Deterministic input to the arithmetic and low-height certificates.
use super::*;
const FIXTURES: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../../smoothness_k3_20261206/fixtures.tsv"
));

fn eval(f: Fp, a: &[u64], t: u64) -> u64 {
    a.iter().rev().fold(0, |v, &x| f.add(f.mul(v, t), x))
}
fn interpolate(f: Fp, samples: &[(u64, u64)]) -> Vec<u64> {
    let mut coeff = vec![0; samples.len()];
    let mut basis = vec![1];
    for &(t, value) in samples {
        let scale = f.mul(f.sub(value, eval(f, &coeff, t)), f.inv(eval(f, &basis, t)));
        for (dst, &c) in coeff.iter_mut().zip(&basis) {
            *dst = f.add(*dst, f.mul(c, scale));
        }
        basis.push(0);
        for i in (1..basis.len()).rev() {
            basis[i] = f.sub(basis[i - 1], f.mul(t, basis[i]));
        }
        basis[0] = f.neg(f.mul(t, basis[0]));
    }
    coeff
}

fn invariants(f: Fp, cubic: &PlaneCurve) -> (u64, u64) {
    let [c3, q2, c2, l1, q1, c1, zero, l0, q0, c0]: [u64; 10] = cubic.coef[..].try_into().unwrap();
    assert_eq!(zero, 0);
    let [c3, q2, c2, l1, q1, c1, l0, q0, c0] = [c3, q2, c2, l1, q1, c1, l0, q0, c0].map(i128::from);
    let a = q2 * q2 - 4 * l1 * c3;
    let b = 2 * q2 * q1 - 4 * (l0 * c3 + l1 * c2);
    let c = q1 * q1 + 2 * q2 * q0 - 4 * (l0 * c2 + l1 * c1);
    let d = 2 * q1 * q0 - 4 * (l0 * c1 + l1 * c0);
    let e = q0 * q0 - 4 * l0 * c0;
    let i = 12 * a * e - 3 * b * d + c * c;
    let j = 72 * a * c * e + 9 * b * c * d - 27 * a * d * d - 27 * b * b * e - 2 * c * c * c;
    let div = |v: i128, n| f.mul((-v).rem_euclid(f.p as i128) as u64, f.inv(n));
    (div(i, 3), div(j, 27))
}

struct Model {
    fixture: Fixture,
    cover: Cover,
    a: Vec<u64>,
    b: Vec<u64>,
    d: Quadratic,
}

impl Model {
    fn new(line: &str) -> Self {
        let fixture = Fixture::parse(line);
        let f = fixture.curve.f;
        let cover = plant(&fixture);
        let first = fixture.weierstrass();
        let at = |t| invariants(f, &pencil_member(&f, &first, &fixture.second, Some(t)));
        let a = interpolate(f, &(0..5).map(|t| (t, at(t).0)).collect::<Vec<_>>());
        let b = interpolate(f, &(0..7).map(|t| (t, at(t).1)).collect::<Vec<_>>());
        let restrict = |cubic| {
            let group = CubicGroup::new(f, cubic, pt_to_proj(INF));
            let [_, x, y, z] = group.binary_cubic_coeffs(
                pt_to_proj(fixture.base[0]),
                Proj {
                    x: 1,
                    y: cover.slope,
                    z: 0,
                },
            );
            [x, y, z]
        };
        let d = branch_form(f, restrict(&first), restrict(&fixture.second));
        assert_eq!(invariants(f, &fixture.second), (a[4], b[6]));
        assert_eq!(
            d[0],
            f.pow(f.sub(cover.residual[0].x, cover.residual[1].x), 2)
        );
        Self {
            fixture,
            cover,
            a,
            b,
            d,
        }
    }
    fn print(&self) {
        let p = self.fixture.curve.f.p;
        print!("{p}");
        for c in self.a.iter().chain(&self.b).chain(&self.d) {
            print!(" {c}");
        }
        println!();
    }
}

fn rows(dir: &str, i: usize) -> Vec<i128> {
    (1..=11)
        .step_by(2)
        .flat_map(|power| {
            let path = format!("{dir}/row-{i}-{power}");
            let raw = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
            let v: Vec<i128> = raw.split_whitespace().map(|s| s.parse().unwrap()).collect();
            assert_eq!(v.len(), 6, "{path}");
            v
        })
        .collect()
}
pub(crate) fn run() {
    let args: Vec<_> = std::env::args().skip(2).collect();
    for (index, line) in FIXTURES.lines().enumerate() {
        let i = index + 1;
        let model = Model::new(line);
        match args.as_slice() {
            [mode] if mode == "models" => model.print(),
            [mode] if mode == "hunt" => {
                if matches!(i, 2 | 7) {
                    hunt::run(&model, &Geometry::new(&model), i)
                }
            }
            [mode, dir] if mode == "rank" => {
                model.rank(&rows(dir, i));
            }
            [mode,dir,old,output] if mode=="top" => {
                if matches!(i,4|5|7|8) {
                    let (rank,d)=model.rank(&rows(dir,i));
                    profile::cover::fibres::uncapped::three::triples::top::run(i,&model,rank,d,old,output);
                }
            }
            [mode,dir,old,output] if mode=="pairfree" => {
                if matches!(i,4|5|7|8) {
                    let (rank,d)=model.rank(&rows(dir,i));
                    profile::cover::fibres::uncapped::three::two::free::run(i,&model,rank,d,old,output);
                }
            }
            [mode,dir,old,output] if mode=="triples" => {
                if matches!(i,4|5|7|8) {
                    let (rank,d)=model.rank(&rows(dir,i));
                    profile::cover::fibres::uncapped::three::triples::run(i,&model,rank,d,old,output);
                }
            }
            [mode,dir,old,output] if mode=="two" => {
                if matches!(i,4|5|7|8) {
                    let (rank,d)=model.rank(&rows(dir,i));
                    profile::cover::fibres::uncapped::three::two::run(i,&model,rank,d,old,output);
                }
            }
            [mode,dir,old,output] if mode=="three" => {
                if matches!(i,4|5|7|8) {
                    let (rank,d)=model.rank(&rows(dir,i));
                    profile::cover::fibres::uncapped::three::run(i,&model,rank,d,old,output);
                }
            }
            [mode,dir,records,output] if mode=="unrestricted" => {
                if matches!(i,4|5|7|8) {
                    let (rank,d)=model.rank(&rows(dir,i));
                    profile::cover::fibres::uncapped::unrestricted::run(i,&model,rank,d,records,output);
                }
            }
            [mode,dir,old,output] if mode=="dictionary" => {
                if matches!(i,4|5|7|8) {
                    let (rank,d)=model.rank(&rows(dir,i));
                    profile::cover::fibres::uncapped::dictionary::run(i,&model,rank,d,old,output);
                }
            }
            [mode,dir,old,output] if mode=="uncapped" => {
                if matches!(i,4|5|7|8) {
                    let (rank,d)=model.rank(&rows(dir,i));
                    profile::cover::fibres::uncapped::run(i,&model,rank,d,old,output);
                }
            }
            [mode, dir, output] if matches!(mode.as_str(), "labels" | "fibres") => {
                let (rank, d) = model.rank(&rows(dir, i));
                profile::cover::fibres::run(i, &model, rank, d, output, mode=="labels");
            }
            [mode, dir, output] if mode == "cover" => {
                let (rank, d) = model.rank(&rows(dir, i));
                profile::cover::run(i, &model, rank, d, output);
            }
            [mode, dir, output] if mode == "profiles" => {
                let (rank, d) = model.rank(&rows(dir, i));
                profile::record(i, &model, rank, d, output);
            }
            _ => panic!(
                "--k3-panel models | hunt | rank ROWS | profiles ROWS OUTPUT | cover ROWS OUTPUT | labels ROWS OUTPUT | fibres ROWS OUTPUT | uncapped ROWS PREVIOUS OUTPUT | dictionary ROWS PREVIOUS OUTPUT | unrestricted ROWS RECORDS OUTPUT | three ROWS UNCAPPED OUTPUT | two ROWS UNCAPPED OUTPUT | triples ROWS TWO OUTPUT | pairfree ROWS TWO OUTPUT | top ROWS PAIRFREE OUTPUT"
            ),
        }
    }
}

fn divide(x: i128, n: i128, m: i128) -> i128 {
    let r = x.rem_euclid(m);
    (0..n).map(|i| r + i * m).find(|v| v % n == 0).unwrap() / n
}

fn modular_product(x: i128, y: i128, m: i128) -> i128 {
    let base = 1i128 << 40;
    ((x * (y / base) % m) * base + x * (y % base)) % m
}

impl Model {
    fn character_sum(&self) -> i128 {
        let f = self.fixture.curve.f;
        let symbols = (0..f.p).map(|v| f.legendre(v) as i64).collect::<Vec<_>>();
        let mut total = 0i64;
        for t in 0..=f.p {
            let coefficient = |a: &[u64]| {
                if t == f.p {
                    *a.last().unwrap()
                } else {
                    eval(f, a, t)
                }
            };
            let (a, b, d) = (
                coefficient(&self.a),
                coefficient(&self.b),
                coefficient(&self.d),
            );
            let mut sum = 0;
            for x in 0..f.p {
                sum += symbols[((x * x * x + a * x + b) % f.p) as usize];
            }
            total += sum * symbols[d as usize];
        }
        total as i128
    }

    fn rank(&self, rows: &[i128]) -> (usize, i128) {
        let p = self.fixture.curve.f.p as i128;
        let m = p.pow(6);
        assert_eq!(rows.len(), 36);
        assert!(rows.iter().all(|&v| (0..m).contains(&v)));
        // Newton forward differences lift the character modulo p^6.
        let mut sums = [0; 6];
        for n in 0..6 {
            let mut column: [i128; 6] = std::array::from_fn(|i| rows[6 * i + n]);
            for (i, c) in [1, -2, 6, -20, 70, -252].into_iter().enumerate() {
                sums[n] = (sums[n] + divide(c * column[0], 4i128.pow(i as u32), m)) % m;
                for j in 0..5 - i {
                    column[j] = column[j + 1] - column[j];
                }
            }
        }
        assert_eq!(sums[0], self.character_sum().rem_euclid(m));
        let mut coeff = [1i128; 7];
        for n in 1..=6 {
            let total = (1..=n)
                .map(|j| modular_product(coeff[n - j], sums[j - 1], m))
                .sum::<i128>();
            coeff[n] = divide(-total, n as i128, m);
        }
        let mut normalized = vec![0; 13];
        normalized[0] = p;
        for i in 1..6 {
            let c = (coeff[i] + m / 2) % m - m / 2;
            let bound = [1, 12, 66, 220, 495, 792][i] * p.pow(i as u32);
            assert!(c.abs() <= bound && bound < m - c.abs());
            let scale = p.pow(i as u32 - 1);
            assert_eq!(c % scale, 0);
            normalized[i] = c / scale;
        }
        // The known line difference supplies a root at z=1. Positive
        // reciprocity therefore fixes the centre, negative forces zero.
        let central = -2 * normalized[..6].iter().sum::<i128>();
        let positive = (central * p.pow(5)).rem_euclid(m) == coeff[6];
        let negative = coeff[6] == 0;
        assert_ne!(
            positive, negative,
            "ambiguous or inconsistent functional equation"
        );
        let sign = if positive { 1 } else { -1 };
        if positive {
            normalized[6] = central;
        }
        for i in 0..6 {
            normalized[12 - i] = sign * normalized[i];
        }
        let mut quotient = normalized.clone();
        let mut rank = 8;
        while quotient.iter().sum::<i128>() == 0 {
            rank += 1;
            quotient.pop();
            for j in 1..quotient.len() {
                quotient[j] += quotient[j - 1];
            }
        }
        let determinant = quotient.iter().sum::<i128>();
        assert!(rank >= 9 && determinant > 0);
        println!(
            "{} {p} rank={rank} product={determinant} normalized={normalized:?}",
            self.fixture.seed
        );
        (rank, determinant)
    }
}

use crate::intrinsic::{
    gcd_degree,
    higher::{
        original::{certificate, Pencil},
        Short,
    },
};
type Integral = (Vec<u64>, Vec<u64>);
fn value(f: Fp, q: &Integral, s: u64) -> Pt {
    Pt {
        inf: false,
        x: eval(f, &q.0, s),
        y: eval(f, &q.1, s),
    }
}
fn pairing(f: Fp, q: &Integral, r: &Integral) -> i32 {
    let diff = |a: &[u64], b: &[u64]| {
        a.iter()
            .zip(b)
            .map(|(&v, &w)| f.sub(v, w))
            .collect::<Vec<_>>()
    };
    let (x, y) = (diff(&q.0, &r.0), diff(&q.1, &r.1));
    let order = |v: &[u64]| v.iter().rev().take_while(|&&x| x == 0).count();
    2 - (order(&x).min(order(&y)) + gcd_degree(f, x, y)) as i32
}

struct Geometry {
    short: Short,
    alpha: Quadratic,
    beta: Quadratic,
    roots: Vec<Integral>,
    line: Integral,
    other: Integral,
}

impl Geometry {
    fn new(m: &Model) -> Self {
        let fixture = &m.fixture;
        let f = fixture.curve.f;
        let pencil = Pencil::new(fixture, &m.cover);
        let short = pencil.short();
        short.check_geometry();
        let r = m.cover.residual[0];
        let shift = f.sub(r.x, fixture.base[0].x);
        let restrict = |cubic| {
            let group = CubicGroup::new(f, cubic, pt_to_proj(INF));
            let [_, x, y, z] = group.binary_cubic_coeffs(
                pt_to_proj(fixture.base[0]),
                Proj {
                    x: 1,
                    y: m.cover.slope,
                    z: 0,
                },
            );
            [
                eval(f, &[x, y, z], shift),
                f.add(y, f.mul(2, f.mul(z, shift))),
                z,
            ]
        };
        let alpha = restrict(&fixture.second);
        let beta = restrict(&fixture.weierstrass());
        assert_eq!(m.d, branch_form(f, beta, alpha));
        assert_eq!(gcd_degree(f, alpha.to_vec(), beta.to_vec()), 0);
        // Sample the eight fixed points, the line, and the other root of beta+t alpha.
        let mut samples = vec![vec![]; 10];
        for s in 0..f.p {
            let a = eval(f, &alpha, s);
            if a == 0 || short.fibre(s).is_singular() {
                continue;
            }
            let t = f.mul(f.neg(eval(f, &beta, s)), f.inv(a));
            assert_eq!(eval(f, &short.a, s), f.mul(f.pow(a, 4), eval(f, &m.a, t)));
            assert_eq!(eval(f, &short.b, s), f.mul(f.pow(a, 6), eval(f, &m.b, t)));
            let lead = f.add(beta[2], f.mul(t, alpha[2]));
            if lead == 0 {
                continue;
            }
            let sum = f.mul(f.neg(f.add(beta[1], f.mul(t, alpha[1]))), f.inv(lead));
            let other = f.sub(sum, s);
            let diag = |u| Proj {
                x: f.add(r.x, u),
                y: f.add(r.y, f.mul(m.cover.slope, u)),
                z: 1,
            };
            for (i, pts) in samples.iter_mut().enumerate() {
                let u = if i == 9 { other } else { s };
                let pt = if i < 8 {
                    pt_to_proj(fixture.base[i])
                } else {
                    diag(u)
                };
                if let Some(mut q) = pencil.map(u, pt) {
                    let factor = f.mul(a, f.inv(eval(f, &alpha, u)));
                    q.x = f.mul(q.x, f.pow(factor, 2));
                    q.y = f.mul(q.y, f.pow(factor, 3));
                    assert_eq!(f.pow(q.y, 2), short.fibre(s).rhs(q.x));
                    pts.push((s, q));
                }
            }
            if samples.iter().all(|v| v.len() >= 16) {
                break;
            }
        }
        let mut roots = samples
            .iter()
            .map(|v| {
                let [x, y, _] = certificate(&short, 4, v);
                (x, y)
            })
            .collect::<Vec<_>>();
        let other = roots.pop().unwrap();
        let line = roots.pop().unwrap();
        assert_eq!(pairing(f, &line, &other), 0);
        for (i, q) in roots.iter().enumerate() {
            for v in &roots[..i] {
                assert_eq!(pairing(f, q, v), 2);
            }
            for v in [&line, &other] {
                assert_eq!(pairing(f, q, v), if i == 0 { 1 } else { 2 });
            }
        }
        let scale = f.mul(2, alpha[0]);
        for (q, base) in roots
            .iter()
            .chain([&line, &other])
            .zip(fixture.base[..8].iter().chain(&m.cover.residual))
        {
            let v = value(f, q, 0);
            assert_eq!(v.x, f.mul(f.pow(scale, 2), base.x));
            assert_eq!(v.y, f.mul(f.pow(scale, 3), base.y));
        }
        assert_eq!(short.fibre(0).count_points(), fixture.order);
        Self {
            short,
            alpha,
            beta,
            roots,
            line,
            other,
        }
    }
}
mod hunt;
mod parity;

type Triple = [Vec<u64>; 3];
fn affine(f: Fp, p: &Triple, s: u64) -> Pt {
    let z = eval(f, &p[2], s);
    if z == 0 {
        return INF;
    }
    let inv = f.inv(z);
    Pt {
        inf: false,
        x: f.mul(eval(f, &p[0], s), f.pow(inv, 2)),
        y: f.mul(eval(f, &p[1], s), f.pow(inv, 3)),
    }
}

fn integral_pair(f: Fp, p: &Triple, q: &Integral) -> i32 {
    let [x, y, z] = p;
    let z2 = crate::intrinsic::product(f, z, z);
    let z3 = crate::intrinsic::product(f, z, &z2);
    let diff = |a: &[u64], b: &[u64], d: &[u64]| {
        a.iter()
            .zip(crate::intrinsic::product(f, b, d))
            .map(|(&x, y)| f.sub(x, y))
            .collect::<Vec<_>>()
    };
    let (dx, dy) = (diff(x, &q.0, &z2), diff(y, &q.1, &z3));
    let order = |v: &[u64]| v.iter().rev().take_while(|&&x| x == 0).count();
    1 + z.len() as i32 - (order(&dx).min(order(&dy)) + gcd_degree(f, dx, dy)) as i32
}

const AN: [i32; 8] = [1, 2, 2, 2, 2, 2, 2, 2];
struct Extra {
    p: Triple,
    g: [i32; 8],
    norm: i32,
    cross: i32,
}
impl Extra {
    fn new(m: &Model, g: &Geometry, i: usize) -> Option<Self> {
        let f = g.short.f;
        let p = match i {
            1 => {
                let q = (
                    vec![201, 386, 716, 716, 7],
                    vec![359, 129, 833, 47, 351, 870, 195],
                );
                certificate(
                    &g.short,
                    4,
                    &(0..25).map(|s| (s, value(f, &q, s))).collect::<Vec<_>>(),
                )
            }
            2 | 7 => hunt::lift(m, g, i),
            _ => return None,
        };
        let h = p[0].len() as i32 - 1;
        let inner = |q: &Integral| integral_pair(f, &p, q);
        let gs: [i32; 8] = std::array::from_fn(|i| inner(&g.roots[i]));
        let sum = gs.iter().sum::<i32>();
        assert_eq!(sum % 3, 0);
        let norm = 2 * h - gs.iter().map(|v| v * v).sum::<i32>() + (sum / 3).pow(2);
        let cross = inner(&g.line) - inner(&g.other);
        assert_eq!(
            inner(&g.line) + inner(&g.other),
            AN.iter().zip(gs).map(|(a, b)| a * b).sum::<i32>() - 5 * sum / 3
        );
        println!("fixture={i} height={h} g={gs:?} norm={norm} cross={cross} S={p:?}");
        Some(Self {
            p,
            g: gs,
            norm,
            cross,
        })
    }
}
mod profile;
