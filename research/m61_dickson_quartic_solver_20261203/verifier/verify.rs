//! Independent exact toy verifier for the Dickson-quartic solver panel.
//!
//! Compile: rustc -O -D warnings verify.rs -o verify
//! Run:     verify PRODUCER.tsv [MORE_PRODUCER.tsv ...]
//!          verify --partial PRODUCER.tsv [MORE_PRODUCER.tsv ...]
//!
//! No producer arithmetic, Gröbner output, or Rust crate is imported. For each
//! public p/B cell, this program scans the field for D_B roots, lifts every
//! rational column, enumerates all signed distinct-column four-sums, and
//! compares the complete target truth set with the producer's recovered leaves.

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Clone, Copy, Debug)]
struct Field {
    p: u64,
}

impl Field {
    fn add(self, a: u64, b: u64) -> u64 {
        let z = a + b;
        if z >= self.p {
            z - self.p
        } else {
            z
        }
    }

    fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    fn mul(self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    fn pow(self, mut a: u64, mut n: u64) -> u64 {
        let mut z = 1;
        while n != 0 {
            if n & 1 != 0 {
                z = self.mul(z, a);
            }
            a = self.mul(a, a);
            n >>= 1;
        }
        z
    }

    fn inv(self, a: u64) -> u64 {
        assert_ne!(a, 0);
        self.pow(a, self.p - 2)
    }

    fn rhs(self, x: u64) -> u64 {
        self.add(
            self.sub(self.mul(self.mul(x, x), x), self.mul(3, x)),
            40 % self.p,
        )
    }

    fn on_curve(self, q: Point) -> bool {
        q.x < self.p && q.y < self.p && self.mul(q.y, q.y) == self.rhs(q.x)
    }

    fn point_add(self, a: Option<Point>, b: Option<Point>) -> Option<Point> {
        let (Some(a), Some(b)) = (a, b) else {
            return a.or(b);
        };
        if a.x == b.x && self.add(a.y, b.y) == 0 {
            return None;
        }
        let slope = if a.x == b.x {
            self.mul(
                self.sub(self.mul(3, self.mul(a.x, a.x)), 3 % self.p),
                self.inv(self.mul(2, a.y)),
            )
        } else {
            self.mul(self.sub(b.y, a.y), self.inv(self.sub(b.x, a.x)))
        };
        let x = self.sub(self.sub(self.mul(slope, slope), a.x), b.x);
        let y = self.sub(self.mul(slope, self.sub(a.x, x)), a.y);
        let q = Point { x, y };
        assert!(self.on_curve(q), "independent group law left curve");
        Some(q)
    }

    fn sum(self, points: &[Point; 4]) -> Option<Point> {
        points
            .iter()
            .copied()
            .fold(None, |acc, point| self.point_add(acc, Some(point)))
    }

    fn dickson(self, x: u64, b: u64) -> u64 {
        let mut d = x;
        for _ in 0..b.trailing_zeros() {
            d = self.sub(self.mul(d, d), 2);
        }
        d
    }

    fn square_mod_quartic(self, v: &[u64; 4], q: &[u64; 4]) -> [u64; 4] {
        let mut product = [0; 7];
        for i in 0..4 {
            for j in 0..4 {
                product[i + j] = self.add(product[i + j], self.mul(v[i], v[j]));
            }
        }
        for k in (4..=6).rev() {
            let c = product[k];
            for (j, coeff) in q.iter().enumerate() {
                product[k - 4 + j] = self.sub(product[k - 4 + j], self.mul(c, *coeff));
            }
        }
        [product[0], product[1], product[2], product[3]]
    }

    fn dickson_remainder(self, b: u64, q: &[u64; 4]) -> [u64; 4] {
        let mut r = [0, 1, 0, 0];
        for _ in 0..b.trailing_zeros() {
            r = self.square_mod_quartic(&r, q);
            r[0] = self.sub(r[0], 2);
        }
        r
    }

    fn quartic(self, target: Point, a: u64, b: u64, v: u64) -> ([u64; 4], u64) {
        let r = target.x;
        let s = target.y;
        let c = self.sub(
            self.mul(s, self.add(r, v)),
            self.add(self.mul(a, self.mul(r, r)), self.mul(b, r)),
        );
        let q3 = self.sub(self.add(r, self.mul(2, v)), self.mul(a, a));
        let q2 = self.sub(
            self.sub(self.add(self.mul(r, q3), self.mul(v, v)), 3),
            self.mul(2, self.mul(a, b)),
        );
        let q1 = self.sub(
            self.sub(
                self.add(self.sub(self.mul(r, q2), self.mul(6, v)), 40 % self.p),
                self.mul(b, b),
            ),
            self.mul(2, self.mul(a, c)),
        );
        let q0 = self.sub(
            self.add(
                self.sub(self.mul(r, q1), self.mul(3, self.mul(v, v))),
                self.mul(80 % self.p, v),
            ),
            self.mul(2, self.mul(b, c)),
        );
        ([q0, q1, q2, q3], c)
    }

    fn monic_from_roots(self, xs: &[u64; 4]) -> [u64; 4] {
        let mut coeff = [0; 5];
        coeff[0] = 1;
        let mut degree = 0;
        for &x in xs {
            let mut next = [0; 5];
            for i in 0..=degree {
                next[i] = self.sub(next[i], self.mul(coeff[i], x));
                next[i + 1] = self.add(next[i + 1], coeff[i]);
            }
            coeff = next;
            degree += 1;
        }
        assert_eq!(coeff[4], 1);
        [coeff[0], coeff[1], coeff[2], coeff[3]]
    }

    fn eval_quartic(self, q: &[u64; 4], x: u64) -> u64 {
        let mut z = 1;
        for &coefficient in q.iter().rev() {
            z = self.add(self.mul(z, x), coefficient);
        }
        z
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2;
    while d <= n / d {
        if n % d == 0 {
            return false;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    true
}

#[derive(Clone, Debug)]
struct Column {
    x: u64,
    ys: Vec<u64>,
}

#[derive(Debug)]
struct Truth {
    f: Field,
    roots: BTreeSet<u64>,
    columns: Vec<Column>,
    curve_order: u64,
    tuples: u64,
    by_sum: BTreeMap<Option<Point>, BTreeSet<[Point; 4]>>,
}

fn build_truth(p: u64, b: u64) -> Result<Truth, String> {
    // The protocol cells are tiny. Bound a malformed producer input before
    // enumerating the full field or O(B^4) signed tuples.
    if p > 1_000_000 || !is_prime(p) || p % 4 != 3 {
        return Err(format!("unsupported toy prime {p}"));
    }
    if !(4..=16).contains(&b) || !b.is_power_of_two() {
        return Err(format!("unsupported Dickson degree {b}"));
    }
    let f = Field { p };
    if 43_092 % p == 0 || (p + 1) % (4 * b) != 0 {
        return Err(format!(
            "singular curve or incompatible Dickson degree p={p} B={b}"
        ));
    }
    let mut roots = BTreeSet::new();
    let mut columns = Vec::new();
    let mut curve_order = 1;
    for x in 0..p {
        let z = f.rhs(x);
        curve_order += if z == 0 {
            1
        } else if f.pow(z, (p - 1) / 2) == 1 {
            2
        } else {
            0
        };
        if f.dickson(x, b) != 0 {
            continue;
        }
        roots.insert(x);
        if z == 0 {
            columns.push(Column { x, ys: vec![0] });
        } else if f.pow(z, (p - 1) / 2) == 1 {
            let y = f.pow(z, (p + 1) / 4);
            if f.mul(y, y) != z {
                return Err(format!("sqrt replay failed p={p} x={x}"));
            }
            let mut ys = vec![y, f.sub(0, y)];
            ys.sort_unstable();
            columns.push(Column { x, ys });
        }
    }
    if roots.len() != b as usize {
        return Err(format!(
            "p={p} B={b}: expected {b} Dickson roots, found {}",
            roots.len()
        ));
    }
    let mut by_sum: BTreeMap<Option<Point>, BTreeSet<[Point; 4]>> = BTreeMap::new();
    let mut tuples = 0;
    for i in 0..columns.len() {
        for j in i + 1..columns.len() {
            for k in j + 1..columns.len() {
                for l in k + 1..columns.len() {
                    let cs = [&columns[i], &columns[j], &columns[k], &columns[l]];
                    for &y0 in &cs[0].ys {
                        for &y1 in &cs[1].ys {
                            for &y2 in &cs[2].ys {
                                for &y3 in &cs[3].ys {
                                    let points = [
                                        Point { x: cs[0].x, y: y0 },
                                        Point { x: cs[1].x, y: y1 },
                                        Point { x: cs[2].x, y: y2 },
                                        Point { x: cs[3].x, y: y3 },
                                    ];
                                    by_sum.entry(f.sum(&points)).or_default().insert(points);
                                    tuples += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(Truth {
        f,
        roots,
        columns,
        curve_order,
        tuples,
        by_sum,
    })
}

#[derive(Debug)]
struct Solution {
    a: u64,
    b: u64,
    v: u64,
    q: [u64; 4],
    points: [Point; 4],
    valid: bool,
}

#[derive(Debug)]
struct Case {
    id: String,
    p: u64,
    b: u64,
    target: Point,
    verdict: String,
    timed_out: bool,
    solution_count: usize,
    solutions: Vec<Solution>,
}

#[derive(Clone, Copy)]
struct Spec {
    id: &'static str,
    p: u64,
    b: u64,
    target: Point,
    columns: usize,
    curve_order: u64,
    distinct_sums: usize,
    has_witness: bool,
}

const MANIFEST: [Spec; 13] = [
    Spec {
        id: "p367_b4_pos",
        p: 367,
        b: 4,
        target: Point { x: 26, y: 350 },
        columns: 4,
        curve_order: 399,
        distinct_sums: 16,
        has_witness: true,
    },
    Spec {
        id: "p367_b4_miss",
        p: 367,
        b: 4,
        target: Point { x: 4, y: 183 },
        columns: 4,
        curve_order: 399,
        distinct_sums: 16,
        has_witness: false,
    },
    Spec {
        id: "p8191_b4_miss",
        p: 8191,
        b: 4,
        target: Point { x: 0, y: 2791 },
        columns: 2,
        curve_order: 8024,
        distinct_sums: 0,
        has_witness: false,
    },
    Spec {
        id: "p8191_b8_pos",
        p: 8191,
        b: 8,
        target: Point { x: 6414, y: 4782 },
        columns: 5,
        curve_order: 8024,
        distinct_sums: 80,
        has_witness: true,
    },
    Spec {
        id: "p8191_b8_miss",
        p: 8191,
        b: 8,
        target: Point { x: 0, y: 2791 },
        columns: 5,
        curve_order: 8024,
        distinct_sums: 80,
        has_witness: false,
    },
    Spec {
        id: "p8191_b8_legacy",
        p: 8191,
        b: 8,
        target: Point { x: 5653, y: 7768 },
        columns: 5,
        curve_order: 8024,
        distinct_sums: 80,
        has_witness: true,
    },
    Spec {
        id: "p8191_b16_pos",
        p: 8191,
        b: 16,
        target: Point { x: 8109, y: 7732 },
        columns: 9,
        curve_order: 8024,
        distinct_sums: 1894,
        has_witness: true,
    },
    Spec {
        id: "p8191_b16_miss",
        p: 8191,
        b: 16,
        target: Point { x: 1, y: 1857 },
        columns: 9,
        curve_order: 8024,
        distinct_sums: 1894,
        has_witness: false,
    },
    Spec {
        id: "p131071_b4_miss",
        p: 131071,
        b: 4,
        target: Point { x: 0, y: 49533 },
        columns: 3,
        curve_order: 131017,
        distinct_sums: 0,
        has_witness: false,
    },
    Spec {
        id: "p131071_b8_pos",
        p: 131071,
        b: 8,
        target: Point {
            x: 108224,
            y: 47405,
        },
        columns: 4,
        curve_order: 131017,
        distinct_sums: 16,
        has_witness: true,
    },
    Spec {
        id: "p131071_b8_miss",
        p: 131071,
        b: 8,
        target: Point { x: 0, y: 49533 },
        columns: 4,
        curve_order: 131017,
        distinct_sums: 16,
        has_witness: false,
    },
    Spec {
        id: "p131071_b16_pos",
        p: 131071,
        b: 16,
        target: Point {
            x: 127649,
            y: 31352,
        },
        columns: 8,
        curve_order: 131017,
        distinct_sums: 1120,
        has_witness: true,
    },
    Spec {
        id: "p131071_b16_miss",
        p: 131071,
        b: 16,
        target: Point { x: 0, y: 49533 },
        columns: 8,
        curve_order: 131017,
        distinct_sums: 1120,
        has_witness: false,
    },
];

fn num(s: &str, label: &str) -> Result<u64, String> {
    s.parse::<u64>().map_err(|_| format!("bad {label}: {s}"))
}

fn bit(s: &str, label: &str) -> Result<bool, String> {
    match s {
        "0" => Ok(false),
        "1" => Ok(true),
        _ => Err(format!("bad {label}: {s}")),
    }
}

fn parse_tsv(path: &str) -> Result<Vec<Case>, String> {
    let input = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    let mut cases = Vec::<Case>::new();
    let mut ids = BTreeSet::<String>::new();
    for (line_i, line) in input.lines().enumerate() {
        let loc = format!("{path}:{}", line_i + 1);
        let t: Vec<_> = line.split('\t').collect();
        match t.first().copied() {
            Some("case") if t.len() == 9 => {
                let id = t[1].to_string();
                if id.is_empty() || !ids.insert(id.clone()) {
                    return Err(format!("{loc}: empty or duplicate case ID"));
                }
                if !matches!(t[6], "solutions" | "inconsistent" | "undetermined") {
                    return Err(format!("{loc}: bad verdict {}", t[6]));
                }
                cases.push(Case {
                    id,
                    p: num(t[2], "p")?,
                    b: num(t[3], "B")?,
                    target: Point {
                        x: num(t[4], "target x")?,
                        y: num(t[5], "target y")?,
                    },
                    verdict: t[6].to_string(),
                    timed_out: bit(t[7], "timed_out")?,
                    solution_count: num(t[8], "solution_count")? as usize,
                    solutions: Vec::new(),
                });
            }
            Some("solution") if t.len() == 18 => {
                let Some(case) = cases.last_mut() else {
                    return Err(format!("{loc}: solution before case"));
                };
                if t[1] != case.id {
                    return Err(format!(
                        "{loc}: solution case ID does not match preceding case"
                    ));
                }
                let valid = bit(t[17], "valid")?;
                if !valid {
                    return Err(format!("{loc}: producer emitted invalid candidate"));
                }
                let points = [
                    Point {
                        x: num(t[9], "x1")?,
                        y: num(t[10], "y1")?,
                    },
                    Point {
                        x: num(t[11], "x2")?,
                        y: num(t[12], "y2")?,
                    },
                    Point {
                        x: num(t[13], "x3")?,
                        y: num(t[14], "y3")?,
                    },
                    Point {
                        x: num(t[15], "x4")?,
                        y: num(t[16], "y4")?,
                    },
                ];
                case.solutions.push(Solution {
                    a: num(t[2], "a")?,
                    b: num(t[3], "b")?,
                    v: num(t[4], "v")?,
                    q: [
                        num(t[5], "q0")?,
                        num(t[6], "q1")?,
                        num(t[7], "q2")?,
                        num(t[8], "q3")?,
                    ],
                    points,
                    valid,
                });
            }
            _ => return Err(format!("{loc}: malformed row ({} fields)", t.len())),
        }
    }
    if cases.is_empty() {
        return Err(format!("{path}: no case rows"));
    }
    for case in &cases {
        if case.solutions.len() != case.solution_count {
            return Err(format!(
                "{}: declared {} solutions but found {}",
                case.id,
                case.solution_count,
                case.solutions.len()
            ));
        }
    }
    Ok(cases)
}

// Reconstruct the affine section from the four leaves and -R using plain
// 4-by-3 Gaussian elimination. This is independent of F4 and of the quartic
// coefficient equations. A rank defect is reported instead of guessing a
// parameter triple or silently collapsing a positive-dimensional family.
fn section_parameters(
    f: Field,
    target: Point,
    points: &[Point; 4],
) -> Result<(u64, u64, u64), String> {
    let r2 = f.mul(target.x, target.x);
    let sr = f.mul(target.y, target.x);
    let mut m = [[0u64; 4]; 4];
    for (row, point) in points.iter().enumerate() {
        m[row] = [
            f.sub(f.mul(point.x, point.x), r2),
            f.sub(point.x, target.x),
            f.add(point.y, target.y),
            f.sub(0, f.add(sr, f.mul(point.y, point.x))),
        ];
    }
    let mut pivots = [None; 3];
    let mut rank = 0;
    for col in 0..3 {
        let Some(pivot) = (rank..4).find(|&row| m[row][col] != 0) else {
            continue;
        };
        m.swap(rank, pivot);
        let inverse = f.inv(m[rank][col]);
        for j in col..4 {
            m[rank][j] = f.mul(m[rank][j], inverse);
        }
        for row in 0..4 {
            if row == rank {
                continue;
            }
            let multiple = m[row][col];
            if multiple != 0 {
                for j in col..4 {
                    m[row][j] = f.sub(m[row][j], f.mul(multiple, m[rank][j]));
                }
            }
        }
        pivots[col] = Some(rank);
        rank += 1;
    }
    if m.iter().any(|row| row[0..3] == [0, 0, 0] && row[3] != 0) {
        return Err("four-sum leaves have no affine section".to_string());
    }
    if rank != 3 {
        return Err(format!(
            "four-sum affine section has rank {rank}, not unique"
        ));
    }
    Ok((
        m[pivots[0].unwrap()][3],
        m[pivots[1].unwrap()][3],
        m[pivots[2].unwrap()][3],
    ))
}

fn verify_solution(case: &Case, truth: &Truth, sol: &Solution) -> Result<(), String> {
    let f = truth.f;
    let id = &case.id;
    if !sol.valid
        || [sol.a, sol.b, sol.v].iter().any(|&x| x >= f.p)
        || sol.q.iter().any(|&x| x >= f.p)
    {
        return Err(format!("{id}: noncanonical or invalid solution"));
    }
    let (expected_q, c) = f.quartic(case.target, sol.a, sol.b, sol.v);
    if sol.q != expected_q {
        return Err(format!("{id}: quartic coefficients disagree with (a,b,v)"));
    }
    if f.dickson_remainder(case.b, &sol.q) != [0; 4] {
        return Err(format!("{id}: D_B is not divisible by recovered Q"));
    }
    let mut xs = [0; 4];
    for i in 0..4 {
        let pt = sol.points[i];
        if !f.on_curve(pt) || !truth.roots.contains(&pt.x) {
            return Err(format!("{id}: leaf {i} is not a rational Dickson root"));
        }
        if !truth
            .columns
            .iter()
            .any(|col| col.x == pt.x && col.ys.contains(&pt.y))
        {
            return Err(format!("{id}: leaf {i} not in independent base"));
        }
        if i > 0 && sol.points[i - 1].x >= pt.x {
            return Err(format!("{id}: leaves are not ordered distinct columns"));
        }
        let denom = f.add(pt.x, sol.v);
        if denom == 0 {
            return Err(format!("{id}: leaf {i} has zero section denominator"));
        }
        let ax = f.add(
            f.add(f.mul(sol.a, f.mul(pt.x, pt.x)), f.mul(sol.b, pt.x)),
            c,
        );
        if f.add(ax, f.mul(pt.y, denom)) != 0 {
            return Err(format!("{id}: leaf {i} fails section equation"));
        }
        xs[i] = pt.x;
    }
    if f.monic_from_roots(&xs) != sol.q {
        return Err(format!("{id}: Q differs from its four reported roots"));
    }
    for x in xs {
        if f.eval_quartic(&sol.q, x) != 0 {
            return Err(format!("{id}: reported leaf is not a Q root"));
        }
    }
    if f.sum(&sol.points) != Some(case.target) {
        return Err(format!("{id}: four leaves do not sum to coordinate target"));
    }
    if section_parameters(f, case.target, &sol.points).map_err(|e| format!("{id}: {e}"))?
        != (sol.a, sol.b, sol.v)
    {
        return Err(format!(
            "{id}: independently reconstructed section parameters differ"
        ));
    }
    Ok(())
}

fn verify_case(case: &Case, truth: &Truth) -> Result<String, String> {
    let spec = MANIFEST
        .iter()
        .find(|spec| spec.id == case.id)
        .ok_or_else(|| format!("unknown fixture ID {}", case.id))?;
    if case.p != spec.p || case.b != spec.b || case.target != spec.target {
        return Err(format!("{}: case does not match frozen manifest", case.id));
    }
    if truth.columns.len() != spec.columns
        || truth.curve_order != spec.curve_order
        || truth.by_sum.len() != spec.distinct_sums
    {
        return Err(format!(
            "{}: independent base/order/spectrum differs from manifest",
            case.id
        ));
    }
    let f = truth.f;
    if case.target.x >= f.p || case.target.y >= f.p || !f.on_curve(case.target) {
        return Err(format!("{}: invalid coordinate target", case.id));
    }
    if truth.roots.contains(&case.target.x) {
        return Err(format!("{}: target x in Dickson root base", case.id));
    }
    if truth.columns.iter().any(|col| col.ys.contains(&0)) {
        return Err(format!(
            "{}: zero-ordinate column outside chart contract",
            case.id
        ));
    }
    if case.timed_out && case.verdict != "undetermined" {
        return Err(format!(
            "{}: timed-out case claims complete verdict",
            case.id
        ));
    }
    let expected = truth
        .by_sum
        .get(&Some(case.target))
        .cloned()
        .unwrap_or_default();
    if expected.is_empty() == spec.has_witness {
        return Err(format!(
            "{}: independently computed target truth differs from manifest",
            case.id
        ));
    }
    let mut expected_triples = BTreeSet::new();
    for points in &expected {
        let triple =
            section_parameters(f, case.target, points).map_err(|e| format!("{}: {e}", case.id))?;
        if !expected_triples.insert(triple) {
            return Err(format!(
                "{}: distinct truth tuples share section parameters",
                case.id
            ));
        }
    }
    let mut observed = BTreeSet::new();
    let mut triples = BTreeSet::new();
    for sol in &case.solutions {
        verify_solution(case, truth, sol)?;
        if !triples.insert((sol.a, sol.b, sol.v)) || !observed.insert(sol.points) {
            return Err(format!(
                "{}: duplicate solution triple or leaf tuple",
                case.id
            ));
        }
    }
    match case.verdict.as_str() {
        "solutions" => {
            if case.timed_out
                || observed.is_empty()
                || observed != expected
                || triples != expected_triples
            {
                return Err(format!(
                    "{}: complete solutions differ from truth (reported {}, exact {})",
                    case.id,
                    observed.len(),
                    expected.len()
                ));
            }
        }
        "inconsistent" => {
            if case.timed_out || !observed.is_empty() || !expected.is_empty() {
                return Err(format!(
                    "{}: inconsistent verdict contradicts exact truth",
                    case.id
                ));
            }
        }
        "undetermined" => {
            if observed.iter().any(|points| !expected.contains(points)) {
                return Err(format!("{}: censored result has false witness", case.id));
            }
        }
        _ => unreachable!(),
    }
    Ok(format!(
        "VERIFIED id={} p={} B={} roots={} rational_columns={} tuples={} distinct_sums={} truth={} reported={} verdict={} censored={}",
        case.id, case.p, case.b, truth.roots.len(), truth.columns.len(), truth.tuples,
        truth.by_sum.len(), expected.len(), observed.len(), case.verdict,
        u8::from(case.verdict == "undetermined")
    ))
}

fn run(paths: &[String], partial: bool) -> Result<(), String> {
    let mut cases = Vec::new();
    let mut seen_ids = BTreeSet::new();
    for path in paths {
        for case in parse_tsv(path)? {
            if !seen_ids.insert(case.id.clone()) {
                return Err(format!("duplicate case ID across files: {}", case.id));
            }
            cases.push(case);
        }
    }
    if !partial
        && (seen_ids.len() != MANIFEST.len()
            || MANIFEST.iter().any(|spec| !seen_ids.contains(spec.id)))
    {
        return Err(format!(
            "frozen manifest incomplete: expected {} unique cases, found {}",
            MANIFEST.len(),
            seen_ids.len()
        ));
    }
    let mut cache = BTreeMap::<(u64, u64), Truth>::new();
    let mut lines = Vec::new();
    let mut censored = 0;
    for case in &cases {
        if !cache.contains_key(&(case.p, case.b)) {
            cache.insert((case.p, case.b), build_truth(case.p, case.b)?);
        }
        let line = verify_case(case, cache.get(&(case.p, case.b)).unwrap())?;
        censored += usize::from(case.verdict == "undetermined");
        lines.push(line);
    }
    for line in lines {
        println!("{line}");
    }
    println!(
        "VERIFIER_OK cases={} censored={censored} partial={}",
        cases.len(),
        u8::from(partial)
    );
    Ok(())
}

fn main() {
    let mut paths: Vec<String> = env::args().skip(1).collect();
    let partial = paths.first().is_some_and(|first| first == "--partial");
    if partial {
        paths.remove(0);
    }
    if paths.is_empty() {
        eprintln!("usage: verify [--partial] PRODUCER.tsv [MORE_PRODUCER.tsv ...]");
        std::process::exit(2);
    }
    if let Err(error) = run(&paths, partial) {
        eprintln!("VERIFIER_REJECT {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tiny_field_group_and_polynomial() {
        let f = Field { p: 11 };
        assert!(is_prime(11));
        assert!(!is_prime(21));
        for x in 0..11 {
            for y in 0..11 {
                let q = Point { x, y };
                if f.on_curve(q) {
                    assert_eq!(
                        f.point_add(Some(q), Some(Point { x, y: f.sub(0, y) })),
                        None
                    );
                }
            }
        }
        let roots = [1, 2, 3, 4];
        let q = f.monic_from_roots(&roots);
        for x in roots {
            assert_eq!(f.eval_quartic(&q, x), 0);
        }
    }

    #[test]
    fn tiny_truth_is_exhaustive_by_construction() {
        let truth = build_truth(31, 4).unwrap();
        let actual: usize = truth.by_sum.values().map(BTreeSet::len).sum();
        assert_eq!(actual, truth.tuples as usize);
    }

    #[test]
    fn prior_published_witness_and_one_field_mutation() {
        // This fixed witness is from the already published parent control,
        // independent of the new native F4 run.
        let f = Field { p: 8191 };
        let points = [
            Point { x: 1294, y: 6577 },
            Point { x: 1594, y: 284 },
            Point { x: 2037, y: 7148 },
            Point { x: 6897, y: 4981 },
        ];
        let roots = points.iter().map(|q| q.x).collect();
        let columns = points
            .iter()
            .map(|q| Column {
                x: q.x,
                ys: vec![q.y],
            })
            .collect();
        let truth = Truth {
            f,
            roots,
            columns,
            curve_order: 0,
            tuples: 0,
            by_sum: BTreeMap::new(),
        };
        let case = Case {
            id: "published_control".to_string(),
            p: 8191,
            b: 8,
            target: Point { x: 5653, y: 7768 },
            verdict: "solutions".to_string(),
            timed_out: false,
            solution_count: 1,
            solutions: vec![],
        };
        let mut sol = Solution {
            a: 1557,
            b: 1926,
            v: 7501,
            q: [3223, 883, 8191 - 130, 8191 - 3631],
            points,
            valid: true,
        };
        assert!(verify_solution(&case, &truth, &sol).is_ok());
        sol.q[0] = f.add(sol.q[0], 1);
        assert!(verify_solution(&case, &truth, &sol).is_err());
    }
}
