//! Exact signed eight-column E40 census using an explicit four-plus-four table.
//! This is a finite truth reference, not a fast index-calculus extractor.

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

const P: u64 = 131_071;
const B: u64 = 32;

#[derive(Clone, Copy, Default)]
struct Ops {
    adds: u64,
    muls: u64,
    inversions: u64,
    pow_steps: u64,
    group_adds: u64,
}

impl Ops {
    fn delta(self, before: Self) -> Self {
        Self {
            adds: self.adds - before.adds,
            muls: self.muls - before.muls,
            inversions: self.inversions - before.inversions,
            pow_steps: self.pow_steps - before.pow_steps,
            group_adds: self.group_adds - before.group_adds,
        }
    }
    fn json(self) -> Value {
        json!({"field_adds":self.adds,"field_muls":self.muls,
            "field_inversions":self.inversions,"pow_steps":self.pow_steps,
            "group_adds":self.group_adds})
    }
}

struct Field {
    p: u64,
    ops: Cell<Ops>,
}
impl Field {
    fn new(p: u64) -> Self {
        Self {
            p,
            ops: Cell::new(Ops::default()),
        }
    }
    fn snapshot(&self) -> Ops {
        self.ops.get()
    }
    fn add(&self, a: u64, b: u64) -> u64 {
        let mut o = self.ops.get();
        o.adds += 1;
        self.ops.set(o);
        ((a as u128 + b as u128) % self.p as u128) as u64
    }
    fn sub(&self, a: u64, b: u64) -> u64 {
        let mut o = self.ops.get();
        o.adds += 1;
        self.ops.set(o);
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }
    fn mul(&self, a: u64, b: u64) -> u64 {
        let mut o = self.ops.get();
        o.muls += 1;
        self.ops.set(o);
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut z = 1;
        while e > 0 {
            let mut o = self.ops.get();
            o.pow_steps += 1;
            self.ops.set(o);
            if e & 1 == 1 {
                z = self.mul(z, a)
            }
            e >>= 1;
            if e > 0 {
                a = self.mul(a, a)
            }
        }
        z
    }
    fn inv(&self, a: u64) -> Result<u64, String> {
        if a == 0 {
            return Err("division by zero".into());
        }
        let mut o = self.ops.get();
        o.inversions += 1;
        self.ops.set(o);
        Ok(self.pow(a, self.p - 2))
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct Point {
    x: u64,
    y: u64,
}
type MaybePoint = Option<Point>;
impl Point {
    fn json(self) -> Value {
        json!({"x":self.x,"y":self.y})
    }
}

fn rhs(f: &Field, x: u64) -> u64 {
    f.add(f.sub(f.mul(f.mul(x, x), x), f.mul(3, x)), 40 % f.p)
}
fn on_curve(f: &Field, p: Point) -> bool {
    f.mul(p.y, p.y) == rhs(f, p.x)
}
fn neg(f: &Field, p: MaybePoint) -> MaybePoint {
    p.map(|q| Point {
        x: q.x,
        y: if q.y == 0 { 0 } else { f.p - q.y },
    })
}
fn add(f: &Field, a: MaybePoint, b: MaybePoint) -> Result<MaybePoint, String> {
    let mut ops = f.ops.get();
    ops.group_adds += 1;
    f.ops.set(ops);
    let (Some(a), Some(b)) = (a, b) else {
        return Ok(a.or(b));
    };
    if a.x == b.x && f.add(a.y, b.y) == 0 {
        return Ok(None);
    }
    let slope = if a.x == b.x {
        f.mul(f.sub(f.mul(3, f.mul(a.x, a.x)), 3), f.inv(f.mul(2, a.y))?)
    } else {
        f.mul(f.sub(b.y, a.y), f.inv(f.sub(b.x, a.x))?)
    };
    let x = f.sub(f.sub(f.mul(slope, slope), a.x), b.x);
    let y = f.sub(f.mul(slope, f.sub(a.x, x)), a.y);
    Ok(Some(Point { x, y }))
}
fn scalar(f: &Field, mut p: MaybePoint, mut n: u64) -> Result<MaybePoint, String> {
    let mut q = None;
    while n > 0 {
        if n & 1 == 1 {
            q = add(f, q, p)?
        }
        n >>= 1;
        if n > 0 {
            p = add(f, p, p)?
        }
    }
    Ok(q)
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Fp2(u64, u64);
fn fp2mul(f: &Field, a: Fp2, b: Fp2) -> Fp2 {
    let ac = f.mul(a.0, b.0);
    let bd = f.mul(a.1, b.1);
    let ad = f.mul(a.0, b.1);
    let bc = f.mul(a.1, b.0);
    Fp2(f.sub(ac, bd), f.add(ad, bc))
}
fn fp2pow(f: &Field, mut a: Fp2, mut n: u64) -> Fp2 {
    let mut q = Fp2(1, 0);
    while n > 0 {
        if n & 1 == 1 {
            q = fp2mul(f, q, a)
        }
        n >>= 1;
        if n > 0 {
            a = fp2mul(f, a, a)
        }
    }
    q
}
fn dickson(f: &Field, mut x: u64, mut degree: u64) -> u64 {
    while degree > 1 {
        x = f.sub(f.mul(x, x), 2);
        degree >>= 1
    }
    x
}
fn roots(f: &Field, degree: u64) -> Result<(Vec<u64>, u64), String> {
    if f.p % 4 != 3 || (f.p + 1) % (4 * degree) != 0 {
        return Err("torus contract failed".into());
    }
    let mut candidate_count = 0;
    let mut primitive = None;
    for seed in 2..1000 {
        candidate_count += 1;
        let u = seed % f.p;
        let u2 = f.mul(u, u);
        let denom = f.add(u2, 1);
        if denom == 0 {
            continue;
        }
        let inverse = f.inv(denom)?;
        let z = Fp2(f.mul(f.sub(u2, 1), inverse), f.mul(f.mul(2, u), inverse));
        let w = fp2pow(f, z, (f.p + 1) / (4 * degree));
        if fp2pow(f, w, 2 * degree) == Fp2(f.p - 1, 0) {
            primitive = Some(w);
            break;
        }
    }
    let w = primitive.ok_or("primitive torus root absent")?;
    let w2 = fp2mul(f, w, w);
    let mut z = w;
    let mut out = Vec::with_capacity(degree as usize);
    for _ in 0..degree {
        let x = f.add(z.0, z.0);
        if dickson(f, x, degree) != 0 {
            return Err("trace is not a Dickson root".into());
        }
        out.push(x);
        z = fp2mul(f, z, w2);
    }
    out.sort_unstable();
    out.dedup();
    if out.len() != degree as usize {
        return Err("duplicate Dickson root".into());
    }
    Ok((out, candidate_count))
}
fn base(f: &Field, roots: &[u64]) -> Result<Vec<Point>, String> {
    let mut points = Vec::new();
    for &x in roots {
        let v = rhs(f, x);
        let y = if v == 0 {
            0
        } else {
            if f.pow(v, (f.p - 1) / 2) != 1 {
                continue;
            }
            let z = f.pow(v, (f.p + 1) / 4);
            z.min(f.p - z)
        };
        let p = Point { x, y };
        if !on_curve(f, p) {
            return Err("base lift failed".into());
        }
        points.push(p);
    }
    Ok(points)
}
fn curve_order(f: &Field) -> u64 {
    let mut n = 1;
    for x in 0..f.p {
        let v = rhs(f, x);
        n += if v == 0 {
            1
        } else if f.pow(v, (f.p - 1) / 2) == 1 {
            2
        } else {
            0
        };
    }
    n
}
fn largest_prime_factor(mut n: u64) -> u64 {
    let mut max = 1;
    let mut d = 2;
    while d <= n / d {
        if n % d == 0 {
            max = d;
            while n % d == 0 {
                n /= d
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    max.max(n)
}
fn generator(f: &Field, n: u64, r: u64, base: &[Point]) -> Result<Point, String> {
    let h = n / r;
    for x in 0..f.p {
        let v = rhs(f, x);
        let y = if v == 0 {
            0
        } else {
            if f.pow(v, (f.p - 1) / 2) != 1 {
                continue;
            }
            let z = f.pow(v, (f.p + 1) / 4);
            z.min(f.p - z)
        };
        let projected = scalar(f, Some(Point { x, y }), h)?;
        let Some(g) = projected else { continue };
        if scalar(f, Some(g), r)?.is_some() {
            continue;
        }
        if base.iter().any(|q| q.x == g.x) {
            continue;
        }
        return Ok(g);
    }
    Err("no outside-base subgroup generator".into())
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct Label {
    index: u8,
    sign: i8,
}
impl Label {
    fn point(self, f: &Field, base: &[Point]) -> Point {
        let p = base[self.index as usize];
        if self.sign == 1 {
            p
        } else {
            neg(f, Some(p)).unwrap()
        }
    }
    fn json(self) -> Value {
        json!([self.index, self.sign])
    }
}
#[derive(Clone, Copy)]
struct Four {
    labels: [Label; 4],
    sum: MaybePoint,
}
fn signed_choices(index: usize, base: &[Point]) -> Vec<Label> {
    let mut out = vec![Label {
        index: index as u8,
        sign: 1,
    }];
    if base[index].y != 0 {
        out.push(Label {
            index: index as u8,
            sign: -1,
        })
    }
    out
}
fn four_table(f: &Field, base: &[Point]) -> Result<Vec<Four>, String> {
    let l = base.len();
    let mut out = Vec::new();
    for i in 0..l {
        for j in i + 1..l {
            for k in j + 1..l {
                for m in k + 1..l {
                    for a in signed_choices(i, base) {
                        for b in signed_choices(j, base) {
                            for c in signed_choices(k, base) {
                                for d in signed_choices(m, base) {
                                    let labels = [a, b, c, d];
                                    let mut sum = None;
                                    for label in labels {
                                        sum = add(f, sum, Some(label.point(f, base)))?
                                    }
                                    out.push(Four { labels, sum });
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(out)
}
fn signed_eight_universe(base: &[Point]) -> u128 {
    fn walk(base: &[Point], at: usize, need: usize) -> u128 {
        if need == 0 {
            return 1;
        }
        if base.len() - at < need {
            return 0;
        }
        let signs = if base[at].y == 0 { 1 } else { 2 };
        signs * walk(base, at + 1, need - 1) + walk(base, at + 1, need)
    }
    walk(base, 0, 8)
}
struct Search {
    raw_matches: u64,
    overlap_rejections: u64,
    disjoint_matches: u64,
    complement_lookups: u64,
    rows: BTreeSet<Vec<Label>>,
}
fn search(f: &Field, base: &[Point], target: Point, entries: &[Four]) -> Result<Search, String> {
    let mut map: BTreeMap<MaybePoint, Vec<usize>> = BTreeMap::new();
    for (i, e) in entries.iter().enumerate() {
        map.entry(e.sum).or_default().push(i)
    }
    let mut result = Search {
        raw_matches: 0,
        overlap_rejections: 0,
        disjoint_matches: 0,
        complement_lookups: 0,
        rows: BTreeSet::new(),
    };
    for entry in entries {
        let complement = add(f, Some(target), neg(f, entry.sum))?;
        result.complement_lookups += 1;
        if let Some(matches) = map.get(&complement) {
            for &j in matches {
                result.raw_matches += 1;
                let other = &entries[j];
                if entry
                    .labels
                    .iter()
                    .any(|a| other.labels.iter().any(|b| a.index == b.index))
                {
                    result.overlap_rejections += 1;
                    continue;
                }
                result.disjoint_matches += 1;
                let mut row = entry
                    .labels
                    .iter()
                    .chain(other.labels.iter())
                    .copied()
                    .collect::<Vec<_>>();
                row.sort_unstable_by_key(|v| v.index);
                result.rows.insert(row);
            }
        }
    }
    if result.raw_matches != result.overlap_rejections + result.disjoint_matches
        || result.disjoint_matches as usize != 70 * result.rows.len()
    {
        return Err("4+4 partition multiplicity mismatch".into());
    }
    for row in &result.rows {
        let mut sum = None;
        for &label in row {
            sum = add(f, sum, Some(label.point(f, base)))?
        }
        if sum != Some(target) {
            return Err("row group replay mismatch".into());
        }
    }
    Ok(result)
}

fn poly_trim(p: &mut Vec<u64>) {
    while p.len() > 1 && p.last() == Some(&0) {
        p.pop();
    }
}
fn poly_mul(f: &Field, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] = f.add(out[i + j], f.mul(x, y));
        }
    }
    poly_trim(&mut out);
    out
}
fn poly_sub(f: &Field, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = vec![0; a.len().max(b.len())];
    for i in 0..out.len() {
        out[i] = f.sub(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0))
    }
    poly_trim(&mut out);
    out
}
fn poly_eval(f: &Field, a: &[u64], x: u64) -> u64 {
    a.iter()
        .rev()
        .fold(0, |value, &coefficient| f.add(f.mul(value, x), coefficient))
}
fn poly_div_monic(
    f: &Field,
    numerator: &[u64],
    denominator: &[u64],
) -> Result<(Vec<u64>, Vec<u64>), String> {
    if denominator.is_empty() || *denominator.last().unwrap() != 1 {
        return Err("divisor not monic".into());
    }
    if numerator.len() < denominator.len() {
        return Ok((vec![0], numerator.to_vec()));
    }
    let mut remainder = numerator.to_vec();
    let mut quotient = vec![0; numerator.len() - denominator.len() + 1];
    for shift in (0..quotient.len()).rev() {
        let c = remainder[shift + denominator.len() - 1];
        quotient[shift] = c;
        for (i, &d) in denominator.iter().enumerate() {
            remainder[shift + i] = f.sub(remainder[shift + i], f.mul(c, d));
        }
    }
    poly_trim(&mut remainder);
    poly_trim(&mut quotient);
    Ok((quotient, remainder))
}
fn dickson_poly(f: &Field, degree: u64) -> Result<Vec<u64>, String> {
    if !degree.is_power_of_two() {
        return Err("dyadic degree required".into());
    }
    let mut result = vec![0, 1];
    let mut n = 1;
    while n < degree {
        result = poly_sub(f, &poly_mul(f, &result, &result), &[2]);
        n *= 2;
    }
    Ok(result)
}

#[derive(Clone)]
struct Section {
    a: [u64; 5],
    b: [u64; 4],
}
impl Section {
    fn json(&self) -> Value {
        json!({"a":self.a,"b":self.b})
    }
}
fn section(
    f: &Field,
    base: &[Point],
    labels: &[Label],
    target: Point,
    dickson: &[u64],
) -> Result<Section, String> {
    if labels.len() != 8 {
        return Err("section needs eight leaves".into());
    }
    let mut points = labels
        .iter()
        .map(|&label| label.point(f, base))
        .collect::<Vec<_>>();
    points.push(neg(f, Some(target)).unwrap());
    if points
        .iter()
        .map(|p| (p.x, p.y))
        .collect::<BTreeSet<_>>()
        .len()
        != 9
    {
        return Err("section point set not distinct".into());
    }
    let mut matrix = vec![[0u64; 9]; 9];
    for (i, p) in points.iter().enumerate() {
        let x2 = f.mul(p.x, p.x);
        let x3 = f.mul(x2, p.x);
        let x4 = f.mul(x3, p.x);
        matrix[i] = [
            1,
            p.x,
            x2,
            x3,
            x4,
            p.y,
            f.mul(p.y, p.x),
            f.mul(p.y, x2),
            f.sub(0, f.mul(p.y, x3)),
        ];
    }
    let mut rank = 0;
    for column in 0..8 {
        let pivot = (rank..9)
            .find(|&row| matrix[row][column] != 0)
            .ok_or("section interpolation rank below eight")?;
        matrix.swap(rank, pivot);
        let inverse = f.inv(matrix[rank][column])?;
        for j in column..9 {
            matrix[rank][j] = f.mul(matrix[rank][j], inverse)
        }
        for row in 0..9 {
            if row == rank {
                continue;
            }
            let multiple = matrix[row][column];
            if multiple != 0 {
                for j in column..9 {
                    matrix[row][j] = f.sub(matrix[row][j], f.mul(multiple, matrix[rank][j]));
                }
            }
        }
        rank += 1;
    }
    if matrix[8][8] != 0 || matrix[8][..8].iter().any(|&v| v != 0) {
        return Err("section interpolation inconsistent".into());
    }
    let mut a = [0u64; 5];
    let mut b = [0u64; 4];
    a.copy_from_slice(&matrix[..5].iter().map(|row| row[8]).collect::<Vec<_>>());
    for j in 0..3 {
        b[j] = matrix[5 + j][8]
    }
    b[3] = 1;
    let sec = Section { a, b };
    for point in &points {
        if f.add(
            poly_eval(f, &sec.a, point.x),
            f.mul(point.y, poly_eval(f, &sec.b, point.x)),
        ) != 0
        {
            return Err("section does not vanish".into());
        }
    }
    let norm = poly_sub(
        f,
        &poly_mul(
            f,
            &[40 % f.p, f.sub(0, 3), 0, 1],
            &poly_mul(f, &sec.b, &sec.b),
        ),
        &poly_mul(f, &sec.a, &sec.a),
    );
    if norm.len() != 10 || norm[9] != 1 {
        return Err("norm is not monic degree nine".into());
    }
    let (q, remainder) = poly_div_monic(f, &norm, &[f.sub(0, target.x), 1])?;
    if remainder != [0] || q.len() != 9 || q[8] != 1 {
        return Err("target factor/octic failed".into());
    }
    for &label in labels {
        if poly_eval(f, &q, base[label.index as usize].x) != 0 {
            return Err("leaf missing from octic".into());
        }
    }
    let (_, rem) = poly_div_monic(f, dickson, &q)?;
    if rem != [0] {
        return Err("octic does not divide Dickson polynomial".into());
    }
    Ok(sec)
}

fn matrix_rank(
    rows: &BTreeSet<Vec<Label>>,
    columns: usize,
    r: u64,
) -> Result<(usize, Value), String> {
    let f = Field::new(r);
    let mut matrix = Vec::with_capacity(rows.len());
    for labels in rows {
        let mut row = vec![0; columns];
        for &label in labels {
            row[label.index as usize] = if label.sign == 1 { 1 } else { r - 1 }
        }
        matrix.push(row);
    }
    let mut rank = 0;
    for col in 0..columns {
        let Some(pivot) = (rank..matrix.len()).find(|&i| matrix[i][col] != 0) else {
            continue;
        };
        matrix.swap(rank, pivot);
        let inv = f.inv(matrix[rank][col])?;
        for j in col..columns {
            matrix[rank][j] = f.mul(matrix[rank][j], inv)
        }
        for i in rank + 1..matrix.len() {
            let c = matrix[i][col];
            if c != 0 {
                for j in col..columns {
                    matrix[i][j] = f.sub(matrix[i][j], f.mul(c, matrix[rank][j]));
                }
            }
        }
        rank += 1;
        if rank == columns {
            break;
        }
    }
    Ok((rank, f.snapshot().json()))
}

fn subgroup_log_check(
    f: &Field,
    base: &[Point],
    g: Point,
    h: u64,
    r: u64,
    rows: &BTreeSet<Vec<Label>>,
) -> Result<(bool, usize), String> {
    let mut logs = BTreeMap::new();
    let mut point = None;
    for i in 0..r {
        if logs.insert(point, i).is_some() {
            return Err("generator cycle repeated early".into());
        }
        point = add(f, point, Some(g))?;
    }
    if point.is_some() {
        return Err("generator order differs from prime factor".into());
    }
    let mut column_logs = Vec::new();
    for &p in base {
        let projected = scalar(f, Some(p), h)?;
        let Some(log) = logs.get(&projected) else {
            return Ok((false, 0));
        };
        column_logs.push(*log);
    }
    for labels in rows {
        let mut exact = 0u64;
        for &label in labels {
            let d = column_logs[label.index as usize];
            exact = if label.sign == 1 {
                (exact + d) % r
            } else {
                (exact + r - d) % r
            };
        }
        if exact != h % r {
            return Err(format!("row log equation failed: {exact}"));
        }
    }
    Ok((true, rows.len()))
}

fn source_sha256() -> Result<String, String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut hash = Sha256::new();
    for (i, path) in ["src/main.rs", "Cargo.toml", "Cargo.lock"]
        .iter()
        .enumerate()
    {
        if i > 0 {
            hash.update([0])
        }
        hash.update(fs::read(root.join(path)).map_err(|e| e.to_string())?);
    }
    Ok(format!("{:x}", hash.finalize()))
}
fn peak_rss_kib() -> u64 {
    let mut usage: libc::rusage = unsafe { std::mem::zeroed() };
    if unsafe { libc::getrusage(libc::RUSAGE_SELF, &mut usage) } != 0 {
        0
    } else {
        usage.ru_maxrss.max(0) as u64
    }
}

fn run_census(prefix: &Path) -> Result<Value, String> {
    let start = Instant::now();
    let f = Field::new(P);
    let mut phases = BTreeMap::new();
    let before = f.snapshot();
    let (roots, cayley_candidates) = roots(&f, B)?;
    let base = base(&f, &roots)?;
    phases.insert("root_base", f.snapshot().delta(before).json());
    if base.len() < 8 {
        return Err("fewer than eight rational columns".into());
    }
    let before = f.snapshot();
    let order = curve_order(&f);
    let r = largest_prime_factor(order);
    let h = order / r;
    phases.insert("curve_order", f.snapshot().delta(before).json());
    let before = f.snapshot();
    let g = generator(&f, order, r, &base)?;
    let target = g;
    phases.insert("generator", f.snapshot().delta(before).json());
    let before = f.snapshot();
    let entries = four_table(&f, &base)?;
    phases.insert("four_table", f.snapshot().delta(before).json());
    let before = f.snapshot();
    let found = search(&f, &base, target, &entries)?;
    phases.insert("matching_replay", f.snapshot().delta(before).json());
    let before = f.snapshot();
    let dickson = dickson_poly(&f, B)?;
    let mut rows = Vec::new();
    let mut histogram = BTreeMap::<String, u64>::new();
    for labels in &found.rows {
        let sec = section(&f, &base, labels, target, &dickson)?;
        *histogram.entry(sec.b[2].to_string()).or_default() += 1;
        rows.push(
            json!({"labels":labels.iter().map(|v|v.json()).collect::<Vec<_>>(),
            "section":sec.json()}),
        );
    }
    phases.insert("section", f.snapshot().delta(before).json());
    let before = f.snapshot();
    let (logs_complete, log_checks) = subgroup_log_check(&f, &base, g, h, r, &found.rows)?;
    phases.insert("subgroup_log_replay", f.snapshot().delta(before).json());
    let (rank, rank_ops) = matrix_rank(&found.rows, base.len(), r)?;
    let coverage = found
        .rows
        .iter()
        .flat_map(|row| row.iter().map(|v| v.index))
        .collect::<BTreeSet<_>>()
        .len();
    let histogram_peak = histogram.values().copied().max().unwrap_or(0);
    let result = json!({
        "schema":"m61-dickson-m8-census/v1","status":"complete",
        "source_sha256":source_sha256()?,"p":P,"b":B,
        "curve_order":order,"subgroup_prime":r,"cofactor":h,
        "generator":g.json(),"residual":target.json(),"residual_known_log":1,
        "cayley_candidates":cayley_candidates,
        "roots":roots,"base":base.iter().map(|p|p.json()).collect::<Vec<_>>(),
        "signed_eight_tuples":signed_eight_universe(&base).to_string(),
        "four_table_entries":entries.len(),"four_table_payload_bytes":
            entries.len()*std::mem::size_of::<Four>(),
        "complement_lookups":found.complement_lookups,
        "raw_matches":found.raw_matches,"overlap_rejections":found.overlap_rejections,
        "disjoint_matches":found.disjoint_matches,"unique_rows":found.rows.len(),
        "partition_multiplicity":70,"rows":rows,
        "rank":rank,"covered_columns":coverage,
        "subgroup_logs_complete":logs_complete,"subgroup_log_checks":log_checks,
        "u_histogram":histogram,"u_distinct":histogram.len(),"u_max_bin":histogram_peak,
        "phase_fp_ops":phases,"rank_fr_ops":rank_ops,"total_fp_ops":f.snapshot().json(),
        "producer_wall_ns":start.elapsed().as_nanos() as u64,
        "producer_peak_rss_kib":peak_rss_kib(),
        "limitations":["explicit Theta(L^4) 4+4 table; not a fast m8 extractor",
            "one known-log residual; no relation yield distribution, arbitrary-target descent or matched rho"],
    });
    let path = PathBuf::from(format!("{}.json", prefix.display()));
    let mut bytes = serde_json::to_vec_pretty(&result).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    fs::write(&path, bytes).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(result)
}

fn self_check() -> Result<Value, String> {
    let f = Field::new(8191);
    let (roots, _) = roots(&f, 16)?;
    let base = base(&f, &roots)?;
    if base.len() < 8 {
        return Err("fixed self-check has fewer than eight columns".into());
    }
    let mut sum = None;
    let labels = (0..8)
        .map(|i| Label { index: i, sign: 1 })
        .collect::<Vec<_>>();
    for &label in &labels {
        sum = add(&f, sum, Some(label.point(&f, &base)))?
    }
    let target = sum.ok_or("planted eight-sum is identity")?;
    let mut negated = None;
    for &label in &labels {
        negated = add(&f, negated, neg(&f, Some(label.point(&f, &base))))?
    }
    if add(&f, Some(target), negated)?.is_some() {
        return Err("curve law planted check failed".into());
    }
    let direct = (0..f.p)
        .filter(|&x| dickson(&f, x, 16) == 0)
        .collect::<Vec<_>>();
    if direct != roots {
        return Err("root generator/direct scan mismatch".into());
    }
    let sec = section(&f, &base, &labels, target, &dickson_poly(&f, 16)?)?;
    let table = four_table(&f, &base)?;
    let found = search(&f, &base, target, &table)?;
    if !found.rows.contains(&labels) || found.disjoint_matches as usize != 70 * found.rows.len() {
        return Err("planted 4+4 census failed".into());
    }
    let mut mutated = labels.clone();
    mutated[0].sign = -1;
    let mut wrong = None;
    for &label in &mutated {
        wrong = add(&f, wrong, Some(label.point(&f, &base)))?
    }
    if wrong == Some(target) {
        return Err("one-field leaf mutation escaped".into());
    }
    let wrong_residual = neg(&f, Some(target)).ok_or("bad residual is infinity")?;
    if wrong_residual == target || sum != Some(target) || sum == Some(wrong_residual) {
        return Err("one-field residual mutation escaped".into());
    }
    let bad = Section {
        a: sec.a,
        b: [sec.b[0], sec.b[1], f.add(sec.b[2], 1), 1],
    };
    let p0 = labels[0].point(&f, &base);
    if f.add(
        poly_eval(&f, &bad.a, p0.x),
        f.mul(p0.y, poly_eval(&f, &bad.b, p0.x)),
    ) == 0
    {
        return Err("section coefficient mutation escaped".into());
    }
    let singleton = BTreeSet::from([labels]);
    let r = largest_prime_factor(curve_order(&f));
    let (rank, _) = matrix_rank(&singleton, base.len(), r)?;
    if rank != 1 || rank == 2 {
        return Err("one-field rank mutation escaped".into());
    }
    Ok(
        json!({"schema":"m61-dickson-m8-producer-self-check/v1","passed":true,
        "source_sha256":source_sha256()?,"p":8191,"b":16,
        "root_count":roots.len(),"rational_columns":base.len(),
        "planted_target":target.json(),"four_table_entries":table.len(),
        "planted_rows":found.rows.len(),"mutations_rejected":4}),
    )
}

fn run() -> Result<(), String> {
    let args = env::args().collect::<Vec<_>>();
    let output = match args.as_slice() {
        [_, command] if command == "self-check" => self_check()?,
        [_, command, prefix] if command == "census" => run_census(Path::new(prefix))?,
        _ => return Err("usage: producer self-check | census OUTPUT_PREFIX".into()),
    };
    println!(
        "{}",
        serde_json::to_string(&output).map_err(|e| e.to_string())?
    );
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("M8_PRODUCER_ERROR {e}");
        std::process::exit(1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn field_curve_law_and_roots() {
        let f = Field::new(8191);
        let (x, _) = roots(&f, 16).unwrap();
        let b = base(&f, &x).unwrap();
        assert_eq!(x.len(), 16);
        assert!(b.len() >= 8);
        let p = Some(b[0]);
        assert_eq!(add(&f, p, neg(&f, p)).unwrap(), None);
        assert_eq!(
            scalar(&f, p, 3).unwrap(),
            add(&f, add(&f, p, p).unwrap(), p).unwrap()
        );
    }
    #[test]
    fn planted_self_check_passes() {
        assert_eq!(self_check().unwrap()["passed"], true);
    }
}
