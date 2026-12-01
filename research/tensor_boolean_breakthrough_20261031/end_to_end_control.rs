//! Deterministic correctness control, NOT the production decomposition engine.
//! Curve y²=x³+2x+2 over F17, prime-order group 19; no random stream or timing.
//! The solver receives coordinates only. Its exhaustive reference collector
//! enumerates kernel relations in <H1,H2,P,Q>; this intentionally does not
//! establish the missing small-factor-base or fast relation-generation bound.
//! Run: rustc --edition=2021 --test end_to_end_control.rs -o /tmp/e2e-test && /tmp/e2e-test
//! Emit Lean cross-check input: rustc --edition=2021 end_to_end_control.rs -o /tmp/e2e &&
//! /tmp/e2e > /workspace/scratch/howell-e2e-fixtures.txt
use std::fmt::Write;
mod decomposition_control;
type Point = Option<(u64, u64)>;
type Row = [u64; 4];
const P: Point = Some((5, 1));
const H1: Point = Some((6, 3));
const H2: Point = Some((10, 6));
const N: u64 = 19;

#[derive(Default, Debug, Clone, PartialEq, Eq)]
struct Work {
    coordinate_checks: u64,
    point_add: u64,
    field_mul: u64,
    field_inverse: u64,
    candidates: u64,
    rank_mul: u64,
    howell_mul: u64,
    scalar_inverse: u64,
}
impl Work {
    fn since(&self, before: &Self) -> Self {
        Self {
            coordinate_checks: self
                .coordinate_checks
                .checked_sub(before.coordinate_checks)
                .expect("counter decreased"),
            point_add: self
                .point_add
                .checked_sub(before.point_add)
                .expect("counter decreased"),
            field_mul: self
                .field_mul
                .checked_sub(before.field_mul)
                .expect("counter decreased"),
            field_inverse: self
                .field_inverse
                .checked_sub(before.field_inverse)
                .expect("counter decreased"),
            candidates: self
                .candidates
                .checked_sub(before.candidates)
                .expect("counter decreased"),
            rank_mul: self
                .rank_mul
                .checked_sub(before.rank_mul)
                .expect("counter decreased"),
            howell_mul: self
                .howell_mul
                .checked_sub(before.howell_mul)
                .expect("counter decreased"),
            scalar_inverse: self
                .scalar_inverse
                .checked_sub(before.scalar_inverse)
                .expect("counter decreased"),
        }
    }
    fn accumulate(&mut self, other: &Self) {
        self.coordinate_checks = self
            .coordinate_checks
            .checked_add(other.coordinate_checks)
            .expect("counter overflow");
        self.point_add = self
            .point_add
            .checked_add(other.point_add)
            .expect("counter overflow");
        self.field_mul = self
            .field_mul
            .checked_add(other.field_mul)
            .expect("counter overflow");
        self.field_inverse = self
            .field_inverse
            .checked_add(other.field_inverse)
            .expect("counter overflow");
        self.candidates = self
            .candidates
            .checked_add(other.candidates)
            .expect("counter overflow");
        self.rank_mul = self
            .rank_mul
            .checked_add(other.rank_mul)
            .expect("counter overflow");
        self.howell_mul = self
            .howell_mul
            .checked_add(other.howell_mul)
            .expect("counter overflow");
        self.scalar_inverse = self
            .scalar_inverse
            .checked_add(other.scalar_inverse)
            .expect("counter overflow");
    }
}
// Diagnostic counts for selected operations only, not an exhaustive cost ledger.
// Loop/branch dispatch, allocations, scalar additions, residue reductions and
// source parsing are not counted. No bit-runtime or timing conclusion follows.
fn mul(a: u64, b: u64, modulus: u64, work: &mut Work) -> u64 {
    work.field_mul += 1;
    a * b % modulus
}
fn inv(a: u64, modulus: u64, work: &mut Work) -> u64 {
    assert_ne!(a, 0);
    work.field_inverse += 1;
    let (mut x, mut y, mut e) = (a, 1, modulus - 2);
    while e != 0 {
        if e & 1 != 0 {
            y = mul(y, x, modulus, work);
        }
        x = mul(x, x, modulus, work);
        e >>= 1;
    }
    y
}
fn valid_counted(p: Point, w: &mut Work) -> bool {
    w.coordinate_checks += 1;
    p.map_or(true, |(x, y)| {
        if x >= 17 || y >= 17 {
            return false;
        }
        let yy = mul(y, y, 17, w);
        let xx = mul(x, x, 17, w);
        let xxx = mul(xx, x, 17, w);
        let twice_x = mul(2, x, 17, w);
        yy == (xxx + twice_x + 2) % 17
    })
}
fn valid(p: Point) -> bool {
    valid_counted(p, &mut Work::default())
}
fn add(a: Point, b: Point, w: &mut Work) -> Point {
    w.point_add += 1;
    match (a, b) {
        (None, p) | (p, None) => p,
        (Some((x, y)), Some((u, v))) => {
            if x == u && (y + v) % 17 == 0 {
                return None;
            }
            let (num, den) = if x == u {
                ((3 * mul(x, x, 17, w) + 2) % 17, 2 * y % 17)
            } else {
                ((v + 17 - y) % 17, (u + 17 - x) % 17)
            };
            let inverse = inv(den, 17, w);
            let slope = mul(num, inverse, 17, w);
            let xx = (mul(slope, slope, 17, w) + 34 - x - u) % 17;
            let yy = (mul(slope, (x + 17 - xx) % 17, 17, w) + 17 - y) % 17;
            Some((xx, yy))
        }
    }
}
fn smul(mut n: u64, mut p: Point, w: &mut Work) -> Point {
    let mut out = None;
    while n != 0 {
        if n & 1 != 0 {
            out = add(out, p, w);
        }
        p = add(p, p, w);
        n >>= 1;
    }
    out
}
fn relation(row: Row, q: Point, w: &mut Work) -> Point {
    let mut result = None;
    for (coefficient, point) in row.into_iter().zip([H1, H2, P, q]) {
        let term = smul(coefficient, point, w);
        result = add(result, term, w);
    }
    result
}
fn scalar_inv(a: u64, w: &mut Work) -> u64 {
    w.scalar_inverse += 1;
    // Account for underlying modular multiplications as well as this call.
    inv(a, N, w)
}
fn rank(rows: &[Row], w: &mut Work) -> usize {
    let mut rows = rows.to_vec();
    let mut rank = 0;
    for c in 0..4 {
        let Some(pivot) = (rank..rows.len()).find(|&r| rows[r][c] != 0) else {
            continue;
        };
        rows.swap(rank, pivot);
        let inverse = scalar_inv(rows[rank][c], w);
        let p = rows[rank];
        for row in rows.iter_mut().skip(rank + 1) {
            w.rank_mul += 1;
            let factor = row[c] * inverse % N;
            for j in c..4 {
                w.rank_mul += 1;
                row[j] = (row[j] + N - factor * p[j] % N) % N;
            }
        }
        rank += 1;
    }
    rank
}
fn howell(mut rows: [Row; 4], w: &mut Work) -> Option<u64> {
    for c in 0..2 {
        if let Some(i) = (0..4).find(|&i| rows[i][c] != 0) {
            let p = rows[i];
            let inverse = scalar_inv(p[c], w);
            for row in &mut rows {
                w.howell_mul += 1;
                let factor = row[c] * inverse % N;
                for j in 0..4 {
                    w.howell_mul += 1;
                    row[j] = (row[j] + N - factor * p[j] % N) % N;
                }
            }
        }
    }
    let row = rows.iter().find(|row| row[3] != 0)?;
    let inverse = scalar_inv(row[3], w);
    w.howell_mul += 1;
    Some((N - row[2]) * inverse % N)
}
#[derive(Debug)]
struct Solved {
    scalar: u64,
    rows: [Row; 4],
    work: Work,
}
// No expected scalar, scalar oracle, fixture index or target-generation state.
fn solve(q: Point) -> Result<Solved, &'static str> {
    if !valid(q) || q.is_none() {
        return Err("invalid or identity target");
    }
    let mut work = Work::default();
    // Include public fixed-input group-order validation in each cold solve.
    for point in [P, H1, H2, q] {
        if !valid(point) || smul(N, point, &mut work).is_some() {
            return Err("order check");
        }
    }
    let mut basis: Vec<Row> = Vec::new();
    'collect: for c in 0..N {
        for d in 0..N {
            if c == 0 && d == 0 {
                continue;
            }
            for a in 0..N {
                for b in 0..N {
                    let row = [a, b, c, d];
                    work.candidates += 1;
                    if relation(row, q, &mut work).is_none() {
                        let mut trial = basis.clone();
                        trial.push(row);
                        if rank(&trial, &mut work) > basis.len() {
                            basis.push(row)
                        }
                        if basis.len() == 3 {
                            break 'collect;
                        }
                    }
                }
            }
        }
    }
    if basis.len() != 3 {
        return Err("exhausted reference collector without rank three");
    }
    let rows = [basis[0], basis[1], basis[2], [0; 4]];
    // Revalidate witnesses before recovery, separately from rank acceptance.
    if rows
        .iter()
        .any(|&row| relation(row, q, &mut work).is_some())
    {
        return Err("invalid relation");
    }
    let scalar = howell(rows, &mut work).ok_or("no Howell scalar")?;
    if smul(scalar, P, &mut work) != q {
        return Err("final verification");
    }
    Ok(Solved { scalar, rows, work })
}
fn main() {
    if std::env::args().nth(1).as_deref() == Some("--transcripts") {
        decomposition_control::emit_transcripts();
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--decomposition") {
        decomposition_control::emit_fixtures();
        return;
    }
    // Evaluator custody: expected scalars live here, outside solve's interface.
    // Output parser in Lean receives only public rows and claimed output scalar.
    for expected in 1..N {
        let q = smul(expected, P, &mut Work::default());
        let answer = solve(q).expect("end-to-end solve");
        assert_eq!(answer.scalar, expected);
        let mut line = String::new();
        write!(&mut line, "{}", answer.scalar).unwrap();
        for row in answer.rows {
            for entry in row {
                write!(&mut line, " {entry}").unwrap()
            }
        }
        println!("{line}");
        eprintln!(
            "target={q:?} scalar={} work={:?}",
            answer.scalar, answer.work
        );
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn curve_and_all_nonzero_targets() {
        let mut points = vec![None];
        for x in 0..17 {
            for y in 0..17 {
                if valid(Some((x, y))) {
                    points.push(Some((x, y)))
                }
            }
        }
        assert_eq!(points.len(), 19);
        let mut generated = vec![None];
        for d in 1..N {
            let q = smul(d, P, &mut Work::default());
            assert!(!generated.contains(&q));
            generated.push(q);
            let answer = solve(q).unwrap();
            assert_eq!(answer.scalar, d);
            assert!(answer.work.candidates > 0);
            assert!(answer.work.point_add > answer.work.candidates);
            assert_eq!(rank(&answer.rows, &mut Work::default()), 3);
        }
        assert!(points.iter().all(|p| generated.contains(p)));
    }
    #[test]
    fn rejects_bad_targets_and_witnesses() {
        assert!(solve(None).is_err());
        assert!(solve(Some((17, 1))).is_err());
        assert!(solve(Some((1, 1))).is_err());
        assert_eq!(howell([[0; 4]; 4], &mut Work::default()), None);
        let q = smul(7, P, &mut Work::default());
        let answer = solve(q).unwrap();
        let mut bad = answer.rows[0];
        bad[2] = (bad[2] + 1) % N;
        assert!(relation(bad, q, &mut Work::default()).is_some());
        assert_ne!(smul((answer.scalar + 1) % N, P, &mut Work::default()), q);
    }
}
