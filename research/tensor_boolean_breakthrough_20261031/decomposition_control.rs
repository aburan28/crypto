//! Finite implementation of the L116 planted collection mechanism.
//! It is NOT a runtime realization of the noncomputable Lean machine oracle.
//! Pinned references: L35_Challenge.strings (arity 2, empty prefix),
//! MachineLabelBridge.canonicalLabelNat, L116_Alg (first accepted rows),
//! L114_Phase.kerMat = (-R*(T-nu*I)^-1 | I).
//!
//! Frozen deterministic control: p=17, B=ceil(sqrt(17))=5, f=10, s=4;
//! shifts 0..19; at most 512 draws per shift; tags are base-19 digits of
//! (1009*draw+37) mod 19^4. No randomized or uniform-sampling claim.
//! Decomposition is exhaustive over the bounded factor base. The theorem's
//! large-order premise 8*B <= N fails here (40 > 19): this is a wiring control,
//! not an instantiation of its probabilistic success/scaling theorem.
use super::*;
const F: usize = 10;
const S: usize = 4;
const DRAW_CAP: usize = 512;
type Matrix = Vec<Vec<u64>>;

#[derive(Debug, Default)]
struct CollectionWork {
    rounds: u64,
    draws: u64,
    identity_rejections: u64,
    pair_candidates: u64,
    decomposition_failures: u64,
    accepted: u64,
    exhausted: u64,
    singular: u64,
    missing_scalar: u64,
}
#[derive(Debug)]
struct Outcome {
    result: Option<Solved>,
    collection: CollectionWork,
    arithmetic: Work,
}
fn factor_base() -> [Point; F] {
    let mut base = [None; F];
    // Invalid spare labels stay the identity, matching pointOfCanonicalLabel.
    for x in 0..5 {
        for y in 0..17 {
            if valid(Some((x, y))) {
                let label = (2 * x + u64::from(y > 8)) as usize;
                assert!(base[label].is_none());
                base[label] = Some((x, y));
            }
        }
    }
    base
}
fn decompose(
    q: Point,
    base: &[Point; F],
    c: &mut CollectionWork,
    w: &mut Work,
) -> Option<[usize; 2]> {
    if q.is_none() {
        c.identity_rejections += 1;
        return None;
    }
    // Ascending labels give lexicographic x/sign bit-string order. For m=2,
    // genericity is exactly distinct x-coordinates of the two affine points.
    for i in 0..F {
        for j in 0..F {
            c.pair_candidates += 1;
            if let (Some((x, _)), Some((y, _))) = (base[i], base[j]) {
                if x != y && add(base[i], base[j], w) == q {
                    return Some([i, j]);
                }
            }
        }
    }
    None
}
fn tag(draw: usize) -> Row {
    let mut v = (1009 * draw as u64 + 37) % N.pow(4);
    std::array::from_fn(|_| {
        let digit = v % N;
        v /= N;
        digit
    })
}
fn inverse(matrix: &Matrix, w: &mut Work) -> Option<Matrix> {
    let n = matrix.len();
    assert!(matrix.iter().all(|row| row.len() == n));
    let mut a = matrix.clone();
    let mut inverse = vec![vec![0; n]; n];
    for (i, row) in inverse.iter_mut().enumerate() {
        row[i] = 1
    }
    for c in 0..n {
        let pivot = (c..n).find(|&r| a[r][c] != 0)?;
        a.swap(c, pivot);
        inverse.swap(c, pivot);
        let scale = scalar_inv(a[c][c], w);
        for j in 0..n {
            a[c][j] = mul(a[c][j], scale, N, w);
            inverse[c][j] = mul(inverse[c][j], scale, N, w);
        }
        for r in 0..n {
            if r != c {
                let factor = a[r][c];
                for j in 0..n {
                    a[r][j] = (a[r][j] + N - mul(factor, a[c][j], N, w)) % N;
                    inverse[r][j] = (inverse[r][j] + N - mul(factor, inverse[c][j], N, w)) % N;
                }
            }
        }
    }
    Some(inverse)
}
// Produce a right-null-vector certificate for a singular square matrix.
// This additional certificate work is charged to the arithmetic diagnostics.
fn null_vector(matrix: &Matrix, w: &mut Work) -> Option<Vec<u64>> {
    let n = matrix.len();
    let mut a = matrix.clone();
    let mut pivots = Vec::new();
    for c in 0..n {
        let r = pivots.len();
        let Some(pivot) = (r..n).find(|&i| a[i][c] != 0) else {
            continue;
        };
        a.swap(r, pivot);
        let scale = scalar_inv(a[r][c], w);
        for j in c..n {
            a[r][j] = mul(a[r][j], scale, N, w)
        }
        for i in 0..n {
            if i != r {
                let factor = a[i][c];
                for j in c..n {
                    a[i][j] = (a[i][j] + N - mul(factor, a[r][j], N, w)) % N
                }
            }
        }
        pivots.push(c);
    }
    let free = (0..n).find(|c| !pivots.contains(c))?;
    let mut v = vec![0; n];
    v[free] = 1;
    for (r, &c) in pivots.iter().enumerate().rev() {
        let sum = (c + 1..n).fold(0, |sum, j| (sum + mul(a[r][j], v[j], N, w)) % N);
        v[c] = (N - sum) % N;
    }
    Some(v)
}
fn record_vector(trace: &mut Option<Vec<String>>, kind: &str, values: &[u64]) {
    if let Some(lines) = trace {
        let mut line = kind.to_owned();
        for x in values {
            write!(&mut line, " {x}").unwrap()
        }
        lines.push(line);
    }
}
fn record_certificate(
    trace: &mut Option<Vec<String>>,
    result: Option<u64>,
    inverse: &Matrix,
    kernel: &Matrix,
    projected: &Matrix,
) {
    if let Some(lines) = trace {
        let mut line = format!("C {} {}", u8::from(result.is_some()), result.unwrap_or(0));
        for x in inverse
            .iter()
            .flatten()
            .chain(kernel.iter().flatten())
            .chain(projected.iter().flatten())
        {
            write!(&mut line, " {x}").unwrap();
        }
        lines.push(line);
    }
}
fn product(a: &Matrix, b: &Matrix, w: &mut Work) -> Matrix {
    assert!(!b.is_empty());
    assert!(a.iter().all(|row| row.len() == b.len()));
    (0..a.len())
        .map(|i| {
            (0..b[0].len())
                .map(|j| (0..b.len()).fold(0, |sum, k| (sum + mul(a[i][k], b[k][j], N, w)) % N))
                .collect()
        })
        .collect()
}
// D2 extends the prior D format with [infinity/affine tag, x, y] after the
// four tag coefficients and ten planted-row entries. Old transcripts remain
// separate artifacts; the replay checker requires the explicit new version.
fn record_draw(
    trace: &mut Option<Vec<String>>,
    labels: Option<[usize; 2]>,
    selected: usize,
    tag: Row,
    row: &[u64],
    presented: Point,
) {
    if let Some(lines) = trace {
        let mut code = String::new();
        match labels {
            None => code.push('0'),
            Some(labels) => {
                code.push('1');
                for label in labels {
                    let x = label / 2;
                    for bit in (0..3).rev() {
                        code.push(if x >> bit & 1 == 1 { '1' } else { '0' })
                    }
                    code.push(if label % 2 == 1 { '1' } else { '0' });
                }
            }
        }
        let mut line = format!("D2 {code} {selected}");
        for n in tag {
            write!(&mut line, " {n}").unwrap()
        }
        for n in row {
            write!(&mut line, " {n}").unwrap()
        }
        match presented {
            None => write!(&mut line, " 0 0 0").unwrap(),
            Some((x, y)) => write!(&mut line, " 1 {x} {y}").unwrap(),
        }
        lines.push(line);
    }
}
fn solve_planted(q: Point, draw_cap: usize, shifts: u64) -> Outcome {
    solve_planted_trace(q, draw_cap, shifts, &mut None)
}
fn solve_planted_trace(
    q: Point,
    draw_cap: usize,
    shifts: u64,
    trace: &mut Option<Vec<String>>,
) -> Outcome {
    let mut c = CollectionWork::default();
    let mut w = Work::default();
    assert!(valid(q) && q.is_some());
    for point in [P, H1, H2, q] {
        assert!(smul(N, point, &mut w).is_none())
    }
    let base = factor_base();
    for nu in 0..shifts {
        c.rounds += 1;
        let accepted_before = c.accepted;
        if let Some(lines) = trace {
            let (x, y) = q.unwrap();
            lines.push(format!("R {x} {y} {nu}"));
        }
        let mut rows: Matrix = Vec::new();
        let mut tags: Matrix = Vec::new();
        for draw in 0..draw_cap {
            c.draws += 1;
            let a = tag(draw);
            let ev = relation(a, q, &mut w);
            let shift = if rows.len() < F {
                smul(nu, base[rows.len()], &mut w)
            } else {
                None
            };
            let presented = add(ev, shift, &mut w);
            match decompose(presented, &base, &mut c, &mut w) {
                None => {
                    c.decomposition_failures += 1;
                    record_draw(trace, None, F + S, a, &[0; F], presented);
                }
                Some(labels) => {
                    c.accepted += 1;
                    // L114.trans consumes the entire fixed draw budget. Keep
                    // pricing later draws even after the selected rows fill.
                    // This oracle ignores history; the shift is already zero.
                    if rows.len() == F + S {
                        record_draw(trace, Some(labels), F + S, a, &[0; F], presented);
                        continue;
                    }
                    let mut row = vec![0; F];
                    for label in labels {
                        row[label] += 1
                    }
                    // The first f accepted rows are planted; rejected draws
                    // never advance the planted index.
                    if rows.len() < F {
                        let index = rows.len();
                        row[index] = (row[index] + N - nu % N) % N;
                    }
                    let reconstructed = row.iter().zip(base).fold(None, |sum, (&n, p)| {
                        let term = smul(n, p, &mut w);
                        add(sum, term, &mut w)
                    });
                    assert_eq!(reconstructed, ev, "planted row relation");
                    record_draw(trace, Some(labels), rows.len(), a, &row, presented);
                    rows.push(row);
                    tags.push(a.to_vec());
                }
            }
        }
        if let Some(lines) = trace {
            lines.push(format!("S {} {}", c.accepted - accepted_before, rows.len()));
        }
        if rows.len() != F + S {
            record_vector(trace, "X", &[]);
            c.exhausted += 1;
            continue;
        }
        let top = rows[..F].to_vec();
        let Some(inv) = inverse(&top, &mut w) else {
            let vector = null_vector(&top, &mut w).expect("missing singularity certificate");
            assert!(vector.iter().any(|&x| x != 0));
            for row in &top {
                assert_eq!(
                    row.iter()
                        .zip(&vector)
                        .fold(0, |sum, (&a, &b)| (sum + mul(a, b, N, &mut w)) % N),
                    0,
                    "invalid singularity certificate"
                );
            }
            record_vector(trace, "Z", &vector);
            c.singular += 1;
            continue;
        };
        let identity = product(&top, &inv, &mut w);
        for i in 0..F {
            for j in 0..F {
                assert_eq!(identity[i][j], u64::from(i == j))
            }
        }
        let lower = rows[F..].to_vec();
        let left = product(&lower, &inv, &mut w);
        let kernel: Matrix = (0..S)
            .map(|i| {
                let mut row: Vec<u64> = left[i].iter().map(|x| (N - x) % N).collect();
                row.extend((0..S).map(|j| u64::from(i == j)));
                row
            })
            .collect();
        assert!(product(&kernel, &rows, &mut w)
            .iter()
            .flatten()
            .all(|&x| x == 0));
        let projected = product(&kernel, &tags, &mut w);
        let mu: [Row; S] = std::array::from_fn(|i| std::array::from_fn(|j| projected[i][j]));
        for row in mu {
            assert!(relation(row, q, &mut w).is_none(), "kernel row relation")
        }
        let Some(scalar) = howell(mu, &mut w) else {
            record_certificate(trace, None, &inv, &kernel, &projected);
            c.missing_scalar += 1;
            continue;
        };
        assert_eq!(smul(scalar, P, &mut w), q, "final scalar check");
        record_certificate(trace, Some(scalar), &inv, &kernel, &projected);
        return Outcome {
            result: Some(Solved {
                scalar,
                rows: mu,
                work: w.clone(),
            }),
            collection: c,
            arithmetic: w,
        };
    }
    Outcome {
        result: None,
        collection: c,
        arithmetic: w,
    }
}
pub(super) fn emit_fixtures() {
    for expected in 1..N {
        let q = smul(expected, P, &mut Work::default());
        let outcome = solve_planted(q, DRAW_CAP, N);
        let answer = outcome.result.expect("planted control exhausted");
        assert_eq!(answer.scalar, expected);
        let mut line = answer.scalar.to_string();
        for row in answer.rows {
            for entry in row {
                write!(&mut line, " {entry}").unwrap()
            }
        }
        println!("{line}");
        eprintln!(
            "target={q:?} collection={:?} arithmetic={:?}",
            outcome.collection, outcome.arithmetic
        );
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn all_targets_through_planted_collection() {
        for expected in 1..N {
            let q = smul(expected, P, &mut Work::default());
            let outcome = solve_planted(q, DRAW_CAP, N);
            let answer = outcome.result.expect("exhausted declared control");
            assert_eq!(answer.scalar, expected);
            assert!(outcome.collection.singular >= 1); // nu=0 has six zero columns
            assert!(outcome.collection.decomposition_failures > 0);
            assert!(outcome.collection.rounds >= 2);
            assert_eq!(
                outcome.collection.draws,
                outcome.collection.rounds * DRAW_CAP as u64
            );
        }
    }
    #[test]
    fn exhaustion_and_singular_round_are_not_success() {
        let q = smul(7, P, &mut Work::default());
        let exhausted = solve_planted(q, 1, N);
        assert!(exhausted.result.is_none());
        assert_eq!(exhausted.collection.exhausted, N);
        assert_eq!(exhausted.collection.draws, N);
        let singular = solve_planted(q, DRAW_CAP, 1);
        assert!(singular.result.is_none());
        assert_eq!(singular.collection.singular, 1);
    }
    #[test]
    fn canonical_generic_decomposition_and_identity_guard() {
        let base = factor_base();
        assert_eq!(base.iter().filter(|p| p.is_some()).count(), 4);
        let mut c = CollectionWork::default();
        let mut w = Work::default();
        assert_eq!(decompose(None, &base, &mut c, &mut w), None);
        assert_eq!(c.identity_rejections, 1);
        for expected in 1..N {
            let q = smul(expected, P, &mut w);
            if let Some([i, j]) = decompose(q, &base, &mut c, &mut w) {
                assert_ne!(base[i].unwrap().0, base[j].unwrap().0);
                assert_eq!(add(base[i], base[j], &mut w), q);
                // Independently exhaust all earlier lexicographic pairs.
                for a in 0..F {
                    for b in 0..F {
                        if (a, b) < (i, j) {
                            if let (Some((x, _)), Some((y, _))) = (base[a], base[b]) {
                                assert!(x == y || add(base[a], base[b], &mut w) != q);
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Export every round, including failed shifts and trailing draws. The result
/// scalar is checked outside the solver and is not an oracle input.
pub(super) fn emit_transcripts() {
    for expected in 1..N {
        let q = smul(expected, P, &mut Work::default());
        let mut trace = Some(Vec::new());
        let outcome = solve_planted_trace(q, DRAW_CAP, N, &mut trace);
        assert_eq!(outcome.result.expect("exhausted").scalar, expected);
        for line in trace.unwrap() {
            println!("{line}")
        }
    }
}
