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
    retained: u64,
    planted: u64,
    trailing_accepted: u64,
    // Maximum live scalar entries in retained rows/tags, excluding capacity,
    // metadata, base points, matrices in later phases and diagnostic transcripts.
    peak_retained_cells: u64,
    exhausted: u64,
    singular: u64,
    missing_scalar: u64,
}
// Disjoint arithmetic phases, including native semantic/certificate checks.
// This is NOT a complete instruction/bit/storage/runtime ledger. In particular
// allocation/copying, other dispatch, formatting and Lean replay are
// outside these counters. Target generation belongs to the test harness only.
#[derive(Debug, Default)]
struct PhaseWork {
    setup: Work,
    collection: Work,
    elimination: Work,
    recovery: Work,
    verification: Work,
}
impl PhaseWork {
    fn total(&self) -> Work {
        let mut total = Work::default();
        for phase in [
            &self.setup,
            &self.collection,
            &self.elimination,
            &self.recovery,
            &self.verification,
        ] {
            total.accumulate(phase);
        }
        total
    }
}
#[derive(Debug)]
struct Outcome {
    result: Option<Solved>,
    collection: CollectionWork,
    arithmetic: Work,
    phases: PhaseWork,
}
fn factor_base(w: &mut Work) -> [Point; F] {
    let mut base = [None; F];
    // Invalid spare labels stay the identity, matching pointOfCanonicalLabel.
    for x in 0..5 {
        for y in 0..17 {
            if valid_counted(Some((x, y)), w) {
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
    // Abstract source predicates and Point-value loads, not CPU instructions.
    w.oracle_identity_tests += 1;
    if q.is_none() {
        c.identity_rejections += 1;
        return None;
    }
    // Ascending labels give lexicographic x/sign bit-string order. For m=2,
    // genericity is exactly distinct x-coordinates of the two affine points.
    for i in 0..F {
        for j in 0..F {
            c.pair_candidates += 1;
            w.oracle_base_reads += 2;
            w.oracle_pair_tests += 1;
            if let (Some((x, _)), Some((y, _))) = (base[i], base[j]) {
                w.oracle_x_tests += 1;
                if x != y {
                    w.oracle_base_reads += 2;
                    w.oracle_sum_tests += 1;
                    if add(base[i], base[j], w) == q {
                        return Some([i, j]);
                    }
                }
            }
        }
    }
    None
}
// The modulus is a fixed public compile-time constant, not per-draw setup.
const TAG_MODULUS: u64 = N * N * N * N;
fn tag(draw: usize, w: &mut Work) -> Row {
    w.tag_calls += 1;
    w.tag_mul += 1;
    w.tag_add += 1;
    w.tag_rem += 1;
    let mut v = (1009 * draw as u64 + 37) % TAG_MODULUS;
    std::array::from_fn(|_| {
        w.tag_rem += 1;
        let digit = v % N;
        w.tag_div += 1;
        v /= N;
        digit
    })
}
// Logical storage events inside these kernels only. Cloning and zero-fill are
// distinct bulk cell counts, not repeated scalar read/write counts. Row swaps
// count Vec row-handle operations. Allocator capacity, headers, bounds checks,
// iterator dispatch, collection/tracing storage and physical bytes are excluded.
fn matrix_read(a: &Matrix, i: usize, j: usize, w: &mut Work) -> u64 {
    w.matrix_reads += 1;
    a[i][j]
}
fn matrix_write(value: u64, a: &mut Matrix, i: usize, j: usize, w: &mut Work) {
    w.matrix_writes += 1;
    a[i][j] = value;
}
fn matrix_clone(a: &Matrix, w: &mut Work) -> Matrix {
    w.matrix_copied_cells += a.iter().map(|row| row.len() as u64).sum::<u64>();
    a.clone()
}
fn row_swap(a: &mut Matrix, i: usize, j: usize, w: &mut Work) {
    w.matrix_row_swaps += 1;
    a.swap(i, j);
}
fn inverse(matrix: &Matrix, w: &mut Work) -> Option<Matrix> {
    let n = matrix.len();
    assert!(matrix.iter().all(|row| row.len() == n));
    let mut a = matrix_clone(matrix, w);
    w.matrix_zero_cells += (n * n) as u64;
    let mut inverse = vec![vec![0; n]; n];
    for i in 0..n {
        matrix_write(1, &mut inverse, i, i, w);
    }
    for c in 0..n {
        let pivot = (c..n).find(|&r| {
            w.pivot_tests += 1;
            matrix_read(&a, r, c, w) != 0
        })?;
        row_swap(&mut a, c, pivot, w);
        row_swap(&mut inverse, c, pivot, w);
        let scale = scalar_inv(matrix_read(&a, c, c, w), w);
        for j in 0..n {
            matrix_write(mul(matrix_read(&a, c, j, w), scale, N, w), &mut a, c, j, w);
            matrix_write(
                mul(matrix_read(&inverse, c, j, w), scale, N, w),
                &mut inverse,
                c,
                j,
                w,
            );
        }
        for r in 0..n {
            if r != c {
                let factor = matrix_read(&a, r, c, w);
                for j in 0..n {
                    matrix_write(
                        sub_mod(
                            matrix_read(&a, r, j, w),
                            mul(factor, matrix_read(&a, c, j, w), N, w),
                            N,
                            w,
                        ),
                        &mut a,
                        r,
                        j,
                        w,
                    );
                    matrix_write(
                        sub_mod(
                            matrix_read(&inverse, r, j, w),
                            mul(factor, matrix_read(&inverse, c, j, w), N, w),
                            N,
                            w,
                        ),
                        &mut inverse,
                        r,
                        j,
                        w,
                    );
                }
            }
        }
    }
    Some(inverse)
}
// Certificate construction remains charged even after failed inversion.
fn null_vector(matrix: &Matrix, w: &mut Work) -> Option<Vec<u64>> {
    let n = matrix.len();
    let mut a = matrix_clone(matrix, w);
    let mut pivots = Vec::new();
    for c in 0..n {
        let r = pivots.len();
        let Some(pivot) = (r..n).find(|&i| {
            w.pivot_tests += 1;
            matrix_read(&a, i, c, w) != 0
        }) else {
            continue;
        };
        row_swap(&mut a, r, pivot, w);
        let scale = scalar_inv(matrix_read(&a, r, c, w), w);
        for j in c..n {
            matrix_write(mul(matrix_read(&a, r, j, w), scale, N, w), &mut a, r, j, w);
        }
        for i in 0..n {
            if i != r {
                let factor = matrix_read(&a, i, c, w);
                for j in c..n {
                    matrix_write(
                        sub_mod(
                            matrix_read(&a, i, j, w),
                            mul(factor, matrix_read(&a, r, j, w), N, w),
                            N,
                            w,
                        ),
                        &mut a,
                        i,
                        j,
                        w,
                    );
                }
            }
        }
        pivots.push(c);
    }
    let free = (0..n).find(|c| {
        !pivots.iter().any(|p| {
            w.pivot_membership_tests += 1;
            p == c
        })
    })?;
    w.vector_zero_cells += n as u64;
    let mut v = vec![0; n];
    w.vector_writes += 1;
    v[free] = 1;
    for (r, &c) in pivots.iter().enumerate().rev() {
        let sum = (c + 1..n).fold(0, |sum, j| {
            w.vector_reads += 1;
            add_mod(sum, mul(matrix_read(&a, r, j, w), v[j], N, w), N, w)
        });
        w.vector_writes += 1;
        v[c] = sub_mod(0, sum, N, w);
    }
    Some(v)
}
// Abstract certificate predicates and scalar reads, not machine instructions.
// Shape/index/iterator work and construction of expected identity entries are
// outside these counters. Short-circuiting follows the original checks.
fn certificate_nonzero(vector: &[u64], w: &mut Work) -> bool {
    vector.iter().any(|&x| {
        w.certificate_reads += 1;
        w.certificate_tests += 1;
        x != 0
    })
}
fn certificate_null(matrix: &Matrix, vector: &[u64], w: &mut Work) -> bool {
    assert!(matrix.iter().all(|row| row.len() == vector.len()));
    matrix.iter().all(|row| {
        let sum = row.iter().zip(vector).fold(0, |sum, (&a, &b)| {
            w.certificate_reads += 2;
            add_mod(sum, mul(a, b, N, w), N, w)
        });
        w.certificate_tests += 1;
        sum == 0
    })
}
fn certificate_identity(matrix: &Matrix, w: &mut Work) -> bool {
    assert!(matrix.iter().all(|row| row.len() == matrix.len()));
    matrix.iter().enumerate().all(|(i, row)| {
        row.iter().enumerate().all(|(j, &x)| {
            w.certificate_reads += 1;
            w.certificate_tests += 1;
            x == u64::from(i == j)
        })
    })
}
fn certificate_zero(matrix: &Matrix, w: &mut Work) -> bool {
    matrix.iter().flatten().all(|&x| {
        w.certificate_reads += 1;
        w.certificate_tests += 1;
        x == 0
    })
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
                .map(|j| {
                    w.matrix_writes += 1;
                    (0..b.len()).fold(0, |sum, k| {
                        add_mod(
                            sum,
                            mul(matrix_read(a, i, k, w), matrix_read(b, k, j, w), N, w),
                            N,
                            w,
                        )
                    })
                })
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
    let mut phases = PhaseWork::default();
    assert!(q.is_some());
    for point in [P, H1, H2, q] {
        assert!(valid_counted(point, &mut w));
        w.certificate_point_tests += 1;
        assert!(smul(N, point, &mut w).is_none())
    }
    let base = factor_base(&mut w);
    phases.setup = w.clone();
    for nu in 0..shifts {
        c.rounds += 1;
        let collection_start = w.clone();
        let accepted_before = c.accepted;
        if let Some(lines) = trace {
            let (x, y) = q.unwrap();
            lines.push(format!("R {x} {y} {nu}"));
        }
        let mut rows: Matrix = Vec::new();
        let mut tags: Matrix = Vec::new();
        for draw in 0..draw_cap {
            c.draws += 1;
            let a = tag(draw, &mut w);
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
                        c.trailing_accepted += 1;
                        record_draw(trace, Some(labels), F + S, a, &[0; F], presented);
                        continue;
                    }
                    c.retained += 1;
                    w.collection_zero_cells += F as u64;
                    let mut row = vec![0; F];
                    for label in labels {
                        w.collection_row_reads += 1;
                        w.collection_row_writes += 1;
                        row[label] = add_mod(row[label], 1, N, &mut w)
                    }
                    // The first f accepted rows are planted; rejected draws
                    // never advance the planted index.
                    if rows.len() < F {
                        c.planted += 1;
                        w.collection_row_reads += 1;
                        w.collection_row_writes += 1;
                        let index = rows.len();
                        row[index] = sub_mod(row[index], reduce(nu, N, &mut w), N, &mut w);
                    }
                    let reconstructed = row.iter().zip(base).fold(None, |sum, (&n, p)| {
                        w.collection_row_reads += 1;
                        let term = smul(n, p, &mut w);
                        add(sum, term, &mut w)
                    });
                    w.certificate_point_tests += 1;
                    assert_eq!(reconstructed, ev, "planted row relation");
                    record_draw(trace, Some(labels), rows.len(), a, &row, presented);
                    w.collection_row_pushes += 1;
                    rows.push(row);
                    w.collection_tag_copied_cells += a.len() as u64;
                    w.collection_tag_pushes += 1;
                    tags.push(a.to_vec());
                    c.peak_retained_cells = c
                        .peak_retained_cells
                        .max((rows.len() * F + tags.len() * 4) as u64);
                }
            }
        }
        if let Some(lines) = trace {
            lines.push(format!("S {} {}", c.accepted - accepted_before, rows.len()));
        }
        phases.collection.accumulate(&w.since(&collection_start));
        if rows.len() != F + S {
            record_vector(trace, "X", &[]);
            c.exhausted += 1;
            continue;
        }
        let elimination_start = w.clone();
        w.assembly_copied_cells += (F * F) as u64;
        let top = rows[..F].to_vec();
        let Some(inv) = inverse(&top, &mut w) else {
            let vector = null_vector(&top, &mut w).expect("missing singularity certificate");
            assert!(certificate_nonzero(&vector, &mut w));
            assert!(
                certificate_null(&top, &vector, &mut w),
                "invalid singularity certificate"
            );
            record_vector(trace, "Z", &vector);
            c.singular += 1;
            phases.elimination.accumulate(&w.since(&elimination_start));
            continue;
        };
        let identity = product(&top, &inv, &mut w);
        assert!(certificate_identity(&identity, &mut w));
        w.assembly_copied_cells += (S * F) as u64;
        let lower = rows[F..].to_vec();
        let left = product(&lower, &inv, &mut w);
        let kernel: Matrix = (0..S)
            .map(|i| {
                let mut row: Vec<u64> = left[i]
                    .iter()
                    .map(|&x| {
                        w.assembly_reads += 1;
                        w.assembly_writes += 1;
                        sub_mod(0, x, N, &mut w)
                    })
                    .collect();
                row.extend((0..S).map(|j| {
                    w.assembly_writes += 1;
                    u64::from(i == j)
                }));
                row
            })
            .collect();
        let kernel_product = product(&kernel, &rows, &mut w);
        assert!(certificate_zero(&kernel_product, &mut w));
        let projected = product(&kernel, &tags, &mut w);
        let mu: [Row; S] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                w.assembly_reads += 1;
                w.assembly_writes += 1;
                projected[i][j]
            })
        });
        for row in mu {
            w.certificate_point_tests += 1;
            assert!(relation(row, q, &mut w).is_none(), "kernel row relation")
        }
        phases.elimination.accumulate(&w.since(&elimination_start));
        let recovery_start = w.clone();
        let recovered = howell(mu, &mut w);
        phases.recovery.accumulate(&w.since(&recovery_start));
        let Some(scalar) = recovered else {
            record_certificate(trace, None, &inv, &kernel, &projected);
            c.missing_scalar += 1;
            continue;
        };
        let verification_start = w.clone();
        w.certificate_point_tests += 1;
        assert_eq!(smul(scalar, P, &mut w), q, "final scalar check");
        phases
            .verification
            .accumulate(&w.since(&verification_start));
        assert_eq!(phases.total(), w, "successful phase accounting");
        record_certificate(trace, Some(scalar), &inv, &kernel, &projected);
        return Outcome {
            result: Some(Solved {
                scalar,
                rows: mu,
                work: w.clone(),
            }),
            collection: c,
            arithmetic: w,
            phases,
        };
    }
    assert_eq!(phases.total(), w, "unsuccessful phase accounting");
    Outcome {
        result: None,
        collection: c,
        arithmetic: w,
        phases,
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
            "target={q:?} collection={:?} partial_arithmetic={:?} phases={:?}",
            outcome.collection, outcome.arithmetic, outcome.phases
        );
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn assert_collection_ledger(outcome: &Outcome) {
        let c = &outcome.collection;
        let w = &outcome.arithmetic;
        let nonsingular = c.rounds - c.exhausted - c.singular;
        assert_eq!(
            w.assembly_copied_cells,
            (F * F) as u64 * (c.rounds - c.exhausted) + (S * F) as u64 * nonsingular
        );
        assert_eq!(w.assembly_reads, (S * F + S * 4) as u64 * nonsingular);
        assert_eq!(
            w.assembly_writes,
            (S * (F + S) + S * 4) as u64 * nonsingular
        );
        assert_eq!(
            w.certificate_reads - w.certificate_tests,
            (2 * F * F - F) as u64 * c.singular
        );
        assert_eq!(
            w.certificate_point_tests,
            4 + c.retained + S as u64 * nonsingular + u64::from(outcome.result.is_some())
        );
        assert_eq!(
            w.assembly_copied_cells,
            outcome.phases.elimination.assembly_copied_cells
        );
        assert_eq!(
            w.certificate_tests,
            outcome.phases.elimination.certificate_tests
        );
        assert_eq!(outcome.phases.setup.certificate_point_tests, 4);
        assert_eq!(
            outcome.phases.collection.certificate_point_tests,
            c.retained
        );
        assert_eq!(
            outcome.phases.elimination.certificate_point_tests,
            S as u64 * nonsingular
        );
        assert_eq!(
            outcome.phases.verification.certificate_point_tests,
            u64::from(outcome.result.is_some())
        );
        assert_eq!(w.oracle_identity_tests, c.draws);
        assert_eq!(w.oracle_pair_tests, c.pair_candidates);
        assert_eq!(
            w.oracle_base_reads,
            2 * (w.oracle_pair_tests + w.oracle_sum_tests)
        );
        assert!(w.oracle_x_tests <= w.oracle_pair_tests);
        assert!(w.oracle_sum_tests <= w.oracle_x_tests);
        assert_eq!(
            w.oracle_identity_tests,
            outcome.phases.collection.oracle_identity_tests
        );
        assert_eq!(
            w.oracle_base_reads,
            outcome.phases.collection.oracle_base_reads
        );
        assert_eq!(
            w.oracle_sum_tests,
            outcome.phases.collection.oracle_sum_tests
        );
        assert_eq!(c.accepted, c.retained + c.trailing_accepted);
        assert_eq!(c.draws, c.accepted + c.decomposition_failures);
        assert_eq!(w.collection_zero_cells, F as u64 * c.retained);
        assert_eq!(
            w.collection_row_reads,
            (F as u64 + 2) * c.retained + c.planted
        );
        assert_eq!(w.collection_row_writes, 2 * c.retained + c.planted);
        assert_eq!(w.collection_tag_copied_cells, 4 * c.retained);
        assert_eq!(w.collection_row_pushes, c.retained);
        assert_eq!(w.collection_tag_pushes, c.retained);
        assert_eq!(
            w.collection_zero_cells,
            outcome.phases.collection.collection_zero_cells
        );
        assert_eq!(
            w.collection_row_reads,
            outcome.phases.collection.collection_row_reads
        );
        assert_eq!(
            w.collection_row_writes,
            outcome.phases.collection.collection_row_writes
        );
        assert_eq!(
            w.collection_tag_copied_cells,
            outcome.phases.collection.collection_tag_copied_cells
        );
        assert!(c.peak_retained_cells <= ((F + S) * (F + 4)) as u64);
    }
    #[test]
    fn oracle_rejection_and_early_success_counts() {
        let mut c = CollectionWork::default();
        let mut w = Work::default();
        let base = factor_base(&mut Work::default());
        assert_eq!(decompose(None, &base, &mut c, &mut w), None);
        assert_eq!(w.oracle_identity_tests, 1);
        assert_eq!(w.oracle_pair_tests, 0);
        assert_eq!(w.oracle_base_reads, 0);
        let mut c = CollectionWork::default();
        let mut w = Work::default();
        assert_eq!(decompose(P, &[None; F], &mut c, &mut w), None);
        assert_eq!(w.oracle_pair_tests, (F * F) as u64);
        assert_eq!(w.oracle_base_reads, (2 * F * F) as u64);
        assert_eq!(w.oracle_x_tests, 0);
        assert_eq!(w.oracle_sum_tests, 0);
        let mut c = CollectionWork::default();
        let mut w = Work::default();
        assert_eq!(decompose(P, &[P; F], &mut c, &mut w), None);
        assert_eq!(w.oracle_pair_tests, (F * F) as u64);
        assert_eq!(w.oracle_x_tests, (F * F) as u64);
        assert_eq!(w.oracle_sum_tests, 0);
        assert_eq!(w.point_add, 0);
        let target = add(base[0], base[6], &mut Work::default());
        let mut c = CollectionWork::default();
        let mut w = Work::default();
        assert_eq!(decompose(target, &base, &mut c, &mut w), Some([0, 6]));
        assert_eq!(w.oracle_identity_tests, 1);
        assert_eq!(w.oracle_pair_tests, 7);
        assert_eq!(w.oracle_x_tests, 3);
        assert_eq!(w.oracle_sum_tests, 1);
        assert_eq!(w.oracle_base_reads, 16);
        assert_eq!(w.point_add, 1);
    }
    #[test]
    fn certificate_checks_retain_short_circuit_costs() {
        let mut w = Work::default();
        assert!(certificate_nonzero(&[0, 1, 0], &mut w));
        assert_eq!((w.certificate_reads, w.certificate_tests), (2, 2));
        let mut w = Work::default();
        assert!(!certificate_nonzero(&[0, 0, 0], &mut w));
        assert_eq!((w.certificate_reads, w.certificate_tests), (3, 3));
        let mut w = Work::default();
        assert!(!certificate_identity(&vec![vec![0, 0], vec![0, 1]], &mut w));
        assert_eq!((w.certificate_reads, w.certificate_tests), (1, 1));
        let mut w = Work::default();
        assert!(certificate_identity(&vec![vec![1, 0], vec![0, 1]], &mut w));
        assert_eq!((w.certificate_reads, w.certificate_tests), (4, 4));
        let mut w = Work::default();
        assert!(!certificate_zero(&vec![vec![0, 1], vec![0, 0]], &mut w));
        assert_eq!((w.certificate_reads, w.certificate_tests), (2, 2));
        let mut w = Work::default();
        assert!(!certificate_null(
            &vec![vec![1, 0], vec![0, 0]],
            &[1, 0],
            &mut w
        ));
        assert_eq!((w.certificate_reads, w.certificate_tests), (4, 1));
        assert_eq!(w.field_mul, 2);
        let mut w = Work::default();
        assert!(certificate_null(
            &vec![vec![0, 1], vec![0, 2]],
            &[1, 0],
            &mut w
        ));
        assert_eq!((w.certificate_reads, w.certificate_tests), (8, 2));
        assert_eq!(w.field_mul, 4);
    }
    #[test]
    fn partial_and_trailing_collection_storage() {
        let target = smul(7, P, &mut Work::default());
        let mut saw_partial = false;
        let mut saw_trailing = false;
        for cap in [0, 1, 17, 128, DRAW_CAP] {
            for shifts in [0, 1, 2] {
                let outcome = solve_planted(target, cap, shifts);
                assert_collection_ledger(&outcome);
                if outcome.collection.rounds == 0 || cap == 0 {
                    assert_eq!(outcome.collection.peak_retained_cells, 0);
                }
                saw_partial |=
                    outcome.collection.retained > 0 && outcome.collection.retained < (F + S) as u64;
                saw_trailing |= outcome.collection.trailing_accepted > 0;
            }
        }
        assert!(saw_partial);
        assert!(saw_trailing);
    }
    #[test]
    fn matrix_kernel_storage_and_search_contracts() {
        let mut w = Work::default();
        assert_eq!(inverse(&vec![vec![1]], &mut w), Some(vec![vec![1]]));
        assert_eq!(w.matrix_copied_cells, 1);
        assert_eq!(w.matrix_zero_cells, 1);
        assert_eq!(w.matrix_reads, 4);
        assert_eq!(w.matrix_writes, 3);
        assert_eq!(w.matrix_row_swaps, 2); // includes self-swaps
        assert_eq!(w.pivot_tests, 1);
        let zero = vec![vec![0; 2]; 2];
        let mut w = Work::default();
        assert!(inverse(&zero, &mut w).is_none());
        assert_eq!(w.matrix_copied_cells, 4);
        assert_eq!(w.matrix_zero_cells, 4);
        assert_eq!(w.matrix_reads, 2);
        assert_eq!(w.matrix_writes, 2);
        assert_eq!(w.matrix_row_swaps, 0);
        assert_eq!(w.pivot_tests, 2);
        let mut w = Work::default();
        assert_eq!(null_vector(&zero, &mut w), Some(vec![1, 0]));
        assert_eq!(w.matrix_copied_cells, 4);
        assert_eq!(w.matrix_reads, 4);
        assert_eq!(w.pivot_tests, 4);
        assert_eq!(w.pivot_membership_tests, 0);
        assert_eq!(w.vector_zero_cells, 2);
        assert_eq!(w.vector_writes, 1);
        let mut w = Work::default();
        assert!(null_vector(&vec![vec![1, 0], vec![0, 1]], &mut w).is_none());
        assert_eq!(w.pivot_tests, 2);
        assert_eq!(w.pivot_membership_tests, 3);
        assert_eq!(w.vector_zero_cells, 0);
        let mut w = Work::default();
        assert_eq!(
            product(
                &vec![vec![1, 2, 3], vec![4, 5, 6]],
                &vec![vec![7], vec![8], vec![9]],
                &mut w
            ),
            vec![vec![12], vec![8]]
        );
        assert_eq!(w.matrix_reads, 12);
        assert_eq!(w.matrix_writes, 2);
        assert_eq!(w.matrix_copied_cells, 0);
        assert_eq!(w.matrix_zero_cells, 0);
    }
    #[test]
    fn frozen_tag_digits_and_counts() {
        for draw in 0..DRAW_CAP {
            let mut work = Work::default();
            let digits = tag(draw, &mut work);
            assert!(digits.iter().all(|&digit| digit < N));
            let reconstructed = digits.iter().rev().fold(0, |sum, &digit| sum * N + digit);
            assert_eq!(reconstructed, (1009 * draw as u64 + 37) % N.pow(4));
            assert_eq!(work.tag_calls, 1);
            assert_eq!(work.tag_mul, 1);
            assert_eq!(work.tag_add, 1);
            assert_eq!(work.tag_div, 4);
            assert_eq!(work.tag_rem, 5);
        }
    }
    #[test]
    fn all_targets_through_planted_collection() {
        for expected in 1..N {
            let q = smul(expected, P, &mut Work::default());
            let outcome = solve_planted(q, DRAW_CAP, N);
            assert_collection_ledger(&outcome);
            assert_eq!(
                outcome.collection.retained,
                (F + S) as u64 * outcome.collection.rounds
            );
            assert_eq!(
                outcome.collection.planted,
                F as u64 * outcome.collection.rounds
            );
            assert_eq!(
                outcome.collection.peak_retained_cells,
                ((F + S) * (F + 4)) as u64
            );
            let answer = outcome.result.expect("exhausted declared control");
            assert_eq!(answer.scalar, expected);
            let w = &outcome.arithmetic;
            assert_eq!(w.howell_reads, outcome.phases.recovery.howell_reads);
            assert_eq!(w.howell_writes, outcome.phases.recovery.howell_writes);
            assert_eq!(
                w.howell_pivot_tests,
                outcome.phases.recovery.howell_pivot_tests
            );
            let calls = outcome.collection.missing_scalar + 1;
            assert!(w.howell_copied_cells >= 16 * calls);
            assert_eq!(w.howell_copied_cells, 16 * calls + w.howell_writes / 4);
            assert!(w.matrix_reads >= w.pivot_tests);
            assert!(w.matrix_copied_cells > 0);
            assert!(w.matrix_zero_cells > 0);
            assert_eq!(w.matrix_reads, outcome.phases.elimination.matrix_reads);
            assert_eq!(w.matrix_writes, outcome.phases.elimination.matrix_writes);
            assert_eq!(w.pivot_tests, outcome.phases.elimination.pivot_tests);
            assert_eq!(w.tag_calls, outcome.collection.draws);
            assert_eq!(w.tag_mul, w.tag_calls);
            assert_eq!(w.tag_add, w.tag_calls);
            assert_eq!(w.tag_div, 4 * w.tag_calls);
            assert_eq!(w.tag_rem, 5 * w.tag_calls);
            assert_eq!(outcome.phases.collection.tag_calls, w.tag_calls);
            assert_eq!(w.smul_loop_tests, w.smul_bit_tests + w.smul_calls);
            assert_eq!(w.smul_shifts, w.smul_bit_tests);
            assert_eq!(w.inv_loop_tests, w.inv_bit_tests + w.field_inverse);
            assert_eq!(w.inv_shifts, w.inv_bit_tests);
            assert_eq!(w.inv_exponent_sub, w.field_inverse);
            assert!(outcome.arithmetic.field_add > 0);
            assert!(outcome.arithmetic.field_sub > 0);
            // Each primitive reduces once; each planted row additionally reduces nu.
            assert_eq!(
                outcome.arithmetic.residue_reduce,
                outcome.arithmetic.field_add
                    + outcome.arithmetic.field_sub
                    + outcome.arithmetic.field_mul
                    + F as u64 * outcome.collection.rounds
            );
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
    fn phase_ledger_covers_setup_and_unsuccessful_prefixes() {
        let q = smul(7, P, &mut Work::default());
        let setup = solve_planted(q, DRAW_CAP, 0);
        assert!(setup.result.is_none());
        // Four public points and every one of the 5*17 candidate coordinates.
        assert_eq!(setup.phases.setup.coordinate_checks, 4 + 5 * 17);
        assert_eq!(setup.arithmetic, setup.phases.setup);
        assert!(setup.arithmetic.field_mul >= 4 * (4 + 5 * 17));
        let exhausted = solve_planted(q, 1, N);
        assert_eq!(exhausted.phases.setup, setup.phases.setup);
        assert!(exhausted.phases.collection.point_add > 0);
        assert_eq!(exhausted.phases.elimination, Work::default());
        assert_eq!(exhausted.phases.recovery, Work::default());
        assert_eq!(exhausted.phases.verification, Work::default());
        let singular = solve_planted(q, DRAW_CAP, 1);
        assert!(singular.phases.elimination.field_mul > 0);
        assert_eq!(singular.phases.recovery, Work::default());
        assert_eq!(singular.phases.verification, Work::default());
        let complete = solve_planted(q, DRAW_CAP, N);
        assert_eq!(complete.phases.setup, setup.phases.setup);
        assert!(complete.phases.collection.point_add >= singular.phases.collection.point_add);
        assert!(complete.phases.elimination.field_mul >= singular.phases.elimination.field_mul);
        assert!(complete.phases.recovery.howell_mul > 0);
        assert!(complete.phases.verification.point_add > 0);
        let mut trace = Some(Vec::new());
        let traced = solve_planted_trace(q, DRAW_CAP, N, &mut trace);
        // Diagnostic serialization is deliberately outside this arithmetic model.
        assert_eq!(traced.arithmetic, complete.arithmetic);
        assert_eq!(traced.phases.total(), complete.phases.total());
        assert!(!trace.unwrap().is_empty());
        let mut missing_scalar_prefixes = 0;
        for expected in 1..N {
            let target = smul(expected, P, &mut Work::default());
            for shifts in 1..=N {
                let outcome = solve_planted(target, DRAW_CAP, shifts);
                if outcome.result.is_some() {
                    break;
                }
                if outcome.collection.missing_scalar > 0 {
                    missing_scalar_prefixes += 1;
                    assert!(outcome.phases.recovery.howell_mul > 0);
                    assert!(outcome.phases.recovery.howell_reads > 0);
                    assert!(outcome.phases.recovery.howell_pivot_tests > 0);
                    assert!(
                        outcome.phases.recovery.howell_copied_cells
                            >= 16 * outcome.collection.missing_scalar
                    );
                    assert_eq!(outcome.phases.verification, Work::default());
                }
            }
        }
        assert!(
            missing_scalar_prefixes > 0,
            "missing-scalar retry must be exercised"
        );
    }
    #[test]
    fn canonical_generic_decomposition_and_identity_guard() {
        let base = factor_base(&mut Work::default());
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
