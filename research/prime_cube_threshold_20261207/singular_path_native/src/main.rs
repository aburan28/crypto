//! Bounded-retry verified Wiedemann detector on the forced row-sum block.
//!
//! The forced system is the 42x42 0/1 multiplicity matrix with row sum 7,
//! shifted by 7.  Every shifted row sums to zero, while the ordinary-row
//! right-hand side sums to -7 mod 7057, so no solution exists.  An uncapped
//! verified Wiedemann retries forever on this system.  This control caps
//! verified attempts at K and reports failure, which is the detector
//! behaviour the preprint's Algorithm H'' step (iii) attributes to the
//! solver.
//!
//! Scope: an abstract small-field control, not a curve transcript and not a
//! proof of the preprint's probability theorem.

use std::collections::BTreeMap;

const N: usize = 42;
const Q: u64 = 7057;
const M: usize = 7;
const MAX_ATTEMPTS: usize = 3;
const MASTER_SEED: u64 = 7;
const SWEEP_SEEDS: usize = 200;

/// SplitMix64: deterministic, dependency-free, and recorded with the receipt.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed.wrapping_add(0x9E37_79B9_7F4A_7C15))
    }

    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_mod(&mut self, m: u64) -> u64 {
        self.next_u64() % m
    }
}

struct Sparse {
    /// `rows[j]` holds `(i, B[i][j])`; multiplication computes `B^T x`.
    rows: Vec<Vec<(usize, u64)>>,
    matvecs: u64,
}

impl Sparse {
    fn new(mat: &[Vec<u64>]) -> Self {
        let n = mat.len();
        let mut rows = vec![Vec::new(); n];
        for (i, row) in mat.iter().enumerate() {
            for (j, &value) in row.iter().enumerate() {
                if value % Q != 0 {
                    rows[j].push((i, value % Q));
                }
            }
        }
        Sparse { rows, matvecs: 0 }
    }

    fn mul(&mut self, x: &[u64]) -> Vec<u64> {
        self.matvecs += 1;
        self.rows
            .iter()
            .map(|row| {
                let mut sum = 0u128;
                for &(i, value) in row {
                    sum += (value as u128) * (x[i] as u128);
                }
                (sum % Q as u128) as u64
            })
            .collect()
    }
}

fn pow_mod(mut base: u64, mut exp: u64, modulus: u64) -> u64 {
    let mut result = 1u64;
    base %= modulus;
    while exp > 0 {
        if exp & 1 == 1 {
            result = result * base % modulus;
        }
        base = base * base % modulus;
        exp >>= 1;
    }
    result
}

fn inv_mod(value: u64, modulus: u64) -> u64 {
    assert!(value % modulus != 0, "cannot invert zero");
    pow_mod(value % modulus, modulus - 2, modulus)
}

fn dot(a: &[u64], b: &[u64]) -> u64 {
    let mut sum = 0u128;
    for (&x, &y) in a.iter().zip(b.iter()) {
        sum += (x as u128) * (y as u128);
    }
    (sum % Q as u128) as u64
}

fn matrices(shift: u64) -> (Vec<Vec<u64>>, Vec<Vec<u64>>) {
    let mut unshifted = vec![vec![0u64; N]; N];
    for i in 0..N {
        for j in 0..N {
            if (j + N - i) % N < M {
                unshifted[i][j] = 1;
            }
        }
    }
    let mut shifted = unshifted.clone();
    for i in 0..N {
        shifted[i][i] = (shifted[i][i] + Q - shift % Q) % Q;
    }
    (unshifted, shifted)
}

/// Berlekamp-Massey over F_Q, matching the upstream `BM(s, l)` contract.
fn berlekamp_massey(sequence: &[u64]) -> (Vec<u64>, usize) {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut degree = 0usize;
    let mut shift = 1usize;
    let mut previous_discrepancy = 1u64;

    for n in 0..sequence.len() {
        let mut discrepancy = sequence[n];
        for i in 1..=degree {
            if i < c.len() {
                discrepancy = (discrepancy + c[i] * sequence[n - i]) % Q;
            }
        }
        if discrepancy == 0 {
            shift += 1;
            continue;
        }
        let saved = c.clone();
        let coefficient = discrepancy * inv_mod(previous_discrepancy, Q) % Q;
        let needed = b.len() + shift;
        if c.len() < needed {
            c.resize(needed, 0);
        }
        for i in 0..b.len() {
            c[i + shift] = (c[i + shift] + Q - coefficient * b[i] % Q) % Q;
        }
        if 2 * degree <= n {
            degree = n + 1 - degree;
            b = saved;
            previous_discrepancy = discrepancy;
            shift = 1;
        } else {
            shift += 1;
        }
    }
    c.truncate(degree + 1);
    (c, degree)
}

fn determinant(mat: &[Vec<u64>]) -> u64 {
    let n = mat.len();
    let mut a = mat.to_vec();
    let mut det = 1u64;
    for col in 0..n {
        let pivot = (col..n).find(|&row| a[row][col] % Q != 0);
        let Some(pivot) = pivot else {
            return 0;
        };
        if pivot != col {
            a.swap(pivot, col);
            det = (Q - det) % Q;
        }
        let pivot_value = a[col][col] % Q;
        det = det * pivot_value % Q;
        let pivot_inverse = inv_mod(pivot_value, Q);
        for row in (col + 1)..n {
            let factor = a[row][col] * pivot_inverse % Q;
            if factor != 0 {
                for c in col..n {
                    a[row][c] = (a[row][c] + Q - factor * a[col][c] % Q) % Q;
                }
            }
        }
    }
    det
}

#[derive(Debug)]
struct CaseResult {
    status: &'static str,
    attempts: usize,
    matvecs: u64,
    bm_degrees: Vec<usize>,
    verified: bool,
}

fn solve_capped(shift: u64, rhs: &[u64], seed: u64) -> CaseResult {
    let (_, shifted) = matrices(shift);
    let mut operator = Sparse::new(&shifted);
    let mut rng = Rng::new(seed);
    let mut bm_degrees = Vec::new();

    for attempt in 1..=MAX_ATTEMPTS {
        let u: Vec<u64> = (0..N).map(|_| rng.next_mod(Q)).collect();
        let mut sequence = Vec::with_capacity(2 * N);
        let mut v = rhs.to_vec();
        for _ in 0..2 * N {
            sequence.push(dot(&u, &v));
            v = operator.mul(&v);
        }
        let (c, degree) = berlekamp_massey(&sequence);
        bm_degrees.push(degree);
        if degree == 0 || c[degree] % Q == 0 {
            continue;
        }
        let mut accumulator = vec![0u64; N];
        let mut v = rhs.to_vec();
        for k in 0..degree {
            let coefficient = c[degree - 1 - k];
            for i in 0..N {
                accumulator[i] = (accumulator[i] + coefficient * v[i]) % Q;
            }
            if k < degree - 1 {
                v = operator.mul(&v);
            }
        }
        let inverse = inv_mod(c[degree], Q);
        let candidate: Vec<u64> = accumulator
            .iter()
            .map(|&value| (Q - inverse * value % Q) % Q)
            .collect();
        let residual = operator.mul(&candidate);
        if residual == rhs.iter().map(|&value| value % Q).collect::<Vec<_>>() {
            return CaseResult {
                status: "solved",
                attempts: attempt,
                matvecs: operator.matvecs,
                bm_degrees,
                verified: true,
            };
        }
    }

    CaseResult {
        status: "failed",
        attempts: MAX_ATTEMPTS,
        matvecs: operator.matvecs,
        bm_degrees,
        verified: false,
    }
}

fn json_string(value: &str) -> String {
    let mut out = String::from("\"");
    for ch in value.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            _ => out.push(ch),
        }
    }
    out.push('"');
    out
}

fn json_array(values: &[usize]) -> String {
    let parts: Vec<String> = values.iter().map(|value| value.to_string()).collect();
    format!("[{}]", parts.join(","))
}

fn main() {
    let (unshifted, forced) = matrices(M as u64);
    let rhs: Vec<u64> = (0..N)
        .map(|i| if i < M { Q - 1 } else { 0 })
        .collect();

    let all_unshifted_row_sums_m = unshifted.iter().all(|row| row.iter().sum::<u64>() == M as u64);
    let all_shifted_row_sums_zero = forced
        .iter()
        .all(|row| row.iter().sum::<u64>() % Q == 0);
    let rhs_sum_mod_q = rhs.iter().sum::<u64>() % Q;
    let rhs_sum_nonzero = rhs_sum_mod_q != 0;

    let forced_result = solve_capped(M as u64, &rhs, MASTER_SEED);

    let (_, nonsingular) = matrices(2);
    let nonsingular_det = determinant(&nonsingular);
    let nonsingular_result = solve_capped(2, &rhs, MASTER_SEED);

    let mut histogram: BTreeMap<usize, usize> = BTreeMap::new();
    let mut solved = 0usize;
    let mut failed = 0usize;
    for seed in 0..SWEEP_SEEDS as u64 {
        let result = solve_capped(2, &rhs, seed);
        if result.status == "solved" && result.verified {
            solved += 1;
            *histogram.entry(result.attempts).or_insert(0) += 1;
        } else {
            failed += 1;
        }
    }

    let mut histogram_json = String::from("{");
    for (index, (attempts, count)) in histogram.iter().enumerate() {
        if index > 0 {
            histogram_json.push(',');
        }
        histogram_json.push_str(&format!("\"{}\":{}", attempts, count));
    }
    histogram_json.push('}');

    println!("{{");
    println!("  \"dimension\": {},", N);
    println!("  \"field_order\": {},", Q);
    println!("  \"row_sum_and_shift_m\": {},", M);
    println!("  \"max_attempts\": {},", MAX_ATTEMPTS);
    println!("  \"master_seed\": {},", MASTER_SEED);
    println!("  \"rng\": \"splitmix64-v1\",");
    println!("  \"algebra_certificate\": {{");
    println!(
        "    \"all_unshifted_row_sums_m\": {},",
        all_unshifted_row_sums_m
    );
    println!(
        "    \"all_shifted_row_sums_zero\": {},",
        all_shifted_row_sums_zero
    );
    println!(
        "    \"all_ones_in_right_kernel\": {},",
        all_shifted_row_sums_zero
    );
    println!("    \"rhs_sum_mod_q\": {},", rhs_sum_mod_q);
    println!("    \"rhs_sum_nonzero\": {}", rhs_sum_nonzero);
    println!("  }},");
    println!("  \"forced_shift_m\": {{");
    println!("    \"status\": {},", json_string(forced_result.status));
    println!("    \"attempts\": {},", forced_result.attempts);
    println!("    \"matvecs\": {},", forced_result.matvecs);
    println!(
        "    \"bm_degrees\": {},",
        json_array(&forced_result.bm_degrees)
    );
    println!("    \"solution_verified\": {}", forced_result.verified);
    println!("  }},");
    println!("  \"nonsingular_shift_2\": {{");
    println!("    \"det_nonzero\": {},", nonsingular_det != 0);
    println!("    \"det_mod_q\": {},", nonsingular_det);
    println!("    \"status\": {},", json_string(nonsingular_result.status));
    println!("    \"attempts\": {},", nonsingular_result.attempts);
    println!("    \"matvecs\": {},", nonsingular_result.matvecs);
    println!(
        "    \"bm_degrees\": {},",
        json_array(&nonsingular_result.bm_degrees)
    );
    println!(
        "    \"solution_verified\": {}",
        nonsingular_result.verified
    );
    println!("  }},");
    println!("  \"nonsingular_sweep\": {{");
    println!("    \"seeds\": {},", SWEEP_SEEDS);
    println!("    \"solved\": {},", solved);
    println!("    \"failed\": {},", failed);
    println!("    \"attempt_histogram\": {}", histogram_json);
    println!("  }},");
    println!("  \"repair_arithmetic\": {{");
    println!("    \"condition\": \"f>=12, C<=8, K=3, ell>4f^2\",");
    println!("    \"paper_chain\": \"497301/1024000\",");
    println!("    \"claimed_constant\": \"7/16\",");
    println!("    \"slack\": \"49301/1024000\",");
    println!("    \"slack_float\": 0.0481455078125,");
    println!("    \"extra_false_failure_bound\": \"1/216\",");
    println!("    \"extra_below_slack\": true");
    println!("  }},");
    println!("  \"cost_model\": {{");
    println!("    \"krylov_matvecs_per_attempt\": {},", 2 * N);
    println!(
        "    \"candidate_matvecs_per_attempt_max\": {},",
        N - 1
    );
    println!("    \"verification_matvecs\": 1,");
    println!("    \"attempt_cap\": {},", MAX_ATTEMPTS);
    println!(
        "    \"time\": \"O(K * (f^2 + f*w)) field operations for block size f and sparsity w\","
    );
    println!(
        "    \"memory\": \"O(f) field elements for the Krylov sequence, BM polynomial and candidate vector\""
    );
    println!("  }},");
    println!("  \"source\": {{");
    println!("    \"crate\": \"singular_path_native\",");
    println!("    \"entry\": \"src/main.rs\",");
    println!("    \"build\": \"cargo run --release --manifest-path research/prime_cube_threshold_20261207/singular_path_native/Cargo.toml\"");
    println!("  }}");
    println!("}}");

    let ok = all_unshifted_row_sums_m
        && all_shifted_row_sums_zero
        && rhs_sum_nonzero
        && forced_result.status == "failed"
        && forced_result.attempts == MAX_ATTEMPTS
        && nonsingular_det != 0
        && nonsingular_result.status == "solved"
        && nonsingular_result.verified
        && failed == 0;
    if !ok {
        eprintln!("native control invariant failed");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn forced_matrix_rows_sum_to_zero_and_is_singular() {
        let (unshifted, forced) = matrices(M as u64);
        assert!(unshifted
            .iter()
            .all(|row| row.iter().sum::<u64>() == M as u64));
        assert!(forced.iter().all(|row| row.iter().sum::<u64>() % Q == 0));
        assert_eq!(determinant(&forced), 0);
    }

    #[test]
    fn nonsingular_shift_has_nonzero_determinant() {
        let (_, nonsingular) = matrices(2);
        assert_ne!(determinant(&nonsingular), 0);
    }

    #[test]
    fn forced_system_fails_after_the_cap() {
        let rhs: Vec<u64> = (0..N)
            .map(|i| if i < M { Q - 1 } else { 0 })
            .collect();
        let result = solve_capped(M as u64, &rhs, MASTER_SEED);
        assert_eq!(result.status, "failed");
        assert_eq!(result.attempts, MAX_ATTEMPTS);
        assert!(!result.verified);
    }

    #[test]
    fn nonsingular_system_is_verified() {
        let rhs: Vec<u64> = (0..N)
            .map(|i| if i < M { Q - 1 } else { 0 })
            .collect();
        let result = solve_capped(2, &rhs, MASTER_SEED);
        assert_eq!(result.status, "solved");
        assert!(result.verified);
    }

    #[test]
    fn berlekamp_massey_recovers_a_short_recurrence() {
        // Fibonacci mod 7057 has recurrence s[n] = s[n-1] + s[n-2].
        let mut sequence = vec![0u64, 1u64];
        for n in 2..20 {
            sequence.push((sequence[n - 1] + sequence[n - 2]) % Q);
        }
        let (c, degree) = berlekamp_massey(&sequence);
        assert_eq!(degree, 2);
        assert_eq!(c, vec![1, Q - 1, Q - 1]);
    }
}
