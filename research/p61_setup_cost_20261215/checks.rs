//! Exact finite controls for a setup lottery followed by three retry phases.
//! All transitions and rewards are fixed here. Positions 1 and 2 are distinct.
use std::fmt;
use std::ops::{Add, Div, Mul, Sub};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Q(i128, i128);
const ZERO: Q = Q(0, 1);
const ONE: Q = Q(1, 1);

fn ratio(mut n: i128, mut d: i128) -> Q {
    assert_ne!(d, 0);
    if d < 0 {
        n = -n;
        d = -d;
    }
    let (mut a, mut b) = (n.abs(), d);
    while b != 0 {
        (a, b) = (b, a % b);
    }
    Q(n / a, d / a)
}
fn int(n: i128) -> Q {
    Q(n, 1)
}

impl Add for Q {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        ratio(self.0 * r.1 + self.1 * r.0, self.1 * r.1)
    }
}
impl Sub for Q {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        ratio(self.0 * r.1 - self.1 * r.0, self.1 * r.1)
    }
}
impl Mul for Q {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        ratio(self.0 * r.0, self.1 * r.1)
    }
}
impl Div for Q {
    type Output = Self;
    fn div(self, r: Self) -> Self {
        ratio(self.0 * r.1, self.1 * r.0)
    }
}
impl fmt::Display for Q {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.1 == 1 {
            write!(f, "{}", self.0)
        } else {
            write!(f, "{}/{}", self.0, self.1)
        }
    }
}

const WEIGHTS: [i128; 4] = [0, 2, 2, 4];
const CAP: i128 = 4;
fn model(id: usize) -> (usize, Q, Q, Q) {
    match id {
        1 | 2 => (3, ratio(1, 4), ratio(1, 2), ratio(3, 4)),
        3 => (5, ratio(1, 2), ratio(2, 3), ratio(4, 5)),
        _ => panic!("a zero-weight position is never retained"),
    }
}

// Columns 0..4 are probabilities of retaining the indicated raw position.
const TESTS: usize = 4;
const MISSES: usize = 5;
const HITS: usize = 6;
const DRAWS: usize = 7;
const MATRIX: usize = 8;
const CHECKS: usize = 9;
const TEST_FEE: usize = 10;
const ONCE: usize = 11;
const BASE: usize = 12;
const WITNESS: usize = 13;
const MATRIX_FEE: usize = 14;
const CHECK_FEE: usize = 15;
const SETUP: usize = 16;
const ONLINE: usize = 17;
const TOTAL: usize = 18;
const COLS: usize = 19;
type Record = [Q; COLS];

fn formula(ids: &[usize]) -> Record {
    let w: i128 = ids.iter().map(|&i| WEIGHTS[i]).sum();
    let mut x = [ZERO; COLS];
    x[TESTS] = ratio(CAP * ids.len() as i128, w);
    for &i in ids {
        if WEIGHTS[i] == 0 {
            continue;
        }
        x[i] = ratio(WEIGHTS[i], w);
        let (rows, hit, matrix, exit) = model(i);
        let blocks = x[i] / exit;
        let hits = blocks * int(rows as i128);
        x[HITS] = x[HITS] + hits;
        x[DRAWS] = x[DRAWS] + hits / hit;
        x[MATRIX] = x[MATRIX] + blocks / matrix;
        x[CHECKS] = x[CHECKS] + blocks;
    }
    x[MISSES] = x[DRAWS] - x[HITS];
    x[TEST_FEE] = int(2) * x[TESTS];
    x[ONCE] = int(7);
    x[BASE] = int(3) * x[DRAWS];
    x[WITNESS] = int(5) * x[HITS];
    x[MATRIX_FEE] = int(11) * x[MATRIX];
    x[CHECK_FEE] = int(13) * x[CHECKS];
    x[SETUP] = x[TEST_FEE] + x[ONCE];
    x[ONLINE] = x[BASE] + x[WITNESS] + x[MATRIX_FEE] + x[CHECK_FEE];
    x[TOTAL] = x[SETUP] + x[ONLINE];
    x
}

// Solve (I-P)V=R for all reward columns together, checking the original
// equations exactly after elimination. Absorption has no future reward.
fn solve(mut a: Vec<Vec<Q>>) -> Record {
    let original = a.clone();
    let n = a.len();
    for i in 0..n {
        let pivot = (i..n)
            .find(|&j| a[j][i] != ZERO)
            .expect("singular retry equations");
        a.swap(i, pivot);
        let scale = a[i][i];
        for z in &mut a[i] {
            *z = *z / scale;
        }
        let row = a[i].clone();
        for (j, dst) in a.iter_mut().enumerate() {
            if i == j {
                continue;
            }
            let k = dst[i];
            for (d, &z) in dst.iter_mut().zip(&row) {
                *d = *d - k * z;
            }
        }
    }
    for eq in &original {
        for c in n..n + COLS {
            let value = (0..n).fold(ZERO, |sum, j| sum + eq[j] * a[j][c]);
            assert_eq!(value, eq[c]);
        }
    }
    a[0][n..].try_into().unwrap()
}

fn first_step(ids: &[usize]) -> Record {
    // State 0 charges the one-time cost. State 1 tests a raw position.
    // Each possible retained position receives its own row, matrix and check states.
    let mut n = 2;
    let mut starts = [0; 4];
    for &i in ids {
        if WEIGHTS[i] > 0 {
            starts[i] = n;
            n += model(i).0 + 2;
        }
    }
    let mut a = vec![vec![ZERO; n + COLS]; n];
    for (i, row) in a.iter_mut().enumerate() {
        row[i] = ONE;
    }
    let edge = |row: &mut Vec<Q>, to: usize, prob: Q| row[to] = row[to] - prob;
    edge(&mut a[0], 1, ONE);
    for c in [ONCE, SETUP, TOTAL] {
        a[0][n + c] = int(7);
    }
    a[1][n + TESTS] = ONE;
    for c in [TEST_FEE, SETUP, TOTAL] {
        a[1][n + c] = int(2);
    }
    let proposal = ratio(1, ids.len() as i128);
    for &i in ids {
        let accept = ratio(WEIGHTS[i], CAP);
        edge(&mut a[1], 1, proposal * (ONE - accept));
        if accept == ZERO {
            continue;
        }
        let start = starts[i];
        edge(&mut a[1], start, proposal * accept);
        a[1][n + i] = proposal * accept;
        let (rows, hit, success, exit) = model(i);
        let matrix = start + rows;
        for (r, row) in a.iter_mut().enumerate().take(matrix).skip(start) {
            edge(row, r, ONE - hit);
            edge(row, r + 1, hit);
            row[n + DRAWS] = ONE;
            row[n + MISSES] = ONE - hit;
            row[n + HITS] = hit;
            row[n + BASE] = int(3);
            row[n + WITNESS] = int(5) * hit;
            for c in [ONLINE, TOTAL] {
                row[n + c] = int(3) * (ONE - hit) + int(8) * hit;
            }
        }
        let check = matrix + 1;
        edge(&mut a[matrix], matrix, ONE - success);
        edge(&mut a[matrix], check, success);
        a[matrix][n + MATRIX] = ONE;
        for c in [MATRIX_FEE, ONLINE, TOTAL] {
            a[matrix][n + c] = int(11);
        }
        // A failed check discards rows but retains the same sampled position.
        edge(&mut a[check], start, ONE - exit);
        a[check][n + CHECKS] = ONE;
        for c in [CHECK_FEE, ONLINE, TOTAL] {
            a[check][n + c] = int(13);
        }
    }
    solve(a)
}

fn check(name: &str, ids: &[usize]) -> Record {
    let x = first_step(ids);
    assert_eq!(x, formula(ids), "{name}");
    assert_eq!(x[..4].iter().fold(ZERO, |s, &v| s + v), ONE);
    print!("{name},{}", ONE / x[TESTS]);
    for v in x {
        print!(",{v}");
    }
    println!();
    x
}
fn main() {
    println!("case,accept_per_test,retained_0,retained_1,retained_2,retained_3,tests,failed_draws,hits,draws,matrix_trials,verifications,test_fee,once_fee,base_fee,witness_fee,matrix_fee,check_fee,setup,online,total");
    let correct = check("raw", &[0, 1, 2, 3]);
    let dedup = check("drop_copy", &[0, 1, 3]);
    let omit = check("drop_zero", &[1, 2, 3]);
    assert_eq!(correct[TOTAL], ratio(5815, 48));
    assert_eq!(dedup[SETUP], correct[SETUP]);
    assert_ne!(dedup[ONLINE], correct[ONLINE]);
    assert_eq!(omit[ONLINE], correct[ONLINE]);
    assert_eq!(omit[SETUP] + ONE, correct[SETUP]);
}
