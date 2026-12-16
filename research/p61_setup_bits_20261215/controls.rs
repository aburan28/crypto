//! Exact first-step checks for finite synthetic fair-bit experiments.
//! Every transient state consumes one bit. No simulated randomness is used.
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

const BITS: usize = 0;
const BLOCKS: usize = 1;
const PROPOSALS: usize = 2;
const COMPARE: usize = 3;
const LAW: usize = 4;
const COLS: usize = LAW + 4;

// Solve (I-P)V=R for all reward columns together, checking the original
// equations exactly after elimination. Absorption has no future reward.
fn solve(mut a: Vec<Vec<Q>>) -> Vec<Vec<Q>> {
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
    a
}

fn display<T: fmt::Display>(xs: &[T]) -> String {
    xs.iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

fn check(name: &str, weights: &[usize], cap: usize, modulo: bool) -> Vec<Q> {
    let n = weights.len();
    assert!((1..=COLS - LAW).contains(&n));
    assert!(cap > 0 && weights.iter().all(|&w| w <= cap));
    let len = n.ilog2() as usize + 1;
    let range = 1usize << len;
    let half = ratio(1, 2);
    let cmp = |pos: usize, k: usize| range - 1 + pos * (cap + 1) + k;
    let states = cmp(n, 0);
    let mut a = vec![vec![ZERO; states + COLS]; states];
    for (id, row) in a.iter_mut().enumerate() {
        row[id] = ONE;
        row[states + BITS] = ONE;
        if id == 0 {
            row[states + BLOCKS] = ONE;
        }
        if id < range - 1 {
            // Heap numbering of all proper prefixes of the candidate word.
            for child in [2 * id + 1, 2 * id + 2] {
                let dest = if child < range - 1 {
                    child
                } else {
                    let word = child - (range - 1);
                    if word >= n && !modulo {
                        0
                    } else {
                        let pos = if modulo { word % n } else { word };
                        row[states + PROPOSALS] = row[states + PROPOSALS] + half;
                        cmp(pos, weights[pos])
                    }
                };
                row[dest] = row[dest] - half;
            }
        } else {
            // One bit decides on one branch. The other always continues,
            // including at k = 0 and k = cap, which have self loops.
            row[states + COMPARE] = ONE;
            let pos = (id - (range - 1)) / (cap + 1);
            let k = (id - (range - 1)) % (cap + 1);
            let residue = if 2 * k < cap {
                row[0] = row[0] - half; // reject and start a fresh word
                2 * k
            } else {
                row[states + LAW + pos] = half; // absorb at this position
                2 * k - cap
            };
            let dest = cmp(pos, residue);
            row[dest] = row[dest] - half;
        }
    }
    let solved = solve(a);
    let x = &solved[0][states..];
    // Compare to direct counts of word preimages in one raw block.
    let multiplicity = |i: usize| {
        if modulo {
            range / n + usize::from(i < range % n)
        } else {
            1
        }
    };
    let valid: usize = (0..n).map(multiplicity).sum();
    let mass: usize = (0..n).map(|i| multiplicity(i) * weights[i]).sum();
    let accept = ratio(mass as i128, (range * cap) as i128);
    let blocks = ONE / accept;
    let proposals = ratio((valid * cap) as i128, mass as i128);
    let word_bits = int(len as i128) * blocks;
    assert_eq!(x[BLOCKS], blocks);
    assert_eq!(x[PROPOSALS], proposals);
    assert_eq!(x[COMPARE], int(2) * proposals);
    assert_eq!(x[BITS], word_bits + int(2) * proposals);
    let law = &x[LAW..LAW + n];
    assert_eq!(law.iter().copied().fold(ZERO, Add::add), ONE);
    for i in 0..n {
        assert_eq!(
            law[i],
            ratio((multiplicity(i) * weights[i]) as i128, mass as i128)
        );
        // Check each residue, even those unreachable from this specific root.
        for k in 0..=cap {
            let y = &solved[cmp(i, k)][states..];
            let p = ratio(k as i128, cap as i128);
            assert_eq!(y[BITS], int(2) + (ONE - p) * x[BITS]);
            for j in 0..n {
                assert_eq!(
                    y[LAW + j],
                    (if i == j { p } else { ZERO }) + (ONE - p) * law[j]
                );
            }
        }
    }
    let mode = if modulo { "modulo" } else { "reject" };
    println!(
        "{name},{mode},{n},{cap},{len},{range},{states},{},{accept},{},{},{word_bits},{},{},{}",
        display(weights),
        x[BLOCKS],
        x[PROPOSALS],
        x[COMPARE],
        x[BITS],
        display(law)
    );
    law.to_vec()
}

fn main() {
    println!("case,mode,N,W,L,R,states,weights,accept_per_block,expected_blocks,valid_proposals,word_bits,comparison_bits,total_bits,retained_per_position");
    for (name, weights, cap) in [
        ("copies", &[0, 2, 2, 4][..], 4),
        ("unequal", &[1, 2, 3][..], 3),
        ("uniform", &[1, 1, 1][..], 1),
    ] {
        let reject = check(name, weights, cap, false);
        let modulo = check(name, weights, cap, true);
        if weights.len() == 4 {
            assert_eq!(reject, modulo);
        } else {
            assert_ne!(reject, modulo);
        }
    }
}
