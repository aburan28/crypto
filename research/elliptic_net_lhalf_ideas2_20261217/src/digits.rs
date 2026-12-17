//! Section 6.3 of the preprint at toy scale.
//!
//! A coordinate vector `y` is written with redundant digits,
//! `y = sum_{j<m} B^j (v_j + A w_j) + B^m z`, every level keeping
//! `R_j = |v_j|^2 + |w_j|^2 <= H`, and each level carries the common weight
//! `c_{R_j}` of Lemma 6.1 (`A` even, `B = A^2 + 1`). Two claims are checked
//! in exact rational arithmetic:
//!
//! 1. the total weight of the representations of any `y` is one (the digit
//!    induction of Section 6.3), summed directly over every digit tuple;
//! 2. the top variable of every required representation satisfies the bound
//!    that precedes the finiteness lemma of Section 6.3, and every tuple
//!    inside the common ball represents a `y` within the bound that follows.

use elliptic_net_lhalf_gaussian::rat::{lcm, Rat};

/// Common weights `c_j` (read as zero beyond the table).
#[derive(Clone, Debug)]
pub struct Weights {
    pub a: i64,
    pub b: i64,
    pub h: usize,
    pub c: Vec<Rat>,
}

impl Weights {
    pub fn new(a: i64, h: usize, c: Vec<(i128, i128)>) -> Weights {
        assert!(a >= 2 && a % 2 == 0, "A must be even and at least two");
        Weights {
            a,
            b: a * a + 1,
            h,
            c: c.into_iter().map(|(n, d)| Rat::new(n, d)).collect(),
        }
    }

    pub fn weight(&self, r: u64) -> Rat {
        self.c.get(r as usize).copied().unwrap_or_else(Rat::zero)
    }

    /// The largest `R` with a table entry.
    pub fn table(&self) -> i64 {
        (self.c.len() - 1) as i64
    }

    /// The least common multiple of the denominators: the paper's `D_w`.
    pub fn denominator(&self) -> i128 {
        self.c.iter().fold(1, |acc, c| lcm(acc, c.d))
    }
}

/// One digit choice at one level: `(v, w)` in `Z^h x Z^h` and `R = |v|^2 + |w|^2`.
#[derive(Clone, Debug)]
pub struct Digit {
    pub v: Vec<i64>,
    pub w: Vec<i64>,
    pub r: i64,
}

/// Every digit choice with `R <= hh`.
pub fn ball(h: usize, hh: i64) -> Vec<Digit> {
    ball_vectors(2 * h, hh)
        .into_iter()
        .map(|flat| {
            let rr: i64 = flat.iter().map(|x| x * x).sum();
            let (v, w) = (flat[..h].to_vec(), flat[h..].to_vec());
            Digit { v, w, r: rr }
        })
        .collect()
}

/// Integer vectors of length `n` with squared norm at most `v`.
pub fn ball_vectors(n: usize, v: i64) -> Vec<Vec<i64>> {
    let r = (v as f64).sqrt().floor() as i64;
    let side = (2 * r + 1) as u64;
    let count = side.pow(n as u32);
    let mut out = Vec::new();
    for code in 0..count {
        let mut m = code;
        let mut z = Vec::with_capacity(n);
        for _ in 0..n {
            z.push(r - (m % side) as i64);
            m /= side;
        }
        if z.iter().map(|x| x * x).sum::<i64>() <= v {
            out.push(z);
        }
    }
    out
}

/// `a_j(z)` for every label `z in (Z/B)^h` and every `j <= hh`, as
/// `counts[z][j]`. The label index is `sum_i z_i B^i` with `z_i` reduced.
pub fn counts(a: i64, h: usize, hh: i64) -> Vec<Vec<i64>> {
    let b = a * a + 1;
    let width = b.pow(h as u32) as usize;
    let mut counts = vec![vec![0i64; hh as usize + 1]; width];
    for d in ball(h, hh) {
        let mut z = 0usize;
        for i in 0..h {
            z = z * b as usize + (d.v[i] + a * d.w[i]).rem_euclid(b) as usize;
        }
        counts[z][d.r as usize] += 1;
    }
    counts
}

/// Lemma 6.1 for these weights: `sum_j c_j a_j(z) = 1` for every label.
pub fn lemma_holds(w: &Weights) -> bool {
    counts(w.a, w.h, w.table()).iter().all(|row| {
        let s = row
            .iter()
            .zip(&w.c)
            .filter(|(_, c)| !c.is_zero())
            .map(|(n, c)| c.mul(Rat::int(*n as i128)))
            .fold(Rat::zero(), Rat::add);
        s == Rat::one()
    })
}

/// The residual target after one level: `y_i` must be congruent to
/// `v_i + A w_i` modulo `B` coordinatewise; the result is `(y_i - v_i - A w_i)/B`.
fn step(w: &Weights, d: &Digit, y: &[i64]) -> Option<Vec<i64>> {
    y.iter()
        .zip(&d.v)
        .zip(&d.w)
        .map(|((&yi, &vi), &wi)| {
            let delta = yi - vi - w.a * wi;
            (delta % w.b == 0).then(|| delta / w.b)
        })
        .collect()
}

/// The total weight of the redundant representations of `y` with `m` levels,
/// summed directly over every digit tuple. No induction is used.
pub fn level_weight(w: &Weights, y: &[i64], m: usize, digits: &[Digit]) -> Rat {
    if m == 0 {
        return Rat::one();
    }
    let mut acc = Rat::zero();
    for d in digits {
        if let Some(y2) = step(w, d, y) {
            acc = acc.add(level_weight(w, &y2, m - 1, digits).mul(w.weight(d.r as u64)));
        }
    }
    acc
}

/// The number of representations of `y` with `m` levels.
pub fn representations(w: &Weights, y: &[i64], m: usize, digits: &[Digit]) -> usize {
    if m == 0 {
        return 1;
    }
    digits
        .iter()
        .filter_map(|d| step(w, d, y))
        .map(|y2| representations(w, &y2, m - 1, digits))
        .sum()
}

/// The top variable `z` of every representation of `y` with `m` levels.
pub fn tops(w: &Weights, y: &[i64], m: usize, digits: &[Digit], out: &mut Vec<Vec<i64>>) {
    if m == 0 {
        out.push(y.to_vec());
        return;
    }
    for d in digits {
        if let Some(y2) = step(w, d, y) {
            tops(w, &y2, m - 1, digits, out);
        }
    }
}

/// The two bounds of "One common ball at the top" (Section 6.3), on one
/// target `y0` with `m` levels.
///
/// `sqrt(2H)` is replaced by its ceiling. That makes the computed `V_*` at
/// least the paper's, so the ball keeps every representation the paper's
/// ball keeps, and the bound that follows is the paper's bound for this `V_*`.
#[derive(Clone, Debug)]
pub struct TopBall {
    /// Representations of `y0`, every level inside the table.
    pub reps: usize,
    /// Whether each of them has `|z_i| <= |y0_i| / B^m + (1 + A) sqrt(2H) / (B - 1)`.
    pub top_bound_holds: bool,
    /// `V_*`: the sum over coordinates of the squares of the rounded bounds.
    pub v_star: i64,
    /// Digit tuples and top variables with `|z|^2 <= V_*`.
    pub tuples: usize,
    /// The largest `|y_i|` over that set.
    pub max_abs_y: i64,
    /// `(1 + A) ceil(sqrt H) (B^m - 1) / (B - 1) + B^m ceil(sqrt V_*)`.
    pub y_bound: i64,
    /// Whether `y0` is represented inside the ball.
    pub y0_kept: bool,
}

/// The least integer whose square is at least `x`.
pub fn ceil_sqrt(x: i64) -> i64 {
    let mut s = (x as f64).sqrt() as i64;
    while s * s < x {
        s += 1;
    }
    s
}

pub fn top_ball(w: &Weights, y0: &[i64], m: usize, digits: &[Digit]) -> TopBall {
    let hh = w.table();
    let (a, b) = (w.a, w.b);
    let bm = b.pow(m as u32);
    let irrational = (1 + a) as i128 * ceil_sqrt(2 * hh) as i128;

    // The bound on the top variable, compared exactly by squaring.
    let mut all_z = Vec::new();
    tops(w, y0, m, digits, &mut all_z);
    let top_bound_holds = all_z.iter().all(|z| {
        z.iter().zip(y0).all(|(&zi, &yi)| {
            let excess = Rat::new(zi.abs() as i128, 1).sub(Rat::new(yi.abs() as i128, bm as i128));
            match excess.cmp_rat(Rat::zero()) {
                std::cmp::Ordering::Greater => {
                    excess
                        .mul(excess)
                        .mul(Rat::int((b - 1) as i128 * (b - 1) as i128))
                        .cmp_rat(Rat::new(irrational * irrational, 1))
                        != std::cmp::Ordering::Greater
                }
                _ => true,
            }
        })
    });

    // V_* from the rounded bounds.
    let mut v_star = 0i64;
    for &yi in y0 {
        let rounded = Rat::new(yi.abs() as i128, bm as i128)
            .add(Rat::new(irrational, b as i128 - 1))
            .ceil();
        v_star += (rounded * rounded) as i64;
    }
    let y_bound = (1 + a) * ceil_sqrt(hh) * ((bm - 1) / (b - 1)) + bm * ceil_sqrt(v_star);

    // Every tuple of the constrained set.
    let zs = ball_vectors(w.h, v_star);
    let mut partial = vec![0i64; w.h];
    let mut acc = (0usize, 0i64, false);
    walk(w, digits, m, 1, &mut partial, &mut |s| {
        for z in &zs {
            acc.0 += 1;
            let mut same = true;
            for i in 0..w.h {
                let yi = s[i] + bm * z[i];
                acc.1 = acc.1.max(yi.abs());
                same &= yi == y0[i];
            }
            acc.2 |= same;
        }
    });
    TopBall {
        reps: all_z.len(),
        top_bound_holds,
        v_star,
        tuples: acc.0,
        max_abs_y: acc.1,
        y_bound,
        y0_kept: acc.2,
    }
}

/// `s_i = sum_j B^j (v_{ij} + A w_{ij})` over every digit tuple of `m` levels.
fn walk(
    w: &Weights,
    digits: &[Digit],
    m: usize,
    place: i64,
    s: &mut Vec<i64>,
    f: &mut dyn FnMut(&[i64]),
) {
    if m == 0 {
        f(s);
        return;
    }
    for d in digits {
        let terms: Vec<i64> =
            d.v.iter()
                .zip(&d.w)
                .map(|(&vi, &wi)| place * (vi + w.a * wi))
                .collect();
        for (si, term) in s.iter_mut().zip(&terms) {
            *si += term;
        }
        walk(w, digits, m - 1, place * w.b, s, f);
        for (si, term) in s.iter_mut().zip(&terms) {
            *si -= term;
        }
    }
}
