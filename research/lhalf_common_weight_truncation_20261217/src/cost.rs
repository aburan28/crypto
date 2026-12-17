//! The cost bound of Kiltz (2026) with its hidden constants left explicit.
//!
//! With `n = 3 + ceil(log2 l)` and the choice (2.1)
//! `a = ceil(sqrt(n))`, `d = sqrt(4n / ceil(log2 n))`, `g = ceil(a / d)`,
//! `A_rad = 2^ceil(n / (2a))`, `B = A_rad^2 + 1`, `Y = B^g`, Appendix J
//! bounds the binary logarithm of the time by
//!
//! ```text
//!   log2 Nf  <=  log2 D* + h' log2(8 h') + g log2(1 + 4 d B^2 / 3)
//!   log2 NG  <=  d log2( C0 (1 + log2(2Y) + log2(n + 2)) )
//!   log2 T   =   log2 Nf + log2 NG + O(log2 D*)
//! ```
//!
//! with `h' = g + O(1)`, `D* = 2^{O(sqrt n)}` and `C0` an absolute constant.
//! The leading terms are `2n/d` (columns) and `(d/2) log2 n` (rows); their
//! minimum is `2 sqrt(n log2 n)`, the constant 2. The rest is dropped in the
//! asymptotics and is what decides whether the bound is below rho at a
//! given `n`. [`bound`] keeps all of it, parametrized by the unknowns.

/// Parameters (2.1) of Kiltz, with `d` rounded to an integer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Parameters {
    pub n: f64,
    pub a: u64,
    pub d: u64,
    pub g: u64,
    pub log2_a_rad: u64,
    pub log2_b: f64,
    pub log2_y: f64,
}

impl Parameters {
    pub fn of_bit_length(n: u64) -> Parameters {
        let nf = n as f64;
        let a = nf.sqrt().ceil() as u64;
        let lambda = nf.log2().ceil();
        let d = ((4.0 * nf / lambda).sqrt().round() as u64).max(1);
        let g = (((a as f64) / (d as f64)).ceil() as u64).max(1);
        let log2_a_rad = ((nf / (2.0 * a as f64)).ceil() as u64).max(1);
        let log2_b = 2.0 * log2_a_rad as f64 + (1.0 + 2f64.powi(-(2 * log2_a_rad as i32))).log2();
        Parameters {
            n: nf,
            a,
            d,
            g,
            log2_a_rad,
            log2_b,
            log2_y: g as f64 * log2_b,
        }
    }
}

/// The unknown constants.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hidden {
    /// `log2 D* <= kappa * sqrt(n)`.
    pub kappa: f64,
    /// `C0` in the row count.
    pub c0: f64,
    /// `h' = g + extra_tables`.
    pub extra_tables: f64,
}

/// One evaluation of the bound.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bound {
    pub parameters: Parameters,
    pub hidden: Hidden,
    /// `g log2(1 + 4 d B^2 / 3)`, about `2n/d`.
    pub columns: f64,
    /// `d log2(C0 (1 + log2(2Y) + log2(n+2)))`, about `(d/2) log2 n`.
    pub rows: f64,
    /// `h' log2(8 h')`.
    pub tables: f64,
    /// `kappa sqrt(n)`, twice: once in `Nf` and once for the rest.
    pub dstar: f64,
    pub total: f64,
    /// `n / 2`.
    pub rho: f64,
}

impl Bound {
    pub fn below_rho(&self) -> bool {
        self.total < self.rho
    }
}

/// The bound at bit length `n`.
pub fn bound(n: u64, hidden: Hidden) -> Bound {
    let p = Parameters::of_bit_length(n);
    // g log2(1 + 4 d B^2 / 3), in logarithms so that B^2 is never formed.
    let log2_b2 = (4.0 * p.d as f64 / 3.0).log2() + 2.0 * p.log2_b;
    let columns = p.g as f64
        * (log2_b2 + 2f64.powf(-log2_b2).clamp(0.0, 1.0))
            .log2()
            .max(log2_b2);
    let rows = p.d as f64 * (hidden.c0 * (2.0 + p.log2_y + (p.n + 2.0).log2())).log2();
    let h = p.g as f64 + hidden.extra_tables;
    let tables = h * (8.0 * h).log2();
    let dstar = hidden.kappa * p.n.sqrt();
    let total = columns + rows + tables + 2.0 * dstar;
    Bound {
        parameters: p,
        hidden,
        columns,
        rows,
        tables,
        dstar,
        total,
        rho: p.n / 2.0,
    }
}

/// How the number of Fourier frequencies per digit level grows.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Frequencies {
    /// The paper: one per table entry, table length `O(d B^2)`.
    Valence,
    /// If the tables need only `H ~ d B / 2` entries (what [`crate::least_degree`]
    /// measures up to `B = 257`): one per entry, table length `O(d B)`.
    Minimal,
}

impl Frequencies {
    /// `log2` of the table length per digit level.
    fn log2_table(self, d: u64, log2_b: f64) -> f64 {
        match self {
            Frequencies::Valence => (4.0 * d as f64 / 3.0).log2() + 2.0 * log2_b,
            Frequencies::Minimal => (d as f64).log2() + log2_b,
        }
    }
}

/// A split of the index: `d` rows of `g` digits in base `B`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Split {
    pub d: u64,
    pub g: u64,
    pub log2_b: f64,
}

/// The bound for an arbitrary split with `d g log2 B >= n`.
pub fn bound_of_split(n: u64, hidden: Hidden, freq: Frequencies, s: Split) -> Bound {
    let p = Parameters::of_bit_length(n);
    let columns = s.g as f64 * (freq.log2_table(s.d, s.log2_b) + 1.0);
    let log2_y = s.g as f64 * s.log2_b;
    let rows = s.d as f64 * (hidden.c0 * (2.0 + log2_y + (p.n + 2.0).log2())).log2();
    let h = s.g as f64 + hidden.extra_tables;
    let tables = h * (8.0 * h).log2();
    let dstar = hidden.kappa * p.n.sqrt();
    Bound {
        parameters: Parameters {
            g: s.g,
            log2_b: s.log2_b,
            log2_y,
            ..p
        },
        hidden,
        columns,
        rows,
        tables,
        dstar,
        total: columns + rows + tables + 2.0 * dstar,
        rho: p.n / 2.0,
    }
}

/// The least costly split with `d g log2 B >= n`, over `d` in `1..=sqrt(n)`,
/// `g` in `1..=a`, and `log2 B` on a grid of 1/16 bit from `log2 5` up.
pub fn best_split(n: u64, hidden: Hidden, freq: Frequencies) -> (Split, Bound) {
    let p = Parameters::of_bit_length(n);
    let nf = n as f64;
    let mut best: Option<(Split, Bound)> = None;
    for d in 1..=(nf.sqrt() as u64).max(1) {
        for g in 1..=p.a {
            // least log2 B on the grid with d g log2 B >= n
            let need = nf / (d * g) as f64;
            if need < 5f64.log2() {
                continue;
            }
            let steps = (need * 16.0).ceil() as u64;
            let log2_b = steps as f64 / 16.0;
            let s = Split { d, g, log2_b };
            let b = bound_of_split(n, hidden, freq, s);
            if best.as_ref().is_none_or(|x| b.total < x.1.total) {
                best = Some((s, b));
            }
        }
    }
    best.expect("a split exists for n >= 16")
}

/// The least bit length on the grid `lo, lo + step, ...` at which the bound
/// is below rho, if there is one below `hi`.
pub fn crossover(hidden: Hidden, lo: u64, step: u64, hi: u64) -> Option<u64> {
    (lo..=hi)
        .step_by(step as usize)
        .find(|&n| bound(n, hidden).below_rho())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parameters_match_2_1() {
        let p = Parameters::of_bit_length(256);
        assert_eq!((p.a, p.d, p.g, p.log2_a_rad), (16, 11, 2, 8));
        // Y^d >= B^a > 2^n.
        assert!(p.g * p.d >= p.a);
        assert!((p.g * p.d) as f64 * p.log2_b >= 256.0);
        assert!(p.log2_y * p.d as f64 >= 256.0);
    }

    #[test]
    fn leading_terms_reproduce_the_constant_two() {
        // columns + rows is near 2 sqrt(n log2 n) at large n.
        for n in [1024u64, 4096, 16384, 65536] {
            let b = bound(
                n,
                Hidden {
                    kappa: 0.0,
                    c0: 1.0,
                    extra_tables: 0.0,
                },
            );
            let x = (n as f64 * (n as f64).log2()).sqrt();
            let lead = b.columns + b.rows;
            let want = 2.0 * x;
            // The row term carries log2(1 + log2(2Y) + log2(n+2)) > log2 n.
            assert!(
                lead > want * 0.98 && lead < want * 1.35,
                "n={n}: {lead} vs {want}"
            );
        }
    }

    #[test]
    fn crossover_is_monotone_in_the_hidden_constants() {
        let grid = |h: Hidden| crossover(h, 64, 32, 8192);
        let small = grid(Hidden {
            kappa: 0.0,
            c0: 1.0,
            extra_tables: 0.0,
        });
        let large = grid(Hidden {
            kappa: 4.0,
            c0: 64.0,
            extra_tables: 4.0,
        });
        assert!(small.is_some());
        if let (Some(s), Some(l)) = (small, large) {
            assert!(l >= s, "{s} {l}");
        }
    }
}
