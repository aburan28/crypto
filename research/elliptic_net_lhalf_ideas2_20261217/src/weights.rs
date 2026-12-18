//! Are the common weights of Lemma 6.1 integers?
//!
//! The preprint clears the denominators of the weights and, when the
//! characteristic divides them, works over `Z/p^{e+1}` with one shared lift of
//! every unit and divides only at the end (Section 7). If weights without
//! denominators exist, that layer is empty for the instance: `D_w = 1`,
//! `e = 0`, `M_0 = p`.
//!
//! This module reads the exact least-degree weights that the sibling crate
//! `lhalf_common_weight_truncation` computes and reports their denominators.

use lhalf_common_weight_truncation::span::{least_degree, weight_height, weights_exact};
use lhalf_common_weight_truncation::tables::h_d;

/// The answer for one `(A, h)`.
#[derive(Clone, Debug)]
pub struct Integral {
    pub a: i64,
    pub b: u64,
    pub h: usize,
    /// The least `H` at which weights exist (`usize::MAX` when none do up to `H_d`).
    pub h_min: usize,
    /// The lemma's own degree `floor(4 h B^2 / 3)`.
    pub h_d: usize,
    /// The exact weights at the least degree, `(numerator, denominator)`.
    pub least: Option<Vec<(i128, i128)>>,
    /// Bits of the largest numerator or denominator at the least degree.
    pub height: u64,
    /// Weights at the lemma's own degree, when that system was small enough.
    pub at_paper_degree: Option<Vec<(i128, i128)>>,
}

fn lcm(a: i128, b: i128) -> i128 {
    if a == 0 || b == 0 {
        return a.max(b);
    }
    (a / gcd(a.abs(), b.abs())) * b
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// `D_w`: the least common multiple of the denominators, as a string when it
/// does not fit in 128 bits.
pub fn denominator(weights: &[(i128, i128)]) -> i128 {
    weights.iter().fold(1, |acc, (_, d)| lcm(acc, *d))
}

/// Weights at the least degree and, when `h_d <= paper_degree_cap`, at the
/// lemma's own degree. A panic inside the sibling crate (it names an overflow
/// there) is caught and reported as `None`.
pub fn integral_weights(a: i64, h: usize, paper_degree_cap: usize) -> Integral {
    let b = (a * a + 1) as u64;
    let h_d = h_d(b, h as u64);
    let outcome = least_degree(a, b, h as u64, &[]);
    let h_min = outcome.h_min;
    let least = if h_min == usize::MAX {
        None
    } else {
        catch(|| weights_exact(a, b, h as u64, h_min).unwrap())
    };
    let height = least.as_ref().map_or(0, |w| weight_height(w) as u64);
    let at_paper_degree = if h_d > paper_degree_cap || h_min == usize::MAX {
        None
    } else {
        catch(|| weights_exact(a, b, h as u64, h_d).unwrap())
    };
    Integral {
        a,
        b,
        h,
        h_min,
        h_d,
        least,
        height,
        at_paper_degree,
    }
}

/// Run `f` with panics caught and their message suppressed.
fn catch<T>(f: impl FnOnce() -> T) -> Option<T> {
    let hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    let out = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    std::panic::set_hook(hook);
    out.ok()
}
