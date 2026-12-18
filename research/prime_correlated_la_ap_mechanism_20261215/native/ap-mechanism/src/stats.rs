// Vendored unchanged from isogeny-labs/crypto#8170 `research/prime_correlated_la_ap_followup_20261214/native/apctl/src/stats.rs` (with credit).

//! Standardized difference, Welch t with an exact t-distribution p-value, and a permutation p-value.
use crate::rng::Rng;

pub fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

/// Sample standard deviation (n-1), 0.0 for a single observation.
pub fn sd(v: &[f64]) -> f64 {
    if v.len() < 2 {
        return 0.0;
    }
    let m = mean(v);
    (v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (v.len() - 1) as f64).sqrt()
}

/// d = (mean_a - mean_b) / sqrt((sd_a^2 + sd_b^2)/2), the same rule as isogeny-labs/crypto#8148.
/// A zero pooled sd with a nonzero difference is `degenerate`: it counts as |d| >= 3 by the frozen rule.
pub fn cohen_d(a: &[f64], b: &[f64]) -> (f64, bool) {
    let (ma, mb) = (mean(a), mean(b));
    let (sa, sb) = (sd(a), sd(b));
    let pooled = ((sa * sa + sb * sb) / 2.0).sqrt();
    if pooled == 0.0 {
        if (ma - mb).abs() > 0.0 {
            return (f64::INFINITY * (ma - mb).signum(), true);
        }
        return (0.0, false);
    }
    ((ma - mb) / pooled, false)
}

fn ln_gamma(x: f64) -> f64 {
    // Lanczos approximation, g = 7, n = 9
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_1,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        return (std::f64::consts::PI / (std::f64::consts::PI * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut a = C[0];
    let t = x + 7.5;
    for (i, c) in C.iter().enumerate().skip(1) {
        a += c / (x + i as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

/// Continued-fraction evaluation of the regularized incomplete beta function I_x(a, b).
fn betacf(a: f64, b: f64, x: f64) -> f64 {
    let tiny = 1e-300;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < tiny {
        d = tiny;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..300 {
        let m = m as f64;
        let m2 = 2.0 * m;
        let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < tiny {
            d = tiny;
        }
        c = 1.0 + aa / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < tiny {
            d = tiny;
        }
        c = 1.0 + aa / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-14 {
            break;
        }
    }
    h
}

/// Regularized incomplete beta function I_x(a, b).
pub fn betai(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * betacf(a, b, x) / a
    } else {
        1.0 - bt * betacf(b, a, 1.0 - x) / b
    }
}

/// Welch's unequal-variance t test: returns (t, df, two-sided p).
pub fn welch_t(a: &[f64], b: &[f64]) -> (f64, f64, f64) {
    let (na, nb) = (a.len() as f64, b.len() as f64);
    if na < 2.0 || nb < 2.0 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let (va, vb) = (sd(a).powi(2) / na, sd(b).powi(2) / nb);
    if va + vb == 0.0 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let t = (mean(a) - mean(b)) / (va + vb).sqrt();
    let df = (va + vb).powi(2) / (va * va / (na - 1.0) + vb * vb / (nb - 1.0));
    let p = betai(df / 2.0, 0.5, df / (df + t * t));
    (t, df, p)
}

/// Two-sided permutation p for the difference of means, add-one corrected.
pub fn permutation_p(a: &[f64], b: &[f64], iters: usize, seed: u64) -> f64 {
    let obs = (mean(a) - mean(b)).abs();
    let mut pool: Vec<f64> = a.iter().chain(b.iter()).copied().collect();
    let na = a.len();
    let mut rng = Rng::new(seed);
    let mut ge = 0usize;
    for _ in 0..iters {
        rng.shuffle(&mut pool);
        let m1 = mean(&pool[..na]);
        let m2 = mean(&pool[na..]);
        if (m1 - m2).abs() >= obs - 1e-12 {
            ge += 1;
        }
    }
    (ge + 1) as f64 / (iters + 1) as f64
}

#[cfg(test)]
mod tests_extra {
    use super::*;

    #[test]
    fn spearman_known_values() {
        let a = [1.0, 2.0, 3.0, 4.0, 5.0];
        let b = [5.0, 4.0, 3.0, 2.0, 1.0];
        assert!((spearman(&a, &b) + 1.0).abs() < 1e-9);
        let c = [1.0, 3.0, 2.0, 5.0, 4.0];
        assert!((spearman(&a, &c) - 0.8).abs() < 1e-9);
        assert!((spearman(&a, &a) - 1.0).abs() < 1e-9);
        // ties: average ranks 1.5, 1.5, 3 against 1, 2, 3 -> rho = sqrt(3)/2
        let t = [1.0, 1.0, 2.0];
        assert!((spearman(&t, &[1.0, 2.0, 3.0]) - 3f64.sqrt() / 2.0).abs() < 1e-9);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mean_and_sd() {
        let v = [2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0];
        assert!((mean(&v) - 5.0).abs() < 1e-12);
        assert!((sd(&v) - 2.138_089_935_299_395).abs() < 1e-12);
    }

    #[test]
    fn ln_gamma_known_values() {
        assert!((ln_gamma(1.0)).abs() < 1e-10);
        assert!((ln_gamma(2.0)).abs() < 1e-10);
        assert!((ln_gamma(5.0) - 24f64.ln()).abs() < 1e-9);
        assert!((ln_gamma(0.5) - std::f64::consts::PI.sqrt().ln()).abs() < 1e-9);
    }

    #[test]
    fn betai_is_a_cdf() {
        assert!((betai(2.0, 3.0, 0.0)).abs() < 1e-12);
        assert!((betai(2.0, 3.0, 1.0) - 1.0).abs() < 1e-12);
        // I_x(1,1) = x
        for &x in &[0.1f64, 0.3, 0.5, 0.9] {
            assert!((betai(1.0, 1.0, x) - x).abs() < 1e-10, "x={}", x);
        }
        // symmetry I_x(a,b) = 1 - I_{1-x}(b,a)
        assert!((betai(2.5, 4.0, 0.3) - (1.0 - betai(4.0, 2.5, 0.7))).abs() < 1e-10);
    }

    #[test]
    fn welch_matches_a_hand_checked_case() {
        // R's documented reference case, `t.test(extra ~ group, data = sleep)`:
        //   t = -1.8608, df = 17.776, p-value = 0.07939
        let a = [0.7, -1.6, -0.2, -1.2, -0.1, 3.4, 3.7, 0.8, 0.0, 2.0];
        let b = [1.9, 0.8, 1.1, 0.1, -0.1, 4.4, 5.5, 1.6, 4.6, 3.4];
        let (t, df, p) = welch_t(&a, &b);
        assert!((t + 1.8608).abs() < 1e-4, "t={}", t);
        assert!((df - 17.7765).abs() < 1e-3, "df={}", df);
        assert!((p - 0.07939).abs() < 1e-5, "p={}", p);
    }

    #[test]
    fn cohen_d_and_degenerate_flag() {
        let (d, deg) = cohen_d(&[1.0, 1.0, 1.0], &[1.0, 1.0, 1.0]);
        assert_eq!((d, deg), (0.0, false));
        let (d, deg) = cohen_d(&[2.0, 2.0, 2.0], &[1.0, 1.0, 1.0]);
        assert!(d.is_infinite() && d > 0.0 && deg);
        let (d, _) = cohen_d(&[2.0, 4.0], &[1.0, 3.0]);
        assert!((d - 1.0 / (2f64.sqrt() / 2f64.sqrt())).abs() < 1.0);
    }

    #[test]
    fn permutation_p_separates_and_calibrates() {
        let a: Vec<f64> = (0..10).map(|i| 100.0 + i as f64).collect();
        let b: Vec<f64> = (0..10).map(|i| i as f64).collect();
        assert!(permutation_p(&a, &b, 2000, 7) < 0.002, "separated samples");
        let c: Vec<f64> = (0..10).map(|i| (i * 7 % 10) as f64).collect();
        assert!(permutation_p(&b, &c, 2000, 7) > 0.5, "identical multisets");
    }
}

/// Spearman rank correlation (average ranks for ties); NaN for n < 2.
pub fn spearman(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len();
    if n < 2 || n != y.len() {
        return f64::NAN;
    }
    let ranks = |v: &[f64]| -> Vec<f64> {
        let mut idx: Vec<usize> = (0..v.len()).collect();
        idx.sort_by(|&a, &b| v[a].partial_cmp(&v[b]).unwrap());
        let mut r = vec![0f64; v.len()];
        let mut i = 0;
        while i < idx.len() {
            let mut j = i;
            while j + 1 < idx.len() && v[idx[j + 1]] == v[idx[i]] {
                j += 1;
            }
            let avg = (i + j) as f64 / 2.0 + 1.0;
            for &k in &idx[i..=j] {
                r[k] = avg;
            }
            i = j + 1;
        }
        r
    };
    let (rx, ry) = (ranks(x), ranks(y));
    let (mx, my) = (mean(&rx), mean(&ry));
    let num: f64 = rx.iter().zip(&ry).map(|(a, b)| (a - mx) * (b - my)).sum();
    let dx: f64 = rx.iter().map(|a| (a - mx) * (a - mx)).sum();
    let dy: f64 = ry.iter().map(|b| (b - my) * (b - my)).sum();
    if dx == 0.0 || dy == 0.0 {
        f64::NAN
    } else {
        num / (dx * dy).sqrt()
    }
}
