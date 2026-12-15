//! Descriptive statistics, Welch t (with exact t-distribution p via incomplete beta), permutation p.
use crate::rows::Rng;

pub fn mean_sd(v: &[f64]) -> (f64, f64) {
    let n = v.len() as f64;
    let m = v.iter().sum::<f64>() / n;
    if v.len() < 2 {
        return (m, 0.0);
    }
    (m, (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1.0)).sqrt())
}

/// Standardized difference in pooled-sd units: (mean_a - mean_b)/sqrt((sd_a^2+sd_b^2)/2).
/// Returns (d, degenerate) where degenerate means pooled sd == 0 with nonzero difference.
pub fn std_diff(ma: f64, sa: f64, mb: f64, sb: f64) -> (f64, bool) {
    let den = ((sa * sa + sb * sb) / 2.0).sqrt();
    if den == 0.0 {
        if (ma - mb).abs() < 1e-12 {
            (0.0, false)
        } else {
            (f64::INFINITY.copysign(ma - mb), true)
        }
    } else {
        ((ma - mb) / den, false)
    }
}

fn ln_gamma(x: f64) -> f64 {
    let c = [
        76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2,
        -0.5395239384953e-5,
    ];
    let mut y = x;
    let tmp = x + 5.5;
    let tmp = tmp - (x + 0.5) * tmp.ln();
    let mut ser = 1.000000000190015;
    for cj in c {
        y += 1.0;
        ser += cj / y;
    }
    -tmp + (2.5066282746310005 * ser / x).ln()
}

fn betacf(a: f64, b: f64, x: f64) -> f64 {
    let (qab, qap, qam) = (a + b, a + 1.0, a - 1.0);
    let tiny = 1e-300;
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
        if d.abs() < tiny { d = tiny; }
        c = 1.0 + aa / c;
        if c.abs() < tiny { c = tiny; }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < tiny { d = tiny; }
        c = 1.0 + aa / c;
        if c.abs() < tiny { c = tiny; }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-14 {
            break;
        }
    }
    h
}

/// Regularized incomplete beta I_x(a,b).
pub fn inc_beta(a: f64, b: f64, x: f64) -> f64 {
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

/// Two-sided p of Student t with df degrees of freedom.
pub fn t_two_sided_p(t: f64, df: f64) -> f64 {
    inc_beta(df / 2.0, 0.5, df / (df + t * t))
}

/// Welch t: (t, df, two-sided p). Degenerate (both sd 0) -> t = 0 if equal means, else inf and p = 0.
pub fn welch(a: &[f64], b: &[f64]) -> (f64, f64, f64) {
    let (ma, sa) = mean_sd(a);
    let (mb, sb) = mean_sd(b);
    let (na, nb) = (a.len() as f64, b.len() as f64);
    let (va, vb) = (sa * sa / na, sb * sb / nb);
    if va + vb == 0.0 {
        return if (ma - mb).abs() < 1e-12 { (0.0, na + nb - 2.0, 1.0) } else { (f64::INFINITY, na + nb - 2.0, 0.0) };
    }
    let t = (ma - mb) / (va + vb).sqrt();
    let df = (va + vb).powi(2) / (va * va / (na - 1.0) + vb * vb / (nb - 1.0));
    (t, df, t_two_sided_p(t, df))
}

/// Two-sample permutation p-value of |mean difference| with `n_perm` label shuffles; add-one corrected.
pub fn perm_p(a: &[f64], b: &[f64], n_perm: usize, seed: u64) -> f64 {
    let mut pool: Vec<f64> = a.iter().chain(b.iter()).copied().collect();
    let na = a.len();
    let obs = (a.iter().sum::<f64>() / na as f64 - b.iter().sum::<f64>() / b.len() as f64).abs();
    let mut rng = Rng(seed);
    let mut cnt = 0usize;
    for _ in 0..n_perm {
        for i in (1..pool.len()).rev() {
            let j = rng.below(i as u64 + 1) as usize;
            pool.swap(i, j);
        }
        let sa: f64 = pool[..na].iter().sum();
        let sb: f64 = pool[na..].iter().sum();
        let d = (sa / na as f64 - sb / (pool.len() - na) as f64).abs();
        if d >= obs - 1e-12 {
            cnt += 1;
        }
    }
    (cnt as f64 + 1.0) / (n_perm as f64 + 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn t_distribution_reference() {
        // t = 2.228, df = 10 -> p ~ 0.05 ; t = 2.0, df = 5 -> p ~ 0.1019
        assert!((t_two_sided_p(2.228, 10.0) - 0.05).abs() < 1e-3);
        assert!((t_two_sided_p(2.0, 5.0) - 0.1019).abs() < 1e-3);
        assert!((t_two_sided_p(0.0, 7.0) - 1.0).abs() < 1e-9);
    }
    #[test]
    fn perm_detects_shift_and_accepts_same() {
        let a: Vec<f64> = (0..10).map(|i| i as f64).collect();
        let b: Vec<f64> = (0..10).map(|i| i as f64 + 20.0).collect();
        assert!(perm_p(&a, &b, 2000, 1) < 0.01);
        assert!(perm_p(&a, &a, 2000, 1) > 0.9);
    }
    #[test]
    fn std_diff_cases() {
        assert_eq!(std_diff(1.0, 0.0, 1.0, 0.0), (0.0, false));
        assert!(std_diff(2.0, 0.0, 1.0, 0.0).1);
        let (d, _) = std_diff(3.0, 1.0, 1.0, 1.0);
        assert!((d - 2.0).abs() < 1e-12);
    }
}
