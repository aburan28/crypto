//! Wilson interval, SplitMix64, exact binomial / Poisson-binomial tails. No dependencies.

pub const Z95: f64 = 1.959963984540054;

/// Wilson score interval: (point estimate, low, high) for k successes in n trials.
pub fn wilson(k: f64, n: f64) -> (f64, f64, f64) {
    let ph = k / n;
    let den = 1.0 + Z95 * Z95 / n;
    let c = (ph + Z95 * Z95 / (2.0 * n)) / den;
    let h = Z95 * (ph * (1.0 - ph) / n + Z95 * Z95 / (4.0 * n * n)).sqrt() / den;
    (ph, c - h, c + h)
}

/// SplitMix64 (Vigna): state += 0x9E3779B97F4A7C15, then the standard output mix.
pub struct Sm64(pub u64);

impl Sm64 {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

pub fn ln_fact_table(n: usize) -> Vec<f64> {
    let mut t = vec![0.0f64; n + 1];
    for i in 1..=n {
        t[i] = t[i - 1] + (i as f64).ln();
    }
    t
}

/// pmf of Binomial(n, q) as a vector indexed by k.
pub fn binom_pmf(n: usize, q: f64, lf: &[f64]) -> Vec<f64> {
    (0..=n)
        .map(|k| {
            let mut l = lf[n] - lf[k] - lf[n - k];
            if k > 0 {
                l += (k as f64) * q.ln();
            }
            if n - k > 0 {
                l += ((n - k) as f64) * (1.0 - q).ln();
            }
            l.exp()
        })
        .collect()
}

/// pmf of a sum of independent Bernoulli(ps[i]) (Poisson-binomial), by dynamic programming.
pub fn pois_binom_pmf(ps: &[f64]) -> Vec<f64> {
    let mut dp = vec![0.0f64; ps.len() + 1];
    dp[0] = 1.0;
    for (i, &q) in ps.iter().enumerate() {
        for k in (0..=i + 1).rev() {
            let stay = dp[k] * (1.0 - q);
            let up = if k > 0 { dp[k - 1] * q } else { 0.0 };
            dp[k] = stay + up;
        }
    }
    dp
}

/// Exact two-sided p-value by the "minimum likelihood" rule: total mass of outcomes no more likely
/// than the observed one.
pub fn exact_two_sided(pmf: &[f64], obs: usize) -> f64 {
    let po = pmf[obs];
    pmf.iter().filter(|&&x| x <= po * (1.0 + 1e-9)).sum()
}

pub fn pmf_mean_sd(pmf: &[f64]) -> (f64, f64) {
    let m: f64 = pmf.iter().enumerate().map(|(k, &x)| k as f64 * x).sum();
    let v: f64 = pmf.iter().enumerate().map(|(k, &x)| (k as f64 - m).powi(2) * x).sum();
    (m, v.sqrt())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splitmix_reference_vector() {
        let mut g = Sm64(0);
        assert_eq!(g.next(), 0xE220A8397B1DCDAF);
        assert_eq!(g.next(), 0x6E789E6AA1B965F4);
        assert_eq!(g.next(), 0x06C45D188009454F);
    }

    #[test]
    fn binomial_pmf_matches_small_case() {
        let lf = ln_fact_table(10);
        let p = binom_pmf(4, 0.5, &lf);
        let want = [1.0, 4.0, 6.0, 4.0, 1.0];
        for k in 0..5 {
            assert!((p[k] - want[k] / 16.0).abs() < 1e-12);
        }
        assert!((exact_two_sided(&p, 0) - 2.0 / 16.0).abs() < 1e-12);
        assert!((exact_two_sided(&p, 2) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn poisson_binomial_matches_binomial_and_hand_case() {
        let lf = ln_fact_table(20);
        let pb = pois_binom_pmf(&vec![0.25; 8]);
        let bi = binom_pmf(8, 0.25, &lf);
        for k in 0..=8 {
            assert!((pb[k] - bi[k]).abs() < 1e-12);
        }
        let two = pois_binom_pmf(&[0.5, 0.75]);
        assert!((two[0] - 0.125).abs() < 1e-12 && (two[1] - 0.5).abs() < 1e-12 && (two[2] - 0.375).abs() < 1e-12);
    }

    #[test]
    fn wilson_reference_interval() {
        // 977/1973: the interval printed in REPORT_CHI18.md is [0.473, 0.517]
        let (p, lo, hi) = wilson(977.0, 1973.0);
        assert!((p - 0.4952).abs() < 5e-5 && (lo - 0.473).abs() < 5e-4 && (hi - 0.517).abs() < 5e-4);
    }
}
