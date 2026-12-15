//! Frozen fixtures of `EXPERIMENTS.md` ("Shared fixtures") and the checks
//! the protocols require before use: `p`, `r` prime, `G` on the curve and of
//! order `r`, `Q` on the curve, and (by a full abscissa scan where `p` is
//! small enough) `#E(F_p) = r`.

use serde_json::{json, Value};

use crate::is_prime;

#[derive(Clone, Copy, Debug)]
pub struct Fixture {
    pub id: &'static str,
    pub slug: &'static str,
    pub p: u64,
    /// reduced mod `p`
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub gx: u64,
    pub gy: u64,
    /// public toy target (known answer) when the fixture has one
    pub q: Option<(u64, u64)>,
}

const fn m(a: i64, p: u64) -> u64 {
    ((a % p as i64 + p as i64) % p as i64) as u64
}

pub const ALL: [Fixture; 8] = [
    Fixture { id: "T101", slug: "", p: 101, a: m(59, 101), b: 6, r: 107, gx: 78, gy: 4, q: Some((28, 28)) },
    Fixture { id: "T211", slug: "", p: 211, a: m(166, 211), b: 158, r: 227, gx: 155, gy: 121, q: Some((79, 79)) },
    Fixture { id: "T1009", slug: "", p: 1009, a: m(1, 1009), b: 14, r: 1013, gx: 0, gy: 425, q: Some((779, 357)) },
    Fixture { id: "T16", slug: "icv1-fp16-t351-d433f24e", p: 65353, a: 1, b: 16, r: 65003, gx: 1, gy: 15165, q: None },
    Fixture { id: "T20", slug: "icv1-fp20-t157-e39da206", p: 550813, a: m(310059, 550813), b: m(228047, 550813), r: 550657, gx: 470175, gy: 462863, q: None },
    Fixture { id: "P24a", slug: "icv1-fp24-tm5099-a6f137c6", p: 16777199, a: m(-3, 16777199), b: 31, r: 16782299, gx: 2, gy: 5412647, q: None },
    Fixture { id: "P32a", slug: "icv1-fp32-t7319-90da43e9", p: 4294967291, a: m(-3, 4294967291), b: 31, r: 4294959973, gx: 2, gy: 2120051858, q: None },
    Fixture { id: "C12", slug: "icv1-fp12-t19-d4a315df", p: 3907, a: 1, b: 3, r: 3889, gx: 6, gy: 15, q: None },
];

pub fn get(id: &str) -> Fixture {
    ALL.iter()
        .find(|f| f.id == id)
        .unwrap_or_else(|| panic!("unknown fixture {id}"))
        .clone()
}

/// `#E(F_p)` by scanning every abscissa (`p <= 2^26`).
pub fn count_points(f: &Fixture) -> Option<u64> {
    if f.p > (1 << 26) {
        return None;
    }
    let fp = crypto_lib::cryptanalysis::prime_fast::Fp64::new(f.p);
    let mut n = 1u64;
    for x in 0..f.p {
        let rhs = ((x as u128 * x as u128 % f.p as u128) * x as u128
            + f.a as u128 * x as u128
            + f.b as u128)
            % f.p as u128;
        let chi = fp.pow(fp.to_mont(rhs as u64), (f.p - 1) / 2);
        if chi == fp.one {
            n += 2;
        } else if rhs == 0 {
            n += 1;
        }
    }
    Some(n)
}

/// Fixture checks; returns a JSON record and panics on any failed check.
pub fn check(f: &Fixture) -> Value {
    assert!(is_prime(f.p), "{}: p not prime", f.id);
    assert!(is_prime(f.r), "{}: r not prime", f.id);
    let c = crate::curve::C::new(f);
    assert!(c.on_curve(f.gx, f.gy), "{}: G off curve", f.id);
    let g = c.pt(f.gx, f.gy);
    assert!(c.mul(Some(g), f.r).is_none(), "{}: [r]G != O", f.id);
    let hasse_lo = f.p + 1 - 2 * (f.p as f64).sqrt() as u64 - 2;
    let hasse_hi = f.p + 1 + 2 * (f.p as f64).sqrt() as u64 + 2;
    assert!(
        (hasse_lo..=hasse_hi).contains(&f.r),
        "{}: r outside Hasse interval",
        f.id
    );
    if let Some((qx, qy)) = f.q {
        assert!(c.on_curve(qx, qy), "{}: Q off curve", f.id);
        let q = c.pt(qx, qy);
        assert!(c.mul(Some(q), f.r).is_none(), "{}: [r]Q != O", f.id);
    }
    let counted = count_points(f);
    if let Some(n) = counted {
        assert_eq!(n, f.r, "{}: #E(F_p) != r", f.id);
    }
    json!({
        "fixture": f.id, "slug": f.slug, "p": f.p, "a": f.a, "b": f.b, "r": f.r,
        "G": [f.gx, f.gy], "Q_public": f.q.map(|q| json!([q.0, q.1])),
        "p_prime": true, "r_prime": true, "G_order_r": true,
        "hasse_interval": [hasse_lo, hasse_hi],
        "count_E_Fp_by_scan": counted,
        "count_is_r": counted.map(|n| n == f.r)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_fixtures_pass_their_checks() {
        for f in ALL.iter().filter(|f| f.id != "P32a") {
            let v = check(f);
            assert_eq!(v["fixture"], f.id);
        }
    }
}
