//! Exact arithmetic control for the P-192 degree-311 transfer lead.
//!
//! This certifies scalar and class-order identities only.  It does not construct
//! or benchmark the isogeny.
use num_bigint::BigUint;
use num_traits::{One, Zero};
use serde_json::json;

fn z(decimal: &str) -> BigUint {
    decimal.parse().expect("valid decimal integer")
}

fn multiplicative_order(x: u64, modulus: u64) -> u64 {
    assert!(x > 0 && x < modulus);
    let mut y = 1_u64;
    for order in 1..modulus {
        y = (y * x) % modulus;
        if y == 1 {
            return order;
        }
    }
    panic!("nonzero residue has no multiplicative order")
}

fn multiplicative_order_mod_sign(x: u64, modulus: u64) -> u64 {
    assert!(x > 0 && x < modulus);
    let mut y = 1_u64;
    for order in 1..modulus {
        y = (y * x) % modulus;
        if y == 1 || y == modulus - 1 {
            return order;
        }
    }
    panic!("nonzero residue has no order modulo sign")
}

fn main() {
    let p = z("6277101735386680763835789423207666416083908700390324961279");
    let r = z("6277101735386680763835789423176059013767194773182842284081");
    let h = z("20328816342330880337248986744");
    let class_order_311 = z("847034014263786680718707781");
    let mu = z("4072180873419819102403428347769737935154921989474241554654");
    let ell = 311_u64;

    let trace = &p + BigUint::one() - &r;
    let trace_mod_ell: u64 = (&trace % ell).try_into().expect("small residue");
    let p_mod_ell: u64 = (&p % ell).try_into().expect("small residue");
    assert_eq!(trace_mod_ell, 96_u64);
    assert_eq!(p_mod_ell, 229_u64);

    let roots = [6_u64, 90_u64];
    for root in roots {
        let value = (root * root + ell - (trace_mod_ell * root) % ell + p_mod_ell) % ell;
        assert_eq!(value, 0, "root of Frobenius polynomial modulo 311");
    }
    let root_orders = [
        multiplicative_order(roots[0], ell),
        multiplicative_order(roots[1], ell),
    ];
    assert_eq!(root_orders, [5, 155]);
    let quotient_orders = [
        multiplicative_order_mod_sign(2, ell),
        multiplicative_order_mod_sign(roots[0], ell),
    ];
    assert_eq!(quotient_orders, [155, 5]);
    let c_f = 155_u64 / quotient_orders[1];
    let a_ell_k = c_f;
    let b_ell_k = 1_u64;
    assert_eq!((c_f, a_ell_k, b_ell_k), (31, 31, 1));

    assert_eq!(&class_order_311 * 24_u32, h);
    assert_eq!(&h % 5_u32, BigUint::from(4_u32));
    assert_eq!(
        BigUint::from(8_u32) * BigUint::from(9_u32) * z("282344671421262226906235927"),
        h
    );
    assert_ne!(class_order_311, BigUint::from(5_u32));
    assert_eq!(mu.modpow(&BigUint::from(5_u32), &r), BigUint::one());
    assert_ne!(mu, BigUint::one());

    let scalar_311 = BigUint::from(ell);
    let scalar_311_pow5 = scalar_311.modpow(&BigUint::from(5_u32), &r);
    assert_eq!(scalar_311_pow5, z("2909390022551"));
    assert_ne!(scalar_311_pow5, BigUint::one());

    let mut mu_orbit = Vec::new();
    let mut x = BigUint::one();
    for _ in 0..5 {
        mu_orbit.push(x.clone());
        x = x * &mu % &r;
    }
    let neg_311 = (&r - &scalar_311) % &r;
    assert!(!mu_orbit.iter().any(|v| v == &scalar_311 || v == &neg_311));

    let inverse_311 = scalar_311.modpow(&(&r - BigUint::from(2_u32)), &r);
    assert_eq!((&scalar_311 * &inverse_311) % &r, BigUint::one());
    assert!(!inverse_311.is_zero());

    // Table 2 of Banegas--Gilchrist--Le Devehat--Smith, specialized to
    // ell=311, k'=5, n=1, a=31, b=1.  These are formula substitutions for
    // Montgomery x-only arithmetic, not P-192 measurements.
    let n = 1_u64;
    let k_prime = 5_u64;
    let fast_cost = [
        2 * (c_f + k_prime - 1) * n + 2 * c_f + 2 * b_ell_k + 4,
        2 * n + 2 * c_f - 2,
        2 * (c_f + 1) * n + c_f - b_ell_k,
        2 * c_f * (n + 1) + 4 * c_f + 4 * b_ell_k - 6,
        2 * (k_prime - 1) * n,
    ];
    let baseline_cost = [
        (ell - 1) * n + 2 * ell - 8,
        2 * n + ell - 3,
        (ell + 1) * n + 1,
        (n + 1) * (ell + 1) + 3 * ell + 17,
        0,
    ];
    assert_eq!(fast_cost, [138, 62, 94, 246, 8]);
    assert_eq!(baseline_cost, [924, 310, 313, 1574, 0]);
    assert_eq!(&r % 2_u32, BigUint::one());

    let certificate = json!({
        "schema": "p192-degree311-arithmetic-certificate/v1",
        "p": p.to_string(),
        "r": r.to_string(),
        "trace": trace.to_string(),
        "ell": ell,
        "frobenius_polynomial_mod_ell": [1, -96, 229],
        "frobenius_roots": roots,
        "root_orders": root_orders,
        "quotient_orders_mod_sign": {"2": quotient_orders[0], "lambda_6": quotient_orders[1]},
        "kernel_generator_field_degree": root_orders[0],
        "c_F": c_f,
        "a_ell_k": a_ell_k,
        "b_ell_k": b_ell_k,
        "class_number": h.to_string(),
        "class_number_factorization": "2^3 * 3^2 * 282344671421262226906235927",
        "class_number_mod_5": 4,
        "degree311_class_order": class_order_311.to_string(),
        "class_index": 24,
        "class_order_evidence": "retained producer record from b8f0890d; this control rechecks arithmetic consistency only",
        "mu_order": 5,
        "scalar_311_pow5_mod_r": scalar_311_pow5.to_string(),
        "scalar_311_is_signed_mu_power": false,
        "dual_recovery_scalar": inverse_311.to_string(),
        "p192_rational_subgroup_order_is_odd": true,
        "montgomery_table2_cost_model": {
            "units": ["M", "S", "C", "a", "F"],
            "fast_algorithm6": fast_cost,
            "costello_hisil_algorithms1_and3": baseline_cost,
            "measured": false,
            "p192_short_weierstrass_adaptation_required": true
        },
        "scope": "exact arithmetic control; no isogeny construction or timing"
    });
    let retained: serde_json::Value =
        serde_json::from_str(include_str!("../../../degree311-certificate.json"))
            .expect("valid retained certificate");
    assert_eq!(certificate, retained, "retained certificate is current");
    println!("{}", serde_json::to_string_pretty(&certificate).unwrap());
}

#[cfg(test)]
mod tests {
    use super::{multiplicative_order, multiplicative_order_mod_sign};

    #[test]
    fn frobenius_eigenvalue_orders_are_five_and_155() {
        assert_eq!(multiplicative_order(6, 311), 5);
        assert_eq!(multiplicative_order(90, 311), 155);
        assert_eq!(multiplicative_order_mod_sign(2, 311), 155);
        assert_eq!(multiplicative_order_mod_sign(6, 311), 5);
    }
}
