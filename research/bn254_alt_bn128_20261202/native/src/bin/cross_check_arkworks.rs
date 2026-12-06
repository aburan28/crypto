//! Cross-check of the native verifier against arkworks' ark-bn254, a
//! separate Rust implementation of the same curve.
//!
//! Compares constants (p, r, x, 6x+2 from the NAF loop count, the twist
//! coefficient and type, the Frobenius twist constants, both generators) and
//! the pairing. arkworks stores F_p^12 as the tower F_p^2[v]/(v^3 - (9+u)),
//! F_p^6[w]/(w^2 - v); `flat` rewrites it in the basis w^0..w^11 of
//! F_p[w]/(w^12 - 18 w^6 + 82) that verify.rs uses (u = w^6 - 9, v = w^2), so
//! values are compared coefficient for coefficient. arkworks' final
//! exponentiation may raise to a fixed multiple of (p^12 - 1)/r; the script
//! reports which exponent relates the two outputs instead of assuming one.
//!
//! Usage: cross-check-arkworks [--out cross_check_arkworks.json]

use ark_bn254::{Bn254, Fq, Fq12, Fq2, G1Affine, G2Affine};
use ark_ec::bn::{BnConfig, TwistType};
use ark_ec::pairing::Pairing as _;
use ark_ec::short_weierstrass::SWCurveConfig;
use ark_ec::{AffineRepr, CurveGroup};
use ark_ff::PrimeField;
use bn254_alt_bn128_check::*;
use num_bigint::BigUint;
use serde_json::{json, Value};

const SEED: u64 = 20261203;

fn fq(x: &Fq) -> BigUint {
    BigUint::from(x.into_bigint())
}

fn fq2(x: &Fq2) -> E2 {
    (fq(&x.c0), fq(&x.c1))
}

fn flat(fp: &Fp, z: &Fq12) -> E12 {
    let mut out = vec![BigUint::from(0u32); 12];
    for (i, c6) in [&z.c0, &z.c1].into_iter().enumerate() {
        for (j, c2) in [&c6.c0, &c6.c1, &c6.c2].into_iter().enumerate() {
            let (a, b) = fq2(c2);
            let k = 2 * j + i;
            out[k] = fp.add(&out[k], &fp.sub(&a, &fp.mul(&u(9), &b)));
            out[k + 6] = fp.add(&out[k + 6], &b);
        }
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out_path = args
        .iter()
        .position(|a| a == "--out")
        .map(|i| args[i + 1].clone())
        .unwrap_or_else(|| "cross_check_arkworks.json".into());
    let mut rows: Vec<Value> = vec![];
    let mut check = |id: &str, claim: &str, computed: Value, ok: bool| {
        println!("[{}] {id}: {claim}", if ok { "PASS" } else { "FAIL" });
        if !ok {
            println!("        computed: {computed}");
        }
        rows.push(json!({"id": id, "claim": claim, "computed": computed, "pass": ok}));
    };

    let x = dec("4965661367192848881");
    let bn = Bn::from_x(&x);
    let fp = Fp::new(&bn.p);
    let pr = Pairing::new(&fp, &bn);
    let e2 = pr.e2();

    check("const.p", "ark Fq::MODULUS = p(x)", json!(BigUint::from(Fq::MODULUS).to_string()), BigUint::from(Fq::MODULUS) == bn.p);
    let fr_mod = BigUint::from(<ark_bn254::Fr as PrimeField>::MODULUS);
    check("const.r", "ark Fr::MODULUS = r(x)", json!(fr_mod.to_string()), fr_mod == bn.r);
    let ark_x = ark_bn254::Config::X;
    check("const.x", "ark Config::X = x, positive", json!([ark_x, ark_bn254::Config::X_IS_NEGATIVE]),
        ark_x.len() == 1 && u(ark_x[0]) == x && !ark_bn254::Config::X_IS_NEGATIVE);
    let naf = ark_bn254::Config::ATE_LOOP_COUNT;
    let mut naf_val = num_bigint::BigInt::from(0);
    for (i, d) in naf.iter().enumerate() {
        naf_val += num_bigint::BigInt::from(*d) << i;
    }
    let loop_count = &x * 6u32 + 2u32;
    check("const.ate_naf", "ark ATE_LOOP_COUNT (signed digits, little-endian) evaluates to 6x + 2",
        json!({"value": naf_val.to_string(), "digits": naf.len()}), naf_val == num_bigint::BigInt::from(loop_count.clone()));
    check("const.twist_type", "ark TWIST_TYPE is D (the page: D-type sextic twist)", json!(if matches!(ark_bn254::Config::TWIST_TYPE, TwistType::D) { "D" } else { "M" }),
        matches!(ark_bn254::Config::TWIST_TYPE, TwistType::D));
    let ark_b2 = fq2(&<ark_bn254::g2::Config as SWCurveConfig>::COEFF_B);
    check("const.b2", "ark G2 COEFF_B = 3/(9+u)", json!([ark_b2.0.to_string(), ark_b2.1.to_string()]), ark_b2 == pr.b2);
    let b1 = fq(&<ark_bn254::g1::Config as SWCurveConfig>::COEFF_B);
    check("const.b", "ark G1 COEFF_B = 3", json!(b1.to_string()), b1 == u(3));
    let tq_x = fq2(&ark_bn254::Config::TWIST_MUL_BY_Q_X);
    let tq_y = fq2(&ark_bn254::Config::TWIST_MUL_BY_Q_Y);
    check("const.psi", "ark TWIST_MUL_BY_Q_X, _Y = xi^((p-1)/3), xi^((p-1)/2) (the page's psi constants)",
        json!({"x": [tq_x.0.to_string(), tq_x.1.to_string()], "y": [tq_y.0.to_string(), tq_y.1.to_string()]}),
        tq_x == pr.gx && tq_y == pr.gy);

    let g1 = G1Affine::generator();
    let g1n = (fq(&g1.x), fq(&g1.y));
    check("gen.G1", "ark G1 generator = (1, 2)", json!([g1n.0.to_string(), g1n.1.to_string()]), g1n == (u(1), u(2)));
    let g2 = G2Affine::generator();
    let g2n = (fq2(&g2.x), fq2(&g2.y));
    let lam = &x * &x * 6u32;
    let g2_ok = e2.on_curve(&Some(g2n.clone())) && e2.mul(&bn.r, &Some(g2n.clone())).is_none()
        && pr.psi(&Some(g2n.clone())) == e2.mul(&lam, &Some(g2n.clone()));
    check("gen.G2", "ark G2 generator lies on E', has order r and passes psi(P) = [6x^2]P", json!(g2_ok), g2_ok);
    let eip197 = (
        (dec("10857046999023057135944570762232829481370756359578518086990519993285655852781"),
         dec("11559732032986387107991004021392285783925812861821192530917403151452391805634")),
        (dec("8495653923123431417604973247489272438418190587263600148770280649306958101930"),
         dec("4082367875863433681332203403145435568316851327593401208105741076214120093531")),
    );
    check("gen.G2_is_eip197", "ark G2 generator = the EIP-197 generator", json!(g2n == eip197), g2n == eip197);

    // Pairing: same inputs, compare. Find the exponent k with ark = ours^k.
    let a = derive_scalar(SEED, "cross.a", &bn.r);
    let b = derive_scalar(SEED, "cross.b", &bn.r);
    let ark_a = ark_bn254::Fr::from(a.clone());
    let ark_b = ark_bn254::Fr::from(b.clone());
    let pa = (g1 * ark_a).into_affine();
    let qb = (g2 * ark_b).into_affine();
    let cases = [("e(G1, G2)", g1, g2), ("e([a]G1, [b]G2)", pa, qb)];
    let x2 = &x * &x;
    let fc = (&x * 2u32) * (&x2 * 6u32 + &x * 3u32 + 1u32) % &bn.r; // 2x(6x^2 + 3x + 1)
    let candidates: Vec<(&str, BigUint)> = vec![
        ("1", u(1)),
        ("2x(6x^2+3x+1) mod r", fc.clone()),
        ("-2x(6x^2+3x+1) mod r", &bn.r - &fc),
    ];
    let mut exponents = vec![];
    for (name, p1, q1) in cases {
        let ours = pr.ate(&(fq(&p1.x), fq(&p1.y)), &(fq2(&q1.x), fq2(&q1.y)));
        let theirs = flat(&fp, &Bn254::pairing(p1, q1).0);
        let hit = candidates.iter().find(|(_, k)| fp.f12_pow(&ours, k) == theirs).map(|(n, _)| *n);
        exponents.push(hit);
        check(&format!("pairing.{name}"), &format!("{name}: ark-bn254 pairing = verify.rs optimal ate raised to a fixed exponent k"),
            json!({"k": hit}), hit.is_some());
    }
    let consistent = exponents.iter().all(|e| e.is_some() && *e == exponents[0]);
    check("pairing.same_k", "the same k relates both cases (a fixed final-exponent multiple, not a coincidence)", json!(exponents), consistent);
    let fc_coprime = num_integer::Integer::gcd(&fc, &bn.r) == u(1);
    check("pairing.k_coprime", "k is prime to r, so both functions are non-degenerate bilinear pairings with the same kernel", json!(fc_coprime), fc_coprime);
    // Final exponentiation alone, on the same Miller value.
    let ml = Bn254::multi_miller_loop([g1], [g2]);
    let ark_fe = flat(&fp, &Bn254::final_exponentiation(ml).unwrap().0);
    let our_fe = fp.f12_pow(&flat(&fp, &ml.0), &((fp.p.pow(12) - 1u32) / &bn.r));
    let fe_hit = candidates.iter().find(|(_, k)| fp.f12_pow(&our_fe, k) == ark_fe).map(|(n, _)| *n);
    check("final_exp.k", "on arkworks' own Miller value, ark final_exponentiation = ((p^12-1)/r power)^k with the same k",
        json!({"k": fe_hit}), fe_hit.is_some() && fe_hit == exponents[0]);

    let pass = rows.iter().filter(|r| r["pass"] == json!(true)).count();
    let total = rows.len();
    let out = json!({
        "schema": "bn254-arkworks-cross-check/v1", "seed": SEED,
        "arkworks": "ark-bn254 / ark-ec / ark-ff 0.5 (exact versions in Cargo.lock)",
        "a": a.to_string(), "b": b.to_string(),
        "checks": rows, "summary": {"total": total, "pass": pass},
    });
    std::fs::write(&out_path, serde_json::to_string_pretty(&out).unwrap() + "\n").expect("write");
    println!("{pass}/{total} pass");
    if pass != total {
        std::process::exit(1);
    }
}
