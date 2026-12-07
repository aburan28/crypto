//! Exact checks of every numeric claim in "BN254 For The Rest Of Us"
//! (https://hackmd.io/@jpw/bn254, read 2026-12-02), plus the primary sources
//! EIP-196, EIP-197 and libff's alt_bn128.sage.
//!
//! Usage: verify [--out results.json] [--skip-pairing]
//! Exit status 0 iff every check passes except the one expected failure
//! (the page's typo "V = 6x^2 + 4 + 1").

use bn254_alt_bn128_check::*;
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};
use serde_json::{json, Value};
use std::time::Instant;

const SEED: u64 = 20261202;
const SOURCE: &str = "https://hackmd.io/@jpw/bn254";
const EXPECTED_FAIL: [&str; 1] = ["cm.V_page_typo"];

// Page claims, verbatim.
const X_PAGE: &str = "4965661367192848881";
const P_PAGE: &str =
    "21888242871839275222246405745257275088696311157297823662689037894645226208583";
const R_PAGE: &str =
    "21888242871839275222246405745257275088548364400416034343698204186575808495617";
const C2_PAGE: &str =
    "21888242871839275222246405745257275088844257914179612981679871602714643921549";
const NE2_PAGE: &str = "479095176016622842441988045216678740799252316531100822436447802254070093686356349204969212544220033486413271283566945264650845755880805213916963058350733";
const BTW_PAGE: [&str; 2] = [
    "19485874751759354771024239261021720505790618469301721065564631296452457478373",
    "266929791119991161246907387137283842545076965332900288569378510910307636690",
];
// EIP-196 field modulus; EIP-197 group order and G2 generator (each
// coordinate a*i + b on the page, stored here as (b, a)); libff param.
const EIP196_P: &str = P_PAGE;
const EIP197_Q: &str = R_PAGE;
const EIP197_G2: [[&str; 2]; 2] = [
    [
        "10857046999023057135944570762232829481370756359578518086990519993285655852781",
        "11559732032986387107991004021392285783925812861821192530917403151452391805634",
    ],
    [
        "8495653923123431417604973247489272438418190587263600148770280649306958101930",
        "4082367875863433681332203403145435568316851327593401208105741076214120093531",
    ],
];
const LIBFF_PARAM_HEX: &str = "0x44e992b44a6909f1";

struct Log {
    rows: Vec<Value>,
}

impl Log {
    fn check(&mut self, id: &str, claim: &str, computed: Value, ok: bool, note: Option<&str>) -> bool {
        let mut row = json!({"id": id, "page_claim": claim, "computed": computed, "pass": ok});
        if let Some(n) = note {
            row["note"] = json!(n);
        }
        println!("[{}] {id}: {claim}", if ok { "PASS" } else { "FAIL" });
        if !ok || note.is_some() {
            println!("        computed: {}{}", row["computed"], note.map(|n| format!("  ({n})")).unwrap_or_default());
        }
        self.rows.push(row);
        ok
    }
}

fn s(v: &BigUint) -> Value {
    json!(v.to_string())
}

fn s2(v: &E2) -> Value {
    json!([v.0.to_string(), v.1.to_string()])
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out_path = args
        .iter()
        .position(|a| a == "--out")
        .map(|i| args[i + 1].clone())
        .unwrap_or_else(|| "results.json".into());
    let skip_pairing = args.iter().any(|a| a == "--skip-pairing");
    let t0 = Instant::now();
    let mut log = Log { rows: vec![] };

    // 1. BN polynomials
    let x = dec(X_PAGE);
    let bn = Bn::from_x(&x);
    let (p, r, t) = (bn.p.clone(), bn.r.clone(), bn.t.clone());
    log.check("bn.p", "p = 36x^4+36x^3+24x^2+6x+1 at x = 4965661367192848881 equals the stated p", s(&p), p == dec(P_PAGE), None);
    log.check("bn.r", "r = 36x^4+36x^3+18x^2+6x+1 equals the stated r", s(&r), r == dec(R_PAGE), None);
    log.check("bn.trace", "t = 6x^2+1 and #E(F_p) = p + 1 - t = r", s(&t), &p + 1u32 - &t == r, None);
    log.check("bn.bits", "p and r are 254-bit", json!([p.bits(), r.bits()]), p.bits() == 254 && r.bits() == 254, None);

    // 2. primality
    for (name, n) in [("p", &p), ("r", &r)] {
        let cert = primality_certificate(n);
        let proved = cert["proved_prime"] == json!(true);
        log.check(&format!("prime.{name}.proof"), &format!("{name} is prime (proof from a partial factorisation of {name} - 1)"), cert, proved, None);
        let b = bpsw(n);
        log.check(&format!("prime.{name}.bpsw"), &format!("{name} passes BPSW"), json!(b), b, None);
    }

    // 3. G1
    let fp = Fp::new(&p);
    let e1 = Curve { f: F1(&fp), b: u(3) };
    let g1 = Some((u(1), u(2)));
    log.check("g1.on_curve", "(1, 2) lies on y^2 = x^3 + 3", json!(e1.on_curve(&g1)), e1.on_curve(&g1), None);
    let rg = e1.mul(&r, &g1);
    log.check("g1.order", "(1, 2) has order r ([r](1,2) = O, (1,2) != O, r prime)", json!(rg.is_none()), rg.is_none(), None);
    let sq = p.sqrt();
    let (lo, hi) = (&p + 1u32 - &sq * 2u32 - 2u32, &p + 1u32 + &sq * 2u32 + 2u32);
    let mults: Vec<BigUint> = (1u32..3).map(|k| &r * k).filter(|m| *m >= lo && *m <= hi).collect();
    log.check("g1.cofactor", "#E(F_p) = r, so G1 = E(F_p) and no cofactor (r is the only multiple of r in the Hasse interval)",
        json!(mults.iter().map(|m| m.to_string()).collect::<Vec<_>>()), mults == vec![r.clone()], None);
    let two_qr = fp.is_square(&u(2));
    let b1_fails = two_qr && {
        let y = fp.sqrt(&u(2)).unwrap();
        Curve { f: F1(&fp), b: u(1) }.mul(&r, &Some((u(1), y))).is_some()
    };
    log.check("b.one_fails", "b = 1: G = (1, sqrt(2)) does not satisfy [r]G = O", json!({"2_is_qr": two_qr, "rG_nonzero": b1_fails}), b1_fails, None);
    let three_qr = fp.is_square(&u(3));
    log.check("b.two_skipped", "b = 2 is skipped by the page's rule (b + 1 = 3 must be a QR mod p)", json!({"3_is_qr": three_qr}), !three_qr,
        Some("not stated on the page; consequence of its search rule"));
    log.check("b.three", "b = 3: b + 1 = 4 is a QR and G = (1, 2) satisfies [r]G = O", json!(rg.is_none()), rg.is_none(), None);

    // 4. embedding degree, CM
    let k = (1u32..=12).find(|&k| p.modpow(&u(k as u64), &r).is_one()).unwrap_or(0);
    log.check("embedding_degree", "embedding degree k = 12 (smallest k with r | p^k - 1)", json!(k), k == 12, None);
    let x2 = &x * &x;
    let v_true = &x2 * 6u32 + &x * 4u32 + 1u32;
    let v_page = &x2 * 6u32 + 5u32;
    let four_p_t2 = &p * 4u32 - &t * &t;
    log.check("cm.V", "4p - t^2 = 3 V^2 with V = 6x^2 + 4x + 1 (CM discriminant -3)", s(&v_true), four_p_t2 == &v_true * &v_true * 3u32, None);
    log.check("cm.V_page_typo", "page text 'V = 6x^2 + 4 + 1' as written satisfies 4p - t^2 = 3 V^2",
        json!({"as_written": v_page.to_string(), "satisfies": four_p_t2 == &v_page * &v_page * 3u32}),
        four_p_t2 == &v_page * &v_page * 3u32, Some("expected FAIL: the page drops an x; V = 6x^2 + 4x + 1"));
    log.check("cm.j0", "a = 0 (j = 0) and p = 1 mod 3, so E has CM by Z[omega] and an automorphism of order 6",
        json!({"p_mod_3": (&p % 3u32).to_u32()}), (&p % 3u32).is_one(), None);

    // 5. tower
    let p_mod4 = (&p % 4u32).to_u32().unwrap();
    log.check("tower.beta", "beta = -1 is a quadratic non-residue mod p (p = 3 mod 4)", json!({"p_mod_4": p_mod4}),
        p_mod4 == 3 && !fp.is_square(&(&p - 1u32)), None);
    let pr = Pairing::new(&fp, &bn);
    let p2 = &p * &p;
    let xi_sq = fp.pow2(&pr.xi, &((&p2 - 1u32) / 2u32));
    let xi_cu = fp.pow2(&pr.xi, &((&p2 - 1u32) / 3u32));
    let one2 = fp.e2(1, 0);
    log.check("tower.xi", "xi = 9 + u is neither a square nor a cube in F_p^2",
        json!({"xi^((p^2-1)/2)": s2(&xi_sq), "xi^((p^2-1)/3)": s2(&xi_cu), "p^2_mod_3": (&p2 % 3u32).to_u32()}),
        xi_sq != one2 && xi_cu != one2 && (&p2 % 3u32).is_one(), None);
    let (full, d6, d4) = fp.rabin_f12();
    log.check("tower.fp12", "F_p^12 = F_p[w]/(w^12 - 18 w^6 + 82) is a field (Rabin: w^(p^12) = w, gcd(f, w^(p^6) - w) = gcd(f, w^(p^4) - w) = 1)",
        json!({"w^(p^12)==w": full, "deg_gcd_p6": d6, "deg_gcd_p4": d4}), full && d6 == 0 && d4 == 0, None);
    log.check("tower.w6", "w^6 = 9 + u under u = w^6 - 9 (the direct and tower forms agree)", json!(true),
        fp.f12_from_fp2(&pr.xi) == fp.f12_w(6), None);

    // 6. twist
    let b2 = pr.b2.clone();
    let btw = (dec(BTW_PAGE[0]), dec(BTW_PAGE[1]));
    log.check("twist.b", "E': y^2 = x^3 + 3/(9+u), and 3/(9+u) equals the stated decimal pair", s2(&b2), b2 == btw, None);
    let e2 = pr.e2();
    let t2 = &t * &t; // t_2 = t^2 - 2p is written out with unsigned terms below
    let f2 = &t * &v_true;
    let base = &p2 + 1u32; // p^2 + 1
    // t_2 = t^2 - 2p ; orders p^2 + 1 -/+ t_2 and p^2 + 1 -/+ (t_2 +/- 3 f)/2
    let two_p = &p * 2u32;
    // write t_2 = t2 - two_p ; (t_2 + 3f)/2 = (t2 + 3f - 2p)/2 ; (t_2 - 3f)/2 = (t2 - 3f - 2p)/2 (negative)
    let tp3 = (&t2 + &f2 * 3u32 - &two_p) / 2u32; // positive
    let tm3 = (&f2 * 3u32 + &two_p - &t2) / 2u32; // = -(t_2 - 3f)/2, positive
    let cands: Vec<(&str, BigUint)> = vec![
        ("p^2+1-t_2", &base + &two_p - &t2),
        ("p^2+1+t_2", &base + &t2 - &two_p),
        ("p^2+1-(t_2+3f)/2", &base - &tp3),
        ("p^2+1-(t_2-3f)/2", &base + &tm3),
        ("p^2+1+(t_2+3f)/2", &base + &tp3),
        ("p^2+1+(t_2-3f)/2", &base - &tm3),
    ];
    let mut pts: Vec<Pt<E2>> = vec![];
    let mut xc = 1u64;
    while pts.len() < 3 {
        let xx = fp.e2(xc, 1);
        let rhs = fp.add2(&fp.mul2(&fp.mul2(&xx, &xx), &xx), &b2);
        if let Some(y) = fp.sqrt2(&rhs) {
            pts.push(Some((xx, y)));
        }
        xc += 1;
    }
    let mut killers = serde_json::Map::new();
    let mut order_e2 = vec![];
    for (name, n) in &cands {
        let kills = pts.iter().all(|q| e2.mul(n, q).is_none());
        killers.insert(name.to_string(), json!(kills));
        if kills {
            order_e2.push(n.clone());
        }
    }
    let ne2 = dec(NE2_PAGE);
    let c2 = dec(C2_PAGE);
    log.check("twist.order", "#E'(F_p^2) = the stated 155-digit value = (p - t + 1)(p + t - 1) = r c2 (three fixed points x = k + u tested against all six twist orders)",
        json!({"killers": killers, "order": order_e2.iter().map(|o| o.to_string()).collect::<Vec<_>>()}),
        order_e2 == vec![ne2.clone()] && ne2 == (&p + 1u32 - &t) * (&p + &t - 1u32) && ne2 == &r * &c2, None);
    log.check("twist.c2", "c2 = p + t - 1 equals the stated value", s(&(&p + &t - 1u32)), &p + &t - 1u32 == c2, None);
    let plus_sign = &p2 + &p + 1u32 - (&t2 + &t * &v_true * 3u32) / 2u32;
    log.check("twist.sign", "#E'(F_p^2) = p^2 + p + 1 - (t^2 + 3tV)/2 (the '+' sign, V = 6x^2 + 4x + 1)", s(&plus_sign), plus_sign == ne2, None);
    let div_r: Vec<&str> = cands.iter().filter(|(_, o)| (o % &r).is_zero()).map(|(n, _)| *n).collect();
    let e2_name = cands.iter().find(|(_, o)| *o == ne2).map(|(n, _)| *n).unwrap_or("?");
    let e_over_fp2 = (&p + 1u32 - &t) * (&p + 1u32 + &t);
    log.check("twist.unique", "of the six orders of E and its sextic twists over F_p^2, exactly two are divisible by r: E itself (it contains G1) and E'",
        json!(div_r), div_r.len() == 2 && div_r.contains(&"p^2+1-t_2") && div_r.contains(&e2_name) && cands[0].1 == e_over_fp2,
        Some("not a page claim; it is why the sign choice is forced"));
    let q2 = e2.mul(&c2, &pts[0]);
    let q2_ok = q2.is_some() && e2.mul(&r, &q2).is_none();
    log.check("g2.cofactor_clear", "[c2]R is a nonzero point of order r on E' (deterministic R)", json!(q2_ok), q2_ok, None);
    let (qx, qy) = q2.clone().unwrap();
    let xx12 = fp.f12_mul(&fp.f12_w(2), &fp.f12_from_fp2(&qx));
    let yy12 = fp.f12_mul(&fp.f12_w(3), &fp.f12_from_fp2(&qy));
    let lhs = fp.f12_mul(&yy12, &yy12);
    let mut rhs = fp.f12_mul(&fp.f12_mul(&xx12, &xx12), &xx12);
    rhs[0] = fp.add(&rhs[0], &u(3));
    log.check("twist.dtype", "D-type untwist Psi(x', y') = (w^2 x', w^3 y') maps E' into E(F_p^12)", json!(lhs == rhs), lhs == rhs, None);

    // 7. psi and the G2 check
    let lam = &x2 * 6u32;
    log.check("g2.lambda", "lambda = t - 1 = 6x^2", s(&lam), lam == &t - 1u32, None);
    let mut ok_char = true;
    for pt in &pts {
        let pp = pr.psi(pt);
        let lhs = e2.add(&e2.add(&pr.psi(&pp), &e2.neg(&e2.mul(&t, &pp))), &e2.mul(&p, pt));
        ok_char &= lhs.is_none() && e2.on_curve(&pp);
    }
    log.check("g2.psi_charpoly", "psi = Psi^-1 o phi_p o Psi (D-type: xi^((p-1)/3), xi^((p-1)/2)) maps E' to E' and satisfies psi^2 - [t]psi + [p] = 0",
        json!(ok_char), ok_char, None);
    let in_g2 = pr.psi(&q2) == e2.mul(&lam, &q2);
    log.check("g2.check_positive", "for P in G2 (cofactor-cleared), psi(P) = [6x^2]P", json!(in_g2), in_g2, None);
    let neg: Vec<bool> = pts.iter().map(|pt| pr.psi(pt) != e2.mul(&lam, pt) && e2.mul(&r, pt).is_some()).collect();
    log.check("g2.check_negative", "control: points of E'(F_p^2) outside G2 fail psi(P) = [6x^2]P", json!(neg), neg.iter().all(|b| *b), None);
    let mixed = e2.add(&q2, &e2.mul(&r, &pts[1]));
    let mixed_fails = pr.psi(&mixed) != e2.mul(&lam, &mixed);
    log.check("g2.check_negative_mixed", "control: a G2 point plus a nonzero point of order dividing c2 fails the check", json!(mixed_fails), mixed_fails, None);

    // 7b. primary sources
    log.check("src.eip196_p", "EIP-196 field modulus = p(x)", json!(EIP196_P), dec(EIP196_P) == p, None);
    log.check("src.eip197_q", "EIP-197 group order q = r(x)", json!(EIP197_Q), dec(EIP197_Q) == r, None);
    log.check("src.libff_x", "libff param 0x44e992b44a6909f1 = x = 4965661367192848881", json!(LIBFF_PARAM_HEX), hex(LIBFF_PARAM_HEX) == x, None);
    let g2h = &x2 * &x2 * 36u32 + &x2 * &x * 36u32 + &x2 * 30u32 + &x * 6u32 + 1u32;
    log.check("src.libff_g2h", "libff g2_h(x) = 36x^4+36x^3+30x^2+6x+1 equals c2 = p + t - 1", s(&g2h), g2h == c2, None);
    let g2e: Pt<E2> = Some((
        (dec(EIP197_G2[0][0]), dec(EIP197_G2[0][1])),
        (dec(EIP197_G2[1][0]), dec(EIP197_G2[1][1])),
    ));
    let ok197 = e2.on_curve(&g2e) && e2.mul(&r, &g2e).is_none() && pr.psi(&g2e) == e2.mul(&lam, &g2e);
    log.check("src.eip197_G2", "EIP-197 G2 generator lies on E', has order r and passes psi(P) = [6x^2]P", json!(ok197), ok197, None);
    log.check("src.eip197_unique", "c2 is prime to r, so E'(F_p^2) has one subgroup of order r (EIP-197: 'the only group of order q')",
        s(&(&c2 % &r)), !(&c2 % &r).is_zero(), None);

    // 8. optimal ate pairing
    let loop_count = &x * 6u32 + 2u32;
    let mut pairing_info = json!({"6x+2": loop_count.to_string(), "bits": loop_count.bits()});
    if !skip_pairing {
        let one = fp.f12_one();
        let g1p = (u(1), u(2));
        let e_eip = pr.ate(&g1p, &g2e.clone().unwrap());
        let eip_ok = e_eip != one && fp.f12_pow(&e_eip, &r) == one;
        log.check("pairing.eip197", "e((1,2), G2_EIP197) != 1 and lies in mu_r", json!(eip_ok), eip_ok, None);
        let a = derive_scalar(SEED, "pairing.a", &r);
        let b = derive_scalar(SEED, "pairing.b", &r);
        let e_pq = pr.ate(&g1p, &q2.clone().unwrap());
        let ap = e1.mul(&a, &g1).unwrap();
        let bq = e2.mul(&b, &q2).unwrap();
        let e_ab = pr.ate(&ap, &bq);
        log.check("pairing.nondegenerate", "optimal ate e(P, Q) != 1 for P = (1,2), Q in G2", json!(e_pq != one), e_pq != one, None);
        let in_mu = fp.f12_pow(&e_pq, &r) == one;
        log.check("pairing.gt", "e(P, Q) lies in mu_r (e^r = 1)", json!(in_mu), in_mu, None);
        let bil = e_ab == fp.f12_pow(&e_pq, &(&a * &b % &r));
        log.check("pairing.bilinear", "e([a]P, [b]Q) = e(P, Q)^(ab) for seeded a, b", json!(bil), bil, None);
        pairing_info["a"] = s(&a);
        pairing_info["b"] = s(&b);
        pairing_info["e_G1_G2eip197"] = json!(e_eip.iter().map(|c| c.to_string()).collect::<Vec<_>>());
    }

    let pass = log.rows.iter().filter(|r| r["pass"] == json!(true)).count();
    let unexpected: Vec<String> = log
        .rows
        .iter()
        .filter(|r| r["pass"] != json!(true) && !EXPECTED_FAIL.contains(&r["id"].as_str().unwrap()))
        .map(|r| r["id"].as_str().unwrap().to_string())
        .collect();
    let out = json!({
        "schema": "bn254-parameter-check/v1",
        "source": SOURCE,
        "seed": SEED,
        "seed_derivation": "scalar = SHA-256('bn254-alt-bn128-check/v1|<seed>|<label>') mod (r - 1) + 1",
        "tool": format!("{} {}", env!("CARGO_PKG_NAME"), env!("CARGO_PKG_VERSION")),
        "curve": {
            "name": "alt_bn128 (Ethereum BN254)", "x": x.to_string(), "p": p.to_string(), "p_hex": format!("0x{p:x}"),
            "r": r.to_string(), "r_hex": format!("0x{r:x}"), "t": t.to_string(), "b": 3, "G1": [1, 2],
            "twist_b": s2(&b2), "c2": (&p + &t - 1u32).to_string(),
            "G2_eip197": {"x": [EIP197_G2[0][0], EIP197_G2[0][1]], "y": [EIP197_G2[1][0], EIP197_G2[1][1]]},
            "G2_test_point": [s2(&qx), s2(&qy)],
            "ate_loop": pairing_info,
        },
        "checks": log.rows,
        "summary": {"total": log.rows.len(), "pass": pass, "expected_fail": EXPECTED_FAIL, "unexpected_fail": unexpected},
    });
    std::fs::write(&out_path, serde_json::to_string_pretty(&out).unwrap() + "\n").expect("write results");
    println!("\n{pass}/{} pass; unexpected failures: {:?}; {:.1} s", out["summary"]["total"], unexpected, t0.elapsed().as_secs_f64());
    if !unexpected.is_empty() {
        std::process::exit(1);
    }
}
