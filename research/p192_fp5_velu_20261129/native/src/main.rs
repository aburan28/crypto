use num_bigint::BigUint;
use p192_fp5_velu::*;
use serde_json::{json, Value};
use std::io::Write;

const P: &str = "6277101735386680763835789423207666416083908700390324961279";
const R: &str = "6277101735386680763835789423176059013767194773182842284081";
const B_HEX: &[u8] = b"64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1";
const GX: &str = "602046282375688656758213480587526111916698976636884684818";
const GY: &str = "174050332293622031404857552280219410364023488927386650641";

fn z(s: &str) -> BigUint {
    s.parse().unwrap()
}
fn run() -> Result<Value, String> {
    let p = z(P);
    let r = z(R);
    let b_integer = BigUint::parse_bytes(B_HEX, 16).unwrap();
    if B_HEX.len() != 48 || b_integer >= p || z(GX) >= p || z(GY) >= p {
        return Err("noncanonical P-192 parameter".into());
    }
    let mut field_attempts = Vec::new();
    let mut field = None;
    for c in 1..=32 {
        match Field::new_counted(p.clone(), c) {
            Ok(f) => {
                field_attempts
                    .push(json!({"c":c,"outcome":"irreducible","counts":f.counts().json()}));
                field = Some(f);
                break;
            }
            Err((e, counts)) => {
                field_attempts.push(json!({"c":c,"outcome":e,"counts":counts.json()}))
            }
        }
    }
    let f = field.ok_or_else(|| format!("field budget exhausted: {field_attempts:?}"))?;
    let field_setup = f.counts().json();
    f.reset_counts();
    let a = f.base(&p - 3u32);
    let b = f.base(b_integer);
    let curve = Curve { f: &f, a, b };
    let g = Some((f.base(z(GX)), f.base(z(GY))));
    if !curve.on(&g) {
        return Err("standard source generator is off curve".into());
    }
    if curve.mul(&g, &r).is_some() {
        return Err("standard source generator order failed".into());
    }
    let guard_cost = f.counts().json();
    f.reset_counts();
    let n5 = extension_order(&p, &r);
    let (k, kernel_attempts) = kernel_generator(&curve, &n5, 311, 6)?;
    let kernel_cost = f.counts().json();
    f.reset_counts();
    let mut fk = k.clone();
    for _ in 0..5 {
        fk = curve.frob(&fk);
    }
    if fk != k || curve.frob(&k) == k {
        return Err("kernel field degree failed".into());
    }
    let sample = f.add(&f.z(), &f.constant(3));
    if f.frob(&sample) != f.pow(&sample, &p) || f.mul(&sample, &f.inv(&sample)) != f.one() {
        return Err("field control failed".into());
    }
    let field_controls = f.counts().json();
    f.reset_counts();
    let map = Velu::new(curve, k.clone(), 311, 6)?;
    if map.reps.len() != 31 || map.terms.len() != 155 || map.kernel.len() != 310 {
        return Err("coverage count failed".into());
    }
    let mut rows = Vec::new();
    for scalar in [0u32, 1, 2, 3, 5, 8, 13] {
        f.reset_counts();
        let input = map.curve.mul(&g, &BigUint::from(scalar));
        let input_cost = f.counts().json();
        f.reset_counts();
        let direct = map.direct(&input);
        let direct_cost = f.counts().json();
        f.reset_counts();
        let paired = map.paired(&input);
        let paired_cost = f.counts().json();
        f.reset_counts();
        let traced = map.traced(&input)?;
        let traced_cost = f.counts().json();
        f.reset_counts();
        if direct != paired || direct != traced {
            return Err(format!("map mismatch at [{scalar}]G"));
        }
        if !map.target().on(&direct)
            || direct
                .as_ref()
                .is_some_and(|(x, y)| !Field::is_base(x) || !Field::is_base(y))
        {
            return Err(format!("codomain or descent failed at [{scalar}]G"));
        }
        rows.push(
            json!({"scalar_fixture":scalar,"input":point_code(&input),"output":point_code(&direct),
            "counts":{"input":input_cost,"original_velu":direct_cost,"paired":paired_cost,
                "frobenius_trace":traced_cost,"verification":f.counts().json()}}),
        );
    }
    f.reset_counts();
    for q in &map.kernel {
        if map.direct(q).is_some() || map.paired(q).is_some() {
            return Err("kernel not killed".into());
        }
    }
    let g2 = map.curve.add(&g, &g);
    let g3 = map.curve.add(&g2, &g);
    if map.target().add(&map.traced(&g)?, &map.traced(&g2)?) != map.traced(&g3)? {
        return Err("additivity failed".into());
    }
    if map.traced(&map.curve.neg(&g))? != map.target().neg(&map.traced(&g)?) {
        return Err("sign control failed".into());
    }
    if map.traced(&k).is_ok() {
        return Err("nonbase input was accepted".into());
    }
    let bad_eigenvalue = Velu::new(
        Curve {
            f: &f,
            a: map.curve.a.clone(),
            b: map.curve.b.clone(),
        },
        k.clone(),
        311,
        90,
    )
    .is_err();
    if !bad_eigenvalue {
        return Err("wrong eigenvalue accepted".into());
    }
    let good = map.traced(&g)?;
    let mut bad = good.clone();
    if let Some((x, _)) = &mut bad {
        *x = f.add(x, &f.one());
    }
    if good.is_none() || map.verify_image(&g, &bad) {
        return Err("changed coordinate accepted".into());
    }
    let mutation_control = json!({"input":point_code(&g),"accepted_image":point_code(&good),
        "mutated_image":point_code(&bad),"mutation":"x <- x+1",
        "on_codomain":map.target().on(&bad),"full_image_verifier_rejected":true});
    // Independent codomain coefficients from all nonzero kernel points.
    let (mut st, mut sw) = (Field::zero(), Field::zero());
    for q in &map.kernel {
        let x = &q.as_ref().unwrap().0;
        st = f.add(&st, &f.add(&f.scale(&f.sq(x), 3), &map.curve.a));
        sw = f.add(
            &sw,
            &f.add(
                &f.add(
                    &f.scale(&f.mul(&f.sq(x), x), 5),
                    &f.scale(&f.mul(&map.curve.a, x), 3),
                ),
                &f.scale(&map.curve.b, 2),
            ),
        );
    }
    if map.target_a != f.sub(&map.curve.a, &f.scale(&st, 5))
        || map.target_b != f.sub(&map.curve.b, &f.scale(&sw, 7))
    {
        return Err("independent codomain sum failed".into());
    }
    let validation = f.counts().json();
    Ok(
        json!({"schema":"p192-fp5-velu/v1","status":"all_controls_passed",
            "p":p.to_string(),"r":r.to_string(),"extension_order":n5.to_string(),
            "field":{"polynomial":"Z^5-Z-c","c":f.c,"basis":"1,Z,Z^2,Z^3,Z^4","attempts":field_attempts},
            "source":{"a":code(&map.curve.a),"b":code(&map.curve.b)},
            "kernel":{"generator":point_code(&k),"attempts":kernel_attempts,"order":311,"eigenvalue":6,
                "nonzero_points":310,"pairs":155,"frobenius_representatives":31,
                "points":map.kernel.iter().map(point_code).collect::<Vec<_>>()},
            "codomain":{"a":code(&map.target_a),"b":code(&map.target_b)},"evaluations":rows,
            "degree_certificate":{"denominator_root_polynomial_degree":155,"x_map_numerator_degree":311,
                "distinct_double_poles":155,"nonzero_double_pole_coefficients":true,"cancellation":false},
            "mutation_control":mutation_control,
            "setup_counts":{"accepted_field":field_setup,"source_guards":guard_cost,"kernel_construction":kernel_cost,
                "field_controls":field_controls,"map_guards":map.setup_counts[0].json(),
                "kernel_enumeration":map.setup_counts[1].json(),"map_preparation":map.setup_counts[2].json(),
                "final_validation":validation},
            "counter_semantics":"nested abstraction levels, not additive columns: extension multiplication and Frobenius/inverse internals also increment base counters; base inverse counts a modular exponentiation as one abstract inverse; accepted field counts are repeated in its attempt row, not additional work",
            "limits":{"processes":1,"field_candidates":32,"kernel_candidates":32},
            "scope":"normalized short-Weierstrass full-point evaluator; no DLP result or timing claim",
            "unpriced":"wall time, allocation peak, base additions/negations/reductions/comparisons, integer arithmetic including p^5 and extension-order recurrence, modular exponentiation internals within a base inverse"
        }),
    )
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 || args[1] != "--out" {
        eprintln!("usage: p192-fp5-velu --out NEW_RESULT.json");
        std::process::exit(2);
    }
    let mut file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[2])
        .expect("new result file");
    let result = run();
    let success = result.is_ok();
    let value =
        result.unwrap_or_else(|e| json!({"schema":"p192-fp5-velu/v1","status":"failed","error":e}));
    writeln!(file, "{}", serde_json::to_string_pretty(&value).unwrap()).unwrap();
    if !success {
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standard_generator_matches_canonical_coefficient_in_base_arithmetic() {
        // Independent base-integer equation check; no Fp5 or point-law helper.
        // Parameters cross-checked with OpenSSL prime192v1 explicit output.
        let p = z(P);
        let b = BigUint::parse_bytes(B_HEX, 16).unwrap();
        let (x, y) = (z(GX), z(GY));
        assert_eq!(B_HEX.len(), 48);
        assert!(b < p);
        assert_eq!(
            (&y * &y) % &p,
            ((&x * &x % &p) * &x + (&p - 3u32) * &x + &b) % &p
        );
        assert_eq!(
            x.to_str_radix(16),
            "188da80eb03090f67cbf20eb43a18800f4ff0afd82ff1012"
        );
        assert_eq!(
            y.to_str_radix(16),
            "7192b95ffc8da78631011ed6b24cdd573f977a11e794811"
        );
        let wrong =
            BigUint::parse_bytes(b"64210519E59C80E70FA7E9AB72243049FEB8DEECC146BC9B1", 16).unwrap();
        assert!(wrong >= p);
        assert_ne!(
            (&y * &y) % &p,
            ((&x * &x % &p) * &x + (&p - 3u32) * &x + wrong) % &p
        );
    }
}
