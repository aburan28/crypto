//! **Generator-homogenised Macaulay rank profile of the prime-field split
//! encodings.**
//!
//! `research/pdp_split_fp_dreg_fb_scaling_20261212` (PR #8026) measured that
//! the split plans have no leading-form degree of regularity: their leading
//! ideal is positive-dimensional, because the top forms of the links vanish
//! where every summand unknown is zero with the auxiliaries free.  Homogenising
//! the generators keeps that component at infinity.  This driver measures the
//! **affine** Hilbert function instead (`ffd_fp::generator_homogenised_hilbert_at_degree`),
//! which is the Hilbert function of the `h`-saturated homogenisation, so the
//! component at infinity does not contribute.
//!
//! Per plan and factor-base size it reports the profile, the degree from which
//! it is constant (the affine index of regularity of the degree-bounded solver)
//! and the value it is constant at, together with the independently enumerated
//! solution count of the same system, which is what certifies that the constant
//! value is the limit rather than a plateau.
//!
//! ```text
//! pdp_split_affine_dreg --p 1009 --fb-sizes 4,5,6 --plans 3;2,1;2,1,1 \
//!   --instances 2 --nulls 1 --seed 20261213 --budget-secs 900 --out rows.jsonl
//! ```
//!
//! Development check on toy parameters; every number it prints is
//! `[pcc:unverified]`.

use std::fs::OpenOptions;
use std::io::Write;
use std::time::Instant;

use crypto_lib::cryptanalysis::f4_fp::Poly;
use crypto_lib::cryptanalysis::ffd_fp::{
    generator_homogenised_hilbert_at_degree, monomials_of_degree, monomials_up_to_degree,
    null_control,
};
use crypto_lib::cryptanalysis::pdp_split_fp::{
    build_split_system_with_membership, equation_degrees, eval_poly, macaulay_bound, Curve, Point,
    SplitSystemFp,
};

struct SplitMix64(u64);
impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, p: u64) -> u64 {
        self.next() % p
    }
}

/// A target abscissa with a decomposition over `fb` by construction: `m`
/// factor-base abscissae are lifted to rational points and summed on the
/// curve.  Returns the summands used and the abscissa of the sum, or `None`
/// when the sum is the point at infinity.
fn plant_target(
    curve: &Curve,
    fb: &[u64],
    m: usize,
    rng: &mut SplitMix64,
) -> Option<(Vec<u64>, u64)> {
    let mut xs = Vec::with_capacity(m);
    let mut acc = Point::Infinity;
    for _ in 0..m {
        let x = fb[(rng.next() % fb.len() as u64) as usize];
        let lifts = curve.lifts(x);
        let pt = lifts[(rng.next() % lifts.len() as u64) as usize];
        xs.push(x);
        acc = curve.add(acc, pt);
    }
    match acc {
        Point::Affine(x, _) => Some((xs, x)),
        Point::Infinity => None,
    }
}

/// Count the affine solutions of a chain system by enumeration: the summand
/// unknowns range over the factor base, and each auxiliary is closed by the
/// link it ends, so it is scanned over `F_p` with that link as the filter.
fn count_solutions(sys: &SplitSystemFp, fb: &[u64], p: u64) -> u64 {
    let m = sys.m;
    let n = sys.n_vars;
    let n_aux = n - m;
    let links = &sys.links;
    let mut total = 0u64;
    let mut assignment = vec![0u64; n];
    // every tuple of summand values from the factor base
    let mut idx = vec![0usize; m];
    loop {
        for i in 0..m {
            assignment[i] = fb[idx[i]];
        }
        // depth-first over the auxiliaries, pruning with link k for u_k
        fn walk(
            k: usize,
            n_aux: usize,
            m: usize,
            p: u64,
            links: &[Poly],
            assignment: &mut Vec<u64>,
            total: &mut u64,
        ) {
            if k == n_aux {
                // the last link closes the chain with the public target
                if eval_poly(&links[n_aux], assignment, p) == 0 {
                    *total += 1;
                }
                return;
            }
            for u in 0..p {
                assignment[m + k] = u;
                if eval_poly(&links[k], assignment, p) == 0 {
                    walk(k + 1, n_aux, m, p, links, assignment, total);
                }
            }
            assignment[m + k] = 0;
        }
        if n_aux == 0 {
            if links.iter().all(|f| eval_poly(f, &assignment, p) == 0) {
                total += 1;
            }
        } else {
            walk(0, n_aux, m, p, links, &mut assignment, &mut total);
        }
        // odometer over the factor base
        let mut i = 0;
        loop {
            if i == m {
                return total;
            }
            idx[i] += 1;
            if idx[i] < fb.len() {
                break;
            }
            idx[i] = 0;
            i += 1;
        }
    }
}

/// Profile the generator-homogenised Hilbert function until it has been constant for
/// `runs` degrees, until `max_degree`, or until the budget is spent.
fn profile(
    gens: &[Poly],
    n: usize,
    p: u64,
    max_degree: u32,
    runs: usize,
    budget_secs: f64,
) -> serde_json::Value {
    let mut rows = Vec::new();
    let mut values: Vec<usize> = Vec::new();
    let mut constant_from: Option<u32> = None;
    let mut spent = 0.0f64;
    let mut censored_at: Option<u32> = None;
    for d in 0..=max_degree {
        let t = Instant::now();
        let cols = monomials_up_to_degree(n, d).len();
        let hf = generator_homogenised_hilbert_at_degree(gens, n, d, p);
        let secs = t.elapsed().as_secs_f64();
        spent += secs;
        rows.push(serde_json::json!({
            "degree": d, "columns": cols, "affine_hilbert": hf, "wall_s": secs,
        }));
        eprintln!("    d={d:>2} cols={cols:>7} affine_hf={hf:>7} {secs:.2}s");
        values.push(hf);
        let k = values.len();
        if k > runs && values[k - runs..].iter().all(|&v| v == values[k - 1]) {
            constant_from = Some(d - runs as u32 + 1);
            break;
        }
        if spent > budget_secs || secs * 4.0 > budget_secs {
            censored_at = Some(d);
            break;
        }
    }
    serde_json::json!({
        "rows": rows,
        "constant_from": constant_from,
        "constant_value": constant_from.map(|_| *values.last().unwrap()),
        "censored": constant_from.is_none(),
        "censored_at": censored_at,
        "wall_s_total": spent,
    })
}

fn self_test() {
    use crypto_lib::cryptanalysis::f4_fp::normalise;
    use crypto_lib::cryptanalysis::groebner_f4::Ordering;
    let p = 1009u64;
    let f = normalise(
        &[(vec![2u32], 1u64), (vec![0u32], p - 1)],
        p,
        Ordering::Grevlex,
    );
    let got: Vec<usize> = (0..=5)
        .map(|d| generator_homogenised_hilbert_at_degree(std::slice::from_ref(&f), 1, d, p))
        .collect();
    assert_eq!(got, vec![1, 2, 2, 2, 2, 2], "x^2-1 has two roots");
    let x = normalise(&[(vec![1u32, 0], 1u64)], p, Ordering::Grevlex);
    let y4 = normalise(&[(vec![0u32, 4], 1u64)], p, Ordering::Grevlex);
    let got: Vec<usize> = (0..=6)
        .map(|d| generator_homogenised_hilbert_at_degree(&[x.clone(), y4.clone()], 2, d, p))
        .collect();
    assert_eq!(got, vec![1, 2, 3, 4, 4, 4, 4], "(x, y^4) has length 4");
    // The whole ring: the filtered affine Hilbert function is zero in every
    // degree, while this routine returns 1, 2, 2, ... because it measures the
    // generator-homogenised ideal (x, xy - h^2) = (x, h^2).
    let xy1 = normalise(
        &[(vec![1u32, 1], 1u64), (vec![0u32, 0], p - 1)],
        p,
        Ordering::Grevlex,
    );
    let got: Vec<usize> = (0..=5)
        .map(|d| generator_homogenised_hilbert_at_degree(&[x.clone(), xy1.clone()], 2, d, p))
        .collect();
    assert_eq!(got, vec![1, 2, 2, 2, 2, 2], "(x, xy-1) is the whole ring");
    for n in 1..=4usize {
        for d in 0..=5u32 {
            let want: usize = (0..=d).map(|e| monomials_of_degree(n, e).len()).sum();
            assert_eq!(monomials_up_to_degree(n, d).len(), want);
        }
    }
    println!("self-test ok");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.iter().any(|a| a == "--self-test") {
        self_test();
        return;
    }
    let flag = |k: &str| {
        args.iter()
            .position(|a| a == k)
            .and_then(|i| args.get(i + 1))
            .cloned()
    };
    let num = |k: &str, d: u64| flag(k).map(|v| v.parse::<u64>().expect(k)).unwrap_or(d);
    let p = num("--p", 1009);
    let curve = Curve {
        a: num("--a", 3),
        b: num("--b", 5),
        p,
    };
    let fb_sizes: Vec<usize> = flag("--fb-sizes")
        .unwrap_or_else(|| "4,5,6".into())
        .split(',')
        .map(|s| s.parse().expect("--fb-sizes"))
        .collect();
    let plans: Vec<Vec<usize>> = flag("--plans")
        .unwrap_or_else(|| "3;2,1".into())
        .split(';')
        .map(|pl| pl.split(',').map(|s| s.parse().expect("--plans")).collect())
        .collect();
    let instances = num("--instances", 1) as usize;
    let nulls = num("--nulls", 1) as usize;
    let seed = num("--seed", 20261213);
    let runs = num("--runs", 3) as usize;
    let cap = num("--max-degree", 40) as u32;
    let budget = num("--budget-secs", 900) as f64;
    let count = !args.iter().any(|a| a == "--no-count");
    let out_path = flag("--out").expect("--out FILE");
    let mut out = OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(&out_path)
        .expect("--out must not exist");

    for &b in &fb_sizes {
        for inst in 0..instances {
            let mut rng = SplitMix64(seed ^ ((b as u64) << 8) ^ ((inst as u64) << 20));
            let mut fb: Vec<u64> = Vec::new();
            while fb.len() < b {
                let x = rng.below(p);
                if !curve.lifts(x).is_empty() && !fb.contains(&x) {
                    fb.push(x);
                }
            }
            let random_target = loop {
                let x = rng.below(p);
                if !curve.lifts(x).is_empty() && !fb.contains(&x) {
                    break x;
                }
            };
            for plan in &plans {
                let m_plan: usize = plan.iter().sum();
                let planted = loop {
                    if let Some(t) = plant_target(&curve, &fb, m_plan, &mut rng) {
                        break t;
                    }
                };
                for (target_class, x_r, planted_summands) in [
                    ("planted", planted.1, Some(planted.0.clone())),
                    ("random", random_target, None),
                ] {
                    let sys =
                        build_split_system_with_membership(plan, curve.a, curve.b, p, x_r, &fb)
                            .expect("membership system builds");
                    let eqs = sys.equations();
                    let degs = equation_degrees(&sys);
                    let label: Vec<String> = plan.iter().map(|s| s.to_string()).collect();
                    let solutions = if count {
                        let t = Instant::now();
                        let c = count_solutions(&sys, &fb, p);
                        eprintln!(
                            "  enumerated solutions: {c} ({:.1}s)",
                            t.elapsed().as_secs_f64()
                        );
                        Some(c)
                    } else {
                        None
                    };
                    eprintln!(
                    "|FB|={b} inst={inst} plan=[{}] target={target_class} x_r={x_r} vars={} degrees={degs:?} bound={}",
                    label.join(","),
                    sys.n_vars,
                    macaulay_bound(&degs)
                );
                    let mut arms = vec![("system".to_string(), eqs.clone())];
                    for k in 0..nulls {
                        let null_seed = seed
                            ^ 0xA11E
                            ^ ((b as u64) << 8)
                            ^ ((inst as u64) << 20)
                            ^ ((k as u64 + 1) << 40);
                        arms.push((format!("null{k}"), null_control(&eqs, p, null_seed)));
                    }
                    for (arm, polys) in arms {
                        eprintln!("  arm {arm}");
                        let prof = profile(&polys, sys.n_vars, p, cap, runs, budget);
                        let row = serde_json::json!({
                            "p": p, "a": curve.a, "b": curve.b, "fb_size": b, "instance": inst,
                            "fb": fb, "x_r": x_r, "plan": plan, "n_vars": sys.n_vars,
                            "target_class": target_class, "planted_summands": planted_summands,
                            "equation_degrees": degs, "macaulay_bound": macaulay_bound(&degs),
                            "arm": arm, "enumerated_solutions": if arm == "system" { solutions } else { None },
                            "runs_required": runs, "profile": prof,
                        });
                        writeln!(out, "{row}").expect("write");
                        out.flush().ok();
                    }
                }
            }
        }
    }
}
