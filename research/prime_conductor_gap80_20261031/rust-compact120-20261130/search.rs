use num_bigint::BigUint;
use num_traits::{One, Zero};
use serde_json::json;
use std::fs::OpenOptions;
use std::io::{BufWriter, Write};

const Q: u64 = 2_489_023_279;
const BASES: [u64; 16] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53];

// A deterministic filter with fixed bases, NOT a primality certificate.
fn probable(n: &BigUint) -> bool {
    if *n < BigUint::from(2u32) {
        return false;
    }
    for p in BASES {
        if *n == BigUint::from(p) {
            return true;
        }
        if (n % p).is_zero() {
            return false;
        }
    }
    let one = BigUint::one();
    let nm1 = n - &one;
    let mut d = nm1.clone();
    let mut s = 0;
    while !d.bit(0) {
        d >>= 1;
        s += 1;
    }
    for a in BASES {
        let mut x = BigUint::from(a).modpow(&d, n);
        if x == one || x == nm1 {
            continue;
        }
        let mut passed = false;
        for _ in 1..s {
            x = (&x * &x) % n;
            if x == nm1 {
                passed = true;
                break;
            }
        }
        if !passed {
            return false;
        }
    }
    true
}

fn pow_mod(mut x: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    while e != 0 {
        if e & 1 != 0 {
            r = ((r as u128 * x as u128) % p as u128) as u64;
        }
        x = ((x as u128 * x as u128) % p as u128) as u64;
        e >>= 1;
    }
    r
}

fn classes() -> [u128; 2] {
    assert_eq!(Q % 4, 3);
    let s = pow_mod(Q - 19, (Q + 1) / 4, Q);
    assert_eq!((s as u128 * s as u128 % Q as u128) as u64, Q - 19);
    let inv5 = pow_mod(5, Q - 2, Q);
    let mut roots = [0u128; 2];
    for (i, signed) in [s, Q - s].into_iter().enumerate() {
        let r = (((signed + 1) as u128 * inv5 as u128) % Q as u128) as u64;
        let t = (0..80u64).find(|t| (r + Q * t) % 80 == 43).unwrap();
        roots[i] = (r + Q * t) as u128;
        assert_eq!(
            (5 * r as u128 * r as u128 + 4 + 2 * Q as u128 - 2 * r as u128) % Q as u128,
            0
        );
    }
    assert_ne!(roots[0], roots[1]);
    roots
}

fn controls() {
    for n in [2u64, 3, 5, 97, 65537, Q] {
        assert!(probable(&BigUint::from(n)), "prime control {n}");
    }
    for n in [0u64, 1, 4, 341, 561, 1105, 1729, 2047, 3_215_031_751] {
        assert!(!probable(&BigUint::from(n)), "composite control {n}");
    }
    let old = BigUint::parse_bytes(b"604462909808096348171963", 10).unwrap();
    assert!(probable(&old));
    let p = 5u32 * &old * &old - &old + 1u32;
    assert!(probable(&p));
    assert_eq!(
        (5u32 * &old * &old - 2u32 * &old + 4u32) % Q,
        BigUint::zero()
    );
    let residues = classes();
    assert!(residues
        .iter()
        .any(|r| &old % (80 * Q) == BigUint::from(*r)));
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() == 2 && args[1] == "--self-test" {
        controls();
        println!("PASS fixed prime/composite/pseudoprime controls and historical certified family/CRT control; MR remains a filter");
        return Ok(());
    }
    if args.len() != 3 || args[1] != "--out" {
        return Err("usage: conductor-compact120-search --self-test | --out NEW_DIRECTORY".into());
    }
    controls();
    std::fs::create_dir(&args[2])?;
    let out = std::path::Path::new(&args[2]);
    let mut events = BufWriter::new(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(out.join("search-events.jsonl"))?,
    );
    let step = 80u128 * Q as u128;
    let upper = (1u128 << 120) - 1;
    let mut tops = classes().map(|r| r + ((upper - r) / step) * step);
    tops.sort_unstable_by(|a, b| b.cmp(a));
    std::fs::write(
        out.join("progression.json"),
        serde_json::to_vec_pretty(
            &json!({"bits":120,"upper":upper.to_string(),"q":Q.to_string(),"ell_mod80":43,"step":step.to_string(),"tops":tops.map(|n|n.to_string()),"bases":BASES,"candidate_cap":20000,"order":"descending merged pair of CRT progressions; first joint fixed-base MR survivor","primality_status":"filter_only_exact_GP_required"}),
        )?,
    )?;
    for index in 0..20_000usize {
        let ell = BigUint::from(tops[index % 2] - step * (index / 2) as u128);
        assert_eq!(ell.bits(), 120);
        let p = 5u32 * &ell * &ell - &ell + 1u32;
        let nt = 5u32 * &ell * &ell;
        let ne = &nt - 2u32 * &ell + 4u32;
        assert_eq!(&ell % 80u32, BigUint::from(43u32));
        assert!((&ne % Q).is_zero());
        assert!(p.bits() <= 256);
        let ell_mr = probable(&ell);
        let p_mr = ell_mr && probable(&p);
        serde_json::to_writer(
            &mut events,
            &json!({"index":index,"ell":ell.to_string(),"p":p.to_string(),"ell_fixed_base_mr":ell_mr,"p_fixed_base_mr":if ell_mr {Some(p_mr)} else {None},"status":"not_a_certificate"}),
        )?;
        writeln!(events)?;
        events.flush()?;
        if p_mr {
            std::fs::write(
                out.join("candidate.gpvec"),
                format!("[{p},{ell},{Q},{ne},{nt}]\n"),
            )?;
            std::fs::write(
                out.join("candidate.json"),
                serde_json::to_vec_pretty(
                    &json!({"schema":"conductor.compact120-search-candidate/v1","index":index,"ell":ell.to_string(),"p":p.to_string(),"q":Q.to_string(),"NT":nt.to_string(),"NE":ne.to_string(),"prime_status":"fixed_base_MR_only_GP_certificate_pending","conductor_status":"independent_geometry_and_End_review_pending","ECDLP_measured":false}),
                )?,
            )?;
            println!(
                "PROBABLE ONLY index={index} ell={ell} p={p}; exact GP certification required"
            );
            return Ok(());
        }
    }
    Err("frozen 20000-candidate search exhausted; all trials retained".into())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("ERROR: {e}");
        std::process::exit(2);
    }
}
