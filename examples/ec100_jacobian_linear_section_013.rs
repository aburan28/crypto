//! Exhaustive rational split-divisor audit of one explicit affine Mumford
//! hyperplane for the certified F_1619 bielliptic genus-2 cover.
use std::time::Instant;

use crypto_lib::cryptanalysis::chained_transfer::bielliptic::{Bielliptic, Quotient};
use crypto_lib::cryptanalysis::chained_transfer::ec::{Curve, Pt};
use crypto_lib::cryptanalysis::chained_transfer::field::{Fp, F2};
use crypto_lib::cryptanalysis::chained_transfer::measure::rho_on_ec;
use crypto_lib::cryptanalysis::chained_transfer::pushforward::place_image;

const P: u64 = 1619;
const C: [u64; 4] = [1211, 1265, 102, 90];
const RHO_SEED: u64 = 12_648_734;

fn pt(x: u64, y: u64) -> Pt {
    Some((F2::base(x), F2::base(y)))
}

fn main() {
    let cold = Instant::now();
    let cover = Bielliptic::new(P, C).expect("frozen cover rejected");
    let k = cover.k;
    let x0 = cover.x0;
    let f = cover.jac.f();
    let mut square_roots = vec![Vec::<u64>::new(); P as usize];
    for y in 0..P {
        square_roots[k.mul(y, y) as usize].push(y);
    }
    let setup_ns = cold.elapsed().as_nanos();
    println!("input p={P} c={C:?} x0={x0} quintic={f:?} section=u1-2*x0*u0=0 setup_ns={setup_ns}");

    let search_start = Instant::now();
    let mut root_pairs = 0usize;
    let mut root_pairs_with_points = 0usize;
    let mut valid_divisors = 0usize;
    let mut e1_full = 0usize;
    let mut e2_full = 0usize;
    let mut both_full = 0usize;
    let mut nonfibre = 0usize;
    let mut first_nonfibre = None;
    let mut first_e1 = None;
    let mut first_e2 = None;
    let mut exceptional_denominator = 0usize;
    let mut repeated_root = 0usize;
    for t1 in 1..P {
        let denominator = k.add(1, k.mul(k.mul(2, x0), t1));
        if denominator == 0 {
            exceptional_denominator += 1;
            continue;
        }
        let t2 = k.mul(k.neg(t1), k.inv(denominator));
        if t1 == t2 {
            repeated_root += 1;
            continue;
        }
        if t1 > t2 {
            continue;
        }
        root_pairs += 1;
        let eval = |t: u64| {
            let mut v = 0;
            for &c in f.iter().rev() {
                v = k.add(k.mul(v, t), c);
            }
            v
        };
        let y1s = &square_roots[eval(t1) as usize];
        let y2s = &square_roots[eval(t2) as usize];
        if y1s.is_empty() || y2s.is_empty() {
            continue;
        }
        root_pairs_with_points += 1;
        let u0 = k.mul(t1, t2);
        let u1 = k.neg(k.add(t1, t2));
        assert_eq!(u1, k.mul(k.mul(2, x0), u0));
        for &y1 in y1s {
            for &y2 in y2s {
                let v1 = k.mul(k.sub(y2, y1), k.inv(k.sub(t2, t1)));
                let v0 = k.sub(y1, k.mul(v1, t1));
                let d = cover
                    .jac
                    .divisor(&[u0, u1, 1], &[v0, v1])
                    .expect("split points did not define a valid reduced divisor");
                valid_divisors += 1;
                let a1 = place_image(&cover, Quotient::E1, t1, y1);
                let a2 = place_image(&cover, Quotient::E1, t2, y2);
                let b1 = place_image(&cover, Quotient::E2, t1, y1);
                let b2 = place_image(&cover, Quotient::E2, t2, y2);
                assert_eq!(cover.push(Quotient::E1, &d), cover.e1.add(&a1, &a2));
                assert_eq!(cover.push(Quotient::E2, &d), cover.e2.add(&b1, &b2));
                let whole1 = a1 == a2;
                let whole2 = b1 == b2;
                if whole1 {
                    e1_full += 1;
                    first_e1.get_or_insert((t1, t2, y1, y2));
                }
                if whole2 {
                    e2_full += 1;
                    first_e2.get_or_insert((t1, t2, y1, y2));
                }
                if whole1 && whole2 {
                    both_full += 1;
                }
                if !whole1 && !whole2 {
                    nonfibre += 1;
                    first_nonfibre.get_or_insert((t1, t2, y1, y2));
                }
            }
        }
    }
    let search_ns = search_start.elapsed().as_nanos();
    let section_cold_ns = cold.elapsed().as_nanos();
    println!("section_summary root_pairs={root_pairs} root_pairs_with_points={root_pairs_with_points} valid_divisors={valid_divisors} e1_full={e1_full} e2_full={e2_full} both_full={both_full} nonfibre={nonfibre} exceptional_denominator={exceptional_denominator} repeated_root={repeated_root} first_e1={first_e1:?} first_e2={first_e2:?} first_nonfibre={first_nonfibre:?} search_ns={search_ns} section_cold_ns={section_cold_ns}");
    assert_eq!(nonfibre, 0, "candidate section has a non-fibre divisor");

    let rho_start = Instant::now();
    let e = Curve::new(Fp::new(P).unwrap(), 102, 520, 1198).unwrap();
    let g = pt(416, 379);
    let q = pt(177, 1376);
    assert_eq!(e.order(), 1604);
    let rho = rho_on_ec(&e, g, q, 401, RHO_SEED);
    let rho_ns = rho_start.elapsed().as_nanos();
    assert!(rho.recovered.is_some() && e.mul(&g, rho.recovered.unwrap() as u128) == q);
    println!(
        "rho_summary recovered={:?} verified=true group_ops={} cold_ns={rho_ns}",
        rho.recovered,
        rho.group_ops.adds + rho.group_ops.doubles
    );
    println!("complete linear Mumford section rational-split audit");
}
