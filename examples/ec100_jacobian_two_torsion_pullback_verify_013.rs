//! Explicit Mumford pullback and all-401 divisor equality audit.
use crypto_lib::cryptanalysis::chained_transfer::bielliptic::{Bielliptic, Quotient};
use crypto_lib::cryptanalysis::chained_transfer::ec::Pt;
use crypto_lib::cryptanalysis::chained_transfer::field::F2;

fn pt(x: u64, y: u64) -> Pt {
    Some((F2::base(x), F2::base(y)))
}

fn main() {
    let cover = Bielliptic::new(1619, [1211, 1265, 102, 90]).unwrap();
    let t = pt(1131, 0);
    let b = pt(1535, 0);
    let g = pt(416, 379);
    assert!(cover.e1.on_curve(&t) && cover.e2.on_curve(&b));
    assert!(cover.e1.mul(&t, 2).is_none() && cover.e2.mul(&b, 2).is_none());
    let kt = cover.pull(Quotient::E1, &t);
    let kb = cover.pull(Quotient::E2, &b);
    println!(
        "pull_E1_T u={:?} v={:?} identity={}",
        kt.u_coeffs(),
        kt.v_coeffs(),
        kt.is_identity()
    );
    println!(
        "pull_E2_B u={:?} v={:?} identity={}",
        kb.u_coeffs(),
        kb.v_coeffs(),
        kb.is_identity()
    );
    println!("pullbacks_equal={}", kt == kb);
    let mut equal = 0usize;
    let mut unequal = 0usize;
    let mut first_unequal = None;
    let mut pull_hom_fail = 0usize;
    for a in 0..401u64 {
        let r = cover.e1.mul(&g, a as u128);
        let lhs = cover.jac.add(&cover.pull(Quotient::E1, &r), &kb);
        let rt = cover.e1.add(&r, &t);
        let rhs = cover.pull(Quotient::E1, &rt);
        let rhs_by_add = cover.jac.add(&cover.pull(Quotient::E1, &r), &kt);
        if rhs_by_add != rhs {
            pull_hom_fail += 1;
        }
        if lhs == rhs {
            equal += 1;
        } else {
            unequal += 1;
            first_unequal.get_or_insert((
                a,
                lhs.u_coeffs(),
                lhs.v_coeffs(),
                rhs.u_coeffs(),
                rhs.v_coeffs(),
            ));
        }
    }
    println!("all_401 equal={equal} unequal={unequal} pull_hom_fail={pull_hom_fail} first_unequal={first_unequal:?}");
    println!("complete actual pullback audit");
}
