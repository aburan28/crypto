//! Deliberately damage one feature at a time. Compare divisor classes,
//! since distinct representatives can define the same trace.
use super::*;

#[test]
fn tampered_numerator_breaks_function_identity() {
    let mut m = Model::new();
    m.n = m.n.add(&Poly::one());
    assert!(!m.map_valid());
}

#[test]
fn opposite_sheet_preserves_map_but_negates_witness() {
    let mut m = Model::new();
    let expected = trace(&m, &individual(&m, PRIOR).unwrap()).0;
    m.m = m.m.scale(-O);
    assert!(m.map_valid());
    let wrong = trace(&m, &individual(&m, PRIOR).unwrap()).0;
    assert_ne!(wrong, expected);
    assert_eq!(wrong, expected.negative());
}

#[test]
fn omitting_origin_fibre_changes_individual_pullback() {
    let m = Model::new();
    let positive = individual(&m, PRIOR).unwrap().positive(&m);
    assert_eq!(positive.times(71, &m.h), m.correction);
    assert_eq!(
        positive.add(&m.correction, &m.h).times(71, &m.h),
        Class::zero()
    );
}

#[test]
fn removing_multiplicity_changes_trace() {
    let m = Model::new();
    let p = (Field(7), Field(6443));
    assert!(matches!(
        individual(&m, p),
        Err(Route::Moved {
            repeated: true,
            zero: false,
            ..
        })
    ));
    let eq = m.n.sub(&m.j.scale(p.0)).monic();
    let a = eq.exact(&eq.xgcd(&derivative(&eq)).0);
    assert!(a.degree() < 4 && a.squarefree());
    let b = m.l.scale(p.1).quotient_mod(&m.m, &a);
    let wrong = sum_conjugates(&m, Fibre { a, b }.positive(&m));
    assert_ne!(wrong, special(&m, p));
}

#[test]
fn lost_infinity_changes_individual_pullback() {
    let m = Model::new();
    let p = (Field(5021), Field(3919));
    assert!(matches!(
        individual(&m, p),
        Err(Route::Moved { degree: 3, .. })
    ));
    let c = p.1 * m.l.lead() * m.m.lead().inv();
    let infinity = Class::point(Z, c);
    assert!(infinity.valid(&m.h));
    assert_ne!(infinity, Class::zero());
    // Infinity is defined over F121 and sigma exchanges the two sheets.
    // Losing this term is invisible after summing all four conjugates.
    assert_eq!(infinity.sigma(), infinity.negative());
    assert_eq!(sum_conjugates(&m, infinity), Class::zero());
}

#[test]
fn zero_ordinate_factor_does_not_admit_division() {
    let m = Model::new();
    let p = (Field(5394), Z);
    assert!(matches!(
        individual(&m, p),
        Err(Route::Moved {
            repeated: true,
            zero: true,
            ..
        })
    ));
    assert_eq!(special(&m, p), Class::zero());
}

#[test]
fn detect_inconsistent_label_on_closing_edge() {
    let mut labels = BTreeMap::from([(false, 0u8)]);
    let bad = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        crate::dual::extend(&mut labels, |&bit, &label| (!bit, label + 1));
    }));
    assert!(bad.is_err());
    assert_eq!(labels.len(), 2);
}
