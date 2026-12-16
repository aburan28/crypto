use crate::{examples::lift_pair, module::*, subgroups::*};
fn form(name: &str) -> Form {
    let mut data = include_str!("fixtures/orbits.tsv").lines().skip(1);
    Form::new(data.find(|s| s.starts_with(name)).unwrap())
}
fn group(g: &[u8]) -> Sub {
    span(g).try_into().unwrap()
}

#[test]
fn xor_alone_loses_doubles() {
    assert_ne!(add(1, 1), 0);
    for x in 0..=255u8 {
        assert_eq!(pack(unpack(x)), x);
        for y in 0..=255u8 {
            let z = std::array::from_fn(|i| unpack(x)[i] + unpack(y)[i]);
            assert_eq!(add(x, y), pack(z));
        }
    }
}
#[test]
fn f4_moves_a_geometric_self_dual_subgroup() {
    let f = form("4\tN\t");
    let l = group(&[1, 8, 192]);
    assert_eq!(f.complement(&l), l);
    assert!(!stable(&l));
    assert_eq!(f.value(1, f4(1)), 2);
}
#[test]
fn f4_parity_test_needs_an_invariant_pairing() {
    let f = form("8\tN\t");
    let l = group(&[0x45, 0xc2, 0x20]);
    assert_eq!(f.complement(&l), l);
    assert!(stable(&l) && l.contains(&0x45));
    assert_ne!(f.pull(BASIS.map(f4)), f.p);
}
#[test]
fn correct_size_does_not_imply_self_duality() {
    let f = form("4\tN\t");
    let l = group(&[16, 8, 64]);
    assert_eq!(l.len(), 16);
    assert!(stable(&l));
    assert_ne!(f.complement(&l), l);
    assert_eq!(f.value(64, 64), 2);
}
#[test]
fn a_smaller_isotropic_subgroup_is_not_self_dual() {
    let f = form("4\tN\t");
    let l = span(&[16, 8]);
    assert!(f.isotropic(&l));
    assert_eq!((l.len(), f.complement(&l).len()), (8, 32));
}
#[test]
fn two_order_four_factors_are_excluded() {
    let f = form("4\tN\t");
    let l = group(&[1, 16]);
    assert_eq!(f.value(1, 1) + f.value(16, 16), 0);
    assert_ne!(f.value(1, 16), 0);
    assert!(!f.isotropic(&l));
}
#[test]
fn geometric_isometry_may_not_commute_with_f4() {
    let f = form("4\tN\t");
    assert_eq!(f.pull(SWAP), f.p);
    assert!(!commutes(SWAP));
    assert!(!f.stable(SWAP));
}
#[test]
fn an_extension_map_can_lose_stability() {
    let a = form("4\tA11\t");
    let b = form("4\tA20\t");
    let t = parse_map("02300/23200/32200/00010/00001");
    assert_eq!(b.pull(t), a.p);
    let l = group(&[16, 8, 64]);
    assert_eq!(a.complement(&l), l);
    let image = moved(&l, t);
    assert_eq!(b.complement(&image), image);
    assert!(stable(&l) && !stable(&image));
}
#[test]
fn inverse_does_not_replace_the_forward_map() {
    let a = form("4\tN\t");
    let b = form("8\tN\t");
    let t = parse_map("31120/01100/13000/11110/00001");
    let u = parse_map("11020/11320/30120/10010/00001");
    assert_eq!(b.pull(t), a.p);
    assert_ne!(b.pull(u), a.p);
}
#[test]
fn adjacent_factors_have_opposite_lift_signs() {
    assert_eq!(lift_pair(1, 4), 1);
    assert_eq!(lift_pair(16, 64), 3);
    assert_eq!(lift_pair(17, 68), 0);
}
