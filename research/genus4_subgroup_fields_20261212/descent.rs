//! Closed field tests in the trace basis, independent of the point permutations.
use crate::groups::*;
pub fn predicted(l: &Sub, p: Prediction) -> (usize, usize) {
    let (v, w) = (p.v, p.w);
    if v == 0 {
        return (1, 4);
    }
    if v & 1 != 0 {
        return (if w & 4 == 0 { 4 } else { 8 }, 8);
    }
    // The lift of the nonzero small-block direction has binary part
    // in the coset delta of the plane w^perp.
    let k = *l.iter().find(|&&x| double(x) == 0 && x >= 64).unwrap();
    let z = *l.iter().find(|&&x| double(x) != 0).unwrap();
    let d_is_s = k >> 6 == 2;
    let delta = k >> 1 & 1; // needed only for w = 1
    let r = z >> 6 & 1;
    let hx = z >> 1 & 1;
    if v & 2 != 0 {
        return (if w == 1 && d_is_s && delta == 0 { 2 } else { 4 }, 4);
    }
    assert_eq!(v, 4);
    if w != 1 {
        return (if d_is_s && r == 0 { 2 } else { 4 }, 4);
    }
    if d_is_s && delta == r {
        (1, if delta == 0 && hx == 0 { 2 } else { 4 })
    } else {
        (2, 4)
    }
}
