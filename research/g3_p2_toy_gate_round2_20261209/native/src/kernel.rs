//! The explicit affine (2,2,2) kernel K of the frozen p = 47 instance
//! ("kernel 0, label Jacobian" of research/g3_affine_isogeny_20261123).
//!
//! Reconstruction chain (all combinatorial, deterministic):
//!
//! 1. The standard affine-Lagrangian frame `L_subsets` (7 four-subsets of the
//!    8 Weierstrass slots {0..7}) from
//!    `research/g3_affine_twist_20261121/formulas/f_001000.json`
//!    (`report.L_subsets`), the same frame the chi_18 census and the p = 47
//!    build use. Slot 7 is the point at infinity.
//! 2. Slot classes: each 4-subset S of slots gives a 2-torsion class
//!    `class_slot(S)`: drop slot 7 if present; if the result is odd, replace
//!    it by its complement in {0..6} (the relation U ~ U^c, from
//!    sum of all root points ~ div(y) ~ 0). The 7 classes E_i close into a
//!    Fano plane under symmetric difference (verified in tests), so
//!    V_slot = {0, E_1..E_7} is a Lagrangian of the slot Jacobian.
//! 3. The Frobenius on the actual curve is the 7-cycle
//!    `[1,2,3,4,5,6,0,7]` on Weierstrass indices (f irreducible: the roots
//!    form one orbit; infinity is fixed). The raw frame is NOT stable under
//!    it; the stable object is the lag_key (the frame modulo the
//!    relabelling sigma). `sigma_table` (port of fpeval.py) maps each key to
//!    the lexicographically-first sigma with lag_key(sigma(L_subsets)) = key;
//!    the stable keys are those fixed by the 7-cycle; L = 0 is the first
//!    stable key in sorted order (the census's `stab[0]`).
//! 4. The kernel on the actual curve: K = { class_actual(sigma(U)) : U in
//!    V_slot }, where class_actual is the same norm computation on actual
//!    Weierstrass indices (0..6 = the Frobenius-orbit roots, 7 = infinity).
//!
//! The kernel is Frobenius-stable as a set (tested), has no nonzero
//! rational element (J[2](F_47) = {0}: no proper nonempty 4-subset of {0..6}
//! is stable under the 7-cycle — tested), and is isotropic for the Weil
//! pairing (all pairwise intersections even — tested).
//!
//! Provenance of the frozen constants: recomputed from L_SUBSETS by
//! `compute_sigma` / `kernel_actual` and pinned by the tests below.

/// The standard affine-Lagrangian frame (7 four-subsets of slots {0..7}).
/// Source: research/g3_affine_twist_20261121/formulas/f_001000.json,
/// report.L_subsets (frozen 2026-11-21, before the census data).
pub const L_SUBSETS: [[usize; 4]; 7] = [
    [0, 1, 5, 6],
    [0, 1, 2, 7],
    [0, 1, 3, 4],
    [0, 4, 5, 7],
    [0, 2, 3, 5],
    [0, 3, 6, 7],
    [0, 2, 4, 6],
];

/// Frobenius on Weierstrass indices for an irreducible septic: the roots
/// (orbit order) cycle 0->1->...->6->0; infinity (slot 7) is fixed.
/// Source: research/g3_affine_isogeny_points_20261202/native/chi18/src/main.rs
/// (`let perm = [1usize, 2, 3, 4, 5, 6, 0, 7];`).
pub const FROB_PERM: [usize; 8] = [1, 2, 3, 4, 5, 6, 0, 7];

/// normset (port of fpeval.py): the lexicographically smaller of S and its
/// complement in {0..7}, ordered by (length, sorted elements). For the
/// 4-subsets here both have length 4, so it is the lexicographically smaller
/// sorted list.
fn normset(s: &[usize]) -> Vec<usize> {
    let mut sorted = s.to_vec();
    sorted.sort();
    let comp: Vec<usize> = (0..8).filter(|i| !s.contains(i)).collect();
    if sorted < comp {
        sorted
    } else {
        comp
    }
}

/// lag_key (port of fpeval.py): the frozenset of normsets, as a sorted
/// vector of sorted subsets.
fn lag_key(subsets: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut keys: Vec<Vec<usize>> = subsets.iter().map(|s| normset(s)).collect();
    keys.sort();
    keys
}

/// Apply a permutation to a list of subsets.
fn apply_perm(subsets: &[Vec<usize>], perm: &[usize; 8]) -> Vec<Vec<usize>> {
    subsets
        .iter()
        .map(|s| {
            let mut img: Vec<usize> = s.iter().map(|&i| perm[i]).collect();
            img.sort();
            img
        })
        .collect()
}

/// All 8! permutations of {0..7} in lexicographic order (itertools.permutations
/// order), as index permutations.
fn permutations8() -> Vec<[usize; 8]> {
    let mut out = Vec::new();
    let mut perm = [0usize, 1, 2, 3, 4, 5, 6, 7];
    loop {
        out.push(perm);
        // Classical next_permutation (lexicographic).
        let Some(i) = (0..7).rev().find(|&j| perm[j] < perm[j + 1]) else {
            return out;
        };
        let mut j = 7;
        while perm[j] <= perm[i] {
            j -= 1;
        }
        perm.swap(i, j);
        perm[i + 1..].reverse();
    }
}

/// The sigma for the first stable key (L = 0), recomputed from L_SUBSETS.
/// Stable keys: lag_keys k fixed by lag_key(FROB_PERM . k) = k. The sigma is
/// the lexicographically-first permutation with lag_key(sigma(L_subsets)) = k.
pub fn compute_sigma_l0() -> [usize; 8] {
    let base: Vec<Vec<usize>> = L_SUBSETS.iter().map(|s| s.to_vec()).collect();
    // All keys in the table.
    let mut table: Vec<(Vec<Vec<usize>>, [usize; 8])> = Vec::new();
    for sig in permutations8() {
        let img = apply_perm(&base, &sig);
        let key = lag_key(&img);
        table.push((key, sig));
    }
    // Stable keys: k with lag_key(FROB_PERM . k) = k. Collect distinct keys.
    let mut keys: Vec<Vec<Vec<usize>>> = Vec::new();
    for (k, _) in &table {
        if !keys.contains(k) {
            keys.push(k.clone());
        }
    }
    let stable: Vec<Vec<Vec<usize>>> = keys
        .iter()
        .filter(|k| lag_key(&apply_perm(k, &FROB_PERM)) == **k)
        .cloned()
        .collect();
    assert_eq!(stable.len(), 2, "expected 2 stable keys, got {}", stable.len());
    let mut stable_sorted = stable.clone();
    stable_sorted.sort();
    let l0 = &stable_sorted[0];
    // First sigma (lexicographic) with lag_key(sigma(L_subsets)) = l0.
    for (_, sig) in &table {
        if lag_key(&apply_perm(&base, sig)) == *l0 {
            return *sig;
        }
    }
    unreachable!()
}

/// The slot Lagrangian V = {0, E_1..E_7} as even subsets of {0..6}
/// (the class_slot images of the frame).
pub fn slot_lagrangian() -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = vec![Vec::new()];
    for s in L_SUBSETS.iter() {
        let e = even_representative(s);
        if !out.contains(&e) {
            out.push(e);
        }
    }
    out.sort();
    out
}

/// class computation on a subset of {0..7}: drop slot 7; if odd, complement
/// in {0..6}. Result: an even subset of {0..6}.
fn even_representative(s: &[usize]) -> Vec<usize> {
    let mut u: Vec<usize> = s.iter().cloned().filter(|&i| i != 7).collect();
    u.sort();
    if u.len() % 2 == 1 {
        u = (0..7).filter(|i| !u.contains(i)).collect();
    }
    u
}

/// The kernel on the actual curve: K = { class_actual(sigma(U)) : U in V }.
pub fn kernel_actual(sigma: &[usize; 8]) -> Vec<Vec<usize>> {
    let v = slot_lagrangian();
    let mut out: Vec<Vec<usize>> = Vec::new();
    for u in &v {
        // sigma(U): slot i -> actual index sigma(i).
        let mut su: Vec<usize> = u.iter().map(|&i| sigma[i]).collect();
        su.sort();
        let cls = even_representative(&su);
        if !out.contains(&cls) {
            out.push(cls);
        }
    }
    out.sort();
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frame_has_two_stable_keys_and_sigma_is_pinned() {
        let sigma = compute_sigma_l0();
        // Frozen: recomputed 2026-12-09 from L_SUBSETS (deterministic).
        println!("sigma_l0 = {sigma:?}");
        // The sigma must map the frame to the stable key.
        let base: Vec<Vec<usize>> = L_SUBSETS.iter().map(|s| s.to_vec()).collect();
        let img = apply_perm(&base, &sigma);
        let key = lag_key(&img);
        assert_eq!(lag_key(&apply_perm(&key, &FROB_PERM)), key, "key not stable");
        // Pin the sigma (recomputed 2026-12-09 from L_SUBSETS; deterministic:
        // lexicographically-first sigma mapping the frame to the first stable
        // key in sorted order).
        assert_eq!(sigma, [0, 1, 2, 3, 6, 7, 5, 4], "sigma_l0 changed");
    }

    #[test]
    fn slot_lagrangian_is_fano_and_isotropic() {
        let v = slot_lagrangian();
        assert_eq!(v.len(), 8, "Lagrangian must have 8 elements, got {}", v.len());
        // Fano closure: symmetric difference of any two nonzero elements is
        // another element (or zero).
        for a in &v {
            for b in &v {
                if a == b {
                    continue;
                }
                let d: Vec<usize> = {
                    let mut s: Vec<usize> = Vec::new();
                    for x in 0..7 {
                        let ina = a.contains(&x);
                        let inb = b.contains(&x);
                        if ina ^ inb {
                            s.push(x);
                        }
                    }
                    s
                };
                assert!(v.contains(&d), "not closed: {a:?} + {b:?} = {d:?}");
            }
        }
        // Isotropy: all pairwise intersections even.
        for a in &v {
            for b in &v {
                let inter = a.iter().filter(|x| b.contains(x)).count();
                assert_eq!(inter % 2, 0, "intersection {a:?} . {b:?} odd");
            }
        }
    }

    #[test]
    fn kernel_actual_is_stable_isotropic_and_has_no_rational_element() {
        let sigma = compute_sigma_l0();
        let k = kernel_actual(&sigma);
        assert_eq!(k.len(), 8, "kernel must have 8 elements, got {}", k.len());
        // Frobenius stability: rho(K) = K, rho = the 7-cycle on {0..6}, 7 fixed.
        let rho = |s: &Vec<usize>| -> Vec<usize> {
            let mut img: Vec<usize> = s.iter().map(|&i| if i == 7 { 7 } else { (i + 1) % 7 }).collect();
            img.sort();
            img
        };
        let k_img: Vec<Vec<usize>> = k.iter().map(rho).collect();
        for s in &k_img {
            assert!(k.contains(s), "not Frobenius-stable: {s:?}");
        }
        // Isotropy: pairwise intersections even.
        for a in &k {
            for b in &k {
                let inter = a.iter().filter(|x| b.contains(x)).count();
                assert_eq!(inter % 2, 0, "kernel intersection {a:?} . {b:?} odd");
            }
        }
        // No nonzero rational element: a class is F_47-rational iff its
        // representative is stable under rho; under the 7-cycle the only
        // stable subsets of {0..6} are empty and full (7 odd).
        for s in &k {
            if !s.is_empty() {
                assert_ne!(*s, rho(s), "rational nonzero kernel element {s:?}");
                assert_ne!(s.len(), 7, "rational nonzero kernel element {s:?}");
            }
        }
    }
}
