//! Exhaustive toy control for APS labels on a smooth-isogeny factor base.
//! Run with `rustc -O examples/aps_pkm_labeled_tower_control.rs -o /tmp/aps-pkm-control`
//! followed by `/tmp/aps-pkm-control > /tmp/aps-pkm-control.csv`.
//! No target scalar enters `attempt` or `rho`.

use std::collections::{HashMap, HashSet};

const P: i64 = 101;
const N: i64 = 100;
const D: i64 = 4;
const M: i64 = N / D;
const LABELS: [(i64, i64); 4] = [(30, 38), (13, 92), (50, 61), (19, 11)];

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct Point {
    x: i64,
    y: i64,
    inf: bool,
}

const O: Point = Point {
    x: 0,
    y: 0,
    inf: true,
};
const G: Point = Point {
    x: 6,
    y: 27,
    inf: false,
};

#[derive(Clone, Copy, Debug, Default)]
struct Cost {
    group_adds: u64,
    field_muls: u64,
    field_invs: u64,
    candidates: u64,
    scalar_mods: u64,
    coord_compares: u64,
    hash_ops: u64,
}

impl Cost {
    fn minus(self, earlier: Self) -> Self {
        Self {
            group_adds: self.group_adds - earlier.group_adds,
            field_muls: self.field_muls - earlier.field_muls,
            field_invs: self.field_invs - earlier.field_invs,
            candidates: self.candidates - earlier.candidates,
            scalar_mods: self.scalar_mods - earlier.scalar_mods,
            coord_compares: self.coord_compares - earlier.coord_compares,
            hash_ops: self.hash_ops - earlier.hash_ops,
        }
    }
}

fn rem(x: i64, modulus: i64) -> i64 {
    x.rem_euclid(modulus)
}

fn mul_fp(a: i64, b: i64, cost: &mut Cost) -> i64 {
    cost.field_muls += 1;
    rem(a * b, P)
}

fn inv_fp(a: i64, cost: &mut Cost) -> i64 {
    cost.field_invs += 1;
    let a = rem(a, P);
    assert_ne!(a, 0);
    // Fermat inversion is adequate for the fixed toy prime; the counter
    // charges one field inversion rather than hiding its internal work.
    let mut ans = 1;
    for _ in 0..P - 2 {
        ans = rem(ans * a, P);
    }
    ans
}

fn neg(p: Point) -> Point {
    if p.inf {
        p
    } else {
        Point {
            y: rem(-p.y, P),
            ..p
        }
    }
}

fn add(a: Point, b: Point, cost: &mut Cost) -> Point {
    if a.inf {
        return b;
    }
    if b.inf {
        return a;
    }
    cost.group_adds += 1;
    if a.x == b.x && rem(a.y + b.y, P) == 0 {
        return O;
    }
    let slope = if a == b {
        let xx = mul_fp(a.x, a.x, cost);
        mul_fp(3 * xx + 1, inv_fp(2 * a.y, cost), cost)
    } else {
        mul_fp(b.y - a.y, inv_fp(b.x - a.x, cost), cost)
    };
    let x = rem(mul_fp(slope, slope, cost) - a.x - b.x, P);
    let y = rem(mul_fp(slope, a.x - x, cost) - a.y, P);
    Point { x, y, inf: false }
}

fn scale(mut k: i64, mut p: Point, cost: &mut Cost) -> Point {
    if k < 0 {
        k = -k;
        p = neg(p);
    }
    let mut ans = O;
    while k > 0 {
        if k & 1 == 1 {
            ans = add(ans, p, cost);
        }
        k >>= 1;
        if k > 0 {
            p = add(p, p, cost);
        }
    }
    ans
}

fn tower_x(point: Point, cost: &mut Cost) -> Option<i64> {
    if point.inf || point.x == P - 1 {
        return None;
    }
    let x = point.x;
    let xx = mul_fp(x, x, cost);
    let z = mul_fp(xx + x + 4, inv_fp(x + 1, cost), cost);
    if z == 3 {
        return None;
    }
    let zz = mul_fp(z, z, cost);
    Some(mul_fp(zz - 3 * z + 8, inv_fp(z - 3, cost), cost))
}

#[cfg(test)]
fn rational_x(x: i64, cost: &mut Cost) -> Option<i64> {
    let x2 = mul_fp(x, x, cost);
    let x3 = mul_fp(x2, x, cost);
    let x4 = mul_fp(x3, x, cost);
    let a = rem(x4 - x3 + 11 * x2 + 9 * x + 12, P);
    let b = rem(x3 - x2 - x + 1, P);
    if b == 0 {
        None
    } else {
        Some(mul_fp(a, inv_fp(b, cost), cost))
    }
}

fn kernel(cost: &mut Cost) -> [Point; 4] {
    let k = scale(M, G, cost);
    [O, k, add(k, k, cost), add(add(k, k, cost), k, cost)]
}

fn root_a(x: i64) -> i64 {
    rem(x.pow(4) - x.pow(3) + 11 * x * x + 9 * x + 12, P)
}
fn root_b(x: i64) -> i64 {
    rem(x.pow(3) - x * x - x + 1, P)
}

fn audit_roots(reps: &[Point; 4], images: &[i64; 4], kern: &[Point; 4]) {
    let mut from_points = HashSet::new();
    let mut scratch = Cost::default();
    for r in reps {
        for k in kern {
            let p = add(*r, *k, &mut scratch);
            assert!(!p.inf);
            assert!(from_points.insert(p.x), "duplicate factor-base coordinate");
        }
    }
    let from_poly: HashSet<i64> = (0..P)
        .filter(|&x| {
            images
                .iter()
                .any(|&c| rem(root_a(x) - c * root_b(x), P) == 0)
        })
        .collect();
    assert_eq!(
        from_points, from_poly,
        "tower root set differs from labeled base"
    );
}

#[derive(Debug)]
struct Attempt {
    accepted: bool,
    recovered: Option<i64>,
    setup: Cost,
    search: Cost,
    verify: Cost,
}

fn attempt(q: Point) -> Attempt {
    let mut cost = Cost::default();
    let kern = kernel(&mut cost);
    let mut reps = [O; 4];
    let mut images = [0; 4];
    for (i, &(u, v)) in LABELS.iter().enumerate() {
        reps[i] = add(scale(u, G, &mut cost), scale(v, q, &mut cost), &mut cost);
        if reps[i].inf {
            return Attempt {
                accepted: false,
                recovered: None,
                setup: cost,
                search: Cost::default(),
                verify: Cost::default(),
            };
        }
        let Some(c) = tower_x(reps[i], &mut cost) else {
            return Attempt {
                accepted: false,
                recovered: None,
                setup: cost,
                search: Cost::default(),
                verify: Cost::default(),
            };
        };
        images[i] = c;
    }
    if images.iter().copied().collect::<HashSet<_>>().len() != 4 {
        return Attempt {
            accepted: false,
            recovered: None,
            setup: cost,
            search: Cost::default(),
            verify: Cost::default(),
        };
    }
    audit_roots(&reps, &images, &kern); // independent correctness audit, excluded from attack cost
    let setup = cost;
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                for mask in 0..8 {
                    cost.candidates += 1;
                    let signs = [
                        if mask & 1 == 0 { 1 } else { -1 },
                        if mask & 2 == 0 { 1 } else { -1 },
                        if mask & 4 == 0 { 1 } else { -1 },
                    ];
                    let terms = [i, j, k];
                    let sum = add(
                        add(
                            if signs[0] == 1 { reps[i] } else { neg(reps[i]) },
                            if signs[1] == 1 { reps[j] } else { neg(reps[j]) },
                            &mut cost,
                        ),
                        if signs[2] == 1 { reps[k] } else { neg(reps[k]) },
                        &mut cost,
                    );
                    let Some(ell) = kern.iter().position(|&v| v == sum) else {
                        continue;
                    };
                    let offset = rem(-(signs[2] as i64) * (ell as i64), D) as usize;
                    let shifted = add(reps[k], kern[offset], &mut cost);
                    if shifted.inf {
                        continue;
                    }
                    let points = [reps[i], reps[j], shifted];
                    if points[0].x == points[1].x
                        || points[0].x == points[2].x
                        || points[1].x == points[2].x
                    {
                        continue;
                    }
                    let checked_sum = add(
                        add(
                            if signs[0] == 1 {
                                points[0]
                            } else {
                                neg(points[0])
                            },
                            if signs[1] == 1 {
                                points[1]
                            } else {
                                neg(points[1])
                            },
                            &mut cost,
                        ),
                        if signs[2] == 1 {
                            points[2]
                        } else {
                            neg(points[2])
                        },
                        &mut cost,
                    );
                    assert_eq!(checked_sum, O);
                    let mut a = 0;
                    let mut b = 0;
                    for h in 0..3 {
                        a += signs[h] as i64 * LABELS[terms[h]].0;
                        b += signs[h] as i64 * LABELS[terms[h]].1;
                    }
                    a += signs[2] as i64 * offset as i64 * M;
                    // Unit coefficient is essential for one-relation recovery.
                    let mut inverse = None;
                    for z in 0..N {
                        cost.scalar_mods += 1;
                        if rem(b * z, N) == 1 {
                            inverse = Some(z);
                            break;
                        }
                    }
                    let Some(inv_b) = inverse else {
                        continue;
                    };
                    let recovered = rem(-a * inv_b, N);
                    let search = cost.minus(setup);
                    let before_verify = cost;
                    let check = scale(recovered, G, &mut cost);
                    let verify = cost.minus(before_verify);
                    assert_eq!(check, q, "false log from relation");
                    return Attempt {
                        accepted: true,
                        recovered: Some(recovered),
                        setup,
                        search,
                        verify,
                    };
                }
            }
        }
    }
    Attempt {
        accepted: true,
        recovered: None,
        setup,
        search: cost.minus(setup),
        verify: Cost::default(),
    }
}

// Join a signed pair to a third quotient image by its x-coordinate. Equality
// of quotient x-coordinates leaves two signs, both checked by point addition.
// This searches the same signed three-term relations as `attempt` while doing
// only O(t^2) pair work, with the cost of every tower evaluation retained.
fn attempt_join(q: Point) -> Attempt {
    let mut cost = Cost::default();
    let kern = kernel(&mut cost);
    let mut reps = [O; 4];
    let mut images = [0; 4];
    for (i, &(u, v)) in LABELS.iter().enumerate() {
        reps[i] = add(scale(u, G, &mut cost), scale(v, q, &mut cost), &mut cost);
        if reps[i].inf {
            return Attempt {
                accepted: false,
                recovered: None,
                setup: cost,
                search: Cost::default(),
                verify: Cost::default(),
            };
        }
        let Some(c) = tower_x(reps[i], &mut cost) else {
            return Attempt {
                accepted: false,
                recovered: None,
                setup: cost,
                search: Cost::default(),
                verify: Cost::default(),
            };
        };
        images[i] = c;
    }
    if images.iter().copied().collect::<HashSet<_>>().len() != 4 {
        return Attempt {
            accepted: false,
            recovered: None,
            setup: cost,
            search: Cost::default(),
            verify: Cost::default(),
        };
    }
    audit_roots(&reps, &images, &kern);
    let mut image_index = HashMap::new();
    for (k, &image) in images.iter().enumerate() {
        cost.hash_ops += 1;
        image_index.insert(image, k);
    }
    let setup = cost;
    for i in 0..4 {
        for j in 0..4 {
            for pair_mask in 0..4 {
                cost.candidates += 1;
                let s0 = if pair_mask & 1 == 0 { 1 } else { -1 };
                let s1 = if pair_mask & 2 == 0 { 1 } else { -1 };
                let pair = add(
                    if s0 == 1 { reps[i] } else { neg(reps[i]) },
                    if s1 == 1 { reps[j] } else { neg(reps[j]) },
                    &mut cost,
                );
                let Some(pair_image) = tower_x(pair, &mut cost) else {
                    continue;
                };
                cost.hash_ops += 1;
                if let Some(&k) = image_index.get(&pair_image) {
                    for s2 in [1, -1] {
                        let sum = add(
                            pair,
                            if s2 == 1 { reps[k] } else { neg(reps[k]) },
                            &mut cost,
                        );
                        let mut ell = None;
                        for (h, &kernel_point) in kern.iter().enumerate() {
                            cost.coord_compares += 1;
                            if sum == kernel_point {
                                ell = Some(h);
                                break;
                            }
                        }
                        let Some(ell) = ell else {
                            continue;
                        };
                        let offset = rem(-(s2 as i64) * ell as i64, D) as usize;
                        let shifted = add(reps[k], kern[offset], &mut cost);
                        if shifted.inf {
                            continue;
                        }
                        cost.coord_compares += 3;
                        if reps[i].x == reps[j].x
                            || reps[i].x == shifted.x
                            || reps[j].x == shifted.x
                        {
                            continue;
                        }
                        let checked_sum = add(
                            pair,
                            if s2 == 1 { shifted } else { neg(shifted) },
                            &mut cost,
                        );
                        assert_eq!(checked_sum, O);
                        let a = s0 as i64 * LABELS[i].0
                            + s1 as i64 * LABELS[j].0
                            + s2 as i64 * (LABELS[k].0 + offset as i64 * M);
                        let b = s0 as i64 * LABELS[i].1
                            + s1 as i64 * LABELS[j].1
                            + s2 as i64 * LABELS[k].1;
                        let mut inverse = None;
                        for z in 0..N {
                            cost.scalar_mods += 1;
                            if rem(b * z, N) == 1 {
                                inverse = Some(z);
                                break;
                            }
                        }
                        let Some(inv_b) = inverse else {
                            continue;
                        };
                        let recovered = rem(-a * inv_b, N);
                        let search = cost.minus(setup);
                        let before_verify = cost;
                        let check = scale(recovered, G, &mut cost);
                        let verify = cost.minus(before_verify);
                        assert_eq!(check, q, "false joined log from relation");
                        return Attempt {
                            accepted: true,
                            recovered: Some(recovered),
                            setup,
                            search,
                            verify,
                        };
                    }
                }
            }
        }
    }
    Attempt {
        accepted: true,
        recovered: None,
        setup,
        search: cost.minus(setup),
        verify: Cost::default(),
    }
}

fn rho(q: Point) -> (i64, Cost) {
    let mut cost = Cost::default();
    for seed in 0..200 {
        let mut a = rem(seed * 7 + 1, N);
        let mut b = rem(seed * seed + 3, N);
        let mut x = add(scale(a, G, &mut cost), scale(b, q, &mut cost), &mut cost);
        let mut seen = HashMap::new();
        for _ in 0..400 {
            if let Some(&(aa, bb)) = seen.get(&x) {
                let da = rem(aa - a, N);
                let db = rem(bb - b, N);
                if db != 0 {
                    for candidate in 0..N {
                        cost.scalar_mods += 1;
                        if rem(da + db * candidate, N) == 0 && scale(candidate, G, &mut cost) == q {
                            return (candidate, cost);
                        }
                    }
                }
                break;
            }
            seen.insert(x, (a, b));
            match rem(x.x + seed, 3) {
                0 => {
                    x = add(x, G, &mut cost);
                    a = rem(a + 1, N);
                }
                1 => {
                    x = add(x, q, &mut cost);
                    b = rem(b + 1, N);
                }
                _ => {
                    x = add(x, x, &mut cost);
                    a = rem(2 * a, N);
                    b = rem(2 * b, N);
                }
            }
        }
    }
    panic!("rho failed for coordinate target {q:?}");
}

fn main() {
    let join_mode = match std::env::args().skip(1).collect::<Vec<_>>().as_slice() {
        [] => false,
        [mode] if mode == "--join" => true,
        _ => panic!("usage: aps_pkm_labeled_tower_control [--join]"),
    };
    assert_eq!(scale(N, G, &mut Cost::default()), O);
    assert_ne!(scale(N / 2, G, &mut Cost::default()), O);
    assert_ne!(scale(N / 5, G, &mut Cost::default()), O);
    if join_mode {
        println!("d,accepted,recovered,setup_add,search_add,verify_add,setup_mul,search_mul,setup_inv,search_inv,pair_candidates,rho_add,rho_mul,rho_inv,search_scalar_mods,rho_scalar_mods,coord_compares,setup_hash_ops,search_hash_ops,verify_mul,verify_inv");
    } else {
        println!("d,accepted,recovered,setup_add,search_add,verify_add,setup_mul,search_mul,setup_inv,search_inv,candidates,rho_add,rho_mul,rho_inv,search_scalar_mods,rho_scalar_mods");
    }
    let mut accepted = 0;
    let mut solved = 0;
    for control_d in 1..N {
        let q = scale(control_d, G, &mut Cost::default()); // control generation, not solver input
        let trial = if join_mode {
            attempt_join(q)
        } else {
            attempt(q)
        };
        let (rho_d, rho_cost) = rho(q);
        assert_eq!(rho_d, control_d);
        if trial.accepted {
            accepted += 1;
        }
        if let Some(got) = trial.recovered {
            assert_eq!(got, control_d);
            solved += 1;
        }
        let row = format!(
            "{control_d},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
            trial.accepted,
            trial.recovered.unwrap_or(-1),
            trial.setup.group_adds,
            trial.search.group_adds,
            trial.verify.group_adds,
            trial.setup.field_muls,
            trial.search.field_muls,
            trial.setup.field_invs,
            trial.search.field_invs,
            trial.search.candidates,
            rho_cost.group_adds,
            rho_cost.field_muls,
            rho_cost.field_invs,
            trial.search.scalar_mods,
            rho_cost.scalar_mods
        );
        if join_mode {
            println!(
                "{row},{},{},{},{},{}",
                trial.search.coord_compares,
                trial.setup.hash_ops,
                trial.search.hash_ops,
                trial.verify.field_muls,
                trial.verify.field_invs
            );
        } else {
            println!("{row}");
        }
    }
    eprintln!("accepted={accepted}/99 solved={solved}/99");
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tower_matches_velu_on_all_rational_points() {
        let mut cost = Cost::default();
        let kern = kernel(&mut cost);
        let mut finite_points = 0;
        for x in 0..P {
            for y in 0..P {
                if rem(y * y - x * x * x - x - 2, P) != 0 {
                    continue;
                }
                finite_points += 1;
                let point = Point { x, y, inf: false };
                if kern.contains(&point) {
                    continue;
                }
                let mut velu = x;
                for s in kern.iter().skip(1) {
                    velu += add(point, *s, &mut cost).x - s.x;
                }
                assert_eq!(tower_x(point, &mut cost), Some(rem(velu, P)));
                assert_eq!(rational_x(x, &mut cost), Some(rem(velu, P)));
            }
        }
        assert_eq!(finite_points + 1, N);
        assert_eq!(scale(N, G, &mut cost), O);
        assert_ne!(scale(N / 2, G, &mut cost), O);
        assert_ne!(scale(N / 5, G, &mut cost), O);
    }
    #[test]
    fn labeled_fixture_recovers_seventeen() {
        let q = scale(17, G, &mut Cost::default());
        assert_eq!(
            q,
            Point {
                x: 9,
                y: 29,
                inf: false
            }
        );
        let mut cost = Cost::default();
        let kern = kernel(&mut cost);
        let mut reps = [O; 4];
        let mut images = [0; 4];
        for (i, &(u, v)) in LABELS.iter().enumerate() {
            reps[i] = add(scale(u, G, &mut cost), scale(v, q, &mut cost), &mut cost);
            images[i] = tower_x(reps[i], &mut cost).unwrap();
        }
        assert_eq!(images, [100, 73, 0, 7]);
        let shifted = add(reps[3], kern[3], &mut cost);
        assert_eq!(
            shifted,
            Point {
                x: 26,
                y: 38,
                inf: false
            }
        );
        assert_eq!(add(reps[3], shifted, &mut cost), reps[2]);
        assert_eq!(rem(-63 * 41, N), 17); // 41 is 61^{-1} mod 100.
        let trial = attempt(q);
        assert_eq!(trial.recovered, Some(17));
        let joined = attempt_join(q);
        assert_eq!(joined.recovered, Some(17));
    }
    #[test]
    fn joined_search_matches_exhaustive_sweep() {
        for d in 1..N {
            let q = scale(d, G, &mut Cost::default());
            let plain = attempt(q);
            let joined = attempt_join(q);
            assert_eq!(joined.accepted, plain.accepted, "d={d}");
            assert_eq!(
                joined.recovered.is_some(),
                plain.recovered.is_some(),
                "d={d}"
            );
            if let Some(got) = joined.recovered {
                assert_eq!(got, d);
            }
        }
    }
}
