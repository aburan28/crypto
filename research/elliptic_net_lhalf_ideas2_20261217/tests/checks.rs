//! The checks behind `IDEAS.md`.
//!
//! `cargo test` runs them. `cargo test --test checks -- --ignored --nocapture`
//! prints the transcript that `transcript.txt` holds.

use elliptic_net_lhalf_gaussian::linear::Scheme;
use elliptic_net_lhalf_gaussian::rat::Rat;
use elliptic_net_lhalf_ideas2::digits::{self as d, Weights};
use elliptic_net_lhalf_ideas2::gap::{self, poisson_coset};
use elliptic_net_lhalf_ideas2::port::search::Params;
use elliptic_net_lhalf_ideas2::port::{build_chain, Curve, Pt, WeightOracle};
use elliptic_net_lhalf_ideas2::{weights, witness};

type Case = (&'static str, i64, usize, Vec<(i128, i128)>, usize, usize);

/// Name, `A`, `h`, weights at the least degree (the table of the assessment
/// of #8503), the largest level count checked for the partition of unity, and
/// for the top ball.
fn least_weight_cases() -> Vec<Case> {
    vec![
        ("A=2, h=1, c_0 = c_1 = 1", 2, 1, vec![(1, 1), (1, 1)], 6, 4),
        (
            "A=2, h=2, c_0 = c_2 = 1",
            2,
            2,
            vec![(1, 1), (0, 1), (1, 1)],
            3,
            3,
        ),
        (
            "A=4, h=1, support {0, 1, 2, 5}",
            4,
            1,
            vec![(1, 1), (1, 1), (1, 1), (0, 1), (0, 1), (1, 1)],
            4,
            3,
        ),
    ]
}

/// Targets for one `(A, h, m)`: a box around zero and the multiples of `B^m`.
fn targets(a: i64, h: usize, m: usize) -> Vec<Vec<i64>> {
    let b = a * a + 1;
    let bm = b.pow(m as u32);
    let (half, spread) = if h == 1 { (16, 4) } else { (10, 3) };
    let mut out = Vec::new();
    for t in -spread..=spread {
        for s in -half..=half {
            let y = t * bm + s;
            if h == 1 {
                out.push(vec![y]);
            } else {
                out.push(vec![y, -y + 1]);
            }
        }
    }
    out.retain(|y| y.iter().all(|&v| v.abs() < i64::MAX / 16));
    out
}

fn run_partition_of_unity() -> Vec<String> {
    let mut lines = Vec::new();
    for (name, a, h, c, m_max, _) in least_weight_cases() {
        let w = Weights::new(a, h, c);
        assert!(d::lemma_holds(&w), "{name}: Lemma 6.1 fails");
        let digits = d::ball(h, w.table());
        for m in 1..=m_max {
            let mut checked = 0usize;
            for y in targets(a, h, m) {
                let total = d::level_weight(&w, &y, m, &digits);
                assert_eq!(
                    total,
                    Rat::one(),
                    "{name}, m={m}, y={y:?}: total weight {total}"
                );
                assert!(d::representations(&w, &y, m, &digits) >= 1);
                checked += 1;
            }
            lines.push(format!(
                "{name}: m={m}, {checked} targets, every total weight exactly 1"
            ));
        }
    }
    lines
}

fn run_top_ball() -> Vec<String> {
    let mut lines = Vec::new();
    for (name, a, h, c, _, m_max) in least_weight_cases() {
        let w = Weights::new(a, h, c);
        let digits = d::ball(h, w.table());
        for m in 1..=m_max {
            let (mut n, mut tuples, mut largest, mut bound) = (0usize, 0usize, 0i64, 0i64);
            for y0 in targets(a, h, m) {
                let t = d::top_ball(&w, &y0, m, &digits);
                assert!(t.reps >= 1, "{name}, m={m}, y0={y0:?}: no representation");
                assert!(
                    t.top_bound_holds,
                    "{name}, m={m}, y0={y0:?}: the bound on the top variable fails"
                );
                assert!(
                    t.max_abs_y <= t.y_bound,
                    "{name}, m={m}, y0={y0:?}: |y|={} exceeds {}",
                    t.max_abs_y,
                    t.y_bound
                );
                assert!(
                    t.y0_kept,
                    "{name}, m={m}, y0={y0:?}: the ball drops the target"
                );
                n += 1;
                tuples += t.tuples;
                largest = largest.max(t.max_abs_y);
                bound = bound.max(t.y_bound);
            }
            lines.push(format!(
                "{name}: m={m}, {n} targets, {tuples} tuples in the balls, largest |y| {largest} <= {bound}"
            ));
        }
    }
    lines
}

fn run_characteristic_three() -> Vec<String> {
    let mut c = vec![(0, 1); 67];
    c[0] = (1, 1);
    c[2] = (-15, 1);
    c[66] = (1, 3);
    let w = Weights::new(2, 2, c);
    assert!(d::lemma_holds(&w));
    assert_eq!(w.denominator(), 3);
    let table = d::counts(2, 2, 66);
    assert_eq!((table[0][0], table[0][2], table[0][66]), (1, 0, 0));
    let mut cleared = vec![(0, 1); 67];
    for (j, r) in w.c.iter().enumerate() {
        assert_eq!((3 * r.n) % r.d, 0, "D_w = 3 must clear c_{j}");
        cleared[j] = (3 * r.n / r.d, 1);
    }
    let cleared = Weights::new(2, 2, cleared);
    assert_eq!(cleared.denominator(), 1);
    for (z, row) in table.iter().enumerate() {
        if z != 0 {
            assert_eq!((row[0], row[2], row[66]), (0, 1, 48));
        }
        let total: i64 = row
            .iter()
            .zip(&cleared.c)
            .map(|(n, c)| n * c.n as i64)
            .sum();
        assert_eq!(total, 3, "label {z}");
    }
    vec![
        "A=2, h=2, the paper's weights (1, -15, 1/3): Lemma 6.1 on all 25 labels; (a_0, a_2, a_66) is (1, 0, 0) at label 0 and (0, 1, 48) elsewhere".to_string(),
        "cleared by D_w = 3, the weights (3, -45, 1): every label totals 3 (the example at the end of Section 7)".to_string(),
    ]
}

const LADDER: [(i64, usize); 11] = [
    (2, 1),
    (2, 2),
    (4, 1),
    (4, 2),
    (6, 1),
    (6, 2),
    (8, 1),
    (10, 1),
    (12, 1),
    (14, 1),
    (16, 1),
];

fn run_weights() -> Vec<String> {
    let mut lines = Vec::new();
    for (a, h) in LADDER {
        let r = weights::integral_weights(a, h, 400);
        let least = r
            .least
            .as_ref()
            .unwrap_or_else(|| panic!("no weights up to H_d for A={a}, h={h}"));
        assert_eq!(least.len(), r.h_min + 1);
        if a <= 8 {
            assert!(
                d::lemma_holds(&Weights::new(a, h, least.clone())),
                "A={a}, h={h}: the sibling crate's weights fail Lemma 6.1 under an independent enumeration"
            );
        }
        let d_least = weights::denominator(least);
        let odd: Vec<String> = least
            .iter()
            .enumerate()
            .filter(|(_, (n, dd))| *n != 0 && (*dd != 1 || n.abs() != 1))
            .map(|(j, (n, dd))| format!("c_{j}={n}/{dd}"))
            .collect();
        let support: Vec<String> = least
            .iter()
            .enumerate()
            .filter(|(_, (n, _))| *n != 0)
            .map(|(j, (n, _))| format!("c_{j}={n}"))
            .collect();
        let at_paper = match &r.at_paper_degree {
            Some(w) => format!("D_w={}", weights::denominator(w)),
            None => "not solved (system too large for this check)".to_string(),
        };
        lines.push(format!(
            "A={a}, h={h}: B={}, H_min={}, H_d={}, {} weights at H_min, D_w={}, height {} bits; not signed units: {}; at H_d: {at_paper}",
            r.b,
            r.h_min,
            r.h_d,
            support.len(),
            d_least,
            r.height,
            if odd.is_empty() { "none".to_string() } else { odd.join(", ") }
        ));
    }
    lines
}

struct Instance {
    p: u64,
    coeffs: [u64; 5],
    base: (u64, u64),
    target: Option<(u64, u64)>,
    order: u64,
    log: i64,
}

/// The least `n >= 1` with `[n]P = O`, by repeated addition.
fn point_order(c: &Curve, pt: (u64, u64)) -> u64 {
    let mut cur: Pt = Some(pt);
    let mut n = 1u64;
    while cur.is_some() {
        cur = c.add(cur, Some(pt));
        n += 1;
        assert!(n <= 4 * (c.p + 1), "the order exceeds Hasse's bound");
    }
    n
}

/// Curves `y^2 = x^3 + x + b` over small prime fields. The first curve
/// over each prime that qualifies contributes its first two base points of odd order at least 23 (so that the sphere
/// branch is reached with `a = 2`, `B = 3`), each as a rank-1 instance and as
/// a rank-2 instance whose target is `[k]P` for the first `k >= r / 3` with
/// another abscissa.
fn instances(limit: usize) -> Vec<Instance> {
    let mut out = Vec::new();
    'outer: for p in [47u64, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101] {
        'curves: for b6 in 1..p {
            let Some(c) = Curve::new(p, [0, 0, 0, 1, b6]) else {
                continue;
            };
            let mut taken = 0usize;
            for pt in c.affine_points() {
                let r = point_order(&c, pt);
                if r < 23 || r & 1 == 0 {
                    continue;
                }
                taken += 1;
                out.push(Instance {
                    p,
                    coeffs: [0, 0, 0, 1, b6],
                    base: pt,
                    target: None,
                    order: r,
                    log: 0,
                });
                // The first `k` from `r / 3` upwards whose target has another abscissa.
                let k = (r / 3..r)
                    .find(|&k| c.mul(k as i64, Some(pt)).expect("[k]P is affine").0 != pt.0)
                    .expect("some multiple of P has another abscissa");
                out.push(Instance {
                    p,
                    coeffs: [0, 0, 0, 1, b6],
                    base: pt,
                    target: Some(c.mul(k as i64, Some(pt)).unwrap()),
                    order: r,
                    log: k as i64,
                });
                if taken == 2 {
                    break 'curves;
                }
            }
            if out.len() >= limit {
                break 'outer;
            }
        }
    }
    out
}

#[derive(Default)]
struct Sweep {
    cells: u64,
    isolating: u64,
    other: u64,
    probes_paper: u64,
    probes_weighted: u64,
    probes_paper_isolating: u64,
    probes_weighted_isolating: u64,
}

fn run_witness() -> (Sweep, Vec<String>) {
    let (a, b) = (2u64, 3u64);
    let j_star = Params::toy(a, b).j_star;
    let mut sweep = Sweep::default();
    let mut lines = Vec::new();
    let insts = instances(16);
    assert!(insts.len() >= 16);
    let fields: std::collections::BTreeSet<u64> = insts.iter().map(|i| i.p).collect();
    assert!(
        fields.len() >= 4,
        "the instances should span several fields"
    );
    let logs: std::collections::BTreeSet<i64> = insts
        .iter()
        .filter_map(|i| i.target.map(|_| i.log))
        .collect();
    assert!(
        logs.len() >= 3,
        "the targets should have several logarithms"
    );
    for inst in &insts {
        let c = Curve::new(inst.p, inst.coeffs).unwrap();
        let rank = usize::from(inst.target.is_some()) + 1;
        let mut bases = vec![inst.base];
        if let Some(q) = inst.target {
            bases.push(q);
        }
        let mut o = WeightOracle::new(&c, &bases, build_chain(inst.order, b, 1), rank);
        let (mut cells, mut isolating, mut other) = (0u64, 0u64, 0u64);
        for k in 0..=a as usize {
            for center in -9i64..=inst.order as i64 + 9 {
                for j in 0..=j_star {
                    sweep.cells += 1;
                    cells += 1;
                    let w = witness::weighted(&mut o, center, k, j, b);
                    let e = witness::extract(&mut o, center, k, j, b);
                    assert_eq!(w.value.sum != 0, e.value.is_some());
                    // The reimplementation agrees with the port's own functions.
                    assert_eq!(o.sphere_sum(center, k, j, b), w.value.sum);
                    assert_eq!(o.extract_witness(center, k, j, b), e.value);
                    if let Some((scalar, digits)) = &e.value {
                        assert_eq!(scalar.rem_euclid(inst.order as i64), inst.log);
                        if w.value.nonzero == 1 {
                            isolating += 1;
                            assert_eq!(
                                Some(digits.clone()),
                                witness::recover(&w.value, inst.p, b),
                                "center {center}, k {k}, j {j}"
                            );
                            sweep.probes_paper_isolating += e.probes;
                            sweep.probes_weighted_isolating += w.probes;
                        } else {
                            other += 1;
                        }
                        sweep.probes_paper += e.probes;
                        sweep.probes_weighted += w.probes;
                    }
                }
            }
        }
        sweep.isolating += isolating;
        sweep.other += other;
        let what = match inst.target {
            Some(q) => format!("rank 2, Q = [{}]P = ({}, {})", inst.log, q.0, q.1),
            None => "rank 1 (order search)".to_string(),
        };
        lines.push(format!(
            "F_{}: y^2 = x^3 + x + {}, P = ({}, {}), order {}: {what}; {cells} cells, {isolating} isolating hits, {other} other hits",
            inst.p, inst.coeffs[4], inst.base.0, inst.base.1, inst.order
        ));
    }
    assert!(sweep.isolating > 0);
    assert!(sweep.probes_weighted_isolating <= sweep.probes_paper_isolating);
    (sweep, lines)
}

fn run_recovery_bound() -> Vec<String> {
    let mut lines = Vec::new();
    for n in [16u64, 20, 24, 32, 48, 64, 96, 128] {
        let p = Params::from_n(n);
        let j_star = p.j_star;
        let r = (j_star as f64).sqrt().floor() as i64;
        let paper = p.a * (2 * r as u64 + 1);
        lines.push(format!(
            "n={n}: a={}, B={}, J_*={}: subsum recovery at most {} further queries; weighted sums {} (ratio {})",
            p.a,
            p.b,
            j_star,
            paper,
            p.a,
            paper / p.a
        ));
        assert!(paper > p.a);
    }
    lines
}

fn run_gap() -> Vec<String> {
    let mut lines = Vec::new();
    for depth in [0usize, 4, 8, 12] {
        let parts = poisson_coset(depth).unwrap();
        for scheme in [Scheme::Zhang2026, Scheme::Kiltz2026] {
            let g = gap::gap(&parts, depth, 20, scheme, 6).unwrap();
            assert!(g.log2_gap_r >= 0.0, "the paper's bound fails: gap R < 1");
            assert_eq!(g.minimizers, 1, "the coset has one minimizer on the box");
            assert!(
                g.tail_paper_log2 <= g.threshold_log2,
                "{:?}, depth {depth}: the paper's own start omits more than it allows",
                g.scheme
            );
            assert!(
                (g.tail_gap_wide_log2 - g.tail_gap_log2).abs() <= 1e-6,
                "the box is too small at depth {depth}"
            );
            assert!(
                g.tail_gap_log2 <= g.threshold_log2,
                "{:?}, depth {depth}: the start at J' omits more than allowed",
                g.scheme
            );
            lines.push(format!(
                "{:?}, depth {depth}: log2 B={:.1}; R=2^{:.1}, u={}, v={}, J={}, p0={}; the least excess over the minimum is 2^{:.2}, which is 2^{:.2} times 1/R; J'={} and p0'={}; log2 of the omitted mass: {} at the paper's J, {} at J', at most {} allowed",
                g.scheme,
                g.log2_b,
                g.log2_r,
                g.u,
                g.v,
                g.j,
                g.p0,
                g.log2_gap,
                g.log2_gap_r,
                g.j_gap,
                g.p0_gap,
                g.tail_paper_log2.round(),
                g.tail_gap_log2.round(),
                g.threshold_log2.round()
            ));
        }
    }
    lines
}

#[test]
fn redundant_digits_are_a_partition_of_unity_across_levels() {
    let _ = run_partition_of_unity();
}

#[test]
fn the_top_ball_keeps_every_representation_and_bounds_every_tuple() {
    let _ = run_top_ball();
}

#[test]
fn characteristic_three_cleared_weights_total_three() {
    let _ = run_characteristic_three();
}

#[test]
fn least_degree_weights_are_integral_on_the_small_ladder() {
    let _ = run_weights();
}

#[test]
fn weighted_sums_recover_the_witness_with_fewer_gate_evaluations() {
    let _ = run_witness();
}

#[test]
fn the_subsum_bound_grows_like_the_radix() {
    let _ = run_recovery_bound();
}

#[test]
fn the_least_excess_never_falls_below_the_denominator_bound() {
    let _ = run_gap();
}

/// The transcript. Not a test: it prints what the tests above checked.
#[test]
#[ignore = "prints the transcript; run with --ignored --nocapture"]
fn ledger() {
    println!("== 1. Redundant digits are a partition of unity across levels (Section 6.3)");
    for l in run_partition_of_unity() {
        println!("{l}");
    }
    println!("== 2. One common ball at the top (Section 6.3)");
    for l in run_top_ball() {
        println!("{l}");
    }
    println!("== 3. The paper's weights in characteristic three (Example 6.2, and the example of Section 7)");
    for l in run_characteristic_three() {
        println!("{l}");
    }
    println!("== 4. Least-degree common weights: denominators (Lemma 6.1, Section 7)");
    for l in run_weights() {
        println!("{l}");
    }
    println!("== 5. Digit recovery: the paper's subsums against weighted sums (Section 4.2)");
    let (s, lines) = run_witness();
    for l in lines {
        println!("{l}");
    }
    println!(
        "over {} cells: {} isolating hits, {} other hits; gate evaluations on the isolating spheres: subsums {}, weighted sums {}; per hit {:.2} against {:.2} ({:.2}x)",
        s.cells,
        s.isolating,
        s.other,
        s.probes_paper_isolating,
        s.probes_weighted_isolating,
        s.probes_weighted_isolating as f64 / s.isolating as f64,
        s.probes_paper_isolating as f64 / s.isolating as f64,
        s.probes_paper_isolating as f64 / s.probes_weighted_isolating as f64
    );
    println!("-- worst case at the paper's parameters (4.1)");
    for l in run_recovery_bound() {
        println!("{l}");
    }
    println!("== 6. Appendix A: the least excess over the minimum against 1/R");
    for l in run_gap() {
        println!("{l}");
    }
}
