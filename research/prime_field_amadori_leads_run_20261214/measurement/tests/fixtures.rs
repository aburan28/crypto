//! Regression tests for the frozen L2/L4 toy-parity matrices.
//!
//! The fixtures in `fixtures/` freeze the recorded inputs and parity results
//! of the run (PR #8328). These tests re-derive every quantity with this
//! crate's independent arithmetic: if a future instrument change or a record
//! edit breaks parity, the frozen matrices no longer match the independent
//! oracle and the tests fail.

use std::collections::BTreeSet;

use amo_measurement::curve::{label_sums, signed_points_is_o, Pt};
use amo_measurement::fp::Fp;

fn fixture_path(name: &str) -> std::path::PathBuf {
    let mut p = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    p.push("fixtures");
    p.push(name);
    p
}

fn load(name: &str) -> serde_json::Value {
    let t = std::fs::read_to_string(fixture_path(name))
        .unwrap_or_else(|e| panic!("read fixture {}: {e}", fixture_path(name).display()));
    serde_json::from_str(&t).unwrap_or_else(|e| panic!("parse fixture {name}: {e}"))
}

fn u64_at(v: &serde_json::Value, key: &str) -> u64 {
    v.get(key).and_then(|n| n.as_u64()).unwrap_or_else(|| panic!("{key} missing"))
}

struct Ctx {
    f: Fp,
    a: u64,
    r: u64,
    g: Pt,
    q: Pt,
}

fn ctx_of(fx: &serde_json::Value) -> Ctx {
    let p = u64_at(fx, "p");
    let f = Fp::new(p);
    let g = fx.get("G").unwrap().as_array().unwrap();
    let q = fx.get("Q").unwrap().as_array().unwrap();
    Ctx {
        f,
        a: u64_at(fx, "a"),
        r: u64_at(fx, "r"),
        g: Pt(Some((g[0].as_u64().unwrap(), g[1].as_u64().unwrap()))),
        q: Pt(Some((q[0].as_u64().unwrap(), q[1].as_u64().unwrap()))),
    }
}

fn parts_points(parts: &serde_json::Value) -> Vec<(u64, u64, u64, u64)> {
    let mut out = Vec::new();
    for part in parts.as_array().unwrap() {
        for e in part.as_array().unwrap() {
            let a = e.as_array().unwrap();
            out.push((
                a[0].as_u64().unwrap(),
                a[1].as_u64().unwrap(),
                a[2].as_u64().unwrap(),
                a[3].as_u64().unwrap(),
            ));
        }
    }
    out
}

/// The points of one part: `[[x,y,u,v], ...]`.
fn one_part_points(part: &serde_json::Value) -> Vec<(u64, u64, u64, u64)> {
    part.as_array()
        .unwrap()
        .iter()
        .map(|e| {
            let a = e.as_array().unwrap();
            (
                a[0].as_u64().unwrap(),
                a[1].as_u64().unwrap(),
                a[2].as_u64().unwrap(),
                a[3].as_u64().unwrap(),
            )
        })
        .collect()
}

/// Every recorded point must equal `[u]G + [v]Q`.
fn assert_points_consistent(ctx: &Ctx, pts: &[(u64, u64, u64, u64)]) {
    for &(x, y, u, v) in pts {
        let ru = ctx.g.scalar(u, &ctx.f, ctx.a);
        let rv = ctx.q.scalar(v, &ctx.f, ctx.a);
        let p = ru.add(&rv, &ctx.f, ctx.a);
        assert_eq!(p.xy(), Some((x, y)), "recorded point ({x},{y}) != [u]G+[v]Q");
    }
}

/// The protocol's exhaustive oracle: every 4-subset of the 16 points, every
/// sign pattern with the first sign fixed. Returns (zero-sum pairs, distinct
/// subsets, B=0 pairs, informative pairs).
fn exhaustive_oracle(ctx: &Ctx, pts: &[(u64, u64, u64, u64)]) -> (usize, usize, usize, usize) {
    let n = pts.len();
    let ps: Vec<Pt> = pts.iter().map(|(x, y, ..)| Pt(Some((*x, *y)))).collect();
    let mut pairs = 0;
    let mut subsets: BTreeSet<[usize; 4]> = BTreeSet::new();
    let mut bzero = 0;
    let mut inf = 0;
    for s in 0..n {
        for t in s + 1..n {
            for u in t + 1..n {
                for v in u + 1..n {
                    let idx = [s, t, u, v];
                    let labels: Vec<(u64, u64)> =
                        idx.iter().map(|&i| (pts[i].2, pts[i].3)).collect();
                    for e2 in [1i64, -1] {
                        for e3 in [1i64, -1] {
                            for e4 in [1i64, -1] {
                                let signs = [1, e2, e3, e4];
                                let sel = [ps[s], ps[t], ps[u], ps[v]];
                                if !signed_points_is_o(&signs, &sel, &ctx.f, ctx.a) {
                                    continue;
                                }
                                pairs += 1;
                                subsets.insert(idx);
                                let (_, b) = label_sums(&signs, &labels, ctx.r);
                                if b == 0 {
                                    bzero += 1;
                                } else {
                                    inf += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    (pairs, subsets.len(), bzero, inf)
}

/// Independent cross-part oracle: one point per part (recorded part order),
/// sorted abscissa set, any sign pattern with the first sign fixed.
fn cross_part_oracle(
    ctx: &Ctx,
    part_points: &[Vec<(u64, u64, u64, u64)>],
) -> BTreeSet<Vec<u64>> {
    let mut mine: BTreeSet<Vec<u64>> = BTreeSet::new();
    for i0 in 0..4 {
        for i1 in 0..4 {
            for i2 in 0..4 {
                for i3 in 0..4 {
                    let sel = [
                        Pt(Some((part_points[0][i0].0, part_points[0][i0].1))),
                        Pt(Some((part_points[1][i1].0, part_points[1][i1].1))),
                        Pt(Some((part_points[2][i2].0, part_points[2][i2].1))),
                        Pt(Some((part_points[3][i3].0, part_points[3][i3].1))),
                    ];
                    let any = [1i64, -1]
                        .iter()
                        .flat_map(|&e2| [-1i64, 1].map(move |e3| (e2, e3)))
                        .flat_map(|(e2, e3)| [-1i64, 1].map(move |e4| (e2, e3, e4)))
                        .any(|(e2, e3, e4)| signed_points_is_o(&[1, e2, e3, e4], &sel, &ctx.f, ctx.a));
                    if any {
                        let mut xvec: Vec<u64> = sel.iter().map(|p| p.xy().unwrap().0).collect();
                        xvec.sort_unstable();
                        mine.insert(xvec);
                    }
                }
            }
        }
    }
    mine
}

fn sorted_xset(sets: &serde_json::Value) -> BTreeSet<Vec<u64>> {
    sets.as_array()
        .unwrap()
        .iter()
        .map(|s| {
            let mut v: Vec<u64> = s.as_array().unwrap().iter().map(|x| x.as_u64().unwrap()).collect();
            v.sort_unstable();
            v
        })
        .collect()
}

#[test]
fn l2_toy_parity_matrix_regression() {
    let f = load("L2-toy-parity.json");
    let cells = f.get("cells").unwrap().as_array().unwrap();
    assert_eq!(cells.len(), 9, "the frozen matrix has 9 cells");
    for (ci, cell) in cells.iter().enumerate() {
        let ctx = ctx_of(cell.get("fixture").unwrap());
        let pts = parts_points(cell.get("parts").unwrap());
        assert_points_consistent(&ctx, &pts);
        let (pairs, _distinct, bzero, inf) = exhaustive_oracle(&ctx, &pts);
        let oracle = cell.get("oracle").unwrap();
        let rec = u64_at(oracle, "zero_sum_subsets") as usize;
        assert_eq!(
            pairs, rec,
            "cell {ci}: independent oracle zero-sum pairs {pairs} != recorded {rec}"
        );
        assert_eq!(
            bzero,
            u64_at(oracle, "B_zero") as usize,
            "cell {ci}: B_zero mismatch"
        );
        assert_eq!(
            inf,
            u64_at(oracle, "informative") as usize,
            "cell {ci}: informative mismatch"
        );
        assert_eq!(u64_at(oracle, "subsets_checked"), 1820, "cell {ci}");
        // native arms: recorded cross-part sets == independent oracle
        let part_points: Vec<Vec<(u64, u64, u64, u64)>> = cell
            .get("parts")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .map(one_part_points)
            .collect();
        let mine = cross_part_oracle(&ctx, &part_points);
        assert_eq!(
            sorted_xset(cell.get("native_split4_coordinate_sets").unwrap()),
            mine,
            "cell {ci}: Split4 sets != independent cross-part oracle"
        );
        assert_eq!(
            sorted_xset(cell.get("native_expanded4_coordinate_sets").unwrap()),
            mine,
            "cell {ci}: Expanded4 sets != independent cross-part oracle"
        );
    }
}

#[test]
fn l4_toy_parity_matrix_regression() {
    let f = load("L4-toy-parity.json");
    let cells = f.get("cells").unwrap().as_array().unwrap();
    assert_eq!(cells.len(), 9, "the frozen matrix has 9 cells");
    for (ci, cell) in cells.iter().enumerate() {
        let ctx = ctx_of(cell.get("fixture").unwrap());
        let pts = parts_points(cell.get("parts").unwrap());
        assert_points_consistent(&ctx, &pts);

        // recorded zero-sum tuples: signed sum = O (duplicate abscissae are
        // resolved against the recorded points)
        let xmap: std::collections::BTreeMap<u64, Vec<usize>> = pts
            .iter()
            .enumerate()
            .fold(std::collections::BTreeMap::new(), |mut acc, (i, p)| {
                acc.entry(p.0).or_insert_with(Vec::new).push(i);
                acc
            });
        for t in cell.get("zero_sum_tuples").unwrap().as_array().unwrap() {
            let signs: Vec<i64> = t
                .get("signs")
                .unwrap()
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_i64().unwrap())
                .collect();
            let xs: Vec<u64> = t
                .get("x")
                .unwrap()
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_u64().unwrap())
                .collect();
            let found = solve_zero_sum(&ctx, &pts, &xmap, &xs, &signs, 0, Pt::o());
            assert!(found, "cell {ci}: recorded zero-sum tuple {t} does not verify");
        }

        // informative tuples: zero-sum + [d]G = Q
        for inf in cell.get("informative").unwrap().as_array().unwrap() {
            let signs: Vec<i64> = inf
                .get("signs")
                .unwrap()
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_i64().unwrap())
                .collect();
            let xs: Vec<u64> = inf
                .get("x")
                .unwrap()
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_u64().unwrap())
                .collect();
            let found = solve_zero_sum(&ctx, &pts, &xmap, &xs, &signs, 0, Pt::o());
            assert!(found, "cell {ci}: informative tuple {inf} does not verify");
            let d = u64_at(inf, "d");
            assert_eq!(
                ctx.g.scalar(d, &ctx.f, ctx.a).xy(),
                ctx.q.xy(),
                "cell {ci}: [{d}]G != Q"
            );
        }

        // oracle counts
        let oracle = cell.get("oracle").unwrap();
        assert_eq!(
            cell.get("zero_sum_tuples").unwrap().as_array().unwrap().len(),
            u64_at(oracle, "zero_sum_tuples") as usize,
            "cell {ci}: zero_sum_tuples count"
        );

        // native arms == independent cross-part oracle
        let part_points: Vec<Vec<(u64, u64, u64, u64)>> = cell
            .get("parts")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .map(one_part_points)
            .collect();
        let mine = cross_part_oracle(&ctx, &part_points);
        assert_eq!(
            sorted_xset(cell.get("native_split4_coordinate_sets").unwrap()),
            mine,
            "cell {ci}: Split4 sets != independent cross-part oracle"
        );
        assert_eq!(
            sorted_xset(cell.get("native_expanded4_coordinate_sets").unwrap()),
            mine,
            "cell {ci}: Expanded4 sets != independent cross-part oracle"
        );
    }
}

/// Try every point assignment for the recorded abscissae (duplicate abscissae
/// may map to several recorded points) and check the signed sum.
fn solve_zero_sum(
    ctx: &Ctx,
    pts: &[(u64, u64, u64, u64)],
    xmap: &std::collections::BTreeMap<u64, Vec<usize>>,
    xs: &[u64],
    signs: &[i64],
    idx: usize,
    acc: Pt,
) -> bool {
    if idx == xs.len() {
        return acc.is_o();
    }
    xmap[&xs[idx]]
        .iter()
        .any(|&pi| {
            let pt = Pt(Some((pts[pi].0, pts[pi].1)));
            let pt = if signs[idx] > 0 { pt } else { pt.neg(&ctx.f) };
            let next = acc.add(&pt, &ctx.f, ctx.a);
            solve_zero_sum(ctx, pts, xmap, xs, signs, idx + 1, next)
        })
}