//! Learnability control for the variable to guess (research/learned_guess_control_20261214).
//!
//! On the m = 4, (n, ℓ) = (11, 5) chained S₃ decomposition systems, measure
//! the solver's cost after one guess, for a fixed pool of candidates:
//!
//! - twelve single variables `v<K>` (`x_K := b`, both `b`), and
//! - the hand-made linear form `S` (`x₉ := x₄ + b`, a coordinate of the pair
//!   sum `x₁ + x₂`, the laboratory's rule), and
//! - `none` (no guess).
//!
//! The cost of a (draw, candidate) is the sum over its branches of the word
//! operations the degree-3 MutantXL closure charges until it refutes or
//! saturates.  The solver calls are the same
//! [`crypto_lib::cryptanalysis::koblitz_bench::closure_refutation_scan`] that
//! `examples/dreg_linear_guess` makes, with the same specialisation and the
//! same exactness check.
//!
//! ```sh
//! cargo run --release --example dreg_guess_learn -- measure \
//!     --file research/dreg_closure_driver_20261016/draws/m4-11-5.jsonl --draw 8
//! cargo run --release --example dreg_guess_learn -- score --table rows.jsonl \
//!     --heldout 143,200,201 --shuffle-seed 0x1234
//! ```
//!
//! `score` fits a ridge linear model of `ln(cost)` on structural features of
//! the candidate variable (least squares, Gaussian elimination), picks the
//! predicted-cheapest single variable on each held-out draw, and compares the
//! measured held-out costs of the arms (learned, hand-made `S`, raw top
//! coordinate `v4`, random = exact mean over the twelve candidates, oracle).
//! It also runs the planted-rule positive control and the label-shuffled
//! null control.  No Python, no external learner.

use crypto_lib::binary_ecc::F2mElement;
use crypto_lib::cryptanalysis::koblitz_bench::closure_refutation_scan;
use crypto_lib::cryptanalysis::koblitz_groebner::{build_decomposition_system, FieldStructure};
use crypto_lib::cryptanalysis::koblitz_index_calculus::find_irreducible_sparse;
use crypto_lib::cryptanalysis::pq_groebner_f2::{bit, F2BoolMono, F2BoolPoly, Mask};
use num_bigint::BigUint;
use serde_json::Value;

/// The candidate pool, fixed by the protocol before any run.  Block layout of
/// the m = 4, ℓ = 5 system with `n = 11`: `x₁` = 0..4, `x₂` = 5..9,
/// `x₃` = 10..14, `x₄` = 15..19, `e₁` = 20..30, `e₂` = 31..41.
const POOL: [u32; 12] = [4, 2, 0, 9, 14, 19, 20, 25, 30, 31, 36, 41];
/// The hand-made form: `x₉ := x₄ + b` (coordinate 4 of `x₁ + x₂`).
const HAND_SUM: (u32, u32) = (9, 4);
/// The raw top coordinate of `x₁` (the laboratory's "raw" arm).
const RAW_TOP: u32 = 4;
/// Blocks of the system: (first variable, length).
const BLOCKS: [(u32, u32); 6] = [(0, 5), (5, 5), (10, 5), (15, 5), (20, 11), (31, 11)];

type Sum = (u32, Vec<u32>, bool);

/// Copy of `dreg_linear_guess::specialise`.
fn specialise(p: &F2BoolPoly, sums: &[Sum], fixes: &[(u32, bool)]) -> F2BoolPoly {
    let mut masks: Vec<Mask> = p.terms.iter().map(|t| t.mask).collect();
    for (j, sources, c) in sums {
        let (j, c) = (*j, *c);
        let mut next = Vec::with_capacity(masks.len() * (sources.len() + 1));
        for m in masks {
            if m & bit(j) == 0 {
                next.push(m);
            } else {
                let rest = m & !bit(j);
                next.extend(sources.iter().map(|&i| rest | bit(i)));
                if c {
                    next.push(rest);
                }
            }
        }
        masks = next;
    }
    let mut kept = Vec::with_capacity(masks.len());
    'term: for mut m in masks {
        for &(v, b) in fixes {
            if m & bit(v) != 0 {
                if !b {
                    continue 'term;
                }
                m &= !bit(v);
            }
        }
        kept.push(F2BoolMono::from_mask(m));
    }
    F2BoolPoly::from_monos(kept, p.n_vars)
}

/// Copy of `dreg_linear_guess::guessed_point` (fixed-state SplitMix64).
fn guessed_point(state: &mut u64, n_vars: usize, sums: &[Sum], fixes: &[(u32, bool)]) -> Mask {
    let mut point: Mask = 0;
    for k in 0..n_vars as u32 {
        *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        if z & 1 == 1 {
            point |= bit(k);
        }
    }
    for &(v, b) in fixes {
        point = (point & !bit(v)) | if b { bit(v) } else { 0 };
    }
    for (j, sources, c) in sums {
        let value = sources
            .iter()
            .fold(*c, |acc, &i| acc ^ (point & bit(i) != 0));
        point = (point & !bit(*j)) | if value { bit(*j) } else { 0 };
    }
    point
}

/// Structural features of variable `v` in the unspecialised system.  All are
/// computed from the equations alone, before any solve.
fn features(eqs: &[F2BoolPoly], v: u32) -> Vec<f64> {
    let n_eqs = eqs.len() as f64;
    let mut terms = 0usize;
    let mut containing = 0usize;
    let mut quadratic = 0usize;
    let mut cubic = 0usize;
    let mut max_deg = 0usize;
    let mut eqs_with = 0usize;
    let mut partners: Mask = 0;
    for p in eqs {
        let mut here = false;
        for t in &p.terms {
            terms += 1;
            if t.mask & bit(v) != 0 {
                here = true;
                containing += 1;
                let d = t.mask.count_ones() as usize;
                max_deg = max_deg.max(d);
                match d {
                    2 => quadratic += 1,
                    3 => cubic += 1,
                    _ => {}
                }
                partners |= t.mask & !bit(v);
            }
        }
        if here {
            eqs_with += 1;
        }
    }
    let c = containing as f64;
    let (block, len) = BLOCKS
        .iter()
        .find(|(s, l)| v >= *s && v < s + l)
        .map(|(s, l)| (*s as usize, *l as usize))
        .expect("variable in a block");
    let block_id = BLOCKS.iter().position(|(s, _)| *s as usize == block).unwrap() as f64;
    vec![
        eqs_with as f64 / n_eqs,
        c / terms as f64,
        quadratic as f64 / c,
        cubic as f64 / c,
        max_deg as f64,
        partners.count_ones() as f64 / 42.0,
        block_id / 3.0,
        (block + len - 1 - v as usize) as f64 / len as f64,
    ]
}

fn flag(args: &[String], name: &str) -> Option<String> {
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1))
        .cloned()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("measure") => measure(&args[1..]),
        Some("score") => score(&args[1..]),
        other => panic!("usage: dreg_guess_learn measure|score …, got {other:?}"),
    }
}

fn measure(args: &[String]) {
    let file = flag(args, "--file").expect("--file");
    let draw = flag(args, "--draw")
        .map(|s| s.parse::<u64>().expect("--draw K"))
        .expect("--draw K");
    let text = std::fs::read_to_string(&file).expect("draws file");
    let line = text
        .lines()
        .map(|l| serde_json::from_str::<Value>(l).expect("json"))
        .find(|v| v["draw"].as_u64() == Some(draw))
        .expect("draw in file");
    assert_eq!(line["outcome"]["kind"], "at_least", "draw {draw} is not unsatisfiable");
    let m = line["m"].as_u64().expect("m") as usize;
    let n = line["n"].as_u64().expect("n") as u32;
    let ell = line["ell"].as_u64().expect("ell") as usize;
    assert!(
        m == 4 && n == 11 && ell == 5,
        "the pool is defined for m = 4, (11, 5)"
    );
    let irr = find_irreducible_sparse(n).expect("field");
    let st = FieldStructure::new(n, &irr);
    let b = F2mElement::one(n);
    let basis: Vec<F2mElement> = line["v_basis"]
        .as_array()
        .expect("v_basis")
        .iter()
        .map(|w| F2mElement::from_biguint(&BigUint::from(w.as_u64().unwrap()), n))
        .collect();
    let x_r = F2mElement::from_biguint(&BigUint::from(line["x_r"].as_u64().unwrap()), n);
    let sys = build_decomposition_system(&basis, &x_r, &b, m, &st).expect("system");
    assert_eq!(sys.n_vars, 42, "rebuilt shape");
    let (mut stdout, mut out) = (String::new(), String::new());
    for v in POOL {
        let f = features(&sys.equations, v);
        out.push_str(&format!(
            r#"{{"draw":{draw},"features_of":"v{v}","f":[{}]}}"#,
            f.iter().map(|x| format!("{x:.6}")).collect::<Vec<_>>().join(",")
        ));
        out.push('\n');
    }
    // `none`: the unguessed system.
    {
        let step = closure_refutation_scan(&sys.equations, sys.n_vars, 3, 3)
            .into_iter()
            .next()
            .expect("degree 3");
        assert!(step.saturated, "no guess: degree 3 not saturated");
        out.push_str(&format!(
            r#"{{"draw":{draw},"cand":"none","branch":null,"refuted":{},"saturated":true,"columns":{},"closure_rank":{},"word_ops":{},"products":{},"secs":{:.3},"identity_check":null}}"#,
            step.closure_refuted, step.columns, step.closure_rank, step.closure_word_ops, step.closure_products, step.secs
        ));
        out.push('\n');
    }
    // Every candidate, both branches.
    let mut cases: Vec<(String, Vec<Sum>, Vec<(u32, bool)>, u8)> = Vec::new();
    for &v in &POOL {
        for br in 0..2 {
            cases.push((format!("v{v}"), vec![], vec![(v, br == 1)], br));
        }
    }
    for br in 0..2 {
        cases.push((
            "S".to_string(),
            vec![(HAND_SUM.0, vec![HAND_SUM.1], br == 1)],
            vec![],
            br,
        ));
    }
    for (name, sums, fixes, branch) in cases {
        let equations: Vec<F2BoolPoly> = sys
            .equations
            .iter()
            .map(|p| specialise(p, &sums, &fixes))
            .filter(|p| !p.terms.is_empty())
            .collect();
        let mut state = 0x5eed_u64 ^ draw;
        let identity = (0..4096).all(|_| {
            let z = guessed_point(&mut state, sys.n_vars, &sums, &fixes);
            sys.equations
                .iter()
                .zip(&equations)
                .all(|(o, s)| o.eval(z) == s.eval(z))
        });
        assert!(identity, "specialisation of {name} is not exact");
        let step = closure_refutation_scan(&equations, sys.n_vars, 3, 3)
            .into_iter()
            .next()
            .expect("degree 3");
        assert!(
            step.saturated || step.closure_refuted,
            "{name}: degree 3 neither refuted nor saturated"
        );

        out.push_str(&format!(
            r#"{{"draw":{draw},"cand":"{name}","branch":{branch},"refuted":{},"saturated":{},"columns":{},"closure_rank":{},"word_ops":{},"products":{},"secs":{:.3},"identity_check":{identity}}}"#,
            step.closure_refuted,
            step.saturated,
            step.columns,
            step.closure_rank,
            step.closure_word_ops,
            step.closure_products,
            step.secs
        ));
        out.push('\n');
    }
    stdout.push_str(&out);
    print!("{stdout}");
}

fn splitmix(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Solve `A x = b` by Gaussian elimination with partial pivoting.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for col in 0..n {
        let pivot = (col..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs())).unwrap();
        a.swap(col, pivot);
        b.swap(col, pivot);
        let p = a[col][col];
        assert!(p.abs() > 1e-12, "singular normal matrix");
        for r in col + 1..n {
            let f = a[r][col] / p;
            if f == 0.0 {
                continue;
            }
            for c in col..n {
                a[r][c] -= f * a[col][c];
            }
            b[r] -= f * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for c in r + 1..n {
            s -= a[r][c] * x[c];
        }
        x[r] = s / a[r][r];
    }
    x
}

struct Row {
    draw: u64,
    cand: String,
    cost: u128,
}

fn read_table(path: &str) -> (Vec<Row>, Vec<(u64, u32, Vec<f64>)>) {
    let mut rows = Vec::new();
    let mut feats = Vec::new();
    for line in std::fs::read_to_string(path).expect("table").lines() {
        let v: serde_json::Value = serde_json::from_str(line).expect("json");
        if v.get("features_of").is_some() {
            let var = v["features_of"].as_str().unwrap()[1..].parse().unwrap();
            feats.push((v["draw"].as_u64().unwrap(), var, vec_from(&v["f"])));
        } else if let Some(c) = v["cand"].as_str() {
            rows.push(Row { draw: v["draw"].as_u64().unwrap(), cand: c.to_string(), cost: v["word_ops"].as_u64().unwrap() as u128 });
        }
    }
    (rows, feats)
}

fn vec_from(a: &Value) -> Vec<f64> {
    a.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
}

/// Ridge least squares of `y` on `[1, standardised x]`.
fn fit(xs: &[Vec<f64>], ys: &[f64], lambda: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let d = xs[0].len();
    let n = xs.len() as f64;
    let mean = (0..d).map(|j| xs.iter().map(|x| x[j]).sum::<f64>() / n).collect::<Vec<_>>();
    let sd = (0..d)
        .map(|j| {
            let s = xs.iter().map(|x| (x[j] - mean[j]).powi(2)).sum::<f64>() / n;
            s.sqrt().max(1e-9)
        })
        .collect::<Vec<_>>();
    let z: Vec<Vec<f64>> = xs
        .iter()
        .map(|x| {
            let mut r = vec![1.0];
            r.extend((0..d).map(|j| (x[j] - mean[j]) / sd[j]));
            r
        })
        .collect();
    let k = d + 1;
    let mut a = vec![vec![0.0; k]; k];
    let mut b = vec![0.0; k];
    for (r, y) in z.iter().zip(ys) {
        for i in 0..k {
            b[i] += r[i] * y;
            for j in 0..k {
                a[i][j] += r[i] * r[j];
            }
        }
    }
    for i in 1..k {
        a[i][i] += lambda * n;
    }
    let w = solve(a, b);
    (w, mean, sd)
}

fn predict(m: &(Vec<f64>, Vec<f64>, Vec<f64>), x: &[f64]) -> f64 {
    let (w, mean, sd) = m;
    let mut s = w[0];
    for j in 0..x.len() {
        s += w[j + 1] * (x[j] - mean[j]) / sd[j];
    }
    s
}

/// One-sided exact sign test: `P(Bin(n, 1/2) >= k)`.
fn sign_p(k: usize, n: usize) -> f64 {
    if n == 0 {
        return 1.0;
    }
    (k..=n).map(|i| binom(n, i)).sum::<f64>() / 2f64.powi(n as i32)
}

fn binom(n: usize, k: usize) -> f64 {
    (1..=k.min(n - k)).fold(1.0, |acc, i| acc * (n - k + i) as f64 / i as f64)
}

fn score(args: &[String]) {
    let table = flag(args, "--table").expect("--table");
    let heldout: Vec<u64> = flag(args, "--heldout")
        .expect("--heldout k,k,…")
        .split(',')
        .map(|s| s.parse().expect("draw index"))
        .collect();
    let shuffle_seed: u64 = u64::from_str_radix(
        flag(args, "--shuffle-seed").expect("--shuffle-seed").trim_start_matches("0x"),
        16,
    )
    .expect("hex");
    let (rows, feats) = read_table(&table);
    let draws: Vec<u64> = rows
        .iter()
        .map(|r| r.draw)
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    let train: Vec<u64> = draws.iter().copied().filter(|d| !heldout.contains(d)).collect();
    assert_eq!(train.len() + heldout.len(), draws.len(), "held-out draws must be in the table");
    let pool: Vec<String> = POOL.iter().map(|v| format!("v{v}")).collect();
    let cost = |d: u64, c: &str| -> u128 {
        let mine: Vec<&Row> = rows.iter().filter(|r| r.draw == d && r.cand == c).collect();
        assert_eq!(mine.len(), if c == "none" { 1 } else { 2 }, "draw {d} {c}: branches");
        mine.iter().map(|r| r.cost).sum()
    };
    let feature = |d: u64, c: &str| -> Vec<f64> {
        let var = c[1..].parse::<u32>().expect("vK");
        feats
            .iter()
            .find(|(fd, fv, _)| *fd == d && *fv == var)
            .expect("features")
            .2
            .clone()
    };
    // Optional per-(draw, candidate) target override: the planted control.
    let target = |d: u64, c: &str, plant: bool| -> f64 {
        let mut cst = cost(d, c);
        if plant && c == "v4" {
            cst /= 2;
        }
        (cst as f64).ln()
    };
    let fit_on = |plant: bool, shuffle: Option<u64>| -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for &d in &train {
            let mut y: Vec<f64> = pool.iter().map(|c| target(d, c, plant)).collect();
            if let Some(seed) = shuffle {
                // Fisher-Yates inside the draw, seeded by (seed, draw).
                let mut state = seed ^ d.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                for i in (1..y.len()).rev() {
                    let j = (splitmix(&mut state) % (i as u64 + 1)) as usize;
                    y.swap(i, j);
                }
            }
            for (c, y) in pool.iter().zip(y) {
                xs.push(feature(d, c));
                ys.push(y);
            }
        }
        fit(&xs, &ys, 1e-6)
    };
    let pick = |m: &(Vec<f64>, Vec<f64>, Vec<f64>), d: u64| -> String {
        pool.iter()
            .min_by(|a, b| {
                predict(m, &feature(d, a))
                    .total_cmp(&predict(m, &feature(d, b)))
            })
            .unwrap()
            .clone()
    };
    let model = fit_on(false, None);
    // Paired one-sided sign test of `a cheaper than b` on the held-out draws.
    let paired = |a: &dyn Fn(u64) -> u128, b: &dyn Fn(u64) -> u128| -> (usize, usize, f64) {
        let (mut k, mut n) = (0, 0);
        for &d in &heldout {
            let (x, y) = (a(d), b(d));
            if x != y {
                n += 1;
                k += (x < y) as usize;
            }
        }
        (k, n, sign_p(k, n))
    };
    let rand = |d: u64| pool.iter().map(|c| cost(d, c)).sum::<u128>() / pool.len() as u128;
    let oracle = |d: u64| pool.iter().map(|c| cost(d, c)).min().unwrap();
    let learned = |d: u64| cost(d, &pick(&model, d));
    let mut md = String::from("| held-out draw | none | learned | pick | hand S | raw v4 | random (mean) | oracle |\n|---:|---:|---:|---|---:|---:|---:|---:|\n");
    for &d in &heldout {
        md.push_str(&format!(
            "| {d} | {} | {} | {} | {} | {} | {} | {} |\n",
            cost(d, "none"), learned(d), pick(&model, d), cost(d, "S"), cost(d, "v4"), rand(d), oracle(d)
        ));
    }
    let mut train_hits = 0;
    let mut train_beats_mean = 0;
    for &d in &train {
        let p = pick(&model, d);
        train_hits += (cost(d, &p) == oracle(d)) as usize;
        train_beats_mean += (cost(d, &p) < rand(d)) as usize;
    }
    // Planted positive control: v4's cost halved in train and held-out targets.
    let planted = fit_on(true, None);
    let plant_picks: Vec<String> = heldout.iter().map(|&d| pick(&planted, d)).collect();
    let plant_hits = plant_picks.iter().filter(|p| *p == "v4").count();
    let plant_p = sign_p(plant_hits, heldout.len()) * 2f64.powi(heldout.len() as i32)
        / 12f64.powi(heldout.len() as i32);
    // Label-shuffled null control.
    let shuffled = fit_on(false, Some(shuffle_seed));
    let sh_picks: Vec<String> = heldout.iter().map(|&d| pick(&shuffled, d)).collect();
    let shuff = |d: u64| cost(d, &pick(&shuffled, d));
    let (lr_k, lr_n, lr_p) = paired(&learned, &rand);
    let (lh_k, lh_n, lh_p) = paired(&learned, &|d| cost(d, "S"));
    let (hl_k, hl_n, hl_p) = paired(&|d| cost(d, "S"), &rand);
    let (hx_k, hx_n, hx_p) = paired(&|d| cost(d, "S"), &|d| cost(d, "v4"));
    let (sr_k, sr_n, sr_p) = paired(&shuff, &rand);
    let summary = serde_json::json!({
        "train_draws": train, "heldout_draws": heldout,
        "features": ["eqs_with/n_eqs","terms_with/terms","quadratic/with","cubic/with","max_deg","partners/42","block/3","pos_from_top"],
        "weights_standardised": &model.0[1..], "intercept": model.0[0],
        "train_picks_cheapest": train_hits, "train_picks_below_random_mean": train_beats_mean, "train_draws_n": train.len(),
        "learned_vs_random": {"cheaper": lr_k, "discordant": lr_n, "p_one_sided": lr_p},
        "learned_vs_hand_S": {"cheaper": lh_k, "discordant": lh_n, "p_one_sided": lh_p},
        "hand_S_vs_random": {"cheaper": hl_k, "discordant": hl_n, "p_one_sided": hl_p},
        "hand_S_vs_raw_v4": {"cheaper": hx_k, "discordant": hx_n, "p_one_sided": hx_p},
        "oracle_vs_random": paired(&oracle, &rand),
        "planted_control": {"picks_v4": plant_hits, "of": heldout.len(), "p_binomial_1_12": plant_p, "picks": plant_picks},
        "shuffled_null": {"picks": sh_picks, "vs_random": {"cheaper": sr_k, "discordant": sr_n, "p_one_sided": sr_p}},
        "shuffle_seed_hex": format!("{shuffle_seed:x}"),
    });
    println!("{md}");
    println!("```json\n{}\n```", serde_json::to_string_pretty(&summary).unwrap());
}
