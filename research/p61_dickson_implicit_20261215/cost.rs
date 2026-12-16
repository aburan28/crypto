// Fixed integer checks for the incidence bound and aggregate work.
use std::fs;
type Z = u128;
const P: Z = (1 << 61) - 1;
const H: Z = 1024;
fn choose(n: Z, k: Z) -> Z {
    (0..k).fold(1, |v, i| v * (n - i) / (i + 1))
}
fn csv(file: &str) -> Vec<Vec<String>> {
    fs::read_to_string(file)
        .unwrap()
        .lines()
        .skip(1)
        .map(|s| s.split(',').map(String::from).collect())
        .collect()
}
fn emit(name: &str, n: Z) {
    println!("{name},{n}")
}
fn main() {
    println!("quantity,value");
    let c = csv("correction.csv");
    let sum = |j: usize| c.iter().map(|r| r[j].parse::<Z>().unwrap()).sum::<Z>();
    let names = [
        "multisets",
        "cells",
        "empty",
        "naive_errors",
        "false_hits",
        "identity_errors",
        "later_errors",
        "shortest_found",
        "shortest_absent",
    ];
    for (name, j) in names.iter().zip([4, 7, 8, 9, 10, 11, 12, 13, 14]) {
        emit(name, sum(j))
    }
    assert_eq!(sum(7), 14 * sum(2));
    assert_eq!(sum(9), sum(11) + sum(12));
    assert!(sum(10) > 0 && sum(14) > 0);
    let mut total = 0;
    for (b, name, file) in [
        (
            486,
            "rational",
            "../p61_dickson_multiplicity_20261215/spectrum.csv",
        ),
        (538, "twist", "twist.csv"),
    ] {
        let a = csv(file);
        let n = 2 * b + b * b + 2 * b * (b - 1) + 4 * choose(b, 3);
        assert_eq!(a[1][1], n.to_string());
        assert_eq!(a[0][1], (b * b).to_string());
        assert_eq!(a[0][2], "0");
        assert_eq!(a[1][2], "0");
        total += n;
        emit(&format!("{name}_classes"), n);
        emit(&format!("{name}_list_bytes"), n * 8);
    }
    emit("combined_classes", total);
    let u = choose(H + 2, 3);
    emit("all_even_six", u);
    let m5 = choose(H + 4, 5);
    let m6 = choose(H + 5, 6);
    let m7 = choose(H + 6, 7);
    emit("five_multisets", m5);
    emit("six_multisets", m6);
    emit("seven_multisets", m7);
    emit("seven_nonconstant", m7 - H);
    emit("seven_ordered", H.pow(7));
    emit(
        "odd_all_sizes",
        (1..=7).step_by(2).map(|j| choose(H + j - 1, j)).sum(),
    );
    let bad = 32 * m5 + 70 * (m6 - u);
    let ceil = (bad * 1_000_000_000).div_ceil(P - 1);
    emit("bad_numerator", bad);
    emit("bad_denominator", P - 1);
    emit("bad_ceil_e9", ceil);
    assert!(bad * 10000 < 495 * (P - 1));
    // Apply the published conservative scaling ceilings in #8355.
    let den = (P - 1) * 1000;
    let keep = den - 1244 * bad;
    emit("accept_floor_e9", keep * 1_000_000_000 / (1244 * (P - 1)));
    emit(
        "model_trials_ceil_e9",
        (1244 * (P - 1) * 1_000_000_000).div_ceil(keep),
    );
    emit("conditional_draws_ceil", (171_881_188 * den).div_ceil(keep));
    let bad5 = 32 * m5;
    emit("odd_bad_numerator", bad5);
    emit("odd_bad_ceil_e9", (bad5 * 1_000_000_000).div_ceil(P - 1));
    let sources = csv("../p61_chord_support_20261215/weights.csv");
    for (id, denom) in [("dickson_scaled", P - 1), ("dickson_shifted", P)] {
        let row = sources
            .iter()
            .find(|r| r[0] == id && r[1] == "linear")
            .unwrap();
        assert_eq!(&row[5..7], ["1", "14"]);
        let keep = denom - 14 * bad5;
        emit(
            &format!("{id}_odd_lifts_ceil"),
            (14 * H * denom).div_ceil(keep),
        );
        emit(
            &format!("{id}_odd_models_ceil_e9"),
            (14 * denom * 1_000_000_000).div_ceil(keep),
        );
        emit(
            &format!("{id}_odd_draws_ceil"),
            (row[13].parse::<Z>().unwrap() * denom).div_ceil(keep),
        );
    }
    let mut totals = [0i128; 4];
    let mut calls = 0;
    let mut witnesses = 0;
    let mut largest = 0;
    for r in csv("shapes.csv") {
        let n = r[2].parse::<i128>().unwrap();
        for k in 0..4 {
            totals[k] += n * r[3 + k].parse::<i128>().unwrap();
        }
        if r[1] == "7" {
            calls += n;
            if r[0] != "7" {
                witnesses += n;
            }
        }
        largest = largest.max(r[2].parse::<Z>().unwrap());
    }
    emit("max_shape_mass", largest);
    emit("multisets_with_signed_endpoint", calls.try_into().unwrap());
    emit(
        "nonconstant_with_signed_endpoint",
        witnesses.try_into().unwrap(),
    );
    for (k, name) in ["net_vectors", "legal_vectors", "ordered", "legal_ordered"]
        .iter()
        .enumerate()
    {
        emit(name, totals[k].try_into().unwrap());
    }
    assert_eq!(totals[2], 972i128.pow(7));
    assert_eq!(totals[0] - totals[1], 972);
    // One fixed tuple has 64 signed pairs; this is not a work estimate.
    assert!(calls > 0 && calls <= 128 * m7 as i128);
}
