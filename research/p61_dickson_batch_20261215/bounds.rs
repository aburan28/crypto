// Closed integer ledger. Counts list entries and payloads, not running time.
// The trusted #8376 and #8385 facts are stated at their uses below.
type Z = u128;
const P: Z = (1 << 61) - 1;
const R: Z = 2_305_843_010_027_268_529;
const AXES: Z = 486;
const N: Z = 61;
const WORD: Z = 8;

fn choose(n: Z, k: Z) -> Z {
    (1..=k).fold(1, |v, i| v * (n + 1 - i) / i)
}
fn bits(states: Z) -> Z {
    (Z::BITS - (states - 1).leading_zeros()).into()
}
fn emit(name: &str, value: Z) {
    println!("{name},{value}");
}
fn lists(b: Z) -> (Z, Z) {
    (choose(2 * b + 2, 3), choose(b + 3, 4))
}

// Each U entry here is a different row with one key. Equality of field
// totals alone cannot certify counts without range and distinctness checks.
fn counterexamples() {
    let v = [2];
    let u = [2; 5];
    let total = u.iter().filter(|x| v.contains(x)).count() as Z;
    assert_eq!(total, 5);
    assert_eq!(total % 5, 0);
    emit("toy_wrap_true_pairs", total);
    emit("toy_wrap_residue_mod_5", total % 5);

    let u = [2, 2];
    let actual = [(0usize, 0usize), (1, 0)];
    let fake = [actual[0], actual[0]];
    let naive = |pairs: &[(usize, usize)]| {
        pairs.len() == u.len() && pairs.iter().all(|&(i, j)| u[i] == v[j])
    };
    let strict = |pairs: &[(usize, usize)]| naive(pairs) && pairs.windows(2).all(|w| w[0] < w[1]);
    assert!(strict(&actual) && naive(&fake) && !strict(&fake));
    assert!(fake.iter().all(|&(i, _)| i != 1));
    emit("toy_duplicate_naive_accept", naive(&fake) as Z);
    emit("toy_duplicate_strict_accept", strict(&fake) as Z);
}

// The panel totals are the pre-ordering-test matches in #8385. In a
// decision certificate send strictly increasing split addresses per row.
// Unary counts cost J ones and four zero delimiters. J is then public.
fn panel(b: Z, j: Z) {
    let (t, c) = lists(b);
    let addr = bits(t * c);
    let packed = 4 + (1 + addr) * j;
    let out = |name: &str, x| emit(&format!("panel_{b}_{name}"), x);
    assert!(4 * t * c < P && j <= 4 * t * c);
    out("keys", 4 * t + c);
    out("indexed_matches", j);
    out("split_bits", addr);
    out("all_matches_packed_bits", packed);
    out(
        "prover_bytes_with_packed_matches",
        2 * N * WORD + packed.div_ceil(8),
    );
}

fn main() {
    println!("quantity,value");
    let b = AXES;
    let q = 2 * b;
    let (t, c) = lists(b);
    let mass = 2 * t * c;
    assert!(mass < P);
    emit("triple_keys", t);
    emit("quad_keys", c);

    // Each split has exactly two endpoints: no positive quadruple is O
    // (#8376), and neither endpoint is O (#8385). Global sign symmetry
    // halves the exact mass for one representative per pair of opposites.
    emit("all_distinct_endpoint_mass", mass);
    emit("all_endpoint_sign_classes_mass", mass / 2);
    emit("safe_repetitions_per_endpoint", (P - 1) / mass);
    emit("safe_multiplicity_per_sign_class", (P - 1) / (mass / 2));
    emit("uniform_mean_pairs_num", mass);
    emit("uniform_mean_pairs_den", R - 1);
    emit(
        "uniform_mean_pairs_ceil_e12",
        (mass * 10u128.pow(12)).div_ceil(R - 1),
    );

    // By radius-three injectivity (#8376), the only triple multiplicities
    // exceeding one are q unit nets of multiplicity b. Quadruples summing to
    // one oriented point have disjoint supports (cancel any shared axis).
    // Over both orientations at most one support has size one, since [4]
    // is invertible and only one sign per axis is used for quadruples.
    let quad_key_cap = (2 * b + 1) / 2;
    let cap = 2 * c + q * (b - 1) * quad_key_cap;
    let safe = (P - 1) / cap;
    assert!(safe * cap < P && (safe + 1) * cap >= P);
    emit("quad_key_multiplicity_cap", quad_key_cap);
    emit("pairs_per_row_cap", cap);
    emit("safe_arbitrary_rows_by_cap", safe);
    emit("safe_arbitrary_rows_by_key_product_only", (P - 1) / (t * c));

    // #8389's upper bound on the number of distinct mixed-hit endpoints.
    let mut nets = 0;
    for w in [1, 3, 5, 7] {
        for i in 1..=w {
            nets += (1 << i) * choose(b, i) * choose(w - 1, i - 1);
        }
    }
    let hit_cap = nets - q;
    assert_eq!(hit_cap, 162_661_510_119_210_228);
    emit("mixed_hit_endpoint_cap", hit_cap);
    emit(
        "uniform_draws_for_487_hits_lower_floor_e3",
        487_000 * (R - 1) / hit_cap,
    );

    let public_bytes = 2 * N * WORD;
    let sent_bytes = public_bytes + WORD;
    let challenges = N * WORD;
    emit("prover_bytes_count_sent", sent_bytes);
    emit("prover_bytes_count_implied", public_bytes);
    emit("challenge_bytes", challenges);
    emit("one_proof_error_num", 2 * N);
    emit("one_proof_error_den", P);
    emit("one_mixed_split_bits", bits(t * c));
    emit("one_mixed_unsigned_multiset_bits", bits(choose(b + 6, 7)));
    emit("one_split_or_sentinel_bits", bits(t * c + 1));
    panel(4, 49);
    panel(b, 2);
    // Full panel: one mixed hit, two raw misses and one pure-only miss.
    // Check pure indicators separately. One bit per row + one mixed split.
    emit("panel_486_support_only_keys", 3 * t + c);
    emit(
        "panel_486_support_only_prover_bytes",
        public_bytes + (4 + bits(t * c)).div_ceil(8),
    );

    // Fixed batch sizes, including 6904 as an illustration, not a draw cap.
    // Separate and joint counts assume every row needs its triple stream.
    for rows in [4, 487, 6904] {
        let out = |name: &str, x| emit(&format!("batch_{rows}_{name}"), x);
        let separate = rows * (t + c);
        let pooled = rows * t + c;
        let saving = (rows - 1) * c;
        assert_eq!(separate - pooled, saving);
        assert!(rows * cap < P);
        out("pair_cap_with_repeats", rows * cap);
        out("uniform_mean_pairs_num", rows * mass);
        out("uniform_mean_pairs_den", R - 1);
        out("separate_keys", separate);
        out("pooled_keys", pooled);
        out("saved_keys", saving);
        out("saved_fraction_floor_ppm", saving * 1_000_000 / separate);
        out(
            "separate_count_proof_and_challenge_bytes",
            rows * (sent_bytes + challenges),
        );
        out(
            "pooled_count_proof_and_challenge_bytes",
            sent_bytes + challenges,
        );
        // With one witness per mixed hit, omit its triple stream. A common
        // quad stream is still needed whenever at least the first row misses.
        // This lower bound assumes a separate triple stream for each miss,
        // including repeated endpoints. Witness checking costs extra.
        out(
            "uniform_support_mean_keys_lower_floor",
            pooled * (R - 1 - hit_cap) / (R - 1),
        );
    }
    counterexamples();
}
