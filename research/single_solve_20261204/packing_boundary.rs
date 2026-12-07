//! Independent native check of the X6b packing layout (no curve arithmetic).
//! rustc --edition=2021 --test -O packing_boundary.rs -o /tmp/x6b-packing-test
//! /tmp/x6b-packing-test --nocapture
//!
//! This checks the representation, not execution of the legacy Python solver.

fn legacy(indices: [u64; 4], signs: u64) -> u64 {
    (indices[0] << 24) | (indices[1] << 18) | (indices[2] << 12)
        | (indices[3] << 6) | signs
}

fn unpack(word: u64, offsets: [u32; 4], mask: u64) -> [u64; 4] {
    offsets.map(|shift| (word >> shift) & mask)
}

#[test]
fn first_overflow_changes_the_reconstructed_indices() {
    assert_eq!(unpack(legacy([0, 1, 2, 64], 0), [24, 18, 12, 6], 63), [0, 1, 3, 0]);
}

#[test]
fn exhaustive_boundary_tuples_and_all_signs() {
    for (n, expected_tuples, expected_legacy_bad) in [
        (64u64, 635_376, 0), (65, 677_040, 41_664), (75, 1_215_450, 580_074),
    ] {
        let bits = (64 - (n - 1).leading_zeros()).max(1);
        let radix = 1u64 << bits;
        let offsets = [4 + 3 * bits, 4 + 2 * bits, 4 + bits, 4];
        let mut tuples = 0;
        let mut legacy_bad = 0;
        for i in 0..n {
            for j in i + 1..n {
                for k in j + 1..n {
                    for l in k + 1..n {
                        let indices = [i, j, k, l];
                        // Arithmetic radix expansion is an independent encoding oracle.
                        let wide = (((i * radix + j) * radix + k) * radix + l) * 16;
                        if unpack(legacy(indices, 0), [24, 18, 12, 6], 63) != indices {
                            legacy_bad += 1;
                        }
                        for signs in 0..16 {
                            let word = wide + signs;
                            assert_eq!(unpack(word, offsets, radix - 1), indices);
                            assert_eq!(word & 15, signs);
                        }
                        tuples += 1;
                    }
                }
            }
        }
        assert_eq!(tuples, expected_tuples);
        assert_eq!(legacy_bad, expected_legacy_bad);
        println!("n={n}: tuples={tuples}, legacy_bad={legacy_bad}, wide_bad=0 (all 16 signs)");
    }
}
