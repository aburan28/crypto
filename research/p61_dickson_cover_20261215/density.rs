// Finite implications in the proposed covering-density proof.
// No floating point, graph optimization, or target inputs.
fn main() {
    let mut bit = [[[0u32; 7]; 7]; 7];
    let mut n = 0;
    for a in 1..=6 {
        for b in a + 1..=6 {
            for c in b + 1..=6 {
                bit[a][b][c] = 1 << n;
                n += 1;
            }
        }
    }
    assert_eq!(n, 20);
    let mut totals = [0u64; 5];
    for m in 0..1u32 << n {
        let h = |i: usize, j: usize, k: usize| m & bit[i][j][k] != 0;
        if !(h(1, 2, 5) && h(3, 4, 5) && h(1, 2, 6) && h(3, 4, 6)) || h(1, 2, 3) {
            continue;
        }
        let i = match (h(1, 5, 6), h(3, 5, 6)) {
            (false, false) => 0,
            (false, true) => 1,
            (true, false) => 2,
            (true, true) if !h(1, 3, 5) => 3,
            _ => 4,
        };
        let faults = [
            h(1, 2, 5) && h(1, 2, 6) && !h(1, 5, 6),
            h(3, 4, 5) && h(3, 4, 6) && !h(3, 5, 6),
            h(1, 5, 6) && h(3, 5, 6) && !h(1, 3, 5),
            h(1, 2, 5) && h(1, 3, 5) && !h(1, 2, 3),
        ];
        assert!(match i {
            0 => faults[0] && faults[1],
            j => faults[j - 1],
        });
        totals[i] += 1;
    }
    assert_eq!(totals.iter().sum::<u64>(), 1 << 15);
    println!("item,value");
    println!("six_vertex_systems,{}", 1 << n);
    for (name, x) in ["both_initial", "only_first", "only_second", "third", "last"]
        .iter()
        .zip(totals)
    {
        println!("{name},{x}");
    }
    // Check the four-set identity and the gain for the transitivity fault.
    for t in 0i64..=4 {
        let pair = (4 - t) * (3 - t);
        let loss = 2 * (4 - t) + 4 * i64::from(t == 0) - pair;
        assert_eq!(loss, 2 * i64::from(t == 2 || t == 3));
        // D conditional on t is (t)_2 (4-t) / 24.
        assert!(6 * loss >= 2 * t * (t - 1) * (4 - t));
    }
    // Compare against threshold 167/2500 using rationals in millionths.
    const M: i128 = 1_000_000;
    let u = 71_000;
    let p = 67_000;
    assert!(p * 2500 > 167 * M);
    assert_eq!(167 * 7500, 2500 * (500 + 1));
    let a = u * (M + p + 2 * u + 35_000) / (2 * M);
    assert_eq!(2 * M * a, u * (M + p + 2 * u + 35_000));
    assert_eq!(a, 44_162);
    let b = 96_470;
    assert!((3 * a - b) * 140_000 > u * u);
    // R <= 14 / 37500. sqrt(a R) < 0.004061.
    let root = 4061;
    assert!(a * M * 14 < root * root * 37500);
    assert!(2 * (u - p) * (9 * M - u) > p * M);
    assert!(b > 2 * root * 9);
    assert!(M - u > 225 * root);
    println!("a_millionths,{a}");
    println!("b_lower_millionths,{b}");
    println!("root_upper_millionths,{root}");
    let q = 972i128;
    let base = (q.pow(3) + 30 * q + 89) / 90;
    let stronger = (167 * q.pow(3) + 5000 * q) / 15000 + 1;
    let balanced = (q.pow(3) + 18 * q) / 54;
    assert_eq!(balanced, 3 * ((q / 3).pow(3) + 2 * q / 3) / 6);
    assert_eq!(stronger, 10_224_399);
    println!("de_caen_lower,{base}");
    println!("weighted_lower,{stronger}");
    println!("negation_closed_lower,{}", stronger + (stronger & 1));
    println!("balanced_upper,{balanced}");
}
