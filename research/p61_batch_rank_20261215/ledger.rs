// Exact P-61 certificates only. Input ceilings and moments are bound to
// the two preceding CSVs by replay.sh. No table, sampling or curve arithmetic.
const R: u128 = 2_305_843_010_027_268_529;

fn choose(x: u128, k: u128) -> u128 {
    (1..=k).fold(1, |v, j| v * (x + 1 - j) / j)
}

fn main() {
    let (a, d) = (55_463_294u128, 219u128);
    // e<1/10000, V<421, E q>9999/10000.
    assert!(15_185_002_502u128 * 10000 < 10_980_204_811_977_495);
    assert!(922_340_003_192_539_318u128 < 421 * 2_196_040_961_155_899);
    assert!(177_372_531_577_782_899u128 * 10000 > 9999 * 177_372_539_170_284_150);
    // c E[n] <= c (212 + (1/10000 + 13 V/420)/(2 * 9999/10000)).
    let den = 2 * 9999 * 420;
    assert!(R * (212 * den + 420 + 13 * 421 * 10000) < (R - 1) * d * den);
    let lower = d * R / choose(2 * (d - 1) + 6, 7);
    println!("model,quantity,parameter,rounding,integer");
    println!("weighted,direct_points,1,lower,{lower}");
    // Minimize K*c + D + (A-D)/K via signs of consecutive differences.
    let mut opt = 1;
    while opt * (opt + 1) * R < (a - d) * (R - 1) {
        opt += 1;
    }
    for k in [1u128, 2, 64, opt] {
        let tests = a + (k - 1) * d;
        let points = (k * k * R + tests * (R - 1)).div_ceil(k * (R - 1));
        let prefixes = tests + 70 * d;
        println!("weighted,anchor_points,{k},upper,{points}");
        println!("weighted,all_tests,{k},upper,{tests}");
        println!("weighted,prefix_calls,{k},upper,{prefixes}");
        println!("weighted,direct_over_anchor,{k},lower,{}", lower / points);
    }
    // A lower and D upper in the sufficient cost tradeoff at K=64.
    // Express point prices in units of the common support test, per million.
    let k = 64;
    let denom = (k - 1) * (lower - d) * (R - 1) - k * k * R;
    let ppm = (1_000_000 * d * k * (k - 1) * (R - 1)).div_ceil(denom);
    println!("weighted,point_price_ppm_equal_test_cost,{k},upper,{ppm}");

    let capacity = 348_768_274_955_584u128;
    for n in [1u128, 203] {
        let tests = n * (R + 1) / 2;
        // Replace r-1 by r+1 in the variance term for a simpler lower floor.
        let square = 6 * n * n * (R + 1) / (3 * n + 1);
        println!("fixed,equalities,{n},lower,{tests}");
        println!("fixed,cross_items,{n},lower,{}", square.isqrt());
        println!("fixed,all_pairs_items,{n},lower,{}", (square / 2).isqrt());
        println!("fixed,subset_tests,{n},lower,{}", tests / capacity);
    }
}
