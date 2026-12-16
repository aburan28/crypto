// Integer certificates for the weighted P-61 model. Parent digests and
// columns are checked by replay.sh. No curve evaluation or timings.
fn main() {
    let h = 420i128;
    let rows: Vec<u128> = (0..=2 * h).step_by(2)
        .filter(|&f| h + 13 * (f - h) > 0)
        .map(|f| f as u128 / 2 + 2)
        .collect();
    let n = *rows.first().unwrap();
    assert_eq!((n, rows.len(), *rows.last().unwrap()), (196, 227, 422));

    let (lo, hi, points, k, d) = (809_998u128, 55_463_294u128, 15_114u128, 7447u128, 219u128);
    let ppm = 1_000_000;
    let scale = 1_000_000_000_000u128;
    // Outward round each term in H_n separately. The error is < n/scale.
    let harmonic: u128 = (1..=n).map(|j| scale.div_ceil(j)).sum();
    let stream = d + 2 + (hi * harmonic).div_ceil(n * scale);
    let share = ((harmonic * lo + (d + 2) * n * scale) * ppm).div_ceil(n * scale * lo);
    assert!(share * 33 < ppm);
    let tests = hi + d.div_ceil(2);
    let slope = (ppm * (2 * lo + d)).div_ceil(2 * (lo - points));
    let intercept = (ppm * d).div_ceil(2 * (lo - points));
    // The mean unweighted signed count is >= h-1/10000. Monotone
    // acceptance cannot decrease that mean. The extra zero column lifts.
    let min_saved = (k - 1) * (212 * 20_000 - 1) / 40_000;
    let max_saved = (k - 1) * d;
    println!("policy,quantity,direction,integer");
    println!("common,minimum_rows,exact,{n}");
    println!("common,maximum_rows,exact,422");
    println!("common,mean_rows,upper,{d}");
    println!("direct,points,lower,{lo}");
    println!("direct,points,upper,{hi}");
    println!("fixed,points,upper,{points}");
    println!("fixed,tests,upper,{tests}");
    println!("fixed,excess_tests,upper,{}", d.div_ceil(2));
    println!("fixed,saved_vs_full,lower,{min_saved}");
    println!("fixed,saved_vs_full,upper,{max_saved}");
    println!("fixed,prefix_calls,upper,{}", tests + 70 * d);
    println!("fixed,price_intercept_ppm,upper,{intercept}");
    println!("fixed,price_slope_ppm,upper,{slope}");
    println!("stream,H196_times_10pow12,upper,{harmonic}");
    println!("stream,points,upper,{stream}");
    println!("stream,point_share_ppm,upper,{share}");
    println!("stream,tests,upper,{hi}");
    println!("stream,prefix_calls,upper,{}", hi + 70 * d);
    println!("stream,point_saving_ppm,lower,{}", ppm - share);
}
