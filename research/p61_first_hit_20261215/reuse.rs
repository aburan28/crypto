// Direct stopped scan and a separate leave-one-out sum on tiny cyclic sets.
// Translation invariance allows us to fix the LAST anchor at zero.
const SCALE: i128 = 2520 * 2520 * 2520;

fn main() {
    println!("order,k,supports,normalized_tuples,repeat_tuples,strict_excess,negative_summands,max_excess_numerator,denominator");
    for r in 2i128..=9 {
        let full = (1u32 << r) - 1;
        for k in 1..=4u32 {
            let tuples = r.pow(k - 1);
            let den = SCALE * tuples;
            let (mut repeats, mut strict, mut negatives, mut max_excess) = (0, 0, 0, 0);
            for set in 1..=full {
                let s = i128::from(set.count_ones());
                let (mut total, mut removed, mut saved) = (0, 0, 0);
                for mut code in 0..tuples {
                    let mut shifts = [0u32; 4];
                    let mut seen = 0u32;
                    let mut union = 0u32;
                    let mut twice = 0u32;
                    let mut cost = 0;
                    for mask in &mut shifts[..k as usize] {
                        let x = code % r;
                        code /= r;
                        seen |= 1 << x;
                        *mask = ((set << x) | (set >> (r - x))) & full;
                        twice |= *mask & union;
                        union |= *mask;
                    }
                    repeats += u64::from(seen.count_ones() < k);
                    let c = i128::from(union.count_ones());
                    // Count visits on each input, including all tests on misses.
                    for y in 0..r {
                        for mask in &shifts[..k as usize] {
                            cost += 1;
                            if mask & (1 << y) != 0 {
                                break;
                            }
                        }
                    }
                    total += cost * (SCALE / c);
                    saved += (i128::from(k) * r - cost) * (SCALE / c);
                    if k == 1 {
                        continue;
                    }
                    let mut prefix = 0u32;
                    for &mask in &shifts[..k as usize] {
                        let w = i128::from((mask & !twice).count_ones());
                        let b = c - w;
                        let v = i128::from((mask & !prefix).count_ones());
                        let open = r - i128::from(prefix.count_ones());
                        assert!(b >= s && SCALE % (s * b * c) == 0);
                        let term = (r * v - open * s) * w * (SCALE / (s * b * c));
                        negatives += u64::from(term < 0);
                        removed += term;
                        prefix |= mask;
                    }
                }
                let excess = total - (den / s) * r;
                assert_eq!(excess, removed);
                assert!(excess >= 0 && 2 * excess <= den);
                assert_eq!(excess > 0, k > 1 && set != full);
                assert!(excess * r.pow(k - 1) <= den * i128::from(k - 1) * (r - s).pow(k - 1));
                assert!(2 * saved >= den * i128::from(k - 1));
                assert!(saved <= den * i128::from(k - 1));
                if s == 1 && k == 2 {
                    assert_eq!(2 * r * excess, (r - 1) * den);
                }
                if s == 1 && k >= 2 && i128::from(k) <= r {
                    let distinct: i128 = (1..k).map(|j| r - i128::from(j)).product();
                    assert!(2 * excess >= SCALE * distinct);
                }
                max_excess = max_excess.max(excess);
                strict += u64::from(excess > 0);
            }
            println!("{r},{k},{full},{},{repeats},{strict},{negatives},{max_excess},{den}",
                tuples * i128::from(full));
        }
    }
}
