// Exhaustive synthetic checks only. In Z/r, x < (r-1)/2 lifts to ±(x+1).
// Each label and sign contributes separately, even at coincident coordinates.
#[derive(Default)]
struct Stats {
    seeds: u64,
    zero_slope: u64,
    no_words: u64,
    with_identity: u64,
    injective: u64,
    accepted: u64,
    accepted_zero_bound: u64,
    positive_bounds: u64,
    refined_positive: u64,
    accepted_recovered: u64,
    sign_pair_checks: u64,
    legal_words: u64,
    w2: u64,
    v: u64,
}

#[derive(Clone, Copy)]
struct Model {
    p: usize,
    r: usize,
    h: usize,
    m: usize,
}

impl Model {
    fn exhaust(self, shared: bool) -> Stats {
        let Self { p, r, h, m } = self;
        assert!(p <= 11 && r <= 19 && r % 2 == 1 && (r - 1) / 2 <= p);
        assert!((2..=3).contains(&m) && (2..=3).contains(&h) && h <= p);
        let base = p * p;
        let mut stats = Stats::default();
        let seeds = if shared { base } else { base.pow(m as u32) };
        for mut code in 0..seeds {
            let mut seen = [false; 11];
            let mut injective = true;
            let mut threshold = true;
            let mut constant = false;
            let mut points = [[0; 6]; 3];
            let mut sizes = [0; 3];
            for i in 0..m {
                let (a, b) = (code % p, (code / p) % p);
                if !shared {
                    code /= base;
                }
                constant |= a == 0;
                for label in 0..h {
                    let x = (a * label + b) % p;
                    injective &= !seen[x];
                    seen[x] = true;
                    if x < (r - 1) / 2 {
                        points[i][sizes[i]] = x + 1;
                        points[i][sizes[i] + 1] = r - (x + 1);
                        sizes[i] += 2;
                    }
                }
                threshold &= 2 * m * sizes[i] >= (2 * m - 1) * h;
            }
            let mut raw = [0u64; 19];
            let mut legal = [0u64; 19];
            for &x in &points[0][..sizes[0]] {
                for &y in &points[1][..sizes[1]] {
                    let xy = (x + y) % r;
                    let ok = x != y && x != r - y;
                    if m == 2 {
                        raw[xy] += 1;
                        legal[xy] += u64::from(ok);
                    } else {
                        for &z in &points[2][..sizes[2]] {
                            let xyz = (xy + z) % r;
                            raw[xyz] += 1;
                            legal[xyz] += u64::from(ok && xy != 0 && xy != z && xy != r - z);
                        }
                    }
                }
            }
            let w: u64 = raw.iter().sum();
            let energy: u64 = raw.iter().map(|&x| x * x).sum();
            let v = r as u64 * energy - w * w;
            assert_eq!(w, sizes[..m].iter().product::<usize>() as u64);
            assert_eq!(legal[0], 0);
            stats.seeds += 1;
            stats.zero_slope += u64::from(constant);
            stats.no_words += u64::from(w == 0);
            stats.with_identity += u64::from(raw[0] > 0);
            stats.w2 += w * w;
            stats.v += v;
            if !injective {
                continue;
            }
            stats.injective += 1;
            stats.accepted += u64::from(threshold);
            // Distinct abscissae make the first chord legal. Each later
            // step forbids at most two signs, both on one abscissa.
            let mut lower = (sizes[0] * sizes[1]) as u64;
            let mut refined = lower;
            if m == 3 {
                let ordinary = sizes[2].saturating_sub(2);
                lower *= ordinary as u64;
                // Both choices of the previous sign are legal. For each
                // next abscissa at most one of x+y and x-y is forbidden.
                for &x in &points[0][..sizes[0]] {
                    for &y in points[1][..sizes[1]].iter().step_by(2) {
                        let plus = (x + y) % r;
                        let minus = (x + r - y) % r;
                        assert!(plus != 0 && minus != 0 && plus != minus && plus != r - minus);
                        for &z in points[2][..sizes[2]].iter().step_by(2) {
                            assert!((plus != z && plus != r - z) || (minus != z && minus != r - z));
                            stats.sign_pair_checks += 1;
                        }
                    }
                }
                refined *= ordinary.max(sizes[2] / 2) as u64;
            }
            let count: u64 = legal.iter().sum();
            let support = legal.iter().filter(|&&v| v > 0).count() as u64;
            assert!(count >= refined && refined >= lower);
            assert_eq!(refined > 0, w > 0);
            assert!(!threshold || refined > 0);
            // At h=2 the threshold allows as few as one lifting label in
            // the last slot. Record the vacuous product bound separately.
            stats.accepted_zero_bound += u64::from(threshold && lower == 0);
            stats.accepted_recovered += u64::from(threshold && lower == 0 && refined > 0);
            stats.refined_positive += u64::from(refined > 0);
            assert!(r as u64 * count * count <= support * (w * w + v));
            stats.positive_bounds += u64::from(lower > 0);
            stats.legal_words += count;
        }
        stats
    }

    fn check(self) {
        let Self { p, r, h, m } = self;
        let full = self.exhaust(false);
        let wrong = self.exhaust(true);
        // Multiply the two predicted raw moments by p^(2m) before comparison.
        let w2 = (2*h*(r-1)*p + h*(h-1)*(r-1).pow(2)) as u64;
        let v = (h*(r-2)*p + h*(h-1)) as u64;
        assert_eq!(full.w2, w2.pow(m as u32));
        assert_eq!(full.v, (r-1) as u64 * v.pow(m as u32));
        assert_eq!(full.zero_slope, full.seeds - ((p-1)*p).pow(m as u32) as u64);
        assert!(full.no_words > 0 && full.with_identity > 0);
        assert!(full.accepted > 0 && full.injective < full.seeds);
        assert_eq!(full.accepted_zero_bound > 0, m == 3 && h == 2);
        assert_eq!(full.accepted_zero_bound, full.accepted_recovered);
        assert_eq!(full.sign_pair_checks > 0, m == 3);
        // The shared-map experiment has only p^2 seeds. Compare expectations.
        assert_eq!(wrong.injective, 0);
        assert_ne!(wrong.w2 * full.seeds, full.w2 * wrong.seeds);
        assert_ne!(wrong.v * full.seeds, full.v * wrong.seeds);
        println!("{p},{r},{h},{m},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
                 full.seeds, full.zero_slope, full.no_words, full.with_identity,
                 full.injective, full.accepted, full.accepted_zero_bound,
                 full.positive_bounds, full.legal_words,
                 full.w2, full.v, wrong.seeds, wrong.w2, wrong.v,
                 full.refined_positive, full.accepted_recovered, full.sign_pair_checks);
    }
}

fn main() {
    println!("p,r,h,m,seeds,zero_slope,no_words,with_identity,injective,accepted,accepted_zero_bound,positive_bounds,legal_words_injective,sum_w2,sum_v,shared_seeds,shared_sum_w2,shared_sum_v,refined_positive,accepted_recovered,sign_pair_checks");
    for (p, r, h, m) in [(7,11,2,2), (7,13,3,2), (7,13,2,3), (11,19,3,3)] {
        Model { p, r, h, m }.check();
    }
}
