// Sparse integer rows over F_17. No map from the axes to other objects.
type Column = [i32; 3];

fn choose(n: u128, k: u128) -> u128 {
    if k > n {
        return 0;
    }
    (1..=k).fold(1, |a, i| a * (n + 1 - i) / i)
}

// Count short vectors by support, signs up to negation, and compositions.
// Check independently by adjoining one signed coordinate at a time.
fn constants() {
    let mut ways = [0u128; 9];
    ways[0] = 1;
    for s in 0u128..=128 {
        let mut classes = 0;
        for n in [2, 4, 6, 8] {
            let count: u128 = (1..=n)
                .map(|k| choose(s, k) * (1 << (k - 1)) * choose(n - 1, k - 1))
                .sum();
            assert_eq!(2 * count, ways[n as usize]);
            classes += count;
        }
        // Both sides are degree at most eight, so nine values suffice.
        // The ratio classes/s^8 is decreasing for positive s.
        assert_eq!(
            315 * classes,
            s.pow(8) + 42 * s.pow(6) + 399 * s.pow(4) + 818 * s.pow(2)
        );
        if s >= 30 {
            assert!(300 * classes <= s.pow(8));
        }
        ways = std::array::from_fn(|n| ways[n] + 2 * ways[..n].iter().sum::<u128>());
    }
    // Only support eight contributes to s^8. The exponential series
    // through 1/4! has tail at most (1/5!) / (1-1/6).
    assert_eq!(128 * 315, (1..=8).product::<u128>());
    assert!((65 * 100 + 24) * 25 < 68 * 24 * 100);
    // Square (68/25)^(13/2) (11/2)^(5/2) 10^-5 < 49/100.
    assert!(
        68u128.pow(13) * 11u128.pow(5) * 10000 < 25u128.pow(13) * 32 * 10u128.pow(10) * 49 * 49
    );
}

// Rank of the restrictions of the rows to the complement of U.
// Eliminate columns without division.
fn outside(cols: &[Column], u: usize, rows: usize) -> usize {
    let mut pivots = [[0; 3]; 3];
    let mut rank = 0;
    for (i, &col) in cols.iter().enumerate() {
        if u >> i & 1 != 0 {
            continue;
        }
        let mut v = col;
        for j in 0..rows {
            if v[j] == 0 {
                continue;
            }
            let p = pivots[j];
            if p[j] == 0 {
                pivots[j] = v;
                rank += 1;
                if rank == rows {
                    return rank;
                }
                break;
            }
            v = std::array::from_fn(|k| (v[k] * p[j] - v[j] * p[k]).rem_euclid(17));
        }
    }
    rank
}

#[derive(Default)]
struct Counts {
    bases: usize,
    expand: usize,
    subsets: usize,
    qualifying: usize,
    bad: usize,
}
impl Counts {
    fn check(&mut self, cols: &[Column], rows: usize) {
        if outside(cols, 0, rows) < rows {
            return;
        }
        self.bases += 1;
        let mut expands = true;
        for mask in 1usize..1 << rows {
            let k = mask.count_ones();
            let (mut union, mut single) = (0, 0);
            for c in cols {
                let degree = (0..rows)
                    .filter(|&j| mask >> j & 1 != 0 && c[j] != 0)
                    .count();
                union += u32::from(degree > 0);
                single += u32::from(degree == 1);
            }
            if 2 * union > 11 * k {
                assert!(single > 3 * k);
            } else {
                expands = false;
            }
        }
        self.expand += usize::from(expands);
        for u in 0usize..1 << cols.len() {
            self.subsets += 1;
            self.qualifying += usize::from(expands);
            let size = u.count_ones() as usize;
            let loss = rows - outside(cols, u, rows);
            assert!(loss <= size);
            if 3 * (size - loss) < 2 * size {
                assert!(!expands);
                self.bad += 1;
            }
        }
    }
    fn report(&self, rows: usize) {
        println!(
            "{rows},{},{},{},{},{}",
            self.bases, self.expand, self.subsets, self.qualifying, self.bad
        );
    }
}

fn main() {
    constants();
    println!("rows,bases,expanding,subsets,expanding_subsets,failures_without_expansion");
    // Exhaust pairs of signed unit-entry rows of even lengths through
    // eight, modulo axis permutation/signs and row permutation.
    let mut pairs = Counts::default();
    for a in [2, 4, 6, 8] {
        for b in (a..=8).step_by(2) {
            for overlap in 0..=a {
                for neg in 0..=overlap {
                    let cols: Vec<_> = (0..a + b - overlap)
                        .map(|i| {
                            [
                                i32::from(i < a),
                                if i < neg {
                                    -1
                                } else {
                                    i32::from(i < overlap || i >= a)
                                },
                                0,
                            ]
                        })
                        .collect();
                    pairs.check(&cols, 2);
                    // Two six-rows with five equal entries leave a
                    // difference supported on just two coordinates.
                    if (a, b, overlap, neg) == (6, 6, 5, 0) {
                        assert_eq!(outside(&cols, 0b1100000, 2), 1);
                    }
                }
            }
        }
    }
    assert!(pairs.bad > 0 && pairs.expand > 0);
    pairs.report(2);
    // Three eight-rows with 17 axes, ten singletons and no triple overlap.
    let mut triples = Counts::default();
    for signs in 0usize..128 {
        let mut cols = vec![[1, 0, 0]; 3];
        cols.extend([[0, 1, 0]; 3]);
        cols.extend([[0, 0, 1]; 4]);
        for (j, (a, b)) in [(0, 1), (0, 1), (0, 1), (0, 2), (0, 2), (1, 2), (1, 2)]
            .into_iter()
            .enumerate()
        {
            let mut c = [0; 3];
            c[a] = 1;
            c[b] = if signs >> j & 1 == 0 { 1 } else { -1 };
            cols.push(c);
        }
        triples.check(&cols, 3);
    }
    assert_eq!(triples.expand, 128);
    triples.report(3);
}
