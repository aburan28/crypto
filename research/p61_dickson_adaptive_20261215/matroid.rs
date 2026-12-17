//! Exact, exhaustive pipage rounding controls on nine binary columns.
const N: usize = 9;
const SETS: usize = 1 << N;
const PAIRS: usize = N * (N - 1) / 2;
// Endpoints fix a coordinate or make a separating set tight. Two-way
// moves preserve every tight set, so no pair repeats on a path. Branch
// denominators are 2 or 3, since each coordinate is in [0,3].
const SCALE: u128 = 6u128.pow(PAIRS as u32);

fn ranks(columns: [usize; N]) -> [u8; SETS] {
    assert!(columns.iter().all(|&x| (1..SETS).contains(&x)));
    let mut xor = [0usize; SETS];
    let mut rank = [0u8; SETS];
    for s in 1..SETS {
        xor[s] = xor[s & (s - 1)] ^ columns[s.trailing_zeros() as usize];
        // Count distinct sums of subsets, including the empty subset.
        let mut span = [false; SETS];
        let mut t = s;
        loop {
            span[xor[t]] = true;
            if t == 0 {
                break;
            }
            t = (t - 1) & s;
        }
        let size = span.iter().filter(|&&v| v).count();
        assert!(size.is_power_of_two());
        rank[s] = size.trailing_zeros() as u8;
    }
    rank
}

struct Tree {
    rank: [u8; SETS],
    distribution: [u128; SETS],
    leaves: usize,
    depth: usize,
    constrained: usize,
}

impl Tree {
    fn visit(&mut self, w: [u8; N], mass: u128, depth: usize) {
        assert!(depth <= PAIRS && mass > 0 && w.iter().all(|&x| x <= 3));
        let mut sums = [0u8; SETS];
        let mut slack = [0u8; SETS];
        for s in 1..SETS {
            sums[s] = sums[s & (s - 1)] + w[s.trailing_zeros() as usize];
            assert!(sums[s] <= 3 * self.rank[s]);
            slack[s] = 3 * self.rank[s] - sums[s];
        }
        assert_eq!(sums[SETS - 1], 9);
        for i in 0..N {
            for j in i + 1..N {
                if !matches!(w[i], 1 | 2) || !matches!(w[j], 1 | 2) {
                    continue;
                }
                let mut plus = (3 - w[i]).min(w[j]);
                let mut minus = (3 - w[j]).min(w[i]);
                let width = plus + minus;
                for (s, &room) in slack.iter().enumerate() {
                    match (s >> i & 1, s >> j & 1) {
                        (1, 0) => plus = plus.min(room),
                        (0, 1) => minus = minus.min(room),
                        _ => (),
                    }
                }
                if plus + minus < width {
                    self.constrained += 1;
                }
                if plus == 0 || minus == 0 {
                    continue;
                }
                let den = u128::from(plus + minus);
                assert!(matches!(den, 2 | 3));
                assert_eq!(mass % den, 0);
                let mut high = w;
                high[i] += plus;
                high[j] -= plus;
                let mut low = w;
                low[i] -= minus;
                low[j] += minus;
                let mh = mass / den * u128::from(minus);
                let ml = mass / den * u128::from(plus);
                assert_eq!(mh + ml, mass);
                for a in 0..N {
                    assert_eq!(
                        mh * u128::from(high[a]) + ml * u128::from(low[a]),
                        mass * u128::from(w[a])
                    );
                }
                self.visit(high, mh, depth + 1);
                self.visit(low, ml, depth + 1);
                return;
            }
        }
        let mut triple = 0usize;
        for (i, &x) in w.iter().enumerate() {
            assert!(matches!(x, 0 | 3));
            if x == 3 {
                triple |= 1 << i;
            }
        }
        assert_eq!(triple.count_ones(), 3);
        assert_eq!(self.rank[triple], 3);
        self.distribution[triple] += mass;
        self.leaves += 1;
        self.depth = self.depth.max(depth);
    }
}

fn check(name: &str, columns: [usize; N], feasible: bool) {
    let rank = ranks(columns);
    let parallel = (0..SETS)
        .filter(|&s| s.count_ones() == 2 && rank[s] == 1)
        .count();
    let dependent = (0..SETS)
        .filter(|&s| s.count_ones() == 3 && rank[s] < 3)
        .count();
    let valid = (0..SETS).all(|s| s.count_ones() <= 3 * u32::from(rank[s]));
    assert_eq!(valid, feasible);
    print!("{name},{},{parallel},{dependent},{valid}", rank[SETS - 1]);
    if !valid {
        println!(",,,,,,");
        return;
    }
    let mut tree = Tree {
        rank,
        distribution: [0; SETS],
        leaves: 0,
        depth: 0,
        constrained: 0,
    };
    tree.visit([1; N], SCALE, 0);
    let p = &tree.distribution;
    assert_eq!(p.iter().sum::<u128>(), SCALE);
    for i in 0..N {
        let marginal: u128 = (0..SETS).filter(|&s| s >> i & 1 == 1).map(|s| p[s]).sum();
        assert_eq!(3 * marginal, SCALE);
    }
    let mut support = 0;
    let mut deficit = 0;
    let mut bad = 0;
    for s in (0..SETS).filter(|s| s.count_ones() == 3) {
        // A terminal set has size three, so containment is equality.
        assert!(27 * p[s] <= SCALE);
        deficit += SCALE - 27 * p[s];
        support += usize::from(p[s] > 0);
        bad += usize::from(54 * p[s] < SCALE);
    }
    assert_eq!(deficit, (84 - 27) * SCALE);
    assert!(bad >= dependent && (bad as u128) * SCALE < 2 * deficit);
    println!(
        ",{},{},{},{support},{},{bad}",
        tree.leaves,
        tree.depth,
        tree.constrained,
        deficit / SCALE
    );
}

fn main() {
    println!("case,rank,parallel_pairs,dependent_triples,feasible,leaves,max_depth,restricted_pairs,support,deficit_x27,bad");
    check("free", [1, 2, 4, 8, 16, 32, 64, 128, 256], true);
    check("fano", [1, 2, 4, 3, 5, 6, 7, 1, 2], true);
    check("parallel", [1, 2, 4, 1, 2, 4, 1, 2, 4], true);
    check("plane", [1, 4, 2, 4, 3, 4, 1, 2, 3], true);
    check("rank4", [1, 2, 4, 8, 3, 5, 9, 6, 10], true);
    check("bad_parallel", [1, 1, 1, 1, 2, 4, 8, 16, 32], false);
    check("bad_plane", [1, 2, 3, 1, 2, 3, 1, 4, 8], false);
}
