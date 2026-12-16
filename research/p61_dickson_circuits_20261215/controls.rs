// Exact sign-circuit controls over F_17. Fixed finite matrices only.
// Each trial fixes the support and all magnitudes, then visits every signing.
use std::array::from_fn;

const P: i32 = 17;
type Matrix<const T: usize, const N: usize> = [[i32; N]; T];

// Delete row skip if skip<T. Use elimination without dividing by pivots.
fn rank<const T: usize, const N: usize>(mut a: Matrix<T, N>, skip: usize) -> usize {
    let mut height = T;
    if skip < T {
        height -= 1;
        a.swap(skip, height);
    }
    let mut r = 0;
    for j in 0..N {
        let Some(i) = (r..height).find(|&i| a[i][j] != 0) else {
            continue;
        };
        a.swap(i, r);
        let pivot = a[r][j];
        for i in r + 1..height {
            let k = a[i][j];
            if k != 0 {
                for col in j..N {
                    a[i][col] = (pivot * a[i][col] - k * a[r][col]).rem_euclid(P);
                }
            }
        }
        r += 1;
    }
    r
}
fn circuit<const T: usize, const N: usize>(x: Matrix<T, N>) -> bool {
    rank(x, T) == T - 1 && (0..T).all(|i| rank(x, i) == T - 1)
}

#[derive(Clone, Copy)]
struct Bound {
    num: u128,
    den: u128,
}
impl Bound {
    fn below(self, other: Self) -> bool {
        self.num * other.den < other.num * self.den
    }
}
struct Profile {
    rows: usize,
    components: usize,
    counts: [usize; 6], // column degree histogram, including empty columns
}
impl Profile {
    fn new<const T: usize, const N: usize>(a: &Matrix<T, N>) -> Self {
        let mut color: [usize; T] = from_fn(|i| i);
        let mut counts = [0; 6];
        for j in 0..N {
            let active: Vec<_> = (0..T).filter(|&i| a[i][j] != 0).collect();
            counts[active.len()] += 1;
            if let [i, k] = active[..] {
                let (old, new) = (color[i], color[k]);
                for c in &mut color {
                    if *c == old {
                        *c = new;
                    }
                }
            }
        }
        let components = (0..T).filter(|&i| color[i] == i).count();
        assert!(components > 0 && counts[2] >= T - components);
        Self {
            rows: T,
            components,
            counts,
        }
    }
    // z = 1/s. Keep both sides integral throughout.
    fn bound(&self, s: u128) -> Bound {
        let c = self.components;
        let mut num = (1u128 << (self.rows - c)) * s.pow((c - 1) as u32);
        let mut den = 1u128 << self.counts[2];
        for d in 3..=5 {
            let q8 = if d % 2 == 1 { 2 } else { 3 }; // 8 q_d
            for _ in 0..self.counts[d] {
                num *= 8 + q8 * (s - 1);
                den *= 8 * s;
            }
        }
        if s == 2 {
            // Independent expression: 2^(t-1-e2) (5/8)^(n3+n5) (11/16)^n4.
            let a = (self.counts[3] + self.counts[5]) as u32;
            let b = self.counts[4] as u32;
            let l = (1u128 << (self.rows - 1)) * 5u128.pow(a) * 11u128.pow(b);
            let r = (1u128 << self.counts[2]) * 8u128.pow(a) * 16u128.pow(b);
            assert_eq!(num * r, den * l);
        }
        Bound { num, den }
    }
}

#[derive(Default)]
struct Totals {
    masks: u64,
    signings: u64,
    circuits: u64,
    singleton: u64,
    cycle: u64,
    disconnected: u64,
    heavy: [u64; 3],
    tight: [u64; 2],
    quarter_better: u64,
    false_half: u64,
}
impl Totals {
    fn check<const T: usize, const N: usize>(&mut self, a: Matrix<T, N>) {
        let profile = Profile::new(&a);
        let mut entries = Vec::new();
        for (i, row) in a.iter().enumerate() {
            for (j, &x) in row.iter().enumerate() {
                assert!((0..=P / 2).contains(&x));
                if x != 0 {
                    entries.push((i, j));
                }
            }
        }
        let total = 1u64 << entries.len();
        let mut good = 0;
        for signs in 0..total {
            let mut signed = a;
            for (bit, &(i, j)) in entries.iter().enumerate() {
                if signs >> bit & 1 != 0 {
                    signed[i][j] = P - signed[i][j];
                }
            }
            good += u64::from(circuit(signed));
        }
        self.masks += 1;
        self.signings += total;
        self.circuits += good;
        self.cycle += u64::from(profile.counts[2] > T - profile.components);
        self.disconnected += u64::from(profile.components > 1);
        for d in 3..=5 {
            self.heavy[d - 3] += u64::from(profile.counts[d] > 0);
        }
        if profile.counts[1] != 0 {
            assert_eq!(good, 0);
            self.singleton += 1;
            return;
        }
        let exact = Bound {
            num: good.into(),
            den: total.into(),
        };
        let half = profile.bound(2);
        let quarter = profile.bound(4);
        for (i, bound) in [half, quarter].into_iter().enumerate() {
            assert!(!bound.below(exact));
            self.tight[i] += u64::from(!exact.below(bound));
        }
        assert!(!profile.bound(8).below(exact));
        self.quarter_better += u64::from(quarter.below(half) && quarter.num < quarter.den);
        // Intentionally wrong: removing z^(1-c) from the half bound.
        let wrong = Bound {
            num: half.num,
            den: half.den << (profile.components - 1),
        };
        self.false_half += u64::from(wrong.below(exact));
    }
    fn emit(&self, name: &str, t: usize, n: usize) {
        print!("{name},{t},{n}");
        for x in [
            self.masks,
            self.signings,
            self.circuits,
            self.singleton,
            self.cycle,
            self.disconnected,
            self.heavy[0],
            self.heavy[1],
            self.heavy[2],
            self.tight[0],
            self.tight[1],
            self.quarter_better,
            self.false_half,
        ] {
            print!(",{x}");
        }
        println!();
    }
}
fn exhaustive<const T: usize, const N: usize>() {
    let mut totals = Totals::default();
    for mask in 0..(1u64 << (T * N)) {
        let a: Matrix<T, N> = from_fn(|i| from_fn(|j| ((mask >> (i * N + j)) & 1) as i32));
        totals.check(a);
    }
    assert_eq!(totals.masks, 1 << (T * N));
    assert_eq!(totals.signings, 3u64.pow((T * N) as u32));
    totals.emit("ternary", T, N);
}
fn fixed<const T: usize, const N: usize>(name: &str, a: Matrix<T, N>) -> Totals {
    let mut totals = Totals::default();
    totals.check(a);
    totals.emit(name, T, N);
    totals
}

// Check the column anticoncentration inputs separately. Up to independent
// signs every nonzero F_17 entry has a unique representative in 1..=8.
fn column_peak(d: usize) -> u32 {
    let mut peak = 0;
    for mut code in 0..8u32.pow(d as u32) {
        let mut a = [0i32; 5];
        for x in &mut a[..d] {
            *x = (code % 8 + 1) as i32;
            code /= 8;
        }
        let mut count = 0;
        for signs in 0..1usize << d {
            let mut sum = 0;
            for (i, &x) in a[..d].iter().enumerate() {
                sum += if signs >> i & 1 == 0 { x } else { -x };
            }
            count += u32::from(sum % P == 0);
        }
        peak = peak.max(count);
    }
    peak
}
fn main() {
    assert_eq!(column_peak(3), 2);
    assert_eq!(column_peak(4), 6);
    assert_eq!(column_peak(5), 8);
    println!("case,rows,cols,masks,signings,circuits,singleton_masks,cycle_masks,disconnected_masks,d3_masks,d4_masks,d5_masks,tight_half,tight_quarter,quarter_stricter,wrong_half_fails");
    macro_rules! rectangle {
        ($r:literal) => {{
            exhaustive::<$r, 1>();
            exhaustive::<$r, 2>();
            exhaustive::<$r, 3>();
            exhaustive::<$r, 4>();
        }};
    }
    rectangle!(1);
    rectangle!(2);
    rectangle!(3);
    exhaustive::<4, 3>();

    // Four parallel edges impose three extra independent sign conditions.
    let p = fixed("parallel", [[1, 1, 1, 1], [1, 1, 1, 1]]);
    assert_eq!(p.circuits * 8, p.signings);
    assert_eq!(p.tight, [1, 1]);
    let cycle = fixed("triangle", [[1, 1, 0], [1, 0, 1], [0, 1, 1]]);
    assert_eq!(cycle.circuits * 2, cycle.signings);
    let bad = fixed("inconsistent", [[1, 1], [1, 2]]);
    assert_eq!(bad.circuits, 0);

    // Every pair of rows is independent for every signing since the
    // slopes ±1, ±2, ±3 are disjoint. The wrong half bound is 25/64.
    let disconnected = fixed("independent_pairs", [[1, 1], [1, 2], [1, 3]]);
    assert_eq!(disconnected.circuits, 64);
    assert_eq!(disconnected.false_half, 1);

    let a = fixed(
        "tree_heavy",
        [
            [1, 0, 0, 0, 1, 1],
            [1, 1, 0, 0, 1, 1],
            [0, 1, 1, 0, 1, 2],
            [0, 0, 1, 1, 1, 0],
            [0, 0, 0, 1, 2, 0],
        ],
    );
    assert_eq!(a.circuits * 16, a.signings);
    let b = fixed(
        "three_components",
        [
            [1, 0, 1, 1, 1],
            [1, 0, 0, 0, 1],
            [0, 1, 1, 2, 1],
            [0, 1, 0, 0, 1],
            [0, 0, 1, 3, 1],
        ],
    );
    assert!(b.circuits > 0);
    let c = fixed(
        "cycle_heavy",
        [
            [1, 1, 0, 0, 1, 1],
            [1, 0, 1, 0, 1, 1],
            [0, 1, 1, 0, 1, 1],
            [0, 0, 0, 1, 1, 1],
            [0, 0, 0, 1, 0, 2],
        ],
    );
    assert!(c.circuits > 0);
}
