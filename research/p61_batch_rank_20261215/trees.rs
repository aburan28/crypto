// Exhaustive optimization over decision trees in F_r^d, r^d <= 9.
// State = surviving inputs and common kernel of all positive normals.
// The score for z=a/b is the sum of z^misses times b^(survivors-1).
use std::collections::{BTreeSet, HashMap};

const RATIOS: [(u64, u64); 3] = [(1, 2), (2, 3), (4, 5)];

#[derive(Copy, Clone)]
struct Optimum {
    misses: u64,
    score: [u64; 3],
}

struct Problem {
    tests: BTreeSet<(u16, u16)>,
    finish: u32,
    cache: HashMap<(u16, u16), Optimum>,
    choices: usize,
}

impl Problem {
    fn solve(&mut self, inputs: u16, kernel: u16) -> Optimum {
        let size = inputs.count_ones();
        assert!(size > 0);
        if let Some(&v) = self.cache.get(&(inputs, kernel)) {
            return v;
        }
        let mut best = Optimum { misses: u64::MAX, score: [0; 3] };
        if kernel.count_ones() == self.finish {
            best.misses = 0;
            best.score = RATIOS.map(|(_, b)| u64::from(size) * b.pow(size - 1));
        } else {
            // Only a test with a possible independent hit can help.
            // An impossible positive wastes a miss. A dependent equality is
            // fixed by the earlier positive answers and does not raise rank.
            let options: Vec<_> = self.tests.iter().copied().collect();
            for (plane, direction) in options {
                let hit = inputs & plane;
                let smaller = kernel & direction;
                if hit == 0 || smaller == kernel {
                    continue;
                }
                self.choices += 1;
                let yes = self.solve(hit, smaller);
                let no = inputs ^ hit;
                let denied = no.count_ones();
                let failed = if no == 0 {
                    Optimum { misses: 0, score: [0; 3] }
                } else {
                    self.solve(no, kernel)
                };
                best.misses = best.misses.min(yes.misses + failed.misses + u64::from(denied));
                for (i, (a, b)) in RATIOS.iter().copied().enumerate() {
                    let score = b.pow(denied) * yes.score[i]
                        + a * b.pow(hit.count_ones() - 1) * failed.score[i];
                    best.score[i] = best.score[i].max(score);
                }
            }
        }
        assert_ne!(best.misses, u64::MAX);
        self.cache.insert((inputs, kernel), best);
        best
    }
}

fn dot(mut x: u32, mut y: u32, r: u32) -> u32 {
    let mut v = 0;
    while x > 0 && y > 0 {
        v += (x % r) * (y % r);
        x /= r;
        y /= r;
    }
    v % r
}

fn main() {
    println!("prime,dimension,rank,inputs,planes,states,choices,min_total_misses,max_half,max_two_thirds,max_four_fifths");
    for (r, d) in [(2u32, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1)] {
        let count = r.pow(d);
        let full = (1u16 << count) - 1;
        for n in 1..=d {
            let mut p = Problem {
                tests: BTreeSet::new(),
                finish: r.pow(d - n),
                cache: HashMap::new(),
                choices: 0,
            };
            for y in 1..count {
                let mut sets = vec![0u16; r as usize];
                for x in 0..count {
                    sets[dot(x, y, r) as usize] |= 1 << x;
                }
                for &plane in &sets {
                    p.tests.insert((plane, sets[0]));
                }
            }
            assert_eq!(p.tests.len() as u32, r * (count - 1) / (r - 1));
            let v = p.solve(full, full);
            assert_eq!(2 * v.misses, u64::from(count * n * (r - 1)));
            for (i, (a, b)) in RATIOS.iter().copied().enumerate() {
                let sum: u64 = (0..r).map(|j| a.pow(j) * b.pow(r - 1 - j)).sum();
                let predicted = u64::from(p.finish) * sum.pow(n) * b.pow(count - 1 - n * (r - 1));
                assert_eq!(v.score[i], predicted);
            }
            println!("{r},{d},{n},{count},{},{},{},{},{},{},{}",
                p.tests.len(), p.cache.len(), p.choices, v.misses,
                v.score[0], v.score[1], v.score[2]);
        }
    }
}
