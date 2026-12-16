// Fixed cyclic controls for the seven-letter identity. No curve or input interface.
use std::collections::BTreeMap;

type Net = [i32; 3];
type Count = i64;

fn step(mut v: Net, letter: usize, sign: i32) -> Net {
    v[letter / 2] += if letter % 2 == 0 { sign } else { -sign };
    v
}

fn present(mask: usize, i: usize) -> Count {
    ((mask >> i) & 1) as Count
}

// Unrestricted formal walk counts. The residual can need at most four steps.
fn lattice(v: Net, n: usize, q: Count) -> Count {
    let norm: usize = v.iter().map(|x| x.unsigned_abs() as usize).sum();
    if norm > n || (n - norm) % 2 != 0 {
        return 0;
    }
    if norm == n {
        let fact = [1, 1, 2, 6, 24];
        return fact[n]
            / v.iter()
                .map(|x| fact[x.unsigned_abs() as usize])
                .product::<Count>();
    }
    match (n, norm) {
        (2, 0) => q,
        (3, 1) => 3 * (q - 1),
        (4, 0) => 3 * q * (q - 1),
        (4, 2) if v.iter().any(|x| x.abs() == 2) => 6 * q - 8,
        (4, 2) => 12 * q - 24,
        _ => unreachable!(),
    }
}

fn weights(k: usize, z: Net, mask: usize, q: usize) -> [[Count; 6]; 3] {
    let mut w = [[0; 6]; 3];
    let m = mask.count_ones() as Count;
    let size = q as Count;
    for (row, j) in [1, 3, 5].into_iter().enumerate() {
        if j <= k {
            continue;
        }
        for a in 0..q {
            let v = step(z.map(|x| -x), a, 1);
            let g: Count = (0..q)
                .filter(|&b| present(mask, b) == 1)
                .map(|b| lattice(step(v, b, -1), j - k - 1, size))
                .sum();
            let h: Count = w[0].iter().sum();
            let l: Count = w[1].iter().sum();
            w[row][a] = match j {
                1 => g,
                3 => g - h - w[0][a],
                5 => g - 3 * size * h - (3 * size - 6) * w[0][a] + 2 * w[0][a ^ 1] - l - w[1][a],
                _ => unreachable!(),
            };
            if j == 3 {
                let compact = match k {
                    0 => m + (size - 3) * present(mask, a) - present(mask, a ^ 1),
                    1 => m * Count::from(step(z, a, -1) == [0; 3]) + present(mask, a),
                    _ => g,
                };
                assert_eq!(w[1][a], compact);
            }
            assert!(w[row][a] >= 0);
        }
    }
    w
}

struct Group {
    r: usize,
    letters: Vec<usize>,
    ordinary: Vec<Vec<Count>>,
    half: Vec<Option<usize>>,
}

impl Group {
    fn new(r: usize, bases: &[usize]) -> Self {
        let letters: Vec<_> = bases.iter().flat_map(|&v| [v, r - v]).collect();
        let mut half = vec![None; r];
        for (i, x) in letters.iter().enumerate() {
            assert!(half[2 * x % r].replace(i).is_none());
        }
        let mut ordinary = vec![vec![0; r]; 8];
        ordinary[0][0] = 1;
        for j in 1..8 {
            for t in 0..r {
                ordinary[j][t] = letters
                    .iter()
                    .map(|x| ordinary[j - 1][(t + r - x) % r])
                    .sum();
            }
        }
        Self {
            r,
            letters,
            ordinary,
            half,
        }
    }

    fn legal(&self, z: usize, x: usize) -> bool {
        z != x && z + x != self.r
    }

    // Enumerate actual ordered words, using only cyclic addition to test legality.
    fn direct(&self, pos: usize, n: usize, out: &mut [Count]) {
        if n == 0 {
            out[pos] += 1;
            return;
        }
        for &x in &self.letters {
            if self.legal(pos, x) {
                self.direct((pos + x) % self.r, n - 1, out);
            }
        }
    }

    // Verify mask reuse at lengths <=3 and singleton translation at length four.
    fn check_cache(&self, ball: &BTreeMap<Net, usize>) {
        let q = self.letters.len();
        let by_image: BTreeMap<_, _> = ball.iter().map(|(&v, &x)| (x, v)).collect();
        let mut checked = 0;
        for t in 0..self.r {
            let cached = by_image.get(&t);
            for n in 1..=3 {
                for mask in 0..1 << q {
                    let mut ordinary = 0;
                    let mut saved = 0;
                    for (i, &x) in self.letters.iter().enumerate() {
                        if present(mask, i) == 0 {
                            continue;
                        }
                        ordinary += self.ordinary[n - 1][(t + self.r - x) % self.r];
                        if let Some(&v) = cached {
                            saved += lattice(step(v, i, -1), n - 1, q as Count);
                        }
                    }
                    assert_eq!(saved, ordinary);
                    checked += 1;
                }
            }
            for &x in &self.letters {
                let residual = (t + self.r - x) % self.r;
                let single = by_image
                    .get(&residual)
                    .map_or(0, |&v| lattice(v, 3, q as Count));
                assert_eq!(single, self.ordinary[3][residual]);
                checked += 1;
            }
        }
        assert_eq!(checked, self.r * (3 * (1 << q) + q));
    }

    fn run(&self, name: &str, good: bool) {
        let r = self.r;
        let q = self.letters.len();
        // Check all formal nets of radius three including zero, as in #8376.
        let mut ball = BTreeMap::from([([0; 3], 0)]);
        for _ in 0..3 {
            for (z, pos) in ball.clone() {
                for (b, x) in self.letters.iter().enumerate() {
                    let image = (pos + x) % r;
                    if let Some(old) = ball.insert(step(z, b, 1), image) {
                        assert_eq!(old, image);
                    }
                }
            }
        }
        let images = ball.values().collect::<std::collections::BTreeSet<_>>();
        assert_eq!(images.len() == ball.len(), good);
        if good {
            self.check_cache(&ball);
        }
        let mut states = BTreeMap::from([([0; 3], 1u64)]);
        let mut all_wrong = 0;
        for k in 0..=6 {
            let mut next = BTreeMap::new();
            let mut cases = 0u64;
            let mut wrong = 0;
            let mut without_double = 0;
            let mut supports_lost = 0;
            let mut unpruned = 0;
            let mut last_prune = 0;
            let mut mass = 0u64;
            for (&z, &copies) in &states {
                let pos = z
                    .iter()
                    .zip(self.letters.iter().step_by(2))
                    .map(|(&c, &x)| c * x as i32)
                    .sum::<i32>()
                    .rem_euclid(r as i32) as usize;
                let mut allow = 0;
                let mut truth = vec![vec![0; r]; q];
                for (b, &x) in self.letters.iter().enumerate() {
                    if self.legal(pos, x) {
                        allow |= 1 << b;
                        *next.entry(step(z, b, 1)).or_insert(0u64) += copies;
                        self.direct((pos + x) % r, 6 - k, &mut truth[b]);
                    }
                }
                for raw in 0..1usize << q {
                    let mask = raw & allow;
                    if raw != mask {
                        unpruned += 1;
                    }
                    if k == 6 {
                        for (b, x) in self.letters.iter().enumerate() {
                            if present(raw ^ mask, b) != 0 && pos == *x {
                                last_prune += 1;
                            }
                        }
                    }
                    let w = weights(k, z, mask, q);
                    let total = w.map(|row| row.iter().sum::<Count>());
                    for t in 0..r {
                        cases += 1;
                        let mut base = 0;
                        let mut expected = 0;
                        for (b, &x) in self.letters.iter().enumerate() {
                            if present(mask, b) != 0 {
                                base += self.ordinary[6 - k][(t + 2 * r - pos - x) % r];
                                expected += truth[b][t];
                            }
                        }
                        if raw + 1 == 1 << q {
                            mass += copies * expected as u64;
                        }
                        if t == 0 {
                            assert_eq!(expected, 0);
                            continue;
                        }
                        let mut answer = base;
                        for (i, n) in [5, 3, 1].into_iter().enumerate() {
                            if total[i] == 0 {
                                continue;
                            }
                            answer -= total[i] * self.ordinary[n][t];
                            for (a, x) in self.letters.iter().enumerate() {
                                answer -= w[i][a] * self.ordinary[n][(t + 2 * r - 2 * x) % r];
                            }
                        }
                        if answer != expected {
                            without_double += 1;
                        }
                        if k < 6 {
                            if let Some(index) = self.half[t] {
                                let s = self.letters[index];
                                for (a, x) in self.letters.iter().enumerate() {
                                    answer -= present(mask, a)
                                        * self.ordinary[5 - k][(s + 2 * r - pos - x) % r];
                                    answer += w[0][a] * self.ordinary[4][(s + 2 * r - 2 * x) % r];
                                }
                            }
                        }
                        if base > 0 && expected == 0 {
                            supports_lost += 1;
                        }
                        if answer != expected {
                            wrong += 1;
                        }
                        if good {
                            assert_eq!(answer, expected, "{name} {k} {z:?} {raw} {t}");
                        }
                    }
                }
            }
            let words = states.values().sum::<u64>();
            println!("{name},{r},{q},{k},{words},{},{cases},{unpruned},{last_prune},{mass},{supports_lost},{without_double},{wrong}",states.len());
            all_wrong += wrong;
            states = next;
        }
        assert_eq!(all_wrong == 0, good);
    }
}

fn main() {
    println!("case,r,q,k,prefixes,nets,checks,masks_pruned,k6_without_pruning_wrong,legal_words,raw_false_hits,without_double_wrong,wrong");
    Group::new(53, &[2, 5]).run("cancel", true);
    Group::new(127, &[1, 7, 18]).run("visible", true);
    Group::new(401, &[1, 7, 49]).run("separated", true);
    Group::new(53, &[1, 2]).run("short3", false);
    Group::new(61, &[1, 4]).run("short5", false);
    Group::new(127, &[1, 7, 35]).run("short6", false);
}
