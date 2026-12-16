// Fixed enumerations of small cyclic fixtures. No target input, curve
// operations, recovered scalar or command-line parameter.
include!("field.rs");
use std::collections::{BTreeMap, BTreeSet};
type Counts = BTreeMap<[i8; 4], u64>;
// Finite exercise in implicit recovery. Check roots by trying every
// word code in the tiny, endpoint-independent alphabet universe.
// This replaces general polynomial factorization only for these controls.
fn polynomial(s: &[F], m: usize) -> Option<Vec<F>> {
    let mut eq = (0..m).map(|i| s[i..=i + m].to_vec()).collect::<Vec<_>>();
    for j in 0..m {
        let pick = (j..m).find(|&i| eq[i][j] != ZERO)?;
        eq.swap(j, pick);
        let a = eq[j][j].inv();
        for x in &mut eq[j] {
            *x = *x * a;
        }
        let pivot = eq[j].clone();
        for (i, row) in eq.iter_mut().enumerate() {
            if i == j {
                continue;
            }
            let v = row[j];
            for u in j..=m {
                row[u] = row[u] - v * pivot[u];
            }
        }
    }
    Some(eq.iter().map(|row| ZERO - row[m]).collect())
}
// Independent count via the multinomial on each distribution of
// cancelled pairs, without reading the enumerated word inventory.
fn ordered(net: &Net, ids: &[u64]) -> u64 {
    let fact = [1, 1, 2, 6, 24, 120, 720, 5040];
    let mut v = [0u64; 8];
    v[0] = 5040;
    for id in ids {
        let k = net.0.iter().chain(&net.1).filter(|x| x == &id).count();
        let mut w = [0; 8];
        for i in 0..=7 {
            for j in 0..=3 {
                let l = i + k + 2 * j;
                if l > 7 {
                    continue;
                }
                let d = fact[k + j] * fact[j];
                assert_eq!(v[i] % d, 0);
                w[l] += v[i] / d;
            }
        }
        v = w;
    }
    v[7]
}
fn forced_tie() {
    let ids = (1..=486).collect::<Vec<u64>>();
    let roots: Vec<_> = ids
        .iter()
        .copied()
        .filter(|&x| scalar(x).pow(7) == ONE)
        .collect();
    assert_eq!(roots.len(), 7);
    let pos = (roots.clone(), vec![]);
    let neg = (vec![], roots);
    assert_ne!(pos, neg);
    assert_eq!(code(&pos), ONE);
    assert_eq!(code(&neg), ONE);
    assert_eq!(interpolate(ONE, 0, &ids), Some(neg));
    assert_eq!(interpolate(ONE, 7, &ids), Some(pos));
    assert_ne!(scalar(720) * (ONE + Z.pow(7)), ZERO);
}

struct Model {
    r: usize,
    ids: Vec<u64>,
    value: Vec<usize>,
}
impl Model {
    fn net(&self, mag: &[i8; 4]) -> Net {
        let mut v = (vec![], vec![]);
        for (&x, &k) in self.ids.iter().zip(mag) {
            for _ in 0..k.abs() {
                if k > 0 {
                    v.0.push(x)
                } else {
                    v.1.push(x)
                }
            }
        }
        v
    }
    fn enumerate(
        &self,
        k: usize,
        sum: usize,
        mag: [i8; 4],
        valid: bool,
        all: &mut [Counts],
        legal: &mut [bool],
    ) {
        if k == 7 {
            if valid {
                legal[sum] = true;
            }
            *all[sum].entry(mag).or_default() += 1;
            return;
        }
        for (i, &x) in self.value.iter().enumerate() {
            let ok = valid && (k == 0 || (sum != x && sum != self.r - x));
            for s in [-1i8, 1] {
                let mut t = mag;
                t[i] += s;
                self.enumerate(
                    k + 1,
                    (sum + if s == 1 { x } else { self.r - x }) % self.r,
                    t,
                    ok,
                    all,
                    legal,
                );
            }
        }
    }
    // Compute all coefficients via seven cyclic convolutions,
    // independently of the enumeration and rational interpolation.
    fn coefficients(&self, j: u64) -> Vec<F> {
        let mut letters = vec![];
        for (&i, &a) in self.ids.iter().zip(&self.value) {
            let w = (Z - scalar(i)).pow(j);
            letters.extend([(a, Z * w), (self.r - a, w.inv())]);
        }
        let mut v = vec![ZERO; self.r];
        v[0] = ONE;
        for _ in 0..7 {
            let mut out = vec![ZERO; self.r];
            for (i, &v0) in v.iter().enumerate() {
                if v0 == ZERO {
                    continue;
                }
                for &(a, w) in &letters {
                    let index = (i + a) % self.r;
                    out[index] = out[index] + v0 * w;
                }
            }
            v = out;
        }
        for (a, w) in letters {
            let index = 7 * a % self.r;
            v[index] = v[index] - w.pow(7);
        }
        for x in &mut v {
            *x = *x * scalar(inv(7));
        }
        v
    }
    // Evaluate the polynomial representatives at 0..d-1, pass only
    // base-field weights to a cyclic convolution, interpolate at Z.
    fn project(&self, j: u64, d: u64) -> Vec<F> {
        let mut output = vec![ZERO; self.r];
        for x in 0..d {
            let mut basis = ONE;
            for y in 0..d {
                if y != x {
                    basis = basis * (Z - scalar(y)) * scalar(inv((x + P - y) % P));
                }
            }
            let project = |v: F| v.0.iter().rev().fold(0u64, |a, &c| (a * x + c) % P);
            let mut letters = vec![];
            for (&id, &a) in self.ids.iter().zip(&self.value) {
                let w = (Z - scalar(id)).pow(j);
                letters.extend([(a, project(Z * w)), (self.r - a, project(w.inv()))]);
            }
            let mut v = vec![0u64; self.r];
            v[0] = 1;
            for _ in 0..7 {
                let mut step = vec![0u64; self.r];
                for (index, &u) in v.iter().enumerate() {
                    if u != 0 {
                        for &(a, w) in &letters {
                            step[(index + a) % self.r] += u * w;
                        }
                    }
                }
                for x in &mut step {
                    *x %= P;
                }
                v = step;
            }
            for (a, w) in letters {
                let pure = (0..7).fold(1, |v, _| v * w % P);
                let i = 7 * a % self.r;
                v[i] = (v[i] + P - pure) % P;
            }
            for (value, u) in output.iter_mut().zip(v) {
                *value = *value + basis * scalar(u * inv(7));
            }
        }
        output
    }
    fn trial(&self, name: &str) {
        let r = self.r;
        let mut all = vec![Counts::new(); r];
        let mut legal = vec![false; r];
        self.enumerate(0, 0, [0; 4], true, &mut all, &mut legal);
        let mut rows = vec![BTreeMap::<F, F>::new(); r];
        let (mut pure, mut raw, mut hits, mut checked, mut short, mut max, mut nonzero) =
            (0, 0, 0, 0, 0, 0, true);
        for t in 0..r {
            let mut count = 0;
            for (v, &w) in &all[t] {
                raw += w;
                if v.iter().any(|&x| x.abs() == 7) {
                    assert_eq!(w, 1);
                    pure += 1;
                    continue;
                }
                assert_eq!(w % 7, 0);
                let word = self.net(v);
                let h = (7 + word.0.len() - word.1.len()) / 2;
                let root = code(&word);
                let got = interpolate(root, h, &self.ids).unwrap();
                assert_eq!(word, got);
                checked += 1;
                short += usize::from(word.0.len() + word.1.len() < 7);
                let mut candidates = BTreeSet::new();
                for h in 0..=7 {
                    if let Some(candidate) = interpolate(root, h, &self.ids) {
                        assert!(candidates.insert(candidate));
                    }
                }
                assert!(candidates.contains(&word));
                let entry = rows[t].entry(root).or_insert(ZERO);
                *entry = *entry + scalar(w / 7) * Z.pow(h as u64);
                count += 1;
            }
            if t != 0 {
                assert_eq!(count > 0, legal[t]);
                hits += usize::from(legal[t]);
            }
            max = max.max(count);
            nonzero &= rows[t].values().all(|&w| w != ZERO);
        }
        assert_eq!(raw, (2 * self.ids.len() as u64).pow(7));
        assert_eq!(pure, 2 * self.ids.len());
        assert!(nonzero);
        let mut differ = 0;
        let mut streams = vec![vec![]; r];
        let mut expected = rows.clone();
        for j in 0..2 * max {
            let obs = self.coefficients(j);
            if j < 3 {
                assert_eq!(obs, self.project(j, 43));
                differ += obs
                    .iter()
                    .zip(self.project(j, 42))
                    .filter(|(x, y)| **x != *y)
                    .count();
            }
            for t in 0..r {
                let mut sum = ZERO;
                for (&x, y) in &mut expected[t] {
                    sum = sum + *y;
                    *y = *y * x;
                }
                assert_eq!(sum, obs[t]);
                streams[t].push(obs[t]);
            }
        }
        let universe: BTreeSet<_> = rows.iter().flat_map(|m| m.keys().copied()).collect();
        let (mut trials, mut early, mut decoded) = (0, 0, 0);
        for t in 1..r {
            let total = all[t]
                .iter()
                .filter(|(v, _)| v.iter().all(|a| a.abs() != 7))
                .map(|(_, &w)| w / 7)
                .sum::<u64>();
            if total == 0 {
                assert!(!legal[t]);
                continue;
            }
            for m in 1..=max as usize {
                trials += 1;
                let Some(poly) = polynomial(&streams[t][..2 * m], m) else {
                    continue;
                };
                let mut got = BTreeSet::new();
                for &root in &universe {
                    if poly.iter().rev().fold(ONE, |y, &c| y * root + c) != ZERO {
                        continue;
                    }
                    for h in 0..8 {
                        let Some(v) = interpolate(root, h, &self.ids) else {
                            continue;
                        };
                        if v.0.len() == 7 && v.0[0] == v.0[6] || v.1.len() == 7 && v.1[0] == v.1[6]
                        {
                            continue;
                        }
                        let sum = |ids: &[u64]| {
                            ids.iter()
                                .map(|&a| self.value[a as usize - 1])
                                .sum::<usize>()
                                % r
                        };
                        if (sum(&v.0) + r - sum(&v.1)) % r == t {
                            got.insert(v);
                        }
                    }
                }
                let mass = got.iter().map(|v| ordered(v, &self.ids) / 7).sum::<u64>();
                if mass != total {
                    early += 1;
                    continue;
                }
                let reference = all[t]
                    .keys()
                    .filter(|v| v.iter().all(|a| a.abs() != 7))
                    .map(|v| self.net(v))
                    .collect::<BTreeSet<_>>();
                assert_eq!(got, reference);
                assert_eq!(m, rows[t].len());
                decoded += 1;
                break;
            }
        }
        assert_eq!(decoded, hits);
        println!(
            "{name},{r},{raw},{hits},{checked},{short},{max},{},{trials},{early},{decoded},{differ}",
            2 * max * r as u64
        );
    }
}
fn main() {
    forced_tie();
    assert_eq!(Z.pow(7), scalar(2));
    assert_eq!(Z.pow(SIZE - 1), ONE);
    println!("case,order,ordered_words,nonzero_hits,nets,shorter,largest_fiber,moments,attempts,rejected_early_fit,decoded,wrong_42_of_first_three");
    for (name, r, labels) in [
        ("cancel", 53, &[2, 5][..]),
        ("visible", 127, &[1, 7, 18]),
        ("four", 2017, &[2, 5, 37, 257]),
        ("short5", 61, &[1, 4]),
        ("short6", 127, &[1, 7, 35]),
        ("dense", 53, &[1, 2, 3, 4]),
        ("four_tie", 1009, &[1, 16, 61]),
        ("residual_tie", 10009, &[1, 16, 257, 577]),
    ] {
        Model {
            r,
            ids: (1..=labels.len() as u64).collect(),
            value: labels.to_vec(),
        }
        .trial(name);
    }
}
