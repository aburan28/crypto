// Fixed tiny cyclic controls. No curve, input files, targets or CLI.
use std::collections::BTreeSet;
type F = u64;
type Net = [i32; 4];
type Signals = [F; 8];
type W = [F; 8];
const P: F = 631;
const CODES: [i32; 4] = [1, 7, 29, 101];
const STAGES: [usize; 5] = [5, 15, 35, 63, 105];
const FIRST: F = 487;
fn pow(mut a: F, mut e: usize) -> F {
    let mut x = 1;
    while e > 0 {
        if e & 1 != 0 {
            x = x * a % P;
        }
        a = a * a % P;
        e >>= 1;
    }
    x
}
fn inv(a: F) -> F {
    assert_ne!(a, 0);
    pow(a, P as usize - 2)
}
fn sub(a: F, b: F) -> F {
    (a + P - b) % P
}
fn factor(i: usize, t: F) -> F {
    let z = sub(t, 1 + (i / 2) as F);
    if i % 2 == 0 {
        z
    } else {
        inv(z)
    }
}
fn val(v: &[F], t: F) -> F {
    v.iter().rev().fold(0, |x, a| (x * t + a) % P)
}
fn trim(a: &mut Vec<F>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}
fn div(mut a: Vec<F>, b: &[F]) -> (Vec<F>, Vec<F>) {
    let c = inv(*b.last().unwrap());
    let mut q = vec![0; a.len()];
    while a.len() >= b.len() {
        let i = a.len() - b.len();
        q[i] = a[i + b.len() - 1] * c % P;
        for j in 0..b.len() {
            a[i + j] = sub(a[i + j], q[i] * b[j] % P);
        }
        trim(&mut a);
    }
    trim(&mut q);
    (q, a)
}
fn strip(a: Vec<F>, b: Vec<F>) -> (Vec<F>, Vec<F>) {
    let (mut x, mut y) = (a.clone(), b.clone());
    while !y.is_empty() {
        let rem = div(x, &y).1;
        x = y;
        y = rem;
    }
    let c = inv(*x.last().unwrap());
    x.iter_mut().for_each(|z| *z = *z * c % P);
    let ((u, r), (v, s)) = (div(a, &x), div(b, &x));
    assert!(r.is_empty() && s.is_empty());
    (u, v)
}
// Solve the seven monic equations. Free coordinates are set to zero.
fn solve(y: &Signals, h: usize) -> Option<(Vec<F>, Vec<F>)> {
    let mut a = [[0u64; 8]; 7];
    for j in 0..7 {
        let t = FIRST + j as F;
        let r = y[j + 1] * inv(y[0]) % P;
        for i in 0..7 {
            a[j][i] = if i < h {
                pow(t, i)
            } else {
                sub(0, r * pow(t, i - h) % P)
            };
        }
        a[j][7] = sub(r * pow(t, 7 - h) % P, pow(t, h));
    }
    let mut pos = Vec::new();
    for i in 0..7 {
        let j = pos.len();
        let Some(p) = (j..7).find(|&p| a[p][i] != 0) else {
            continue;
        };
        a.swap(p, j);
        pos.push(i);
        let o = inv(a[j][i]);
        for x in &mut a[j] {
            *x = *x * o % P;
        }
        for u in 0..7 {
            if u == j {
                continue;
            }
            let c = a[u][i];
            for v in i..8 {
                a[u][v] = sub(a[u][v], c * a[j][v] % P);
            }
        }
    }
    if a[pos.len()..].iter().any(|r| r[7] != 0) {
        return None;
    }
    let mut v = [0; 7];
    for (j, &i) in pos.iter().enumerate() {
        v[i] = a[j][7];
    }
    let (mut u, mut d) = (v[..h].to_vec(), v[h..].to_vec());
    u.push(1);
    d.push(1);
    let (u, d) = strip(u, d);
    for j in 0..7 {
        let t = FIRST + j as F;
        if val(&d, t) == 0 || val(&u, t) * y[0] % P != val(&d, t) * y[j + 1] % P {
            return None;
        }
    }
    Some((u, d))
}
fn decode(y: &Signals, h: usize, b: usize) -> Option<Net> {
    let (u, d) = solve(y, h)?;
    let mut v: Net = [0; 4];
    for (mut a, s) in [(u, 1), (d, -1)] {
        for i in 1..=b {
            let z = i as F;
            while val(&a, z) == 0 {
                v[i - 1] += s;
                a = div(a, &[P - z, 1]).0;
            }
        }
        if a != [1] {
            return None;
        }
    }
    if v.iter().any(|x| x.abs() == 7) {
        None
    } else {
        Some(v)
    }
}
fn verify(v: &Net, t: usize, r: usize, labels: &[usize]) -> bool {
    let z: i32 = v.iter().map(|x| x.abs()).sum();
    let x: i32 = v.iter().zip(labels).map(|(a, &b)| *a * b as i32).sum();
    z <= 7 && z % 2 == 1 && !v.iter().any(|x| x.abs() == 7) && x.rem_euclid(r as i32) == t as i32
}
#[derive(Clone)]
struct Term {
    ids: [usize; 7],
    ways: F,
    net: Net,
}
fn terms(a: &[usize], r: usize) -> Vec<Vec<Term>> {
    fn go(a: &[usize], out: &mut [Vec<Term>], ids: &mut [usize; 7], j: usize, lo: usize) {
        if j < 7 {
            for i in lo..a.len() {
                ids[j] = i;
                go(a, out, ids, j + 1, i);
            }
            return;
        }
        if ids[0] == ids[6] {
            return;
        }
        let mut t = 0;
        let mut n = [0; 8];
        let mut ways = 5040;
        let mut net = [0; 4];
        for &i in ids.iter() {
            t += a[i];
            n[i] += 1;
            ways /= n[i];
            net[i / 2] += 1 - 2 * (i as i32 % 2);
        }
        let r = out.len();
        out[t % r].push(Term {
            ids: *ids,
            ways,
            net,
        });
    }
    let mut out = vec![Vec::new(); r];
    go(a, &mut out, &mut [0; 7], 0, 0);
    out
}
fn product(x: &Term, w: &W) -> F {
    x.ids.iter().fold(x.ways, |y, &i| y * w[i] % P)
}
fn sum(ts: &[Term], w: &W) -> F {
    ts.iter().map(|x| product(x, w)).sum::<F>() % P
}
fn convolution(a: &[usize], r: usize, w: &W) -> Vec<F> {
    let mut f = vec![0; r];
    f[0] = 1;
    for _ in 0..7 {
        let mut g = vec![0; r];
        for (x, c) in f.iter().enumerate() {
            if *c != 0 {
                for (i, &l) in a.iter().enumerate() {
                    g[(x + l) % r] += c * w[i];
                }
            }
        }
        f = g.into_iter().map(|x| x % P).collect();
    }
    for (i, &l) in a.iter().enumerate() {
        let x = 7 * l % r;
        f[x] = sub(f[x], pow(w[i], 7));
    }
    f
}

// Independent coefficient map for ordinary interpolation or the cyclic DFT.
struct Image {
    n: usize,
    offset: i32,
    codes: Net,
    points: Vec<F>,
    inverse: Vec<Vec<F>>,
}
impl Image {
    fn new(m: usize, integer: bool) -> Self {
        let d = if integer { 7 * (m - 1) } else { 0 };
        let n = if integer { 2 * d + 1 } else { m };
        let codes = CODES.map(|x| x % (m as i32));
        let points: Vec<_> = if integer {
            (1..=n as F).collect()
        } else {
            let root = (1..P)
                .find(|&x| pow(x, n) == 1 && (1..n).all(|j| pow(x, j) != 1))
                .unwrap();
            (0..n).map(|j| pow(root, j)).collect()
        };
        let mut inverse = vec![vec![0; n]; n];
        for (j, &z) in points.iter().enumerate() {
            if integer {
                let mut poly = vec![1];
                for &other in &points {
                    if z == other {
                        continue;
                    }
                    let mut next = vec![0; poly.len() + 1];
                    for (i, &x) in poly.iter().enumerate() {
                        next[i] = sub(next[i], x * other % P);
                        next[i + 1] = x;
                    }
                    poly = next;
                }
                let f = pow(z, d) * inv(val(&poly, z)) % P;
                for i in 0..n {
                    inverse[i][j] = poly[i] * f % P;
                }
            } else {
                for (i, row) in inverse.iter_mut().enumerate() {
                    row[j] = inv(n as F * pow(z, i) % P);
                }
            }
        }
        Self {
            n,
            offset: d as i32,
            codes,
            points,
            inverse,
        }
    }
    fn index(&self, v: &Net) -> usize {
        let a = self.offset + v.iter().zip(self.codes).map(|(x, y)| *x * y).sum::<i32>();
        if self.offset > 0 {
            assert!(a >= 0 && a < self.n as i32);
        }
        a.rem_euclid(self.n as i32) as usize
    }
    fn read(&self, ts: &[Term], w: &W) -> Vec<Signals> {
        let mut data = vec![[0; 8]; self.n];
        let mut reference = vec![[0; 8]; self.n];
        for b in 0..8 {
            let tagged: W = std::array::from_fn(|i| {
                if b == 0 {
                    w[i]
                } else {
                    w[i] * factor(i, FIRST + b as F - 1) % P
                }
            });
            for x in ts {
                let slot = self.index(&x.net);
                reference[slot][b] = (reference[slot][b] + product(x, &tagged)) % P;
            }
            let samples: Vec<_> = self
                .points
                .iter()
                .map(|&z| {
                    let ws = std::array::from_fn(|i| {
                        let u = pow(z, self.codes[i / 2] as usize);
                        tagged[i] * (if i % 2 == 0 { u } else { inv(u) }) % P
                    });
                    sum(ts, &ws)
                })
                .collect();
            for i in 0..self.n {
                data[i][b] = self.inverse[i]
                    .iter()
                    .zip(&samples)
                    .map(|(x, y)| x * y)
                    .sum::<F>()
                    % P;
            }
        }
        assert_eq!(data, reference);
        data
    }
}
fn verified_bucket(out: &[Signals], labels: &[usize], r: usize, t: usize) -> bool {
    for y in out {
        if y[0] != 0 {
            for h in 0..=7 {
                if let Some(v) = decode(y, h, labels.len()) {
                    if verify(&v, t, r, labels) {
                        return true;
                    }
                }
            }
        }
    }
    false
}
// Signed polarization of five successive masks with repeated suffix w.
fn polar(ts: &[Term], blocks: &[W], w: &W) -> (F, u64) {
    let d = blocks.len();
    let mut z = 0;
    let mut calls = 0;
    for mask in 0usize..1 << (d - 1) {
        let mut base = blocks[0];
        for j in 1..d {
            let sign = if mask >> (j - 1) & 1 == 1 { P - 1 } else { 1 };
            for i in 0..8 {
                base[i] = (base[i] + sign * blocks[j][i]) % P;
            }
        }
        let rep = 7 - d;
        let mut choose = 1;
        for k in 0..=rep {
            let sign = if (mask.count_ones() as usize + k) % 2 == 1 {
                P - 1
            } else {
                1
            };
            let shift = (P + rep as F - 2 * k as F) % P;
            let weights = std::array::from_fn(|i| (base[i] + shift * w[i]) % P);
            z = (z + sign * choose * sum(ts, &weights)) % P;
            calls += 1;
            choose = choose * (rep - k) as F / (k + 1) as F;
        }
    }
    (z * inv(64 * 5040 % P) % P, calls)
}
fn masked(a: &[usize], r: usize, t: usize, blocks: &[W], w: &W) -> F {
    let mut f = vec![0; r];
    f[0] = 1;
    let mut pure = [1; 8];
    for j in 0..7 {
        let v = blocks.get(j).unwrap_or(w);
        let mut g = vec![0; r];
        for (x, c) in f.iter().enumerate() {
            if *c != 0 {
                for (i, &l) in a.iter().enumerate() {
                    g[(x + l) % r] += c * v[i];
                }
            }
        }
        f = g.into_iter().map(|x| x % P).collect();
        for i in 0..a.len() {
            pure[i] = pure[i] * v[i] % P;
        }
    }
    for (i, &l) in a.iter().enumerate() {
        if 7 * l % r == t {
            f[t] = sub(f[t], pure[i]);
        }
    }
    f[t]
}
fn fallback(a: &[usize], r: usize, t: usize, ts: &[Term], w: &W) -> u64 {
    let mut parent = sum(ts, w);
    assert_ne!(parent, 0);
    let mut blocks: Vec<W> = Vec::new();
    let mut ids = Vec::new();
    let mut calls = 0;
    for _ in 0..5 {
        let (mut lo, mut hi) = (0, a.len());
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            blocks.push(std::array::from_fn(|i| {
                if (lo..mid).contains(&i) {
                    w[i]
                } else {
                    0
                }
            }));
            let (test, c) = polar(ts, &blocks, w);
            calls += c;
            assert_eq!(test, masked(a, r, t, &blocks, w));
            blocks.pop();
            if test != 0 {
                parent = test;
                hi = mid;
            } else {
                lo = mid;
            }
        }
        blocks.push(std::array::from_fn(|i| if i == lo { w[i] } else { 0 }));
        ids.push(lo);
        assert_eq!(parent, masked(a, r, t, &blocks, w));
    }
    assert!(calls <= 119 * (a.len() - 1).ilog2() as u64 + 119);
    let x = ids.iter().map(|&i| a[i]).sum::<usize>();
    for (i, &l) in a.iter().enumerate() {
        if let Some(j) = a.iter().position(|&k| (x + l + k) % r == t) {
            if ids.iter().any(|&p| p != i) || i != j {
                return calls;
            }
        }
    }
    panic!("no mixed completion")
}

fn fixture(name: &str, r: usize, labels: &[usize]) {
    let a: Vec<_> = labels.iter().flat_map(|&x| [x, r - x]).collect();
    let w: W = std::array::from_fn(|i| i as F + 1);
    let ts = terms(&a, r);
    let screen = convolution(&a, r, &w);
    let mut singleton = BTreeSet::new();
    let mut sweep = 0;
    let mut hits = 0;
    let mut passes = 0;
    let images: Vec<_> = std::iter::once(Image::new(1, false))
        .chain(STAGES.map(|m| Image::new(m, false)))
        .chain([2, 3, 4, 8, 9].map(|m| Image::new(m, true)))
        .collect();
    let mut buckets = 0;
    let mut found = [0; 7];
    let mut forced = 0;
    let mut calls = 0;
    for t in 0..r {
        let list = &ts[t];
        let total = sum(list, &w);
        assert_eq!(screen[t], total);
        if t == 0 || list.is_empty() {
            continue;
        }
        hits += 1;
        let mut coeff = [0; 8];
        for x in list {
            let power = x.ids.iter().filter(|&&i| i == 0).count();
            coeff[power] = (coeff[power] + product(x, &w)) % P;
            if singleton.insert(x.net) {
                let h = x.ids.iter().filter(|&&i| i % 2 == 0).count();
                let y = Image::new(1, false).read(std::slice::from_ref(x), &w)[0];
                assert_eq!(decode(&y, h, labels.len()), Some(x.net));
                assert!(verify(&x.net, t, r, labels));
            }
        }
        for z in 1..P {
            if val(&coeff, z) == 0 {
                let mut w2 = w;
                w2[0] = z;
                assert_eq!(sum(list, &w2), 0);
                sweep += 1;
            }
        }
        if total == 0 {
            continue;
        }
        passes += 1;
        let mut first = 6;
        for (j, image) in images.iter().enumerate() {
            let out = image.read(list, &w);
            buckets += out.len() * 8;
            if j <= 5 && j < first && verified_bucket(&out, labels, r, t) {
                first = j;
            }
        }
        found[first] += 1;
        // A zero hash only repeats the initial bucket. Replay the resulting
        // fallback on every unresolved input, including the naturally stuck ones.
        if first != 0 {
            forced += 1;
            calls += fallback(&a, r, t, list, &w);
        }
    }
    assert_eq!(found.iter().sum::<usize>(), passes);
    println!(
        "{name},{r},{hits},{passes},{},{sweep},{buckets},{},{},{},{},{},{},{},{forced},{calls}",
        singleton.len(),
        found[0],
        found[1],
        found[2],
        found[3],
        found[4],
        found[5],
        found[6]
    );
}
fn main() {
    // A valid common factor vanishing at the first sample must disappear
    // before testing the denominator of (X-1)·(X-T)/(X-T).
    let w = FIRST;
    let (u, v) = strip(vec![w, P - w - 1, 1], vec![P - w, 1]);
    assert_eq!(u, [P - 1, 1]);
    assert_eq!(v, [1]);
    assert_eq!(STAGES.iter().sum::<usize>(), 223);
    println!("case,order,hits,pass,nets,sweep_lost,scalar_cells,initial,m5,m15,m35,m63,m105,unresolved,forced_fallback,forced_polar_calls");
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
        fixture(name, r, labels);
    }
}
