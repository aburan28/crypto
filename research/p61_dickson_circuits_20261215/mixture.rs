// Upper CDF bounds for first dependence. All probabilities in units of 1/S.
use std::fs::{self, File};
use std::io::{BufWriter, Write};
type N = u128;
const D: N = 2_305_843_010_027_268_528;
const V: N = 162_661_510_119_210_228;
const S: N = 1_000_000_000_000_000_000;
const B: usize = 243;
const K: usize = 2 * B + 1;

fn ceil(a: N, b: N) -> N {
    (a + b - 1) / b
}
fn binom(n: usize, k: usize) -> N {
    if n < k {
        return 0;
    }
    (1..=k).fold(1, |a, j| a * (n + 1 - j) as N / j as N)
}
fn capacity(d: usize, k: usize) -> N {
    let all: N = (1..=k).map(|i| (1 << i) * binom(d, i) * binom(k, i)).sum();
    all - if k == 7 { 2 * d as N } else { 0 }
}
fn scaled(mean: N, factor: N) -> N {
    (mean / V) * factor + (mean % V) * factor / V
}
fn prices(w: &mut impl Write, name: &str, mean: N) {
    for l in fs::read_to_string("cost.csv").unwrap().lines().skip(1) {
        let mut cols = l.split(',');
        let policy = cols.next().unwrap();
        let price = cols.next().unwrap().parse::<N>().unwrap();
        // The division before multiplication makes this a conservative floor.
        let misses_e9 = scaled(mean, D - V) / 1_000_000_000;
        writeln!(
            w,
            "{name},{policy},{price},{}",
            misses_e9 * price / 1_000_000_000
        )
        .unwrap();
    }
}
// Upper masses for the projected-rank lower comparison chain. Conditional
// on the projected rank being j, an incoming token can stall only inside
// a subspace of dimension B+j in the full ambient space.
fn advance(mass: &mut [N], p: &[N]) {
    for j in (0..=B).rev() {
        let stay = mass[j] * p[B + j].min(V);
        let rise = if j == 0 {
            0
        } else {
            mass[j - 1] * V.saturating_sub(p[B + j - 1])
        };
        mass[j] = ceil(stay + rise, V);
    }
    assert!((S..=S + K as N * (B as N + 1)).contains(&mass.iter().sum::<N>()));
}
fn curve(name: &str, f: &[N], w: &mut impl Write, summary: &mut impl Write) {
    assert!(f.windows(2).all(|p| p[0] <= p[1]));
    assert_eq!(f[K], S);
    let mut one = 0;
    let mut median = 0;
    let mut upper = f.to_vec();
    let mut lower = f.to_vec();
    let mut sum = 0;
    for n in 0..=8000 {
        let x = upper[0];
        let prev = upper[1];
        assert!(lower[0] <= x && x - lower[0] <= 2 * n);
        if x * 100 <= S {
            one = n;
        }
        if x * 2 < S {
            median = n;
        }
        if n % 200 == 0
            || (x * 100 <= S && ceil((D - V) * x + V * prev, D) * 100 > S)
            || (x * 2 < S && ceil((D - V) * x + V * prev, D) * 2 >= S)
            || n == one + 1
            || n == median + 1
        {
            writeln!(w, "{name},{n},{x}").unwrap();
        }
        sum += S - x;
        for i in 0..K {
            let a = ceil(upper[i] * (D - V) + upper[i + 1] * V, D);
            let b = (lower[i] * (D - V) + lower[i + 1] * V) / D;
            assert!(a >= upper[i] && a >= b);
            upper[i] = a;
            lower[i] = b;
        }
    }
    let mean = f.iter().map(|&x| S - x).sum::<N>();
    let den = S / 1_000_000;
    // Independent time-change check using the truncated mixed curve.
    // Compare in micro-units without forming sum*V.
    let draws = scaled(mean, D) / den;
    let misses = scaled(mean, D - V) / den;
    assert!((sum / (S / 1_000_000)) <= draws && draws - sum / (S / 1_000_000) <= 1);
    let token_one = f.iter().rposition(|&x| x * 100 <= S).unwrap();
    writeln!(
        summary,
        "{name},{token_one},{one},{median},{},{draws},{misses}",
        mean / (S / 1_000_000)
    )
    .unwrap();
}
fn file(path: &str) -> BufWriter<File> {
    BufWriter::new(File::create(path).unwrap())
}
fn main() {
    let data = fs::read_to_string("virtual.csv").unwrap();
    let base: Vec<N> = data
        .lines()
        .skip(1)
        .enumerate()
        .map(|(i, l)| {
            let (m, v) = l.split_once(',').unwrap();
            assert_eq!(m.parse::<usize>().unwrap(), i);
            v.parse().unwrap()
        })
        .collect();
    assert_eq!(base.len(), K + 1);
    let p: Vec<N> = (0..=4 * B).map(|i| capacity(i, 7)).collect();
    assert!(p
        .windows(3)
        .all(|a| a[1] >= a[0] && a[2] - a[1] >= a[1] - a[0]));
    let mut mass = vec![0; B + 1];
    mass[0] = S;
    let mut span = vec![0];
    let mut split = vec![0];
    let mut detail = file("bounds.csv");
    writeln!(detail, "tokens,span_cdf_e18,split_cdf_e18,loss_e18").unwrap();
    for d in 0..K {
        let excess: N = (0..=d.min(B)).map(|j| mass[j] * p[2 * (d - j)]).sum();
        let loss = ceil(S * capacity(d, 6) + excess, V);
        let product = |u: N| u + ceil((S - u) * p[d].min(V), V);
        span.push(base[d + 1].min(product(span[d])));
        let x = base[d + 1].min(product(split[d])).min(split[d] + loss);
        split.push(if d + 1 == K { S } else { x });
        assert!(x <= span[d + 1]);
        writeln!(
            detail,
            "{},{},{},{}",
            d + 1,
            span[d + 1],
            split[d + 1],
            loss
        )
        .unwrap();
        advance(&mut mass, &p);
    }
    let mut w = file("mixture.csv");
    writeln!(w, "method,draws,cdf_upper_e18").unwrap();
    let mut summary = file("stopping.csv");
    writeln!(summary,"method,tokens_1pct,draws_1pct,draws_below_half,tokens_floor_e6,draws_floor_e6,miss_floor_e6").unwrap();
    let mut price = file("pricing.csv");
    writeln!(price, "method,policy,probes,mean_miss_probes_floor").unwrap();
    for (name, f) in [("union", &base), ("span", &span), ("split", &split)] {
        curve(name, f, &mut w, &mut summary);
        prices(&mut price, name, f.iter().map(|&x| S - x).sum());
    }
    for f in [&mut w, &mut detail, &mut summary, &mut price] {
        f.flush().unwrap();
    }
}
