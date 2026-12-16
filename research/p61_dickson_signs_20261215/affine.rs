// The builder prepends the public P-61 torus definitions up to main.
// Independent check of the frozen, target-free five-sum sample statistics.
const N: usize = 1 << 25;
const BLOCK: usize = 1024;

fn lifts() -> Vec<Point> {
    let g = fp2_pow(norm_one_generator(), (P + 1) / 4096);
    let mut out = Vec::new();
    for i in 0..1024 {
        let Fp2(u, _) = fp2_pow(g, 2 * i + 1);
        let x = add(u, u);
        assert_eq!((0..10).fold(x, |a, _| sub(mul(a, a), 2)), 0);
        let y = pow(rhs(x), (P + 1) / 4);
        if mul(y, y) == rhs(x) {
            assert_ne!(y, 0);
            out.push(Point { x, y });
        }
    }
    out.sort_unstable_by_key(|t| t.x);
    assert_eq!(out.len(), 486);
    assert!(out.windows(2).all(|w| w[0].x < w[1].x));
    out
}

fn eval_at(c: &[u64], t: u64) -> u64 {
    c.iter().rev().fold(0, |v, &a| add(mul(v, t), a))
}

// Pascal recurrence on the forward differences of the frozen polynomial.
fn differences(c: &[u64]) -> Vec<u64> {
    let mut row: Vec<_> = (0..c.len()).map(|i| eval_at(c, i as u64)).collect();
    let mut d = vec![];
    while !row.is_empty() {
        d.push(row[0]);
        for j in 1..row.len() {
            row[j - 1] = sub(row[j], row[j - 1]);
        }
        row.pop();
    }
    d
}

fn word(mut v: u64, points: &[Point]) -> [Point; 5] {
    let mask = v & 15;
    v >>= 4;
    let mut ranks = [0usize; 5];
    let mut out = [points[0]; 5];
    for j in 0..5 {
        let count = (486 - j) as u64;
        let mut index = (v % count) as usize;
        v /= count;
        ranks[j] = index;
        // Undo earlier deletions from the last one to the first.
        for &k in ranks[..j].iter().rev() {
            if index >= k {
                index += 1;
            }
        }
        let mut t = points[index];
        if j > 0 && (mask >> (j - 1)) & 1 != 0 {
            t.y = P - t.y;
        }
        out[j] = t;
    }
    out
}

fn sample(c: &[u64], points: &[Point]) -> Vec<u64> {
    let mut d = differences(c);
    let mut xs = Vec::with_capacity(N);
    let mut terms = vec![[points[0]; 5]; BLOCK];
    let mut product = vec![1; BLOCK + 1];
    for chunk in 0..N / BLOCK {
        assert_eq!(d[0], eval_at(c, (chunk * BLOCK) as u64));
        for t in &mut terms {
            *t = word(d[0], points);
            for j in 1..d.len() {
                d[j - 1] = add(d[j - 1], d[j]);
            }
        }
        // Independent affine chord calculation, with one inversion per column.
        for j in 1..5 {
            for (i, t) in terms.iter().enumerate() {
                product[i + 1] = mul(product[i], sub(t[j].x, t[0].x));
            }
            assert_ne!(product[BLOCK], 0);
            let mut back = inv(product[BLOCK]);
            for (i, t) in terms.iter_mut().enumerate().rev() {
                let (a, b) = (t[0], t[j]);
                let inverse = mul(back, product[i]);
                back = mul(back, sub(b.x, a.x));
                let m = mul(sub(b.y, a.y), inverse);
                let x = sub(sub(mul(m, m), a.x), b.x);
                t[0] = Point {
                    x,
                    y: sub(mul(m, sub(a.x, x)), a.y),
                };
            }
            assert_eq!(back, 1);
        }
        for t in &terms {
            assert!(on_curve(t[0]));
            xs.push(t[0].x);
        }
    }
    assert_eq!(xs.len(), N);
    assert_eq!(d[0], eval_at(c, N as u64));
    xs.sort_unstable();
    xs
}

fn digest_panel(xs: &[u64]) -> io::Result<String> {
    use std::process::{Command, Stdio};
    let mut child = Command::new("sha256sum")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()?;
    {
        let mut sink = io::BufWriter::with_capacity(65536, child.stdin.take().unwrap());
        for &x in xs {
            sink.write_all(&x.to_be_bytes())?;
        }
        sink.flush()?;
    }
    let out = child.wait_with_output()?;
    assert!(out.status.success());
    let hash = std::str::from_utf8(&out.stdout)
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap();
    assert_eq!(hash.len(), 64);
    Ok(hash.to_owned())
}

fn main() -> io::Result<()> {
    let panel = std::fs::read_to_string("seeds.hex")?;
    let c: Vec<_> = panel
        .lines()
        .map(|s| u64::from_str_radix(s, 16).unwrap())
        .collect();
    assert_eq!(c.len(), 88);
    assert!(c.iter().all(|&v| v < P));
    let points = lifts();
    let first = sample(&c[..24], &points);
    let second = sample(&c[24..], &points);
    let duplicates = |xs: &[u64]| xs.windows(2).filter(|w| w[0] == w[1]).count();
    // Count from the opposite end, leaving repeats in the second sample.
    let mut j = first.len();
    let mut overlap = 0;
    for &x in second.iter().rev() {
        while j > 0 && first[j - 1] > x {
            j -= 1;
        }
        overlap += usize::from(j > 0 && first[j - 1] == x);
    }
    println!("batch,n,duplicates,overlap,sha256_sorted_u64be");
    println!("0,{N},{},0,{}", duplicates(&first), digest_panel(&first)?);
    println!(
        "1,{N},{},{overlap},{}",
        duplicates(&second),
        digest_panel(&second)?
    );
    Ok(())
}
