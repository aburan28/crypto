// Appended to the pinned projective arithmetic prefix in replay.sh.
use std::fs::File;
use std::io::{BufWriter, Write};

fn value(f: &[i64], z: i64, p: i64) -> i64 {
    f.iter().rev().fold(0, |v, &t| (v * z + t).rem_euclid(p))
}

fn rank(mut a: Vec<Vec<i64>>, inv: &[i64], p: i64) -> usize {
    let n = a.len();
    let mut r = 0;
    for i in 0..a[0].len() {
        if let Some(pivot) = (r..n).find(|&j| a[j][i] != 0) {
            a.swap(pivot, r);
            let scale = inv[a[r][i] as usize];
            let (prev, cur) = a.split_at_mut(r + 1);
            for row in cur {
                let q = row[i] * scale % p;
                for (x, y) in row[i..].iter_mut().zip(&prev[r][i..]) {
                    *x = (*x - q * y).rem_euclid(p)
                }
            }
            r += 1;
        }
    }
    r
}

fn triples(d: usize) -> Vec<[usize; 3]> {
    let mut triples = Vec::new();
    for a in 0..4 {
        for b in a..4 {
            for c in b..4 {
                if [a, b, c] != [d; 3] {
                    triples.push([a, b, c]);
                }
            }
        }
    }
    triples
}

fn simulate(
    p: i64,
    b: i64,
    lifts: usize,
    xs: &[i64],
    grams: &mut impl Write,
    ranks: &mut impl Write,
    wide: &mut impl Write,
) {
    let mut inv = vec![0; p as usize];
    inv[1] = 1;
    for i in 2..p {
        inv[i as usize] = p - ((p / i) * inv[(p % i) as usize]) % p;
        assert_eq!(i * inv[i as usize] % p, 1);
    }

    // Group all ordered words by their coordinates, including repeated leaves.
    let mut sizes = std::collections::BTreeMap::new();
    for mut word in 0..(1 << 14) {
        let mut a = [0usize; 7];
        for t in &mut a {
            *t = word & 3;
            word >>= 2;
        }
        a.sort_unstable();
        *sizes.entry(a).or_insert(0u32) += 1;
    }
    assert_eq!(sizes.len(), 120);
    let table: Vec<Vec<Matrix>> = (0..6)
        .map(|j| xs.iter().map(|&x| weights(p, b, x, 1 << j)).collect())
        .collect();
    let mut forms = Vec::new();
    let mut multiplicities = Vec::new();
    let keys: Vec<_> = sizes.keys().copied().collect();
    for a in &keys {
        let mut f = vec![(-xs[a[0]]).rem_euclid(p), 1];
        for j in 0..6 {
            f = extend(p, &f, &table[j][a[j + 1]]);
        }
        assert_eq!(f.len(), 65);
        forms.push(f);
        multiplicities.push(if a[0] == a[6] { 0 } else { sizes[a] });
    }
    assert_eq!(multiplicities.iter().sum::<u32>(), 16380);
    let mut layouts = Vec::new();
    for (d, &anchor) in xs.iter().enumerate() {
        let triples = triples(d);
        let mut m = vec![vec![0; 19]; 19];
        let mut orders = vec![vec![0; 19]; 19];
        for (i, u) in triples.iter().enumerate() {
            for (j, v) in triples.iter().enumerate() {
                let mut a = [u[0], u[1], u[2], v[0], v[1], v[2], d];
                a.sort_unstable();
                let k = keys.binary_search(&a).unwrap();
                assert!(multiplicities[k] > 0);
                m[i][j] = k;
                orders[i][j] = mult(p, &forms[k], anchor);
            }
        }
        for i in 0..19 {
            for j in 0..19 {
                let e = orders[i][j];
                let bound = orders[i][i] + orders[j][j];
                assert!(2 * e <= bound);
                writeln!(
                    grams,
                    "{p},{b},{lifts},{d},{i},{j},{e},{},{}",
                    2 * e,
                    usize::from(2 * e < bound)
                )
                .unwrap();
            }
        }
        layouts.push(m);
    }
    let mut w = Vec::new();
    for u in triples(4) {
        let mut row = Vec::new();
        for [x, y, z] in triples(4) {
            for t in z..4 {
                if x == t {
                    continue;
                }
                let mut a = [u[0], u[1], u[2], x, y, z, t];
                a.sort_unstable();
                row.push(keys.binary_search(&a).unwrap());
            }
        }
        assert_eq!(row.len(), 31);
        w.push(row);
    }
    let mut square = vec![false; p as usize];
    for y in 1..p {
        square[(y * y % p) as usize] = true;
    }
    for z in 0..p {
        if !square[(z * z * z - 3 * z + b).rem_euclid(p) as usize] {
            continue;
        }
        let eval: Vec<_> = forms.iter().map(|f| value(f, z, p)).collect();
        let hits: u32 = eval
            .iter()
            .zip(&multiplicities)
            .filter(|(&x, _)| x == 0)
            .map(|(_, v)| *v)
            .sum();
        write!(ranks, "{p},{b},{lifts},{z},{hits}").unwrap();
        for m in &layouts {
            if hits > 0 {
                write!(ranks, ",-1").unwrap();
                continue;
            }
            let a = m
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|&k| {
                            let f = eval[k];
                            assert_ne!(f, 0);
                            inv[f as usize]
                        })
                        .collect()
                })
                .collect();
            write!(ranks, ",{}", rank(a, &inv, p)).unwrap();
        }
        writeln!(ranks).unwrap();
        if hits == 0 {
            let a = w
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|&k| {
                            assert_ne!(eval[k], 0);
                            inv[eval[k] as usize]
                        })
                        .collect()
                })
                .collect();
            writeln!(wide, "{p},{b},{lifts},{z},{}", rank(a, &inv, p)).unwrap();
        }
    }
}
fn main() {
    let mut grams = BufWriter::new(File::create("grams.csv").unwrap());
    let mut ranks = BufWriter::new(File::create("ranks.csv").unwrap());
    let mut wide = BufWriter::new(File::create("wide.csv").unwrap());
    writeln!(wide, "p,b,lifts,z,rank").unwrap();
    writeln!(grams, "p,b,lifts,d,i,j,multiplicity,dot,strict").unwrap();
    writeln!(ranks, "p,b,lifts,z,hits,r0,r1,r2,r3").unwrap();
    for p in (31i64..=1023).step_by(16) {
        if (2..p).take_while(|j| j * j <= p).any(|j| p % j == 0) {
            continue;
        }
        let xs: Vec<_> = (0..p)
            .filter(|&x| ((x * x - 2).pow(2) - 2) % p == 0)
            .collect();
        assert_eq!(xs.len(), 4);
        let mut square = vec![false; p as usize];
        let mut root = vec![false; p as usize];
        for x in 0..p {
            square[(x * x % p) as usize] = true;
            root[(3 * x - x * x * x).rem_euclid(p) as usize] = true;
        }
        for lifts in [2, 4] {
            if let Some(b) = (1..p).find(|&b| {
                if b == 2 || b == p - 2 || root[b as usize] {
                    return false;
                }
                xs.iter()
                    .filter(|&&x| square[(x * x * x - 3 * x + b).rem_euclid(p) as usize])
                    .count()
                    == lifts
            }) {
                simulate(p, b, lifts, &xs, &mut grams, &mut ranks, &mut wide)
            }
        }
    }
    grams.flush().unwrap();
    ranks.flush().unwrap();
    wide.flush().unwrap();
}
