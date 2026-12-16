// rustc --edition=2021 -D warnings -C overflow-checks=yes controls.rs -o /tmp/padded-controls
// /tmp/padded-controls | cmp - controls.csv
//
// f and g are stored in ascending order. The fixed widths d and 2
// include leading zero coefficients, even for a constant or zero g.
type Matrix = [[i32; 6]; 6];

fn determinant(p: i32, mut a: Matrix, n: usize) -> i32 {
    let mut result = 1;
    for col in 0..n {
        let Some(pivot) = (col..n).find(|&i| a[i][col] != 0) else {
            return 0;
        };
        if pivot != col {
            a.swap(col, pivot);
            result = p - result;
        }
        let top = a[col][col];
        result = result * top % p;
        let inv = (1..p).find(|x| top * x % p == 1).unwrap();
        for row in col + 1..n {
            let scale = a[row][col] * inv % p;
            for j in col..n {
                a[row][j] = (a[row][j] - scale * a[col][j]).rem_euclid(p);
            }
        }
    }
    result
}

fn sylvester(p: i32, d: usize, f: &[i32; 5], g: &[i32; 3]) -> i32 {
    let mut matrix = [[0; 6]; 6];
    // Two shifted copies of f and d shifted copies of g, descending.
    for i in 0..2 {
        for j in 0..=d {
            matrix[i][i + j] = f[d - j];
        }
    }
    for i in 0..d {
        for j in 0..=2 {
            matrix[i + 2][i + j] = g[2 - j];
        }
    }
    determinant(p, matrix, d + 2)
}

// Entries in 0..p represent finite roots; p denotes infinity, with
// homogeneous factor W and dehomogenized factor 1 in the chart W=1.
fn expand(p: i32, c: i32, roots: &[i32]) -> [i32; 5] {
    let mut f = [c, 0, 0, 0, 0];
    for &z in roots {
        if z == p {
            continue;
        }
        for j in (1..=4).rev() {
            f[j] = (f[j - 1] - z * f[j]).rem_euclid(p);
        }
        f[0] = (-z * f[0]).rem_euclid(p);
    }
    f
}

#[derive(Default)]
struct Counts {
    multisets: usize,
    cases: usize,
    repeated: usize,
    infinity: usize,
    lower_g: usize,
    zero: usize,
    wrong_degree: usize,
    wrong_lower_g: usize,
}

fn check(p: i32, roots: &[i32], n: &mut Counts) {
    let d = roots.len();
    let repeated = roots.windows(2).any(|w| w[0] == w[1]);
    let infinity = roots.contains(&p);
    n.multisets += 1;
    for c in 1..p {
        let f = expand(p, c, roots);
        let actual = f.iter().rposition(|&v| v != 0).unwrap();
        assert_eq!(actual, roots.iter().filter(|&&z| z != p).count());
        assert_eq!(f[actual], c);
        for code in 0..p * p * p {
            let g = [code % p, code / p % p, code / (p * p)];
            let mut finite = c * c % p;
            let mut at_infinity = 1;
            for &z in roots {
                if z == p {
                    at_infinity = at_infinity * g[2] % p;
                } else {
                    finite = finite * (g[0] + z * g[1] + z * z * g[2]) % p;
                }
            }
            let expected = finite * at_infinity % p;
            assert_eq!(sylvester(p, d, &f, &g), expected);
            n.cases += 1;
            n.repeated += usize::from(repeated);
            n.infinity += usize::from(infinity);
            n.lower_g += usize::from(g[2] == 0);
            n.zero += usize::from(expected == 0);
            // Negative control changes only the declared degree of f.
            // Dropping its leading zeros discards all infinity factors.
            if actual < d {
                let unpadded = sylvester(p, actual, &f, &g);
                assert_eq!(unpadded, finite);
                let wrong = unpadded != expected;
                assert_eq!(wrong, finite != 0 && at_infinity != 1);
                n.wrong_degree += usize::from(wrong);
                n.wrong_lower_g += usize::from(wrong && g[2] == 0);
            }
        }
    }
}

// Nondecreasing tuples enumerate each multiset with replacement once.
fn visit(p: i32, d: usize, roots: &mut Vec<i32>, n: &mut Counts) {
    if roots.len() == d {
        check(p, roots, n);
        return;
    }
    let first = roots.last().copied().unwrap_or(0);
    for z in first..=p {
        roots.push(z);
        visit(p, d, roots, n);
        roots.pop();
    }
}

fn main() {
    println!("p,d,multisets,cases,repeated,infinity,lower_g,zero_resultants,wrong_degree_mismatches,wrong_degree_lower_g_mismatches");
    for p in [2, 3, 5] {
        let q = p as usize;
        let mut count = 1;
        for d in 0..=4 {
            if d > 0 {
                count = count * (q + d) / d;
            }
            let mut n = Counts::default();
            visit(p, d, &mut Vec::new(), &mut n);
            assert_eq!(n.multisets, count);
            assert_eq!(n.cases, count * (q - 1) * q.pow(3));
            assert_eq!(n.lower_g * q, n.cases);
            assert_eq!(n.wrong_lower_g > 0, d > 0);
            assert_eq!(n.repeated > 0, d > 1);
            assert!(n.wrong_lower_g <= n.wrong_degree && n.wrong_degree <= n.infinity);
            println!(
                "{p},{d},{},{},{},{},{},{},{},{}",
                n.multisets,
                n.cases,
                n.repeated,
                n.infinity,
                n.lower_g,
                n.zero,
                n.wrong_degree,
                n.wrong_lower_g
            );
        }
    }
}
