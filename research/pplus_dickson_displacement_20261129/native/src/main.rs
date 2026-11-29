use std::env;
use std::fs;

const P: u64 = 2_147_483_647;
const W: usize = 17;
type C = [[[u64; W]; W]; W];
type Raw = [[[[u64; W]; W]; W]; W];
fn add(a: u64, b: u64) -> u64 {
    let x = a + b;
    if x >= P {
        x - P
    } else {
        x
    }
}
fn sub(a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + P - b
    }
}
fn mul(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % P as u128) as u64
}
fn pow(mut a: u64, mut k: u64) -> u64 {
    let mut r = 1;
    while k > 0 {
        if k & 1 != 0 {
            r = mul(r, a)
        }
        a = mul(a, a);
        k >>= 1
    }
    r
}
fn inv(a: u64) -> u64 {
    pow(a, P - 2)
}
fn xp(x: u64) -> [u64; W] {
    let mut v = [0; W];
    v[8] = 1;
    for i in 1..=8 {
        v[8 + i] = mul(v[8 + i - 1], x)
    }
    let y = inv(x);
    for i in 1..=8 {
        v[8 - i] = mul(v[8 - i + 1], y)
    }
    v
}
fn det(mut a: Vec<Vec<u64>>) -> u64 {
    let n = a.len();
    let mut d = 1;
    for j in 0..n {
        let Some(k) = (j..n).find(|&i| a[i][j] != 0) else {
            return 0;
        };
        if k != j {
            a.swap(k, j);
            d = sub(0, d)
        }
        let pivot = a[j][j];
        d = mul(d, pivot);
        let v = inv(pivot);
        for i in j + 1..n {
            let f = mul(a[i][j], v);
            if f != 0 {
                for h in j..n {
                    a[i][h] = sub(a[i][h], mul(f, a[j][h]))
                }
            }
        }
    }
    d
}
fn rank(mut a: Vec<Vec<u64>>) -> usize {
    let m = a.len();
    let n = a[0].len();
    let mut r = 0;
    for j in 0..n {
        let Some(k) = (r..m).find(|&i| a[i][j] != 0) else {
            continue;
        };
        a.swap(r, k);
        let v = inv(a[r][j]);
        for h in j..n {
            a[r][h] = mul(a[r][h], v)
        }
        for i in r + 1..m {
            let f = a[i][j];
            if f != 0 {
                for h in j..n {
                    a[i][h] = sub(a[i][h], mul(f, a[r][h]))
                }
            }
        }
        r += 1;
        if r == m {
            break;
        }
    }
    r
}
fn resultant(f: &[u64; W], m: usize) -> u64 {
    let mut a = vec![vec![0; m]; m];
    for j in 0..m {
        for (k, &c) in f.iter().enumerate() {
            let q = k as isize - 8;
            let t = (j as isize + q).rem_euclid(m as isize) as usize;
            let flips = (j as isize + q - t as isize) / m as isize;
            if flips.rem_euclid(2) == 0 {
                a[t][j] = add(a[t][j], c)
            } else {
                a[t][j] = sub(a[t][j], c)
            }
        }
    }
    det(a)
}
fn sylvester(f: &[u64; W], m: usize) -> u64 {
    let n = 16 + m;
    let mut a = vec![vec![0; n]; n];
    for i in 0..m {
        for j in 0..W {
            a[i][i + j] = f[j]
        }
    }
    for i in 0..16 {
        a[m + i][i] = 1;
        a[m + i][i + m] = 1
    }
    det(a)
}
fn inverse_vandermonde(n: usize) -> Vec<Vec<u64>> {
    let mut a = vec![vec![0; 2 * n]; n];
    for (i, row) in a.iter_mut().enumerate() {
        let x = (i + 1) as u64;
        let mut p = 1;
        for cell in row.iter_mut().take(n) {
            *cell = p;
            p = mul(p, x)
        }
        row[n + i] = 1
    }
    for j in 0..n {
        let k = (j..n)
            .find(|&i| a[i][j] != 0)
            .expect("Vandermonde singular");
        a.swap(j, k);
        let z = inv(a[j][j]);
        for h in 0..2 * n {
            a[j][h] = mul(a[j][h], z)
        }
        for i in 0..n {
            if i != j {
                let t = a[i][j];
                if t != 0 {
                    for h in 0..2 * n {
                        a[i][h] = sub(a[i][h], mul(t, a[j][h]))
                    }
                }
            }
        }
    }
    a.into_iter().map(|row| row[n..].to_vec()).collect()
}
fn matmul(a: &[Vec<u64>], b: &[Vec<u64>]) -> Vec<Vec<u64>> {
    let n = a.len();
    let mut c = vec![vec![0; n]; n];
    for i in 0..n {
        for (k, &v) in a[i].iter().enumerate() {
            if v != 0 {
                for j in 0..n {
                    c[i][j] = add(c[i][j], mul(v, b[k][j]))
                }
            }
        }
    }
    c
}
fn transpose(a: &[Vec<u64>]) -> Vec<Vec<u64>> {
    let n = a.len();
    let mut b = vec![vec![0; n]; n];
    for i in 0..n {
        for j in 0..n {
            b[j][i] = a[i][j]
        }
    }
    b
}
fn evaluate(c: &C, x: &[u64; W], y: &[u64; W]) -> [u64; W] {
    let mut f = [0; W];
    for (a, &u) in x.iter().enumerate() {
        for (b, &v) in y.iter().enumerate() {
            let t = mul(u, v);
            for (d, o) in f.iter_mut().enumerate() {
                *o = add(*o, mul(t, c[a][b][d]))
            }
        }
    }
    f
}

fn specialize_z3(raw: &Raw, z3: u64) -> C {
    let mut result = [[[0; W]; W]; W];
    let powers = xp(z3);
    for a in 0..W {
        for b in 0..W {
            for (k, &power) in powers.iter().enumerate() {
                for d in 0..W {
                    result[a][b][d] = add(result[a][b][d], mul(raw[a][b][k][d], power));
                }
            }
        }
    }
    result
}

fn dickson_values(z: u64, count: usize) -> Vec<u64> {
    let mut result = vec![0; count];
    result[0] = 1;
    let mut positive = 1;
    let mut negative = 1;
    let inverse = inv(z);
    for value in result.iter_mut().skip(1) {
        positive = mul(positive, z);
        negative = mul(negative, inverse);
        *value = add(positive, negative);
    }
    result
}

fn dickson_multiplication(count: usize) -> Vec<Vec<u64>> {
    let mut j = vec![vec![0; count]; count];
    j[1][0] = 1;
    j[0][1] = 2;
    j[2][1] = 1;
    for k in 2..count {
        j[k - 1][k] = 1;
        if k + 1 < count {
            j[k + 1][k] = 1;
        }
    }
    j
}
fn digest(a: &[Vec<u64>]) -> u128 {
    let mut h = 0x6c62272e07bb014262b821756295c58du128;
    for row in a {
        for &v in row {
            for b in v.to_le_bytes() {
                h ^= b as u128;
                h = h.wrapping_mul(0x0000000001000000000000000000013b)
            }
        }
    }
    h
}
fn main() {
    let args: Vec<String> = env::args().collect();
    assert_eq!(
        args.len(),
        2,
        "usage: special-resultant <decompressed canonical map>"
    );
    let data = fs::read_to_string(&args[1]).unwrap();
    let mut raw = Box::new([[[[0; W]; W]; W]; W]);
    let mut terms = 0;
    let mut target = String::new();
    for line in data.lines() {
        if line.starts_with("META ") {
            target = line
                .split_whitespace()
                .find_map(|x| x.strip_prefix("target="))
                .unwrap_or("")
                .to_owned();
            assert!(line.contains("seed_manifest=null"));
            assert!(line.contains("cross_target_cache=0"));
        }
        if line.starts_with("TERM ") {
            let f: Vec<i64> = line
                .split_whitespace()
                .skip(1)
                .map(|x| x.parse().unwrap())
                .collect();
            assert_eq!(f.len(), 5);
            let (a, b, z, d) = (
                (f[0] + 8) as usize,
                (f[1] + 8) as usize,
                (f[2] + 8) as usize,
                (f[3] + 8) as usize,
            );
            raw[a][b][z][d] = f[4] as u64;
            terms += 1
        }
    }
    assert_eq!(terms, 83521);
    let c = specialize_z3(&raw, 2);
    println!("META target={target} p={P} z3=2 input_terms={terms} seed_manifest=null");
    for m in [2, 4, 8] {
        let n = 16 * m + 1;
        let mut values = vec![vec![0; n]; n];
        let powers: Vec<_> = (1..=n).map(|i| xp(i as u64)).collect();
        for i in 0..n {
            for j in 0..n {
                let f = evaluate(&c, &powers[i], &powers[j]);
                values[i][j] = resultant(&f, m)
            }
        }
        let vinv = inverse_vandermonde(n);
        let mut scaled = values.clone();
        for i in 0..n {
            let u = pow((i + 1) as u64, (8 * m) as u64);
            for j in 0..n {
                scaled[i][j] = mul(scaled[i][j], mul(u, pow((j + 1) as u64, (8 * m) as u64)))
            }
        }
        let a = matmul(&matmul(&vinv, &scaled), &transpose(&vinv));
        for i in 0..n {
            for j in 0..n {
                assert_eq!(a[i][j], a[n - 1 - i][j], "z1 inversion mismatch");
                assert_eq!(a[i][j], a[i][n - 1 - j], "z2 inversion mismatch");
                assert_eq!(a[i][j], a[j][i], "pair swap mismatch");
            }
        }
        let h = 8 * m + 1;
        let mut b = vec![vec![0; h]; h];
        for i in 0..h {
            for j in 0..h {
                b[i][j] = a[8 * m + i][8 * m + j];
            }
        }
        for i in 0..n {
            for j in 0..n {
                assert_eq!(a[i][j], b[i.abs_diff(8 * m)][j.abs_diff(8 * m)]);
            }
        }
        let br = rank(b.clone());
        let mut dr = [0; 4];
        for (mode, out) in dr.iter_mut().enumerate() {
            let mut delta = b.clone();
            for i in 0..h {
                for j in 0..h {
                    let old = match mode {
                        0 if i > 0 && j > 0 => b[i - 1][j - 1],
                        1 if i + 1 < h && j + 1 < h => b[i + 1][j + 1],
                        2 if i > 0 && j + 1 < h => b[i - 1][j + 1],
                        3 if i + 1 < h && j > 0 => b[i + 1][j - 1],
                        _ => 0,
                    };
                    delta[i][j] = sub(delta[i][j], old)
                }
            }
            *out = rank(delta)
        }
        let j = dickson_multiplication(h);
        let jbj = matmul(&matmul(&j, &b), &transpose(&j));
        let mut dickson_delta = b.clone();
        for i in 0..h {
            for k in 0..h {
                dickson_delta[i][k] = sub(dickson_delta[i][k], jbj[i][k]);
            }
        }
        let djr = rank(dickson_delta);
        let mut checks = 0;
        for k in 0..16 {
            let x = pow((n + 7 + k) as u64, 1);
            let y = (n + 41 + 3 * k) as u64;
            let f = evaluate(&c, &xp(x), &xp(y));
            let direct = resultant(&f, m);
            assert_eq!(direct, sylvester(&f, m), "independent resultant mismatch");
            let mut reconstructed = 0;
            let mut xp0 = 1;
            for row in &a {
                let mut yp0 = 1;
                for &coeff in row {
                    reconstructed = add(reconstructed, mul(coeff, mul(xp0, yp0)));
                    yp0 = mul(yp0, y)
                }
                xp0 = mul(xp0, x)
            }
            reconstructed = mul(
                reconstructed,
                mul(inv(pow(x, (8 * m) as u64)), inv(pow(y, (8 * m) as u64))),
            );
            assert_eq!(direct, reconstructed, "interpolation mismatch");
            let ex = dickson_values(x, h);
            let ey = dickson_values(y, h);
            let mut in_dickson_basis = 0;
            for i in 0..h {
                for j in 0..h {
                    in_dickson_basis = add(in_dickson_basis, mul(b[i][j], mul(ex[i], ey[j])));
                }
            }
            assert_eq!(direct, in_dickson_basis, "Dickson evaluation mismatch");
            let swap = resultant(&evaluate(&c, &xp(y), &xp(x)), m);
            assert_eq!(direct, swap, "pair swap mismatch");
            checks += 1
        }
        println!("ROW n={} M={m} matrix={h}x{h} rank={br} shifts={},{},{},{} dickson={djr} samples={} heldout={checks} digest={:032x}",m/2,dr[0],dr[1],dr[2],dr[3],n*n,digest(&b));
        let mut cross = vec![vec![0; 32]; 32];
        for column in 0..32 {
            let specialized = specialize_z3(&raw, (2 + 5 * column) as u64);
            for row in 0..32 {
                let x = xp((2 + row) as u64);
                let y = xp((101 + 3 * row) as u64);
                let f = evaluate(&specialized, &x, &y);
                let value = resultant(&f, m);
                if row < 8 && column == (3 * row + 1) % 32 {
                    assert_eq!(value, sylvester(&f, m), "cross-pair Sylvester mismatch");
                }
                cross[row][column] = value;
            }
        }
        let cross_digest = digest(&cross);
        let cross_rank = rank(cross);
        println!("CROSS n={} M={m} matrix=32x32 rank={cross_rank} samples=1024 sylvester=8 digest={cross_digest:032x}",m/2);
    }
}
