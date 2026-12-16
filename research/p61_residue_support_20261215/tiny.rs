// Only the fixed tiny prime fields below. Index cyclic points by walking
// from one affine point and check the complete point census on return.
fn prime(x: usize) -> bool {
    x >= 2 && (2..=x.isqrt()).all(|d| x % d != 0)
}

fn fixture(p: i64) -> (i64, Vec<i64>, Vec<i64>) {
    assert!([101, 503, 1009].contains(&p) && prime(p as usize));
    let mut sign = vec![-1; p as usize];
    sign[0] = 0;
    for i in 1..p {
        sign[(i * i % p) as usize] = 1;
    }
    let value = |x: i64, b: i64| (x * x * x + x + b).rem_euclid(p);
    for b in 1..p {
        if (4 + 27 * b * b) % p == 0 {
            continue;
        }
        let r = (1 + (0..p).map(|x| 1 + sign[value(x, b) as usize]).sum::<i64>()) as usize;
        if !prime(r) {
            continue;
        }
        let u = (0..p).find(|&x| sign[value(x, b) as usize] == 1).unwrap();
        let v = (1..p).find(|&y| y*y % p == value(u, b)).unwrap();
        let (mut x, mut y) = (u, v);
        let mut xs = vec![-1]; // infinity
        let mut census = vec![0i64; p as usize];
        for i in 1..r {
            assert_eq!(y * y % p, value(x, b));
            xs.push(x);
            census[x as usize] += 1;
            if i == r - 1 {
                assert_eq!((x, y), (u, p - v));
                break;
            }
            let (num, den) = if i == 1 {
                (3*x*x + 1, 2*y)
            } else {
                assert_ne!(x, u);
                (y - v, x - u)
            };
            let slope = (0..p).find(|&s| (s * den - num).rem_euclid(p) == 0).unwrap();
            let next = (slope * slope - x - u).rem_euclid(p);
            y = (slope * (x - next) - y).rem_euclid(p);
            x = next;
        }
        for i in 0..p {
            assert_eq!(census[i as usize], 1 + sign[value(i, b) as usize]);
        }
        return (b, xs, sign);
    }
    panic!("missing fixture");
}

fn check(p: i64, b: i64, xs: &[i64], chi: &[i64], columns: usize) {
    let r = xs.len();
    let mut sorted = xs[1..].to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    let a: Vec<_> = (1..r).filter(|&i| xs[i] <= sorted[columns - 1]).collect();
    let f = a.len();
    assert_eq!(f, columns * 2);
    let mut legal = vec![false; r];
    let mut mixed = legal.clone();
    for &i in &a {
        legal[i] = true;
        for &j in &a {
            if i != j {
                mixed[(i+j)%r] = true;
            }
        }
    }
    // Direct chord reachability versus an unrestricted mixed first pair
    // followed by four arbitrary leaves. The latter can sum to zero.
    for len in 2..=7 {
        let mut step = vec![false; r];
        let mut next = vec![false; r];
        for i in 0..r {
            for &j in &a {
                if legal[i] && xs[i] != xs[j] {
                    step[(i+j)%r] = true;
                }
                if mixed[i] {
                    next[(i+j)%r] = true;
                }
            }
        }
        assert!(!step[0]);
        legal = step;
        if (3..=6).contains(&len) {
            mixed = next;
        }
    }
    mixed[0] = false;
    let y_size = mixed.iter().filter(|&&v| v).count();
    for y in 1..r {
        if mixed[y] {
            for &x in &a {
                assert!((x+y)%r == 0 || legal[(x+y)%r]);
            }
        }
    }
    let hits = legal.iter().filter(|&&v| v).count();
    // x-t has two simple geometric zeros since the curve has odd order
    // and t is rational. Its odd support per orbit is at most 2.
    assert!(r > 4usize.pow(3));
    let root = p.isqrt() + 1;
    let off = 20*root + 16;
    let choose = (f * (f-1)/2) as i64;
    let cap = r as i64 * choose + (choose*choose - choose) * off;
    let threshold = (5*f) as i64 + (r as i64 + choose - 1)/choose + off;
    let mut classes = vec![vec![[0u64; 2]; r.div_ceil(64)]; p as usize];
    let mut valid = vec![0u64; r.div_ceil(64)];
    let mut both = 0;
    let mut minority = hits;
    let mut peak = 0;
    for t in 0..p {
        let mut scores = vec![0i64; r];
        let mut signs = [0usize; 3];
        for i in 1..r {
            scores[i] = chi[(xs[i] - t).rem_euclid(p) as usize];
            if scores[i] != 0 {
                let idx = usize::from(scores[i] == 1);
                classes[t as usize][i/64][idx] |= 1 << (i%64);
            }
            if legal[i] {
                valid[i/64] |= 1 << (i%64);
                signs[(scores[i] + 1) as usize] += 1;
            }
        }
        let smaller = signs[0].min(signs[2]);
        both += usize::from(smaller > 0);
        minority = minority.min(smaller);
        let mut moment = 0;
        for y in 0..r {
            let (mut sum, mut pairs) = (0, 0);
            for &x in &a {
                let v = scores[(x+y)%r];
                pairs += sum*v;
                sum += v;
            }
            moment += pairs * pairs;
        }
        assert!(moment <= cap);
        peak = peak.max(moment);
        if y_size as i64 > threshold {
            assert!(smaller > 0);
        }
    }
    let mut empty = 0;
    let mut usable = 0;
    let mut best = 0;
    let mut example = String::from("-");
    for u in 0..p as usize {
        for v in u+1..p as usize {
            for i in 0..2 {
                for j in 0..2 {
                    let common = |k: usize| classes[u][k][i] & classes[v][k][j];
                    if (0..valid.len()).any(|k| common(k) & valid[k] != 0) {
                        continue;
                    }
                    empty += 1;
                    let count: u32 = (0..valid.len()).map(|k| common(k).count_ones()).sum();
                    if count == 0 {
                        continue;
                    }
                    usable += 1;
                    let a_sign = 2*i as i64 - 1;
                    let b_sign = 2*j as i64 - 1;
                    let mut direct = 0;
                    for y in 1..r {
                        if chi[(xs[y] - u as i64).rem_euclid(p) as usize] == a_sign
                            && chi[(xs[y] - v as i64).rem_euclid(p) as usize] == b_sign {
                            assert!(!legal[y]);
                            direct += 1;
                        }
                    }
                    assert_eq!(direct, count);
                    if count > best {
                        best = count;
                        example = format!("{u}/{a_sign}/{v}/{b_sign}");
                    }
                }
            }
        }
    }
    let patterns = 2*p*(p-1);
    println!("{p},{b},{r},{f},{y_size},{hits},{threshold},{both},{minority},{peak},{cap},{patterns},{empty},{usable},{best},{example}");
}

fn main() {
    println!("p,b,order,leaves,mixed_six,legal_seven,k2_threshold,offsets_both,minimum_minority,max_k2_moment,k2_cap,patterns,empty,usable,best_rejected,first_best_u_sign_v_sign");
    for p in [101, 503, 1009] {
        let (b, xs, chi) = fixture(p);
        for columns in 2..=6 {
            check(p, b, &xs, &chi, columns);
        }
    }
}
