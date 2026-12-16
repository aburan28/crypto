use std::collections::{BTreeMap, BTreeSet};
type V = [i32; 3];
fn dot(a: V, b: V) -> i32 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn lin(a: V, k: i32, b: V, h: i32) -> V {
    std::array::from_fn(|i| k * a[i] + h * b[i])
}
fn kernel(n: usize) -> Vec<i128> {
    let mut v = vec![1i128];
    for _ in 0..12 {
        let mut w = vec![0; v.len() + n - 1];
        for (i, x) in v.iter().enumerate() {
            for c in &mut w[i..i + n] {
                *c += x;
            }
        }
        v = w;
    }
    let out: Vec<i128> = (0..v.len())
        .map(|i| v.iter().zip(&v[i..]).map(|(x, y)| x * y).sum())
        .collect();
    assert_eq!(2 * out.iter().sum::<i128>() - out[0], (n as i128).pow(24));
    out
}
fn main() {
    let mut roots = vec![];
    for i in 0..3 {
        for j in i..3 {
            for sign in [-1, 1] {
                let mut v = [0; 3];
                v[i] += 1;
                v[j] += sign;
                if v != [0; 3] {
                    roots.push(v)
                }
            }
        }
    }
    assert_eq!(roots.len(), 9);
    // Build W^2 by repeated multiplication by 2-X^r-X^(-r).
    let mut haar = BTreeMap::from([([0; 3], 1i128)]);
    for &r in &roots {
        let mut h = BTreeMap::new();
        for (v, x) in haar {
            for (k, y) in [(-1, -1), (0, 2), (1, -1)] {
                *h.entry(lin(v, 1, r, k)).or_default() += x * y;
            }
        }
        haar = h;
    }
    assert_eq!(haar[&[0; 3]], 48);
    for p in [8, 9, 11, 17] {
        let mut failures = 0;
        for &r in &roots {
            for &s in &roots {
                if r == s {
                    continue;
                }
                let mut hist = vec![0; p * p];
                let m = p as i32;
                for x in 0..m {
                    for y in 0..m {
                        for z in 0..m {
                            let t = [x, y, z];
                            hist[(dot(t, r).rem_euclid(m) * m + dot(t, s).rem_euclid(m))
                                as usize] += 1;
                        }
                    }
                }
                if hist.iter().any(|&x| x != p) {
                    failures += 1;
                }
            }
        }
        assert_eq!(failures > 0, p % 2 == 0);
        println!("grid {p}, nonuniform pairs {failures}/72");
    }
    for (n, m) in [(3, 2), (5, 2), (7, 3)] {
        let a = kernel(n);
        let b = kernel(m);
        let mut values = BTreeSet::new();
        let mut inputs = 0;
        let mut sum = 0;
        let mut nonintegral = 0;
        for &r in &roots {
            for &s in &roots {
                if r == s {
                    continue;
                }
                let flat = roots.iter().filter(|&&v| dot(v, r) == 0).count();
                assert_eq!(flat, if dot(r, r) == 4 { 4 } else { 2 });
                let mut support = BTreeSet::new();
                let mut integral = 0;
                for k in 1 - a.len() as i32..a.len() as i32 {
                    for h in 1 - b.len() as i32..b.len() as i32 {
                        let v = lin(r, k, s, h);
                        assert!(support.insert(v));
                        assert_eq!(v.iter().sum::<i32>() % 2, 0);
                        for &w in &roots {
                            let t = dot(v, w).abs();
                            assert!(t <= 4 * (k.abs() + h.abs()));
                            if dot(r, w) == 0 {
                                assert!(t <= 4 * h.abs());
                            }
                        }
                        integral += haar.get(&v).copied().unwrap_or(0)
                            * a[k.unsigned_abs() as usize]
                            * b[h.unsigned_abs() as usize];
                    }
                }
                inputs += support.len();
                assert_eq!(support.len(), (2 * a.len() - 1) * (2 * b.len() - 1));
                let two = 4 * (a[0] - a[1]) * (b[0] - b[1]);
                assert!(integral > 0 && integral <= 4i128.pow(7) * two);
                sum += integral;
                if integral % 48 != 0 {
                    nonintegral += 1;
                }
                values.insert(integral);
            }
        }
        assert_eq!(sum % 48, 0);
        println!("single-pair numerators not divisible by 48: {nonintegral}");
        println!("lengths {n},{m} frequency pairs {inputs}, distinct normalized Haar numerators {} range {}..{} over {}",values.len(),values.first().unwrap(),values.last().unwrap(),48*((n*m) as i128).pow(24));
    }
}
