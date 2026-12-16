// Exact numerical bounds, and cross-check two different moment-ideal computations.
type Z = u128;
fn tri(k: Z) -> Z {
    k * (k + 1) / 2
}
fn gaps(n: Z, m: Z, j: Z) -> (Z, Z, Z, Z) {
    let r = j * m - tri(j);
    let repeats = (m - 2).min(r / 2);
    let min = tri(r - repeats) + tri(repeats);
    let max = tri(j) * n - j * (j + 1) * (2 * j + 1) / 6;
    (r, repeats, min, max)
}
fn check_weak(n: Z) {
    for m in 3..=n {
        for j in 1..m {
            let (count, rep, lower, upper) = gaps(n, m, j);
            if lower > upper {
                assert_eq!(upper, (1..=j).map(|k| k * (n - k)).sum::<Z>());
                for (key, val) in [
                    ("cap", m - 1),
                    ("separations", j),
                    ("gaps", count),
                    ("repeat_cap", rep),
                    ("gap_sum_min", lower),
                    ("gap_sum_max", upper),
                ] {
                    println!("weak_{key},{n},{val}");
                }
                return;
            }
        }
    }
    panic!("no finite bound");
}
fn shifts(n: Z, b: Z) -> (Z, Z) {
    let mut best = (n, 1);
    for k in 1..=n {
        let cap = (0..=n)
            .rev()
            .find(|&s| k * s * s <= (n + k - 1) * (s + (k - 1) * b))
            .unwrap();
        best = best.min((cap, k));
    }
    best
}
fn main() {
    let left = include_str!("span.csv");
    let right = include_str!("moments.csv");
    let mut checked = 0;
    for row in right.lines().skip(1) {
        let s: Vec<_> = row.split(',').collect();
        let name = match s[0] {
            "full" => "all",
            "lifting" => "lifting",
            "quadratic_control" => {
                assert_ne!(s[11], "0");
                continue;
            }
            _ => panic!(),
        };
        let mut other = left
            .lines()
            .skip(1)
            .map(|x| x.split(',').collect::<Vec<_>>())
            .filter(|t| t[0] == name && t[3] == s[4]);
        let t = other.next().unwrap();
        assert!(other.next().is_none());
        for (i, j) in [(1, 1), (4, 8), (5, 5), (6, 10), (7, 11)] {
            assert_eq!(t[i], s[j]);
        }
        checked += 1;
    }
    assert_eq!(checked, 25);
    println!("quantity,length,value");
    println!("matching_dimensions,0,{checked}");
    let p: Z = (1 << 61) - 1;
    let h: Z = 1024;
    // C-Z bound with two reciprocal lifts at each end. Cubed first term
    // after division by four for the degree-one rational graph.
    let cube = 108 * h * h;
    let b = (1..=h).find(|&v| v.pow(3) > cube).unwrap() - 1;
    assert!(b.pow(3) <= cube && (b + 1).pow(3) > cube);
    assert!(48 * h * h < p);
    for n in [486, 1024] {
        check_weak(n);
        let (cap, w) = shifts(n, b);
        assert!(w * (cap + 1).pow(2) > (n + w - 1) * (cap + 1 + (w - 1) * b));
        println!("mobius_pairs,{n},{b}");
        println!("mobius_window,{n},{w}");
        println!("mobius_hits,{n},{cap}");
    }
}
