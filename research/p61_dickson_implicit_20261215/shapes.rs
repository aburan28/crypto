// Linear conversion from unordered geometric shape counts to rational counts.
// This uses only fixed coefficient tables, no point data.
use std::collections::BTreeMap;
use std::fs;
type Z = i128;
const H: usize = 1024;
fn choose(n: usize, k: usize) -> Z {
    (0..k).fold(1, |x, i| x * (n - i) as Z / (i + 1) as Z)
}
fn rows(path: &str) -> Vec<Vec<String>> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split(',').map(String::from).collect())
        .collect()
}
#[derive(Clone)]
struct Shape {
    v: Vec<usize>,
    mass: Z,
    raw: Z,
    legal: Z,
}
fn key(v: &[usize]) -> String {
    v.iter().map(usize::to_string).collect()
}
fn size(v: &[usize]) -> usize {
    v.iter().sum()
}
// Existing axes are individually identified. The slots after them correspond
// to an increasing choice of fresh axes, each assigned at least one pair.
fn distribute(
    out: &mut BTreeMap<Vec<usize>, Z>,
    v: &mut [usize],
    i: usize,
    n: usize,
    left: usize,
    scale: Z,
) {
    if i == v.len() {
        if left == 0 {
            let mut u = v.to_vec();
            u.sort_unstable_by(|a, b| b.cmp(a));
            *out.entry(u).or_default() += scale;
        }
        return;
    }
    for t in usize::from(i >= n)..=left {
        v[i] += 2 * t;
        distribute(out, v, i + 1, n, left - t, scale);
        v[i] -= 2 * t;
    }
}
fn main() {
    let mut shapes = vec![];
    for r in rows("../p61_dickson_multiplicity_20261215/shapes.csv") {
        if r[0] != "7" {
            continue;
        }
        let v: Vec<_> = r[1].bytes().map(|x| (x - b'0') as usize).collect();
        assert_eq!(size(&v).to_string(), r[2]);
        assert_eq!(r[5], r[6]);
        shapes.push(Shape {
            v,
            mass: r[3].parse().unwrap(),
            raw: r[4].parse().unwrap(),
            legal: r[6].parse().unwrap(),
        });
    }
    shapes.sort_by_key(|s| (size(&s.v), s.v.clone()));
    let n = shapes.len();
    assert_eq!(n, 26);
    let mut a = vec![vec![0; n]; n];
    let mut v = vec![[0; 4]; n];
    let mut mass = vec![0; n];
    for (i, s) in shapes.iter().enumerate() {
        let k = size(&s.v);
        let l = s.v.len();
        let mut out = BTreeMap::new();
        for extra in 0..=(7 - k) / 2 {
            for fresh in 0..=extra {
                let mut u = s.v.clone();
                u.resize(l + fresh, 0);
                distribute(&mut out, &mut u, 0, l, extra, choose(H - l, fresh));
            }
        }
        for (j, dest) in shapes.iter().enumerate() {
            a[i][j] = out.remove(&dest.v).unwrap_or(0);
            mass[j] += a[i][j] * s.mass;
        }
        assert!(out.is_empty() && a[i][i] == 1 && a[i][..i].iter().all(|&z| z == 0));
        for r in 0..=(7 - k) / 2 {
            let count: Z = (0..n)
                .filter(|&j| size(&shapes[j].v) == k + 2 * r)
                .map(|j| a[i][j])
                .sum();
            assert_eq!(count, choose(H + r - 1, r));
        }
        v[i] = [1, Z::from(s.v != [7]), s.raw, s.legal];
        assert_eq!(s.legal != 0, v[i][1] != 0);
    }
    let desired = v.clone();
    for i in (0..n).rev() {
        for j in i + 1..n {
            for k in 0..4 {
                v[i][k] -= a[i][j] * v[j][k];
            }
        }
    }
    println!("shape,degree,global_multisets,nets,legal_nets,ordered,legal_ordered");
    for (i, s) in shapes.iter().enumerate() {
        for k in 0..4 {
            assert_eq!((i..n).map(|j| a[i][j] * v[j][k]).sum::<Z>(), desired[i][k]);
        }
        let r = (7 - size(&s.v)) / 2;
        assert_eq!(v[i][0], (-1i128).pow(r as u32) * choose(H - 1, r));
        let [p, q, u, w] = v[i];
        println!("{},{},{},{p},{q},{u},{w}", key(&s.v), size(&s.v), mass[i]);
    }
    let ledger = rows("../p61_dickson_coefficients_20261215/ledger.csv");
    let expected = |name: &str| {
        ledger.iter().find(|r| r[0] == name).unwrap()[1]
            .parse::<Z>()
            .unwrap()
    };
    let panel = rows("../p61_dickson_coefficients_20261215/panel.csv");
    assert_eq!(panel[0][0], "0");
    assert_eq!(panel[0][4], "0");
    let total = |k: usize| (0..n).map(|i| mass[i] * v[i][k]).sum::<Z>();
    assert_eq!(total(1), expected("formal_legal_vectors"));
    assert_eq!(total(0), total(1) + 972);
    assert_eq!(total(2), expected("ordered_words"));
    assert_eq!(total(3), expected("formal_legal_words"));
}
