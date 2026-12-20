// Read the two small-control ledgers and the fixed public aggregate receipts.
// No endpoint or elliptic curve arithmetic is used here.
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{read_to_string, File};
use std::io::Write;

fn choose(n: u128, k: u128) -> u128 {
    if k > n {
        return 0;
    }
    (1..=k).fold(1, |a, i| a * (n + 1 - i) / i)
}
fn lookup(csv: &str, key: &str) -> u128 {
    let mut v = csv
        .lines()
        .filter_map(|line| line.split_once(','))
        .filter(|&(name, _)| name == key);
    let n = v.next().unwrap().1.parse().unwrap();
    assert!(v.next().is_none());
    n
}
fn summary() {
    let mut seen = BTreeSet::new();
    let mut data = BTreeMap::new();
    let mut losses = [0; 4];
    let mut wide = vec!["p,b,lifts,z,rank".to_string()];
    let mut extra = File::create("exceptions.csv").unwrap();
    let raw = read_to_string("ranks.csv").unwrap();
    writeln!(extra, "{}", raw.lines().next().unwrap()).unwrap();
    for s in raw.lines().skip(1) {
        let v: Vec<i32> = s.split(',').map(|x| x.parse().unwrap()).collect();
        assert_eq!(v.len(), 9);
        let row = data.entry((v[0], v[1], v[2])).or_insert([0; 5]);
        row[0] += 1;
        if v[4] > 0 {
            assert!(v[5..].iter().all(|&x| x == -1));
            continue;
        }
        assert_eq!(v[4], 0);
        row[1] += 1;
        if v[5..].iter().any(|&r| r != 19) {
            writeln!(extra, "{s}").unwrap();
        }
        for i in 0..4 {
            assert!((0..=19).contains(&v[i + 5]));
            if v[i + 5] == 19 {
                row[2] += 1;
            } else {
                row[3] += 1;
                losses[i] += 19 - v[i + 5];
            }
        }
        wide.push(s.split(',').take(4).collect::<Vec<_>>().join(","));
    }
    let raw = read_to_string("wide.csv").unwrap();
    assert_eq!(raw.lines().count(), wide.len());
    for (s, same) in raw.lines().skip(1).zip(&wide[1..]) {
        let (key, r) = s.rsplit_once(',').unwrap();
        assert_eq!(same, key);
        let v: Vec<i32> = key.split(',').map(|x| x.parse().unwrap()).collect();
        let r: i32 = r.parse().unwrap();
        assert!((0..=20).contains(&r));
        if r == 20 {
            data.get_mut(&(v[0], v[1], v[2])).unwrap()[4] += 1;
        }
    }
    let mut g = 0;
    for s in read_to_string("grams.csv").unwrap().lines().skip(1) {
        let v: Vec<i32> = s.split(',').map(|x| x.parse().unwrap()).collect();
        assert_eq!(2 * v[6], v[7]);
        assert_eq!(v[8], i32::from(v[4] != v[5]));
        assert!(data.contains_key(&(v[0], v[1], v[2])));
        assert!((0..4).contains(&v[3]) && (0..19).contains(&v[4]) && (0..19).contains(&v[5]));
        assert!(seen.insert(v[..6].to_vec()));
        g += 1;
    }
    assert_eq!(g, data.len() * 4 * 19 * 19);
    let mut out = File::create("curves.csv").unwrap();
    writeln!(
        out,
        "p,b,lifts,abscissae,misses,anchor_full,anchor_deficient,wide_full"
    )
    .unwrap();
    for ((p, b, l), [z, m, f, d, w]) in &data {
        writeln!(out, "{p},{b},{l},{z},{m},{f},{d},{w}").unwrap();
    }
    println!("curves,{}", data.len());
    println!("gram_entries,{g}");
    for (i, name) in [
        "abscissae",
        "misses",
        "anchor_full",
        "anchor_deficient",
        "wide_full",
    ]
    .iter()
    .enumerate()
    {
        println!("{name},{}", data.values().map(|r| r[i]).sum::<i32>());
    }
    for (i, v) in losses.iter().enumerate() {
        println!("loss_anchor_{i},{v}");
    }
}

// In F_7[Y], try every W of degree <3 for P=(Y-1)^2(Y-5).
// Repeated roots distinguish divisibility from mere point evaluations.
fn bezout() {
    for (tag, roots, expected) in [("miss", [0i32, 0, 4, 6], 1), ("hit", [0, 1, 4, 6], 0)] {
        let (mut exact, mut weak) = (0, 0);
        for c in 0..343 {
            let mut a = vec![c % 7, (c / 7) % 7, c / 49];
            for &u in &roots {
                a.push(0);
                for i in (0..a.len()).rev() {
                    a[i] = (if i > 0 { a[i - 1] } else { 0 } - u * a[i]).rem_euclid(7);
                }
            }
            a[0] = (a[0] - 1).rem_euclid(7);
            let mut ok = true;
            for v in [1, 1, 5] {
                let mut t = a.pop().unwrap();
                for x in a.iter_mut().rev() {
                    let next = (*x + v * t).rem_euclid(7);
                    *x = t;
                    t = next;
                }
                ok &= t == 0;
            }
            exact += i32::from(ok);
            weak += i32::from([1, 5].iter().all(|&v| {
                let w = c % 7 + c / 7 % 7 * v + c / 49 * v * v;
                (w * roots.iter().map(|&u| v - u).product::<i32>() - 1).rem_euclid(7) == 0
            }));
        }
        assert_eq!((exact, weak), (expected, 7 * expected));
        println!("{tag}_divisibility,{exact}");
        println!("{tag}_point_only,{weak}");
    }
}

fn main() {
    println!("quantity,value");
    summary();
    bezout();
    let h = 1024u128;
    let p = (1u128 << 61) - 1;
    let r = 2305843010027268529u128;
    let panel = read_to_string("../p61_dickson_coefficients_20261215/panel.csv").unwrap();
    assert!(panel
        .lines()
        .any(|x| x.starts_with("1,20261216,599772014691618547,0,0,0,")));
    let prev = read_to_string("../p61_dickson_coefficients_20261215/ledger.csv").unwrap();
    let old = read_to_string("../p61_dickson_implicit_20261215/cost.csv").unwrap();
    let (a, b) = (486, 538);
    assert_eq!(a + b, h);
    for (x, k) in [(a, "rational_classes"), (b, "twist_classes")] {
        assert_eq!(
            lookup(&old, k),
            2 * x + x * x + 2 * x * (x - 1) + 4 * choose(x, 3)
        );
    }
    let nets = (1..=7)
        .step_by(2)
        .map(|j| {
            (1..=j)
                .map(|i| (1 << i) * choose(a, i) * choose(j - 1, i - 1))
                .sum::<u128>()
        })
        .sum::<u128>()
        - 2 * a;
    assert_eq!(nets, lookup(&old, "legal_vectors"));
    assert_eq!(nets, lookup(&prev, "legal_vectors_sum"));
    assert_eq!(r - 1, lookup(&prev, "nonidentity_points"));
    let dim = choose(h + 2, 3);
    let m = dim - 1;
    let deg = 64 * m * (m - 1);
    let miss = r - 1 - nets;
    let nodes = 8 * choose(a, 2) * choose(b, 2);
    assert!(nodes >= 4 * dim);
    let width = choose(19, 4) - choose(15, 4);
    let (t, c) = (choose(2 * a + 2, 3), choose(a + 3, 4));
    assert_eq!(t, lookup(&prev, "shifted_triples_per_case"));
    assert_eq!(c, lookup(&prev, "folded_quadruples"));
    assert!(c * t < p);
    let qceil = |x: u128, y: u128| x / y + u128::from(x % y > 0);
    let scale = 1_000_000_000;
    for (name, value) in [
        ("all_rows", dim),
        ("minor", m),
        ("degree", deg),
        ("miss_points_floor", miss),
        ("miss_fraction_floor_e9", miss * scale / (r - 1)),
        ("mean_loss_ceil_e9", qceil(2 * deg * scale, miss)),
        (
            "loss_2000_tail_ceil_e9",
            qceil(2 * deg * scale, 2000 * miss),
        ),
        ("rank_floor_except_tail", m - 1999),
        ("mean_rank_on_miss_floor", m - qceil(2 * deg, miss)),
        (
            "unconditional_miss_work_floor",
            (m * miss - 2 * deg) / (r - 1),
        ),
        ("mixed_right_nodes_floor", nodes),
        ("clearing_degree", 4 * dim),
        ("cofactor_width", width),
        ("rank_floor_fixed", qceil(dim, width)),
        ("triple_keys", t),
        ("quad_keys", c),
        ("stream_keys", t + c),
        ("max_join", t * c),
        ("bezout_bytes", 8 * t),
        ("blocks", qceil(c, t)),
        ("last_block", c % t),
        ("prover_bytes", 8 * 123),
        ("challenge_bytes", 8 * 61),
        (
            "soundness_ceil_e18",
            qceil(122 * 1_000_000_000_000_000_000, p),
        ),
    ] {
        println!("{name},{value}");
    }
}
