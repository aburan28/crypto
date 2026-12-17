// Fixed integer cross-checks and interpolation of singleton weights.
// Reads only the pinned panel and the shape ledger of #8376.
use std::collections::BTreeMap;
type Z = u128;
const P: Z = (1 << 61) - 1;
const R: Z = 2_305_843_010_027_268_529;
const B: Z = 486;
const Q: Z = 2 * B;
fn choose(n: Z, k: Z) -> Z {
    (1..=k).fold(1, |u, i| u * (n + 1 - i) / i)
}
fn fact(n: Z) -> Z {
    (1..=n).product()
}
fn scalar(x: Z, n: Z) -> Z {
    if n == 0 {
        return 1;
    }
    let t = scalar(x, n / 2);
    t * t % P * if n % 2 == 1 { x } else { 1 } % P
}
fn inverse(x: Z) -> Z {
    let y = scalar(x, P - 2);
    assert_eq!(x * y % P, 1);
    y
}
fn axes() -> Vec<Z> {
    let mut a = vec![0];
    for _ in 0..10 {
        let mut t = vec![];
        for x in a {
            let y = scalar(x + 2, 1 << 59);
            assert_eq!(y * y % P, x + 2);
            t.extend([y, P - y]);
        }
        a = t;
    }
    a.sort_unstable();
    a.dedup();
    assert_eq!(a.len(), 1024);
    a.retain(|&x| {
        scalar(
            ((x * x % P + P - 3) * x + 0x54aa66b458b77ec) % P,
            (P - 1) / 2,
        ) == 1
    });
    assert_eq!(a.len() as Z, B);
    a
}

// Reconstruct D(z) from D(j) = ordered / weighted(j) at j=0,...,7.
fn interpolate(row: &[Z], roots: &[Z]) -> [Z; 8] {
    let mut ans = [0; 8];
    for j in 0..8 {
        let s = if j == 0 { row[4] } else { row[5 + j] };
        let mut coeff = [0; 8];
        coeff[0] = row[4] * inverse(s) % P;
        for i in 0..8 {
            if j == i {
                continue;
            }
            let den = inverse((j as Z + P - i as Z) % P);
            for k in (0..8).rev() {
                let prev = if k == 0 { 0 } else { coeff[k - 1] };
                coeff[k] = (prev + P - coeff[k] * i as Z % P) * den % P;
            }
        }
        for k in 0..8 {
            ans[k] = (ans[k] + coeff[k]) % P;
        }
    }
    assert_eq!(ans[0], 1);
    assert_ne!(ans[7], 0);
    let mut f = ans;
    for &x in roots {
        // Divide by 1-xz using coefficients from low to high.
        for k in 1..8 {
            f[k] = (f[k] + f[k - 1] * x) % P;
        }
        assert_eq!(f[7], 0);
    }
    assert_eq!(f, [1, 0, 0, 0, 0, 0, 0, 0]);
    ans
}

// Backwards count for a fixed formal vector, independent of the forward
// orbit recurrence. Skip predecessor=+/-last once the first step is past.
type Cache = BTreeMap<(u8, Vec<u8>), Z>;
fn paths(m: u8, mut v: Vec<u8>, cache: &mut Cache) -> Z {
    v.retain(|&x| x > 0);
    v.sort_unstable();
    let norm: u8 = v.iter().sum();
    if norm > m || (m - norm) % 2 != 0 {
        return 0;
    }
    if m == 0 {
        return 1;
    }
    if v.is_empty() {
        return 0;
    }
    if let Some(&y) = cache.get(&(m, v.clone())) {
        return y;
    }
    let mut total = 0;
    for i in 0..v.len() {
        if v != [2] {
            let mut w = v.clone();
            w[i] -= 1;
            total += paths(m - 1, w, cache);
        }
        let mut w = v.clone();
        w[i] += 1;
        total += paths(m - 1, w, cache);
    }
    let mut w = v.clone();
    w.push(1);
    total += (Q - 2 * v.len() as Z) * paths(m - 1, w, cache);
    cache.insert((m, v), total);
    total
}
fn shape_totals() -> (Z, Z) {
    let mut cache = Cache::new();
    let mut totals = (0, 0);
    let mut seen = std::collections::BTreeSet::new();
    for line in include_str!("../p61_dickson_multiplicity_20261215/shapes.csv")
        .lines()
        .filter(|s| s.starts_with("7,"))
    {
        let f: Vec<_> = line.split(',').collect();
        let v: Vec<u8> = f[1].bytes().map(|x| x - b'0').collect();
        let n = v.len() as Z;
        assert!(seen.insert(v.clone()));
        let mut size = choose(B, n) * fact(n) * (1 << n);
        for i in 1..=7 {
            size /= fact(v.iter().filter(|&&e| e == i).count() as Z);
        }
        let w = paths(7, v, &mut cache);
        assert_eq!(size, f[3].parse::<Z>().unwrap());
        assert_eq!(w, f[6].parse::<Z>().unwrap());
        assert_eq!(w == 0, f[1] == "7");
        if w != 0 {
            totals.0 += size;
            totals.1 += size * w;
        }
    }
    assert_eq!(seen.len(), 26);
    let all: Z = [1, 3, 5, 7]
        .iter()
        .map(|&d| {
            (1..=d)
                .map(|k| choose(B, k) * choose(d - 1, k - 1) * (1 << k))
                .sum::<Z>()
        })
        .sum();
    assert_eq!(totals.0, all - Q);
    totals
}
fn main() {
    let t = choose(Q + 2, 3);
    let c = choose(B + 3, 4);
    let r = R - 1;
    let print = |k: &str, x: Z| println!("{k},{x}");
    println!("quantity,value");
    print("ordered_words", Q.pow(7));
    print("all_multisets", choose(Q + 6, 7));
    print("shifted_triples_per_case", t);
    print("shifted_triples_total", 4 * t);
    print("quadruples_all_signs", choose(Q + 3, 4));
    print("folded_quadruples", c);
    print(
        "exact_splits_mean_per_draw_up_e12",
        (2 * t * c * 1_000_000_000_000).div_ceil(r),
    );
    print("logical_scan_one_case", t + c);
    print("logical_scan_panel", 4 * t + c);
    print("floor_cube_root", 1321122);
    assert!(1321122u128.pow(3) <= P && 1321123u128.pow(3) > P);
    print("rust_table_bytes", 8 << 30);
    print("cpp_index_capacity_bytes", (128 + 4 + 12) << 26);
    let (v, w) = shape_totals();
    print("formal_legal_vectors", v);
    print("formal_legal_words", w);
    let a = axes();
    assert!(Q.pow(6) < P);
    let rows: Vec<Vec<Z>> = include_str!("panel.csv")
        .lines()
        .skip(1)
        .map(|s| s.split(',').map(|x| x.parse().unwrap()).collect())
        .collect();
    assert_eq!(rows.len(), 4);
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.len(), 13);
        assert_eq!(row[0], i as Z);
        assert!(row[3] <= row[4] && row[4] <= Q.pow(6) && row[5] <= row[4]);
        if row[4] == 0 {
            assert!(row[3..].iter().all(|&x| x == 0));
        }
        if i == 0 {
            assert_eq!(&row[1..3], &[P, P]);
        }
        if i == 2 {
            assert!(row[5] >= 5040);
        }
        if i == 3 {
            assert_eq!(row[4], row[5] + 1);
        }
    }
    if rows[0][4] == 0 {
        print("legal_words_sum", w);
        print("legal_vectors_sum", v);
        print("nonidentity_points", r);
        print("mean_vectors_floor_e12", v * 1_000_000_000_000 / r);
        print("mean_words_floor_e12", w * 1_000_000_000_000 / r);
        // Complete groups of four, even on the last group. The lower
        // bound uses H <= v. The upper uses the support floor of #8376.
        let h = 390_292_604u128;
        let group = 4 * t + c;
        print("draws_487_down_e6", 487 * r * 1_000_000 / v);
        print("triple_entries_487_down", 487 * r * t / v);
        print("quad_entries_487_down", 487 * r * c / (4 * v));
        print("group_entries_487_down", 487 * r * group / (4 * v));
        let cap = ((487 * r + 3 * h) * group).div_ceil(4 * h);
        print("group_entries_487_up", cap);
        print("group_entries_with_retries_up", cap + cap.div_ceil(r));
    }
    for j in [2, 3] {
        if rows[j][3] == 1 {
            let expected = if j == 2 {
                a[..7].to_vec()
            } else {
                vec![a[0]; 7]
            };
            let d = interpolate(&rows[j], &expected);
            for (i, x) in d.into_iter().enumerate() {
                print(&format!("case_{j}_denominator_{i}"), x);
            }
        }
    }
}
