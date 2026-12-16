// Integer checks of the aggregate contract. No external point input.
type W = u128;
fn choose(n: usize, k: usize) -> W {
    (0..k).fold(1, |z, i| z * (n - i) as W / (i + 1) as W)
}

// A signed net with coordinate magnitude d uses d+2h letters on that
// axis. Choose the h opposite letters, then shuffle into earlier slots.
fn raw(shape: &[usize], b: usize) -> W {
    let mut v = [0; 8];
    v[0] = 1;
    for i in 0..b {
        let d = shape.get(i).copied().unwrap_or(0);
        let mut next = [0; 8];
        for (k, &x) in v.iter().enumerate() {
            for j in (d..8 - k).step_by(2) {
                next[k + j] += x * choose(k + j, j) * choose(j, (j - d) / 2);
            }
        }
        v = next;
    }
    v[7]
}
fn value(name: &str, k: W) {
    println!("{name},{k}");
}
fn main() {
    let path = "../p61_dickson_multiplicity_20261215/";
    let shapes = std::fs::read_to_string(format!("{path}shapes.csv")).unwrap();
    let bounds = std::fs::read_to_string(format!("{path}bounds.csv")).unwrap();
    let mut count = 0;
    let mut endpoints = std::collections::BTreeSet::new();
    let mut mass = 0;
    let mut vectors = 0;
    for line in shapes.lines().filter(|line| line.starts_with("7,")) {
        let v: Vec<_> = line.split(',').collect();
        let shape: Vec<_> = v[1].bytes().map(|x| (x - b'0') as usize).collect();
        let ways = raw(&shape, 486);
        let size = v[3].parse::<W>().unwrap();
        assert_eq!(ways, v[4].parse::<W>().unwrap());
        if v[1] == "7" {
            assert_eq!(ways, 1);
            continue;
        }
        assert!(ways > 0 && ways % 7 == 0 && (ways / 7) % 491 != 0);
        if v[2] == "7" {
            endpoints.insert((ways / 7) % 491);
        }
        count += 1;
        vectors += size;
        mass += size * ways;
    }
    let bound = |name: &str| {
        bounds
            .lines()
            .find_map(|line| {
                let (key, s) = line.split_once(',')?;
                (key == name).then(|| s.parse::<W>().unwrap())
            })
            .unwrap()
    };
    let q = 972u128;
    let domain = 2305843010027268528u128;
    assert_eq!(count, 25);
    assert_eq!(mass + q, q.pow(7));
    assert_eq!(vectors, bound("nonzero_vectors_up"));
    let d3 = 3 * (q - 1);
    let d5 = 6 * q * q + (d3 - 6) * d3;
    let d7 = 6 * q.pow(4) + (d3 - 6) * d5;
    let cap = d7 / 7;
    assert!(cap < 1 << 40 && cap >= 1 << 39);
    let ext = 491u128.pow(7);
    assert!((2..=22).all(|i| 491 % i != 0));
    assert_eq!((1u128 << 70) % 491, 138);
    assert_eq!(endpoints.len(), 13);
    for &u in &endpoints {
        for &v in &endpoints {
            assert_ne!((u + 2 * v) % 491, 0);
        }
    }
    assert!(ext < 1 << 63 && ext >= 1 << 62);
    println!("quantity,value");
    value("shapes_nonpure", count);
    value("triple_cap", d3);
    value("five_cap", d5);
    value("seven_cap", d7);
    value("mixed_div_seven_cap", cap);
    value("field_size", ext);
    value(
        "endpoint_residue_pairs",
        (endpoints.len() * endpoints.len()) as W,
    );
    value("row_total_up", vectors);
    let precision = 10u128.pow(12);
    for (name, h) in [("unit", 0), ("slow_growth", 32), ("double", 1)] {
        let (a, b) = if h == 0 { (2, 1) } else { (2 * h + 2, h) };
        let mut prev = 0;
        let mut stop = 1;
        // Check every distinct checkpoint below a million. The left
        // endpoint is tightest among counts with that same checkpoint.
        while stop <= 1_000_000 {
            assert!(2 * stop * b <= a * (prev + 1));
            prev = stop;
            stop += if h == 0 { 1 } else { 1 + (stop - 1) / h };
        }
        let extr = a * vectors;
        let den = b * domain;
        value(
            &format!("{name}_calls_up_e12"),
            precision + (extr * precision).div_ceil(den),
        );
        value(
            &format!("{name}_bits_up_e12"),
            40 * precision + (63 * extr * precision).div_ceil(den),
        );
        value(
            &format!("{name}_scalar_calls_up_e12"),
            precision + (43 * extr * precision).div_ceil(den),
        );
        value(
            &format!("{name}_scalar_bits_up_e12"),
            40 * precision + (9 * 43 * extr * precision).div_ceil(den),
        );
        for (s, lo) in [
            ("base", bound("legal_support_down")),
            ("statistical", 3_000_000_000_001),
        ] {
            value(
                &format!("{name}_{s}_block_calls_up"),
                (487 * (den + extr)).div_ceil(b * lo),
            );
            value(
                &format!("{name}_{s}_block_bits_up"),
                (487 * (40 * den + 63 * extr)).div_ceil(b * lo),
            );
        }
    }
}
