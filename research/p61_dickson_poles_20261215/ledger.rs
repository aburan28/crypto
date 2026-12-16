// Integer checks of the finite charge and of the toy receipt.
type N = u128;
fn item(s: &str, n: N) {
    println!("{s},{n}");
}
fn row(s: &str) -> (&str, Vec<N>) {
    let (key, x) = s.split_once(',').unwrap();
    (key, x.split(',').map(|y| y.parse().unwrap()).collect())
}
fn main() {
    let old = std::fs::read_to_string("../p61_dickson_buckets_20261215/toy.csv").unwrap();
    let new = std::fs::read_to_string("toy.csv").unwrap();
    let bounds =
        std::fs::read_to_string("../p61_dickson_multiplicity_20261215/bounds.csv").unwrap();
    let read = |key: &str| {
        bounds
            .lines()
            .skip(1)
            .map(row)
            .find(|(k, _)| *k == key)
            .unwrap()
            .1[0]
    };
    let mut totals = [0u128; 19];
    let mut high = 0;
    assert_eq!((old.lines().count(), new.lines().count()), (9, 9));
    for (a, b) in old.lines().skip(1).zip(new.lines().skip(1)) {
        let (ka, x) = row(a);
        let (kb, y) = row(b);
        assert_eq!(ka, kb);
        assert_eq!(x[0], y[0]);
        assert_eq!(x[1], y[2]);
        assert_eq!(y[1] + 1, y[0]);
        assert_eq!(y[2], y[3..=6].iter().sum());
        assert_eq!(y[3], y[7]);
        assert_eq!(y[13], y[14] + y[15] + y[16]);
        assert_eq!(y[18], 7 * y[0] * (7 * y[3] + 1));
        high = high.max(y[12]);
        for (t, v) in totals.iter_mut().zip(y) {
            *t += v;
        }
    }
    println!("quantity,value");
    for (key, i) in [
        ("toy_screens", 1),
        ("toy_hits", 2),
        ("toy_one", 3),
        ("toy_three", 4),
        ("toy_five", 5),
        ("toy_seven", 6),
        ("toy_guesses", 13),
        ("toy_direct", 14),
        ("toy_poles", 15),
        ("toy_retries", 16),
        ("toy_cells", 18),
    ] {
        item(key, totals[i]);
    }
    item("toy_misses", totals[1] - totals[2]);
    item("toy_extra", totals[8..=11].iter().sum());
    item("toy_max_extra", high);
    let (b, q, p) = (486u128, 972u128, (1u128 << 61) - 1);
    assert!(q.pow(6) < p && p > 15 * b);
    let d = 2_305_843_010_027_268_528u128;
    let v = read("nonzero_vectors_up");
    assert_eq!(v, 162_661_510_119_210_228);
    let mut out = String::from("k,budget,jumps,extra7,extra6,extra5,extra4,total,per_row_up_e6\n");
    let (mut g, mut jumps) = (1, 0);
    let (mut maxnum, mut maxden) = (0, 1);
    let mut cap = 0;
    let scale = 1_000_000;
    for k in 1..=b {
        if k > g {
            g = (g + (g + 31) / 32).min(b);
            jumps += 1;
        }
        assert!(g >= k && 32 * g <= 33 * k);
        let f = 2 * g - 1;
        let a = 7 * f;
        let c = if k > 1 { 6 * f + 2 * jumps } else { 0 };
        let e = if k > 1 { 1 + 5 * f + 2 * jumps } else { 1 };
        let h = if k > 1 { 4 * f + 2 * jumps } else { 0 };
        let total = a + c + e + h;
        assert_eq!(total, if k == 1 { 8 } else { 1 + 22 * f + 6 * jumps });
        if total * maxden > maxnum * k {
            maxnum = total;
            maxden = k;
        }
        cap = total;
        out.push_str(&format!(
            "{k},{g},{jumps},{a},{c},{e},{h},{total},{}\n",
            (total * scale).div_ceil(k)
        ));
    }
    std::fs::write(std::env::args_os().nth(1).unwrap(), out).unwrap();
    item("pair_proposals", q * (q + 1) / 2);
    item("distinct_pairs", 2 * b * b + 1);
    item("nonzero_nodes_needed", 7 * (2 * b - 1));
    item("worst_k", maxden);
    item("worst_extra", maxnum);
    item("extra_per_net_up_e6", (maxnum * scale).div_ceil(maxden));
    item("max_extra", cap);
    let mean = maxden * d + maxnum * v;
    let den = maxden * d;
    item("calls_draw_up_e6", (scale * mean).div_ceil(den));
    item("return_bits_draw_up_e6", (61 * scale * mean).div_ceil(den));
    item(
        "selector_bits_draw_up_e6",
        (61 * scale * maxnum * v).div_ceil(den),
    );
    item(
        "with_40bit_count_up_e6",
        40 * scale + (61 * scale * maxnum * v).div_ceil(den),
    );
    for (tag, h) in [
        ("census", read("legal_support_down")),
        ("conditional", 3_000_000_000_001),
    ] {
        let top = 487 * (d + cap * h);
        item(&format!("{tag}_draws_up"), (487 * d).div_ceil(h));
        item(&format!("{tag}_extra_up"), 487 * cap);
        item(&format!("{tag}_calls_up"), top.div_ceil(h));
        item(
            &format!("{tag}_calls_with_retries_up"),
            (top + top.div_ceil(d)).div_ceil(h),
        );
    }
}
