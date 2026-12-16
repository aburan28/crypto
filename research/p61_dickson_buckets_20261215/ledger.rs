// Exact rational bounds for the fixed scalar protocol. No targets.
type N = u128;
const PHASES: [N; 8] = [3, 5, 9, 15, 21, 35, 63, 105];
const SCALE: N = 1_000_000;
fn item(name: &str, value: N) {
    println!("{name},{value}");
}

fn main() {
    let bounds =
        std::fs::read_to_string("../p61_dickson_multiplicity_20261215/bounds.csv").unwrap();
    let bound = |name: &str| {
        bounds
            .lines()
            .find_map(|line| {
                let (key, value) = line.split_once(',')?;
                (key == name).then(|| value.parse::<N>().unwrap())
            })
            .unwrap()
    };
    let q = 972u128;
    let field = 631u128;
    let domain = 2_305_843_010_027_268_528u128;
    let net = bound("nonzero_vectors_up");
    assert_eq!(net, 162_661_510_119_210_228);
    assert!((2..=26).all(|i| field % i != 0));
    assert!(field > q / 2 + 7 && field > 512 && field < 1024);
    let unit: N = PHASES.iter().product();
    for m in PHASES {
        assert!(m % 2 == 1 && (field - 1) % m == 0);
        for d in 3..=14 {
            if m % d == 0 {
                assert!(14 / d < 7);
            }
        }
    }
    let restrictions: N = (1..=5).map(|d| (1 << (d - 1)) * (8 - d)).sum();
    let fallback = restrictions * (q - 1).ilog2().checked_add(1).unwrap() as N;
    assert_eq!(fallback, 1190);
    let audit = |mask: usize, save: bool| {
        let mut worst = (0, 1);
        let last = PHASES[7] + 1;
        let mut cap = 0;
        let mut lines =
            String::from("nets,extra_num,extra_den,extra_per_net_up_e6,fallback_prob_up_e6\n");
        for k in 1..=last {
            let mut cost = 7 * unit;
            let mut reached = if k > 1 { unit } else { 0 };
            for (i, m) in PHASES.into_iter().enumerate() {
                if mask >> i & 1 == 0 {
                    continue;
                }
                cost += 8 * (m - 1) * reached;
                assert_eq!(reached % m, 0);
                reached = (reached / m) * (k - 1).min(m);
            }
            cost += fallback * reached;
            if cost * worst.1 > worst.0 * k {
                worst = (cost, k);
            }
            if k == last {
                assert_eq!(reached, unit);
                assert_eq!(cost % unit, 0);
                cap = cost / unit;
            }
            if save {
                lines.push_str(&format!(
                    "{k},{cost},{unit},{},{}\n",
                    (cost * SCALE).div_ceil(unit * k),
                    (reached * SCALE).div_ceil(unit)
                ));
            }
        }
        if save {
            std::fs::write(std::env::args_os().nth(1).unwrap(), lines).unwrap();
        }
        (worst, cap)
    };
    let mut table = String::from("mask,worst_k,extra_num,extra_den,extra_per_net_up_e6,cap\n");
    let mut best = (0, 0, 1);
    for mask in 0..256 {
        let ((num, k), cap) = audit(mask, false);
        let den = k * unit;
        if mask == 0 || num * best.2 < best.1 * den {
            best = (mask, num, den);
        }
        table.push_str(&format!(
            "{mask},{k},{num},{den},{},{cap}\n",
            (num * SCALE).div_ceil(den)
        ));
    }
    std::fs::write(std::env::args_os().nth(2).unwrap(), table).unwrap();
    let (worst, cap) = audit(best.0, true);
    let c = (worst.0 * SCALE).div_ceil(worst.1 * unit);
    let den = SCALE * domain;
    let mean = den + c * net;
    println!("quantity,value");
    item("selected_mask", best.0 as N);
    item("count_screen_bits", 10);
    item("pass_lower_num", field - 7);
    item("pass_lower_den", field);
    item("extra_calls_cap", cap);
    item("polarization_cap", fallback);
    item("worst_k", worst.1);
    item("extra_per_net_up_e6", c);
    item("calls_per_draw_up_e6", (mean * SCALE).div_ceil(den));
    item("bits_per_draw_up_e6", (10 * mean * SCALE).div_ceil(den));
    item("inflation_up_e6", (SCALE * field).div_ceil(field - 7));
    for (label, lo) in [
        ("base", bound("legal_support_down")),
        ("statistical", 3_000_000_000_001),
    ] {
        let draws = (487 * domain * field).div_ceil((field - 7) * lo);
        let by_cap = draws + 487 * cap;
        let by_mean = (487 * field * mean).div_ceil((field - 7) * lo * SCALE);
        item(&format!("{label}_draws_up"), draws);
        item(&format!("{label}_calls_by_cap_up"), by_cap);
        item(&format!("{label}_calls_by_mean_up"), by_mean);
        item(&format!("{label}_block_bits_up"), 10 * by_cap.min(by_mean));
    }
}
