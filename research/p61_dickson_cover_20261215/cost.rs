// Read the complete tradeoff tables, then project two array limits.
// All expectations use one credit per successful nonidentity draw.
const N: u128 = 2_305_843_010_027_268_528;
const H_MIN: u128 = 390_292_604;
const H_MAX: u128 = 162_661_510_119_210_228;
const CAP: u128 = 16 << 30;

fn flat(k: u128) -> u128 {
    4 * (k + (1 << 29) + 1)
}
fn compact(k: u128) -> u128 {
    let offsets = 2 * (1 << 29) + 8 * (1 << 21) + 1024 * (k / 65536);
    offsets + 4 * k.max(1 << 29)
}

fn emit(name: &str, l: u128, k: u128, bytes: u128) {
    let misses = l * 487 * (N - H_MAX) / H_MAX;
    let total_low = misses + 487;
    let total_high = (l * 487 * N + H_MIN - 1) / H_MIN;
    println!("{name},{l},{k},{bytes},{misses},{total_low},{total_high}");
}

fn main() {
    let mut best = [(u128::MAX, 0, 0); 2];
    let mut count = 0;
    for row in include_str!("frontier.csv").lines().skip(1) {
        let parts: Vec<_> = row.split(',').collect();
        let get = |i: usize| parts[i].parse::<u128>().unwrap();
        let (l, k) = (get(7), get(8));
        assert_eq!(l, get(5) + 972);
        assert_eq!(k * 2, get(6) + 472_392);
        assert_eq!(get(9), flat(k));
        assert_eq!(parts[10] == "true", flat(k) <= CAP && k <= u32::MAX as u128);
        for (i, bytes) in [flat(k), compact(k)].into_iter().enumerate() {
            if bytes <= CAP && k <= u32::MAX as u128 {
                best[i] = best[i].min((l, k, bytes));
            }
        }
        count += 1;
    }
    assert_eq!(count, 98);
    assert_eq!(best[0], (88_279_672, 3_353_897_614, 15_563_074_108));
    assert_eq!(best[1], (81_134_864, 3_935_048_030, 16_892_196_216));
    let tri = |q: u128| (q * q * q + 2 * q) / 6;
    let four = |q: u128| (q.pow(4) + 8 * q * q) / 24;
    let k = (four(972) + 472_392) / 2;
    let mono = four(486);
    assert_eq!(k, 18_596_577_132);
    println!("policy,probes_per_miss,nonzero_pair_slots,array_bytes,miss_floor,all_probe_floor,all_probe_ceiling");
    emit("full64", tri(972) + 972, k, 8 * k);
    emit("A64", 3 * tri(324), k, 8 * k);
    emit("Bflat", tri(972) + 972, mono, flat(mono));
    for ((l, k, bytes), name) in best.into_iter().zip(["best_flat", "best_compact"]) {
        emit(name, l, k, bytes);
    }
    let floor: u128 = include_str!("density.csv")
        .lines()
        .find_map(|line| line.strip_prefix("weighted_lower,"))
        .unwrap()
        .parse()
        .unwrap();
    let low = floor * 487 * (N - H_MAX) / H_MAX;
    println!("formal_floor_only,{floor},,,{low},{},", low + 487);
}
