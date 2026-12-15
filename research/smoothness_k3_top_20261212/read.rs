//! Return a reduced-dictionary construction for a curve point.
fn flip(j: i32) -> i32 {
    if (1..=272).contains(&j) {
        273 - j
    } else {
        -j
    }
}
fn main() {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    assert_eq!(a.len(), 5, "read DIR ID S X Y");
    let (dir, id) = (&a[0], &a[1]);
    let p = match id.as_str() {
        "4" | "8" => 8191,
        "5" => 1021,
        "7" => 4093,
        _ => panic!("unresolved fixture"),
    };
    let y = if a[4] == "O" {
        -1
    } else {
        a[4].parse::<i32>().unwrap()
    };
    let s = a[2].parse::<i32>().unwrap();
    let x = if a[3] == "O" {
        -1
    } else {
        a[3].parse::<i32>().unwrap()
    };
    assert!(
        (0..=p).contains(&s)
            && ((x, y) == (-1, -1) || ((0..p).contains(&x) && (0..p).contains(&y)))
    );
    let key = format!("{s}\t{x}\t{}\t", y.min(p - y));
    let table = |name: &str| std::fs::read_to_string(format!("{dir}/{name}-{id}.tsv")).unwrap();
    let cases = table("cases");
    let Some((n, line)) = cases.lines().enumerate().find(|(_, s)| s.starts_with(&key)) else {
        let ok = std::process::Command::new(format!("{dir}/free/read"))
            .arg(format!("{dir}/free"))
            .args(&a[1..])
            .args(["0", "14"])
            .status()
            .unwrap();
        assert!(ok.success());
        return;
    };
    let b = line.split('\t').collect::<Vec<_>>();
    let chosen = table("chosen")
        .lines()
        .nth(n)
        .unwrap()
        .split('\t')
        .skip(1)
        .map(|j| j.parse::<i32>().unwrap())
        .collect::<Vec<_>>();
    let first = table("pool")
        .lines()
        .nth(1)
        .unwrap()
        .split_once('\t')
        .unwrap()
        .0
        .parse::<i32>()
        .unwrap();
    let word = b[6]
        .split(';')
        .find_map(|w| {
            let [x, z]: [i32; 2] = w
                .split(',')
                .map(|j| j.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let mut slots = [x.abs(), z.abs()];
            slots.sort_unstable();
            if slots[0] < first {
                slots[0] = slots[1];
            }
            (slots == chosen.as_slice()).then_some([x, z])
        })
        .unwrap()
        .map(|j| if y > p / 2 { flip(j) } else { j });
    println!("height={} old={} word={word:?}", b[3], b[4]);
    let cat = table("catalog");
    for j in word.into_iter().filter(|&j| j != 0) {
        let prefix = format!("{}\t", j.abs());
        let fields = cat
            .lines()
            .find(|s| s.starts_with(&prefix))
            .unwrap()
            .split('\t')
            .collect::<Vec<_>>();
        let signed = fields[6]
            .split(',')
            .map(|v| {
                (j.signum() * v.parse::<i32>().unwrap())
                    .rem_euclid(p)
                    .to_string()
            })
            .collect::<Vec<_>>()
            .join(",");
        println!("{j} X={} Y={signed} Z={}", fields[5], fields[7]);
    }
}
