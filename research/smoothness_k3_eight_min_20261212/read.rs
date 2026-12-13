//! Fixture 8 only. Each residual answer was checked on the original model.
//! The fallback uses the earlier pair-free reader with cap 14.
fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    assert_eq!(args.len(), 4, "read DIR S X Y");
    let dir = &args[0];
    let [s, x, y] = [1, 2, 3].map(|i| {
        if args[i] == "O" {
            -1
        } else {
            args[i].parse::<i32>().unwrap()
        }
    });
    let key = format!("{s}\t{x}\t{y}\t");
    let table = std::fs::read_to_string(format!("{dir}/selected.tsv")).unwrap();
    let Some(line) = table.lines().skip(1).find_map(|r| r.strip_prefix(&key)) else {
        let free = format!("{dir}/top/free");
        let ok = std::process::Command::new(format!("{free}/read"))
            .arg(free)
            .arg("8")
            .args(&args[1..])
            .args(["0", "14"])
            .status()
            .unwrap();
        assert!(ok.success());
        return;
    };
    let fields = line.split('\t').collect::<Vec<_>>();
    let word = [2, 3].map(|i| fields[i].parse::<i32>().unwrap());
    println!("height={} old={} word={word:?}", fields[0], fields[1]);
    let cat = std::fs::read_to_string(format!("{dir}/top/catalog-8.tsv")).unwrap();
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
                    .rem_euclid(8191)
                    .to_string()
            })
            .collect::<Vec<_>>()
            .join(",");
        println!("{j} X={} Y={signed} Z={}", fields[5], fields[7]);
    }
}
