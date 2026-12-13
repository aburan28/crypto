//! Look up an optimum at a common cap, or a requested five-letter budget.
use std::env;
fn options(s: &str) -> Vec<[i32; 4]> {
    s.split(';')
        .filter(|&w| w != "-")
        .map(|w| {
            w.split(',')
                .map(|x| x.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap()
        })
        .collect()
}
fn choose(r: &[&str], p: i32, t: i32, kind: &str) -> Option<[i32; 4]> {
    let col = match kind {
        "mixed" => 4,
        "double" => 5,
        "any" => 6,
        _ => panic!("use any, mixed or double"),
    };
    options(r[col])
        .into_iter()
        .filter(|w| w[0] <= p && w[1] <= t)
        .min_by_key(|w| (w[0].max(w[1]), w[1], w[0]))
}
fn main() {
    let v = env::args().skip(1).collect::<Vec<_>>();
    assert!(
        matches!(v.len(), 5 | 7 | 8),
        "read DIR ID S X Y [P T [any|mixed|double]]"
    );
    let dir = &v[0];
    let id = &v[1];
    let p = match id.as_str() {
        "4" | "8" => 8191,
        "5" => 1021,
        "7" => 4093,
        _ => panic!("unknown model"),
    };
    let [s, x, y] = std::array::from_fn(|i| {
        if v[i + 2] == "O" {
            -1
        } else {
            v[i + 2].parse::<i32>().unwrap()
        }
    });
    assert!(
        (0..=p).contains(&s)
            && ((x, y) == (-1, -1) || ((0..p).contains(&x) && (0..p).contains(&y)))
    );
    let prefix = format!("{s}\t{x}\t{}\t", y.min(p - y));
    let data = std::fs::read_to_string(format!("{dir}/five-{id}.tsv")).unwrap();
    let Some(line) = data.lines().find(|l| l.starts_with(&prefix)) else {
        if v.len() > 5 {
            println!("Separate budgets are only indexed for the original five-letter class.");
            return;
        }
        let bin = env::current_exe().unwrap().with_file_name("read-two");
        let status = std::process::Command::new(bin)
            .arg(format!("{dir}/two"))
            .args(&v[1..])
            .status()
            .unwrap();
        assert!(status.success());
        return;
    };
    let r = line.split('\t').collect::<Vec<_>>();
    let budget = |i: usize| v.get(i).map_or(i32::MAX, |s| s.parse::<i32>().unwrap());
    let (a, b) = (budget(5), budget(6));
    assert!(a >= 0 && b >= 0);
    let kind = v.get(7).map_or("any", String::as_str);
    let Some([u, z, i, j]) = choose(&r, a, b, kind) else {
        println!("No {kind} witness at P={a} T={b}.");
        return;
    };
    let word = [i, j].map(|k| if y > p / 2 { -k } else { k });
    println!("height={} P={u} T={z} word={word:?}", r[3]);
    let text = std::fs::read_to_string(format!("{dir}/catalog-{id}.tsv")).unwrap();
    for j in word {
        let prefix = format!("{}\t", j.abs());
        let row = text
            .lines()
            .find(|s| s.starts_with(&prefix))
            .unwrap()
            .split('\t')
            .collect::<Vec<_>>();
        let signed_y = row[6]
            .split(',')
            .map(|k| {
                (j.signum() * k.parse::<i32>().unwrap())
                    .rem_euclid(p)
                    .to_string()
            })
            .collect::<Vec<_>>()
            .join(",");
        println!("{j} X={} Y={signed_y} Z={}", row[5], row[7]);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn budgets() {
        let r = [
            "",
            "",
            "",
            "",
            "6,20,-1071,-40638;10,16,-3095,-16000",
            "0,14,10053,-13468",
            "0,14,10053,-13468",
        ];
        assert_eq!(choose(&r, 12, 14, "mixed"), None);
        assert_eq!(choose(&r, 12, 14, "any"), Some([0, 14, 10053, -13468]));
        assert!(choose(&r, 10, 16, "mixed").is_some());
    }
}
