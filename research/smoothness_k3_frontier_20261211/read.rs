//! Pick a minimum-size dictionary at a cap, then read one exception.
const PREVIOUS: &str = "../smoothness_k3_unrestricted_20261211/records";
fn select(id: i32, cap: i32) -> Option<&'static str> {
    assert!(cap >= 0);
    match id {
        5 => Some(PREVIOUS),
        4 | 7 | 8 if cap < 6 => None,
        4 if cap < 8 => Some("records/h6"),
        4 if cap < 10 => Some("records/h8"),
        8 if cap < 12 => Some("records/h6"),
        4 | 7 | 8 => Some(PREVIOUS),
        _ => panic!("unknown fixture"),
    }
}
fn table() {
    println!("cap\t4\t5\t7\t8");
    for cap in [0, 4, 6, 8, 10, 12, 14, 16, 32] {
        print!("{cap}");
        for id in [4, 5, 7, 8] {
            if let Some(dir) = select(id, cap) {
                let s = std::fs::read_to_string(format!("{dir}/gens-{id}.tsv")).unwrap();
                assert!(s.lines().skip(1).all(|l| l
                    .split('\t')
                    .nth(1)
                    .unwrap()
                    .parse::<i32>()
                    .unwrap()
                    <= cap));
                print!("\t{}", s.lines().count() - 1)
            } else {
                print!("\t-")
            }
        }
        println!()
    }
}
fn find(dir: &str, id: i32, s: i32, x: i32, y: i32) -> Option<(i32, Vec<i32>)> {
    let p = match id {
        4 | 8 => 8191,
        5 => 1021,
        7 => 4093,
        _ => panic!("invalid fixture"),
    };
    assert!((0..=p).contains(&s) && (0..p).contains(&x) && (0..p).contains(&y));
    let data = std::fs::read_to_string(format!("{dir}/lookup-{id}.tsv")).unwrap();
    let rows = data
        .lines()
        .skip(1)
        .map(|l| {
            let f = l.split('\t').collect::<Vec<_>>();
            let key: [i32; 3] = std::array::from_fn(|i| f[i].parse().unwrap());
            (key, f)
        })
        .collect::<Vec<_>>();
    assert!(rows.windows(2).all(|w| w[0].0 < w[1].0));
    let i = rows
        .binary_search_by_key(&[s, x, y.min(p - y)], |r| r.0)
        .ok()?;
    let r = &rows[i].1;
    let word = r[5]
        .split(',')
        .map(|n| {
            let k = n.parse::<i32>().unwrap();
            if y <= p / 2 {
                k
            } else if k.abs() >= 1000 {
                -k
            } else {
                273 - k
            }
        })
        .collect();
    Some((r[3].parse().unwrap(), word))
}

fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args == ["--table"] {
        table();
        return;
    }
    let v = args
        .iter()
        .map(|s| s.parse::<i32>().unwrap())
        .collect::<Vec<_>>();
    let &[cap, id, s, x, y] = v.as_slice() else {
        panic!("usage: read CAP ID PARAMETER X Y")
    };
    let Some(dir) = select(id, cap) else {
        println!("No dictionary at this cap covers the whole fixture.");
        return;
    };
    if let Some((height, word)) = find(dir, id, s, x, y) {
        println!("dictionary={dir}/gens-{id}.tsv height={height} word={word:?}")
    } else {
        println!(
            "No exception record. Consult the uncapped census for membership and minimum height."
        )
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn breaks_and_signs() {
        assert!(select(4, 5).is_none());
        assert_eq!(select(5, 0), Some(PREVIOUS));
        assert_eq!(select(8, 11), Some("records/h6"));
        assert_eq!(select(8, 12), Some(PREVIOUS));
        for (cap, k) in [(6, 1005), (7, 1005), (8, 1002), (9, 1002)] {
            let dir = select(4, cap).unwrap();
            assert_eq!(
                find(dir, 4, 710, 2363, 2019),
                Some((42, vec![-k, -k, 203, 138]))
            );
            assert_eq!(
                find(dir, 4, 710, 2363, 6172),
                Some((42, vec![k, k, 70, 135]))
            );
        }
        assert_eq!(
            find(select(4, 10).unwrap(), 4, 710, 2363, 2019),
            Some((42, vec![1002, -1004, 138, 156]))
        );
    }
}
