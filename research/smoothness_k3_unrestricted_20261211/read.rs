//! Read one exception orbit. Slots refer to this study's local gens-ID.tsv.
fn find(id: i32, s: i32, x: i32, y: i32) -> Option<(i32, Vec<i32>)> {
    let p = match id {
        4 | 8 => 8191,
        5 => 1021,
        7 => 4093,
        _ => panic!("invalid fixture"),
    };
    assert!((0..=p).contains(&s) && (0..p).contains(&x) && (0..p).contains(&y));
    let data = std::fs::read_to_string(format!("records/lookup-{id}.tsv")).unwrap();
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
    let v = std::env::args()
        .skip(1)
        .map(|s| s.parse::<i32>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(v.len(), 4, "usage: read ID PARAMETER X Y");
    if let Some((height, word)) = find(v[0], v[1], v[2], v[3]) {
        println!("height={height} word={word:?}");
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
    fn lookup_controls() {
        assert_eq!(
            find(4, 710, 990, 247),
            Some((42, vec![1002, -1004, 40, 163]))
        );
        assert_eq!(
            find(4, 710, 990, 7944),
            Some((42, vec![-1002, 1004, 233, 110]))
        );
        assert_eq!(find(4, 710, 4616, 0), Some((44, vec![-1004, 13, 20, 196])));
        assert_eq!(
            find(7, 1419, 2826, 2738),
            Some((22, vec![-1001, 195, 45, 1000]))
        );
        assert!(find(5, 0, 0, 0).is_none());
    }
}
