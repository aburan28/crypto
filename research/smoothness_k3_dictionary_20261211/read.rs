//! Look up an exceptional word from the committed records.
type Key = [i32; 3];
fn nums(s: &str) -> Vec<i32> {
    s.split(',').map(|x| x.parse().unwrap()).collect()
}
fn read(id: i32, [s, x, y]: Key) -> Option<(i32, Vec<i32>, usize)> {
    let p = match id {
        4 | 8 => 8191,
        5 => 1021,
        7 => 4093,
        _ => panic!("expected ID 4, 5, 7 or 8"),
    };
    assert!((0..=p).contains(&s) && (0..p).contains(&x) && (0..p).contains(&y));
    let data = std::fs::read_to_string(format!("records/lookup-{id}.tsv")).unwrap();
    let rows = data
        .lines()
        .skip(1)
        .map(|l| {
            let a = l.split('\t').collect::<Vec<_>>();
            let key: Key = std::array::from_fn(|i| a[i].parse().unwrap());
            (key, a)
        })
        .collect::<Vec<_>>();
    assert!(rows.windows(2).all(|w| w[0].0 < w[1].0));
    let k = rows
        .binary_search_by_key(&[s, x, y.min(p - y)], |r| r.0)
        .ok()?;
    let row = &rows[k].1;
    let mut pair = row[3].parse::<i32>().unwrap();
    let mut rest = nums(row[4]);
    if y > p / 2 {
        pair = -pair;
        for a in &mut rest {
            *a = if a.abs() == 1000 { -*a } else { 273 - *a };
        }
    }
    Some((pair, rest, row[5].parse().unwrap()))
}
fn main() {
    let v = std::env::args()
        .skip(1)
        .map(|a| a.parse::<i32>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(v.len(), 4, "usage: read ID S X Y");
    match read(v[0],[v[1],v[2],v[3]]){
        Some((i,word,k))=>println!("generator={i} factors={word:?} representative_tie={k}"),
        None=>println!("No exception record. Consult the uncapped census for membership and the original word.")
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signs_and_fixed_point() {
        assert_eq!(
            read(7, [1419, 2826, 1355]),
            Some((1, vec![-1000, 228, 78], 0))
        );
        assert_eq!(
            read(7, [1419, 2826, 2738]),
            Some((-1, vec![1000, 45, 195], 0))
        );
        assert_eq!(read(4, [710, 4616, 0]), Some((2245, vec![22, 20, 1], 0)));
        assert!(read(5, [0, 0, 0]).is_none());
    }
}
