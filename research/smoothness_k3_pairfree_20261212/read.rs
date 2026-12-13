//! Binary search the prior orbit key, then scan the matching prefix of
//! the variable-length frontier file. Fall back for old lengths 0 to 2.
fn opposite(j: i32) -> i32 {
    if (1..=272).contains(&j) {
        273 - j
    } else {
        -j
    }
}
fn get(dir: &str, id: &str, s: i32, x: i32, y: i32, prime: i32) -> Option<(usize, u8, u8)> {
    use std::io::{Read, Seek, SeekFrom};
    let mut file = std::fs::File::open(format!("{dir}/triples/two/lookup-{id}.bin")).unwrap();
    let (mut lo, mut hi) = (0, file.metadata().unwrap().len() / 16);
    while lo < hi {
        let mid = (lo + hi) / 2;
        file.seek(SeekFrom::Start(mid * 16)).unwrap();
        let mut row = [0; 16];
        file.read_exact(&mut row).unwrap();
        let key = [0, 2, 4].map(|i| i32::from(u16::from_le_bytes([row[i], row[i + 1]])));
        match key.cmp(&[s, x, y.min(prime - y)]) {
            std::cmp::Ordering::Equal => return Some((mid as usize, row[6], row[7])),
            std::cmp::Ordering::Less => lo = mid + 1,
            std::cmp::Ordering::Greater => hi = mid,
        }
    }
    None
}
fn main() {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    assert!(matches!(a.len(), 5 | 7), "read DIR ID S X Y [P T]");
    let (dir, id) = (&a[0], &a[1]);
    let prime = match id.as_str() {
        "4" | "8" => 8191,
        "5" => 1021,
        "7" => 4093,
        _ => panic!("unresolved fixture"),
    };
    let s = a[2].parse::<i32>().unwrap();
    let [x, y] = [3, 4].map(|i| {
        if a[i] == "O" {
            -1
        } else {
            a[i].parse::<i32>().unwrap()
        }
    });
    assert!(
        (0..=prime).contains(&s)
            && ((x, y) == (-1, -1) || ((0..prime).contains(&x) && (0..prime).contains(&y)))
    );
    let (p, t) = if a.len() == 7 {
        (
            a[5].parse::<usize>().unwrap(),
            a[6].parse::<usize>().unwrap(),
        )
    } else {
        (0, usize::MAX)
    };
    let Some((i, h, l)) = get(dir, id, s, x, y, prime) else {
        let reader = std::env::current_exe().unwrap().with_file_name("read-two");
        let status = std::process::Command::new(reader)
            .arg(format!("{dir}/triples/two"))
            .args(&a[1..5])
            .status()
            .unwrap();
        assert!(status.success());
        return;
    };
    let bytes = std::fs::read(format!("{dir}/front-{id}.bin")).unwrap();
    let mut data = bytes.as_slice();
    for _ in 0..i {
        data = &data[2 + 10 * usize::from(data[1])..];
    }
    let (one, n) = (data[0], data[1]);
    let mut f = vec![];
    for w in data[2..2 + 10 * usize::from(n)].as_chunks::<10>().0 {
        let word = [2, 6].map(|i| {
            let j = i32::from_le_bytes(w[i..i + 4].try_into().unwrap());
            if y > prime / 2 {
                opposite(j)
            } else {
                j
            }
        });
        f.push((w[0] as usize, w[1] as usize, word));
    }
    let Some(&(u, v, word)) = f.iter().rev().find(|(u, v, _)| *u <= p && *v <= t) else {
        println!("No witness at P={p} T={t}. Frontier {f:?}");
        return;
    };
    println!("height={h} old={l} P={u} T={v} word={word:?}");
    if p == 0 {
        let cap = if a.len() == 5 { v } else { t };
        println!(
            "Two triples required at T={cap} = {}",
            one == 255 || usize::from(one) > cap
        );
    }
    let cat = std::fs::read_to_string(format!("{dir}/catalog-{id}.tsv")).unwrap();
    for j in word.into_iter().filter(|&j| j != 0) {
        let key = format!("{}\t", j.abs());
        let r = cat
            .lines()
            .find(|l| l.starts_with(&key))
            .unwrap()
            .split('\t')
            .collect::<Vec<_>>();
        let signed = r[6]
            .split(',')
            .map(|c| {
                (j.signum() * c.parse::<i32>().unwrap())
                    .rem_euclid(prime)
                    .to_string()
            })
            .collect::<Vec<_>>()
            .join(",");
        println!("{j} X={} Y={signed} Z={}", r[5], r[7]);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signs() {
        assert_eq!(
            [0, 1, 272, 1000, -1001, 10000].map(opposite),
            [0, 272, 1, -1000, 1001, -10000]
        );
    }
}
