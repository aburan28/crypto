//! Binary search the two-letter patch, then consult the original census.
use std::io::{Read, Seek, SeekFrom};
type Answer = (i32, i32, Vec<i32>);
fn opposite(j: i32) -> i32 {
    if j.abs() >= 1000 {
        -j
    } else {
        273 - j
    }
}
fn word(s: &str, negative: bool) -> Vec<i32> {
    s.split(',')
        .filter(|x| !x.is_empty())
        .map(|x| {
            let j = x.parse().unwrap();
            if negative {
                opposite(j)
            } else {
                j
            }
        })
        .collect()
}
fn get(path: &str) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"))
}
fn find(dir: &str, id: i32, p: i32, [s, x, y]: [i32; 3]) -> Result<Answer, &'static str> {
    assert!(
        (0..=p).contains(&s)
            && ((x, y) == (-1, -1) || ((0..p).contains(&x) && (0..p).contains(&y)))
    );
    let key = [s, x, y.min(p - y)];
    let mut patch = std::fs::File::open(format!("{dir}/lookup-{id}.bin")).unwrap();
    let size = patch.metadata().unwrap().len();
    assert_eq!(size % 16, 0);
    let (mut lo, mut hi) = (0, size / 16);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        patch.seek(SeekFrom::Start(mid * 16)).unwrap();
        let mut a = [0; 16];
        patch.read_exact(&mut a).unwrap();
        let u = |i: usize| i32::from(u16::from_le_bytes([a[i], a[i + 1]]));
        match [u(0), u(2), u(4)].cmp(&key) {
            std::cmp::Ordering::Less => lo = mid + 1,
            std::cmp::Ordering::Greater => hi = mid,
            std::cmp::Ordering::Equal => {
                if a[8] == 255 {
                    assert_eq!(a[7], 5);
                    return Ok((i32::from(a[6]), 255, vec![]));
                }
                let w = [12, 14].map(|i| {
                    let j = i32::from(u(i) as i16);
                    if y > p / 2 {
                        opposite(j)
                    } else {
                        j
                    }
                });
                return Ok((i32::from(a[6]), i32::from(a[8]), w.to_vec()));
            }
        }
    }
    let base = format!("{dir}/uncapped/base");
    let sizes = get(&format!("{base}/fibres-{id}.tsv"));
    let mut offset = 0;
    for (i, r) in sizes.lines().skip(1).enumerate() {
        let n = r.split('\t').nth(2).unwrap().parse::<usize>().unwrap_or(0);
        if i != s as usize {
            offset += n;
            continue;
        }
        if n == 0 {
            return Err("Singular fibre.");
        }
        let mut file = std::fs::File::open(format!("{base}/points-{id}.bin")).unwrap();
        file.seek(SeekFrom::Start(16 * offset as u64)).unwrap();
        let mut bytes = vec![0; 16 * n];
        file.read_exact(&mut bytes).unwrap();
        for a in bytes.as_chunks::<16>().0 {
            let coord = |i| {
                let n = u16::from_le_bytes([a[i], a[i + 1]]);
                if n == 65535 {
                    -1
                } else {
                    i32::from(n)
                }
            };
            if [coord(2), coord(4)] != [x, y] {
                continue;
            }
            if a[6] == 255 {
                return Err("Outside the specialization image.");
            }
            if a[6] == 254 {
                let patches = get(&format!("{dir}/uncapped/new-{id}.tsv"));
                let prefix = format!("{s}\t{x}\t{}\t", key[2]);
                let r = patches
                    .lines()
                    .find(|r| r.starts_with(&prefix))
                    .unwrap()
                    .split('\t')
                    .collect::<Vec<_>>();
                let w = word(r[7], y > p / 2);
                assert!(w.len() <= 2);
                return Ok((r[3].parse().unwrap(), 0, w));
            }
            let j = i32::from_le_bytes(a[8..12].try_into().unwrap());
            let names = get(&format!("{base}/labels-{id}.tsv"));
            let f = names
                .lines()
                .nth(j.unsigned_abs() as usize)
                .unwrap()
                .split('\t')
                .collect::<Vec<_>>();
            let w = word(f[5], j < 0);
            assert_eq!(w.len(), a[7] as usize);
            assert!(w.len() <= 2);
            return Ok((i32::from(a[6]), 0, w));
        }
        break;
    }
    Err("Point not on this fibre.")
}
fn main() {
    let v = std::env::args().skip(1).collect::<Vec<_>>();
    assert_eq!(
        v.len(),
        5,
        "usage: read EXPORT_DIR ID PARAMETER X Y (use O O for identity)"
    );
    let id = v[1].parse().unwrap();
    let p = match id {
        4 | 8 => 8191,
        5 => 1021,
        7 => 4093,
        _ => panic!("unknown fixture"),
    };
    let key = std::array::from_fn(|i| {
        if v[2 + i] == "O" {
            -1
        } else {
            v[2 + i].parse().unwrap()
        }
    });
    let dir = &v[0];
    let (height, cap, w) = match find(dir, id, p, key) {
        Ok(t) => t,
        Err(e) => {
            println!("{e}");
            return;
        }
    };
    if cap == 255 {
        println!("height={height} impossible with two letters (old length 5)");
        return;
    }
    println!("height={height} least_cap={cap} word={w:?}");
    let catalog = get(&format!("{dir}/catalog-{id}.tsv"));
    for j in w {
        let prefix = format!("{}\t", j.abs());
        let r = catalog
            .lines()
            .find(|s| s.starts_with(&prefix))
            .unwrap()
            .split('\t')
            .collect::<Vec<_>>();
        let y = r[6]
            .split(',')
            .map(|x| {
                (x.parse::<i32>().unwrap() * j.signum())
                    .rem_euclid(p)
                    .to_string()
            })
            .collect::<Vec<_>>()
            .join(",");
        println!("{j} X={} Y={y} Z={}", r[5], r[7])
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signs() {
        assert_eq!(word("1,272,-1000,1001", true), [272, 1, 1000, -1001]);
        assert_eq!(word("", true), Vec::<i32>::new());
    }
}
