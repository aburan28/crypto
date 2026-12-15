//! Object IDs and actual Frobenius successor columns of #7952.
use crate::groups::*;
use std::collections::BTreeMap;
fn hex(s: &str) -> u16 {
    u16::from_str_radix(s, 16).unwrap()
}
fn byte(s: &str) -> u8 {
    u8::try_from(hex(s)).unwrap()
}

pub fn trace(x: u8) -> u8 {
    let [a, b, c, d, e] = unpack(x);
    pack([a + 2 * d, b + a, c + b, d, e + c])
}
pub fn dual(x: u8) -> u8 {
    let [p, q, r, s, t] = unpack(x);
    let z = (8 - r - 2 * t) % 4;
    let y = (8 - q - z) % 4;
    let x = (8 - p - y) % 4;
    pack([x, y, z, s + x, t])
}
pub fn phi(x: u8) -> u8 {
    let [a, b, c, d, e] = unpack(x);
    pack([4 + c + 2 * e - b, b, a + 2 * b + 2 * d, b + e, d])
}
pub struct Table {
    pub ids: [u16; 256],
    pub step: [u8; 256],
}
impl Table {
    fn read(data: &str, action: fn(u8) -> u8) -> Self {
        let mut by_id = BTreeMap::new();
        let mut by_code = BTreeMap::new();
        for line in data.lines().skip(1) {
            let f: Vec<_> = line.split('\t').collect();
            let code = byte(f[6]);
            assert!(by_id.insert(hex(f[0]), code).is_none());
            assert!(by_code.insert(code, f).is_none());
        }
        assert_eq!(by_code.len(), 256);
        let t = Self {
            ids: std::array::from_fn(|i| hex(by_code[&(i as u8)][0])),
            step: std::array::from_fn(|i| by_id[&hex(by_code[&(i as u8)][2])]),
        };
        for x in 0..=255u8 {
            assert_eq!(t.step[x as usize], action(x));
            let mut y = x;
            let d = (1..=8)
                .find(|_| {
                    y = t.step[y as usize];
                    y == x
                })
                .unwrap();
            assert_eq!(d, by_code[&x][5].parse::<usize>().unwrap());
            assert!(matches!(d, 1 | 2 | 4 | 8));
        }
        t
    }
    pub fn names(&self, v: &[u8]) -> String {
        v.iter()
            .map(|&x| format!("{:04x}", self.ids[x as usize]))
            .collect::<Vec<_>>()
            .join(" ")
    }
    pub fn periods(&self, l: &Sub) -> (usize, usize) {
        let mut image = *l;
        let mut field = None;
        for d in 1..=8 {
            image = image.map(|x| self.step[x as usize]);
            if field.is_none() && image.iter().all(|x| l.contains(x)) {
                field = Some(d);
            }
            if image == *l {
                return (field.unwrap(), d);
            }
        }
        unreachable!()
    }
}
pub fn tables() -> (Table, Table) {
    let g = Table::read(include_str!("fixtures/trace.tsv"), trace);
    let h = Table::read(include_str!("fixtures/dual.tsv"), dual);
    let mut seen = [false; 256];
    let mut targets = [false; 256];
    for line in include_str!("fixtures/matching.tsv").lines().skip(1) {
        let f: Vec<_> = line.split('\t').collect();
        let (x, y) = (byte(f[2]), byte(f[3]));
        let (i, j) = (x as usize, y as usize);
        assert!(!seen[i] && !targets[j]);
        seen[i] = true;
        targets[j] = true;
        assert_eq!(phi(x), y);
        assert_eq!((g.ids[i], h.ids[j]), (hex(f[0]), hex(f[1])));
        assert_eq!(phi(g.step[i]), h.step[j]);
        for e in BASIS {
            assert_eq!(phi(add(x, e)), add(y, phi(e)));
        }
    }
    assert!(seen.into_iter().all(|x| x));
    (g, h)
}
