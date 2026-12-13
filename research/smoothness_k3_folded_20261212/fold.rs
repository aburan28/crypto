//! Each projected list is accompanied by its reflected list with the same
//! weight. Rebuild the second list from endpoint choices, before integer replay.
use std::collections::BTreeMap;
use std::fmt::Write;
use std::fs::read_to_string as read;
type Row = Vec<[usize; 2]>;
struct Image {
    row: usize,
    // For each joint in the image, the source joint and orientation change.
    bits: Vec<(usize, u8)>,
}
fn num(s: &str) -> usize {
    s.parse().unwrap()
}
fn perm() -> Vec<Image> {
    let mut pool = BTreeMap::new();
    for l in read("top/pool-4.tsv").unwrap().lines().skip(1) {
        let (j, s) = l.split_once('\t').unwrap();
        let v: [i32; 10] = s
            .split(',')
            .map(|w| w.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert!(pool.insert(v, num(j)).is_none());
    }
    assert_eq!(pool.len(), 16288);
    let mut p = vec![0; 31792];
    for (v, &j) in &pool {
        let mut w = *v;
        for (x, a) in w.iter_mut().zip([2, -1, -1, -1, -1, -1, -1, -1, 2, 0]) {
            *x -= v[8] * a;
        }
        p[j] = *pool.get(&w).or_else(|| pool.get(&w.map(|x| -x))).unwrap();
    }
    for j in 15504..31792 {
        assert_eq!(p[p[j]], j);
    }
    let mut lookup = BTreeMap::new();
    let mut rows = Vec::new();
    for l in read("top/support-4.tsv").unwrap().lines().skip(1) {
        let r: Row = l
            .split('\t')
            .nth(2)
            .unwrap()
            .split(';')
            .map(|e| match e.split_once(',') {
                Some((a, b)) => [num(a), num(b)],
                None => [num(e); 2],
            })
            .collect();
        assert!(r.iter().all(|&[x, y]| x <= y));
        assert!(r.is_sorted());
        assert!(r.windows(2).all(|v| v[0] != v[1]));
        // Equal rows are interchangeable for a projected demand.
        lookup.insert(r.clone(), rows.len() + 1);
        rows.push(r);
    }
    assert_eq!(rows.len(), 2137);
    rows.iter()
        .map(|r| {
            let mut joint = 0;
            let mut image = Vec::new();
            for &[x, y] in r {
                let (a, b) = (p[x], p[y]);
                image.push(([a.min(b), a.max(b)], (joint, u8::from(a > b))));
                joint += usize::from(x != y);
            }
            image.sort_unstable();
            let key = image.iter().map(|e| e.0).collect::<Row>();
            let row = lookup[&key];
            let bits = image
                .into_iter()
                .filter_map(|([a, b], e)| (a != b).then_some(e))
                .collect();
            Image { row, bits }
        })
        .collect()
}

impl Image {
    fn apply(&self, s: &str) -> String {
        let digits = s
            .chars()
            .map(|c| c.to_digit(16).unwrap() as u8)
            .collect::<Vec<_>>();
        let n = self.bits.len();
        assert_eq!(digits.len(), n.div_ceil(4));
        if n % 4 != 0 {
            assert_eq!(digits[n / 4] >> (n % 4), 0);
        }
        let mut result = vec![0u8; digits.len()];
        for (i, &(j, flip)) in self.bits.iter().enumerate() {
            let b = (digits[j / 4] >> (j % 4)) & 1;
            result[i / 4] |= (b ^ flip) << (i % 4);
        }
        result
            .into_iter()
            .map(|v| char::from_digit(u32::from(v), 16).unwrap())
            .collect()
    }
}
fn expand(s: &str, images: &[Image]) -> String {
    let mut text = String::new();
    for rec in s.split_terminator("\n\n") {
        let mut lines = rec.lines();
        let head = lines.next().unwrap();
        let h = head.split_whitespace().collect::<Vec<_>>();
        assert_eq!((h[0], h[2]), ("4", "11"));
        writeln!(text, "{head}").unwrap();
        for l in lines {
            writeln!(text, "{l}").unwrap();
            let mut fields = l.split_whitespace();
            text += fields.next().unwrap();
            let mut n = 0;
            for f in fields {
                let (id, s) = f.split_once(':').unwrap();
                let m = &images[num(id) - 1];
                write!(text, " {}:{}", m.row, m.apply(s)).unwrap();
                n += 1;
            }
            assert!(n == 1 || n == 3);
            text.push('\n');
        }
        text.push('\n');
    }
    text
}
fn halve(s: &str) -> String {
    let mut text = String::new();
    for rec in s.split_terminator("\n\n") {
        let mut lines = rec.lines();
        writeln!(text, "{}", lines.next().unwrap()).unwrap();
        while let Some(a) = lines.next() {
            let b = lines.next().unwrap();
            assert_eq!(a.split_whitespace().next(), b.split_whitespace().next());
            writeln!(text, "{a}").unwrap();
        }
        text.push('\n');
    }
    text
}
fn main() {
    let a = std::env::args().collect::<Vec<_>>();
    let s = read(&a[2]).unwrap();
    let result = match a[1].as_str() {
        "expand" => expand(&s, &perm()),
        "halve" => halve(&s),
        _ => panic!("expand or halve"),
    };
    std::fs::write(&a[3], result).unwrap();
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reverse_and_flip() {
        let m = Image {
            row: 1,
            bits: vec![(4, 1), (3, 0), (2, 0), (1, 0), (0, 1)],
        };
        assert_eq!(m.apply("21"), "81");
        assert_eq!(m.apply("81"), "21");
        let rec = "4 0 11 1\n5 1:21\n\n";
        assert_eq!(halve(&expand(rec, &[m])), rec);
    }
    #[test]
    #[should_panic]
    fn odd() {
        halve("4 0 11 0\n1 1:e\n\n");
    }
    #[test]
    #[should_panic]
    fn padding() {
        Image {
            row: 1,
            bits: vec![(0, 0)],
        }
        .apply("a");
    }
}
