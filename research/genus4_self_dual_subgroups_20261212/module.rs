//! Coordinates on M = C4^3 + C2^2, in the trace basis of #7952.
pub type Mat = [[u8; 5]; 5];
pub type Map = [u8; 5]; // packed columns
pub const BASIS: Map = [1, 4, 16, 64, 128];
pub const SWAP: Map = [16, 4, 1, 64, 128];

pub fn unpack(x: u8) -> Map {
    [x & 3, (x >> 2) & 3, (x >> 4) & 3, (x >> 6) & 1, x >> 7]
}
pub fn pack([a, b, c, d, e]: Map) -> u8 {
    (a % 4) + 4 * (b % 4) + 16 * (c % 4) + 64 * (d % 2) + 128 * (e % 2)
}
pub fn add(x: u8, y: u8) -> u8 {
    x ^ y ^ ((x & y & 0x15) << 1)
}
pub fn double(x: u8) -> u8 {
    add(x, x)
}
pub fn order(x: u8) -> u8 {
    if x == 0 {
        1
    } else if double(x) == 0 {
        2
    } else {
        4
    }
}
pub fn f4(x: u8) -> u8 {
    x ^ ((x & 1) << 5)
}
pub fn apply(t: Map, x: u8) -> u8 {
    // The two high coordinates are binary. Repeated addition includes
    // the low-to-high carries inside each C4 coordinate.
    let mut y = 0;
    for (c, v) in unpack(x).into_iter().zip(t) {
        if c & 1 != 0 {
            y = add(y, v);
        }
        if c & 2 != 0 {
            y = add(y, double(v));
        }
    }
    y
}
pub fn commutes(t: Map) -> bool {
    t.map(f4) == BASIS.map(|x| apply(t, f4(x)))
}
pub fn compose(s: Map, t: Map) -> Map {
    t.map(|x| apply(s, x))
}
pub fn words(group: &[u8]) -> String {
    group
        .iter()
        .map(|x| format!("{x:02x}"))
        .collect::<Vec<_>>()
        .join(" ")
}
fn arr<T: std::fmt::Debug>(v: Vec<T>) -> [T; 5] {
    v.try_into().unwrap()
}
pub fn parse(s: &str) -> Mat {
    arr(s
        .split('/')
        .map(|r| {
            arr(r
                .bytes()
                .map(|x| {
                    assert!((b'0'..=b'3').contains(&x));
                    x - b'0'
                })
                .collect())
        })
        .collect())
}
pub fn parse_map(s: &str) -> Map {
    let rows = parse(s);
    std::array::from_fn(|j| {
        let col = rows.map(|r| r[j]);
        let x = pack(col);
        assert_eq!(unpack(x), col);
        assert_eq!(order(x), order(BASIS[j]));
        x
    })
}
pub fn exponent(p: &Mat, x: u8, y: u8) -> u8 {
    let v = unpack(y);
    let mut total = 0u16;
    for (a, row) in unpack(x).into_iter().zip(p) {
        for (&b, c) in row.iter().zip(v) {
            total += u16::from(a * b * c);
        }
    }
    (total % 4) as u8
}
pub struct Form {
    pub name: String,
    pub degree: u8,
    pub size: usize,
    pub orbit: usize,
    pub target: String,
    pub p: Mat,
    table: Vec<[u8; 256]>,
}
impl Form {
    pub fn value(&self, x: u8, y: u8) -> u8 {
        self.table[x as usize][y as usize]
    }
    pub fn isotropic(&self, g: &[u8]) -> bool {
        g.iter().all(|&x| g.iter().all(|&y| self.value(x, y) == 0))
    }
    pub fn complement(&self, g: &[u8]) -> Vec<u8> {
        (0..=255u8)
            .filter(|&x| g.iter().all(|&y| self.value(x, y) == 0))
            .collect()
    }
    pub fn pull(&self, t: Map) -> Mat {
        t.map(|x| t.map(|y| self.value(x, y)))
    }
    pub fn stable(&self, t: Map) -> bool {
        self.degree == 8 || commutes(t)
    }
    pub fn new(line: &str) -> Self {
        let fields: Vec<_> = line.split('\t').collect();
        let degree = fields[0].parse().unwrap();
        assert!(matches!(degree, 4 | 8));
        let p = parse(fields[3]);
        let f = Self {
            name: format!("{}-{}", degree, fields[1]),
            degree,
            p,
            size: fields[5].parse().unwrap(),
            orbit: fields[4].parse().unwrap(),
            target: format!("8-{}", fields[6]),
            table: (0..=255u8)
                .map(|x| std::array::from_fn(|y| exponent(&p, x, y as u8)))
                .collect(),
        };
        for (i, row) in p.iter().enumerate() {
            for (j, &a) in row.iter().enumerate() {
                assert_eq!(a, p[j][i]);
                if i >= 3 || j >= 3 {
                    assert_eq!(a % 2, 0);
                }
                if (i < 3) != (j < 3) {
                    assert_eq!(a, 0);
                } // block representatives
            }
        }
        assert_eq!(f.complement(&BASIS), [0]);
        if degree == 4 {
            assert_eq!(f.pull(BASIS.map(f4)), p);
        }
        f
    }
}
pub fn forms() -> Vec<Form> {
    let v: Vec<_> = include_str!("fixtures/orbits.tsv")
        .lines()
        .skip(1)
        .map(Form::new)
        .collect();
    assert_eq!(v.len(), 12);
    v
}
