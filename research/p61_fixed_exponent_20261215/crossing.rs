// Integer controls for FactoringAux/Cross.lean and Pieces.lean.
type Block = [usize; 4]; // x,y,u,v in reading order

fn sign(p: usize, q: usize) -> i64 {
    let (a, b, c) = (p & 1, (p >> 1) & 1, p >> 2);
    let (d, e, f) = (q & 1, (q >> 1) & 1, q >> 2);
    let phi = a*d + a*e + a*f + b*e + b*f + c*f + d*b*c + a*e*c + a*b*f;
    1 - 2 * (phi as i64 & 1)
}

fn psi(k: usize, a: usize, b: usize) -> i64 {
    i64::from(a ^ b == k) * sign(a, b)
}

fn direct([x, y, u, v]: Block) -> [i64; 2] {
    let ok = i64::from(x ^ y ^ u ^ v == 0);
    [ok * sign(x, y) * sign(v, u), ok * sign(x, u) * sign(v, y)]
}

// Evaluate the two local factors at a specified 3- or 6-bit message.
// In column order the pairs are (x,u),(y,v), so R and C swap roles.
fn factors([x, y, u, v]: Block, column: bool, costly: bool, k: usize) -> (i64, i64) {
    let (a, b) = if column { (u, y) } else { (y, u) };
    if costly {
        (i64::from(k == x + 8 * a), direct([k % 8, k / 8, b, v])[1])
    } else {
        (psi(k, x, a), psi(k, v, b))
    }
}

// Explicit packed selector mask and payload, including rejecting wrong weights.
fn packed(blocks: &[Block], i: usize, column: bool) -> i64 {
    let t = blocks.len();
    let width = if column { 7*t - 3*i } else { 4*t + 3*i };
    let mut value = 0;
    for word in 0usize..1 << width {
        let mask = word & ((1 << t) - 1);
        if mask.count_ones() as usize != i {
            continue;
        }
        let mut shift = t;
        let (mut left, mut right) = (1, 1);
        for (j, &block) in blocks.iter().enumerate() {
            let costly = (mask >> j & 1 != 0) != column;
            let w = if costly { 6 } else { 3 };
            let k = (word >> shift) & ((1 << w) - 1);
            let (a, b) = factors(block, column, costly, k);
            left *= a;
            right *= b;
            shift += w;
        }
        assert_eq!(shift, width);
        value += left * right;
    }
    value
}

#[derive(Default)]
struct Stats {
    total: usize,
    zeros: usize,
    negative: usize,
    cancellations: usize,
    premature_errors: usize,
}

impl Stats {
    fn check(&mut self, answer: i64, parts: &[i64], divisor: i64) {
        let sum: i64 = parts.iter().sum();
        assert_eq!(sum % divisor, 0);
        assert_eq!(sum / divisor, answer);
        self.total += 1;
        self.zeros += usize::from(answer == 0);
        self.negative += usize::from(answer < 0);
        self.cancellations += usize::from(answer == 0 && parts.iter().any(|&v| v != 0));
        let early: i64 = parts.iter().map(|v| v / divisor).sum();
        self.premature_errors += usize::from(early != answer);
    }

    fn report(&self, label: &str) {
        println!("{label},{},{},{},{},{}", self.total, self.zeros, self.negative,
            self.cancellations, self.premature_errors);
    }
}

fn crossing() {
    let mut one = Stats::default();
    let mut cases = Vec::new();
    for n in 0..4096 {
        let z = [n % 8, n / 8 % 8, n / 64 % 8, n / 512];
        let target = i64::from(z[0] == z[3] && z[1] == z[2]);
        let rc = direct(z);
        let row = [packed(&[z], 0, false), packed(&[z], 1, false)];
        let col = [packed(&[z], 0, true), packed(&[z], 1, true)];
        assert_eq!(rc, row);
        assert_eq!(rc, col);
        one.check(target, &rc, 2);
        cases.push((z, target, rc, row, col));
    }
    one.report("three_bits_packed");
    let mut two = Stats::default();
    let mut explicit = Stats::default();
    // Sum each payload separately before the selector sum for all 8^8 inputs.
    // Recheck a 64-input subset by scanning the entire packed message.
    for &(a, ta, [ra, ca], row_a, col_a) in &cases {
        for &(b, tb, [rb, cb], row_b, col_b) in &cases {
            let expected = [ra*rb, ra*cb + ca*rb, ca*cb];
            for (left, right) in [(row_a, row_b), (col_a, col_b)] {
                let mut result = [0; 3];
                for mask in 0usize..4 {
                    result[mask.count_ones() as usize] += left[mask & 1] * right[mask >> 1];
                }
                assert_eq!(expected, result);
            }
            two.check(ta * tb, &expected, 4);
            if a[0] == 0 && a[1] == 0 && a[2] == a[3]
                && b[0] == b[3] && b[1] == 0 && b[2] == 0
            {
                for (i, &value) in expected.iter().enumerate() {
                    assert_eq!(packed(&[a, b], i, false), value);
                    assert_eq!(packed(&[a, b], i, true), value);
                }
                explicit.check(ta * tb, &expected, 4);
            }
        }
    }
    assert_eq!(two.total, 1 << 24);
    assert_eq!(explicit.total, 64);
    two.report("six_bits_factored");
    explicit.report("six_bits_packed_subset");
}

// A vertex table is indexed by horizontal, vertical and diagonal strings.
// Axis strings have their upper two bits pinned to zero. Diagonals use all 3.
type Table = [[[i64; 8]; 2]; 2];

fn table(id: usize) -> Table {
    let mut out = [[[0; 8]; 2]; 2];
    for (h, row) in out.iter_mut().enumerate() {
        for (v, cell) in row.iter_mut().enumerate() {
            for (x, value) in cell.iter_mut().enumerate() {
                *value = match id {
                    0 => 0,
                    1..=3 => i64::from(h == 0 && v == 0 && x == id - 1),
                    _ => ((id*id + 3*h + id*v + (id + h + 2*v)*x + x*x) % 5) as i64 - 2,
                };
            }
        }
    }
    out
}

fn direct_grid(a: &Table, b: &Table, c: &Table, d: &Table) -> i64 {
    let mut sum = 0;
    for n in 0..1024 {
        let (h, k, l, r) = (n & 1, n >> 1 & 1, n >> 2 & 1, n >> 3 & 1);
        let (x, y) = (n >> 4 & 7, n >> 7);
        sum += a[h][l][x] * b[h][r][y] * c[k][l][y] * d[k][r][x];
    }
    sum
}

fn merge(a: &Table, b: &Table, column: bool, reverse: bool) -> Table {
    let mut out = [[[0; 8]; 2]; 2];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            for k in 0..2 {
                for x in 0..8 {
                    for y in 0..8 {
                        let product = if column { a[i][k][x] * b[j][k][y] }
                            else { a[k][i][x] * b[k][j][y] };
                        let s = if reverse { sign(y, x) } else { sign(x, y) };
                        cell[x ^ y] += product * s;
                    }
                }
            }
        }
    }
    out
}

fn dot(a: Table, b: Table) -> i64 {
    let flat = |x: Table| x.into_iter().flatten().flatten();
    flat(a).zip(flat(b)).map(|(x, y)| x*y).sum()
}

fn grid() {
    let tables: Vec<_> = (0..8).map(table).collect();
    let mut stats = Stats::default();
    for a in &tables {
        for b in &tables {
            for c in &tables {
                for d in &tables {
                    let r = dot(merge(a, b, false, false), merge(c, d, false, true));
                    let s = dot(merge(a, c, true, false), merge(b, d, true, true));
                    stats.check(direct_grid(a, b, c, d), &[r, s], 2);
                }
            }
        }
    }
    assert!(stats.negative > 0 && stats.cancellations > 0 && stats.premature_errors > 0);
    stats.report("signed_grid_2x2");
}

fn main() {
    println!("control,cases,zeros,negatives,zero_by_cancellation,wrong_if_divided_early");
    crossing();
    grid();
}
