// Unfold the unsigned-coordinate tables along partitions of the exponent bits.
// The independent calculation uses a recurrence instead of direct powers.
include!("field.rs");
type Pair = (F, F);
fn times((a, b): Pair, (c, d): Pair) -> Pair {
    (sub(mul(a, c), mul(b, d)), add(mul(a, d), mul(b, c)))
}
fn pow(mut z: Pair, mut k: F) -> Pair {
    let mut y = (1, 0);
    while k != 0 {
        if k & 1 != 0 {
            y = times(y, z);
        }
        z = times(z, z);
        k >>= 1;
    }
    y
}
fn base() -> Pair {
    for a in 1..10000 {
        let b = power(1 + a * a, P - 2);
        let z = (mul(a * a - 1, b), mul(2 * a, b));
        assert_eq!(times(z, (z.0, P - z.1)), (1, 0));
        if pow(z, (P + 1) / 2) == (P - 1, 0) {
            let g = pow(z, (P + 1) / 4096);
            assert_eq!(pow(g, 2048), (P - 1, 0));
            return g;
        }
    }
    panic!()
}

fn rank(a: &mut [F], cols: usize) -> usize {
    let rows = a.len() / cols;
    let mut r = 0;
    for col in 0..cols {
        let Some(i) = (r..rows).find(|&i| a[i * cols + col] != 0) else {
            continue;
        };
        if i != r {
            for j in col..cols {
                a.swap(i * cols + j, r * cols + j)
            }
        }
        let u = a[r * cols + col];
        for t in r + 1..rows {
            let v = a[t * cols + col];
            if v == 0 {
                continue;
            }
            for j in col..cols {
                a[t * cols + j] = sub(mul(u, a[t * cols + j]), mul(v, a[r * cols + j]));
            }
        }
        r += 1;
        if r == rows {
            break;
        }
    }
    r
}
fn submasks(mask: usize) -> Vec<usize> {
    (0..1024).filter(|v| v & !mask == 0).collect()
}
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let small = args == ["--small"];
    assert!(small || args.is_empty());
    assert_eq!(rank(&mut [1, 2, 3, 4, 5, 6, 7, 8, 9], 3), 2);
    assert_eq!(rank(&mut [0, 0, 0, 0, 1, 0, 1, 0, 1], 3), 2);
    assert_eq!(rank(&mut [0, 1, 1, 1], 2), 2);
    let g = base();
    let all = roots();
    let sides: Vec<_> = (0..1024).map(submasks).collect();
    println!("r,cut,x,rhs,mask,masked");
    for r in (1..1024).step_by(2) {
        let gr = pow(g, r);
        let mut table = [[0; 1024]; 4];
        let mut phases = [(0, 0); 1024];
        for i in 0..1024 {
            phases[i] = pow(gr, 2 * i as F);
            let (a, _) = pow(gr, 2 * i as F + 1);
            let x = add(a, a);
            let y = add(mul(sub(mul(x, x), 3), x), 0x54aa66b458b77ec);
            let z = pow(gr, 3 * (2 * i as F + 1)).0;
            assert_eq!(y, add(add(z, z), 0x54aa66b458b77ec));
            let w = F::from(lifts(x));
            table[0][i] = x;
            table[1][i] = y;
            table[2][i] = w;
            table[3][i] = mul(x, w);
        }
        let mut ordered = table[0].to_vec();
        ordered.sort_unstable();
        assert_eq!(ordered, all);
        for cut in 1usize..512 {
            if r != 1 && cut.count_ones() != 5 {
                continue;
            }
            let rows = &sides[cut];
            let cols = &sides[1023 ^ cut];
            let mut ranks = [0; 4];
            let mut a = [0; 1024];
            for which in (if r == 1 { 0 } else { 2 })..4 {
                let mut i = 0;
                for &j in rows {
                    for &k in cols {
                        let v = table[which][j | k];
                        if which == 0 {
                            let (s, t) = times(gr, phases[j]);
                            let (u, w) = phases[k];
                            let half = sub(mul(s, u), mul(t, w));
                            assert_eq!(v, add(half, half));
                        }
                        a[i] = v;
                        i += 1;
                    }
                }
                assert_eq!(i, 1024);
                ranks[which] = rank(&mut a, cols.len());
            }
            let [x, y, w, v] = ranks;
            if r == 1 {
                assert_eq!(x, 2);
                assert_eq!(y, 3.min(rows.len()).min(cols.len()));
            }
            println!("{r},{cut},{x},{y},{w},{v}");
        }
        if small {
            break;
        }
    }
}
