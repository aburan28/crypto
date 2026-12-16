// Tiny integer contractions. A vertex table uses incident edges in input order,
// least significant first. Each undirected edge has one shared bit string.
type Edge = (usize, usize, usize);

fn mask(width: usize) -> usize {
    (1 << width) - 1
}

fn direct(edges: &[Edge], tables: &[&[i64]], bits: usize) -> i64 {
    let mut sum = 0;
    for mut assignment in 0..1 << bits {
        let mut key = vec![0; tables.len()];
        for &(a, b, w) in edges.iter().rev() {
            for v in [a, b] {
                key[v] = (key[v] << w) | (assignment & mask(w));
            }
            assignment >>= w;
        }
        sum += tables.iter().zip(key).map(|(t, i)| t[i]).product::<i64>();
    }
    sum
}

fn grouped(edges: &[Edge], tables: &[&[i64]], color: &[usize], k: usize) -> (i64, Vec<usize>, usize) {
    let mut pairs = Vec::new();
    let mut widths = Vec::new();
    let mut location = vec![None; edges.len()];
    for i in 0..k {
        for j in i+1..k {
            let mut w = 0;
            for (e, &(a, b, bits)) in edges.iter().enumerate() {
                if (color[a].min(color[b]), color[a].max(color[b])) == (i, j) {
                    location[e] = Some((pairs.len(), w));
                    w += bits;
                }
            }
            pairs.push((i, j));
            widths.push(w);
        }
    }
    // Use an extra bit even on the widest pair, to exercise zero padding.
    // The diagonal is pinned to zero by omitting it from the assignment.
    let stride = widths.iter().max().unwrap() + 1;
    let size = 1 << (stride * pairs.len());
    let mut values = vec![1i64; size];
    for g in 0..k {
        let mut visible = 0;
        for (p, &(i, j)) in pairs.iter().enumerate() {
            if i == g || j == g {
                visible |= mask(stride) << (p * stride);
            }
        }
        // Enumerate only this group's incident and internal wires. States
        // differing only on internal wires add to the same external entry.
        let mut local_bits = 0;
        let mut scope = Vec::new();
        for (e, &(a, b, w)) in edges.iter().enumerate() {
            if color[a] == g || color[b] == g {
                scope.push((e, local_bits));
                local_bits += w;
            }
        }
        let mut tab = vec![0i64; size];
        for assignment in 0..1 << local_bits {
            let mut external = 0;
            for &(e, shift) in &scope {
                if let Some((p, offset)) = location[e] {
                    let digit = (assignment >> shift) & mask(edges[e].2);
                    external |= digit << (p * stride + offset);
                }
            }
            let mut weight = 1;
            for (v, t) in tables.iter().enumerate() {
                if color[v] != g {
                    continue;
                }
                let mut key = 0;
                let mut pos = 0;
                for &(e, shift) in &scope {
                    let (a, b, w) = edges[e];
                    if a == v || b == v {
                        key |= ((assignment >> shift) & mask(w)) << pos;
                        pos += w;
                    }
                }
                weight *= t[key];
            }
            tab[external] += weight;
        }
        // Nonzero padding never received an entry, including on empty groups.
        for (i, value) in values.iter_mut().enumerate() {
            *value *= tab[i & visible];
        }
    }
    (values.into_iter().sum(), widths, size)
}

#[derive(Clone, Copy, Default)]
struct Moment {
    sum: u64,
    squares: u64,
}

impl Moment {
    fn push(&mut self, value: usize) {
        self.sum += value as u64;
        self.squares += (value as u64).pow(2);
    }

    fn verify(self, n: u64, divisor: u64, u: u64, p: u64) -> u64 {
        // Check equality for the means with the tight choice B = U.
        assert_eq!(self.sum * divisor, n * u);
        let numerator = n * self.squares - self.sum.pow(2);
        assert!(numerator <= n * n * u * p);
        numerator
    }
}

fn check(name: &str, edges: &[Edge], tables: &[&[i64]]) {
    let mut degree = vec![0; tables.len()];
    for &(a, b, w) in edges {
        assert!(a != b && w > 0);
        degree[a] += w;
        degree[b] += w;
    }
    for (t, &w) in tables.iter().zip(&degree) {
        assert_eq!(t.len(), 1 << w);
    }
    let bits: usize = edges.iter().map(|e| e.2).sum();
    let u = degree.iter().sum::<usize>() as u64;
    let p = *degree.iter().max().unwrap() as u64;
    assert_eq!(u, 2 * bits as u64);
    let expected = direct(edges, tables, bits);
    for k in [2usize, 3] {
        let n = k.pow(tables.len() as u32);
        let mut masses = vec![Moment::default(); k];
        let mut widths = vec![Moment::default(); k * (k - 1) / 2];
        let mut padded = 0;
        for mut index in 0..n {
            let mut color = Vec::new();
            let mut mass = vec![0; k];
            for &w in &degree {
                let g = index % k;
                index /= k;
                mass[g] += w;
                color.push(g);
            }
            let (value, pair, size) = grouped(edges, tables, &color, k);
            assert_eq!(expected, value, "{name} {color:?}");
            padded += size;
            for (m, x) in masses.iter_mut().zip(mass) {
                m.push(x);
            }
            for (m, x) in widths.iter_mut().zip(pair) {
                m.push(x);
            }
        }
        let n = n as u64;
        let k = k as u64;
        let mv = masses[0].verify(n, k, u, p);
        let pv = widths[0].verify(n, k*k, u, p);
        for m in masses {
            assert_eq!(m.verify(n, k, u, p), mv);
        }
        for m in widths {
            assert_eq!(m.verify(n, k*k, u, p), pv);
        }
        println!("{name},{},{bits},{k},{u},{p},{n},{expected},{padded},{mv},{pv},{}", tables.len(), n*n);
    }
}

fn main() {
    println!("case,vertices,wire_bits,k,u,p,colorings,value,padded_assignments,mass_var_num,pair_var_num,var_den");
    check("isolated", &[], &[&[-3], &[2]]);
    check("cancellation", &[(0,1,2)], &[&[1,-1,3,-3], &[2,2,-1,-1]]);
    check("triangle_tail", &[(0,1,1),(1,2,1),(2,0,1),(0,3,1)],
          &[&[1,2,-3,1,0,-1,2,4], &[2,0,1,-3], &[0,1,-1,4], &[3,-2]]);
    check("path_isolate", &[(0,1,2),(1,2,1),(2,3,1)],
          &[&[-1,1,2,0], &[2,-1,0,4,3,-2,1,-1], &[1,-3,4,0], &[2,1], &[-2]]);
    check("parallel", &[(0,1,2),(1,0,1),(1,2,1)],
          &[&[1,0,-1,1,-2,3,4,0], &[2,-1,0,1,3,-2,0,4,1,1,-2,2,0,2,1,4], &[1,-3]]);
}
