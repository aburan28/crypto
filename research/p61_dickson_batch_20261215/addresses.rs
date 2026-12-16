// Fixed indexed witnesses for the two #8385 coefficient panels.
// Decode and validate addresses before reconstructing the raw coefficients.
type Lists = [Vec<u64>; 4];
fn size(n: usize, length: usize) -> u64 {
    choose_u128((n + length - 1) as u128, length as u128)
        .try_into()
        .unwrap()
}
fn rank(n: usize, word: &[usize]) -> u64 {
    let mut ans = 0;
    let mut lo = 0;
    for (j, &x) in word.iter().enumerate() {
        assert!(lo <= x && x < n);
        for y in lo..x {
            ans += size(n - y, word.len() - j - 1);
        }
        lo = x;
    }
    ans
}
fn decode<const K: usize>(n: usize, mut address: u64) -> [usize; K] {
    assert!(address < size(n, K));
    let mut lo = 0;
    let mut out = [0; K];
    for (j, x) in out.iter_mut().enumerate() {
        while lo < n {
            let remaining = size(n - lo, K - j - 1);
            if address < remaining {
                break;
            }
            address -= remaining;
            lo += 1;
        }
        assert!(lo < n);
        *x = lo;
    }
    assert_eq!(address, 0);
    out
}
fn panel(a: &[Point], cases: Cases) -> Lists {
    let b = a.len() / 2;
    let mut ids: Lists = Default::default();
    let c = size(b, 4);
    if cfg!(small) {
        let quads: Vec<_> = (0..c)
            .map(|i| key(point_sum(a, &decode::<4>(b, i))))
            .collect();
        for (row, q) in cases.iter().copied().enumerate() {
            for t in 0..size(2 * b, 3) {
                let tri = point_sum(a, &decode::<3>(2 * b, t));
                let x = key(ec_add(q, tri.map(neg)));
                for (j, &y) in quads.iter().enumerate() {
                    if x == y {
                        ids[row].push(t * c + j as u64);
                    }
                }
            }
        }
    } else {
        // Public planted controls. No additional full search here.
        ids[2].push(rank(2 * b, &[b + 2, b + 3, b + 5]) * c + rank(b, &[0, 1, 4, 6]));
        ids[3].push(0);
    }
    ids
}
fn pack(ids: &Lists, w: usize) -> Vec<u8> {
    let mut bits = Vec::new();
    for row in ids {
        bits.resize(bits.len() + row.len(), 1u8);
        bits.push(0);
    }
    for &x in ids.iter().flatten() {
        for i in 0..w {
            bits.push(((x >> i) & 1) as u8);
        }
    }
    bits.chunks(8)
        .map(|s| s.iter().enumerate().map(|(i, x)| x << i).sum())
        .collect()
}
fn unpack(data: &[u8], bound: u64, w: usize, j: usize) -> Option<Lists> {
    let mut bits = data.iter().flat_map(|x| (0..8).map(move |i| (x >> i) & 1));
    let mut n = [0; 4];
    for count in &mut n {
        while bits.next()? == 1 {
            *count += 1;
        }
    }
    if n.iter().sum::<usize>() != j || data.len() != (4 + j * (1 + w)).div_ceil(8) {
        return None;
    }
    let mut out: Lists = Default::default();
    for (row, k) in out.iter_mut().zip(n) {
        for _ in 0..k {
            let mut x = 0u64;
            for i in 0..w {
                x |= u64::from(bits.next()?) << i;
            }
            if x >= bound || row.last().is_some_and(|&v| v >= x) {
                return None;
            }
            row.push(x);
        }
    }
    if bits.any(|v| v != 0) {
        return None;
    }
    Some(out)
}
fn receipt(a: &[Point], q: Sum, ids: &[u64]) -> Receipt {
    let b = a.len() / 2;
    let c = size(b, 4);
    let mut sets = HashSet::new();
    let mut receipt = Receipt::default();
    for &index in ids {
        let tri = decode::<3>(2 * b, index / c);
        let quad = decode::<4>(b, index % c);
        assert_eq!(rank(2 * b, &tri) * c + rank(b, &quad), index);
        let s = point_sum(a, &tri);
        let v = point_sum(a, &quad).unwrap();
        let rhs = ec_add(q, s.map(neg)).unwrap();
        assert_eq!(rhs.x, v.x);
        let sign = usize::from(v != rhs);
        let mut word = [tri[0], tri[1], tri[2], 0, 0, 0, 0];
        for k in 0..4 {
            word[k + 3] = quad[k] + sign * b;
        }
        assert_eq!(point_sum(a, &word), q);
        word.sort_unstable();
        if sets.insert(word) {
            receipt.append(word, a);
        }
    }
    receipt
}
fn main() {
    let mut a = alphabet();
    if cfg!(small) {
        a.truncate(4);
    }
    let b = a.len();
    for i in 0..b {
        a.push(neg(a[i]));
    }
    let cases = if cfg!(small) {
        [
            None,
            Some(a[0]),
            point_sum(&a, &[0, 0, 1, 2, 3, 5, 6]),
            point_sum(&a, &[0; 7]),
        ]
    } else {
        fixtures(&a)
    };
    let bound = size(2 * b, 3) * size(b, 4);
    let w = (64 - (bound - 1).leading_zeros()) as usize;
    let ids = panel(&a, cases);
    let j = if cfg!(small) { 49 } else { 2 };
    let data = pack(&ids, w);
    assert_eq!(j, ids.iter().map(Vec::len).sum());
    assert_eq!(Some(ids.clone()), unpack(&data, bound, w, j));
    let mut bad = data.clone();
    *bad.last_mut().unwrap() |= 128;
    assert!(unpack(&bad, bound, w, j).is_none());
    let mut repeated = ids.clone();
    let duplicate = repeated.iter().flatten().next().copied().unwrap();
    repeated[0] = vec![duplicate; j];
    repeated[1..].iter_mut().for_each(Vec::clear);
    assert!(unpack(&pack(&repeated, w), bound, w, j).is_none());
    let mut overflow = ids.clone();
    *overflow.iter_mut().flatten().last().unwrap() = bound;
    assert!(unpack(&pack(&overflow, w), bound, w, j).is_none());
    let decoded = unpack(&data, bound, w, j).unwrap();
    eprintln!("split_bits,bytes,j0,j1,j2,j3,hex");
    let lengths = decoded.each_ref().map(Vec::len);
    eprintln!(
        "{w},{},{},{},{},{},{}",
        data.len(),
        lengths[0],
        lengths[1],
        lengths[2],
        lengths[3],
        data.iter().map(|v| format!("{v:02x}")).collect::<String>()
    );
    println!("case,x,y,multisets,ordered,mixed,z1,z2,z3,z4,z5,z6,z7");
    for (i, &q) in cases.iter().enumerate() {
        let r = receipt(&a, q, &decoded[i]);
        let p = q.unwrap_or(Point { x: P, y: P });
        print!("{i},{},{},{},{},{}", p.x, p.y, r.sets, r.raw, r.mixed);
        for w in r.z {
            print!(",{w}");
        }
        println!();
    }
}
