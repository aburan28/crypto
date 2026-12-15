// Build-cost split probe: (a) full sharded build, (b) slope math only
// (inserts stubbed to a checksum), (c) inserts only (slope math stubbed).
// Usage: probe <p> <A> <B>  -- prints ms for each arm.
include!("prefix_inc.rs");

fn main() {
    let p: u64 = std::env::args().nth(1).unwrap().parse().unwrap();
    let A: usize = std::env::args().nth(2).unwrap().parse().unwrap();
    let B: usize = std::env::args().nth(3).unwrap().parse().unwrap();
    let curve = find_prime_order_curve(p, p - 3, 1, 4096).unwrap();
    let mut x = 1u64;
    let g = loop { if let Some(pt) = curve.lift_x(x) { break pt; } x += 1; };
    let (base, _, _) = build_anchor_base(&curve, g, A, B, 0x64 ^ 0x1234);
    let n = base.len();
    let fp = &curve.fp;

    // (a) full serial build
    let t = Instant::now();
    let gfull = build_pair_graph(&curve, &base, Membership::Hash, false, false);
    let ms_a = t.elapsed().as_secs_f64() * 1e3;

    // (b) slope math only
    let t = Instant::now();
    let mut acc = 0u64;
    let per_chunk = 1usize << 16;
    let mut num = Vec::with_capacity(per_chunk);
    let mut den = Vec::with_capacity(per_chunk);
    let mut owners: Vec<(u32, u32, bool)> = Vec::with_capacity(per_chunk);
    for i in 0..n {
        let pi = base[i];
        let x2 = fp.mul(pi.x, pi.x);
        num.push(fp.add(fp.add(fp.double(x2), x2), curve.a));
        den.push(fp.double(pi.y));
        owners.push((i as u32, i as u32, true));
        if num.len() == per_chunk { flush_b(&mut num, &mut den, &mut owners, &base, &curve, &mut acc); }
        for j in (i + 1)..n {
            let pj = base[j];
            let dx = fp.sub(pj.x, pi.x);
            num.push(fp.sub(pj.y, pi.y));
            den.push(dx);
            owners.push((i as u32, j as u32, false));
            if num.len() == per_chunk { flush_b(&mut num, &mut den, &mut owners, &base, &curve, &mut acc); }
        }
    }
    if !num.is_empty() { flush_b(&mut num, &mut den, &mut owners, &base, &curve, &mut acc); }
    let ms_b = t.elapsed().as_secs_f64() * 1e3;

    // (c) inserts only (keys = cheap mix, no slope math)
    let t = Instant::now();
    let mut table: FxMap<u64, (u32, u32, u64)> =
        FxMap::with_capacity_and_hasher(n * n / 2 + 1, BuildHasherDefault::<FxHasher>::default());
    let mut k = 0u64;
    for i in 0..n {
        for j in (i + 1)..n {
            k = k.wrapping_mul(0x9e37_79b9_7f4a_7c15).rotate_left(29) ^ (i as u64) ^ ((j as u64) << 32);
            table.insert(k, (i as u32, j as u32, k));
        }
    }
    let ms_c = t.elapsed().as_secs_f64() * 1e3;

    // (d) packed FxMap<u64,u64> inserts
    let t = Instant::now();
    let mut packed: FxMap<u64, u64> =
        FxMap::with_capacity_and_hasher(n * n / 2 + 1, BuildHasherDefault::<FxHasher>::default());
    let mut k2 = 0u64;
    for i in 0..n {
        for j in (i + 1)..n {
            k2 = k2.wrapping_mul(0x9e37_79b9_7f4a_7c15).rotate_left(29) ^ (i as u64) ^ ((j as u64) << 32);
            packed.insert(k2, ((i as u64) << 11) | (j as u64));
        }
    }
    let ms_d = t.elapsed().as_secs_f64() * 1e3;

    // (e) linear-probe open-addressing array (power-of-two capacity)
    let t = Instant::now();
    let cap = (n * n / 2 * 2).next_power_of_two();
    let mut arr = vec![0u64; cap];
    let mut k3 = 0u64;
    for i in 0..n {
        for j in (i + 1)..n {
            k3 = k3.wrapping_mul(0x9e37_79b9_7f4a_7c15).rotate_left(29) ^ (i as u64) ^ ((j as u64) << 32);
            let mut idx = (k3 as usize) & (cap - 1);
            while arr[idx] != 0 {
                if arr[idx] == k3 { break; }
                idx = (idx + 1) & (cap - 1);
            }
            arr[idx] = k3 | (1 << 63);
        }
    }
    let ms_e = t.elapsed().as_secs_f64() * 1e3;
    println!("full={:.2} slope_only={:.2} inserts_only={:.2} packed={:.2} linprobe={:.2} acc={}",
             ms_a, ms_b, ms_c, ms_d, ms_e, acc ^ gfull.entries as u64);
}

fn flush_b(num: &mut Vec<u64>, den: &mut Vec<u64>, owners: &mut Vec<(u32, u32, bool)>,
           base: &[Affine], curve: &Curve64, acc: &mut u64) {
    let fp = &curve.fp;
    fp.batch_inv(den);
    for ((nn, dd), (i, j, is_double)) in num.iter().zip(den.iter()).zip(owners.iter()) {
        let lambda = fp.mul(*nn, *dd);
        let x3 = if *is_double {
            fp.sub(fp.sub(fp.mul(lambda, lambda), base[*i as usize].x), base[*i as usize].x)
        } else {
            fp.sub(fp.sub(fp.mul(lambda, lambda), base[*i as usize].x), base[*j as usize].x)
        };
        *acc ^= x3.rotate_left(7);
    }
    num.clear(); den.clear(); owners.clear();
}
